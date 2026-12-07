"""Sample concentration from the SEC UV profile (Qt-free)."""

import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))

from pybiosaxsmat.sec.concentration import (NUCLEIC_FACTORS, absorbance_to_mg_ml, clean_sequence,  # noqa: E402
                                            estimate, mass_balance, mean_in_windows, protein_parameters,
                                            write_concentrations)
from pybiosaxsmat.sec.uv import UVTrace  # noqa: E402

# Hen egg-white lysozyme, mature chain (129 residues): 6 Trp, 3 Tyr, 8 Cys.
LYSOZYME = ("KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWWCNDGRTPGSRNLCNIPCSALLSSDITASVNCAKK"
            "IVSDGNGMNAWVAWRNRCKGTDVQAWIRGCRL")


def gaussian(x, centre, sigma, area):
    return area / (sigma * np.sqrt(2 * np.pi)) * np.exp(-0.5 * ((x - centre) / sigma) ** 2)


class TestFactors(unittest.TestCase):
    def test_nucleic_acid_factors(self):
        self.assertEqual(NUCLEIC_FACTORS, {"RNA": 0.040, "ssDNA": 0.033, "dsDNA": 0.050})
        # A260 = 1 over 1 cm -> 40 µg/mL RNA; over a 2 mm cell the same reading is 5x more.
        self.assertAlmostEqual(float(absorbance_to_mg_ml(1000, 10, 0.040)), 0.040)
        self.assertAlmostEqual(float(absorbance_to_mg_ml(1000, 2, 0.040)), 0.200)
        with self.assertRaises(ValueError):
            absorbance_to_mg_ml(1000, 0, 0.04)

    def test_protein_from_sequence_matches_protparam(self):
        p = protein_parameters(">sp|P00698 lysozyme\n" + LYSOZYME[:60] + "\n" + LYSOZYME[60:] + "\n")
        self.assertEqual((p.length, p.n_trp, p.n_tyr, p.n_cys), (129, 6, 3, 8))
        self.assertEqual(p.eps280, 37970)                 # ProtParam, all Cys as cystines
        self.assertAlmostEqual(p.mw, 14313.14, delta=0.05)
        self.assertAlmostEqual(p.abs_01_percent, 2.653, places=3)
        self.assertEqual(protein_parameters(LYSOZYME, cystines=False).eps280, 37470)
        self.assertAlmostEqual(p.factor, p.mw / 37970)

    def test_bad_sequences(self):
        with self.assertRaises(ValueError):
            clean_sequence("MKV BXZ")
        with self.assertRaises(ValueError):
            clean_sequence(">header only\n")
        self.assertEqual(clean_sequence("mk v1 0*"), "MKV")
        with self.assertRaises(ValueError):
            protein_parameters("GGSGG").factor              # nothing absorbs at 280 nm


class TestEstimate(unittest.TestCase):
    """UV peak narrow (σ 0.1 mL), SAXS peak broader (σ 0.25 mL), same mass.
    With period 1 s, delay 0 s and flow 0.6 mL/min, frame k is at 0.01·k mL."""

    PERIOD, DELAY, FLOW = 1.0, 0.0, 0.6
    PATH_MM, FACTOR = 2.0, 0.040            # RNA
    MASS = 0.050                            # mg
    BASE = 1.5                              # mAU offset of the UV detector

    def setUp(self):
        volume = np.arange(0.0, 4.0, 0.002)
        c_uv = gaussian(volume, 2.0, 0.1, self.MASS)                      # mg/mL in the UV cell
        mau = c_uv / self.FACTOR * (self.PATH_MM / 10) * 1000 + self.BASE
        self.trace = UVTrace("UV1_260nm", volume, mau, "run.asc")
        self.frames = np.arange(1, 400)
        self.c_saxs_true = gaussian(self.frames * 0.01, 2.0, 0.25, self.MASS)
        self.excess = 0.37 * self.c_saxs_true                              # any proportionality constant

    def test_wavelength_from_name(self):
        self.assertEqual(self.trace.wavelength, 260)
        self.assertIsNone(UVTrace("trace", np.zeros(2), np.zeros(2)).wavelength)

    def test_mass_balance_recovers_the_capillary_concentration(self):
        base, n = mean_in_windows(self.trace, [(0.2, 0.8), (3.2, 3.8)])
        self.assertAlmostEqual(base, self.BASE, places=6)
        self.assertGreater(n, 500)
        balance = mass_balance(self.trace, base, self.FACTOR, self.PATH_MM, self.frames, self.excess,
                               self.PERIOD, self.DELAY, self.FLOW, (1.0, 3.0))
        self.assertAlmostEqual(balance.mass_mg, self.MASS, delta=self.MASS * 1e-3)
        results = estimate(self.trace, self.FACTOR, self.PATH_MM, self.frames, [("peak", 195, 205), ("tail", 240, 250)],
                           self.PERIOD, self.DELAY, self.FLOW, base, self.excess, balance)
        peak, tail = results
        self.assertEqual((peak.frame_range, peak.n_frames), ((195, 205), 11))
        np.testing.assert_allclose(peak.volume_range, (1.95, 2.05))
        # Each frame N placed at V(N) = 0.01 N on the UV profile, then averaged over N = 195..205.
        uv_mean = np.mean(gaussian(np.arange(195, 206) * 0.01, 2.0, 0.1, self.MASS))
        self.assertAlmostEqual(peak.c_uv, uv_mean, delta=uv_mean * 1e-4)
        self.assertEqual(peak.n_uv, 11)
        saxs_mean = np.mean(self.c_saxs_true[194:205])
        self.assertAlmostEqual(peak.c_saxs, saxs_mean, delta=saxs_mean * 2e-3)
        # The broader SAXS profile is lower at the peak and higher in the tail than the UV.
        self.assertLess(peak.c_saxs, peak.c_uv)
        self.assertGreater(tail.c_saxs, tail.c_uv)
        self.assertAlmostEqual(peak.micromolar(25000.0), peak.c_uv / 25000 * 1e6)
        self.assertIsNone(peak.micromolar(0.0))

    def test_without_balance_and_out_of_range(self):
        (result,) = estimate(self.trace, self.FACTOR, self.PATH_MM, self.frames, [("p", 200, 200)],
                             self.PERIOD, self.DELAY, self.FLOW)
        self.assertIsNone(result.c_saxs)
        self.assertEqual(result.n_uv, 1)
        with self.assertRaises(ValueError):
            estimate(self.trace, self.FACTOR, self.PATH_MM, self.frames, [("p", 200, 210)],
                     self.PERIOD, 600.0, self.FLOW)            # mapped beyond the UV data
        with self.assertRaises(ValueError):
            mass_balance(self.trace, 0.0, self.FACTOR, self.PATH_MM, self.frames, self.excess,
                         self.PERIOD, 1000.0, self.FLOW, (1.0, 3.0))   # no SAXS frames in the window

    def test_csv(self):
        out = tempfile.mkdtemp()
        try:
            results = estimate(self.trace, self.FACTOR, self.PATH_MM, self.frames, [("peak", 195, 205)],
                               self.PERIOD, self.DELAY, self.FLOW, self.BASE)
            path = write_concentrations(os.path.join(out, "c.csv"), results, ["RNA"], mw=25000.0)
            with open(path) as handle:
                lines = handle.read().splitlines()
            self.assertEqual(lines[0], "# RNA")
            self.assertTrue(lines[1].startswith("tag,first_frame,last_frame,V1_mL"))
            fields = lines[2].split(",")
            self.assertEqual(fields[:3], ["peak", "195", "205"])
            self.assertEqual(fields[10], "")                 # no SAXS-scaled value
            self.assertAlmostEqual(float(fields[11]), results[0].c_uv / 25000 * 1e6, delta=0.01)
        finally:
            shutil.rmtree(out, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
