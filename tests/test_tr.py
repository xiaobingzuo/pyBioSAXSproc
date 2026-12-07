"""TR-SAXS timing and processing (Qt-free) on synthetic data (tests/tr_data.py)."""

import math
import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
sys.path.insert(0, os.path.dirname(__file__))

import tr_data as td  # noqa: E402
from pybiosaxsmat.batch.atsas import check_atsas, find_atsas  # noqa: E402
from pybiosaxsmat.oned.curves import read_curve  # noqa: E402
from pybiosaxsmat.tr import (DetectorTiming, FlowTiming, StoppedFlowProgram, TRSettings, age,  # noqa: E402
                             find_tr_files, read_results, run_tr, scan_folder, scheme, shot_times)


def matlab_map1(xt, delay, dead, duration):
    """bioSAXSmat2 mapTRtime1, transcribed."""
    if xt < abs(delay) + dead:
        return -50.0
    if xt < abs(delay) + dead + duration:
        return dead
    return dead + xt - (abs(delay) + dead + duration)


def matlab_map(delay, prd, expt, n, dead, duration):
    """bioSAXSmat2 mapTRtime, transcribed."""
    out = []
    for k in range(1, n + 1):
        t0 = (k - 1) * prd
        out.append(0.5 * (matlab_map1(t0, delay, dead, duration) + matlab_map1(t0 + expt, delay, dead, duration)))
    return np.array(out)


class TestTiming(unittest.TestCase):
    def test_dead_time_and_screenshot_defaults(self):
        flow = FlowTiming(18.0, 4.0, 100.0, 0.0)
        self.assertAlmostEqual(flow.dead_ms, 4.5)          # 18 µL / 4 mL/s
        self.assertAlmostEqual(flow.stop_ms, 104.5)
        times = shot_times(DetectorTiming(10.0, 50.0, 20), flow)
        self.assertEqual(times.state[:4], ["partial", "flowing", "stop", "stopped"])
        # shot 1 (0-10 ms): starts on the previous injection (-50), ends on the new one (4.5 ms old)
        self.assertAlmostEqual(times.time[0], (-50 + 4.5) / 2)          # -22.75, MATLAB's value
        self.assertTrue(-50 < times.time[0] < 0)
        self.assertEqual(times.partial, [1])
        self.assertAlmostEqual(times.time[1], 4.5)
        # stopped: mean age over 150-160 ms = 4.5 + (155 - 104.5)
        self.assertAlmostEqual(times.time[3], 4.5 + 155 - 104.5, places=6)
        self.assertTrue(times.first(3).startswith("[-22.75, 4.50, 7.25"))
        # straddling the stop (100-110 ms, stop at 104.5): mean of 4.5 and 4.5 + 5.5
        self.assertAlmostEqual(times.time[2], (4.5 + 10.0) / 2)

    def test_times_match_mapTRtime(self):
        rng = np.random.default_rng(1)
        for _ in range(30):
            delay, prd, expt = rng.uniform(-80, 80), rng.uniform(5, 100), rng.uniform(0.5, 5)
            dead_vol, flow_rate, duration = rng.uniform(5, 40), rng.uniform(0.5, 8), rng.uniform(0, 300)
            n = int(rng.integers(3, 40))
            flow = FlowTiming(dead_vol, flow_rate, duration, delay)
            times = shot_times(DetectorTiming(expt, prd, n), flow)
            np.testing.assert_allclose(times.time, matlab_map(delay, prd, expt, n, flow.dead_ms, duration))
            partial = times.time[[s == "partial" for s in times.state]]
            self.assertTrue(np.all((partial > -50) & (partial < flow.dead_ms)))

    def test_previous_injection_is_minus_50(self):
        flow = FlowTiming(18.0, 4.0, 100.0, 120.0)          # flow starts 120 ms after the trigger
        times = shot_times(DetectorTiming(10.0, 50.0, 5), flow)
        self.assertEqual(times.state[:3], ["previous", "previous", "previous"])
        np.testing.assert_array_equal(times.time[:3], -50.0)
        self.assertEqual(age(0.0, flow), -50.0)
        self.assertEqual(times.state[3], "flowing")

    def test_no_flow(self):
        flow = FlowTiming(18.0, 0.0, 100.0, 0.0)
        self.assertTrue(math.isnan(flow.dead_ms))

    def test_scheme_marks_exposures(self):
        t, ages, exposing = scheme(DetectorTiming(10.0, 50.0, 4), FlowTiming(18, 4, 100, 0))
        self.assertTrue(exposing[(t > 1) & (t < 9)].all())
        self.assertFalse(exposing[(t > 11) & (t < 49)].any())
        self.assertFalse(exposing[t > 211].any())            # after the 4th shot
        self.assertGreaterEqual(t[-1], 200.0)

    def test_stopped_flow_program(self):
        program = StoppedFlowProgram()
        self.assertEqual(program.times_ms, [1000.0, 150.0, 15.0, 0.0])
        self.assertEqual(program.speeds(), [0.0, 0.0, 8.0, 0.0])        # (60 + 60) µL / 15 ms
        program.volumes_ul[0][1] = 300.0
        self.assertEqual(program.speed(1), 2.0)
        again = StoppedFlowProgram.from_dict(program.to_dict())
        self.assertEqual(again.to_dict(), program.to_dict())
        text = "\n".join(program.as_text())
        self.assertIn("Speed (mL/s)", text)
        self.assertIn("8.000", text)


class TestProcessing(unittest.TestCase):
    def setUp(self):
        self.root = tempfile.mkdtemp()
        self.folder, self.bkg = td.make_tr(self.root)
        self.out = os.path.join(self.root, "Processed", "TR")

    def tearDown(self):
        shutil.rmtree(self.root, ignore_errors=True)

    def settings(self, **kw):
        values = dict(data_dir=self.folder, result_dir=self.out, sample=td.SAMPLE, serials=td.SERIALS + [34],
                      n_shots=td.N_SHOTS, background_path=self.bkg, alpha=1.0)
        values.update(kw)
        return TRSettings(**values)

    def test_find_files(self):
        self.assertEqual(sorted(scan_folder(self.folder)), ["Sother", "Strial"])
        files = find_tr_files(self.folder, "trial", [31, 32, 33, 34, 35, 36, 37], 0)
        self.assertEqual(files.name, "Strial")
        self.assertEqual(files.serials, td.SERIALS)
        self.assertEqual(files.absent_serials, [34])
        self.assertEqual(files.n_shots, td.N_SHOTS)
        self.assertEqual(files.missing, [td.MISSING])
        self.assertEqual(len(files.shot_paths(9)), len(td.SERIALS) - 1)
        self.assertEqual(find_tr_files(self.folder, "Strial").serials, td.SERIALS)   # None = all
        with self.assertRaises(FileNotFoundError):
            find_tr_files(self.folder, "nothing")

    def test_bubble_removed_average_and_subtraction(self):
        run = run_tr(self.settings())
        self.assertEqual(len(run.shots), td.N_SHOTS)
        bubble = run.shots[td.BUBBLE_SHOT - 1]
        self.assertEqual(bubble.outliers, [td.BUBBLE_SERIAL])
        others = [s for s in run.shots if s.shot != td.BUBBLE_SHOT]
        self.assertTrue(all(not s.outliers for s in others), [(s.shot, s.outliers) for s in others])
        self.assertEqual(len(run.shots[td.MISSING[1] - 1].serials), len(td.SERIALS) - 1)

        # average = mean of the good curves; error sqrt(sum err^2)/M
        used = [c for serial, c in zip(bubble.serials, bubble.curves) if serial != td.BUBBLE_SERIAL]
        expected = np.mean([c.intensity for c in used], axis=0)
        error = np.sqrt(np.sum([c.error ** 2 for c in used], axis=0)) / len(used)
        saved = read_curve(bubble.avg_path)
        np.testing.assert_allclose(saved.intensity, expected, rtol=1e-7)
        np.testing.assert_allclose(saved.error, error, rtol=1e-7)
        self.assertEqual(os.path.basename(bubble.avg_path), f"Strial_{td.BUBBLE_SHOT:05d}.avg")

        bkg = read_curve(self.bkg)
        sub = read_curve(bubble.bsub_path)
        np.testing.assert_allclose(sub.intensity, expected - bkg.intensity, rtol=1e-6, atol=1e-9)
        self.assertEqual(os.path.basename(bubble.bsub_path), f"Strial_{td.BUBBLE_SHOT:05d}_bsub.dat")
        # the subtracted shot is the protein (bubble gone)
        np.testing.assert_allclose(sub.intensity, td.protein(td.Q, td.BUBBLE_SHOT),
                                   atol=4 * td.REL_NOISE * 0.5)

        self.assertTrue(os.path.isfile(run.results_path))
        rows = read_results(run.results_path)
        self.assertEqual([r["shot"] for r in rows], list(range(1, td.N_SHOTS + 1)))
        self.assertAlmostEqual(rows[1]["time_ms"], run.times.time[1], places=3)
        with open(run.results_path, encoding="utf-8") as handle:
            text = handle.read()
        self.assertIn("mapTRtime", text)
        self.assertIn("ser#: 31 32 33 35 36 37", text)

    def test_shot_check_figures_saved(self):
        run = run_tr(self.settings(n_shots=4))
        for shot in run.shots:
            self.assertEqual(os.path.basename(shot.figure_path), f"Strial_{shot.shot:05d}_check.png")
            with open(shot.figure_path, "rb") as handle:
                self.assertEqual(handle.read(4), b"\x89PNG")
        shutil.rmtree(self.out)
        run = run_tr(self.settings(n_shots=2, save_figures=False))
        self.assertTrue(all(not s.figure_path for s in run.shots))
        self.assertFalse(any(name.endswith(".png") for name in os.listdir(self.out)))

    def test_without_outlier_removal_the_bubble_stays(self):
        run = run_tr(self.settings(remove_outliers=False))
        bubble = run.shots[td.BUBBLE_SHOT - 1]
        self.assertEqual(bubble.outliers, [])
        self.assertEqual(len(bubble.used), len(td.SERIALS))

    def test_no_background_and_few_injections(self):
        run = run_tr(self.settings(background_path="", serials=[31, 32]))
        self.assertTrue(all(s.bsub is None and s.average is not None for s in run.shots))
        self.assertTrue(any("no background" in text for _, text in run.notes))
        self.assertTrue(any("needs 3" in text for _, text in run.shots[0].notes))

    def test_stop(self):
        run = run_tr(self.settings(), should_stop=lambda: True)
        self.assertTrue(run.stopped)
        self.assertEqual(run.shots, [])

    def test_matlab_results_file(self):
        path = os.path.join(self.root, "old_Rg_rst.txt")
        with open(path, "w") as handle:
            handle.write("#\n# file_name    Rg    RgErr    Io    IoErr\n"
                         "s_00001_bsub.dat  2.0E+01  1.0E-01  5.0E-02  1.0E-03\n"
                         "s_00002_bsub.dat  1.9E+01  1.0E-01  5.0E-02  1.0E-03\n")
        rows = read_results(path)
        self.assertEqual([r["shot"] for r in rows], [1, 2])
        self.assertTrue(math.isnan(rows[0]["time_ms"]))
        self.assertEqual(rows[1]["rg"], 19.0)

    @unittest.skipUnless(check_atsas(find_atsas())[0], "ATSAS not installed")
    def test_autorg_follows_the_compaction(self):
        run = run_tr(self.settings(run_autorg=True, atsas_bin=find_atsas(), n_shots=6))
        rg = np.array([s.guinier.rg for s in run.shots])
        truth = np.array([td.rg_true(s.shot) for s in run.shots])
        np.testing.assert_allclose(rg, truth, rtol=0.05)
        self.assertTrue(np.all(np.diff(rg) < 0))


if __name__ == "__main__":
    unittest.main()
