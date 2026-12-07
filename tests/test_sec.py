"""SEC-SAXS processing without Qt: integration, IqArea_vs_N files, baseline,
averaging of frame ranges, UV files and the frame -> volume mapping."""

import os
import shutil
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
sys.path.insert(0, os.path.dirname(__file__))

import sec_data as sd  # noqa: E402
from pybiosaxsmat.oned.curves import read_curve  # noqa: E402
from pybiosaxsmat.sec import (Baseline, IqArea, align_delay, average_frames, average_name, curve_area,  # noqa: E402
                              find_series, find_series_by_template, fit_baseline, frame_period,
                              frames_to_volume, integrate_series, iqarea_path, q_range_indices, read_iqarea,
                              read_uv, volume_to_frames, write_iqarea, write_sec_average)

MATLAB_IQAREA = """# Original data folder: Z:\\2026_Data\\2026_3\\Zuo_Sep22_2026\\SAXS\\Averaged
# Data file: SA2p2Mg65cRNA_00095
# Outliers: 12,40
# Missing:
# Processed time: 23-Sep-2026 17:50:14
#
# frame_Num   Integrate_I(q)
    1  2.249703E-02
    2  2.249195E-02
    3  2.249612E-02
"""


class TestIntegration(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = tempfile.mkdtemp()
        cls.folder = sd.make_sec(cls.root, noise=False)
        cls.series = find_series(cls.folder, sd.SERIAL1)
        cls.iq = integrate_series(cls.series)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.root, ignore_errors=True)

    def test_q_range_follows_matlab(self):
        q = np.array([0.005, 0.01, 0.02, 0.3, 0.6, 0.7])
        # first q >= q_low ... last q < q_high (as findQrange, checked on real data)
        self.assertEqual(q_range_indices(q, 0.01, 0.6), (1, 3))
        self.assertEqual(q_range_indices(q, 0.0, 1.0), (1, 4))       # one point from both ends
        with self.assertRaises(ValueError):
            q_range_indices(q, 0.4, 0.5)

    def test_curve_area_is_sum_dq_i(self):
        q = np.linspace(0, 1, 101)
        self.assertAlmostEqual(curve_area(q, np.ones_like(q), 10, 59), 50 * 0.01)
        q = np.array([0.0, 0.1, 0.3, 0.6, 1.0])          # uneven: dq = mean of both spacings
        self.assertAlmostEqual(curve_area(q, np.array([0, 1, 2, 3, 0.0]), 1, 3),
                               0.15 * 1 + 0.25 * 2 + 0.35 * 3)

    def test_find_series_ignores_other_files(self):
        self.assertEqual(self.series.template, sd.TEMPLATE)
        self.assertEqual(len(self.series), sd.N_FRAMES - 1)
        self.assertEqual(self.series.serial1, sd.SERIAL1)
        self.assertEqual(len(find_series_by_template(self.folder, sd.TEMPLATE)), sd.N_FRAMES - 1)
        with self.assertRaises(FileNotFoundError):
            find_series(self.folder, 99)

    def test_outliers_missing_and_areas(self):
        iq = self.iq
        self.assertEqual(iq.outliers, [sd.OUTLIER_FRAME])
        self.assertEqual(iq.missing, [sd.MISSING_FRAME])
        self.assertEqual(len(iq), sd.N_FRAMES - 2)
        self.assertEqual(int(iq.frames[np.argmax(iq.areas)]), sd.PEAK_FRAME)
        q = read_curve(self.series.frames[1]).q        # as written: 1.0e-02, not arange's 0.00999...
        first, last = q_range_indices(q, 0.01, 0.6)
        self.assertAlmostEqual(iq.areas[0], curve_area(q, sd.truth(1), first, last), places=7)

    def test_progress_and_stop(self):
        calls = []
        stopped = integrate_series(self.series, on_progress=lambda d, t, n: calls.append(d),
                                   should_stop=lambda: len(calls) >= 2)
        self.assertTrue(stopped.stopped)
        self.assertEqual(calls, [10, 20])
        self.assertLess(len(stopped) + len(stopped.outliers), len(self.series))

    def test_iqarea_file_round_trip(self):
        out = tempfile.mkdtemp()
        try:
            self.iq.result_folder = out
            path = write_iqarea(iqarea_path(out, self.iq.template), self.iq)
            self.assertEqual(os.path.basename(path), f"IqArea_vs_N_{sd.TEMPLATE}.dat")
            with open(path) as handle:
                text = handle.read()
            for line in ("# Original data folder: ", "# Data file: Sprot_00012", "# Outliers: 37",
                         "# Missing: 201", "# frame_Num   Integrate_I(q)"):
                self.assertIn(line, text)
            back = read_iqarea(path)
            np.testing.assert_array_equal(back.frames, self.iq.frames)
            np.testing.assert_allclose(back.areas, self.iq.areas, rtol=1e-6)
            self.assertEqual((back.outliers, back.missing), ([37], [201]))
            self.assertEqual(back.q_range, (0.01, 0.6))
            self.assertEqual(back.area_cutoff, (0.0, 1.0))
            self.assertEqual(back.data_folder, self.folder)
        finally:
            shutil.rmtree(out, ignore_errors=True)

    def test_reads_matlab_files_new_and_old(self):
        out = tempfile.mkdtemp()
        try:
            path = os.path.join(out, "IqArea_vs_N_SA2p2Mg65cRNA_00095.dat")
            with open(path, "w") as handle:
                handle.write(MATLAB_IQAREA)
            iq = read_iqarea(path)
            self.assertEqual(iq.template, "SA2p2Mg65cRNA_00095")
            self.assertEqual(iq.serial1, 95)
            self.assertEqual((iq.outliers, iq.missing), ([12, 40], []))
            self.assertEqual(list(iq.frames), [1, 2, 3])
            self.assertIsNone(iq.q_range)
            old = os.path.join(out, "IqArea_vs_N_00032.dat")
            with open(old, "w") as handle:
                handle.write("% frame_Num   Integrate_I(q)\n    1  2.0E-02\n    2  2.1E-02\n")
            iq = read_iqarea(old)
            self.assertEqual((iq.template, iq.serial1, len(iq)), ("", 32, 2))
        finally:
            shutil.rmtree(out, ignore_errors=True)

    def test_frame_period_from_time_stamps(self):
        period, first, last = frame_period(self.series)
        self.assertEqual((first, last), (1, sd.N_FRAMES))
        self.assertAlmostEqual(period, sd.PERIOD, delta=2 / (sd.N_FRAMES - 1))


class TestBaselineAndAveraging(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.root = tempfile.mkdtemp()
        cls.folder = sd.make_sec(cls.root, noise=False)
        cls.series = find_series(cls.folder, sd.SERIAL1)
        cls.iq = integrate_series(cls.series)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.root, ignore_errors=True)

    def test_fit_recovers_the_drift_by_frame_number(self):
        # Frame 37 (in zone 1) is an outlier: indexing areas by position, as
        # MATLAB did, would shift the zone by one frame.
        baseline = fit_baseline(self.iq.frames, self.iq.areas, sd.ZONE1, sd.ZONE2)
        self.assertEqual(baseline.j0, sd.J0)
        self.assertAlmostEqual(baseline.dsc, sd.DSC, delta=1e-9)
        self.assertEqual(baseline.n_points, (70 - 20 + 1) - 1 + (280 - 230 + 1))
        corrected = self.iq.areas * baseline.scale(self.iq.frames)
        far = np.abs(self.iq.frames - sd.PEAK_FRAME) > 8 * sd.PEAK_WIDTH
        self.assertLess(np.ptp(corrected[far]) / corrected[far].mean(), 1e-6)

    def test_zones_in_any_order_and_too_few_points(self):
        a = fit_baseline(self.iq.frames, self.iq.areas, (70, 20), (280, 230))
        self.assertAlmostEqual(a.dsc, sd.DSC, delta=1e-9)
        with self.assertRaises(ValueError):
            fit_baseline(self.iq.frames, self.iq.areas, (201, 201), (201, 201))   # missing frame only

    def test_negative_drift_is_allowed_but_scales_must_stay_positive(self):
        baseline = Baseline(dsc=-0.01, j0=0, slope=-0.01, intercept=1.0, zone1=(0, 1), zone2=(2, 3))
        np.testing.assert_allclose(baseline.scale([0, 50]), [1.0, 2.0])
        with self.assertRaises(ValueError):
            baseline.scale([100])

    def test_names(self):
        self.assertEqual(average_name("SA2p2Mg65cRNA_00095", "_bkg1"), "SA2p2Mg65cRNA_bkg1_00095.avg")
        self.assertEqual(average_name("SA2p2Mg65cRNA_00095", "peak1"), "SA2p2Mg65cRNA_peak1_00095.avg")
        self.assertEqual(average_name("noserial", "x"), "noserial_x.avg")

    def test_average_skips_bad_frames_and_applies_the_baseline(self):
        baseline = fit_baseline(self.iq.frames, self.iq.areas, sd.ZONE1, sd.ZONE2)
        average = average_frames(self.series, self.iq.frames, (195, 205), "peak", baseline)
        self.assertEqual(average.frames, [k for k in range(195, 206) if k != sd.MISSING_FRAME])
        self.assertEqual(average.excluded, [sd.MISSING_FRAME])
        expected = np.mean([sd.truth(k) / sd.drift(k) for k in average.frames], axis=0)
        np.testing.assert_allclose(average.curve.intensity, expected, rtol=1e-6)
        err = np.sqrt(np.sum([(0.002 * sd.truth(k) / sd.drift(k)) ** 2 for k in average.frames], axis=0)) / 10
        np.testing.assert_allclose(average.curve.error, err, rtol=1e-5)
        plain = average_frames(self.series, self.iq.frames, (30, 40), "bkg")
        self.assertNotIn(sd.OUTLIER_FRAME, plain.frames)
        expected = np.mean([sd.truth(k) for k in plain.frames], axis=0)
        np.testing.assert_allclose(plain.curve.intensity, expected, rtol=1e-6)
        with self.assertRaises(ValueError):
            average_frames(self.series, self.iq.frames, (201, 201))

    def test_written_average_header_and_data(self):
        out = tempfile.mkdtemp()
        try:
            baseline = fit_baseline(self.iq.frames, self.iq.areas, sd.ZONE1, sd.ZONE2)
            average = average_frames(self.series, self.iq.frames, (195, 205), "_peak1", baseline)
            path = write_sec_average(os.path.join(out, average_name(sd.TEMPLATE, "_peak1")), average, self.folder)
            self.assertEqual(os.path.basename(path), "Sprot_peak1_00012.avg")
            with open(path) as handle:
                text = handle.read()
            self.assertIn(f"sc=1/[1+dSc*(k-J0)]: [{baseline.dsc:.3E}, {sd.J0}]", text)
            self.assertIn("# Frame range: 195  205", text)
            self.assertIn("# Frames averaged: 10", text)
            self.assertIn("(area cut-off or missing): 201", text)
            back = read_curve(path)
            np.testing.assert_allclose(back.intensity, average.curve.intensity, rtol=1e-6)
        finally:
            shutil.rmtree(out, ignore_errors=True)


class TestUV(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def test_asc_with_two_channels(self):
        traces = read_uv(sd.make_uv(os.path.join(self.dir, "run.asc")))
        self.assertEqual([t.name for t in traces], ["UV1_260nm", "UV2_280nm"])
        self.assertEqual([len(t.volume) for t in traces], [800, 790])
        self.assertEqual(traces[1].unit, "mAU")
        self.assertEqual(traces[0].label, "run: UV1_260nm")
        self.assertAlmostEqual(float(traces[1].volume[np.argmax(traces[1].absorbance)]), sd.UV_PEAK_ML)

    def test_plain_csv(self):
        path = os.path.join(self.dir, "uv.csv")
        with open(path, "w") as handle:
            handle.write("volume,abs\n0,1\n1,5\n2,2\n")
        (trace,) = read_uv(path)
        self.assertEqual((trace.name, list(trace.absorbance)), ("uv", [1.0, 5.0, 2.0]))
        with open(path, "w") as handle:
            handle.write("nothing here\n")
        with self.assertRaises(ValueError):
            read_uv(path)

    def test_volume_mapping_and_alignment(self):
        np.testing.assert_allclose(frames_to_volume([150], 1.5, 75, 0.4), [2.0])
        np.testing.assert_allclose(volume_to_frames(frames_to_volume([3, 400], 2, 30, 0.5), 2, 30, 0.5), [3, 400])
        uv260, _uv280 = read_uv(sd.make_uv(os.path.join(self.dir, "run.asc")))
        frames = np.arange(1, 301)
        areas = sd.concentration(frames)
        # Without a window the 0.3 mL spike wins; with one, the protein peak.
        delay, volume, frame = align_delay(uv260, frames, areas, 1.5, 0.4)
        self.assertAlmostEqual(volume, 0.3)
        delay, volume, frame = align_delay(uv260, frames, areas, 1.5, 0.4, uv_window=(1, 3))
        self.assertEqual((volume, frame), (2.0, 150))
        self.assertAlmostEqual(delay, 2.0 * 60 / 0.4 - 150 * 1.5)
        with self.assertRaises(ValueError):
            align_delay(uv260, frames, areas, 1.5, 0.4, uv_window=(10, 11))
        with self.assertRaises(ValueError):
            align_delay(uv260, frames, areas, 1.5, 0.0)


if __name__ == "__main__":
    unittest.main()
