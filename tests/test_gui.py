"""Drive the real pyBioSAXSmat GUI offscreen: 1D Process, Background
Subtraction and 1D Batch Process tabs, and the home folder.

Skipped when PyQt6 is not installed.
"""

import os
import sys
import tempfile
import unittest

import numpy as np

# Must be set before the first QApplication exists.
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
# Never read or overwrite the user's real settings (home folder etc.).
_SETTINGS_DIR = tempfile.mkdtemp()
os.environ["PYBIOSAXSMAT_SETTINGS"] = os.path.join(_SETTINGS_DIR, "test_settings.ini")

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
sys.path.insert(0, os.path.dirname(__file__))

try:
    from PyQt6 import QtWidgets  # noqa: F401

    HAVE_GUI = True
except ImportError:  # pragma: no cover - depends on the environment
    HAVE_GUI = False


@unittest.skipUnless(HAVE_GUI, "PyQt6 not installed")
class TestMainWindow(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pybiosaxsmat.viewer.qtcompat import QtWidgets as W

        cls.app = W.QApplication.instance() or W.QApplication([])

    def test_tabs(self):
        from pybiosaxsmat.app import MainWindow

        window = MainWindow()
        self.assertEqual([window.tabs.tabText(i) for i in range(window.tabs.count())],
                         ["1D Process", "Background Subtraction", "1D Batch Process", "SEC-SAXS", "TR-SAXS"])
        window.close()

    def test_table_editors_not_black(self):
        """Qt 6.7 windows11 draws cell editors black; the app sets base/text colours."""
        from pybiosaxsmat.viewer.style import EDITOR_SELECTORS, apply_style_fixes

        before = self.app.styleSheet()
        apply_style_fixes(self.app)
        apply_style_fixes(self.app)                    # only once
        sheet = self.app.styleSheet()
        base = self.app.palette().color(self.app.palette().ColorRole.Base).name()
        self.assertEqual(sheet.count(f"background-color: {base}"), 1)
        for selector in EDITOR_SELECTORS:
            self.assertIn(selector, sheet)
        self.app.setStyleSheet(before)

    def test_button_text_is_blue(self):
        from pybiosaxsmat.viewer.style import BUTTON_TEXT_COLOUR, apply_style_fixes

        before = self.app.styleSheet()
        apply_style_fixes(self.app)
        apply_style_fixes(self.app)                    # only once
        sheet = self.app.styleSheet()
        self.assertEqual(sheet.count(f"QPushButton {{ color: {BUTTON_TEXT_COLOUR}; }}"), 1)
        self.assertIn("QPushButton:disabled", sheet)
        self.app.setStyleSheet(before)

    def test_gui_font_is_11pt_everywhere(self):
        """11 pt (user, 2026-12-05) also on tables, headers, menu and status bars,
        which a style sheet would otherwise leave at the system size; panels fit."""
        from pybiosaxsmat.app import MainWindow
        from pybiosaxsmat.viewer.qtcompat import QtWidgets as W
        from pybiosaxsmat.viewer.style import (GUI_POINT_SIZE, MAX_PANEL_WIDTH, apply_gui_font,
                                                 apply_style_fixes)

        self.assertEqual(GUI_POINT_SIZE, 11)
        font, sheet = self.app.font(), self.app.styleSheet()
        try:
            apply_gui_font(self.app)
            apply_style_fixes(self.app)
            window = MainWindow()
            window.show()
            self.app.processEvents()
            table = window.tr.sfa_table
            for widget in (table, table.horizontalHeader(), window.menuBar(), window.statusBar(),
                           window.tr.messages, window.sec.range_table):
                self.assertEqual(widget.font().pointSizeF(), 11.0, type(widget).__name__)
            for panel in (window.batch, window.subtract, window.sec, window.tr):
                scroll = panel.findChild(W.QScrollArea)
                wanted = min(scroll.widget().sizeHint().width(), MAX_PANEL_WIDTH)
                self.assertGreaterEqual(scroll.minimumWidth(), wanted, type(panel).__name__)
            window.close()
        finally:
            self.app.setFont(font)
            self.app.setStyleSheet(sheet)

    def test_home_folder_is_saved_restored_and_used(self):
        from pybiosaxsmat.app import MainWindow

        home = tempfile.mkdtemp()
        window = MainWindow()
        window.set_home_directory(home)
        self.assertEqual(window.session.start_directory(), os.path.normpath(home))
        window.close()
        again = MainWindow()
        self.assertEqual(again.session.home_directory, os.path.normpath(home))
        again.close()
        os.rmdir(home)
        gone = MainWindow()                  # a vanished home folder is ignored
        self.assertEqual(gone.session.start_directory(), os.path.expanduser("~"))
        gone.close()


@unittest.skipUnless(HAVE_GUI, "PyQt6 not installed")
class TestOneDTab(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pybiosaxsmat.viewer.qtcompat import QtWidgets as W

        cls.app = W.QApplication.instance() or W.QApplication([])

    def setUp(self):
        from oned_data import make_folder
        from pybiosaxsmat.app import MainWindow

        self.root = tempfile.mkdtemp()
        self.log = make_folder(self.root)
        self.window = MainWindow()
        self.window.show()
        self.tab = self.window.oned
        self.window.tabs.setCurrentWidget(self.tab)
        self.app.processEvents()

    def tearDown(self):
        self.window.close()
        self.window.deleteLater()
        self.app.processEvents()

    def _many_curves(self, n=60):
        from oned_data import Q_SAXS, truth, _write

        folder = os.path.join(self.root, "many")
        for k in range(1, n + 1):
            _write(os.path.join(folder, f"Smany_00001_{k:05d}.dat"), Q_SAXS, truth(Q_SAXS), 0.01 * truth(Q_SAXS))
        self.assertTrue(self.tab.load_folder(folder))
        return n

    def test_stop_plotting_and_new_selection(self):
        """Stop ends a long plot with what was read; a new selection restarts it."""
        import pybiosaxsmat.oned.panel as panel_module
        from PyQt6 import QtCore as C

        n = self._many_curves()
        saved = panel_module.EVENT_INTERVAL_S
        panel_module.EVENT_INTERVAL_S = 0.0            # give the GUI a turn at every curve
        try:
            self.assertFalse(self.tab.stop_button.isEnabled())
            C.QTimer.singleShot(0, self.tab.stop_plotting)
            self.tab._check_all(True)
            self.assertTrue(self.tab.plot_stopped)
            self.assertLess(len(self.tab.plot.lines), n)
            self.assertIn("Stopped", self.tab._progress_label.text())
            self.assertFalse(self.tab.stop_button.isEnabled())
            self.assertFalse(self.tab._busy)
            # unticking while it plots: the plot starts again with the new (empty) selection
            self.tab._check_all(False)
            C.QTimer.singleShot(0, lambda: self.tab._check_all(False))
            self.tab._check_all(True)
            self.assertFalse(self.tab.plot_stopped)
            self.assertEqual(len(self.tab.plot.lines), 0)
            # without interruption everything is plotted
            self.tab._check_all(True)
            self.assertEqual(len(self.tab.plot.lines), n)
            self.assertEqual(self.tab._progress_label.text(), "")
        finally:
            panel_module.EVENT_INTERVAL_S = saved

    def test_many_curves_one_collection_capped_error_bars_and_picking(self):
        """1000+ curves: shots drawn as one LineCollection (faster), still
        pickable one by one; error bars only on the first curves."""
        import pybiosaxsmat.oned.panel as panel_module

        n = self._many_curves(panel_module.COLLECTION_MIN_CURVES + 20)
        self.tab._check_all(True)
        plot = self.tab.plot
        self.assertIsNotNone(plot.collection)
        self.assertEqual(len(plot.collection.get_segments()), n)
        self.assertEqual(len(plot.lines), n)               # one (undrawn) line per curve
        self.assertLess(len(plot.axes.lines), 10)           # q lines, limits -- not n lines
        # autoscaling sees the collection's data
        from oned_data import Q_SAXS
        x0, x1 = plot.axes.get_xlim()
        self.assertLessEqual(x0, Q_SAXS[Q_SAXS > 0].min())
        self.assertGreaterEqual(x1, Q_SAXS.max())
        # a click on curve 7 picks it
        name = next(label for label in plot.lines if "_00007" in label)
        line = plot.lines[name]
        plot.canvas.draw()
        x, y = plot.axes.transData.transform((line.get_xdata()[40], line.get_ydata()[40]))
        label = panel_module.nearest_line(plot.lines, x, y, axes=plot.axes)
        self.assertTrue(label.startswith("Smany_00001_"))
        # the legend is cut short
        self.assertIn("more", plot.legend.get_texts()[-1].get_text())
        # error bars: only the first ERRORBAR_MAX_CURVES curves
        self.tab._error_check.setChecked(True)
        self.assertTrue(plot.error_bars_capped)
        self.assertEqual(len(plot.lines), n)
        self.assertIn("Error bars on the first", self.tab._progress_label.text())
        self.tab._error_check.setChecked(False)
        self.assertFalse(plot.error_bars_capped)
        # few curves: plain lines as before
        self.tab._check_all(False)
        self.tab.tree.topLevelItem(0).child(0).setCheckState(0, self._checked())
        self.tab.flush_redraw()
        self.assertIsNone(plot.collection)
        self.assertTrue(any("_00001" in line.get_label() for line in plot.axes.lines))

    def test_ticking_a_measurement_plots_once(self):
        """Ticking a measurement ticks each shot (one signal per shot); the plot
        is drawn once, not once per shot (1000 shots took ~100 s)."""
        from PyQt6 import QtCore as C

        n = self._many_curves(40)
        top = self.tab.tree.topLevelItem(0)
        self.assertEqual(top.childCount(), n)
        calls = []
        original = self.tab._redraw_once
        self.tab._redraw_once = lambda: (calls.append(1), original())
        try:
            top.setCheckState(0, C.Qt.CheckState.Checked)
            self.assertEqual(calls, [])                     # collected ...
            self.app.processEvents()                        # ... and drawn when Qt is idle
            self.assertEqual(len(calls), 1)
            self.assertEqual(len(self.tab.plotted), n)
            calls.clear()
            top.setCheckState(0, C.Qt.CheckState.Unchecked)
            self.app.processEvents()
            self.assertEqual(len(calls), 1)
            self.assertEqual(self.tab.plotted, {})
        finally:
            self.tab._redraw_once = original

    @staticmethod
    def _checked():
        from PyQt6 import QtCore as C

        return C.Qt.CheckState.Checked

    def test_log_builds_the_measurement_tree_and_default_folders(self):
        self.assertTrue(self.tab.load_log(self.log))
        self.assertEqual(self.tab.tree.topLevelItemCount(), 3)
        first = self.tab.tree.topLevelItem(0)
        self.assertEqual(first.childCount(), 3)
        self.assertIn("Tue Mar 01 10:00:00 2022", first.child(0).text(1))
        self.assertEqual(self.tab._folder_edits["saxs"].text(),
                         os.path.join(self.root, "SAXS", "Averaged"))
        self.assertEqual(self.tab._folder_edits["processed"].text(),
                         os.path.join(self.root, "Processed"))
        self.tab._filter_edit.setText("buffer")
        self.assertTrue(first.isHidden())
        self.assertIn("1 of 3", self.tab._count_label.text())

    def test_update_list_adds_shots_written_to_the_log_since(self):
        """The Log grows during the measurements: Update list adds the new shots
        and measurements and keeps the ticks and expanded measurements."""
        from PyQt6 import QtCore as C
        from oned_data import Q_SAXS, truth, _write

        self.assertFalse(self.tab.update_button.isEnabled())
        self.tab.load_log(self.log)
        self.assertTrue(self.tab.update_button.isEnabled())
        self.assertEqual(self.tab.update_list(), 0)
        self.assertIn("No new measurements or shots.", self.tab.messages.toPlainText())
        first = self.tab.tree.topLevelItem(0)
        first.setExpanded(True)
        first.child(0).setCheckState(0, C.Qt.CheckState.Checked)
        self.tab.average_checked()
        averages = dict(self.tab.averages)
        plotted = set(self.tab.plotted)
        # the beamline writes two more shots of the first measurement and a new one
        new = ["Stest239_00028_00004", "Snew_00040_00001"]
        lines = []
        for k, stem in enumerate(new):
            _write(os.path.join(self.root, "SAXS", "Averaged", stem + ".dat"), Q_SAXS, truth(Q_SAXS),
                   0.01 * truth(Q_SAXS))
            lines.append(f"#Z {stem}.tif 1.0 Tue Mar 01 11:0{k}:00 2022 extra\n")
        with open(self.log, "a") as handle:
            handle.writelines(lines)
        self.assertEqual(self.tab.update_list(), 2)
        self.assertEqual(self.tab.tree.topLevelItemCount(), 4)
        first = self.tab.tree.topLevelItem(0)
        self.assertEqual(first.childCount(), 4)
        self.assertTrue(first.isExpanded())
        self.assertEqual(first.child(0).checkState(0), C.Qt.CheckState.Checked)
        self.assertEqual(first.child(3).checkState(0), C.Qt.CheckState.Unchecked)
        self.assertIn("Tue Mar 01 11:00:00 2022", first.child(3).text(1))
        self.assertEqual(self.tab.averages.keys(), averages.keys())
        self.assertEqual(set(self.tab.plotted), plotted)
        self.assertIn("1 new measurement(s), 2 new shot(s)", self.tab.messages.toPlainText())
        self.assertEqual(self.tab.update_list(), 0)

    def test_update_list_ticks_new_shots_of_fully_ticked_measurements_and_auto(self):
        from PyQt6 import QtCore as C
        from oned_data import Q_SAXS, truth, _write
        import pybiosaxsmat.oned.panel as panel_module

        self.tab.load_log(self.log)
        self.tab._filter_edit.setText("239")
        first = self.tab.tree.topLevelItem(0)
        first.setCheckState(0, C.Qt.CheckState.Checked)
        stem = "Stest239_00028_00004"
        _write(os.path.join(self.root, "SAXS", "Averaged", stem + ".dat"), Q_SAXS, truth(Q_SAXS),
               0.01 * truth(Q_SAXS))
        with open(self.log, "a") as handle:
            handle.write(f"#Z {stem}.tif 1.0 Tue Mar 01 11:00:00 2022 extra" + chr(10))
        # auto-update: off by default; the timer does the update
        self.assertFalse(self.tab.auto_update_check.isChecked())
        self.assertFalse(self.tab._auto_timer.isActive())
        self.tab.auto_update_check.setChecked(True)
        self.assertTrue(self.tab._auto_timer.isActive())
        self.assertEqual(self.tab._auto_timer.interval(), int(panel_module.AUTO_UPDATE_S * 1000))
        self.tab._on_auto_timer()
        first = self.tab.tree.topLevelItem(0)
        self.assertEqual(first.childCount(), 4)
        self.assertEqual(first.child(3).checkState(0), C.Qt.CheckState.Checked)
        self.assertEqual(first.checkState(0), C.Qt.CheckState.Checked)
        self.assertIn(stem, self.tab.plotted)
        self.assertEqual(self.tab._filter_edit.text(), "239")
        self.assertIn("Auto-update", self.tab.messages.toPlainText())
        text = self.tab.messages.toPlainText()
        self.tab._on_auto_timer()                      # nothing new: no message
        self.assertEqual(self.tab.messages.toPlainText(), text)
        self.tab.auto_update_check.setChecked(False)
        self.assertFalse(self.tab._auto_timer.isActive())

    def test_update_list_of_a_data_folder(self):
        from oned_data import Q_SAXS, truth, _write

        folder = os.path.join(self.root, "growing")
        _write(os.path.join(folder, "Sa_00001_00001.dat"), Q_SAXS, truth(Q_SAXS), 0.01 * truth(Q_SAXS))
        self.assertTrue(self.tab.load_folder(folder))
        _write(os.path.join(folder, "Sa_00001_00002.dat"), Q_SAXS, truth(Q_SAXS), 0.01 * truth(Q_SAXS))
        self.assertEqual(self.tab.update_list(), 1)
        self.assertIn("2 files", self.tab._source_label.text())

    def test_ticking_plots_saxs_and_waxs_and_picking_removes_an_outlier(self):
        from PyQt6 import QtCore as C

        self.tab.load_log(self.log)
        self.tab.tree.topLevelItem(0).setCheckState(0, C.Qt.CheckState.Checked)
        self.tab.flush_redraw()
        self.assertEqual(len(self.tab.plotted), 6)              # 3 SAXS + 3 WAXS
        self.assertIn("Wtest239_00028_00003", self.tab.plotted)
        self.tab._on_curve_picked("Wtest239_00028_00003")       # click the outlier's WAXS
        self.assertTrue(self.tab._untick_button.isEnabled())
        self.tab.untick_picked()
        self.assertNotIn("Stest239_00028_00003", self.tab.plotted)
        self.assertNotIn("Wtest239_00028_00003", self.tab.plotted)
        self.assertEqual(self.tab.checked_shots(),
                         {"Stest239_00028": ["Stest239_00028_00001", "Stest239_00028_00002"]})

    def test_average_without_the_outlier_and_merge(self):
        from oned_data import ALPHA, BETA, truth
        from pybiosaxsmat.oned import read_curve

        self.tab.load_log(self.log)
        self.tab.set_checked(["Stest239_00028_00001", "Stest239_00028_00002"])
        written = self.tab.average_checked()
        names = sorted(os.path.basename(p) for p in written)
        self.assertEqual(names, ["Stest239_00028.avg", "Wtest239_00028.avg"])
        saxs_avg = read_curve(os.path.join(self.root, "Processed", "Stest239_00028.avg"))
        np.testing.assert_allclose(saxs_avg.intensity, truth(saxs_avg.q), rtol=1e-6)
        self.assertEqual(saxs_avg.header["phd"], "100.500")     # mean of shots 1 and 2 only
        self.assertIn("Stest239_00028.avg", self.tab.plotted)

        self.tab.set_default_q_range()
        self.assertEqual((self.tab._q1_spin.value(), self.tab._q2_spin.value()), (0.6, 0.9))
        self.assertTrue(self.tab._fix_beta.isChecked())           # the default ...
        self.tab._fix_beta.setChecked(False)                      # ... but this data has beta
        merged_files = self.tab.merge_checked()
        self.assertEqual([os.path.basename(p) for p in merged_files], ["SWtest239_00028.dat"])
        merged = read_curve(merged_files[0])
        np.testing.assert_allclose(merged.intensity, truth(merged.q), rtol=2e-3)
        self.assertAlmostEqual(self.tab._alpha_spin.value(), ALPHA, places=2)
        self.assertAlmostEqual(self.tab._beta_spin.value(), BETA, places=3)
        log = os.path.join(self.root, "SWAXS", "Merged", "SWAXS_merging.txt")
        with open(log) as handle:
            self.assertIn("Stest239_00028	Wtest239_00028", handle.read())

    def test_pe_is_skipped_by_merge_and_folders_can_change(self):
        self.tab.load_log(self.log)
        self.tab.set_checked(["Ppe_00030_00001"])
        self.assertEqual(len(self.tab.plotted), 1)
        self.assertEqual(self.tab.merge_checked(), [])
        self.assertIn("PE measurement", self.tab.messages.toPlainText())
        other = tempfile.mkdtemp()
        self.tab._folder_edits["processed"].setText(other)
        self.tab._on_folders_edited()
        self.tab.set_checked(["Ppe_00030_00001"], False)
        self.tab.set_checked(["Sbuffer_00029_00001"])
        written = self.tab.average_checked()
        self.assertEqual(os.path.dirname(written[0]), other)

    def test_data_folder_without_log_and_two_curve_merge(self):
        self.assertTrue(self.tab.load_folder(self.root))
        self.assertEqual(self.tab.tree.topLevelItemCount(), 3)
        self.tab.set_checked(["Stest239_00028_00001"])
        path = self.tab.merge_two_curves("Wtest239_00028_00001", "Stest239_00028_00001")
        self.assertTrue(path.endswith("Stest239_00028_00001_merged.dat"))   # low-q name
        self.assertIn("Stest239_00028_00001_merged", self.tab.plotted)
        self.assertTrue(self.tab.add_extra(path))


    def test_open_processed_folder_and_merge_averaged_saxs_and_waxs(self):
        from oned_data import truth
        from pybiosaxsmat.oned.panel import ROLE_KEY
        from pybiosaxsmat.oned import read_curve

        self.tab.load_log(self.log)
        self.tab.set_checked(["Stest239_00028_00001", "Stest239_00028_00002",
                              "Sbuffer_00029_00001", "Sbuffer_00029_00002"])
        self.tab.average_checked()
        processed = os.path.join(self.root, "Processed")
        with open(os.path.join(processed, "notes.txt"), "w") as handle:
            handle.write("0.1 1\n0.2 2\n")

        self.assertTrue(self.tab.load_folder(processed))
        keys = [self.tab.tree.topLevelItem(i).data(0, ROLE_KEY)
                for i in range(self.tab.tree.topLevelItemCount())]
        self.assertEqual(keys, ["notes.txt", "Sbuffer_00029.avg", "Stest239_00028.avg"])
        self.assertIn("5 files", self.tab._source_label.text())      # notes + 2 S + 2 W
        self.tab.set_checked(["Stest239_00028.avg"])
        self.assertEqual(sorted(self.tab.plotted), ["Stest239_00028.avg", "Wtest239_00028.avg"])
        self.tab._on_curve_picked("Wtest239_00028.avg")          # WAXS pick finds the row
        self.assertTrue(self.tab._untick_button.isEnabled())

        self.tab.set_default_q_range()
        self.tab._fix_beta.setChecked(False)                      # the synthetic data has beta
        written = self.tab.merge_checked()
        self.assertEqual(written, [os.path.join(self.root, "SWAXS", "Merged", "SWtest239_00028.dat")])
        merged = read_curve(written[0])
        np.testing.assert_allclose(merged.intensity, truth(merged.q), rtol=2e-3)

    # -- plot behaviour (legend, mouse) --------------------------------------

    def _click(self, label, button, offset_px=(0.0, 3.0)):
        """A mouse press near the middle of curve ``label`` (display coords)."""
        line = self.tab.plot.lines[label]
        xy = line.get_xydata()
        x, y = self.tab.plot.axes.transData.transform(xy[len(xy) // 2])

        class Event:
            pass

        event = Event()
        event.inaxes, event.button = self.tab.plot.axes, button
        event.x, event.y = x + offset_px[0], y + offset_px[1]
        self.tab.plot._on_press(event)

    def test_long_legend_does_not_shrink_the_plot(self):
        import warnings

        many = tempfile.mkdtemp()
        os.makedirs(os.path.join(many, "SAXS", "Averaged"))
        q = np.linspace(0.005, 0.9, 100)
        stems = [f"Slongsamplename_00028_{i:05d}" for i in range(1, 46)]
        for i, stem in enumerate(stems):
            np.savetxt(os.path.join(many, "SAXS", "Averaged", stem + ".dat"),
                       np.column_stack([q, (1 + 0.01 * i) / (1 + (q / 0.05) ** 3), 0.01 * q]))
        self.assertTrue(self.tab.load_folder(many))
        self.tab._legend_check.setChecked(False)
        self.tab.set_checked(stems)
        self.tab.plot.canvas.draw()
        without = self.tab.plot.axes.get_position().bounds
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            self.tab._legend_check.setChecked(True)
            self.tab.plot.canvas.draw()
        bounds = self.tab.plot.axes.get_position().bounds
        self.assertEqual(bounds[3], without[3])                          # height unchanged
        np.testing.assert_allclose(bounds, without, atol=1e-3)           # layout rounding only
        self.assertFalse(self.tab.plot.legend.get_in_layout())
        self.assertFalse([w for w in caught if "collapsed" in str(w.message)])
        texts = [t.get_text() for t in self.tab.plot.legend.get_texts()]
        self.assertLessEqual(len(texts), 40)
        self.assertEqual(len(texts), 40)
        self.assertEqual(texts[-1], "... and 6 more")                  # 45 shots: 39 + 6

    def test_legend_has_one_entry_per_shot(self):
        self.tab.load_log(self.log)
        self.tab.set_checked(["Stest239_00028_00001", "Stest239_00028_00002"])
        texts = [t.get_text() for t in self.tab.plot.legend.get_texts()]
        self.assertEqual(texts, ["Stest239_00028_00001", "Stest239_00028_00002"])
        self.assertEqual(len(self.tab.plotted), 4)          # WAXS still plotted

    def test_nearest_line_picks_the_closest_curve(self):
        from pybiosaxsmat.oned.panel import nearest_line

        self.tab.load_log(self.log)
        self.tab.set_checked(["Stest239_00028_00001", "Stest239_00028_00003"])
        self.tab.plot.canvas.draw()
        line = self.tab.plot.lines["Stest239_00028_00003"]
        x, y = self.tab.plot.axes.transData.transform(line.get_xydata()[40])
        self.assertEqual(nearest_line(self.tab.plot.lines, x, y + 2), "Stest239_00028_00003")
        self.assertEqual(nearest_line(self.tab.plot.lines, x, y + 500), "")

    def test_right_click_removes_the_shot_saxs_and_waxs(self):
        self.tab.load_log(self.log)
        self.tab.set_checked(["Stest239_00028_00001", "Stest239_00028_00002",
                              "Stest239_00028_00003"])
        self.tab.plot.canvas.draw()
        self._click("Wtest239_00028_00003", button=3)     # right-click its WAXS curve
        self.assertNotIn("Stest239_00028_00003", self.tab.plotted)
        self.assertNotIn("Wtest239_00028_00003", self.tab.plotted)
        self.assertEqual(self.tab.checked_shots()["Stest239_00028"],
                         ["Stest239_00028_00001", "Stest239_00028_00002"])
        self._click("Stest239_00028_00001", button=1)     # left-click only identifies
        self.assertIn("Stest239_00028_00001", self.tab.plotted)
        self.assertIn("Stest239_00028_00002", self.tab.plotted)
        # Shots 1 and 2 hold identical data, so they lie on top of each other;
        # the click names the top one.
        self.assertIn(self.tab._picked, ("Stest239_00028_00001", "Stest239_00028_00002"))

    def test_right_click_removes_averages_and_extra_files_from_the_plot(self):
        self.tab.load_log(self.log)
        self.tab.set_checked(["Sbuffer_00029_00001", "Sbuffer_00029_00002"])
        written = self.tab.average_checked()
        self.tab.add_extra(written[0])
        self.tab.plot.canvas.draw()
        self._click("Wbuffer_00029.avg", button=3, offset_px=(0, 0))
        self.assertNotIn("Wbuffer_00029.avg", self.tab.plotted)
        self.assertIn("Sbuffer_00029.avg", self.tab.plotted)
        self.assertTrue(os.path.exists(written[1]))         # file on disk untouched
        extra = [label for label in self.tab.plotted if label == "Sbuffer_00029"][0]
        self.tab.remove_curve(extra)
        self.assertEqual(self.tab.extras, [])

    def test_clicks_are_ignored_off_curves_and_in_zoom_mode(self):
        self.tab.load_log(self.log)
        self.tab.set_checked(["Stest239_00028_00001"])
        self.tab.plot.canvas.draw()
        self._click("Stest239_00028_00001", button=3, offset_px=(0, 400))   # far away
        self.assertIn("Stest239_00028_00001", self.tab.plotted)
        self.tab.plot.toolbar.zoom()                                         # zoom mode on
        self._click("Stest239_00028_00001", button=3)
        self.assertIn("Stest239_00028_00001", self.tab.plotted)
        self.tab.plot.toolbar.zoom()


    # -- zoom kept while choosing q1/q2; merge dialog ------------------------

    def _zoom_to_overlap(self):
        ax = self.tab.plot.axes
        self.tab.plot.canvas.draw()
        ax.set_xlim(0.55, 0.95)              # what the user does with the zoom tool
        ax.set_ylim(0.01, 0.05)
        return (ax.get_xlim(), ax.get_ylim())

    def test_changing_q1_q2_keeps_the_zoom(self):
        self.tab.load_log(self.log)
        self.tab.set_checked(["Stest239_00028_00001"])
        self.tab._show_q_check.setChecked(True)
        zoom = self._zoom_to_overlap()
        lines_before = dict(self.tab.plot.lines)
        self.tab._q1_spin.setValue(0.65)
        self.tab._q2_spin.setValue(0.85)
        ax = self.tab.plot.axes
        self.assertEqual((ax.get_xlim(), ax.get_ylim()), zoom)
        self.assertEqual(list(self.tab.plot.q_lines[0].get_xdata()), [0.65, 0.65])
        self.assertEqual(self.tab.plot.lines, lines_before)          # no redraw at all
        self.tab._show_q_check.setChecked(False)
        self.assertFalse(self.tab.plot.q_lines[0].get_visible())
        self.assertEqual((ax.get_xlim(), ax.get_ylim()), zoom)

    def test_redraws_keep_the_zoom_until_home_or_a_new_style(self):
        self.tab.load_log(self.log)
        self.tab.set_checked(["Stest239_00028_00001"])
        zoom = self._zoom_to_overlap()
        self.tab.set_checked(["Stest239_00028_00002"])                # a redraw
        ax = self.tab.plot.axes
        self.assertEqual((ax.get_xlim(), ax.get_ylim()), zoom)
        self.tab.plot.toolbar.home()                                  # Home: full view
        self.assertEqual((ax.get_xlim(), ax.get_ylim()), self.tab.plot._auto_view)
        self._zoom_to_overlap()
        self.tab._style_box.setCurrentText("linear")                  # new style: full view
        self.assertEqual((ax.get_xlim(), ax.get_ylim()), self.tab.plot._auto_view)

    def test_hidden_q_lines_do_not_stretch_the_view(self):
        self.tab.load_log(self.log)
        self.tab._show_waxs.setChecked(False)
        self.tab._q1_spin.setValue(2.0)                    # beyond the SAXS data (q <= 0.9)
        self.tab.set_checked(["Stest239_00028_00001"])
        self.assertLess(self.tab.plot.axes.get_xlim()[1], 1.5)

    def test_merge_dialog_select_all_and_pairs(self):
        from pybiosaxsmat.oned.panel import SELECTION_STYLE
        from pybiosaxsmat.viewer.qtcompat import QtCore as C
        from pybiosaxsmat.viewer.qtcompat import QtWidgets as W

        self.tab.load_log(self.log)
        self.tab.set_checked(["Stest239_00028_00001", "Stest239_00028_00002",
                              "Sbuffer_00029_00001"])
        self.tab.average_checked()
        self.tab._fix_beta.setChecked(False)

        def inspect_and_select_all():
            dialog = self.tab.merge_dialog
            listing = self.tab.merge_dialog_list
            self.assertEqual(listing.styleSheet(), SELECTION_STYLE)
            select_all = [b for b in dialog.findChildren(W.QPushButton) if b.text() == "Select all"][0]
            select_all.click()
            self.assertEqual(len(listing.selectedItems()), listing.count())
            dialog.reject()

        C.QTimer.singleShot(0, inspect_and_select_all)
        self.tab.merge_two_curves_dialog()

        labels = ["Stest239_00028.avg", "Wtest239_00028.avg", "Sbuffer_00029.avg",
                  "Wbuffer_00029.avg", "Stest239_00028_00001"]
        written = self.tab.merge_selected_curves(labels)
        self.assertEqual(sorted(os.path.basename(p) for p in written),
                         ["Sbuffer_00029_merged.dat", "Stest239_00028_merged.dat"])
        self.assertIn("No S/W twin, not merged: Stest239_00028_00001",
                      self.tab.messages.toPlainText())


    def test_merge_ticked_shots_individually(self):
        from oned_data import ALPHA, truth
        from pybiosaxsmat.oned import read_curve

        self.tab.load_log(self.log)
        shots = ["Stest239_00028_00001", "Stest239_00028_00002", "Sbuffer_00029_00001"]
        self.tab.set_checked(shots + ["Ppe_00030_00001"])
        self.tab.set_default_q_range()
        self.tab._fix_beta.setChecked(False)               # the synthetic data has beta
        written = self.tab.merge_checked_individually()
        merged_dir = os.path.join(self.root, "SWAXS", "Merged")
        self.assertEqual(sorted(written), sorted(
            os.path.join(merged_dir, "SW" + stem[1:] + ".dat") for stem in shots))
        merged = read_curve(os.path.join(merged_dir, "SWtest239_00028_00001.dat"))
        np.testing.assert_allclose(merged.intensity, truth(merged.q), rtol=2e-3)
        self.assertIn("PE measurement", self.tab.messages.toPlainText())
        self.assertIn("α over 3 shots", self.tab.messages.toPlainText())
        self.assertAlmostEqual(self.tab._alpha_spin.value(), ALPHA, places=2)
        with open(os.path.join(merged_dir, "SWAXS_merging.txt")) as handle:
            self.assertEqual(len(handle.read().splitlines()), 1 + 3)   # header + 3 shots
        # Plotted in the shot's own colour (not all black), on top of the shot.
        line = self.tab.plot.lines["SWtest239_00028_00001"]
        self.assertNotEqual(line.get_color(), "black")
        self.assertEqual(line.get_color(), self.tab.plot.lines["Stest239_00028_00001"].get_color())
        # Right-click removes it from the plot like other curves.
        self.tab.remove_curve("SWtest239_00028_00001")
        self.assertNotIn("SWtest239_00028_00001", self.tab.plotted)
        self.assertIn("Stest239_00028_00001", self.tab.plotted)

    def test_individual_merge_reports_missing_waxs(self):
        self.tab.load_log(self.log)
        os.remove(os.path.join(self.root, "WAXS", "Averaged", "Wbuffer_00029_00002.dat"))
        self.tab.set_checked(["Sbuffer_00029_00001", "Sbuffer_00029_00002"])
        written = self.tab.merge_checked_individually()
        self.assertEqual([os.path.basename(p) for p in written], ["SWbuffer_00029_00001.dat"])
        self.assertIn("Sbuffer_00029_00002: SAXS or WAXS file missing, skipped",
                      self.tab.messages.toPlainText())


    def test_messages_panel_keeps_a_coloured_history(self):
        from pybiosaxsmat.viewer.qtcompat import QtCore as C
        from pybiosaxsmat.viewer.qtcompat import QtWidgets as W

        box = self.tab.messages
        self.assertTrue(box.isReadOnly())
        self.assertEqual(box.parentWidget().title(), "Messages")
        self.assertGreaterEqual(box.minimumHeight(), 6 * box.fontMetrics().lineSpacing())
        self.assertTrue(box.textInteractionFlags() & C.Qt.TextInteractionFlag.TextSelectableByMouse)

        self.tab.load_log(self.log)
        os.remove(os.path.join(self.root, "WAXS", "Averaged", "Wbuffer_00029_00002.dat"))
        self.tab.set_checked(["Stest239_00028_00001", "Sbuffer_00029_00002",
                              "Ppe_00030_00001"])
        self.tab.average_checked()
        self.tab._q1_spin.setValue(0.89)                   # too narrow: the fit fails
        self.tab._q2_spin.setValue(0.895)
        self.tab.merge_checked_individually()

        text = box.toPlainText()
        self.assertIn("Average ticked shots", text)        # history: both runs kept,
        self.assertIn("Merge ticked shots individually", text)   # in order
        self.assertLess(text.index("Average ticked shots"), text.index("Merge ticked shots"))
        self.assertRegex(text, r"\d\d:\d\d:\d\d — Average ticked shots")
        html = box.toHtml()
        self.assertIn("#c86400", html)                     # orange: skipped / PE
        self.assertIn("#c8281e", html)                     # red: failed fit
        orange = html[html.index("#c86400"):][:200]
        self.assertTrue("PE measurement" in orange or "missing" in orange)

        clear = [b for b in box.parentWidget().findChildren(W.QPushButton) if b.text() == "Clear"][0]
        clear.click()
        self.assertEqual(box.toPlainText(), "")

    def test_messages_are_escaped(self):
        self.tab._report("Test", [("ok", "a <b>tag</b> & more")])
        self.assertIn("a <b>tag</b> & more", self.tab.messages.toPlainText())


@unittest.skipUnless(HAVE_GUI, "PyQt6 not installed")
class TestSubtractTab(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pybiosaxsmat.viewer.qtcompat import QtWidgets as W

        cls.app = W.QApplication.instance() or W.QApplication([])

    def setUp(self):
        from pybiosaxsmat.app import MainWindow
        from pybiosaxsmat.oned import Curve, write_curve

        self.root = tempfile.mkdtemp()
        self.q = np.linspace(0.01, 0.5, 60)
        self.samples = []
        for index in range(3):
            path = os.path.join(self.root, f"sample{index}.dat")
            write_curve(path, Curve(self.q, 5.0 + index + self.q, np.full(60, 0.1), "s"), [])
            self.samples.append(path)
        self.background = os.path.join(self.root, "buffer.dat")
        write_curve(self.background, Curve(self.q, 4.0 + self.q, np.full(60, 0.1), "b"), [])
        self.window = MainWindow()
        self.window.show()
        self.tab = self.window.subtract
        self.window.tabs.setCurrentWidget(self.tab)
        self.app.processEvents()

    def tearDown(self):
        self.window.close()
        self.window.deleteLater()
        self.app.processEvents()

    def test_load_pairs_plot_and_save(self):
        from pybiosaxsmat.oned import read_curve

        self.assertEqual(self.tab.load_samples(self.samples), 3)
        self.tab.set_background_for_all(self.background)
        self.assertEqual(self.tab.active_rows(), [0, 1, 2])
        kinds = [label for label in self.tab.plotted]
        self.assertEqual(len(kinds), 9)  # sample, background, subtracted per row
        self.tab.alpha_spins[1].setValue(0.5)
        self.tab.beta_spins[1].setValue(0.25)
        written = self.tab.save_all()
        self.assertEqual(len(written), 3)
        self.assertEqual(written[1], os.path.join(self.root, "sample1_bsub.dat"))
        result = read_curve(written[1])
        np.testing.assert_allclose(result.intensity, 6.0 + self.q - 0.5 * (4.0 + self.q) - 0.25,
                                   rtol=1e-5)
        with open(written[1], encoding="utf-8") as handle:
            text = handle.read()
        self.assertIn("sample1.dat", text)
        self.assertIn("buffer.dat", text)
        self.assertIn("alpha : 0.500000", text)
        self.assertIn("beta : 0.25", text)
        self.assertIn("sample1_bsub.dat", self.tab.messages.toPlainText())

    def test_output_folder_and_untick(self):
        out = tempfile.mkdtemp()
        self.tab.load_samples(self.samples[:2])
        self.tab.set_background_for_all(self.background)
        self.tab._folder_edit.setText(out)
        self.tab._on_curve_remove("[1] anything")
        self.assertEqual(self.tab.active_rows(), [1])
        written = self.tab.save_all()
        self.assertEqual(written, [os.path.join(out, "sample1_bsub.dat")])

    def test_scaled_background_only_for_one_pair_and_slider(self):
        self.tab.load_samples(self.samples[:1])
        self.tab.set_background_for_all(self.background)
        self.tab.table.selectRow(0)
        self.assertTrue(self.tab._show_scaled.isEnabled())
        self.tab._show_scaled.setChecked(True)
        self.assertTrue(any("×" in label for label in self.tab.plotted))
        self.tab.slider.setValue(self.tab.slider.maximum())
        self.assertAlmostEqual(self.tab.alpha(0), 1.2)
        self.tab.load_samples(self.samples[1:2])
        self.tab.set_background_for_all(self.background)
        self.assertFalse(self.tab._show_scaled.isEnabled())
        self.assertFalse(any("×" in label for label in self.tab.plotted))

    def test_slider_labels_line_up_with_the_handle(self):
        """0.8 / 0.9 / 1.0 / 1.1 / 1.2 are centred on the handle at those values."""
        from pybiosaxsmat.oned.subtract_panel import SLIDER_LABELS, slider_value_x

        for width in (300, 520):
            self.tab.slider.parentWidget().setFixedWidth(width)
            self.app.processEvents()
            scale = self.tab.slider_scale
            self.assertEqual(scale.width(), self.tab.slider.width())
            rects = scale.label_rects()
            self.assertEqual([text for text, _r in rects], ["0.8", "0.9", "1.0", "1.1", "1.2"])
            for value, (text, rect) in zip(SLIDER_LABELS, rects):
                handle = slider_value_x(self.tab.slider, self.tab.slider_position(value))
                self.assertGreaterEqual(rect.left(), 0)
                self.assertLessEqual(rect.right(), scale.width() + 0.5)
                if 0.8 < value < 1.2:            # the end labels may be pushed inside the widget
                    self.assertAlmostEqual(rect.center().x(), handle, delta=1.0, msg=text)
                else:
                    self.assertTrue(rect.left() - 1 <= handle <= rect.right() + 1, text)
            self.assertLess(rects[0][1].center().x(), rects[2][1].center().x())

    def test_save_with_nothing_warns_and_too_many_samples(self):
        self.assertEqual(self.tab.save_all(), [])
        self.assertIn("No row", self.tab.messages.toPlainText())
        self.assertEqual(self.tab.table.rowCount(), 20)
        self.assertEqual(self.tab.load_samples(self.samples * 8), 20)
        self.assertIn("not loaded", self.tab.messages.toPlainText())
        self.tab.clear_all()
        self.assertEqual(self.tab.active_rows(), [])


@unittest.skipUnless(HAVE_GUI, "PyQt6 not installed")
class TestBatchTab(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        from pybiosaxsmat.viewer.qtcompat import QtWidgets as W

        cls.app = W.QApplication.instance() or W.QApplication([])

    def setUp(self):
        sys.path.insert(0, os.path.dirname(__file__))
        from batch_data import make_series
        from pybiosaxsmat.app import MainWindow

        self.root = make_series(tempfile.mkdtemp())
        self.window = MainWindow()
        self.window.show()
        self.tab = self.window.batch
        self.window.tabs.setCurrentWidget(self.tab)
        self.tab.set_root(self.root)
        self.tab.guinier_check.setChecked(False)
        self.tab.pddf_check.setChecked(False)
        self.tab.report_edit.setText("gui.docx")
        self.tab.figures_check.setChecked(True)          # remembered settings from another test
        self.app.processEvents()

    def tearDown(self):
        self.tab.wait()
        self.window.close()
        self.window.deleteLater()
        self.app.processEvents()

    def test_default_folders_and_sequence_label(self):
        self.assertEqual(self.tab.saxs_edit.text(), os.path.join(self.root, "SAXS", "Averaged"))
        self.assertEqual(self.tab.processed_edit.text(), os.path.join(self.root, "Processed"))
        self.tab.serials_edit.setText("1:3;5")
        self.assertIn("4 serial(s): 1, 2, 3, 5", self.tab.sequence_label.text())
        self.tab.serials_edit.setText("1-x")
        self.assertIn("cannot read", self.tab.sequence_label.text())
        self.assertAlmostEqual(self.tab.settings().pddf_q_max, 0.35)
        self.tab.pddf_qmax_spin.setValue(0.3)
        self.assertAlmostEqual(self.tab.settings().pddf_q_max, 0.3)

    def test_parallel_run_without_figures(self):
        from pybiosaxsmat.batch.pipeline import default_workers

        self.assertGreaterEqual(default_workers(), 1)
        self.tab.figures_check.setChecked(False)
        self.tab.workers_spin.setValue(2)
        settings = self.tab.settings()
        self.assertFalse(settings.save_figures)
        self.assertEqual(settings.workers, 2)
        self.tab.serials_edit.setText("1-5")
        self.assertTrue(self.tab.start())
        self.assertTrue(self.tab.wait())
        self.assertEqual([r.serial1 for r in self.tab.results], [1, 2, 3, 4, 5])
        self.assertEqual(self.tab.table.rowCount(), 5)
        text = self.tab.messages.toPlainText()
        self.assertIn("parallel, 2 processes: 2 background(s) first, then 3 sample(s)", text)
        self.assertIn("figures not saved", text)
        processed = os.path.join(self.root, "Processed")
        self.assertFalse([n for n in os.listdir(processed) if n.endswith(".png")])
        self.tab.table.selectRow(1)
        self.assertIn("not saved", self.tab.figure_label.text())

    def test_preview_lists_roles_and_backgrounds(self):
        self.tab.serials_edit.setText("2, 1-5")
        rows = self.tab.preview()
        self.assertEqual([r[2] for r in rows], ["sample", "background", "sample", "background", "sample"])
        self.assertEqual(rows[0][5], "(none)")
        self.assertEqual(rows[2][5], "Sbuf1_00001")
        self.assertEqual(self.tab.table.rowCount(), 5)
        self.assertIn("no background before it", self.tab.messages.toPlainText())

    def test_run_fills_table_figures_and_report(self):
        self.tab.serials_edit.setText("1-5")
        self.assertTrue(self.tab.start())
        self.assertTrue(self.tab.wait())
        self.assertEqual(self.tab.table.rowCount(), 5)
        self.assertEqual(self.tab.table.item(1, 4).text(), "3")       # outlier serial2
        self.assertEqual(self.tab.table.item(4, 5).text(), "Sbkg2_00004")
        # followed the run: the last serial is shown
        self.assertEqual(self.tab.table.currentRow(), 4)
        self.assertTrue(self.tab.figure_label.path.endswith("SbsaC_00005_avg.png"))
        self.assertTrue(self.tab.figure_window.isVisible())         # opened for the first sample
        self.assertTrue(self.tab.figure_window.subtraction.path.endswith("SbsaC_00005_bsub.png"))
        self.tab.table.selectRow(1)
        self.app.processEvents()
        self.assertEqual(self.tab.figure_box.count(), 2)            # SAXS and WAXS averaging, in the tab
        self.assertTrue(self.tab.figure_label.path.endswith("SlysA_00002_avg.png"))
        self.assertTrue(self.tab.figure_window.subtraction.path.endswith("SlysA_00002_bsub.png"))
        self.assertEqual(self.tab.figure_window.analysis.path, "")  # ATSAS off in this test
        self.tab.table.selectRow(0)                                  # a background: no subtraction
        self.app.processEvents()
        self.assertEqual(self.tab.figure_window.subtraction.path, "")
        report = os.path.join(self.root, "Processed", "gui.docx")
        self.assertEqual(self.tab.last_run.report_path, report)
        self.assertTrue(os.path.isfile(report))
        self.assertIn("Batch finished", self.tab.messages.toPlainText())
        self.assertTrue(self.tab.run_button.isEnabled())

    def test_closed_figure_window_is_not_reopened_and_follow_off(self):
        self.tab.figure_window.show()
        self.tab.figure_window.close()
        self.tab.follow_check.setChecked(False)
        self.tab._window_closed_by_user = True
        self.tab.serials_edit.setText("1,2")
        self.tab.start()
        self.tab._window_closed_by_user = True       # start() resets it; the user closes it again
        self.tab.wait()
        self.assertFalse(self.tab.figure_window.isVisible())
        self.assertEqual(self.tab.table.currentRow(), 0)              # not following: first row only
        self.tab.show_figure_window()
        self.assertTrue(self.tab.figure_window.isVisible())
        self.tab.figure_window.close()

    def test_bad_inputs_are_reported(self):
        self.tab.serials_edit.setText("")
        self.assertFalse(self.tab.start())
        self.tab.serials_edit.setText("1")
        self.tab.saxs_edit.setText(os.path.join(self.root, "nowhere"))
        self.assertFalse(self.tab.start())
        self.assertIn("SAXS folder not found", self.tab.messages.toPlainText())
        self.tab.atsas_edit.setText(os.path.join(self.root, "noatsas"))
        self.assertFalse(self.tab.test_atsas())
        self.assertIn("not found", self.tab.messages.toPlainText())

    def test_missing_atsas_skips_analysis_but_runs(self):
        self.tab.guinier_check.setChecked(True)
        self.tab.atsas_edit.setText(os.path.join(self.root, "noatsas"))
        self.tab.serials_edit.setText("1,2")
        self.assertTrue(self.tab.start())
        self.tab.wait()
        self.assertIn("Guinier and P(r) are skipped", self.tab.messages.toPlainText())
        self.assertEqual(self.tab.table.rowCount(), 2)


@unittest.skipUnless(HAVE_GUI, "PyQt6 not installed")
class TestSecTab(unittest.TestCase):
    """The SEC-SAXS tab on synthetic data (tests/sec_data.py)."""
    @classmethod
    def setUpClass(cls):
        from pybiosaxsmat.viewer.qtcompat import QtWidgets as W

        cls.app = W.QApplication.instance() or W.QApplication([])

    def setUp(self):
        import sec_data as sd
        from pybiosaxsmat.model.session import Session
        from pybiosaxsmat.sec.panel import SecPanel

        self.sd = sd
        self.root = tempfile.mkdtemp()
        self.folder = sd.make_sec(self.root)
        self.uv = sd.make_uv(os.path.join(self.root, "run.asc"))
        self.tab = SecPanel(Session())
        self.tab.set_root(self.root)
        self.tab.serial_spin.setValue(sd.SERIAL1)

    def tearDown(self):
        import shutil

        self.tab.wait()
        self.tab.close()
        shutil.rmtree(self.root, ignore_errors=True)

    def integrate(self):
        self.assertTrue(self.tab.start_integration())
        self.assertTrue(self.tab.wait())
        self.assertIsNotNone(self.tab.iq)
        return self.tab.iq

    def text(self):
        return self.tab.messages.toPlainText()

    def test_background_subtraction_layout(self):
        """Background and Sample share one row, each about half as wide; the
        alpha / beta labels sit right next to their values."""
        from PyQt6 import QtWidgets as W

        self.tab.plots.setCurrentIndex(2)
        self.tab.resize(1400, 900)
        self.tab.show()
        self.app.processEvents()
        bkg, sample = self.tab.bkg_box, self.tab.sample_box
        box = bkg.parentWidget()
        self.assertEqual(bkg.geometry().center().y(), sample.geometry().center().y())
        self.assertLess(bkg.geometry().right(), sample.geometry().left())
        self.assertLess(bkg.width(), box.width() / 2)
        self.assertLessEqual(abs(bkg.width() - sample.width()), 4)
        labels = {label.text(): label for label in box.findChildren(W.QLabel)}
        for name, spin in (("α", self.tab.alpha_spin), ("β", self.tab.beta_spin)):
            gap = spin.geometry().left() - labels[name].geometry().right()
            self.assertLess(gap, 12, name)
        self.assertLess(self.tab.alpha_spin.geometry().right(), self.tab.beta_spin.geometry().left())

    def test_default_folders_and_integration_writes_iqarea(self):
        self.assertEqual(self.tab.saxs_edit.text(), self.folder)
        self.assertEqual(self.tab.result_edit.text(), os.path.join(self.root, "Processed", "SEC"))
        iq = self.integrate()
        self.assertEqual((iq.outliers, iq.missing), ([self.sd.OUTLIER_FRAME], [self.sd.MISSING_FRAME]))
        path = os.path.join(self.root, "Processed", "SEC", f"IqArea_vs_N_{self.sd.TEMPLATE}.dat")
        self.assertTrue(os.path.isfile(path))
        self.assertEqual(iq.path, path)
        self.assertIn("Outliers (outside the cut-off): 37", self.text())
        self.assertIn("298 good frames", self.tab.series_label.text())
        ax = self.tab.area_page.figure.axes[0]
        self.assertEqual(len(ax.lines[0].get_xdata()), 298)

    def test_drag_sets_the_selected_row_or_a_baseline_zone(self):
        self.integrate()
        self.tab._on_span(140.2, 160.7)                  # no row selected: nothing set
        self.assertIn("Select a row", self.text())
        self.tab.range_table.selectRow(2)
        self.tab._on_span(140.2, 160.7)
        spec = self.tab.ranges()[2]
        self.assertEqual((spec["use"], spec["first"], spec["last"]), (True, 141, 160))
        self.assertEqual(self.tab.range_table.item(2, 5).text(), "20")
        ax = self.tab.area_page.figure.axes[0]
        ax.set_xlim(100, 200)                             # a zoom survives range changes
        self.tab.drag_box.setCurrentIndex(2)
        self.tab._on_span(225, 275)
        self.assertEqual(self.tab.zones()[1], (225, 275))
        self.assertEqual(ax.get_xlim(), (100, 200))
        self.tab.area_page.toolbar.zoom()                 # zoom mode owns the mouse
        self.tab._on_span(10, 20)
        self.assertEqual(self.tab.zones()[1], (225, 275))
        self.tab.area_page.toolbar.zoom()

    def test_baseline_and_averaging_write_files(self):
        sd = self.sd
        self.integrate()
        for row, (first, last) in enumerate((sd.ZONE1, sd.ZONE2, (145, 155))):
            self.tab.set_range(row, first, last)
        self.assertTrue(self.tab.zones_from_buffers())
        self.assertEqual(self.tab.zones(), (sd.ZONE1, sd.ZONE2))
        self.assertTrue(self.tab.fit_baseline_clicked())
        self.assertTrue(self.tab.apply_baseline_check.isChecked())
        self.assertAlmostEqual(self.tab.baseline.dsc, sd.DSC, delta=2e-5)
        self.assertEqual(len(self.tab.area_page.figure.axes[0].lines), 3)   # data, fit, corrected
        written = self.tab.average_ranges()
        names = [os.path.basename(a.path) for a in written]
        self.assertEqual(names, ["Sprot_bkg1_00012.avg", "Sprot_bkg2_00012.avg", "Sprot_peak1_00012.avg"])
        with open(written[0].path) as handle:
            self.assertIn(f"[{self.tab.baseline.dsc:.3E}, {sd.J0}]", handle.read())
        self.assertNotIn(sd.OUTLIER_FRAME, written[0].frames)
        self.assertEqual(self.tab.range_table.item(2, 6).text(), "Sprot_peak1_00012.avg")
        self.assertEqual(len(self.tab.curves_page.figure.axes[0].lines), 3)
        self.tab.apply_baseline_check.setChecked(False)
        plain = self.tab.average_ranges()
        with open(plain[0].path) as handle:
            self.assertIn("[0.000E+00, 0]", handle.read())

    def test_load_iqarea_finds_the_frames_when_the_header_folder_is_gone(self):
        from pybiosaxsmat.sec.series import write_iqarea

        iq = self.integrate()
        iq.data_folder = os.path.join(self.root, "moved", "SAXS", "Averaged")
        other = os.path.join(self.root, "elsewhere", f"IqArea_vs_N_{iq.template}.dat")
        write_iqarea(other, iq)
        self.tab.series = None
        self.tab.serial_spin.setValue(1)
        self.assertTrue(self.tab.load_iqarea(other))
        self.assertEqual(self.tab.serial_spin.value(), self.sd.SERIAL1)
        self.assertEqual(self.tab.result_edit.text(), os.path.dirname(other))
        self.assertIsNotNone(self.tab.series)
        self.assertIn("Data folder in the file not found", self.text())
        self.tab.set_range(2, 145, 155)
        self.assertEqual(len(self.tab.average_ranges()), 1)
        self.assertTrue(os.path.isfile(os.path.join(os.path.dirname(other), "Sprot_peak1_00012.avg")))

    def test_uv_overlay_period_align_and_settings_file(self):
        from pybiosaxsmat.model.session import Session
        from pybiosaxsmat.sec.panel import SecPanel

        sd = self.sd
        self.integrate()
        self.assertEqual(self.tab.load_uv([self.uv]), 2)
        self.assertEqual([t.name for t in self.tab.checked_traces()], ["UV1_260nm"])
        self.assertTrue(self.tab.period_from_files())
        self.assertAlmostEqual(self.tab.period_spin.value(), sd.PERIOD, delta=0.01)
        self.tab.flow_spin.setValue(0.4)
        for key, (low, high) in {"x": (1.0, 3.0)}.items():
            self.tab.limit_spins[key][0].setValue(low)
            self.tab.limit_spins[key][1].setValue(high)
        self.tab.limit_spins["uv"][0].setValue(5.0)        # min > max: that axis stays automatic
        self.tab.limit_spins["uv"][1].setValue(1.0)
        self.tab.apply_limits()
        self.assertEqual(self.tab._uv_axes.get_xlim(), (1.0, 3.0))
        self.assertTrue(self.tab.align_at_peak())          # the 0.3 mL spike is off screen
        period = self.tab.period_spin.value()
        self.assertAlmostEqual(self.tab.delay_spin.value(), 2.0 * 60 / 0.4 - 150 * period, delta=2 * period)
        ax2 = self.tab._saxs_axes
        volume = ax2.lines[0].get_xdata()[np.argmax(ax2.lines[0].get_ydata())]
        self.assertAlmostEqual(volume, 2.0, delta=0.03)
        self.tab.set_range(2, 145, 155)
        path = os.path.join(self.root, "settings.json")
        self.assertTrue(self.tab.save_session(path))
        again = SecPanel(Session())
        self.assertTrue(again.load_session(path))
        self.assertEqual(again.ranges(), self.tab.ranges())
        self.assertAlmostEqual(again.delay_spin.value(), self.tab.delay_spin.value(), places=2)
        self.assertEqual(len(again.uv_traces), 2)
        self.assertEqual(len(again.iq), 298)
        self.assertEqual(again._uv_axes.get_xlim(), (1.0, 3.0))
        again.close()

    def test_wavelength_choice_follows_the_molecule(self):
        self.tab.load_uv([self.uv])
        names = lambda: [t.name for t in self.tab.checked_traces()]  # noqa: E731
        self.assertEqual((self.tab.wavelength(), names()), (260, ["UV1_260nm"]))   # RNA is the default
        self.tab.molecule_box.setCurrentIndex(self.tab.molecule_box.findData("protein"))
        self.assertEqual((self.tab.wavelength(), names()), (280, ["UV2_280nm"]))
        self.tab.wavelength_box.setCurrentIndex(self.tab.wavelength_box.findData(0))
        self.assertEqual(names(), ["UV1_260nm", "UV2_280nm"])
        self.tab.molecule_box.setCurrentIndex(self.tab.molecule_box.findData("dsDNA"))
        self.assertEqual(names(), ["UV1_260nm"])
        self.assertFalse(self.tab.eps_spin.isEnabled())

    def align(self):
        """Integration, UV file, buffer/sample ranges, period from file times, peak alignment."""
        sd = self.sd
        self.integrate()
        self.tab.load_uv([self.uv])
        self.tab.set_range(0, *sd.ZONE1)
        self.tab.set_range(1, *sd.ZONE2)
        self.tab.set_range(2, 145, 155)
        self.assertTrue(self.tab.period_from_files())
        self.tab.flow_spin.setValue(0.4)
        self.tab.limit_spins["x"][0].setValue(1.0)          # skip the 0.3 mL spike
        self.tab.limit_spins["x"][1].setValue(3.0)
        self.tab.apply_limits()
        self.assertTrue(self.tab.align_at_peak())

    def test_coefficients_and_path_choices(self):
        tab = self.tab
        self.assertEqual((tab.coef_spin.value(), tab.coef_label.text()), (40.0, "at 260 nm"))
        for key, value in (("ssDNA", 33.0), ("dsDNA", 50.0), ("RNA", 40.0)):
            tab.molecule_box.setCurrentIndex(tab.molecule_box.findData(key))
            self.assertEqual(tab.coef_spin.value(), value)
        tab.coef_spin.setValue(42.0)                          # editable
        self.assertAlmostEqual(tab.conversion()[0], 0.042)
        tab.molecule_box.setCurrentIndex(tab.molecule_box.findData("protein"))
        self.assertEqual((tab.coef_spin.value(), tab.coef_label.text()), (0.0, "at 280 nm"))
        with self.assertRaises(ValueError):                   # not set yet
            tab.conversion()
        tab.eps_spin.setValue(10000)
        tab.mw_spin.setValue(15000)
        self.assertAlmostEqual(tab.coef_spin.value(), 1500.0)
        # Path: 2 mm (ÄKTAmicro) by default; presets set the value; another value shows "Other".
        self.assertEqual((tab.path_spin.value(), tab.path_box.currentText()), (2.0, "2 mm (ÄKTAmicro)"))
        tab.path_box.setCurrentIndex(tab.path_box.findData(10.0))
        self.assertEqual(tab.path_spin.value(), 10.0)
        tab.path_spin.setValue(3.0)
        self.assertEqual(tab.path_box.currentText(), "Other")

    def test_concentration_of_a_frame_range(self):
        from pybiosaxsmat.sec.concentration import mean_in_windows
        from pybiosaxsmat.sec.uv import frames_to_volume

        sd = self.sd
        self.align()
        self.assertEqual((self.tab.n_first_spin.value(), self.tab.n_last_spin.value()), (0, 0))
        self.assertIsNone(self.tab.estimate_concentration())
        self.assertIn("Type the frames N", self.text())
        self.tab.range_table.selectRow(2)
        self.tab._on_span(144.5, 155.2)                      # dragging a Sample row fills N
        self.assertEqual((self.tab.n_first_spin.value(), self.tab.n_last_spin.value()), (145, 155))
        r = self.tab.estimate_concentration()                # RNA, 260 nm, 2 mm
        self.assertEqual((r.tag, r.frame_range, r.n_uv), ("_peak1", (145, 155), 11))
        # By hand: each frame on the UV profile, baseline subtracted, averaged, then 40 µg/mL per A over 1 cm.
        trace = self.tab.concentration_trace(260)[0]
        v = frames_to_volume(np.arange(145, 156), self.tab.period_spin.value(), self.tab.delay_spin.value(), 0.4)
        base = mean_in_windows(trace, [tuple(frames_to_volume(z, self.tab.period_spin.value(),
                                                              self.tab.delay_spin.value(), 0.4))
                                       for z in (sd.ZONE1, sd.ZONE2)])[0]
        mau = np.mean(np.interp(v, trace.volume, trace.absorbance)) - base
        self.assertAlmostEqual(r.c_uv, mau / 1000 / 0.2 * 0.040, places=9)
        self.assertIsNotNone(r.c_saxs)
        self.assertIn("mean of the buffer ranges", self.text())
        self.assertEqual(self.tab.conc_table.rowCount(), 1)
        csv = os.path.join(self.tab.result_edit.text(), f"{sd.TEMPLATE}_concentration.csv")
        self.assertTrue(os.path.isfile(csv))
        # Typed N, another path: history grows, the CSV keeps both rows; c scales with 1/path.
        self.tab.set_n_range(148, 152)
        self.tab.path_box.setCurrentIndex(self.tab.path_box.findData(10.0))
        r2 = self.tab.estimate_concentration()
        self.assertEqual(r2.tag, "N 148–152")
        self.assertEqual(self.tab.conc_table.rowCount(), 2)
        with open(csv) as handle:
            self.assertEqual(sum(1 for line in handle if line.startswith(("_peak1,", "N 148"))), 2)
        # Protein from its sequence: 280 nm curve, µM given.
        self.tab.molecule_box.setCurrentIndex(self.tab.molecule_box.findData("protein"))
        self.assertIsNone(self.tab.estimate_concentration())
        self.tab.sequence_edit.setPlainText("MKWVTFISLLFLFSSAYS")
        self.assertTrue(self.tab.protein_from_sequence())
        self.assertEqual(self.tab.eps_spin.value(), 5500 + 1490)
        protein = self.tab.estimate_concentration()
        self.assertIn("UV2_280nm", self.text())
        self.assertTrue(self.tab.conc_table.item(2, 5).text())
        self.assertAlmostEqual(protein.c_uv / protein.uv_mau, self.tab.mw_spin.value() / 6990 / 1000 / 1.0,
                               places=9)
        # Settings file keeps the choices.
        from pybiosaxsmat.model.session import Session
        from pybiosaxsmat.sec.panel import SecPanel

        path = os.path.join(self.root, "c.json")
        self.assertTrue(self.tab.save_session(path))
        again = SecPanel(Session())
        again.load_session(path)
        self.assertEqual((again.molecule_box.currentData(), again.wavelength(), again.path_spin.value()),
                         ("protein", 280, 10.0))
        self.assertEqual((again.eps_spin.value(), again.n_first_spin.value(), again.n_last_spin.value()),
                         (6990, 148, 152))
        self.assertAlmostEqual(again.coef_spin.value(), self.tab.coef_spin.value(), places=2)
        self.assertEqual([t.name for t in again.checked_traces()], ["UV2_280nm"])
        again.close()

    def test_background_subtraction_panel(self):
        from pybiosaxsmat.oned.curves import read_curve

        sd = self.sd
        self.integrate()
        self.assertEqual(self.tab.bkg_box.count(), 0)
        self.tab.set_range(0, *sd.ZONE1)
        self.tab.set_range(1, *sd.ZONE2)
        self.tab.set_range(2, 145, 155)
        self.assertEqual(len(self.tab.average_ranges()), 3)
        # First *_bkg1 as background, first *_peak1 as sample; α = 1, β = 0.
        self.assertEqual(self.tab.bkg_box.currentText(), "Sprot_bkg1_00012.avg")
        self.assertEqual(self.tab.sample_box.currentText(), "Sprot_peak1_00012.avg")
        self.assertEqual((self.tab.alpha_spin.value(), self.tab.beta_spin.value()), (1.0, 0.0))
        path = self.tab.subtract_background()
        self.assertEqual(os.path.basename(path), "Sprot_peak1_00012_bsub.dat")
        self.assertEqual(os.path.dirname(path), self.tab.result_edit.text())
        sample, background, result = (read_curve(self.tab.sample_box.currentData()),
                                      read_curve(self.tab.bkg_box.currentData()), read_curve(path))
        np.testing.assert_allclose(result.intensity, sample.intensity - background.intensity, rtol=1e-6, atol=1e-12)
        labels = [line.get_label() for line in self.tab.curves_page.figure.axes[0].lines]
        self.assertIn("Sprot_peak1_00012_bsub.dat", labels)
        self.assertIn("Sprot_bkg1_00012.avg", labels)
        self.assertIn("Sprot_peak1_00012.avg", labels)
        # Choices can change: the second buffer, α 0.9, β 0.001; the list survives a refresh.
        self.tab.bkg_box.setCurrentIndex(self.tab.bkg_box.findText("Sprot_bkg2_00012.avg"))
        self.tab.alpha_spin.setValue(0.9)
        self.tab.beta_spin.setValue(0.001)
        self.tab.refresh_bsub_files()
        self.assertEqual(self.tab.bkg_box.currentText(), "Sprot_bkg2_00012.avg")
        path = self.tab.subtract_background()
        with open(path) as handle:
            text = handle.read()
        self.assertIn("Sprot_bkg2_00012.avg", text)
        self.assertIn("alpha : 0.900000", text)
        # A file from elsewhere can be chosen.
        other = os.path.join(self.root, "elsewhere.dat")
        with open(other, "w") as handle:
            handle.write("0.01 1 0.1\n0.02 1 0.1\n0.03 1 0.1\n")
        self.tab.set_bsub_file(self.tab.bkg_box, other)
        self.tab.refresh_bsub_files()
        self.assertEqual(self.tab.bkg_box.currentData(), other)
        labels = [line.get_label() for line in self.tab.curves_page.figure.axes[0].lines]
        self.assertIn("elsewhere.dat  (background)", labels)          # the choice is shown
        # After Clear plot, a subtraction shows its sample, background and result.
        self.tab.clear_averages()
        self.assertEqual(len(self.tab.curves_page.figure.axes[0].lines), 0)
        path = self.tab.subtract_background()
        lines = self.tab.curves_page.figure.axes[0].lines
        self.assertEqual([line.get_label() for line in lines],
                         ["elsewhere.dat  (background)", "Sprot_peak1_00012.avg  (sample)",
                          "Sprot_peak1_00012_bsub.dat"])
        self.assertEqual(lines[0].get_linestyle(), "--")
        self.assertGreater(lines[2].get_linewidth(), lines[1].get_linewidth())
        self.tab.clear_averages()
        self.assertEqual(len(self.tab.curves_page.figure.axes[0].lines), 0)

    def test_averaging_chooses_the_background_and_sample_just_averaged(self):
        from PyQt6 import QtCore as C

        sd = self.sd
        self.integrate()
        self.tab.set_range(0, *sd.ZONE1)
        self.tab.set_range(1, *sd.ZONE2)
        self.tab.set_range(2, 145, 155)
        self.tab.average_ranges()
        self.assertEqual(self.tab.bkg_box.currentText(), "Sprot_bkg1_00012.avg")
        # now only the second buffer and a second peak range: they become the choices
        self.tab.range_table.item(0, 0).setCheckState(C.Qt.CheckState.Unchecked)
        self.tab.range_table.item(2, 0).setCheckState(C.Qt.CheckState.Unchecked)
        self.tab.set_range(3, 140, 150)
        self.tab.average_ranges()
        self.assertEqual(self.tab.bkg_box.currentText(), "Sprot_bkg2_00012.avg")
        self.assertEqual(self.tab.sample_box.currentText(), "Sprot_peak2_00012.avg")
        labels = [line.get_label() for line in self.tab.curves_page.figure.axes[0].lines]
        self.assertIn("Sprot_bkg2_00012.avg", labels)
        self.assertIn("Sprot_peak2_00012.avg", labels)
        self.assertEqual(len(labels), len(set(labels)))                # averaged again: drawn once

    def test_errors_are_reported(self):
        self.assertIsNone(self.tab.estimate_concentration())
        self.assertEqual(self.tab.subtract_background(), "")
        self.assertIn("Choose a background and a sample", self.text())
        self.assertEqual(self.tab.average_ranges(), [])
        self.assertIn("Run or load a SAXS integration first", self.text())
        self.assertFalse(self.tab.fit_baseline_clicked())
        self.assertFalse(self.tab.align_at_peak())
        self.tab.serial_spin.setValue(99)
        self.assertFalse(self.tab.start_integration())
        self.assertIn("no files *_00099_*.dat", self.text())
        self.tab.serial_spin.setValue(self.sd.SERIAL1)
        self.tab.cut_high_spin.setValue(0.001)             # every frame above the cut-off
        self.assertTrue(self.tab.start_integration())
        self.tab.wait()
        self.assertIsNone(self.tab.iq)
        self.assertIn("outside the area cut-off", self.text())
        self.assertFalse(self.tab.load_iqarea(self.uv))


if __name__ == "__main__":
    unittest.main()


@unittest.skipUnless(HAVE_GUI, "PyQt6 not installed")
class TestTrTab(unittest.TestCase):
    """The TR-SAXS tab on synthetic data (tests/tr_data.py)."""
    @classmethod
    def setUpClass(cls):
        from pybiosaxsmat.viewer.qtcompat import QtWidgets as W

        cls.app = W.QApplication.instance() or W.QApplication([])

    def setUp(self):
        import tr_data as td
        from pybiosaxsmat.model.session import Session
        from pybiosaxsmat.tr.panel import TRPanel

        self.td = td
        self.root = tempfile.mkdtemp()
        self.folder, self.bkg = td.make_tr(self.root)
        self.tab = TRPanel(Session())
        self.tab.set_root(self.root)
        self.tab.autorg_check.setChecked(False)

    def tearDown(self):
        import shutil

        self.tab.wait()
        self.tab.close()
        shutil.rmtree(self.root, ignore_errors=True)

    def text(self):
        return self.tab.messages.toPlainText()

    def test_samples_listed_and_files_found(self):
        self.assertEqual(self.tab.data_edit.text(), self.folder)
        self.assertEqual(self.tab.result_edit.text(), os.path.join(self.root, "Processed", "TR"))
        items = [self.tab.sample_box.itemText(i) for i in range(self.tab.sample_box.count())]
        self.assertEqual(items, ["Sother", "Strial"])
        self.tab.sample_box.setEditText("trial")
        self.assertTrue(self.tab.serials_from_folder())
        self.assertEqual(self.tab.serial_edit.text(), "31:33, 35:37")
        self.tab.serial_edit.setText("31:37")
        self.tab.shots_spin.setValue(0)                        # 0 = as many as found
        self.assertTrue(self.tab.find_files())
        self.assertIn("6 injections × 12 shots", self.text())
        self.assertIn("No files for serial1 34", self.text())
        self.assertIn("36/9", self.text())
        self.assertEqual(self.tab.shots_spin.value(), 12)
        self.tab.serial_edit.setText("31-x")
        self.assertFalse(self.tab.find_files())

    def test_outlier_q_range_defaults(self):
        """Both the batch tab and the TR tab start at q 0.005-0.6 (user, 2026-12-05)."""
        from pybiosaxsmat.batch.panel import BatchPanel
        from pybiosaxsmat.model.session import Session

        self.assertEqual((self.tab.oq1_spin.value(), self.tab.oq2_spin.value()), (0.005, 0.6))
        batch = BatchPanel(Session())
        self.assertEqual((batch.q1_spin.value(), batch.q2_spin.value()), (0.005, 0.6))
        batch.close()

    def test_timing_follows_the_fields(self):
        # defaults: 18 µL, 8 mL/s -> 2.25 ms; arrival 152.25 ms, stop 167.25 ms
        self.assertEqual((self.tab.flow_spin.value(), self.tab.duration_spin.value(),
                          self.tab.delay_spin.value()), (8.0, 15.0, 150.0))
        self.assertEqual(self.tab.dead_label.text().split()[0], "2.250")
        self.assertTrue(self.tab.first_edit.text().startswith("[-50.00, -50.00, -50.00, -23.88, 40.00"))
        self.assertEqual(self.tab.shot_table.columnCount(), 4)
        self.assertEqual(self.tab.shot_table.horizontalHeaderItem(2).text(), "Reaction time (ms)")
        self.assertEqual(self.tab.shot_table.item(3, 2).text(), "-23.875")     # MATLAB: (-50 + 2.25) / 2
        self.assertEqual(self.tab.shot_table.item(3, 3).text(), "partial")
        self.assertEqual(self.tab.shot_table.item(3, 2).foreground().color().name(), "#c86400")
        self.assertFalse(self.tab.partial_label.isHidden())
        self.assertIn("shot 4 cover", self.tab.partial_label.text())
        # the MATLAB screenshot settings
        self.tab.duration_spin.setValue(100.0)
        self.tab.delay_spin.setValue(0.0)
        self.tab.flow_spin.setValue(4.0)
        self.assertTrue(self.tab.first_edit.text().startswith("[-22.75, 4.50, 7.25, 55.00"))
        self.tab.delay_spin.setValue(10.0)                    # arrival 14.5 ms: between shots 1 and 2
        self.assertTrue(self.tab.partial_label.isHidden())
        self.tab.delay_spin.setValue(0.0)
        self.tab.flow_spin.setValue(2.0)                       # dead time 9 ms
        self.assertTrue(self.tab.dead_label.text().startswith("9.000"))
        self.assertEqual(self.tab.shot_table.rowCount(), 20)
        self.assertEqual(self.tab.shot_table.item(1, 2).text(), "9.000")
        self.assertEqual(self.tab.shot_table.item(3, 3).text(), "stopped")
        self.tab.shots_spin.setValue(8)
        self.assertEqual(self.tab.shot_table.rowCount(), 8)

    def test_stopped_flow_table(self):
        from pybiosaxsmat.viewer.qtcompat import QtWidgets as W

        self.assertEqual(self.tab.check_flow_speed(), [0.0, 0.0, 8.0, 0.0])
        self.assertEqual(self.tab.sfa_table.item(0, 1).text(), "1000")
        self.assertEqual(self.tab.sfa_table.item(3, 3).text(), "60")
        self.assertEqual(self.tab.sfa_table.item(6, 3).text(), "8")
        self.assertEqual(self.tab.phase_box.currentIndex(), 2)             # Use: Phase3 by default
        self.assertTrue(self.tab.use_phase())
        self.assertEqual(self.tab.flow_spin.value(), 8.0)
        self.assertEqual(self.tab.duration_spin.value(), 15.0)
        self.tab.sfa_table.setItem(0, 3, W.QTableWidgetItem("30"))        # Phase3 time -> speed 4
        self.assertEqual(self.tab.sfa_table.item(6, 3).text(), "4")
        self.tab.phase_box.setCurrentIndex(1)                              # Phase2 has no flow
        self.assertFalse(self.tab.use_phase())
        self.tab.phase_box.setCurrentIndex(3)
        self.assertFalse(self.tab.use_phase())
        self.assertFalse(self.tab.program().synchro[1])
        self.assertTrue(self.tab.program().synchro[0])

    def run_processing(self):
        td = self.td
        self.tab.sample_box.setEditText(td.SAMPLE)
        self.tab.serial_edit.setText(td.SEQUENCE)
        self.tab.shots_spin.setValue(td.N_SHOTS)
        self.tab.bkg_edit.setText(self.bkg)
        self.assertTrue(self.tab.start_processing())
        self.assertTrue(self.tab.wait())
        self.assertIsNotNone(self.tab.run)

    def test_processing_removes_the_bubble(self):
        td = self.td
        self.run_processing()
        self.assertEqual(len(self.tab.shots), td.N_SHOTS)
        out = os.path.join(self.root, "Processed", "TR")
        self.assertTrue(os.path.isfile(os.path.join(out, "Strial_00001.avg")))
        self.assertTrue(os.path.isfile(os.path.join(out, "Strial_00012_bsub.dat")))
        self.assertTrue(os.path.isfile(os.path.join(out, "Strial_Rg_rst.txt")))
        self.assertIn("1 outlier curves removed", self.text())
        self.tab.check_spin.setValue(td.BUBBLE_SHOT)
        self.assertIn("outliers: 33", self.tab.check_label.text())
        self.tab.check_spin.setValue(1)
        self.assertIn("outliers: none", self.tab.check_label.text())
        with open(os.path.join(out, "Strial_Rg_rst.txt"), encoding="utf-8") as handle:
            text = handle.read()
        self.assertIn("Speed (mL/s)", text)                         # the stopped-flow table is kept
        self.assertTrue(self.tab.run_button.isEnabled())
        # results file loads back
        self.assertTrue(self.tab.load_results(os.path.join(out, "Strial_Rg_rst.txt")))
        self.assertEqual(len(self.tab.loaded_rows), td.N_SHOTS)
        self.tab.xaxis_box.setCurrentIndex(1)

    def test_curve_display_options(self):
        td = self.td
        self.run_processing()
        page = self.tab.iq_page
        ax = page.figure.axes[0]
        self.assertEqual(len(ax.lines), td.N_SHOTS)
        self.assertIsNone(ax.get_legend())                       # legend off by default
        self.tab.set_curve_options(shots="1:3, 12", legend=True)
        ax = page.figure.axes[0]
        self.assertEqual([l.get_label() for l in ax.lines][:1], ["shot 1 (-50 ms)"])
        self.assertEqual(len(ax.lines), 4)
        self.assertIsNotNone(ax.get_legend())
        kratky = self.tab.kratky_page.figure.axes[0]
        self.assertEqual(len(kratky.lines), 4)                  # both plots follow
        other = self.tab.curve_controls["kratky"]
        self.assertEqual(other["shots"].text(), "1:3, 12")
        self.assertTrue(other["legend"].isChecked())
        # the same shot keeps its colour whatever is shown
        colour = ax.lines[-1].get_color()
        self.tab.set_curve_options(shots="12")
        self.assertEqual(page.figure.axes[0].lines[0].get_color(), colour)
        # every n-th (last shot always included)
        self.tab.curve_controls["iq"]["every"].setValue(5)
        self.tab.show_every_nth()
        self.assertEqual(self.tab.curve_controls["iq"]["shots"].text(), "1, 6, 11, 12")
        self.assertEqual(len(page.figure.axes[0].lines), 4)
        # averaged instead of subtracted: higher intensities (buffer included)
        sub = page.figure.axes[0].lines[0].get_ydata()[0]
        self.tab.set_curve_options(data="avg")
        self.assertGreater(page.figure.axes[0].lines[0].get_ydata()[0], sub)
        self.assertIn("Averaged", page.figure.axes[0].get_title())
        # a typing error is shown on the plot, nothing drawn
        self.tab.set_curve_options(shots="1-x")
        self.assertEqual(len(page.figure.axes[0].lines), 0)
        self.tab.show_all_shots()
        self.assertEqual(len(page.figure.axes[0].lines), td.N_SHOTS)
        # shot check figures were saved
        out = os.path.join(self.root, "Processed", "TR")
        self.assertTrue(os.path.isfile(os.path.join(out, "Strial_00005_check.png")))
        self.tab.check_spin.setValue(5)
        self.assertIn("saved Strial_00005_check.png", self.tab.check_label.text())

    def test_settings_round_trip(self):
        self.tab.sample_box.setEditText("trial")
        self.tab.serial_edit.setText("31:33")
        self.tab.delay_spin.setValue(12.5)
        self.tab.alpha_spin.setValue(0.98)
        self.tab.method_box.setCurrentIndex(1)
        self.tab.figures_check.setChecked(False)
        path = os.path.join(self.root, "tr.json")
        self.assertTrue(self.tab.save_session(path))
        from pybiosaxsmat.model.session import Session
        from pybiosaxsmat.tr.panel import TRPanel

        other = TRPanel(Session())
        self.assertTrue(other.load_session(path))
        self.assertEqual(other.session_dict(), self.tab.session_dict())
        other.close()
        bad = os.path.join(self.root, "bad.json")
        with open(bad, "w") as handle:
            handle.write("[1, 2]")
        self.assertFalse(self.tab.load_session(bad))

    def test_errors(self):
        self.tab.sample_box.setEditText("")
        self.assertFalse(self.tab.start_processing())
        self.assertIn("Give the sample", self.text())
        self.tab.sample_box.setEditText("trial")
        self.tab.bkg_edit.setText(os.path.join(self.root, "none.dat"))
        self.assertFalse(self.tab.start_processing())
        self.assertIn("Background file not found", self.text())
        self.tab.bkg_edit.setText("")
        self.tab.sample_box.setEditText("nothing")
        self.assertTrue(self.tab.start_processing())       # fails in the worker, reported
        self.assertTrue(self.tab.wait())
        self.assertIn("processing failed", self.text())
