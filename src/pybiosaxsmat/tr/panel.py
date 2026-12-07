"""The TR-SAXS tab (bioSAXSmat2's TRSAXS tab).

Left, top to bottom:

* **Folders** -- the 1-D data folder, the results folder and the background
  file (subtracted from every averaged shot).
* **TR data** -- sample name (picked from the folder), serial1 sequence of the
  injections (``35:46, 48:51, 55``) and shots per injection; *Find files*
  says what is there.
* **Detector timing** -- exposure and period (ms).
* **Stopped flow** -- dead volume, flow rate, injection duration and extra
  delay; the dead time and the first reaction times follow every change.
  The stopped-flow program table (phases × syringes, synchro, speed) with
  *Check flow speed* and *Use phase* (flow rate and duration from a phase).
* **Processing** -- α, outlier removal (method, q range, thresholds), ATSAS
  autorg; *Run TR-SAXS processing* works shot by shot in a worker thread.
* **Settings file** and **Messages**.

Right: *Timing scheme* (sample age vs detector time, exposures, and a table of
the shots), *Rg / I(0)* vs reaction time or shot, *I(q)*, *Kratky* and *Shot
check* (the injections of one shot, outliers in red, and their average).
"""

from __future__ import annotations

import datetime
import html
import json
import math
import os

import numpy as np

from ..batch.atsas import check_atsas, find_atsas
from ..batch.outliers import METHODS, OutlierParams
from ..batch.serials import parse_serials
from ..model.session import Session
from ..oned.curves import read_curve
from ..viewer.qtcompat import QtCore, QtGui, QtWidgets
from ..viewer.style import panel_width
from ..viewer.typed_spin import TypedDoubleSpinBox, TypedSpinBox
from ..sec.panel import MESSAGE_COLOURS, PlotPage
from .figures import draw_shot
from .process import ShotResult, TRRun, TRSettings, available, find_tr_files, read_results, run_tr
from .timing import PHASES, SYRINGES, DetectorTiming, FlowTiming, StoppedFlowProgram, scheme, shot_times

SESSION_VERSION = 1
KEY_DATA = "tr/data_dir"
KEY_RESULTS = "tr/result_dir"
KEY_ATSAS = "batch/atsas_bin"          # shared with the batch tab
TABLE_ROWS = ["Time (ms)"] + [f"Syr{s + 1} (µL)" for s in range(SYRINGES)] + ["Synchro", "Speed (mL/s)"]
ROW_TIME, ROW_SYNCHRO, ROW_SPEED = 0, SYRINGES + 1, SYRINGES + 2
SHOT_COLUMNS = ["Shot", "Exposure (ms)", "Reaction time (ms)", "Regime"]
PARTIAL_COLOUR = "#c86400"     # shots covering the previous and the new injection
X_AXES = [("Reaction time (ms)", "time"), ("Shot number", "shot")]


class TRWorker(QtCore.QThread):
    progress = QtCore.pyqtSignal(int, int, str)
    shot_done = QtCore.pyqtSignal(object)
    done = QtCore.pyqtSignal(object)
    failed = QtCore.pyqtSignal(str)

    def __init__(self, settings: TRSettings, parent=None) -> None:
        super().__init__(parent)
        self.settings = settings
        self._stop = False

    def stop(self) -> None:
        self._stop = True

    def run(self) -> None:  # noqa: D401 - QThread entry point
        try:
            result = run_tr(self.settings, on_progress=self.progress.emit, should_stop=lambda: self._stop,
                            on_shot=self.shot_done.emit)
        except Exception as exc:          # reported in the GUI thread, never raised in Qt
            self.failed.emit(f"{type(exc).__name__}: {exc}")
            return
        self.done.emit(result)


class TRPanel(QtWidgets.QWidget):
    status_message = QtCore.pyqtSignal(str)

    def __init__(self, session: Session, settings: QtCore.QSettings | None = None,
                 parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._session = session
        self._settings = settings
        self.worker: TRWorker | None = None
        self.run: TRRun | None = None
        self.shots: list[ShotResult] = []
        self.loaded_rows: list[dict] = []        # from a results file
        self._filling = False

        controls = self._build_controls()
        scroll = QtWidgets.QScrollArea()
        scroll.setWidget(controls)
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        left_width = panel_width(scroll, controls)

        self.plots = QtWidgets.QTabWidget()
        self.timing_page = PlotPage()
        timing = QtWidgets.QWidget()
        tbox = QtWidgets.QVBoxLayout(timing)
        tbox.setContentsMargins(0, 0, 0, 0)
        tbox.addWidget(self.timing_page, 3)
        self.shot_table = QtWidgets.QTableWidget(0, len(SHOT_COLUMNS))
        self.shot_table.setHorizontalHeaderLabels(SHOT_COLUMNS)
        self.shot_table.verticalHeader().setVisible(False)
        self.shot_table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.shot_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        tbox.addWidget(self.shot_table, 1)
        self.plots.addTab(timing, "Timing scheme")

        self.rg_page = PlotPage()
        rg = QtWidgets.QWidget()
        rbox = QtWidgets.QVBoxLayout(rg)
        rbox.setContentsMargins(0, 0, 0, 0)
        self.xaxis_box = QtWidgets.QComboBox()
        for label, key in X_AXES:
            self.xaxis_box.addItem(label, key)
        self.xaxis_box.currentIndexChanged.connect(lambda _i: self.draw_rg())
        self.logx_check = QtWidgets.QCheckBox("Log time axis")
        self.logx_check.toggled.connect(lambda _c: self.draw_rg())
        rbox.addWidget(self._row("x axis", self.xaxis_box, self.logx_check,
                                 self._button("Load results file…", self._on_load_results,
                                              "Plot Rg / I(0) from a saved <sample>_Rg_rst.txt (also MATLAB's)")),
                       0)
        rbox.addWidget(self.rg_page, 1)
        self.plots.addTab(rg, "Rg / I(0)")

        self.iq_page = PlotPage()
        self.kratky_page = PlotPage()
        self.curve_controls: dict[str, dict] = {}
        for page, key, title in ((self.iq_page, "iq", "I(q)"), (self.kratky_page, "kratky", "Kratky")):
            holder = QtWidgets.QWidget()
            hbox = QtWidgets.QVBoxLayout(holder)
            hbox.setContentsMargins(0, 0, 0, 0)
            hbox.addWidget(self._build_curve_controls(key), 0)
            hbox.addWidget(page, 1)
            self.plots.addTab(holder, title)

        self.check_page = PlotPage()
        check = QtWidgets.QWidget()
        cbox = QtWidgets.QVBoxLayout(check)
        cbox.setContentsMargins(0, 0, 0, 0)
        self.check_spin = self._int_spin(1, "Shot (serial2) whose injections are shown")
        self.check_spin.setMinimum(1)
        self.check_spin.valueChanged.connect(lambda _v: self.draw_check())
        self.check_label = QtWidgets.QLabel("")
        self.check_label.setWordWrap(True)
        cbox.addWidget(self._row("Shot", self.check_spin,
                                 self._button("◀", lambda: self.check_spin.setValue(self.check_spin.value() - 1)),
                                 self._button("▶", lambda: self.check_spin.setValue(self.check_spin.value() + 1)),
                                 self.check_label), 0)
        cbox.addWidget(self.check_page, 1)
        self.plots.addTab(check, "Shot check")

        splitter = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        splitter.addWidget(scroll)
        splitter.addWidget(self.plots)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([left_width, 920])
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(splitter)

        self.update_timing()
        self.draw_results()

    # -- small helpers -------------------------------------------------------------

    @staticmethod
    def _row(*widgets) -> QtWidgets.QWidget:
        container = QtWidgets.QWidget()
        box = QtWidgets.QHBoxLayout(container)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(4)
        for widget in widgets:
            if isinstance(widget, str):
                widget = QtWidgets.QLabel(widget)
            box.addWidget(widget)
        return container

    @staticmethod
    def _button(text, handler, tooltip="") -> QtWidgets.QPushButton:
        button = QtWidgets.QPushButton(text)
        button.clicked.connect(lambda _checked=False: handler())
        if tooltip:
            button.setToolTip(tooltip)
        return button

    @staticmethod
    def _spin(value: float, decimals: int, low: float, high: float, tooltip: str = "") -> TypedDoubleSpinBox:
        spin = TypedDoubleSpinBox()
        spin.setRange(low, high)
        spin.setDecimals(decimals)
        spin.setValue(value)
        spin.setKeyboardTracking(False)
        if tooltip:
            spin.setToolTip(tooltip)
        return spin

    @staticmethod
    def _int_spin(value: int, tooltip: str = "") -> TypedSpinBox:
        spin = TypedSpinBox()
        spin.setRange(0, 1_000_000)
        spin.setValue(value)
        spin.setKeyboardTracking(False)
        if tooltip:
            spin.setToolTip(tooltip)
        return spin

    def _setting(self, key: str, default: str) -> str:
        if self._settings is None:
            return default
        return str(self._settings.value(key, default) or default)

    def _store(self, key: str, value) -> None:
        if self._settings is not None:
            self._settings.setValue(key, value)
            self._settings.sync()

    # -- construction ----------------------------------------------------------------

    def _build_controls(self) -> QtWidgets.QWidget:
        panel = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(panel)
        layout.setContentsMargins(4, 4, 4, 4)

        folders = QtWidgets.QGroupBox("Folders")
        form = QtWidgets.QVBoxLayout(folders)
        form.addWidget(self._button("Measurement folder…", self._on_choose_root,
                                    "Sets SAXS/Averaged and Processed/TR below the measurement folder"))
        self.data_edit = QtWidgets.QLineEdit(self._setting(KEY_DATA, ""))
        self.data_edit.editingFinished.connect(self.refresh_samples)
        self.result_edit = QtWidgets.QLineEdit(self._setting(KEY_RESULTS, ""))
        for label, edit, title in (("1-D SAXS data (one file per shot)", self.data_edit, "1-D data folder"),
                                   ("Results (.avg, _bsub.dat, _Rg_rst.txt)", self.result_edit,
                                    "Results folder")):
            form.addWidget(QtWidgets.QLabel(label))
            form.addWidget(self._row(edit, self._button("…", lambda e=edit, t=title: self._choose_folder(e, t))))
        form.addWidget(QtWidgets.QLabel("Background file (buffer, subtracted from every shot)"))
        self.bkg_edit = QtWidgets.QLineEdit()
        form.addWidget(self._row(self.bkg_edit, self._button("…", self._on_choose_background)))
        layout.addWidget(folders)

        data = QtWidgets.QGroupBox("TR data")
        grid = QtWidgets.QFormLayout(data)
        self.sample_box = QtWidgets.QComboBox()
        self.sample_box.setEditable(True)
        self.sample_box.setToolTip("Files <sample>_<serial1>_<serial2>.dat; names found in the data folder "
                                   "are listed")
        self.sample_box.setMinimumContentsLength(16)
        grid.addRow("Sample / data name", self._row(self.sample_box,
                                                    self._button("Refresh", self.refresh_samples,
                                                                 "List the sample names in the data folder")))
        self.serial_edit = QtWidgets.QLineEdit()
        self.serial_edit.setPlaceholderText("e.g. 35:46, 48:51, 55   (empty = all)")
        self.serial_edit.setToolTip("serial1 of the injections: numbers and ranges a-b or a:b, separated by , or ;")
        grid.addRow("Serial1 (injections)", self._row(self.serial_edit,
                                                      self._button("All", self.serials_from_folder,
                                                                   "Every serial1 of this sample")))
        self.shots_spin = self._int_spin(20, "Shots (serial2) per injection; 0 = as many as found")
        self.shots_spin.valueChanged.connect(lambda _v: self.update_timing())
        grid.addRow("Shots / injection", self.shots_spin)
        grid.addRow(self._button("Find files", self.find_files, "Count the files of each injection"))
        self.files_label = QtWidgets.QLabel("")
        self.files_label.setWordWrap(True)
        grid.addRow(self.files_label)
        layout.addWidget(data)

        det = QtWidgets.QGroupBox("Detector timing")
        dgrid = QtWidgets.QFormLayout(det)
        self.exposure_spin = self._spin(10.0, 3, 0.0, 1e7, "X-ray exposure per shot (ms)")
        self.period_spin = self._spin(50.0, 3, 0.0, 1e7, "Time between the starts of two shots (ms)")
        dgrid.addRow("Exposure (ms)", self.exposure_spin)
        dgrid.addRow("Period (ms)", self.period_spin)
        layout.addWidget(det)

        sfa = QtWidgets.QGroupBox("Stopped flow")
        sgrid = QtWidgets.QFormLayout(sfa)
        self.deadvol_spin = self._spin(18.0, 3, 0.0, 1e6, "Volume from the mixer to the X-ray beam (µL)")
        self.flow_spin = self._spin(8.0, 4, 0.0, 1e4, "Total flow rate during the injection (mL/s)")
        self.duration_spin = self._spin(15.0, 3, 0.0, 1e7,
                                        "Injection (flow) duration after the mixed sample reaches the beam (ms)")
        self.delay_spin = self._spin(150.0, 3, -1e7, 1e7, "Extra delay between the detector trigger and the "
                                                        "start of the flow (ms); its size is used")
        sgrid.addRow("Dead volume (µL)", self.deadvol_spin)
        sgrid.addRow("Flow rate (mL/s)", self.flow_spin)
        sgrid.addRow("Duration (ms)", self.duration_spin)
        sgrid.addRow("Extra delay (ms)", self.delay_spin)
        self.dead_label = QtWidgets.QLabel("")
        self.dead_label.setWordWrap(True)
        sgrid.addRow("Dead time", self.dead_label)
        self.first_edit = QtWidgets.QLineEdit()
        self.first_edit.setReadOnly(True)
        self.first_edit.setToolTip("Reaction times of the first 10 shots (ms)")
        sgrid.addRow("First times (ms)", self.first_edit)
        self.partial_label = QtWidgets.QLabel("")
        self.partial_label.setWordWrap(True)
        self.partial_label.setStyleSheet(f"color: {PARTIAL_COLOUR}")
        sgrid.addRow(self.partial_label)
        for spin in (self.exposure_spin, self.period_spin, self.deadvol_spin, self.flow_spin,
                     self.duration_spin, self.delay_spin):
            spin.valueChanged.connect(lambda _v: self.update_timing())

        sgrid.addRow(QtWidgets.QLabel("Stopped-flow program"))
        self.sfa_table = QtWidgets.QTableWidget(len(TABLE_ROWS), PHASES + 1)
        self.sfa_table.setHorizontalHeaderLabels(["Sample"] + [f"Phase{p + 1}" for p in range(PHASES)])
        self.sfa_table.setVerticalHeaderLabels(TABLE_ROWS)
        self.sfa_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.Stretch)
        self.sfa_table.setMinimumHeight(250)
        self.sfa_table.itemChanged.connect(self._on_table_changed)
        sgrid.addRow(self.sfa_table)
        self.phase_box = QtWidgets.QComboBox()
        for p in range(PHASES):
            self.phase_box.addItem(f"Phase{p + 1}", p)
        self.phase_box.setCurrentIndex(2)             # Phase3: the injection in the default program
        sgrid.addRow(self._row(self._button("Check flow speed", self.check_flow_speed,
                                            "Speed = sum of the syringe volumes / phase time"),
                               self._button("Use", self.use_phase,
                                            "Flow rate and duration from this phase of the program"),
                               self.phase_box))
        self.set_program(StoppedFlowProgram())
        layout.addWidget(sfa)

        proc = QtWidgets.QGroupBox("Processing")
        pgrid = QtWidgets.QFormLayout(proc)
        self.alpha_spin = self._spin(1.0, 5, -1e3, 1e3, "I_sub = I_avg - α·I_bkg")
        pgrid.addRow("α", self.alpha_spin)
        self.outlier_check = QtWidgets.QCheckBox("Remove outlier injections shot by shot")
        self.outlier_check.setChecked(True)
        self.outlier_check.setToolTip("Air bubbles, failed injections …; needs at least 3 injections")
        pgrid.addRow(self.outlier_check)
        self.method_box = QtWidgets.QComboBox()
        for key, label in METHODS.items():
            self.method_box.addItem(label, key)
        pgrid.addRow("Method", self.method_box)
        defaults = OutlierParams()
        self.oq1_spin = self._spin(defaults.q1, 4, 0.0, 10.0, "q range looked at by the outlier test")
        self.oq2_spin = self._spin(defaults.q2, 4, 0.0, 10.0, "q range looked at by the outlier test")
        pgrid.addRow("q range (Å⁻¹)", self._row(self.oq1_spin, "to", self.oq2_spin))
        self.severe_spin = self._spin(defaults.n_severe, 2, 0.5, 100.0, "Pass 1: severe outliers beyond this "
                                                                       "many robust σ")
        self.minor_spin = self._spin(defaults.n_mad, 2, 0.5, 100.0, "Pass 2: minor outliers beyond this many "
                                                                   "robust σ of the remaining curves")
        pgrid.addRow("Thresholds (σ)", self._row("severe", self.severe_spin, "minor", self.minor_spin))
        self.autorg_check = QtWidgets.QCheckBox("Rg and I(0) with ATSAS autorg")
        self.autorg_check.setChecked(True)
        pgrid.addRow(self.autorg_check)
        self.figures_check = QtWidgets.QCheckBox("Save shot-check figures (<sample>_<shot>_check.png)")
        self.figures_check.setChecked(True)
        self.figures_check.setToolTip("The Shot check plot of every shot, saved in the results folder")
        pgrid.addRow(self.figures_check)
        self.atsas_edit = QtWidgets.QLineEdit(self._setting(KEY_ATSAS, "") or find_atsas())
        self.atsas_edit.setToolTip("ATSAS bin folder (with autorg); shared with the batch tab")
        pgrid.addRow("ATSAS bin", self._row(self.atsas_edit, self._button("…", self._on_choose_atsas),
                                            self._button("Test", self.test_atsas)))
        self.notes_edit = QtWidgets.QLineEdit()
        self.notes_edit.setPlaceholderText("Experimental notes (written in the results file)")
        pgrid.addRow("Notes", self.notes_edit)
        self.run_button = self._button("Run TR-SAXS processing", self.start_processing,
                                       "Average the injections shot by shot, subtract, autorg")
        self.stop_button = self._button("Stop", self.stop)
        self.stop_button.setEnabled(False)
        pgrid.addRow(self._row(self.run_button, self.stop_button))
        self.progress = QtWidgets.QProgressBar()
        self.progress.setFormat("%v / %m")
        pgrid.addRow(self.progress)
        layout.addWidget(proc)

        sess = QtWidgets.QGroupBox("Settings file")
        sbox = QtWidgets.QHBoxLayout(sess)
        sbox.addWidget(self._button("Save TR settings…", self._on_save_session))
        sbox.addWidget(self._button("Load TR settings…", self._on_load_session))
        layout.addWidget(sess)

        msgs = QtWidgets.QGroupBox("Messages")
        mbox = QtWidgets.QVBoxLayout(msgs)
        self.messages = QtWidgets.QTextEdit()
        self.messages.setReadOnly(True)
        self.messages.setMinimumHeight(140)
        mbox.addWidget(self.messages)
        layout.addWidget(msgs)
        layout.addStretch(1)
        if self.data_edit.text():
            self.refresh_samples()
        return panel

    # -- folders and files -----------------------------------------------------------------

    def set_root(self, root: str) -> None:
        self.data_edit.setText(os.path.join(root, "SAXS", "Averaged"))
        self.result_edit.setText(os.path.join(root, "Processed", "TR"))
        self.refresh_samples()

    def _on_choose_root(self) -> None:
        folder = QtWidgets.QFileDialog.getExistingDirectory(self, "Measurement folder",
                                                            self._session.start_directory())
        if folder:
            self.set_root(folder)

    def _choose_folder(self, edit: QtWidgets.QLineEdit, title: str) -> None:
        folder = QtWidgets.QFileDialog.getExistingDirectory(self, title, edit.text() or
                                                            self._session.start_directory())
        if folder:
            edit.setText(folder)
            if edit is self.data_edit:
                self.refresh_samples()

    def _on_choose_background(self) -> None:
        start = os.path.dirname(self.bkg_edit.text()) or self.result_edit.text() or self._session.start_directory()
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Background file", start,
                                                        "1-D data (*.dat *.avg *.txt);;All files (*)")
        if path:
            self.bkg_edit.setText(path)

    def _on_choose_atsas(self) -> None:
        folder = QtWidgets.QFileDialog.getExistingDirectory(self, "ATSAS bin folder",
                                                            self.atsas_edit.text() or "C:\\")
        if folder:
            self.atsas_edit.setText(folder)

    def test_atsas(self) -> bool:
        ok, message = check_atsas(self.atsas_edit.text().strip())
        self._report("ATSAS", [("ok" if ok else "error", message)])
        if ok:
            self._store(KEY_ATSAS, self.atsas_edit.text().strip())
        return ok

    def refresh_samples(self) -> list[str]:
        """List the sample names of the data folder (those with
        ``_<serial1>_<serial2>.dat`` files), keeping the typed name."""
        from .process import scan_folder
        folder = self.data_edit.text().strip()
        current = self.sample_box.currentText()
        names = sorted(scan_folder(folder)) if os.path.isdir(folder) else []
        self.sample_box.blockSignals(True)
        self.sample_box.clear()
        self.sample_box.addItems(names)
        self.sample_box.setEditText(current or (names[0] if names else ""))
        self.sample_box.blockSignals(False)
        return names

    def serials_from_folder(self) -> bool:
        name, found = available(self.data_edit.text().strip(), self.sample_box.currentText().strip())
        if not found:
            self._report("Serial numbers", [("error", "No files of this sample in the data folder.")])
            return False
        self.serial_edit.setText(compress(sorted(found)))
        return True

    def serials(self) -> list[int] | None:
        """The serial1 sequence; None = all; raises ValueError."""
        text = self.serial_edit.text().strip()
        return parse_serials(text) if text else None

    def find_files(self) -> bool:
        try:
            files = find_tr_files(self.data_edit.text().strip(), self.sample_box.currentText().strip(),
                                  self.serials(), self.shots_spin.value())
        except (ValueError, FileNotFoundError, OSError) as exc:
            self.files_label.setText("")
            self._report("Find files", [("error", str(exc))])
            return False
        lines = [("ok", f"{files.name}: {len(files.serials)} injections × {files.n_shots} shots, "
                        f"{len(files.paths)} files")]
        if files.absent_serials:
            lines.append(("warn", "No files for serial1 " + compress(files.absent_serials)))
        if files.missing:
            lines.append(("warn", f"{len(files.missing)} files missing (serial1/shot): "
                          + ", ".join(f"{s}/{k}" for s, k in files.missing[:10])
                          + (" …" if len(files.missing) > 10 else "")))
        self.files_label.setText(lines[0][1])
        if self.shots_spin.value() == 0:
            self.shots_spin.setValue(files.n_shots)
        self._report("Find files", lines)
        return True

    # -- timing --------------------------------------------------------------------------------------

    def detector(self) -> DetectorTiming:
        n = self.shots_spin.value()
        if n <= 0 and self.run is not None:
            n = self.run.files.n_shots
        return DetectorTiming(self.exposure_spin.value(), self.period_spin.value(), max(n, 1))

    def flow(self) -> FlowTiming:
        return FlowTiming(self.deadvol_spin.value(), self.flow_spin.value(), self.duration_spin.value(),
                          self.delay_spin.value())

    def update_timing(self) -> None:
        if not hasattr(self, "first_edit"):
            return
        flow = self.flow()
        if math.isfinite(flow.dead_ms):
            self.dead_label.setText(f"{flow.dead_ms:.3f} ms  (mixed sample in the beam at "
                                    f"{flow.arrival_ms:.2f} ms, flow stops at {flow.stop_ms:.2f} ms)")
        else:
            self.dead_label.setText("— (set a flow rate)")
        times = shot_times(self.detector(), flow)
        self.times = times
        self.first_edit.setText(times.first(10))
        partial = times.partial
        self.partial_label.setText(
            ("Warning: shot " if len(partial) == 1 else "Warning: shots ")
            + ", ".join(str(k) for k in partial)
            + " cover part of the previous and part of the new injection (negative time above -50): "
              "the measurement is a mixture. Change the delay, period or exposure." if partial else "")
        self.partial_label.setVisible(bool(partial))
        if hasattr(self, "shot_table"):
            self._fill_shot_table()
            self.draw_timing()
            if self.shots or self.loaded_rows:
                self.draw_rg()

    def _fill_shot_table(self) -> None:
        times = self.times
        self.shot_table.setRowCount(len(times))
        for i in range(len(times)):
            values = [str(int(times.shot[i])), f"{times.start[i]:g} – {times.end[i]:g}",
                      f"{times.time[i]:.3f}",
                      times.state[i]]
            partial = times.state[i] == "partial"
            for j, value in enumerate(values):
                item = QtWidgets.QTableWidgetItem(value)
                if partial:
                    item.setForeground(QtGui.QColor(PARTIAL_COLOUR))
                    item.setToolTip("This exposure covers part of the previous and part of the new "
                                    "injection: the measurement is a mixture")
                self.shot_table.setItem(i, j, item)

    # -- stopped-flow table ----------------------------------------------------------------------------

    def set_program(self, program: StoppedFlowProgram) -> None:
        self._filling = True
        table = self.sfa_table
        for p in range(PHASES):
            table.setItem(ROW_TIME, p + 1, QtWidgets.QTableWidgetItem(f"{program.times_ms[p]:g}"))
            for s in range(SYRINGES):
                table.setItem(s + 1, p + 1, QtWidgets.QTableWidgetItem(f"{program.volumes_ul[s][p]:g}"))
            synchro = QtWidgets.QTableWidgetItem("on" if program.synchro[p] else "off")
            table.setItem(ROW_SYNCHRO, p + 1, synchro)
        for s in range(SYRINGES):
            table.setItem(s + 1, 0, QtWidgets.QTableWidgetItem(program.samples[s]))
        for row in (ROW_TIME, ROW_SYNCHRO, ROW_SPEED):
            item = QtWidgets.QTableWidgetItem("--")
            item.setFlags(item.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            table.setItem(row, 0, item)
        self._filling = False
        self.check_flow_speed()

    def program(self) -> StoppedFlowProgram:
        """The table as a program; unreadable numbers count as 0."""
        table = self.sfa_table

        def number(row, column):
            item = table.item(row, column)
            try:
                return float(item.text()) if item is not None and item.text().strip() else 0.0
            except ValueError:
                return 0.0

        program = StoppedFlowProgram()
        program.times_ms = [number(ROW_TIME, p + 1) for p in range(PHASES)]
        program.volumes_ul = [[number(s + 1, p + 1) for p in range(PHASES)] for s in range(SYRINGES)]
        program.samples = [(table.item(s + 1, 0).text() if table.item(s + 1, 0) else "") for s in range(SYRINGES)]
        program.synchro = [((table.item(ROW_SYNCHRO, p + 1).text() if table.item(ROW_SYNCHRO, p + 1) else "")
                            .strip().lower() in ("on", "1", "yes", "true", "y")) for p in range(PHASES)]
        return program

    def _on_table_changed(self, item) -> None:
        if not self._filling and item.row() != ROW_SPEED:
            self.check_flow_speed()

    def check_flow_speed(self) -> list[float]:
        speeds = self.program().speeds()
        self._filling = True
        for p, speed in enumerate(speeds):
            item = QtWidgets.QTableWidgetItem(f"{speed:.4g}")
            item.setFlags(item.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
            self.sfa_table.setItem(ROW_SPEED, p + 1, item)
        self._filling = False
        return speeds

    def use_phase(self) -> bool:
        phase = self.phase_box.currentData()
        program = self.program()
        speed = program.speed(phase)
        if speed <= 0:
            self._report("Stopped flow", [("error", f"Phase{phase + 1} has no flow (time or volumes are 0).")])
            return False
        self.flow_spin.setValue(speed)
        self.duration_spin.setValue(program.times_ms[phase])
        self._report("Stopped flow", [("ok", f"Phase{phase + 1}: flow {speed:.4g} mL/s, duration "
                                             f"{program.times_ms[phase]:g} ms")])
        return True

    # -- processing --------------------------------------------------------------------------------------

    def outlier_params(self) -> OutlierParams:
        return OutlierParams(method=self.method_box.currentData(), q1=self.oq1_spin.value(),
                             q2=self.oq2_spin.value(), n_mad=self.minor_spin.value(),
                             n_severe=self.severe_spin.value())

    def build_settings(self) -> TRSettings:
        return TRSettings(
            data_dir=self.data_edit.text().strip(), result_dir=self.result_edit.text().strip(),
            sample=self.sample_box.currentText().strip(), serials=self.serials(),
            n_shots=self.shots_spin.value(), background_path=self.bkg_edit.text().strip(),
            alpha=self.alpha_spin.value(), remove_outliers=self.outlier_check.isChecked(),
            outliers=self.outlier_params(), run_autorg=self.autorg_check.isChecked(),
            atsas_bin=self.atsas_edit.text().strip(), detector=self.detector(), flow=self.flow(),
            program=self.program(), notes=self.notes_edit.text().strip(),
            save_figures=self.figures_check.isChecked())

    def start_processing(self) -> bool:
        if self.worker is not None:
            return False
        try:
            settings = self.build_settings()
        except ValueError as exc:
            self._report("TR-SAXS processing", [("error", f"Serial1: {exc}")])
            return False
        problems = []
        if not settings.sample:
            problems.append("Give the sample / data name.")
        if not settings.result_dir:
            problems.append("Choose a results folder.")
        if settings.background_path and not os.path.isfile(settings.background_path):
            problems.append(f"Background file not found: {settings.background_path}")
        if self.oq1_spin.value() >= self.oq2_spin.value():
            problems.append("The outlier q range is empty.")
        if problems:
            self._report("TR-SAXS processing", [("error", p) for p in problems])
            return False
        lines = []
        if settings.run_autorg and settings.background_path:
            ok, message = check_atsas(settings.atsas_bin)
            if not ok:
                settings.run_autorg = False
                lines.append(("warn", f"ATSAS: {message} -- no Rg / I(0)"))
            else:
                self._store(KEY_ATSAS, settings.atsas_bin)
        self._store(KEY_DATA, settings.data_dir)
        self._store(KEY_RESULTS, settings.result_dir)
        self.shots = []
        self.loaded_rows = []
        self.run = None
        self.draw_results()
        lines.append(("ok", f"{settings.sample}: serial1 "
                            f"{compress(settings.serials) if settings.serials else 'all'}, "
                            f"{settings.n_shots or 'all'} shots → {settings.result_dir}"))
        self._report("TR-SAXS processing", lines)
        self.progress.setRange(0, max(settings.n_shots, 1))
        self.progress.setValue(0)
        self.worker = TRWorker(settings, self)
        self.worker.progress.connect(self._on_progress)
        self.worker.shot_done.connect(self._on_shot)
        self.worker.done.connect(self._on_done)
        self.worker.failed.connect(lambda message: self._report("TR-SAXS processing failed",
                                                                [("error", message)]))
        self.worker.finished.connect(self._on_thread_finished)
        self.run_button.setEnabled(False)
        self.stop_button.setEnabled(True)
        self.worker.start()
        return True

    def stop(self) -> None:
        if self.worker is not None:
            self.worker.stop()

    def wait(self, msecs: int = 600000) -> bool:
        """Block until the worker ends (tests, closing); events are then delivered."""
        if self.worker is None:
            return True
        done = self.worker.wait(msecs)
        QtWidgets.QApplication.processEvents()
        QtWidgets.QApplication.processEvents()
        return done

    def _on_progress(self, done: int, total: int, _text: str) -> None:
        self.progress.setRange(0, total)
        self.progress.setValue(done)

    def _on_thread_finished(self) -> None:
        self.worker = None
        self.run_button.setEnabled(True)
        self.stop_button.setEnabled(False)

    def _on_shot(self, shot: ShotResult) -> None:
        self.shots.append(shot)
        if len(self.shots) % 5 == 1:
            self.draw_rg()

    def _on_done(self, run: TRRun) -> None:
        self.run = run
        self.shots = list(run.shots)
        if self.shots_spin.value() == 0:
            self.shots_spin.setValue(run.files.n_shots)
        lines = list(run.notes)
        for shot in run.shots:
            lines += shot.notes
        n_out = sum(len(s.outliers) for s in run.shots)
        n_rg = sum(1 for s in run.shots if s.guinier is not None)
        summary = (f"{run.files.name}: {len(run.files.serials)} injections, {len(run.shots)} shots; "
                   f"{n_out} outlier curves removed; Rg for {n_rg} shots")
        lines.insert(0, ("warn" if run.stopped else "ok", ("Stopped. " if run.stopped else "") + summary))
        if run.results_path:
            lines.append(("ok", f"Results: {run.results_path}"))
        self._report("TR-SAXS processing", lines)
        self.status_message.emit(summary)
        self.check_spin.setMaximum(max(len(self.shots), 1))
        self.draw_results()

    # -- results file ----------------------------------------------------------------------------------

    def _on_load_results(self) -> None:
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "TR-SAXS results",
                                                        self.result_edit.text() or self._session.start_directory(),
                                                        "Rg results (*_Rg_rst.txt *.txt);;All files (*)")
        if path:
            self.load_results(path)

    def load_results(self, path: str) -> bool:
        try:
            rows = read_results(path)
        except OSError as exc:
            self._report("Load results", [("error", str(exc))])
            return False
        if not rows:
            self._report("Load results", [("error", f"{os.path.basename(path)}: no result rows")])
            return False
        self.loaded_rows = rows
        self.shots = []
        self.run = None
        lines = [("ok", f"{os.path.basename(path)}: {len(rows)} shots")]
        if any(math.isnan(r["time_ms"]) for r in rows):
            lines.append(("warn", "No times in the file: they are taken from the timing settings."))
        self._report("Load results", lines)
        self.draw_results()
        self.plots.setCurrentIndex(1)
        return True

    # -- plots ------------------------------------------------------------------------------------------

    def draw_results(self) -> None:
        self.draw_rg()
        self.draw_curves()
        self.draw_check()

    def draw_timing(self) -> None:
        page = self.timing_page
        page.figure.clear()
        ax = page.figure.add_subplot(111)
        detector, flow = self.detector(), self.flow()
        if not math.isfinite(flow.dead_ms) or detector.period_ms <= 0:
            ax.text(0.5, 0.5, "Set the period and the flow rate", ha="center", va="center",
                    transform=ax.transAxes, color="0.4")
            page.canvas.draw()
            return
        t, ages, exposing = scheme(detector, flow)
        ax.plot(t, ages, "-", color="tab:red", lw=1.8, label="Sample age in the beam")
        times = self.times
        for i in range(len(times)):
            ax.axvspan(times.start[i], times.end[i], color="tab:blue", alpha=0.18, lw=0,
                       label="Exposures" if i == 0 else None)
        mid = 0.5 * (times.start + times.end)
        ok = np.isfinite(times.time)
        ax.plot(mid[ok], times.time[ok], "o", color="black", ms=4, label="Reaction time of a shot")
        ax.axvline(flow.arrival_ms, color="0.4", ls=":", lw=1)
        ax.axvline(flow.stop_ms, color="0.4", ls="--", lw=1)
        marks = ax.get_xaxis_transform()            # x in data, y in axes fraction
        ax.text(flow.arrival_ms, 0.03, " new injection arrives", rotation=90, va="bottom", fontsize=8,
                color="0.3", transform=marks)
        ax.text(flow.stop_ms, 0.03, " flow stops", rotation=90, va="bottom", fontsize=8, color="0.3",
                transform=marks)
        ax.set_xlabel("Detector time (ms)")
        ax.set_ylabel("Reaction time (ms)")
        ax.set_title(f"Data collection scheme — dead time {flow.dead_ms:.2f} ms")
        ax.legend(fontsize=8, loc="upper left")
        ax.set_xlim(left=0)
        page.canvas.draw()

    def rg_points(self) -> dict[str, np.ndarray]:
        """shot, time, rg, rg_err, i0, i0_err of the processed (or loaded) shots."""
        rows = []
        if self.shots:
            for s in self.shots:
                g = s.guinier
                rows.append((s.shot, s.time_ms) + ((g.rg, g.rg_err, g.i0, g.i0_err) if g else (np.nan,) * 4))
        else:
            for r in self.loaded_rows:
                time = r["time_ms"]
                if math.isnan(time) and 1 <= r["shot"] <= len(self.times):
                    time = self.times.time[r["shot"] - 1]
                rows.append((r["shot"], time, r["rg"], r["rg_err"], r["i0"], r["i0_err"]))
        data = np.array(rows, dtype=float).reshape(-1, 6)
        return dict(zip(("shot", "time", "rg", "rg_err", "i0", "i0_err"), data.T))

    def draw_rg(self) -> None:
        if not hasattr(self, "rg_page"):
            return
        page = self.rg_page
        page.figure.clear()
        ax1 = page.figure.add_subplot(211)
        ax2 = page.figure.add_subplot(212, sharex=ax1)
        points = self.rg_points()
        key = self.xaxis_box.currentData()
        x = points[key]
        good = np.isfinite(x) & np.isfinite(points["rg"])
        if not good.any():
            ax1.text(0.5, 0.5, "Rg and I(0) of the shots appear here (needs a background file and ATSAS)",
                     ha="center", va="center", transform=ax1.transAxes, color="0.4", fontsize=9)
        else:
            ax1.errorbar(x[good], points["rg"][good], points["rg_err"][good], fmt="-o", color="tab:red",
                         ms=4, capsize=2)
            ax2.errorbar(x[good], points["i0"][good], points["i0_err"][good], fmt="-o", color="tab:blue",
                         ms=4, capsize=2)
            if key == "time" and self.logx_check.isChecked() and (x[good] > 0).any():
                ax1.set_xscale("log")
        ax1.set_ylabel("Rg (Å)")
        ax1.set_title("Rg change")
        ax2.set_ylabel("I(0)")
        ax2.set_title("I(0) change")
        ax2.set_xlabel(self.xaxis_box.currentText())
        page.canvas.draw()

    def selected_shots(self) -> list[int] | None:
        """Shots to show on I(q) / Kratky; None = all; raises ValueError."""
        text = self.curve_controls["iq"]["shots"].text().strip()
        return parse_serials(text) if text else None

    def _curves_to_plot(self) -> tuple[list[tuple[ShotResult, object]], str]:
        """([(shot, curve)], note) for the chosen shots and data kind."""
        kind = self.curve_controls["iq"]["data"].currentData()
        try:
            wanted = self.selected_shots()
        except ValueError as exc:
            return [], f"Shots: {exc}"
        out = []
        for s in self.shots:
            if wanted is not None and s.shot not in wanted:
                continue
            curve = s.bsub if kind == "bsub" else s.average
            if curve is not None:
                out.append((s, curve))
        note = ""
        if not out and self.shots:
            note = ("No background-subtracted shots (no background file?)" if kind == "bsub"
                    else "None of the chosen shots was processed")
        return out, note

    def _build_curve_controls(self, key: str) -> QtWidgets.QWidget:
        """Legend / shots / data controls above I(q) or Kratky; the two rows mirror each other."""
        legend = QtWidgets.QCheckBox("Legend")
        legend.setToolTip("Show a legend with each shot and its reaction time")
        shots = QtWidgets.QLineEdit()
        shots.setPlaceholderText("all shots   (e.g. 1:5, 8, 12)")
        shots.setToolTip("Shots (serial2) to show: numbers and ranges a-b or a:b, separated by , or ;")
        data = QtWidgets.QComboBox()
        data.addItem("Background-subtracted", "bsub")
        data.addItem("Averaged (not subtracted)", "avg")
        every = self._int_spin(5, "Show every n-th shot")
        every.setMinimum(1)
        every.setMaximumWidth(50)
        controls = {"legend": legend, "shots": shots, "data": data, "every": every}
        self.curve_controls[key] = controls
        legend.toggled.connect(lambda _c, k=key: self._curve_controls_changed(k))
        shots.editingFinished.connect(lambda k=key: self._curve_controls_changed(k))
        data.currentIndexChanged.connect(lambda _i, k=key: self._curve_controls_changed(k))
        every.valueChanged.connect(lambda _v, k=key: self._sync_curve_controls(k))
        return self._row(legend, "Shots", shots,
                         self._button("All", self.show_all_shots, "Show every shot"),
                         self._button("Every", self.show_every_nth, "Show every n-th shot"), every,
                         "Data", data)

    def _sync_curve_controls(self, source: str) -> None:
        src = self.curve_controls[source]
        for key, controls in self.curve_controls.items():
            if key == source:
                continue
            for widget in controls.values():
                widget.blockSignals(True)
            controls["legend"].setChecked(src["legend"].isChecked())
            controls["shots"].setText(src["shots"].text())
            controls["data"].setCurrentIndex(src["data"].currentIndex())
            controls["every"].setValue(src["every"].value())
            for widget in controls.values():
                widget.blockSignals(False)

    def _curve_controls_changed(self, source: str) -> None:
        self._sync_curve_controls(source)
        self.draw_curves()

    def set_curve_options(self, shots: str | None = None, legend: bool | None = None,
                          data: str | None = None) -> None:
        """Set the I(q) / Kratky options (both plots) and redraw."""
        controls = self.curve_controls["iq"]
        if shots is not None:
            controls["shots"].setText(shots)
        if legend is not None:
            controls["legend"].blockSignals(True)
            controls["legend"].setChecked(legend)
            controls["legend"].blockSignals(False)
        if data is not None:
            index = controls["data"].findData(data)
            controls["data"].blockSignals(True)
            controls["data"].setCurrentIndex(max(index, 0))
            controls["data"].blockSignals(False)
        self._curve_controls_changed("iq")

    def show_all_shots(self) -> None:
        self.set_curve_options(shots="")

    def show_every_nth(self) -> None:
        n = self.curve_controls["iq"]["every"].value()
        numbers = [s.shot for s in self.shots] or list(range(1, len(self.times) + 1))
        chosen = numbers[::max(n, 1)]
        if numbers and chosen[-1] != numbers[-1]:
            chosen.append(numbers[-1])            # always include the last shot
        self.set_curve_options(shots=", ".join(str(k) for k in chosen))

    def draw_curves(self) -> None:
        import matplotlib as mpl
        if not hasattr(self, "curve_controls") or "kratky" not in self.curve_controls:
            return
        items, note = self._curves_to_plot()
        legend = self.curve_controls["iq"]["legend"].isChecked()
        subtracted = self.curve_controls["iq"]["data"].currentData() == "bsub"
        all_shots = [s.shot for s in self.shots] or [1]
        # colours follow the shot number over the whole series, so a shot keeps its colour
        norm = mpl.colors.Normalize(vmin=min(all_shots), vmax=max(max(all_shots), min(all_shots) + 1))
        cmap = mpl.colormaps["viridis"]
        for page, kratky in ((self.iq_page, False), (self.kratky_page, True)):
            page.figure.clear()
            ax = page.figure.add_subplot(111)
            if not items:
                ax.text(0.5, 0.5, note or "Averaged (background-subtracted) shots appear here", ha="center",
                        va="center", transform=ax.transAxes, color="0.4")
            else:
                for shot, curve in items:
                    colour = cmap(norm(shot.shot))
                    label = f"shot {shot.shot} ({shot.time_ms:.3g} ms)"
                    if kratky:
                        ax.plot(curve.q, curve.intensity * curve.q ** 2, "-", color=colour, lw=1, label=label)
                    else:
                        positive = curve.intensity > 0
                        ax.loglog(curve.q[positive], curve.intensity[positive], "-", color=colour, lw=1,
                                  label=label)
                times = [s.time_ms for s, _ in items]
                bar = page.figure.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), ax=ax)
                bar.set_label(f"Shot  (shown: reaction time {min(times):.3g} – {max(times):.3g} ms)")
                ax.set_title(("Background-subtracted" if subtracted else "Averaged (not subtracted)")
                             + f" — {len(items)} of {len(self.shots)} shots")
                if legend:
                    ax.legend(fontsize=7, ncol=2 if len(items) > 12 else 1, loc="best")
                if kratky:
                    ax.set_xlim(0, min(0.4, float(max(c.q.max() for _, c in items))))
            ax.set_xlabel("q (Å⁻¹)")
            ax.set_ylabel("I(q)·q²" if kratky else "I(q)")
            page.canvas.draw()

    def draw_check(self) -> None:
        if not hasattr(self, "check_page"):
            return
        page = self.check_page
        page.figure.clear()
        ax = page.figure.add_subplot(111)
        k = self.check_spin.value()
        shot = next((s for s in self.shots if s.shot == k), None)
        if shot is None or not shot.curves:
            ax.text(0.5, 0.5, "After processing: the injections of one shot, outliers in red",
                    ha="center", va="center", transform=ax.transAxes, color="0.4")
            ax.set_xlabel("q (Å⁻¹)")
            ax.set_ylabel("I(q)")
            self.check_label.setText("")
        else:
            draw_shot(ax, shot, self.run.files.name if self.run is not None else "")
            text = (f"{len(shot.serials)} injections; outliers: "
                    + (", ".join(str(s) for s in shot.outliers) or "none"))
            if shot.figure_path:
                text += f"; saved {os.path.basename(shot.figure_path)}"
            self.check_label.setText(text)
        page.canvas.draw()

    # -- settings file ------------------------------------------------------------------------------------

    def session_dict(self) -> dict:
        return {
            "version": SESSION_VERSION, "kind": "pyBioSAXSmat TR-SAXS settings",
            "data_dir": self.data_edit.text(), "result_dir": self.result_edit.text(),
            "background": self.bkg_edit.text(), "sample": self.sample_box.currentText(),
            "serials": self.serial_edit.text(), "shots": self.shots_spin.value(),
            "exposure_ms": self.exposure_spin.value(), "period_ms": self.period_spin.value(),
            "dead_volume_ul": self.deadvol_spin.value(), "flow_ml_s": self.flow_spin.value(),
            "duration_ms": self.duration_spin.value(), "delay_ms": self.delay_spin.value(),
            "program": self.program().to_dict(), "alpha": self.alpha_spin.value(),
            "remove_outliers": self.outlier_check.isChecked(), "outlier_method": self.method_box.currentData(),
            "outlier_q": [self.oq1_spin.value(), self.oq2_spin.value()],
            "outlier_sigma": [self.severe_spin.value(), self.minor_spin.value()],
            "autorg": self.autorg_check.isChecked(), "notes": self.notes_edit.text(),
            "save_figures": self.figures_check.isChecked(),
        }

    def _on_save_session(self) -> None:
        start = os.path.join(self.result_edit.text() or self._session.start_directory(),
                             f"{self.sample_box.currentText() or 'TR'}_settings.json")
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save TR settings", start, "JSON (*.json)")
        if path:
            self.save_session(path)

    def save_session(self, path: str) -> bool:
        try:
            os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(self.session_dict(), handle, indent=2)
        except OSError as exc:
            self._report("Save TR settings", [("error", str(exc))])
            return False
        self._report("Save TR settings", [("ok", path)])
        return True

    def _on_load_session(self) -> None:
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Load TR settings",
                                                        self.result_edit.text() or self._session.start_directory(),
                                                        "JSON (*.json);;All files (*)")
        if path:
            self.load_session(path)

    def load_session(self, path: str) -> bool:
        try:
            with open(path, encoding="utf-8") as handle:
                data = json.load(handle)
            if not isinstance(data, dict):
                raise ValueError("not a settings file")
        except (OSError, ValueError) as exc:
            self._report("Load TR settings", [("error", f"{os.path.basename(path)}: {exc}")])
            return False
        self.data_edit.setText(str(data.get("data_dir", "")))
        self.result_edit.setText(str(data.get("result_dir", "")))
        self.bkg_edit.setText(str(data.get("background", "")))
        self.refresh_samples()
        self.sample_box.setEditText(str(data.get("sample", "")))
        self.serial_edit.setText(str(data.get("serials", "")))
        for spin, key in ((self.exposure_spin, "exposure_ms"), (self.period_spin, "period_ms"),
                          (self.deadvol_spin, "dead_volume_ul"), (self.flow_spin, "flow_ml_s"),
                          (self.duration_spin, "duration_ms"), (self.delay_spin, "delay_ms"),
                          (self.alpha_spin, "alpha")):
            if key in data:
                spin.setValue(float(data[key]))
        if "shots" in data:
            self.shots_spin.setValue(int(data["shots"]))
        if isinstance(data.get("program"), dict):
            self.set_program(StoppedFlowProgram.from_dict(data["program"]))
        self.outlier_check.setChecked(bool(data.get("remove_outliers", True)))
        index = self.method_box.findData(data.get("outlier_method", "chi2"))
        if index >= 0:
            self.method_box.setCurrentIndex(index)
        q = data.get("outlier_q")
        if isinstance(q, list) and len(q) == 2:
            self.oq1_spin.setValue(float(q[0]))
            self.oq2_spin.setValue(float(q[1]))
        sigma = data.get("outlier_sigma")
        if isinstance(sigma, list) and len(sigma) == 2:
            self.severe_spin.setValue(float(sigma[0]))
            self.minor_spin.setValue(float(sigma[1]))
        self.autorg_check.setChecked(bool(data.get("autorg", True)))
        self.notes_edit.setText(str(data.get("notes", "")))
        self.figures_check.setChecked(bool(data.get("save_figures", True)))
        self.update_timing()
        self._report("Load TR settings", [("ok", path)])
        return True

    # -- messages -----------------------------------------------------------------------------------

    def _report(self, title: str, lines: list[tuple[str, str]]) -> None:
        stamp = datetime.datetime.now().strftime("%H:%M:%S")
        parts = [f"<b>{stamp} — {html.escape(title)}</b>"]
        for level, text in lines:
            colour = MESSAGE_COLOURS.get(level)
            text = html.escape(text)
            parts.append(f"<span style='color:{colour}'>{text}</span>" if colour else text)
        self.messages.append("<br>".join(parts))
        bar = self.messages.verticalScrollBar()
        bar.setValue(bar.maximum())


def compress(numbers: list[int]) -> str:
    """[35, 36, 37, 40] -> "35:37, 40" (bioSAXSmat2's serial sequence style)."""
    parts, start, prev = [], None, None
    for n in numbers:
        if start is None:
            start = prev = n
        elif n == prev + 1:
            prev = n
        else:
            parts.append(f"{start}" if start == prev else f"{start}:{prev}")
            start = prev = n
    if start is not None:
        parts.append(f"{start}" if start == prev else f"{start}:{prev}")
    return ", ".join(parts)
