"""The SEC-SAXS tab (bioSAXSmat2's SEC tab).

Left, top to bottom:

* **Folders** -- the SAXS 1-D folder and the results folder (default
  ``SAXS/Averaged`` and ``Processed/SEC`` below the measurement folder).
* **SAXS integration** -- serial1, q range and area cut-off; *Run* integrates
  every frame in a worker thread and writes ``IqArea_vs_N_<name>.dat``;
  *Load IqArea_vs_N file…* reloads one (ours or MATLAB's) to process again.
* **Frame ranges** -- buffer and sample ranges with their file tags.  Select a
  row and drag across the *SAXS integral vs frame* plot to set it; *Average
  ticked ranges* writes ``<sample><tag>_<serial1>.avg``.
* **Baseline** -- two buffer zones (also set by dragging), a straight-line
  fit, and *Apply* to scale every frame by 1/(1 + dSc·(k − J0)) when averaging.
* **UV overlay** -- FPLC UV files and the wavelength shown (260 / 280 nm),
  flow rate, frame period and delay that map frames to elution volume, *Align
  at peak*, labels and axis limits.
* **Sample concentration** -- molecule and OD → µg/mL coefficient (RNA 40,
  ssDNA 33, dsDNA 50 at 260 nm; protein MW/ε280 at 280 nm), UV cell path
  (2 mm ÄKTAmicro by default), frames N; *Estimate* maps the frames onto the
  aligned UV profile and averages the concentration.
* **Settings file** -- save / load all of the above as JSON.
* **Messages**.

Right: three plots -- *SAXS integral vs frame*, *UV overlay* (UV left axis,
SAXS right axis, frame numbers on top) and *Averaged curves*, with the
background-subtraction panel below it (first ``*_bkg1`` minus first
``*_peak1`` by default, α = 1, β = 0 → ``<sample>_bsub.dat``).
"""

from __future__ import annotations

import datetime
import html
import json
import math
import os

import numpy as np
from matplotlib.widgets import SpanSelector

from ..model.session import Session
from ..oned.curves import read_curve
from ..oned.subtract import bsub_path, subtract, write_bsub
from ..viewer.qtcompat import Figure, FigureCanvasQTAgg, NavigationToolbar2QT, QtCore, QtGui, QtWidgets
from ..viewer.style import panel_width
from ..viewer.typed_spin import TypedDoubleSpinBox, TypedSpinBox
from .series import (DEFAULT_AREA_CUTOFF, DEFAULT_Q_RANGE, IqArea, SecSeries, average_frames, average_name,
                     find_series, find_series_by_template, fit_baseline, frame_period, integrate_series,
                     iqarea_path,
                     read_iqarea, write_iqarea, write_sec_average)
from .concentration import (DEFAULT_PATH_MM, NUCLEIC_COEFFICIENTS, PATH_PRESETS_MM, UV_LINEAR_LIMIT_MAU,
                            estimate, mass_balance,
                            mean_in_windows, protein_parameters, write_concentrations)
from .uv import (DEFAULT_DELAY, DEFAULT_FLOW, DEFAULT_PERIOD, UVTrace, align_delay, frames_to_volume, read_uv,
                 volume_to_frames)

MESSAGE_COLOURS = {"warn": "#c86400", "error": "#c8281e"}
KIND_COLOURS = {"Buffer": "tab:blue", "Sample": "tab:orange"}
UV_COLOURS = ["tab:blue", "tab:green", "tab:purple", "tab:cyan", "tab:olive", "tab:brown", "black"]
SAXS_COLOUR = "tab:red"
CORRECTED_COLOUR = "tab:blue"
DEFAULT_RANGES = [("Buffer", 100, 150, "_bkg1"), ("Buffer", 600, 650, "_bkg2"),
                  ("Sample", 250, 260, "_peak1"), ("Sample", 300, 310, "_peak2")]
RANGE_COLUMNS = ["Use", "Kind", "First", "Last", "Tag", "Good frames", "Output"]
COL_USE, COL_KIND, COL_FIRST, COL_LAST, COL_TAG, COL_GOOD, COL_OUTPUT = range(7)
DRAG_TARGETS = ["Selected range row", "Baseline zone 1", "Baseline zone 2"]
WAVELENGTHS = [("260 nm", 260), ("280 nm", 280), ("All channels", 0)]
MOLECULES = [("RNA", "RNA (260 nm)"), ("ssDNA", "ssDNA (260 nm)"), ("dsDNA", "dsDNA (260 nm)"),
             ("protein", "Protein (280 nm)"), ("other", "Other (type the coefficient)")]
PATH_CHOICES = [(f"{value:g} mm" + (" (ÄKTAmicro)" if value == DEFAULT_PATH_MM else ""), value)
                for value in PATH_PRESETS_MM] + [("Other", 0.0)]
CONC_COLUMNS = ["Range", "Frames N", "Volume (mL)", "UV (mAU)", "c (mg/mL)", "c (µM)", "c capillary (mg/mL)"]
SESSION_VERSION = 1
KEY_SAXS = "sec/saxs_dir"
KEY_RESULTS = "sec/result_dir"
KEY_FLOW = "sec/flow"
KEY_PERIOD = "sec/period"


class IntegrateWorker(QtCore.QThread):
    progress = QtCore.pyqtSignal(int, int, str)
    done = QtCore.pyqtSignal(object)
    failed = QtCore.pyqtSignal(str)

    def __init__(self, series: SecSeries, q_range, cutoff, parent=None) -> None:
        super().__init__(parent)
        self.series, self.q_range, self.cutoff = series, q_range, cutoff
        self._stop = False

    def stop(self) -> None:
        self._stop = True

    def run(self) -> None:  # noqa: D401 - QThread entry point
        try:
            iq = integrate_series(self.series, self.q_range, self.cutoff,
                                  on_progress=self.progress.emit, should_stop=lambda: self._stop)
        except Exception as exc:          # reported in the GUI thread, never raised in Qt
            self.failed.emit(f"{type(exc).__name__}: {exc}")
            return
        self.done.emit(iq)


class PlotPage(QtWidgets.QWidget):
    """A matplotlib figure with its toolbar."""

    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        self.figure = Figure(figsize=(7, 5), layout="constrained")
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.toolbar)
        layout.addWidget(self.canvas, 1)

    @property
    def navigating(self) -> bool:
        return bool(getattr(self.toolbar, "mode", ""))


class SecPanel(QtWidgets.QWidget):
    status_message = QtCore.pyqtSignal(str)

    def __init__(self, session: Session, settings: QtCore.QSettings | None = None,
                 parent: QtWidgets.QWidget | None = None) -> None:
        super().__init__(parent)
        self._session = session
        self._settings = settings
        self.worker: IntegrateWorker | None = None
        self.series: SecSeries | None = None
        self.iq: IqArea | None = None
        self.baseline = None
        self.uv_traces: list[UVTrace] = []
        self.averages = []
        self.bsub_curves = []           # (result, bsub path, sample path, background path)
        self._show_choice = True        # draw the chosen background / sample (off after Clear plot)
        self._curve_cache: dict[str, tuple[float, object]] = {}
        self.conc_results = []
        self._range_artists: list = []
        self._overlay_limits: dict[str, tuple[float, float]] = {}
        self._span = None
        self._filling_table = False

        controls = self._build_controls()
        scroll = QtWidgets.QScrollArea()
        scroll.setWidget(controls)
        scroll.setWidgetResizable(True)
        scroll.setHorizontalScrollBarPolicy(QtCore.Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        left_width = panel_width(scroll, controls)

        self.plots = QtWidgets.QTabWidget()
        self.area_page = PlotPage()
        self.overlay_page = PlotPage()
        self.curves_page = PlotPage()
        self.plots.addTab(self.area_page, "SAXS integral vs frame")
        self.plots.addTab(self.overlay_page, "UV overlay")
        curves = QtWidgets.QWidget()
        box = QtWidgets.QVBoxLayout(curves)
        box.setContentsMargins(0, 0, 0, 0)
        box.addWidget(self.curves_page, 1)
        box.addWidget(self._build_bsub())
        self.plots.addTab(curves, "Averaged curves")

        splitter = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        splitter.addWidget(scroll)
        splitter.addWidget(self.plots)
        splitter.setStretchFactor(0, 0)
        splitter.setStretchFactor(1, 1)
        splitter.setSizes([left_width, 940])
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(splitter)

        self.draw_area()
        self.draw_overlay()
        self.draw_curves()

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
        spin.setRange(0, 10_000_000)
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

    def _float_setting(self, key: str, default: float) -> float:
        try:
            return float(self._setting(key, str(default)))
        except ValueError:
            return default

    # -- construction ----------------------------------------------------------------

    def _build_controls(self) -> QtWidgets.QWidget:
        panel = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(panel)
        layout.setContentsMargins(4, 4, 4, 4)

        folders = QtWidgets.QGroupBox("Folders")
        form = QtWidgets.QVBoxLayout(folders)
        form.addWidget(self._button("Measurement folder…", self._on_choose_root,
                                    "Sets SAXS/Averaged and Processed/SEC below the measurement folder"))
        self.saxs_edit = QtWidgets.QLineEdit(self._setting(KEY_SAXS, ""))
        self.result_edit = QtWidgets.QLineEdit(self._setting(KEY_RESULTS, ""))
        self.result_edit.editingFinished.connect(lambda: self.refresh_bsub_files() if hasattr(self, "bkg_box")
                                                 else None)
        for label, edit, title in (("1-D SAXS data", self.saxs_edit, "SAXS 1-D folder"),
                                   ("Results (IqArea_vs_N, averaged curves)", self.result_edit,
                                    "Results folder")):
            form.addWidget(QtWidgets.QLabel(label))
            form.addWidget(self._row(edit, self._button("…", lambda e=edit, t=title: self._choose_folder(e, t))))
        layout.addWidget(folders)

        integ = QtWidgets.QGroupBox("SAXS integration (IqArea_vs_N)")
        grid = QtWidgets.QFormLayout(integ)
        self.serial_spin = self._int_spin(1, "serial1 of the SEC run: files *_<serial1>_<frame>.dat")
        grid.addRow("Serial1", self.serial_spin)
        self.qlow_spin = self._spin(DEFAULT_Q_RANGE[0], 4, 0.0, 10.0, "Integral of I(q) dq from q low …")
        self.qhigh_spin = self._spin(DEFAULT_Q_RANGE[1], 4, 0.0, 10.0, "… to q high (Å⁻¹)")
        grid.addRow("q range (Å⁻¹)", self._row(self.qlow_spin, "to", self.qhigh_spin))
        self.cut_low_spin = self._spin(DEFAULT_AREA_CUTOFF[0], 4, -1e9, 1e9,
                                       "Frames whose integral is outside the cut-off are outliers")
        self.cut_high_spin = self._spin(DEFAULT_AREA_CUTOFF[1], 4, -1e9, 1e9,
                                        "Frames whose integral is outside the cut-off are outliers "
                                        "(e.g. frames not normalised by It)")
        grid.addRow("Area cut-off", self._row(self.cut_low_spin, "to", self.cut_high_spin))
        self.run_button = self._button("Run SAXS integration", self.start_integration,
                                       "Integrate every frame and write IqArea_vs_N_<name>.dat")
        self.stop_button = self._button("Stop", self.stop)
        self.stop_button.setEnabled(False)
        grid.addRow(self._row(self.run_button, self.stop_button))
        grid.addRow(self._button("Load IqArea_vs_N file…", self._on_load_iqarea,
                                 "Reload a saved integration (from this program or MATLAB) to process again"))
        self.progress = QtWidgets.QProgressBar()
        self.progress.setFormat("%v / %m")
        grid.addRow(self.progress)
        self.series_label = QtWidgets.QLabel("No series yet.")
        self.series_label.setWordWrap(True)
        grid.addRow(self.series_label)
        layout.addWidget(integ)

        ranges = QtWidgets.QGroupBox("Frame ranges to average")
        rbox = QtWidgets.QVBoxLayout(ranges)
        self.range_table = QtWidgets.QTableWidget(0, len(RANGE_COLUMNS))
        self.range_table.setHorizontalHeaderLabels(RANGE_COLUMNS)
        self.range_table.verticalHeader().setVisible(False)
        self.range_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.range_table.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.SingleSelection)
        header = self.range_table.horizontalHeader()
        header.setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        header.setStretchLastSection(True)
        self.range_table.setMinimumHeight(170)
        self.range_table.itemChanged.connect(self._on_range_item_changed)
        rbox.addWidget(self.range_table)
        for kind, first, last, tag in DEFAULT_RANGES:
            self.add_range(kind, first, last, tag, use=False)
        rbox.addWidget(self._row(self._button("Add row", lambda: self.add_range("Sample", 0, 0, "", use=False)),
                                 self._button("Remove row", self.remove_range)))
        self.drag_box = QtWidgets.QComboBox()
        self.drag_box.addItems(DRAG_TARGETS)
        self.drag_box.setToolTip("What a drag across the SAXS integral plot sets")
        rbox.addWidget(self._row("Drag on plot sets", self.drag_box))
        rbox.addWidget(self._button("Average ticked ranges", self.average_ranges,
                                    "Average the good frames of each ticked range → <sample><tag>_<serial1>.avg"))
        layout.addWidget(ranges)

        base = QtWidgets.QGroupBox("Baseline correction")
        bform = QtWidgets.QFormLayout(base)
        self.zone_spins = [self._int_spin(v) for v in (100, 150, 600, 650)]
        for spin in self.zone_spins:
            spin.setToolTip("Buffer frames before and after the peak(s); the baseline is fitted to them")
            spin.valueChanged.connect(lambda _v: self._draw_range_artists())
        bform.addRow("Zone 1", self._row(self.zone_spins[0], "to", self.zone_spins[1]))
        bform.addRow("Zone 2", self._row(self.zone_spins[2], "to", self.zone_spins[3]))
        bform.addRow(self._row(self._button("Zones from buffer rows", self.zones_from_buffers,
                                            "Copy the first two buffer ranges of the table"),
                               self._button("Fit baseline", self.fit_baseline_clicked,
                                            "Straight line through the zones' integrals")))
        self.apply_baseline_check = QtWidgets.QCheckBox("Apply baseline correction (averaging and overlay)")
        self.apply_baseline_check.toggled.connect(lambda _c: self._baseline_toggled())
        bform.addRow(self.apply_baseline_check)
        self.baseline_label = QtWidgets.QLabel("No baseline fitted.")
        self.baseline_label.setWordWrap(True)
        bform.addRow(self.baseline_label)
        layout.addWidget(base)

        uv = QtWidgets.QGroupBox("UV overlay")
        uform = QtWidgets.QFormLayout(uv)
        uform.addRow(self._row(self._button("Load UV file(s)…", self._on_load_uv,
                                            "FPLC elution files (.asc from UNICORN, or x/y text)"),
                               self._button("Remove all", self.clear_uv)))
        self.wavelength_box = QtWidgets.QComboBox()
        for text, value in WAVELENGTHS:
            self.wavelength_box.addItem(text, value)
        self.wavelength_box.setToolTip("Which UV channel to show (and use for the concentration). 260 nm for "
                                       "RNA / DNA, 280 nm for proteins.")
        self.wavelength_box.currentIndexChanged.connect(lambda _i: self.select_wavelength())
        uform.addRow("UV wavelength", self.wavelength_box)
        self.uv_list = QtWidgets.QListWidget()
        self.uv_list.setMaximumHeight(90)
        self.uv_list.setToolTip("Ticked curves are drawn; the first ticked one is used by Align at peak")
        self.uv_list.itemChanged.connect(lambda _i: self.draw_overlay(keep_view=True))
        uform.addRow(self.uv_list)
        self.flow_spin = self._spin(self._float_setting(KEY_FLOW, DEFAULT_FLOW), 4, 1e-6, 1e4)
        self.period_spin = self._spin(self._float_setting(KEY_PERIOD, DEFAULT_PERIOD), 4, 1e-6, 1e6)
        self.delay_spin = self._spin(DEFAULT_DELAY, 2, -1e7, 1e7)
        self.flow_spin.setToolTip("FPLC flow rate, mL/min")
        self.period_spin.setToolTip("Time between SAXS frames, s")
        self.delay_spin.setToolTip("Time from the UV volume 0 to SAXS frame 0, s: V = (k·period + delay)·flow/60")
        for spin in (self.flow_spin, self.period_spin, self.delay_spin):
            spin.valueChanged.connect(lambda _v: self.draw_overlay(keep_view=True))
        uform.addRow("Flow rate (mL/min)", self.flow_spin)
        uform.addRow("Frame period (s)", self._row(self.period_spin, self._button(
            "From file times", self.period_from_files,
            "Seconds per frame from the 'Date & Time' of the first and last frame")))
        uform.addRow("Delay (s)", self.delay_spin)
        uform.addRow(self._button("Align UV and SAXS at peak", self.align_at_peak,
                                  "Set the delay so the two maxima coincide. Each maximum is searched in the "
                                  "part of its plot on screen: zoom in first to skip other peaks."))
        self.title_edit = QtWidgets.QLineEdit("SEC-SAXS")
        self.uv_label_edit = QtWidgets.QLineEdit("UV absorbance (mAU)")
        self.saxs_label_edit = QtWidgets.QLineEdit("SAXS integral (a.u.)")
        for edit in (self.title_edit, self.uv_label_edit, self.saxs_label_edit):
            edit.editingFinished.connect(lambda: self.draw_overlay(keep_view=True))
        uform.addRow("Title", self.title_edit)
        uform.addRow("Left label", self.uv_label_edit)
        uform.addRow("Right label", self.saxs_label_edit)
        self.limit_spins = {}
        for key, label in (("x", "Volume (mL)"), ("uv", "UV y"), ("saxs", "SAXS y")):
            low, high = self._spin(0.0, 5, -1e12, 1e12), self._spin(1.0, 5, -1e12, 1e12)
            self.limit_spins[key] = (low, high)
            uform.addRow(label, self._row(low, "to", high))
        uform.addRow(self._row(self._button("Apply limits", self.apply_limits),
                               self._button("Auto limits", self.auto_limits)))
        layout.addWidget(uv)
        layout.addWidget(self._build_concentration())

        files = QtWidgets.QGroupBox("Settings file")
        fbox = QtWidgets.QHBoxLayout(files)
        fbox.addWidget(self._button("Save SEC settings…", self._on_save_session,
                                    "Folders, integration, ranges, baseline and UV overlay as JSON"))
        fbox.addWidget(self._button("Load SEC settings…", self._on_load_session))
        layout.addWidget(files)

        messages = QtWidgets.QGroupBox("Messages")
        mbox = QtWidgets.QVBoxLayout(messages)
        self.messages = QtWidgets.QTextEdit()
        self.messages.setReadOnly(True)
        self.messages.setMinimumHeight(8 * self.messages.fontMetrics().lineSpacing() + 12)
        mbox.addWidget(self.messages)
        mbox.addWidget(self._button("Clear", self.messages.clear))
        layout.addWidget(messages)
        layout.addStretch(1)
        return panel

    def _build_concentration(self) -> QtWidgets.QWidget:
        box = QtWidgets.QGroupBox("Sample concentration (from UV)")
        form = QtWidgets.QFormLayout(box)
        self.molecule_box = QtWidgets.QComboBox()
        for key, text in MOLECULES:
            self.molecule_box.addItem(text, key)
        self.molecule_box.setToolTip("Sets the OD → concentration coefficient and the UV wavelength "
                                     "(260 nm for RNA / DNA, 280 nm for protein)")
        self.molecule_box.currentIndexChanged.connect(lambda _i: self._molecule_changed())
        form.addRow("Molecule", self.molecule_box)
        self.coef_spin = self._spin(NUCLEIC_COEFFICIENTS["RNA"], 3, 0.0, 1e7,
                                    "Concentration giving A = 1 over 1 cm, µg/mL (RNA 40, ssDNA 33, dsDNA 50 at "
                                    "260 nm; protein MW/ε280 × 1000 at 280 nm). Editable.")
        self.coef_label = QtWidgets.QLabel("at 260 nm")
        form.addRow("OD → µg/mL (1 cm)", self._row(self.coef_spin, self.coef_label))
        self.sequence_edit = QtWidgets.QPlainTextEdit()
        self.sequence_edit.setPlaceholderText("Protein sequence (one-letter, FASTA header allowed)")
        self.sequence_edit.setMaximumHeight(64)
        form.addRow(self.sequence_edit)
        self.cystine_check = QtWidgets.QCheckBox("Cys pairs form disulfides")
        self.cystine_check.setChecked(True)
        self.cystine_check.setToolTip("Each cystine adds 125 M⁻¹cm⁻¹ at 280 nm; untick for reduced Cys")
        form.addRow(self._row(self.cystine_check,
                              self._button("From sequence", self.protein_from_sequence,
                                           "ε280 (Pace et al. 1995, as ProtParam) and MW from the sequence")))
        self.eps_spin = self._spin(0.0, 0, 0.0, 1e8, "Molar extinction coefficient at 280 nm, M⁻¹cm⁻¹")
        self.mw_spin = self._spin(0.0, 1, 0.0, 1e9, "Molecular weight, Da (also gives µM for any molecule)")
        for spin in (self.eps_spin, self.mw_spin):
            spin.valueChanged.connect(lambda _v: self._protein_coefficient())
        form.addRow("ε280 (M⁻¹cm⁻¹)", self.eps_spin)
        form.addRow("MW (Da)", self.mw_spin)
        self.path_box = QtWidgets.QComboBox()
        for text, value in PATH_CHOICES:
            self.path_box.addItem(text, value)
        self.path_box.currentIndexChanged.connect(lambda _i: self._path_choice_changed())
        self.path_spin = self._spin(DEFAULT_PATH_MM, 3, 1e-3, 1e3, "Path length of the FPLC UV flow cell, mm")
        self.path_spin.valueChanged.connect(lambda _v: self._path_value_changed())
        form.addRow("UV cell path", self._row(self.path_box, self.path_spin, "mm"))
        self.n_first_spin = self._int_spin(0, "First SAXS frame N of the sample")
        self.n_last_spin = self._int_spin(0, "Last SAXS frame N of the sample")
        form.addRow("Frames N", self._row(self.n_first_spin, "to", self.n_last_spin,
                                          self._button("From ranges table", self.n_range_from_table,
                                                       "The selected row, else the first ticked Sample row")))
        self.mass_low_spin = self._spin(0.0, 4, -1e6, 1e6, "Peak window for the capillary value, mL")
        self.mass_high_spin = self._spin(0.0, 4, -1e6, 1e6, "Peak window for the capillary value, mL "
                                                            "(low ≥ high: the whole UV profile)")
        form.addRow("Peak window (mL)", self._row(self.mass_low_spin, "to", self.mass_high_spin,
                                                  self._button("From plot view", self.window_from_view,
                                                               "The volume range on screen in the UV overlay")))
        form.addRow(self._row(self._button("Estimate sample concentration", self.estimate_concentration,
                                           "Map frames N onto the aligned UV profile and average the "
                                           "concentration over them (align first)"),
                              self._button("Clear table", self.clear_concentrations)))
        self.conc_table = QtWidgets.QTableWidget(0, len(CONC_COLUMNS))
        self.conc_table.setHorizontalHeaderLabels(CONC_COLUMNS)
        self.conc_table.verticalHeader().setVisible(False)
        self.conc_table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.conc_table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.ResizeMode.ResizeToContents)
        self.conc_table.setMinimumHeight(110)
        form.addRow(self.conc_table)
        note = QtWidgets.QLabel("c: UV at the frames' elution volumes, averaged over the frames. c capillary: "
                                "the frames' excess SAXS integral scaled to the UV mass in the peak window -- the "
                                "concentration in the SAXS capillary, where the peak is smeared (one species "
                                "assumed).")
        note.setWordWrap(True)
        form.addRow(note)
        self._molecule_changed()
        return box

    def _build_bsub(self) -> QtWidgets.QWidget:
        """Background subtraction of the averaged curves, below the Averaged curves plot."""
        box = QtWidgets.QGroupBox("Background subtraction:  I_sub = I_sample − α·I_background − β")
        layout = QtWidgets.QVBoxLayout(box)
        self.bkg_box = QtWidgets.QComboBox()
        self.sample_box = QtWidgets.QComboBox()
        for combo in (self.bkg_box, self.sample_box):
            combo.setSizeAdjustPolicy(QtWidgets.QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
            combo.setMinimumContentsLength(14)
        self.bkg_box.setToolTip("Default: the background just averaged (else the first *_bkg1); "
                                "it is drawn dashed in the plot")
        self.sample_box.setToolTip("Default: the sample just averaged (else the first *_peak1); "
                                   "it is drawn in the plot")
        for combo in (self.bkg_box, self.sample_box):
            combo.currentIndexChanged.connect(self._on_bsub_choice)
        # Background and Sample side by side, each half the width (user request 2026-12-14)
        files = QtWidgets.QHBoxLayout()
        files.setSpacing(4)
        files.addWidget(QtWidgets.QLabel("Background"))
        files.addWidget(self.bkg_box, 1)
        browse = self._button("…", lambda: self._browse_bsub(self.bkg_box), "Choose any 1-D file")
        browse.setMaximumWidth(36)
        files.addWidget(browse)
        files.addSpacing(16)
        files.addWidget(QtWidgets.QLabel("Sample"))
        files.addWidget(self.sample_box, 1)
        browse = self._button("…", lambda: self._browse_bsub(self.sample_box), "Choose any 1-D file")
        browse.setMaximumWidth(36)
        files.addWidget(browse)
        layout.addLayout(files)
        self.alpha_spin = self._spin(1.0, 4, -1e6, 1e6, "Scale of the background (normally close to 1)")
        self.beta_spin = self._spin(0.0, 6, -1e9, 1e9, "Constant subtracted as well (normally close to 0)")
        # alpha and beta labels right next to their values
        params = QtWidgets.QHBoxLayout()
        params.setSpacing(4)
        width = self.alpha_spin.fontMetrics().horizontalAdvance("-0.000000000") + 24
        for label, spin in (("α", self.alpha_spin), ("β", self.beta_spin)):
            spin.setFixedWidth(width)
            params.addWidget(QtWidgets.QLabel(label))
            params.addWidget(spin)
            params.addSpacing(16)
        params.addStretch(1)
        layout.addLayout(params)
        layout.addWidget(self._row(self._button("Refresh list", self.refresh_bsub_files,
                                              "List the averages of this session and the .avg files of the "
                                              "results folder"),
                                 self._button("Subtract, save and plot", self.subtract_background,
                                              "Write <sample>_bsub.dat in the results folder and plot it"),
                                 self._button("Clear plot", self.clear_averages,
                                              "Remove all curves from the plot (files are kept)")))
        return box

    # -- folders ------------------------------------------------------------------------

    def set_root(self, root: str) -> None:
        self.saxs_edit.setText(os.path.join(root, "SAXS", "Averaged"))
        self.result_edit.setText(os.path.join(root, "Processed", "SEC"))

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

    def _start_dir(self) -> str:
        folder = self.result_edit.text().strip()
        return folder if os.path.isdir(folder) else self._session.start_directory()

    # -- integration ------------------------------------------------------------------------

    def start_integration(self) -> bool:
        if self.worker is not None:
            return False
        folder = self.saxs_edit.text().strip()
        q_range = (self.qlow_spin.value(), self.qhigh_spin.value())
        cutoff = (self.cut_low_spin.value(), self.cut_high_spin.value())
        if q_range[0] >= q_range[1] or cutoff[0] >= cutoff[1]:
            self._report("SAXS integration", [("error", "q low must be below q high, and the cut-off "
                                                        "low below its high")])
            return False
        if not self.result_edit.text().strip():
            self._report("SAXS integration", [("error", "Choose a results folder.")])
            return False
        try:
            series = find_series(folder, self.serial_spin.value())
        except (FileNotFoundError, OSError) as exc:
            self._report("SAXS integration", [("error", str(exc))])
            return False
        self._store(KEY_SAXS, folder)
        self._store(KEY_RESULTS, self.result_edit.text().strip())
        self.series = series
        lines = [("ok", f"{series.template}: {len(series)} frames in {folder}")]
        if series.others:
            lines.append(("warn", "Other samples with the same serial1 (not used): " + ", ".join(series.others)))
        self._report("SAXS integration", lines)
        self.progress.setRange(0, len(series))
        self.progress.setValue(0)
        self.worker = IntegrateWorker(series, q_range, cutoff, self)
        self.worker.progress.connect(lambda done, total, _t: self.progress.setValue(done))
        self.worker.done.connect(self._on_integrated)
        self.worker.failed.connect(lambda message: self._report("SAXS integration failed", [("error", message)]))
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

    def _on_thread_finished(self) -> None:
        self.worker = None
        self.run_button.setEnabled(True)
        self.stop_button.setEnabled(False)

    def _on_integrated(self, iq: IqArea) -> None:
        if iq.stopped:
            self._report("SAXS integration", [("warn", f"Stopped after {len(iq) + len(iq.outliers)} frames; "
                                                       "nothing written.")])
            return
        lines = []
        if not len(iq):
            self._report("SAXS integration", [("error", f"All {len(iq.outliers)} frames are outside the area "
                                                        f"cut-off {iq.area_cutoff[0]:g}–{iq.area_cutoff[1]:g}. "
                                                        "Widen the cut-off (are the data normalised?).")])
            return
        iq.result_folder = self.result_edit.text().strip()
        try:
            path = write_iqarea(iqarea_path(iq.result_folder, iq.template), iq)
            lines.append(("ok", f"Written: {path}"))
        except OSError as exc:
            lines.append(("error", f"Could not write the IqArea_vs_N file: {exc}"))
        self._set_iq(iq)
        lines.insert(0, ("ok", f"{len(iq)} good frames, integral {iq.areas.min():.5g} – {iq.areas.max():.5g}"))
        lines.append(("warn" if iq.outliers else "ok", "Outliers (outside the cut-off): "
                      + (", ".join(map(str, iq.outliers)) or "none")))
        lines.append(("warn" if iq.missing else "ok", "Missing frames: " + (", ".join(map(str, iq.missing)) or "none")))
        self._report("SAXS integration done", lines)
        self.status_message.emit(f"SEC-SAXS: {iq.template}, {len(iq)} frames")

    def _set_iq(self, iq: IqArea) -> None:
        """A new integration: plots redrawn, baseline cleared."""
        self.iq = iq
        self.baseline = None
        self.apply_baseline_check.blockSignals(True)
        self.apply_baseline_check.setChecked(False)
        self.apply_baseline_check.blockSignals(False)
        self.baseline_label.setText("No baseline fitted.")
        self.series_label.setText(f"{iq.template or '(no name)'}: {len(iq)} good frames ({int(iq.frames.min())}–"
                                  f"{int(iq.frames.max())}), {len(iq.outliers)} outlier(s), "
                                  f"{len(iq.missing)} missing")
        self._update_good_counts()
        self.draw_area()
        self.draw_overlay(keep_view=False)
        self.refresh_bsub_files()              # averages already in the results folder
        self.plots.setCurrentWidget(self.area_page)

    def _on_load_iqarea(self) -> None:
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "IqArea_vs_N file", self._start_dir(),
                                                        "IqArea files (IqArea_vs_N*.dat);;Data (*.dat);;All (*)")
        if path:
            self.load_iqarea(path)

    def load_iqarea(self, path: str) -> bool:
        """Reload an IqArea_vs_N file; returns True when it was read."""
        try:
            iq = read_iqarea(path)
        except (OSError, ValueError) as exc:
            self._report("Load IqArea_vs_N", [("error", str(exc))])
            return False
        lines = [("ok", f"{os.path.basename(path)}: {len(iq)} frames"
                        + (f", {iq.template}" if iq.template else ""))]
        self.result_edit.setText(os.path.dirname(os.path.abspath(path)))
        if iq.serial1:
            self.serial_spin.setValue(iq.serial1)
        if iq.q_range:
            self.qlow_spin.setValue(iq.q_range[0])
            self.qhigh_spin.setValue(iq.q_range[1])
        if iq.area_cutoff:
            self.cut_low_spin.setValue(iq.area_cutoff[0])
            self.cut_high_spin.setValue(iq.area_cutoff[1])
        lines += self._locate_data(iq)
        self._set_iq(iq)
        self._report("Load IqArea_vs_N", lines)
        return True

    def _locate_data(self, iq: IqArea) -> list[tuple[str, str]]:
        """Find the frames: the folder in the file's header, else the one in the
        SAXS field (data copied or the drive letter changed)."""
        candidates = [iq.data_folder, self.saxs_edit.text().strip()]
        for folder in candidates:
            if not folder or not os.path.isdir(folder):
                continue
            try:
                series = (find_series_by_template(folder, iq.template) if iq.template
                          else find_series(folder, iq.serial1))
            except (FileNotFoundError, OSError):
                continue
            self.series = series
            self.saxs_edit.setText(folder)
            note = [] if folder == iq.data_folder else \
                [("warn", f"Data folder in the file not found ({iq.data_folder or 'none'}); using {folder}")]
            return note + [("ok", f"Frames found: {len(series)} in {folder}")]
        self.series = None
        return [("warn", f"The frames were not found (file says {iq.data_folder or 'nothing'}). Set the "
                         "1-D SAXS data folder before averaging.")]

    def _ensure_series(self) -> SecSeries | None:
        folder = self.saxs_edit.text().strip()
        iq = self.iq
        if self.series is not None and os.path.normcase(self.series.folder) == os.path.normcase(folder) \
                and (not iq.template or self.series.template == iq.template):
            return self.series
        try:
            self.series = (find_series_by_template(folder, iq.template) if iq.template
                           else find_series(folder, self.serial_spin.value()))
        except (FileNotFoundError, OSError) as exc:
            self._report("Average", [("error", str(exc))])
            self.series = None
        return self.series

    # -- frame ranges ------------------------------------------------------------------------

    def add_range(self, kind: str, first: int, last: int, tag: str, use: bool = True) -> int:
        self._filling_table = True
        row = self.range_table.rowCount()
        self.range_table.insertRow(row)
        use_item = QtWidgets.QTableWidgetItem()
        use_item.setFlags(QtCore.Qt.ItemFlag.ItemIsUserCheckable | QtCore.Qt.ItemFlag.ItemIsEnabled
                          | QtCore.Qt.ItemFlag.ItemIsSelectable)
        use_item.setCheckState(QtCore.Qt.CheckState.Checked if use else QtCore.Qt.CheckState.Unchecked)
        self.range_table.setItem(row, COL_USE, use_item)
        combo = QtWidgets.QComboBox()
        combo.addItems(list(KIND_COLOURS))
        combo.setCurrentText(kind)
        combo.currentIndexChanged.connect(lambda _i: self._draw_range_artists())
        self.range_table.setCellWidget(row, COL_KIND, combo)
        for column, value in ((COL_FIRST, first), (COL_LAST, last), (COL_TAG, tag)):
            self.range_table.setItem(row, column, QtWidgets.QTableWidgetItem(str(value)))
        for column in (COL_GOOD, COL_OUTPUT):
            item = QtWidgets.QTableWidgetItem("")
            item.setFlags(QtCore.Qt.ItemFlag.ItemIsEnabled | QtCore.Qt.ItemFlag.ItemIsSelectable)
            self.range_table.setItem(row, column, item)
        self._filling_table = False
        self._update_good_counts()
        self._draw_range_artists()
        return row

    def remove_range(self) -> None:
        row = self.range_table.currentRow()
        if row < 0:
            row = self.range_table.rowCount() - 1
        if row >= 0:
            self.range_table.removeRow(row)
            self._draw_range_artists()

    def ranges(self) -> list[dict]:
        """Table rows as dicts: use, kind, first, last (None if unreadable), tag."""
        result = []
        for row in range(self.range_table.rowCount()):
            def number(column):
                item = self.range_table.item(row, column)
                try:
                    return int(round(float(item.text())))
                except (AttributeError, ValueError):
                    return None
            combo = self.range_table.cellWidget(row, COL_KIND)
            tag_item = self.range_table.item(row, COL_TAG)
            result.append({"use": self.range_table.item(row, COL_USE).checkState() == QtCore.Qt.CheckState.Checked,
                           "kind": combo.currentText() if combo else "Sample",
                           "first": number(COL_FIRST), "last": number(COL_LAST),
                           "tag": tag_item.text().strip() if tag_item else ""})
        return result

    def set_range(self, row: int, first: int, last: int, use: bool = True) -> None:
        self._filling_table = True
        self.range_table.item(row, COL_FIRST).setText(str(first))
        self.range_table.item(row, COL_LAST).setText(str(last))
        if use:
            self.range_table.item(row, COL_USE).setCheckState(QtCore.Qt.CheckState.Checked)
        self._filling_table = False
        self._update_good_counts()
        self._draw_range_artists()

    def _on_range_item_changed(self, item) -> None:
        if self._filling_table or item.column() not in (COL_USE, COL_FIRST, COL_LAST, COL_TAG):
            return
        self._update_good_counts()
        self._draw_range_artists()

    def _update_good_counts(self) -> None:
        if self._filling_table:
            return
        self._filling_table = True
        for row, spec in enumerate(self.ranges()):
            text = ""
            if self.iq is not None and spec["first"] is not None and spec["last"] is not None:
                low, high = sorted((spec["first"], spec["last"]))
                text = str(int(np.count_nonzero((self.iq.frames >= low) & (self.iq.frames <= high))))
            self.range_table.item(row, COL_GOOD).setText(text)
        self._filling_table = False

    def _on_span(self, xmin: float, xmax: float) -> None:
        """A drag across the integral plot: set the chosen row or zone."""
        if self.area_page.navigating:
            return
        first, last = int(math.ceil(xmin)), int(math.floor(xmax))
        if last < first:
            return
        target = self.drag_box.currentIndex()
        if target == 0:
            row = self.range_table.currentRow()
            if row < 0:
                self._report("Drag", [("warn", "Select a row of the range table first (or choose a baseline "
                                               "zone in 'Drag on plot sets').")])
                return
            self.set_range(row, first, last)
            combo = self.range_table.cellWidget(row, COL_KIND)
            if combo is not None and combo.currentText() == "Sample":
                self.set_n_range(first, last)
            self.status_message.emit(f"Range row {row + 1}: frames {first}–{last}")
        else:
            low, high = self.zone_spins[2 * (target - 1)], self.zone_spins[2 * (target - 1) + 1]
            for spin, value in ((low, first), (high, last)):
                spin.blockSignals(True)
                spin.setValue(value)
                spin.blockSignals(False)
            self._draw_range_artists()
            self.status_message.emit(f"Baseline zone {target}: frames {first}–{last}")

    # -- averaging ---------------------------------------------------------------------------------

    def average_ranges(self) -> list:
        """Average every ticked range; returns the SecAverage objects written."""
        if self.iq is None:
            self._report("Average", [("error", "Run or load a SAXS integration first.")])
            return []
        specs = [(row, spec) for row, spec in enumerate(self.ranges()) if spec["use"]]
        if not specs:
            self._report("Average", [("warn", "Tick at least one range.")])
            return []
        series = self._ensure_series()
        if series is None:
            return []
        result_folder = self.result_edit.text().strip()
        baseline = self.baseline if self.apply_baseline_check.isChecked() else None
        lines, written = [], []
        if baseline is not None:
            lines.append(("ok", f"Baseline correction applied: dSc = {baseline.dsc:.3e}, J0 = {baseline.j0}"))
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            for row, spec in specs:
                if spec["first"] is None or spec["last"] is None:
                    lines.append(("error", f"Row {row + 1}: first/last frame not a number"))
                    continue
                tag = spec["tag"] or f"_{spec['kind'].lower()}{row + 1}"
                try:
                    average = average_frames(series, self.iq.frames, (spec["first"], spec["last"]), tag, baseline)
                    path = write_sec_average(os.path.join(result_folder, average_name(series.template, tag)),
                                             average, series.folder)
                except (ValueError, OSError) as exc:
                    lines.append(("error", f"Row {row + 1} ({spec['kind']} {spec['first']}–{spec['last']}): {exc}"))
                    continue
                average.kind = spec["kind"]
                written.append(average)
                self._filling_table = True
                self.range_table.item(row, COL_OUTPUT).setText(os.path.basename(path))
                self._filling_table = False
                left_out = f"; left out {len(average.excluded)}" if average.excluded else ""
                lines.append(("warn" if average.excluded else "ok",
                              f"{spec['kind']} {average.frame_range[0]}–{average.frame_range[1]}: "
                              f"{len(average.frames)} frames{left_out} → {os.path.basename(path)}"))
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        if written:
            lines.append(("ok", f"Folder: {result_folder}"))
            self.averages.extend(written)
            self.refresh_bsub_files()
            self.choose_just_averaged(written)
            self._show_choice = True
            self.draw_curves()
            self.plots.setCurrentIndex(2)
        self._report("Average", lines)
        return written

    def clear_averages(self) -> None:
        """Clear plot: remove every curve (files are kept)."""
        self.averages = []
        self.bsub_curves = []
        self._show_choice = False
        self.draw_curves()

    def choose_just_averaged(self, written: list) -> None:
        """Background / Sample lists: the first background and the first sample
        of the ranges just averaged (a list keeps its choice if none was)."""
        background = next((a for a in written if getattr(a, "kind", "") == "Buffer" and a.path), None)
        sample = next((a for a in written if getattr(a, "kind", "") != "Buffer" and a.path), None)
        for combo, average in ((self.bkg_box, background), (self.sample_box, sample)):
            if average is not None:
                combo.blockSignals(True)
                self.set_bsub_file(combo, average.path)
                combo.blockSignals(False)

    def _on_bsub_choice(self, _index: int) -> None:
        """A background or sample was chosen: show it in the plot."""
        self._show_choice = True
        self.draw_curves()

    # -- background subtraction ---------------------------------------------------------------------

    def bsub_candidates(self) -> list[str]:
        """Averages written this session, then the .avg files of the results folder."""
        paths = [a.path for a in self.averages if a.path]
        folder = self.result_edit.text().strip()
        if os.path.isdir(folder):
            paths += sorted(os.path.join(folder, name) for name in os.listdir(folder)
                            if name.lower().endswith(".avg"))
        seen, result = set(), []
        for path in paths:
            key = os.path.normcase(os.path.abspath(path))
            if key not in seen:
                seen.add(key)
                result.append(path)
        return result

    @staticmethod
    def _pick(paths: list[str], tags: tuple[str, ...]) -> str:
        for tag in tags:
            for path in paths:
                if tag in os.path.basename(path).lower():
                    return path
        return ""

    def refresh_bsub_files(self) -> None:
        """Fill both lists; keep the current choices, else pick *_bkg1 / *_peak1."""
        paths = self.bsub_candidates()
        for combo, tags in ((self.bkg_box, ("_bkg1", "bkg", "buf")), (self.sample_box, ("_peak1", "peak"))):
            current = combo.currentData()
            extra = [combo.itemData(i) for i in range(combo.count()) if combo.itemData(i) not in paths
                     and combo.itemData(i) and os.path.isfile(combo.itemData(i))]   # browsed files stay
            combo.blockSignals(True)
            combo.clear()
            for path in paths + extra:
                combo.addItem(os.path.basename(path), path)
                combo.setItemData(combo.count() - 1, path, QtCore.Qt.ItemDataRole.ToolTipRole)
            choice = current if current in paths + extra else self._pick(paths, tags)
            index = combo.findData(choice) if choice else -1
            combo.setCurrentIndex(index if index >= 0 else (0 if combo.count() else -1))
            combo.blockSignals(False)

    def _browse_bsub(self, combo: QtWidgets.QComboBox) -> None:
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "1-D curve", self._start_dir(),
                                                        "1-D data (*.avg *.dat *.txt);;All (*)")
        if path:
            self.set_bsub_file(combo, path)

    def set_bsub_file(self, combo: QtWidgets.QComboBox, path: str) -> None:
        index = combo.findData(path)
        if index < 0:
            combo.addItem(os.path.basename(path), path)
            index = combo.count() - 1
        combo.setCurrentIndex(index)

    def subtract_background(self):
        """Subtract, write ``<sample>_bsub.dat`` in the results folder and plot it;
        returns the output path or ''."""
        title = "Background subtraction"
        bkg_path, sample_path = self.bkg_box.currentData(), self.sample_box.currentData()
        if not bkg_path or not sample_path:
            self._report(title, [("error", "Choose a background and a sample (average ranges first, or …).")])
            return ""
        alpha, beta = self.alpha_spin.value(), self.beta_spin.value()
        folder = self.result_edit.text().strip() or os.path.dirname(os.path.abspath(sample_path))
        try:
            sample, background = read_curve(sample_path), read_curve(bkg_path)
            result = subtract(sample, background, alpha, beta)
            os.makedirs(folder, exist_ok=True)
            path = bsub_path(sample_path, folder)
            write_bsub(path, result, sample_path, bkg_path, alpha, beta)
        except (OSError, ValueError) as exc:
            self._report(title, [("error", str(exc))])
            return ""
        self.bsub_curves = [entry for entry in self.bsub_curves
                            if os.path.normcase(entry[1]) != os.path.normcase(path)]   # redone: replace
        self.bsub_curves.append((result, path, sample_path, bkg_path))
        self._show_choice = True
        self.draw_curves()
        self.plots.setCurrentIndex(2)
        self._report(title, [("ok", f"{os.path.basename(sample_path)} − {alpha:g} × {os.path.basename(bkg_path)}"
                                    + (f" − {beta:g}" if beta else "") + f" → {path}")])
        return path

    # -- baseline ------------------------------------------------------------------------------------

    def zones(self) -> tuple[tuple[int, int], tuple[int, int]]:
        values = [spin.value() for spin in self.zone_spins]
        return (values[0], values[1]), (values[2], values[3])

    def set_zones(self, zone1, zone2) -> None:
        for spin, value in zip(self.zone_spins, (*zone1, *zone2)):
            spin.blockSignals(True)
            spin.setValue(int(value))
            spin.blockSignals(False)
        self._draw_range_artists()

    def zones_from_buffers(self) -> bool:
        buffers = [s for s in self.ranges() if s["kind"] == "Buffer" and s["first"] is not None
                   and s["last"] is not None]
        if len(buffers) < 2:
            self._report("Baseline", [("warn", "Need two buffer rows with frame numbers.")])
            return False
        self.set_zones((buffers[0]["first"], buffers[0]["last"]), (buffers[1]["first"], buffers[1]["last"]))
        return True

    def fit_baseline_clicked(self) -> bool:
        if self.iq is None:
            self._report("Baseline", [("error", "Run or load a SAXS integration first.")])
            return False
        zone1, zone2 = self.zones()
        try:
            baseline = fit_baseline(self.iq.frames, self.iq.areas, zone1, zone2)
            baseline.scale(self.iq.frames)            # every frame must be correctable
        except ValueError as exc:
            self._report("Baseline", [("error", str(exc))])
            return False
        self.baseline = baseline
        frames = self.iq.frames
        drift = baseline.factor([frames.min(), frames.max()])
        self.baseline_label.setText(
            f"dSc = {baseline.dsc:.3e} per frame, J0 = {baseline.j0}, baseline at J0 = {baseline.intercept:.5g} "
            f"({baseline.n_points} frames). Drift over frames {int(frames.min())}–{int(frames.max())}: "
            f"{100 * (drift[1] - drift[0]):+.2f} %.")
        self.apply_baseline_check.setChecked(True)      # -> redraw
        self._baseline_toggled()
        self._report("Baseline", [("ok", self.baseline_label.text())])
        return True

    def _baseline_toggled(self) -> None:
        if self.apply_baseline_check.isChecked() and self.baseline is None:
            self.apply_baseline_check.blockSignals(True)
            self.apply_baseline_check.setChecked(False)
            self.apply_baseline_check.blockSignals(False)
            self._report("Baseline", [("warn", "Fit the baseline first.")])
        self.draw_area(keep_view=True)
        self.draw_overlay(keep_view=True)

    def saxs_values(self) -> np.ndarray | None:
        """The integrals as plotted on the overlay: baseline-corrected when applied."""
        if self.iq is None:
            return None
        if self.baseline is not None and self.apply_baseline_check.isChecked():
            return self.iq.areas * self.baseline.scale(self.iq.frames)
        return self.iq.areas

    # -- UV ----------------------------------------------------------------------------------------------

    def _on_load_uv(self) -> None:
        paths, _ = QtWidgets.QFileDialog.getOpenFileNames(self, "UV elution files", self._start_dir(),
                                                          "UV files (*.asc *.txt *.csv *.dat);;All (*)")
        if paths:
            self.load_uv(paths)

    def load_uv(self, paths: list[str]) -> int:
        lines, added = [], 0
        for path in paths:
            try:
                traces = read_uv(path)
            except (OSError, ValueError) as exc:
                lines.append(("error", str(exc)))
                continue
            for trace in traces:
                self.uv_traces.append(trace)
                item = QtWidgets.QListWidgetItem(trace.label)
                item.setFlags(item.flags() | QtCore.Qt.ItemFlag.ItemIsUserCheckable)
                item.setCheckState(QtCore.Qt.CheckState.Unchecked)
                self.uv_list.blockSignals(True)
                self.uv_list.addItem(item)
                self.uv_list.blockSignals(False)
                added += 1
            lines.append(("ok", f"{os.path.basename(path)}: " + ", ".join(t.name for t in traces)))
        lines += self._tick_wavelength()
        self._report("UV files", lines)
        self.draw_overlay(keep_view=False)
        self.plots.setCurrentWidget(self.overlay_page)
        return added

    def clear_uv(self) -> None:
        self.uv_traces = []
        self.uv_list.clear()
        self.draw_overlay(keep_view=False)

    def checked_traces(self) -> list[UVTrace]:
        return [trace for i, trace in enumerate(self.uv_traces)
                if self.uv_list.item(i).checkState() == QtCore.Qt.CheckState.Checked]

    def wavelength(self) -> int:
        """The chosen UV wavelength in nm; 0 for all channels."""
        return int(self.wavelength_box.currentData())

    def _tick_wavelength(self) -> list[tuple[str, str]]:
        """Tick the curves at the chosen wavelength (curves without one stay ticked);
        a file without that wavelength shows its first curve, with a warning."""
        wanted = self.wavelength()
        lines = []
        by_file: dict[str, list[int]] = {}
        for i, trace in enumerate(self.uv_traces):
            by_file.setdefault(trace.path, []).append(i)
        self.uv_list.blockSignals(True)
        for path, indices in by_file.items():
            ticks = [wanted == 0 or self.uv_traces[i].wavelength in (None, wanted) for i in indices]
            if not any(ticks):
                ticks[0] = True
                lines.append(("warn", f"{os.path.basename(path)}: no {wanted} nm curve; showing "
                                      f"{self.uv_traces[indices[0]].name}"))
            for i, tick in zip(indices, ticks):
                self.uv_list.item(i).setCheckState(QtCore.Qt.CheckState.Checked if tick
                                                   else QtCore.Qt.CheckState.Unchecked)
        self.uv_list.blockSignals(False)
        return lines

    def select_wavelength(self, wavelength: int | None = None) -> None:
        if wavelength is not None:
            index = self.wavelength_box.findData(wavelength)
            if index >= 0 and index != self.wavelength_box.currentIndex():
                self.wavelength_box.setCurrentIndex(index)      # -> back here with None
                return
        lines = self._tick_wavelength()
        if lines:
            self._report("UV wavelength", lines)
        self.draw_overlay(keep_view=True)

    # -- concentration ----------------------------------------------------------------------------------

    def _molecule_changed(self) -> None:
        key = self.molecule_box.currentData()
        protein = key == "protein"
        for widget in (self.sequence_edit, self.cystine_check, self.eps_spin):
            widget.setEnabled(protein)
        if key in NUCLEIC_COEFFICIENTS:
            self.coef_spin.setValue(NUCLEIC_COEFFICIENTS[key])
            self.select_wavelength(260)
        elif protein:
            self.coef_spin.setValue(0.0)              # not set until ε280 and MW (or a typed value)
            self._protein_coefficient()
            self.select_wavelength(280)
        self._update_coef_label()

    def _update_coef_label(self) -> None:
        wavelength = self.required_wavelength()
        self.coef_label.setText(f"at {wavelength} nm" if wavelength else "at the chosen wavelength")

    def required_wavelength(self) -> int:
        """260 for nucleic acids, 280 for protein, else the chosen UV wavelength (0: any)."""
        key = self.molecule_box.currentData()
        return 260 if key in NUCLEIC_COEFFICIENTS else 280 if key == "protein" else self.wavelength()

    def _protein_coefficient(self) -> None:
        """Protein: OD → µg/mL = MW / ε280 × 1000, whenever both are known."""
        if self.molecule_box.currentData() == "protein" and self.eps_spin.value() > 0 and self.mw_spin.value() > 0:
            self.coef_spin.setValue(self.mw_spin.value() / self.eps_spin.value() * 1000)

    def _path_choice_changed(self) -> None:
        value = self.path_box.currentData()
        if value:
            self.path_spin.blockSignals(True)
            self.path_spin.setValue(value)
            self.path_spin.blockSignals(False)

    def _path_value_changed(self) -> None:
        index = self.path_box.findData(self.path_spin.value())
        self.path_box.blockSignals(True)
        self.path_box.setCurrentIndex(index if index >= 0 else self.path_box.findData(0.0))
        self.path_box.blockSignals(False)

    def protein_from_sequence(self) -> bool:
        try:
            params = protein_parameters(self.sequence_edit.toPlainText(), self.cystine_check.isChecked())
        except ValueError as exc:
            self._report("Protein", [("error", str(exc))])
            return False
        self.eps_spin.setValue(params.eps280)
        self.mw_spin.setValue(params.mw)              # -> coefficient
        level = "ok" if params.eps280 > 0 else "error"
        absorb = (f", A280 of 1 mg/mL = {params.abs_01_percent:.3f}; OD → {params.factor * 1000:.1f} µg/mL"
                  if params.eps280 > 0 else "")
        self._report("Protein", [(level, f"{params.length} residues, MW = {params.mw:.1f} Da, ε280 = "
                                         f"{params.eps280:.0f} M⁻¹cm⁻¹ ({params.n_trp} Trp, {params.n_tyr} Tyr, "
                                         f"{params.n_cys} Cys{', as cystines' if params.cystines else ', reduced'})"
                                         f"{absorb}")])
        return params.eps280 > 0

    def conversion(self) -> tuple[float, int, str]:
        """(mg/mL per AU for 1 cm, wavelength needed in nm (0: any), description); raises ValueError."""
        coefficient = self.coef_spin.value()
        if coefficient <= 0:
            raise ValueError("no OD → µg/mL coefficient: for a protein enter ε280 and MW (or a sequence and "
                             "press 'From sequence'), or type the coefficient")
        wavelength = self.required_wavelength()
        name = self.molecule_box.currentText().split(" (")[0]
        at = f"A{wavelength}" if wavelength else "A"
        return coefficient / 1000, wavelength, f"{name}: {coefficient:g} µg/mL per {at} (1 cm)"

    def concentration_trace(self, wavelength: int) -> tuple[UVTrace | None, list[tuple[str, str]]]:
        """The UV curve to use: a ticked one at ``wavelength``, else any loaded one at it."""
        if not self.uv_traces:
            return None, [("error", "Load a UV file first.")]
        ticked = self.checked_traces()
        for pool in (ticked, self.uv_traces):
            for trace in pool:
                if wavelength == 0 or trace.wavelength == wavelength:
                    return trace, []
        for trace in ticked:
            if trace.wavelength is None:
                return trace, [("warn", f"{trace.label}: wavelength not in the file; taken as {wavelength} nm")]
        return None, [("error", f"No {wavelength} nm UV curve loaded.")]

    def window_from_view(self) -> None:
        if self._uv_axes is not None:
            low, high = self._uv_axes.get_xlim()
            self.mass_low_spin.setValue(low)
            self.mass_high_spin.setValue(high)

    def set_n_range(self, first: int, last: int) -> None:
        self.n_first_spin.setValue(int(first))
        self.n_last_spin.setValue(int(last))

    def n_range_from_table(self) -> bool:
        specs = self.ranges()
        row = self.range_table.currentRow()
        candidates = ([specs[row]] if 0 <= row < len(specs) else []) + \
            [s for s in specs if s["use"] and s["kind"] == "Sample"]
        for spec in candidates:
            if spec["first"] is not None and spec["last"] is not None:
                self.set_n_range(*sorted((spec["first"], spec["last"])))
                return True
        self._report("Concentration", [("warn", "No range with frame numbers: select a row or tick a Sample row.")])
        return False

    def buffer_level(self) -> tuple[np.ndarray | None, str]:
        """SAXS integral of the buffer at each good frame: baseline fit, else the
        mean of the ticked buffer ranges."""
        if self.baseline is not None:
            return self.baseline.line(self.iq.frames), "baseline fit"
        inside = np.zeros(len(self.iq.frames), dtype=bool)
        for spec in self.ranges():
            if spec["use"] and spec["kind"] == "Buffer" and spec["first"] is not None and spec["last"] is not None:
                low, high = sorted((spec["first"], spec["last"]))
                inside |= (self.iq.frames >= low) & (self.iq.frames <= high)
        if not np.any(inside):
            return None, ""
        return np.full(len(self.iq.frames), float(np.mean(self.iq.areas[inside]))), "mean of the buffer ranges"

    def clear_concentrations(self) -> None:
        self.conc_results = []
        self.conc_table.setRowCount(0)

    def estimate_concentration(self):
        """Concentration for frames N (the two fields): each frame is placed on
        the aligned UV profile and the concentrations are averaged.  Returns the
        ConcentrationResult, or None."""
        title = "Concentration"
        if self.iq is None:
            self._report(title, [("error", "Run or load a SAXS integration first.")])
            return None
        first, last = sorted((self.n_first_spin.value(), self.n_last_spin.value()))
        if last <= 0:
            self._report(title, [("warn", "Type the frames N (first and last) or use 'From ranges table'.")])
            return None
        try:
            factor, wavelength, description = self.conversion()
        except ValueError as exc:
            self._report(title, [("error", str(exc))])
            return None
        trace, lines = self.concentration_trace(wavelength)
        if trace is None:
            self._report(title, lines)
            return None
        tag = next((s["tag"] for s in self.ranges() if s["tag"] and s["first"] is not None and s["last"] is not None
                    and sorted((s["first"], s["last"])) == [first, last]), f"N {first}–{last}")
        period, delay, flow = self.period_spin.value(), self.delay_spin.value(), self.flow_spin.value()
        path_mm = self.path_spin.value()
        lines.append(("ok", f"{trace.label}; {description}; path {path_mm:g} mm; delay {delay:.2f} s"))
        windows = [tuple(frames_to_volume([s["first"], s["last"]], period, delay, flow))
                   for s in self.ranges() if s["use"] and s["kind"] == "Buffer"
                   and s["first"] is not None and s["last"] is not None]
        uv_base, n_base = mean_in_windows(trace, windows) if windows else (None, 0)
        if uv_base is None:
            uv_base = 0.0
            lines.append(("warn", "UV baseline: no UV points in the buffer ranges; taken as 0 mAU"))
        else:
            lines.append(("ok", f"UV baseline {uv_base:.3f} mAU ({n_base} points in the buffer ranges)"))
        balance, excess = None, None
        level, level_text = self.buffer_level()
        low, high = self.mass_low_spin.value(), self.mass_high_spin.value()
        window = (low, high) if low < high else (float(np.min(trace.volume)), float(np.max(trace.volume)))
        if level is None:
            lines.append(("warn", "Capillary value skipped: fit the baseline or tick a Buffer range"))
        else:
            excess = self.iq.areas - level
            try:
                balance = mass_balance(trace, uv_base, factor, path_mm, self.iq.frames, excess,
                                       period, delay, flow, window)
                lines.append(("ok", f"Mass in {balance.window[0]:.3g}–{balance.window[1]:.3g} mL: "
                                    f"{balance.mass_mg * 1000:.4g} µg (SAXS buffer level: {level_text})"))
            except ValueError as exc:
                lines.append(("warn", f"Capillary value skipped: {exc}"))
        try:
            (result,) = estimate(trace, factor, path_mm, self.iq.frames, [(tag, first, last)],
                                 period, delay, flow, uv_base, excess, balance)
        except ValueError as exc:
            self._report(title, lines + [("error", str(exc))])
            return None
        mw = self.mw_spin.value()
        um = result.micromolar(mw)
        r = result
        values = [r.tag, f"{first}–{last}", f"{r.volume_range[0]:.3f}–{r.volume_range[1]:.3f}", f"{r.uv_mau:.1f}",
                  f"{r.c_uv:.4g}", "" if um is None else f"{um:.4g}", "" if r.c_saxs is None else f"{r.c_saxs:.4g}"]
        row = self.conc_table.rowCount()
        self.conc_table.insertRow(row)
        for column, value in enumerate(values):
            self.conc_table.setItem(row, column, QtWidgets.QTableWidgetItem(value))
        self.conc_table.scrollToBottom()
        text = (f"{r.tag}: frames {first}–{last} → {r.volume_range[0]:.3f}–{r.volume_range[1]:.3f} mL "
                f"({r.n_uv} frames on the UV profile), UV {r.uv_mau:.1f} mAU → c = {r.c_uv:.4g} mg/mL")
        if um is not None:
            text += f" = {um:.4g} µM"
        if r.c_saxs is not None:
            text += f"; in the SAXS capillary {r.c_saxs:.4g} mg/mL"
        lines.append(("ok", text))
        if r.n_uv < last - first + 1:
            lines.append(("warn", f"only {r.n_uv} of {last - first + 1} frames fall on the UV data"))
        if r.uv_max_mau > UV_LINEAR_LIMIT_MAU:
            lines.append(("warn", f"UV reaches {r.uv_max_mau:.0f} mAU, where the detector is usually no longer "
                                  "linear -- c is too low; try the other wavelength"))
        self.conc_results.append((result, [f"UV: {trace.path} ({trace.name})", description,
                                           f"path {path_mm:g} mm, UV baseline {uv_base:.4f} mAU",
                                           f"flow {flow:g} mL/min, period {period:g} s, delay {delay:.3f} s",
                                           f"peak window {window[0]:.4f}-{window[1]:.4f} mL" if balance
                                           else "capillary value: not done"], mw))
        folder = self.result_edit.text().strip()
        if folder and self.iq.template:
            try:
                os.makedirs(folder, exist_ok=True)
                path = os.path.join(folder, f"{self.iq.template}_concentration.csv")
                header = []
                for i, (_r, notes, _mw) in enumerate(self.conc_results, start=1):
                    header += [f"row {i}: " + "; ".join(notes)]
                write_concentrations(path, [item[0] for item in self.conc_results], header, mw)
                lines.append(("ok", f"Written: {path}"))
            except OSError as exc:
                lines.append(("error", f"Could not write the table: {exc}"))
        self._report(title, lines)
        return result

    def period_from_files(self) -> bool:
        series = self._ensure_series() if self.iq is not None else self.series
        if series is None:
            self._report("Frame period", [("error", "Run or load a SAXS integration first.")])
            return False
        try:
            period, first, last = frame_period(series)
        except ValueError as exc:
            self._report("Frame period", [("error", str(exc))])
            return False
        self.period_spin.setValue(period)          # -> redraw
        self._store(KEY_PERIOD, period)
        self._report("Frame period", [("ok", f"{period:.4f} s per frame (time stamps of frames {first} and {last}, "
                                             f"±{2 / (last - first):.4f} s)")])
        return True

    def align_at_peak(self) -> bool:
        traces = self.checked_traces()
        if not traces or self.iq is None:
            self._report("Align", [("error", "Load a UV file and a SAXS integration first.")])
            return False
        uv_window = self._uv_axes.get_xlim() if self._uv_axes is not None else None
        frame_window = self.area_page.figure.axes[0].get_xlim() if self.area_page.figure.axes else None
        try:
            delay, volume, frame = align_delay(traces[0], self.iq.frames, self.saxs_values(),
                                               self.period_spin.value(), self.flow_spin.value(),
                                               uv_window=uv_window, frame_window=frame_window)
        except ValueError as exc:
            self._report("Align", [("error", str(exc))])
            return False
        self.delay_spin.setValue(delay)            # -> redraw
        self._report("Align", [("ok", f"UV peak at {volume:.4g} mL ({traces[0].name}), SAXS peak at frame "
                                      f"{frame}: delay = {delay:.2f} s")])
        return True

    # -- overlay limits ---------------------------------------------------------------------------------

    def apply_limits(self) -> None:
        self._overlay_limits = {}
        for key, (low, high) in self.limit_spins.items():
            if low.value() < high.value():
                self._overlay_limits[key] = (low.value(), high.value())
        self.draw_overlay(keep_view=False)

    def auto_limits(self) -> None:
        self._overlay_limits = {}
        self.draw_overlay(keep_view=False)

    def _show_limits(self) -> None:
        if self._uv_axes is None:
            return
        for key, limits in (("x", self._uv_axes.get_xlim()), ("uv", self._uv_axes.get_ylim()),
                            ("saxs", self._saxs_axes.get_ylim())):
            for spin, value in zip(self.limit_spins[key], limits):
                spin.blockSignals(True)
                spin.setValue(float(value))
                spin.blockSignals(False)

    # -- plots ------------------------------------------------------------------------------------------

    def draw_area(self, keep_view: bool = False) -> None:
        """The integral of each frame; ranges and baseline drawn on top."""
        page = self.area_page
        old = page.figure.axes[0] if page.figure.axes else None
        view = (old.get_xlim(), old.get_ylim()) if keep_view and old is not None and not old.get_autoscale_on() \
            else None
        page.figure.clear()
        ax = page.figure.add_subplot(111)
        self._range_artists = []
        if self.iq is None:
            ax.text(0.5, 0.5, "Run SAXS integration or load an IqArea_vs_N file",
                    ha="center", va="center", transform=ax.transAxes, color="0.4")
            ax.set_xlabel("Frame # (serial2)")
        else:
            iq = self.iq
            ax.plot(iq.frames, iq.areas, "o-", color=SAXS_COLOUR, ms=2.5, lw=0.8, label="SAXS integral")
            if self.baseline is not None:
                ax.plot(iq.frames, self.baseline.line(iq.frames), "k--", lw=1, label="baseline fit")
                if self.apply_baseline_check.isChecked():
                    ax.plot(iq.frames, iq.areas * self.baseline.scale(iq.frames), "-", color=CORRECTED_COLOUR,
                            lw=1, label="corrected")
            ax.set_xlabel("Frame # (serial2)")
            q = iq.q_range or (self.qlow_spin.value(), self.qhigh_spin.value())
            ax.set_ylabel(f"∫ I(q) dq, q = {q[0]:g}–{q[1]:g} Å⁻¹")
            ax.set_title(iq.template or os.path.basename(iq.path))
            ax.legend(loc="upper right", fontsize=8)
            if view is not None:
                ax.set_xlim(view[0])
                ax.set_ylim(view[1])
        self._span = SpanSelector(ax, self._on_span, "horizontal", useblit=True, minspan=0.5, button=1,
                                  props=dict(alpha=0.2, facecolor="tab:green"))
        self._draw_range_artists(redraw=False)
        page.canvas.draw()

    def _draw_range_artists(self, redraw: bool = True) -> None:
        """Shaded ranges and baseline zones, redrawn without touching the zoom."""
        if not hasattr(self, "area_page") or not hasattr(self, "zone_spins") or not self.area_page.figure.axes:
            return                      # still building the panel
        ax = self.area_page.figure.axes[0]
        for artist in self._range_artists:
            try:
                artist.remove()
            except (ValueError, NotImplementedError):
                pass
        self._range_artists = []
        if self.iq is None:
            return
        auto = ax.get_autoscale_on()
        limits = (ax.get_xlim(), ax.get_ylim())
        transform = ax.get_xaxis_transform()
        for spec in self.ranges():
            if not spec["use"] or spec["first"] is None or spec["last"] is None:
                continue
            low, high = sorted((spec["first"], spec["last"]))
            colour = KIND_COLOURS.get(spec["kind"], "tab:gray")
            self._range_artists.append(ax.axvspan(low, high, color=colour, alpha=0.22, lw=0))
            self._range_artists.append(ax.text((low + high) / 2, 0.98, spec["tag"] or spec["kind"], transform=transform,
                                               ha="center", va="top", fontsize=8, color=colour, clip_on=True))
        for zone in self.zones():
            low, high = sorted(zone)
            self._range_artists.append(ax.axvspan(low, high, facecolor="none", edgecolor="0.45",
                                                  hatch="//", lw=0.5))
        if not auto:
            ax.set_xlim(limits[0])
            ax.set_ylim(limits[1])
        if redraw:
            self.area_page.canvas.draw()
            self.draw_overlay(keep_view=True)       # the ranges are shaded there too

    _uv_axes = None
    _saxs_axes = None

    def draw_overlay(self, keep_view: bool = False) -> None:
        """UV (left axis) and SAXS integral (right axis) against elution volume;
        the ticked frame ranges are shaded at their volumes."""
        if not hasattr(self, "overlay_page"):
            return                      # still building the panel
        page = self.overlay_page
        view = None
        if keep_view and self._uv_axes is not None and not self._uv_axes.get_autoscale_on():
            view = (self._uv_axes.get_xlim(), self._uv_axes.get_ylim(), self._saxs_axes.get_ylim())
        page.figure.clear()
        ax = page.figure.add_subplot(111)
        ax2 = ax.twinx()
        self._uv_axes, self._saxs_axes = ax, ax2
        handles = []
        for i, trace in enumerate(self.checked_traces()):
            line, = ax.plot(trace.volume, trace.absorbance, "-", color=UV_COLOURS[i % len(UV_COLOURS)], lw=1.2,
                            label=trace.label)
            handles.append(line)
        flow, period, delay = self.flow_spin.value(), self.period_spin.value(), self.delay_spin.value()
        values = self.saxs_values()
        if values is not None:
            volume = frames_to_volume(self.iq.frames, period, delay, flow)
            line, = ax2.plot(volume, values, "o-", color=SAXS_COLOUR, ms=2, lw=0.8,
                             label="SAXS integral" + (" (baseline corrected)" if values is not self.iq.areas else ""))
            handles.append(line)
            top = ax.secondary_xaxis("top", functions=(lambda v: volume_to_frames(v, period, delay, flow),
                                                       lambda k: frames_to_volume(k, period, delay, flow)))
            top.set_xlabel("SAXS frame #", fontsize=9)
            for spec in self.ranges():
                if spec["use"] and spec["first"] is not None and spec["last"] is not None:
                    v1, v2 = frames_to_volume(sorted((spec["first"], spec["last"])), period, delay, flow)
                    ax.axvspan(v1, v2, color=KIND_COLOURS.get(spec["kind"], "tab:gray"), alpha=0.18, lw=0)
        ax.set_xlabel("Elution volume (mL)")
        ax.set_ylabel(self.uv_label_edit.text())
        ax2.set_ylabel(self.saxs_label_edit.text(), color=SAXS_COLOUR)
        ax2.tick_params(axis="y", colors=SAXS_COLOUR)
        ax.set_title(self.title_edit.text())
        if handles:
            ax2.legend(handles, [h.get_label() for h in handles], loc="upper right", fontsize=8)
        else:
            ax.text(0.5, 0.5, "Load UV file(s) and a SAXS integration", ha="center", va="center",
                    transform=ax.transAxes, color="0.4")
        if view is not None:
            ax.set_xlim(view[0])
            ax.set_ylim(view[1])
            ax2.set_ylim(view[2])
        else:
            for key, axes, setter in (("x", ax, "set_xlim"), ("uv", ax, "set_ylim"), ("saxs", ax2, "set_ylim")):
                if key in self._overlay_limits:
                    getattr(axes, setter)(self._overlay_limits[key])
        page.canvas.draw()
        self._show_limits()

    def _read_plot_curve(self, path: str):
        """A 1-D curve for the plot (cached while the file is unchanged), or None."""
        try:
            mtime = os.path.getmtime(path)
            cached = self._curve_cache.get(path)
            if cached is None or cached[0] != mtime:
                self._curve_cache[path] = cached = (mtime, read_curve(path))
            return cached[1]
        except (OSError, ValueError):
            return None

    def draw_curves(self) -> None:
        """The averaged ranges; the chosen background (dashed) and sample when
        they are other files; each subtraction (thick) with its sample and
        background -- so the subtraction can be checked by eye."""
        page = self.curves_page
        page.figure.clear()
        ax = page.figure.add_subplot(111)
        drawn: dict[str, str] = {}          # normalised path -> colour
        colour_number = [0]

        def key(path: str) -> str:
            return os.path.normcase(os.path.abspath(path))

        def plot(curve, label, style, width, path="", colour=None):
            if colour is None:
                colour = f"C{colour_number[0] % 10}"
                colour_number[0] += 1
            positive = curve.intensity > 0
            ax.loglog(curve.q[positive], curve.intensity[positive], style, color=colour, lw=width, label=label)
            if path:
                drawn[key(path)] = colour
            return colour

        def plot_file(path, style, suffix=""):
            if not path or key(path) in drawn:
                return
            curve = self._read_plot_curve(path)
            if curve is not None:
                plot(curve, os.path.basename(path) + suffix, style, 1.2, path)

        latest = {}
        for average in self.averages:                  # averaged again: the latest one
            latest[key(average.path) if average.path else id(average)] = average
        for average in latest.values():
            plot(average.curve, os.path.basename(average.path) or average.curve.name,
                 "--" if getattr(average, "kind", "") == "Buffer" else "-", 1.2, average.path)
        if self._show_choice:
            plot_file(self.bkg_box.currentData(), "--", "  (background)")
            plot_file(self.sample_box.currentData(), "-", "  (sample)")
        for result, path, sample_path, bkg_path in self.bsub_curves:
            plot_file(bkg_path, "--", "  (background)")
            plot_file(sample_path, "-", "  (sample)")
            plot(result, os.path.basename(path), "-", 2.4)
        if not ax.lines:
            ax.text(0.5, 0.5, "Averaged ranges and subtracted curves appear here", ha="center", va="center",
                    transform=ax.transAxes, color="0.4")
        else:
            ax.legend(fontsize=8)
        ax.set_xlabel("q (Å⁻¹)")
        ax.set_ylabel("I(q)")
        page.canvas.draw()

    # -- settings file -------------------------------------------------------------------------------

    def session_dict(self) -> dict:
        return {
            "version": SESSION_VERSION,
            "saxs_dir": self.saxs_edit.text().strip(),
            "result_dir": self.result_edit.text().strip(),
            "serial1": self.serial_spin.value(),
            "q_range": [self.qlow_spin.value(), self.qhigh_spin.value()],
            "area_cutoff": [self.cut_low_spin.value(), self.cut_high_spin.value()],
            "iqarea_file": self.iq.path if self.iq is not None else "",
            "ranges": self.ranges(),
            "baseline_zones": [list(z) for z in self.zones()],
            "baseline_applied": self.apply_baseline_check.isChecked(),
            "baseline": None if self.baseline is None else {"dSc": self.baseline.dsc, "J0": self.baseline.j0},
            "uv_files": sorted({t.path for t in self.uv_traces}),
            "uv_checked": [t.label for t in self.checked_traces()],
            "flow_ml_min": self.flow_spin.value(),
            "frame_period_s": self.period_spin.value(),
            "delay_s": self.delay_spin.value(),
            "title": self.title_edit.text(),
            "left_label": self.uv_label_edit.text(),
            "right_label": self.saxs_label_edit.text(),
            "limits": {k: list(v) for k, v in self._overlay_limits.items()},
            "uv_wavelength_nm": self.wavelength(),
            "molecule": self.molecule_box.currentData(),
            "protein_sequence": self.sequence_edit.toPlainText(),
            "cystines": self.cystine_check.isChecked(),
            "eps280": self.eps_spin.value(),
            "mw_da": self.mw_spin.value(),
            "od_coefficient_ug_ml": self.coef_spin.value(),
            "uv_path_mm": self.path_spin.value(),
            "n_range": [self.n_first_spin.value(), self.n_last_spin.value()],
            "mass_window_ml": [self.mass_low_spin.value(), self.mass_high_spin.value()],
        }

    def _on_save_session(self) -> None:
        name = f"{self.iq.template}_secSAXS.json" if self.iq is not None and self.iq.template else "secSAXS.json"
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Save SEC settings",
                                                        os.path.join(self._start_dir(), name), "JSON (*.json)")
        if path:
            self.save_session(path)

    def save_session(self, path: str) -> bool:
        try:
            os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
            with open(path, "w", encoding="utf-8") as handle:
                json.dump(self.session_dict(), handle, indent=2)
        except OSError as exc:
            self._report("Save SEC settings", [("error", str(exc))])
            return False
        self._report("Save SEC settings", [("ok", path)])
        return True

    def _on_load_session(self) -> None:
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "Load SEC settings", self._start_dir(),
                                                        "JSON (*.json);;All (*)")
        if path:
            self.load_session(path)

    def load_session(self, path: str) -> bool:
        try:
            with open(path, encoding="utf-8") as handle:
                data = json.load(handle)
        except (OSError, ValueError) as exc:
            self._report("Load SEC settings", [("error", str(exc))])
            return False
        lines = [("ok", path)]
        self.saxs_edit.setText(data.get("saxs_dir", ""))
        self.result_edit.setText(data.get("result_dir", ""))
        self.serial_spin.setValue(int(data.get("serial1", self.serial_spin.value())))
        for spins, key in (((self.qlow_spin, self.qhigh_spin), "q_range"),
                           ((self.cut_low_spin, self.cut_high_spin), "area_cutoff")):
            values = data.get(key)
            if values and len(values) == 2:
                spins[0].setValue(float(values[0]))
                spins[1].setValue(float(values[1]))
        self.range_table.setRowCount(0)
        for spec in data.get("ranges", []):
            self.add_range(spec.get("kind", "Sample"), "" if spec.get("first") is None else spec["first"],
                           "" if spec.get("last") is None else spec["last"], spec.get("tag", ""),
                           use=bool(spec.get("use")))
        zones = data.get("baseline_zones")
        if zones and len(zones) == 2:
            self.set_zones(zones[0], zones[1])
        for key, spin in (("flow_ml_min", self.flow_spin), ("frame_period_s", self.period_spin),
                          ("delay_s", self.delay_spin)):
            if key in data:
                spin.blockSignals(True)
                spin.setValue(float(data[key]))
                spin.blockSignals(False)
        for key, edit in (("title", self.title_edit), ("left_label", self.uv_label_edit),
                          ("right_label", self.saxs_label_edit)):
            if key in data:
                edit.setText(str(data[key]))
        self._overlay_limits = {k: tuple(v) for k, v in data.get("limits", {}).items() if len(v) == 2}
        iq_file = data.get("iqarea_file", "")
        if iq_file and os.path.isfile(iq_file):
            self.load_iqarea(iq_file)
        elif iq_file:
            lines.append(("warn", f"IqArea_vs_N file not found: {iq_file}"))
        if data.get("baseline") and self.iq is not None:
            if self.fit_baseline_clicked():
                self.apply_baseline_check.setChecked(bool(data.get("baseline_applied")))
        index = self.molecule_box.findData(data.get("molecule"))
        if index >= 0:
            self.molecule_box.setCurrentIndex(index)       # -> sets the wavelength to match
        self.sequence_edit.setPlainText(str(data.get("protein_sequence", "")))
        self.cystine_check.setChecked(bool(data.get("cystines", True)))
        for key, spin in (("eps280", self.eps_spin), ("mw_da", self.mw_spin),
                          ("od_coefficient_ug_ml", self.coef_spin), ("uv_path_mm", self.path_spin)):
            if key in data:
                spin.setValue(float(data[key]))
        n_range = data.get("n_range")
        if n_range and len(n_range) == 2:
            self.set_n_range(*n_range)
        window = data.get("mass_window_ml")
        if window and len(window) == 2:
            self.mass_low_spin.setValue(float(window[0]))
            self.mass_high_spin.setValue(float(window[1]))
        if "uv_wavelength_nm" in data:
            index = self.wavelength_box.findData(int(data["uv_wavelength_nm"]))
            if index >= 0:
                self.wavelength_box.blockSignals(True)
                self.wavelength_box.setCurrentIndex(index)
                self.wavelength_box.blockSignals(False)
        self.clear_uv()
        existing = [p for p in data.get("uv_files", []) if os.path.isfile(p)]
        lines += [("warn", f"UV file not found: {p}") for p in data.get("uv_files", []) if p not in existing]
        if existing:
            self.load_uv(existing)
            checked = set(data.get("uv_checked", []))
            if checked:
                self.uv_list.blockSignals(True)
                for i, trace in enumerate(self.uv_traces):
                    self.uv_list.item(i).setCheckState(QtCore.Qt.CheckState.Checked if trace.label in checked
                                                       else QtCore.Qt.CheckState.Unchecked)
                self.uv_list.blockSignals(False)
        self.draw_overlay(keep_view=False)
        self._report("Load SEC settings", lines)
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
