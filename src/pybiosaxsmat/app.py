"""pyBioSAXSmat main window.

Five tabs, one :class:`~pybiosaxsmat.model.session.Session`:

* **1D Process** -- averaging repeated shots, SAXS/WAXS merging (SAXSLee, SWAXSmerge)
* **Background Subtraction** -- I_sample - alpha * I_background - beta, up to 12 pairs
* **1D Batch Process** -- serial1 sequences: outliers, averaging, subtraction,
  Guinier / P(r) via ATSAS, Word report (bioSAXSmatV4 "Avg by serials")
* **SEC-SAXS** -- integrated intensity vs frame, buffer / sample ranges
  averaged, baseline correction, overlay on the UV elution profile
  (bioSAXSmat2's SEC tab)
* **TR-SAXS** -- stopped-flow time-resolved SAXS: reaction time of every shot,
  injections averaged shot by shot after outlier removal, subtraction, Rg / I(0)
  vs time (bioSAXSmat2's TRSAXS tab)
"""

from __future__ import annotations

import os
import sys

from .batch.panel import BatchPanel
from .model.session import Session
from .oned.panel import OneDPanel
from .oned.subtract_panel import SubtractPanel
from .sec.panel import SecPanel
from .tr.panel import TRPanel
from .viewer.qtcompat import QtCore, QtGui, QtWidgets
from .viewer.style import apply_gui_font, apply_style_fixes

APP_NAME = "pyBioSAXSmat"

#: Environment variable naming an alternative settings file (used by the
#: tests, so they never read or overwrite the user's real settings).
SETTINGS_ENV = "PYBIOSAXSMAT_SETTINGS"
HOME_KEY = "home_directory"


def app_settings() -> QtCore.QSettings:
    """The persistent settings: an .ini file, not the registry, so it can be
    read and edited -- on Windows, pyBioSAXSmat.ini in %APPDATA%/pyBioSAXSmat."""
    path = os.environ.get(SETTINGS_ENV)
    if path:
        return QtCore.QSettings(path, QtCore.QSettings.Format.IniFormat)
    return QtCore.QSettings(QtCore.QSettings.Format.IniFormat,
                            QtCore.QSettings.Scope.UserScope, APP_NAME, APP_NAME)


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self, session: Session | None = None) -> None:
        super().__init__()
        self.session = session or Session()
        self.setWindowTitle(APP_NAME)
        self.resize(1320, 860)
        self.settings = app_settings()

        self.oned = OneDPanel(self.session)
        self.oned.status_message.connect(self._show_status)
        self.subtract = SubtractPanel(self.session)
        self.subtract.status_message.connect(self._show_status)
        self.batch = BatchPanel(self.session, self.settings)
        self.batch.status_message.connect(self._show_status)
        self.sec = SecPanel(self.session, self.settings)
        self.sec.status_message.connect(self._show_status)
        self.tr = TRPanel(self.session, self.settings)
        self.tr.status_message.connect(self._show_status)

        self.tabs = QtWidgets.QTabWidget()
        self.tabs.addTab(self.oned, "1D Process")
        self.tabs.addTab(self.subtract, "Background Subtraction")
        self.tabs.addTab(self.batch, "1D Batch Process")
        self.tabs.addTab(self.sec, "SEC-SAXS")
        self.tabs.addTab(self.tr, "TR-SAXS")
        self.setCentralWidget(self.tabs)

        self._build_menus()
        self.statusBar().showMessage("Ready")

        saved = str(self.settings.value(HOME_KEY, "") or "")
        if saved and os.path.isdir(saved):
            self.session.home_directory = saved
            self.statusBar().showMessage(f"Home folder: {saved}")

    def _build_menus(self) -> None:
        file_menu = self.menuBar().addMenu("&File")
        home_action = QtGui.QAction("Set &home folder…", self)
        home_action.setToolTip("Where file dialogs open; remembered between runs")
        home_action.triggered.connect(self.choose_home_directory)
        file_menu.addAction(home_action)
        file_menu.addSeparator()
        quit_action = QtGui.QAction("&Quit", self)
        quit_action.setShortcut(QtGui.QKeySequence.StandardKey.Quit)
        quit_action.triggered.connect(self.close)
        file_menu.addAction(quit_action)

    def choose_home_directory(self) -> None:
        folder = QtWidgets.QFileDialog.getExistingDirectory(self, "Home folder", self.session.start_directory())
        if folder:
            self.set_home_directory(folder)

    def set_home_directory(self, directory: str) -> None:
        """Make ``directory`` the home folder: dialogs start there, and it is
        used again at the next launch."""
        directory = os.path.normpath(directory)
        self.session.home_directory = directory
        self.settings.setValue(HOME_KEY, directory)
        self.settings.sync()
        self.statusBar().showMessage(f"Home folder: {directory}")

    def closeEvent(self, event) -> None:  # noqa: N802 - Qt override
        # A batch run in its worker thread must end before the window goes.
        if self.batch.worker is not None:
            self.batch.stop()
            self.batch.wait()
        if self.sec.worker is not None:
            self.sec.stop()
            self.sec.wait()
        if self.tr.worker is not None:
            self.tr.stop()
            self.tr.wait()
        super().closeEvent(event)

    def _show_status(self, message: str) -> None:
        self.statusBar().showMessage(message or "Ready")


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv if argv is None else argv)
    application = QtWidgets.QApplication(argv)
    application.setApplicationName(APP_NAME)
    apply_gui_font(application)
    apply_style_fixes(application)
    window = MainWindow()
    window.show()
    return application.exec()


if __name__ == "__main__":
    raise SystemExit(main())
