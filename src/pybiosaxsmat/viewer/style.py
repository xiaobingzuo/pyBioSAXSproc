"""Application-wide style: GUI font size and a cell-editor fix.

* **Font** -- the whole GUI uses 11 pt (user, 2026-12-05; the Windows default
  is 9 pt), same family as the system font.  Plots (matplotlib) keep their own
  sizes.  The size is set twice, on the application font and in the
  application style sheet: once a style sheet is set, Qt no longer passes the
  application font on to tables, headers, the menu bar and the status bar,
  and they would stay at 9 pt.
* **Cell editors** -- Qt 6.7's "windows11" style draws the editor that opens
  over a table cell (a QLineEdit, spin box or combo box inside an item view)
  with a black background, so the text typed is hard to read (SEC-SAXS frame
  ranges, TR-SAXS stopped-flow table, 2026-12-05).  The editors get the
  palette's normal base and text colours instead.
"""

from __future__ import annotations

from .qtcompat import QtGui, QtWidgets

#: Font size of the whole GUI (points).
GUI_POINT_SIZE = 11

EDITOR_SELECTORS = ("QAbstractItemView QLineEdit", "QAbstractItemView QAbstractSpinBox",
                    "QAbstractItemView QComboBox")


def editor_style_sheet(palette: QtGui.QPalette) -> str:
    base = palette.color(QtGui.QPalette.ColorRole.Base).name()
    text = palette.color(QtGui.QPalette.ColorRole.Text).name()
    highlight = palette.color(QtGui.QPalette.ColorRole.Highlight).name()
    highlighted = palette.color(QtGui.QPalette.ColorRole.HighlightedText).name()
    return (", ".join(EDITOR_SELECTORS)
            + f" {{ background-color: {base}; color: {text}; selection-background-color: {highlight};"
              f" selection-color: {highlighted}; }}")


#: Widest a left control panel may start (pixels); wider content scrolls.
MAX_PANEL_WIDTH = 760


def panel_width(scroll: QtWidgets.QScrollArea, controls: QtWidgets.QWidget,
                limit: int = MAX_PANEL_WIDTH) -> int:
    """Set the scroll area of a left control panel wide enough for its content
    (at the current font size) plus the scroll bar; returns that width, for the
    splitter."""
    bar = scroll.verticalScrollBar().sizeHint().width()
    width = min(controls.sizeHint().width() + bar + 2 * scroll.frameWidth() + 4, limit)
    scroll.setMinimumWidth(width)
    return width


#: Push-button text colour (user request 2026-12-14: blue, easier to read); grey when disabled.
BUTTON_TEXT_COLOUR = "#0b57d0"
BUTTON_DISABLED_COLOUR = "#9aa0a6"


def button_style_sheet() -> str:
    return (f"QPushButton {{ color: {BUTTON_TEXT_COLOUR}; }}\n"
            f"QPushButton:disabled {{ color: {BUTTON_DISABLED_COLOUR}; }}")


def font_style_sheet(point_size: float) -> str:
    return f"QWidget {{ font-size: {point_size:g}pt; }}"


def apply_gui_font(application: QtWidgets.QApplication, point_size: float = GUI_POINT_SIZE) -> None:
    """Use ``point_size`` for every widget (application font; see
    :func:`apply_style_fixes` for the style-sheet half)."""
    font = application.font()
    font.setPointSizeF(point_size)
    application.setFont(font)


def apply_style_fixes(application: QtWidgets.QApplication) -> None:
    """Add the font size (that of the application font) and the cell-editor
    colours and the blue button text to the application's style sheet;
    calling it again adds nothing."""
    current = application.styleSheet()
    parts = [current] if current else []
    for sheet in (font_style_sheet(application.font().pointSizeF()), editor_style_sheet(application.palette()),
                  button_style_sheet()):
        if sheet not in current:
            parts.append(sheet)
    application.setStyleSheet("\n".join(parts))
