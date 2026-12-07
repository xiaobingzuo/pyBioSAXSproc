"""SEC (FPLC) UV elution profiles and the frame → elution-volume mapping.

UV files are the ``.asc`` exports of ÄKTA UNICORN: tab-separated, a few
header lines, then one (ml, mAU) column pair per curve (UV1 260 nm, UV2
280 nm, ...); the pairs may have different lengths, so short columns end in
blanks.  Plain two-or-more-column text or CSV (x, y) also works.

A SAXS frame k is placed on the elution-volume axis as bioSAXSmat2 does
(``plotSAXSSeries``)::

    V = (k * period + delay) * flow / 60          [mL; s/frame, s, mL/min]

and *Align at peak* (``AlignUVSAXSatPeakButtonPushed``) sets the delay so
that the UV maximum and the SAXS maximum fall on the same volume::

    delay = V_UVmax * 60 / flow - k_SAXSmax * period

Here each maximum can be searched in a window (the part of the plot on
screen), so an injection spike or a void peak does not win.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass

import numpy as np

DEFAULT_FLOW = 0.4        # mL/min
DEFAULT_PERIOD = 2.0      # s per frame
DEFAULT_DELAY = 30.0      # s


@dataclass
class UVTrace:
    name: str             # e.g. "UV1_260nm"
    volume: np.ndarray    # mL
    absorbance: np.ndarray
    path: str = ""
    unit: str = "mAU"

    @property
    def wavelength(self) -> int | None:
        """260 for "UV1_260nm"; None when the name gives no wavelength."""
        match = re.search(r"(\d{3})\s*nm", self.name, flags=re.IGNORECASE)
        return int(match.group(1)) if match else None

    @property
    def label(self) -> str:
        stem = os.path.splitext(os.path.basename(self.path))[0] if self.path else ""
        return f"{stem}: {self.name}" if stem and stem != self.name else self.name


def _float(text: str):
    try:
        return float(text)
    except ValueError:
        return None


def _short_name(text: str, fallback: str) -> str:
    """``"Superdex ... 3min001:10_UV1_260nm"`` -> ``"UV1_260nm"``."""
    text = text.strip()
    match = re.search(r"(UV\d*[_ ]?\d+\s*nm)", text, flags=re.IGNORECASE)
    if match:
        return match.group(1).replace(" ", "")
    if ":" in text:
        text = text.rsplit(":", 1)[1]
    text = re.sub(r"^\d+_", "", text).strip()
    return text or fallback


def read_uv(path: str) -> list[UVTrace]:
    """Every (volume, absorbance) curve in ``path``."""
    with open(path, encoding="utf-8", errors="replace") as handle:
        lines = [line.rstrip("\r\n") for line in handle]
    tabbed = sum("\t" in line for line in lines) > len(lines) // 2
    if not tabbed:
        return [_read_plain(path, lines)]
    rows = [line.split("\t") for line in lines]
    width = max(len(r) for r in rows)
    pairs = max(1, width // 2)
    columns: list[tuple[list, list]] = [([], []) for _ in range(pairs)]
    header_rows = []
    for cells in rows:
        cells = cells + [""] * (width - len(cells))
        numeric = False
        for j in range(pairs):
            x, y = _float(cells[2 * j]), _float(cells[2 * j + 1]) if 2 * j + 1 < width else None
            if x is not None and y is not None:
                columns[j][0].append(x)
                columns[j][1].append(y)
                numeric = True
        if not numeric and not columns[0][0]:
            header_rows.append(cells)
    stem = os.path.splitext(os.path.basename(path))[0]
    traces = []
    for j, (x, y) in enumerate(columns):
        if len(x) < 2:
            continue
        name, unit = "", "mAU"
        for cells in header_rows:
            text = cells[2 * j].strip() if 2 * j < len(cells) else ""
            if text and _float(text) is None and text.lower() not in ("ml", "min"):
                name = name or text
            if 2 * j + 1 < len(cells) and cells[2 * j].strip().lower() in ("ml", "min"):
                unit = cells[2 * j + 1].strip() or unit
        traces.append(UVTrace(_short_name(name, f"{stem} #{j + 1}"), np.array(x), np.array(y), path, unit))
    if not traces:
        raise ValueError(f"{os.path.basename(path)}: no (volume, absorbance) data")
    return traces


def _read_plain(path: str, lines: list[str]) -> UVTrace:
    x, y = [], []
    for line in lines:
        values = [_float(v) for v in line.replace(",", " ").replace(";", " ").split()]
        if len(values) >= 2 and values[0] is not None and values[1] is not None:
            x.append(values[0])
            y.append(values[1])
    if len(x) < 2:
        raise ValueError(f"{os.path.basename(path)}: no (volume, absorbance) data")
    stem = os.path.splitext(os.path.basename(path))[0]
    return UVTrace(stem, np.array(x), np.array(y), path)


def frames_to_volume(frames, period: float, delay: float, flow: float) -> np.ndarray:
    return (np.asarray(frames, dtype=float) * period + delay) * flow / 60.0


def volume_to_frames(volume, period: float, delay: float, flow: float) -> np.ndarray:
    return (np.asarray(volume, dtype=float) * 60.0 / flow - delay) / period


def _argmax_in(x: np.ndarray, y: np.ndarray, window) -> int:
    inside = np.isfinite(y)
    if window is not None:
        low, high = min(window), max(window)
        inside &= (x >= low) & (x <= high)
    if not np.any(inside):
        raise ValueError("no points in the search window")
    candidates = np.flatnonzero(inside)
    return int(candidates[np.argmax(y[candidates])])


def align_delay(uv: UVTrace, frames, areas, period: float, flow: float,
                uv_window=None, frame_window=None) -> tuple[float, float, int]:
    """The delay (s) that puts the SAXS maximum on the UV maximum.

    Returns (delay, UV peak volume, SAXS peak frame).  ``uv_window`` (mL) and
    ``frame_window`` (frames) limit where each maximum is looked for.
    """
    if flow <= 0 or period <= 0:
        raise ValueError("flow rate and frame period must be positive")
    i = _argmax_in(np.asarray(uv.volume, float), np.asarray(uv.absorbance, float), uv_window)
    frames = np.asarray(frames, dtype=float)
    k = _argmax_in(frames, np.asarray(areas, dtype=float), frame_window)
    v_peak = float(uv.volume[i])
    frame_peak = int(frames[k])
    return v_peak * 60.0 / flow - frame_peak * period, v_peak, frame_peak
