"""SEC-SAXS series: the integrated SAXS intensity of every frame (IqArea_vs_N),
baseline correction and averaging of frame ranges.

A SEC-SAXS measurement is one serial1 with hundreds of frames (serial2):
``S<sample>_<serial1>_<serial2>.dat``.  This is bioSAXSmat2's SEC tab
(``secIqAreaVsN``, ``avgSECsaxsScans``, ``linearBaselineFit``,
``DoBaselineCorrectionButtonPushed``, ``LoadSAXSIntegrationButtonPushed``):

* **Integration** -- each frame's ``sum(dq * I)`` over q_low <= q < q_high
  (``curveArea.m``: dq is the mean of the spacings on either side of a point).
  The q points are those of MATLAB's p-coded ``findQrange``: first q >= q_low
  up to the last q < q_high (checked against the areas MATLAB wrote for the
  example data, 12-ID-B 2026-3, serial 95: identical to 7 digits).  Frames
  whose area falls outside the *area cut-off* are outliers (the cut-off was
  first meant to drop frames that were not normalised by It).  *Missing*
  frames are numbers between 1 and the last good frame that were not found.
* **IqArea_vs_N file** -- ``IqArea_vs_N_<template>.dat`` with the same
  header as MATLAB writes, so either program can reload it.  Two header lines
  are added (q range, area cut-off); MATLAB's reader ignores them.
* **Baseline** -- the drift of the buffer level is assumed to be a scaling
  (as in MATLAB): a straight line ``area = a (k - J0) + b`` is fitted to the
  frames of two buffer zones, J0 = floor(mean(zone 1)), and frame k is scaled
  by ``1 / (1 + dSc (k - J0))`` with dSc = a / b.
* **Averaging** -- the good frames of a range, each scaled by its baseline
  factor when the correction is applied: mean I, error sqrt(sum err^2) / N
  (SAXSLee's rule, as in MATLAB).  Written as ``<sample><tag>_<serial1>.avg``.

Departures from MATLAB (by choice):

* Zones and ranges are looked up by *frame number*.  MATLAB indexed the area
  array by position (``areas(numLow3:numHigh3)``), which picks the wrong
  frames as soon as one frame is missing or rejected.
* A falling baseline (dSc < 0) is corrected too.  MATLAB's averaging set
  dSc = 0 when it was negative; here the only limit is that every scale
  factor stays positive.
"""

from __future__ import annotations

import datetime as _dt
import math
import os
import re
from dataclasses import dataclass, field

import numpy as np

from ..oned.curves import Curve, average_curves, read_curve

DEFAULT_Q_RANGE = (0.01, 0.6)
DEFAULT_AREA_CUTOFF = (0.0, 1.0)
IQAREA_PREFIX = "IqArea_vs_N_"

_TRAILING_DIGITS = re.compile(r"_(\d+)$")


# -- finding the frames --------------------------------------------------------


@dataclass
class SecSeries:
    """The frames of one SEC-SAXS measurement in one folder."""

    folder: str
    template: str                     # "SA2p2Mg65cRNA_00095": the name without _<serial2>
    frames: dict[int, str]            # serial2 -> path
    others: list[str] = field(default_factory=list)   # other templates with the same serial1

    @property
    def serial1(self) -> int:
        return serial_of_template(self.template)

    @property
    def frame_numbers(self) -> list[int]:
        return sorted(self.frames)

    def __len__(self) -> int:
        return len(self.frames)


def serial_of_template(template: str) -> int:
    """``"SA2p2Mg65cRNA_00095"`` -> 95; 0 when there is no trailing number."""
    match = _TRAILING_DIGITS.search(template or "")
    return int(match.group(1)) if match else 0


def _scan(folder: str) -> dict[str, dict[int, str]]:
    """template -> {serial2: path} for every ``<template>_<digits>.dat`` in ``folder``."""
    if not os.path.isdir(folder):
        raise FileNotFoundError(f"folder not found: {folder or '(empty)'}")
    found: dict[str, dict[int, str]] = {}
    with os.scandir(folder) as entries:
        for entry in entries:
            name = entry.name
            if not name.lower().endswith(".dat"):
                continue
            parts = name[:-4].rsplit("_", 2)
            if len(parts) != 3 or not parts[1].isdigit() or not parts[2].isdigit():
                continue
            template = f"{parts[0]}_{parts[1]}"
            found.setdefault(template, {})[int(parts[2])] = entry.path
    return found


def find_series(folder: str, serial1: int) -> SecSeries:
    """The frames ``*_<serial1>_<serial2>.dat`` of ``folder``.

    If differently named samples share the serial1, the one with the most
    frames is taken and the others are listed in ``SecSeries.others``.
    """
    groups = {template: frames for template, frames in _scan(folder).items()
              if serial_of_template(template) == serial1}
    if not groups:
        raise FileNotFoundError(f"no files *_{serial1:05d}_*.dat in {folder}")
    ordered = sorted(groups, key=lambda t: (-len(groups[t]), t))
    return SecSeries(folder, ordered[0], groups[ordered[0]], others=ordered[1:])


def find_series_by_template(folder: str, template: str) -> SecSeries:
    """The frames ``<template>_<serial2>.dat`` of ``folder`` (reloading a file)."""
    frames = _scan(folder).get(template)
    if not frames:
        raise FileNotFoundError(f"no files {template}_*.dat in {folder}")
    return SecSeries(folder, template, frames)


def frame_time(path: str) -> _dt.datetime | None:
    """The ``% Date & Time : 23-Sep-2026 17:33:05`` header line of a frame."""
    try:
        with open(path, encoding="utf-8", errors="replace") as handle:
            for _ in range(40):
                line = handle.readline()
                if not line:
                    break
                text = line.lstrip("%#").strip()
                if text.lower().startswith("date & time") and ":" in text:
                    return _dt.datetime.strptime(text.split(":", 1)[1].strip(), "%d-%b-%Y %H:%M:%S")
    except (OSError, ValueError):
        return None
    return None


def frame_period(series: SecSeries) -> tuple[float, int, int]:
    """Seconds per frame from the time stamps of the first and last frame.

    Returns (period, first frame, last frame); raises ValueError when the
    headers carry no usable time.  The stamps have 1 s resolution, so the
    error is about 2 s / (number of frames).
    """
    numbers = series.frame_numbers
    if len(numbers) < 2:
        raise ValueError("need at least two frames")
    first, last = numbers[0], numbers[-1]
    t0, t1 = frame_time(series.frames[first]), frame_time(series.frames[last])
    if t0 is None or t1 is None:
        raise ValueError("no 'Date & Time' in the frame headers")
    seconds = (t1 - t0).total_seconds()
    if seconds <= 0:
        raise ValueError("frame time stamps do not increase")
    return seconds / (last - first), first, last


# -- integration -----------------------------------------------------------------


def q_range_indices(q: np.ndarray, q_low: float, q_high: float) -> tuple[int, int]:
    """First and last index used by the integral: first q >= q_low up to the
    last q < q_high, kept one point away from both ends (``curveArea.m``)."""
    q = np.asarray(q, dtype=float)
    if len(q) < 3:
        raise ValueError("a curve needs at least 3 points to integrate")
    first = int(np.searchsorted(q, q_low, side="left"))
    last = int(np.searchsorted(q, q_high, side="left")) - 1
    first = max(first, 1)
    last = min(last, len(q) - 2)
    if last < first:
        raise ValueError(f"no q points between {q_low:g} and {q_high:g} Å⁻¹")
    return first, last


def curve_area(q: np.ndarray, intensity: np.ndarray, first: int, last: int) -> float:
    """``sum(dq * I)`` over points first..last, dq the mean of the two
    neighbouring spacings (``curveArea.m``)."""
    q = np.asarray(q, dtype=float)
    dq = 0.5 * (q[first + 1:last + 2] - q[first - 1:last])
    return float(np.sum(dq * np.asarray(intensity, dtype=float)[first:last + 1]))


def integrated_area(curve: Curve, q_range=DEFAULT_Q_RANGE) -> float:
    first, last = q_range_indices(curve.q, *q_range)
    return curve_area(curve.q, curve.intensity, first, last)


@dataclass
class IqArea:
    """The integrated intensity of each good frame (``IqArea_vs_N``)."""

    template: str
    frames: np.ndarray                     # good frame numbers, ascending
    areas: np.ndarray
    outliers: list[int] = field(default_factory=list)    # outside the area cut-off
    missing: list[int] = field(default_factory=list)     # 1..max(frames), not found
    data_folder: str = ""
    result_folder: str = ""
    q_range: tuple[float, float] | None = None
    area_cutoff: tuple[float, float] | None = None
    processed: str = ""
    stopped: bool = False
    path: str = ""                         # file it was read from or written to
    serial_hint: int = 0                   # serial1 of an old file without a template

    @property
    def serial1(self) -> int:
        return serial_of_template(self.template) or self.serial_hint

    def __len__(self) -> int:
        return len(self.frames)


def integrate_series(series: SecSeries, q_range=DEFAULT_Q_RANGE, area_cutoff=DEFAULT_AREA_CUTOFF,
                     on_progress=None, should_stop=None) -> IqArea:
    """Integrate every frame of ``series``.

    ``on_progress(done, total, text)`` is called as frames are read;
    ``should_stop()`` returning True ends the loop (``IqArea.stopped``).
    """
    numbers = series.frame_numbers
    if not numbers:
        raise ValueError("the series has no frames")
    low, high = float(area_cutoff[0]), float(area_cutoff[1])
    good, areas, outliers = [], [], []
    indices = None
    reference_q = None
    stopped = False
    total = len(numbers)
    for done, number in enumerate(numbers, start=1):
        if should_stop is not None and should_stop():
            stopped = True
            break
        curve = read_curve(series.frames[number])
        if reference_q is None or len(curve.q) != len(reference_q) or not np.array_equal(curve.q, reference_q):
            reference_q = curve.q
            indices = q_range_indices(curve.q, *q_range)
        area = curve_area(curve.q, curve.intensity, *indices)
        if low <= area <= high and math.isfinite(area):
            good.append(number)
            areas.append(area)
        else:
            outliers.append(number)
        if on_progress is not None and (done % 10 == 0 or done == total):
            on_progress(done, total, os.path.basename(series.frames[number]))
    missing = []
    if good:
        found = set(good) | set(outliers)
        missing = [k for k in range(1, max(good) + 1) if k not in found]
    return IqArea(series.template, np.array(good, dtype=int), np.array(areas, dtype=float),
                  outliers=outliers, missing=missing, data_folder=series.folder,
                  q_range=(float(q_range[0]), float(q_range[1])), area_cutoff=(low, high),
                  processed=_now(), stopped=stopped)


def _now() -> str:
    return _dt.datetime.now().strftime("%d-%b-%Y %H:%M:%S")


def _number_list(numbers) -> str:
    """MATLAB's ``regexprep(num2str(x'), '\\s+', ',')``; a space when empty."""
    return ",".join(str(int(n)) for n in numbers) if len(numbers) else " "


def iqarea_path(result_folder: str, template: str) -> str:
    return os.path.join(result_folder, f"{IQAREA_PREFIX}{template}.dat")


def write_iqarea(path: str, iq: IqArea) -> str:
    """Write ``iq`` in MATLAB's IqArea_vs_N layout; returns the path."""
    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    lines = [f"# Original data folder: {iq.data_folder}",
             f"# Result data folder: {iq.result_folder or os.path.dirname(os.path.abspath(path))}",
             f"# Data file: {iq.template}",
             f"# Outliers: {_number_list(iq.outliers)}",
             f"# Missing: {_number_list(iq.missing)}",
             f"# Processed time: {iq.processed or _now()}"]
    if iq.q_range is not None:
        lines.append(f"# q range (A^-1): {iq.q_range[0]:.4f} {iq.q_range[1]:.4f}")
    if iq.area_cutoff is not None:
        lines.append(f"# Area cut-off: {iq.area_cutoff[0]:g} {iq.area_cutoff[1]:g}")
    lines += ["# ", "# frame_Num   Integrate_I(q)"]
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")
        for number, area in zip(iq.frames, iq.areas):
            handle.write(f"{int(number):5d}  {area:.6E}\n")
    iq.path = path
    return path


def _parse_numbers(text: str) -> list[int]:
    return [int(float(v)) for v in re.split(r"[\s,;]+", text.strip()) if v]


def read_iqarea(path: str) -> IqArea:
    """Read an IqArea_vs_N file (ours or MATLAB's, old or new header).

    Files from the first MATLAB version have no header; the template is then
    taken from the file name when it has one (``IqArea_vs_N_<template>.dat``).
    """
    header: dict[str, str] = {}
    rows = []
    with open(path, encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line[0] in "#%":
                text = line.lstrip("#%").strip()
                if ":" in text:
                    key, _, value = text.partition(":")
                    header[key.strip().lower()] = value.strip()
                continue
            values = line.replace(",", " ").split()
            try:
                frame, area = float(values[0]), float(values[1])
            except (ValueError, IndexError):
                continue
            if frame != int(frame):
                raise ValueError(f"{os.path.basename(path)}: not an IqArea_vs_N file "
                                 f"(first column {values[0]} is not a frame number)")
            rows.append((int(frame), area))
    if not rows:
        raise ValueError(f"{os.path.basename(path)}: no frame / area rows")
    data = sorted(rows)
    template = header.get("data file", "")
    serial_hint = 0
    if not template:              # first MATLAB version: IqArea_vs_N_<serial1>.dat, no header
        stem = os.path.splitext(os.path.basename(path))[0]
        rest = stem[len(IQAREA_PREFIX):] if stem.startswith(IQAREA_PREFIX) else stem
        if rest.isdigit():
            serial_hint = int(rest)
        else:
            template = rest
    q_range = cutoff = None
    if "q range (a^-1)" in header:
        values = [float(v) for v in header["q range (a^-1)"].split()]
        q_range = (values[0], values[1]) if len(values) == 2 else None
    if "area cut-off" in header:
        values = [float(v) for v in header["area cut-off"].split()]
        cutoff = (values[0], values[1]) if len(values) == 2 else None
    return IqArea(template, np.array([r[0] for r in data], dtype=int),
                  np.array([r[1] for r in data], dtype=float),
                  outliers=_parse_numbers(header.get("outliers", "")),
                  missing=_parse_numbers(header.get("missing", "")),
                  data_folder=header.get("original data folder", ""),
                  result_folder=header.get("result data folder", ""),
                  q_range=q_range, area_cutoff=cutoff,
                  processed=header.get("processed time", ""), path=path, serial_hint=serial_hint)


# -- baseline --------------------------------------------------------------------


@dataclass
class Baseline:
    """``area = slope (k - j0) + intercept``; frame k is scaled by 1/(1 + dsc (k - j0))."""

    dsc: float
    j0: int
    slope: float
    intercept: float
    zone1: tuple[int, int]
    zone2: tuple[int, int]
    n_points: int = 0

    def factor(self, frames) -> np.ndarray:
        """1 + dsc (k - j0): the drift of the buffer level relative to frame j0."""
        return 1.0 + self.dsc * (np.asarray(frames, dtype=float) - self.j0)

    def scale(self, frames) -> np.ndarray:
        """The correction applied to frames k: 1 / (1 + dsc (k - j0))."""
        factor = self.factor(frames)
        if np.any(factor <= 0):
            raise ValueError("baseline correction undefined: 1 + dSc·(k − J0) ≤ 0 for some frames")
        return 1.0 / factor

    def line(self, frames) -> np.ndarray:
        return self.slope * (np.asarray(frames, dtype=float) - self.j0) + self.intercept


def _zone(zone) -> tuple[int, int]:
    first, last = int(zone[0]), int(zone[1])
    return (first, last) if first <= last else (last, first)


def fit_baseline(frames, areas, zone1, zone2) -> Baseline:
    """Straight-line fit to the areas of the frames inside the two zones."""
    frames = np.asarray(frames, dtype=float)
    areas = np.asarray(areas, dtype=float)
    zone1, zone2 = _zone(zone1), _zone(zone2)
    inside = (((frames >= zone1[0]) & (frames <= zone1[1])) |
              ((frames >= zone2[0]) & (frames <= zone2[1]))) & np.isfinite(areas)
    x, y = frames[inside], areas[inside]
    if len(np.unique(x)) < 2:
        raise ValueError("fewer than 2 good frames in the two baseline zones")
    j0 = int(math.floor((zone1[0] + zone1[1]) / 2))
    slope, intercept = np.polyfit(x - j0, y, 1)
    if intercept <= 0:
        raise ValueError("baseline level at J0 is not positive; check the zones")
    return Baseline(float(slope / intercept), j0, float(slope), float(intercept),
                    zone1, zone2, int(len(x)))


# -- averaging -------------------------------------------------------------------


@dataclass
class SecAverage:
    curve: Curve
    frames: list[int]                 # the frames averaged
    frame_range: tuple[int, int]
    excluded: list[int]               # in the range but not good (outliers / missing)
    template: str
    tag: str
    baseline: Baseline | None = None
    path: str = ""


def normal_tag(tag: str) -> str:
    """``"bkg1"`` -> ``"_bkg1"``; MATLAB's fields were typed with the underscore."""
    tag = (tag or "").strip()
    return tag if not tag or tag.startswith("_") else "_" + tag


def average_name(template: str, tag: str) -> str:
    """``("SA2p2Mg65cRNA_00095", "_bkg1")`` -> ``"SA2p2Mg65cRNA_bkg1_00095.avg"``."""
    tag = normal_tag(tag)
    sample, sep, serial = template.rpartition("_")
    if not sep:
        return f"{template}{tag}.avg"
    return f"{sample}{tag}_{serial}.avg"


def average_frames(series: SecSeries, good_frames, frame_range, tag: str = "",
                   baseline: Baseline | None = None) -> SecAverage:
    """Average the good frames of ``frame_range`` (inclusive), each scaled by
    the baseline correction when ``baseline`` is given."""
    first, last = _zone(frame_range)
    good = {int(k) for k in good_frames}
    chosen = [k for k in range(first, last + 1) if k in good and k in series.frames]
    excluded = [k for k in range(first, last + 1) if k not in chosen]
    if not chosen:
        raise ValueError(f"no good frames in {first}–{last}")
    scales = baseline.scale(chosen) if baseline is not None else np.ones(len(chosen))
    curves = []
    for number, scale in zip(chosen, scales):
        curve = read_curve(series.frames[number])
        curves.append(Curve(curve.q, curve.intensity * scale, curve.error * scale, name=curve.name))
    name = os.path.splitext(average_name(series.template, tag))[0]
    average = average_curves(curves, name=name)
    return SecAverage(average.curve, chosen, (first, last), excluded, series.template,
                      normal_tag(tag), baseline)


def _ranges_text(numbers: list[int]) -> str:
    """[1, 2, 3, 7, 9, 10] -> "1-3, 7, 9-10"."""
    parts = []
    numbers = sorted(numbers)
    i = 0
    while i < len(numbers):
        j = i
        while j + 1 < len(numbers) and numbers[j + 1] == numbers[j] + 1:
            j += 1
        parts.append(str(numbers[i]) if i == j else f"{numbers[i]}-{numbers[j]}")
        i = j + 1
    return ", ".join(parts)


def write_sec_average(path: str, average: SecAverage, data_folder: str) -> str:
    """``.avg`` in bioSAXSmat2's layout (header lines MATLAB writes, plus the
    frames used); returns the path."""
    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    b = average.baseline
    dsc, j0 = (b.dsc, b.j0) if b is not None else (0.0, 0)
    lines = [f"# Original data folder: {data_folder}",
             f"# Data file: {average.template}",
             f"# BaseLine Correction param [dSc, J0] sc=1/[1+dSc*(k-J0)]: [{dsc:.3E}, {j0:d}]",
             f"# Frame range: {average.frame_range[0]}  {average.frame_range[1]}",
             f"# Frames averaged: {len(average.frames)}",
             f"# Frames left out (area cut-off or missing): {_ranges_text(average.excluded) or 'none'}",
             f"# Time processed: {_now()}",
             "# Mean I; error sqrt(sum err^2)/N",
             "# ",
             "% q(A^-1)   I(q)    I(q)_SE"]
    curve = average.curve
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")
        for q, i, e in zip(curve.q, curve.intensity, curve.error):
            handle.write(f"{q:.4E}  {i:.6E}  {e:.4E}\n")
    average.path = path
    return path
