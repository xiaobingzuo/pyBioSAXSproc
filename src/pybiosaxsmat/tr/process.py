"""TR-SAXS processing (bioSAXSmat2's ``avgTRSAXS5``).

A stopped-flow series is M injections of the same sample, each with its own
serial1, and N detector shots per injection (serial2 = 1 … N)::

    <sample>_<serial1>_<serial2>.dat

Shot k has the same reaction time in every injection, so for each k the M
curves ``<sample>_<serial1>_<k>.dat`` are

1. checked for outliers (air bubbles, a failed injection …) with the robust
   two-pass test of the batch tab (:mod:`pybiosaxsmat.batch.outliers`; needs
   at least 3 injections),
2. averaged -- mean I, error sqrt(Σσ²)/M -- into ``<sample>_<k>.avg``,
3. background-subtracted, I − α·I_bkg, into ``<sample>_<k>_bsub.dat``,
   with the *Shot check* figure in ``<sample>_<k>_check.png``,
4. given Rg and I(0) by ATSAS ``autorg`` (optional),

and everything is listed in ``<sample>_Rg_rst.txt``.

Departures from bioSAXSmat2:

* outlier removal (MATLAB averaged every file);
* the error of the average is sqrt(Σσ²)/M from the files' errors -- MATLAB's
  ``sqrt(sum(Iqs.^2))/shotNum`` used the *intensities* and divided by the
  number of shots N instead of the number of curves M;
* a missing file is skipped and reported (MATLAB stopped);
* the background is used on the sample's q (interpolated if needed);
* serial numbers are read from the names, so the zero padding does not matter.
"""

from __future__ import annotations

import datetime as _dt
import math
import os
import re
from dataclasses import dataclass, field

import numpy as np

from ..batch.atsas import AtsasError, GuinierResult, run_autorg
from ..batch.outliers import OutlierParams, find_outliers
from ..oned.curves import Curve, average_curves, read_curve, write_curve
from ..oned.logfile import files_in_folder
from ..oned.subtract import subtract
from .figures import check_name, save_shot_figure
from .timing import DetectorTiming, FlowTiming, ShotTimes, StoppedFlowProgram, shot_times

_NAME = re.compile(r"^(?P<name>.+)_(?P<s1>\d+)_(?P<s2>\d+)\.dat$", re.IGNORECASE)


# -- finding the files ---------------------------------------------------------------------

def scan_folder(folder: str) -> dict[str, dict[int, dict[int, str]]]:
    """{sample name: {serial1: {serial2: file name}}} for every
    ``<name>_<serial1>_<serial2>.dat`` in ``folder``."""
    result: dict[str, dict[int, dict[int, str]]] = {}
    for name in files_in_folder(folder):
        match = _NAME.match(name)
        if match:
            result.setdefault(match["name"], {}).setdefault(int(match["s1"]), {})[int(match["s2"])] = name
    return result


def match_sample(names, sample: str) -> str | None:
    """The scanned name for ``sample``: exact, then case-insensitive, then
    with the detector letter (``S``) in front."""
    names = list(names)
    for candidate in (sample, "S" + sample):
        if candidate in names:
            return candidate
        for name in names:
            if name.lower() == candidate.lower():
                return name
    return None


@dataclass
class TRFiles:
    folder: str
    name: str                                  # the name in the files (may carry the S prefix)
    serials: list[int]                         # serial1 used, in order
    n_shots: int
    paths: dict[tuple[int, int], str]          # (serial1, shot) -> full path
    missing: list[tuple[int, int]] = field(default_factory=list)
    absent_serials: list[int] = field(default_factory=list)   # asked for, no file at all

    def shot_paths(self, shot: int) -> list[tuple[int, str]]:
        return [(s, self.paths[(s, shot)]) for s in self.serials if (s, shot) in self.paths]


def available(folder: str, sample: str) -> tuple[str | None, dict[int, dict[int, str]]]:
    """(name in the files, {serial1: {serial2: file}}) for one sample."""
    scanned = scan_folder(folder)
    name = match_sample(scanned, sample)
    return name, (scanned.get(name, {}) if name else {})


def find_tr_files(folder: str, sample: str, serials: list[int] | None = None,
                  n_shots: int = 0) -> TRFiles:
    """The files of a TR series.  ``serials`` None = every serial1 of the
    sample; ``n_shots`` 0 = the largest serial2 found."""
    if not os.path.isdir(folder):
        raise FileNotFoundError(f"data folder not found: {folder}")
    name, found = available(folder, sample)
    if name is None:
        raise FileNotFoundError(f"no files {sample}_<serial1>_<serial2>.dat in {folder}")
    wanted = sorted(found) if serials is None else list(serials)
    absent = [s for s in wanted if s not in found]
    used = [s for s in wanted if s in found]
    if not used:
        raise FileNotFoundError(f"none of the serial numbers has files {name}_<serial1>_<serial2>.dat in {folder}")
    if n_shots <= 0:
        n_shots = max(max(found[s]) for s in used)
    paths, missing = {}, []
    for s in used:
        for k in range(1, n_shots + 1):
            if k in found[s]:
                paths[(s, k)] = os.path.join(folder, found[s][k])
            else:
                missing.append((s, k))
    return TRFiles(folder, name, used, n_shots, paths, missing, absent)


# -- processing -------------------------------------------------------------------------------

@dataclass
class TRSettings:
    data_dir: str
    result_dir: str
    sample: str
    serials: list[int] | None = None           # None = all
    n_shots: int = 0                           # 0 = all
    background_path: str = ""
    alpha: float = 1.0
    remove_outliers: bool = True
    outliers: OutlierParams = field(default_factory=OutlierParams)
    run_autorg: bool = False
    atsas_bin: str = ""
    detector: DetectorTiming = field(default_factory=DetectorTiming)
    flow: FlowTiming = field(default_factory=FlowTiming)
    program: StoppedFlowProgram | None = None
    notes: str = ""
    save_figures: bool = True                  # <sample>_<shot>_check.png per shot


@dataclass
class ShotResult:
    shot: int
    time_ms: float
    state: str
    serials: list[int]                         # injections read for this shot
    outliers: list[int] = field(default_factory=list)   # serial1 of the rejected curves
    severe: list[int] = field(default_factory=list)
    curves: list[Curve] = field(default_factory=list)   # as read (for the shot check)
    average: Curve | None = None
    bsub: Curve | None = None
    avg_path: str = ""
    bsub_path: str = ""
    figure_path: str = ""
    guinier: GuinierResult | None = None
    notes: list[tuple[str, str]] = field(default_factory=list)

    @property
    def used(self) -> list[int]:
        bad = set(self.outliers)
        return [s for s in self.serials if s not in bad]


@dataclass
class TRRun:
    settings: TRSettings
    files: TRFiles
    times: ShotTimes
    shots: list[ShotResult] = field(default_factory=list)
    results_path: str = ""
    stopped: bool = False
    notes: list[tuple[str, str]] = field(default_factory=list)

    def outlier_counts(self) -> dict[int, int]:
        """{serial1: shots in which it was an outlier}."""
        counts = {s: 0 for s in self.files.serials}
        for shot in self.shots:
            for s in shot.outliers:
                counts[s] = counts.get(s, 0) + 1
        return counts

    def suspicious_injections(self, fraction: float = 0.3) -> list[int]:
        """Injections rejected in more than ``fraction`` of the shots."""
        n = max(len(self.shots), 1)
        return [s for s, c in self.outlier_counts().items() if c / n > fraction]


def avg_name(sample: str, shot: int) -> str:
    return f"{sample}_{shot:05d}.avg"


def bsub_name(sample: str, shot: int) -> str:
    return f"{sample}_{shot:05d}_bsub.dat"


def results_name(sample: str) -> str:
    return f"{sample}_Rg_rst.txt"


def _timing_lines(settings: TRSettings) -> list[str]:
    d, f = settings.detector, settings.flow
    return [f"Detector: exposure {d.exposure_ms:g} ms, period {d.period_ms:g} ms, {d.n_shots} shots",
            f"Stopped flow: dead volume {f.dead_volume_ul:g} uL, flow {f.flow_ml_s:g} mL/s -> dead time "
            f"{f.dead_ms:.3f} ms; duration {f.duration_ms:g} ms; extra delay {f.delay_ms:g} ms",
            "Reaction time = mean of the sample ages at the start and end of the exposure (bioSAXSmat2 "
            "mapTRtime); -50 ms = previous injection only, -50 to 0 ms = part previous, part new "
            "injection (a mixture: avoid)"]


def process_shot(shot: int, files: TRFiles, settings: TRSettings, background: Curve | None,
                 times: ShotTimes) -> ShotResult:
    index = shot - 1
    time = float(times.time[index]) if index < len(times) else math.nan
    state = times.state[index] if index < len(times) else ""
    result = ShotResult(shot, time, state, [])
    curves, serials = [], []
    for serial1, path in files.shot_paths(shot):
        try:
            curves.append(read_curve(path))
            serials.append(serial1)
        except (OSError, ValueError) as exc:
            result.notes.append(("warn", f"{os.path.basename(path)} not read: {exc}"))
    result.curves, result.serials = curves, serials
    if not curves:
        result.notes.append(("error", f"shot {shot}: no files"))
        return result

    good = list(range(len(curves)))
    if settings.remove_outliers:
        if len(curves) >= 3:
            found = find_outliers(curves, settings.outliers)
            result.outliers = [serials[i] for i in found.outliers]
            result.severe = [serials[i] for i in found.severe]
            good = found.good(len(curves))
            if found.note:
                result.notes.append(("warn", f"shot {shot}: {found.note}"))
        else:
            result.notes.append(("warn", f"shot {shot}: {len(curves)} injection(s) -- outlier test needs 3"))
    if not good:
        result.notes.append(("error", f"shot {shot}: every curve is an outlier"))
        return result

    used = [curves[i] for i in good]
    average = average_curves(used, name=f"{files.name}_{shot:05d}")
    result.average = average.curve
    os.makedirs(settings.result_dir, exist_ok=True)
    result.avg_path = os.path.join(settings.result_dir, avg_name(files.name, shot))
    header = ["Files averaged: " + " ".join(c.name + ".dat" for c in used),
              "Outliers removed: " + (" ".join(f"{files.name}_{s:05d}_{shot:05d}.dat" for s in result.outliers)
                                      or "none"),
              f"Shot (serial2) : {shot}",
              f"Reaction time (ms) : {time:.3f}",
              f"Averaged {len(used)} curve(s): mean I, error sqrt(sum err^2)/N",
              f"Created : {_dt.datetime.now():%Y-%m-%d %H:%M:%S}"]
    if average.interpolated:
        header.append("Some curves had different q points and were interpolated onto the first curve's q")
    write_curve(result.avg_path, average.curve, header)
    if settings.save_figures:
        try:
            result.figure_path = save_shot_figure(
                result, os.path.join(settings.result_dir, check_name(files.name, shot)), files.name)
        except (OSError, ValueError) as exc:
            result.notes.append(("warn", f"shot {shot}: figure not saved: {exc}"))

    if background is not None:
        try:
            bsub = subtract(average.curve, background, settings.alpha, 0.0,
                            name=f"{files.name}_{shot:05d}_bsub")
        except ValueError as exc:
            result.notes.append(("error", f"shot {shot}: {exc}"))
            return result
        result.bsub = bsub
        result.bsub_path = os.path.join(settings.result_dir, bsub_name(files.name, shot))
        write_curve(result.bsub_path, bsub, [
            "Files averaged: " + " ".join(c.name + ".dat" for c in used),
            f"bkg: {os.path.abspath(settings.background_path)}",
            f"alpha : {settings.alpha:.6f}",
            f"Reaction time (ms) : {time:.3f}",
            "I_sub = I_avg - alpha * I_bkg; error sqrt(err_avg^2 + (alpha * err_bkg)^2)",
        ])
        if settings.run_autorg:
            try:
                result.guinier = run_autorg(result.bsub_path, settings.atsas_bin)
            except AtsasError as exc:
                result.notes.append(("warn", f"shot {shot}: {exc}"))
    return result


def write_results(run: TRRun) -> str:
    settings = run.settings
    path = os.path.join(settings.result_dir, results_name(run.files.name))
    lines = ["#", f"# TR-SAXS results, pyBioSAXSmat, {_dt.datetime.now():%Y-%m-%d %H:%M:%S}"]
    if settings.notes:
        lines.append(f"# Notes: {settings.notes}")
    if settings.program is not None:
        lines += ["# " + line for line in settings.program.as_text()]
    lines += ["# " + line for line in _timing_lines(settings)]
    lines.append(f"# file: {run.files.name}; shotNum: {run.files.n_shots}; ser#: "
                 + " ".join(str(s) for s in run.files.serials))
    lines.append(f"# data folder: {run.files.folder}")
    lines.append(f"# background: {settings.background_path or 'none'}; alpha {settings.alpha:g}")
    lines.append("# outliers: " + (settings.outliers.describe() if settings.remove_outliers else "not removed"))
    lines.append("#")
    lines.append("# file_name  shot  time_ms  Rg  RgErr  Io  IoErr  n_used  outlier_serials")
    for shot in run.shots:
        g = shot.guinier
        values = (f"{g.rg:.4E}  {g.rg_err:.4E}  {g.i0:.4E}  {g.i0_err:.4E}" if g is not None
                  else "NaN  NaN  NaN  NaN")
        name = os.path.basename(shot.bsub_path or shot.avg_path) or f"shot_{shot.shot:05d}"
        outl = ",".join(str(s) for s in shot.outliers) or "-"
        lines.append(f"{name}  {shot.shot}  {shot.time_ms:.3f}  {values}  {len(shot.used)}  {outl}")
    os.makedirs(settings.result_dir, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")
    return path


def run_tr(settings: TRSettings, on_progress=None, should_stop=None, on_shot=None) -> TRRun:
    """Process a whole series; ``on_progress(done, total, text)``,
    ``should_stop()`` and ``on_shot(ShotResult)`` are optional callbacks."""
    files = find_tr_files(settings.data_dir, settings.sample, settings.serials, settings.n_shots)
    detector = DetectorTiming(settings.detector.exposure_ms, settings.detector.period_ms, files.n_shots)
    times = shot_times(detector, settings.flow)
    run = TRRun(settings, files, times)
    if files.absent_serials:
        run.notes.append(("warn", "no files for serial1 " + ", ".join(str(s) for s in files.absent_serials)))
    if files.missing:
        shown = ", ".join(f"{s}/{k}" for s, k in files.missing[:12])
        more = f" … ({len(files.missing)} in all)" if len(files.missing) > 12 else ""
        run.notes.append(("warn", f"missing serial1/shot: {shown}{more}"))
    background = None
    if settings.background_path:
        background = read_curve(settings.background_path)
    else:
        run.notes.append(("warn", "no background file: averages only (no subtraction, no Rg)"))
    for shot in range(1, files.n_shots + 1):
        if should_stop is not None and should_stop():
            run.stopped = True
            break
        result = process_shot(shot, files, settings, background, times)
        run.shots.append(result)
        if on_shot is not None:
            on_shot(result)
        if on_progress is not None:
            on_progress(shot, files.n_shots, f"shot {shot}")
    if run.shots:
        run.results_path = write_results(run)
    suspicious = run.suspicious_injections()
    if suspicious:
        counts = run.outlier_counts()
        run.notes.append(("warn", "injections rejected in more than 30 % of the shots (check them): "
                          + ", ".join(f"{s} ({counts[s]} shots)" for s in suspicious)))
    return run


def read_results(path: str) -> list[dict]:
    """Rows of a ``<sample>_Rg_rst.txt`` (ours: with shot and time; MATLAB's:
    file Rg RgErr Io IoErr, shot from the file name)."""
    rows = []
    with open(path, encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            fields = raw.split()
            if not fields or fields[0].startswith("#"):
                continue
            try:
                if len(fields) >= 9:
                    rows.append({"file": fields[0], "shot": int(fields[1]), "time_ms": float(fields[2]),
                                 "rg": float(fields[3]), "rg_err": float(fields[4]),
                                 "i0": float(fields[5]), "i0_err": float(fields[6])})
                elif len(fields) == 5:
                    match = re.search(r"_(\d+)_bsub", fields[0], re.IGNORECASE)
                    rows.append({"file": fields[0], "shot": int(match[1]) if match else len(rows) + 1,
                                 "time_ms": math.nan, "rg": float(fields[1]), "rg_err": float(fields[2]),
                                 "i0": float(fields[3]), "i0_err": float(fields[4])})
            except ValueError:
                continue
    return rows
