"""TR-SAXS figures, Qt-free (drawn on plain matplotlib axes).

``draw_shot`` is the *Shot check* plot: the injections of one shot (grey),
the outliers (red) and their average (black).  The tab draws it on screen,
and :func:`save_shot_figure` writes the same plot as
``<sample>_<shot>_check.png`` for every shot during processing (bioSAXSmat2
saved a JPG per shot).
"""

from __future__ import annotations

import math
import os

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure

FIGURE_DPI = 110


def check_name(sample: str, shot: int) -> str:
    return f"{sample}_{shot:05d}_check.png"


def draw_shot(ax, shot, sample: str = "") -> None:
    """The injections of ``shot`` (a ShotResult), outliers in red, and the average."""
    bad = set(shot.outliers)
    for serial1, curve in zip(shot.serials, shot.curves):
        positive = curve.intensity > 0
        is_bad = serial1 in bad
        ax.loglog(curve.q[positive], curve.intensity[positive], "-",
                  color="tab:red" if is_bad else "0.6", lw=1.4 if is_bad else 0.8,
                  label=f"{serial1} (outlier)" if is_bad else None, zorder=3 if is_bad else 2)
    if shot.curves:
        ax.plot([], [], "-", color="0.6", lw=0.8, label=f"{len(shot.serials)} injections")
    if shot.average is not None:
        curve = shot.average
        positive = curve.intensity > 0
        ax.loglog(curve.q[positive], curve.intensity[positive], "-", color="black", lw=2,
                  label=f"average of {len(shot.used)}", zorder=4)
    time = f"{shot.time_ms:.3f} ms" if math.isfinite(shot.time_ms) else "—"
    ax.set_title((f"{sample} — " if sample else "") + f"shot {shot.shot}, reaction time {time}")
    ax.set_xlabel("q (Å⁻¹)")
    ax.set_ylabel("I(q)")
    ax.legend(fontsize=8)


def save_shot_figure(shot, path: str, sample: str = "") -> str:
    figure = Figure(figsize=(6.4, 4.8), layout="constrained")
    FigureCanvasAgg(figure)
    draw_shot(figure.add_subplot(111), shot, sample)
    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    figure.savefig(path, dpi=FIGURE_DPI)
    return path
