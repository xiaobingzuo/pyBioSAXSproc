"""Sample concentration from the SEC UV profile.

Absorbance A (in AU over the cell's path length) is converted with an
OD → concentration coefficient F, given in µg/mL per absorbance unit for a
1 cm path (in the code, mg/mL per AU: F/1000)::

    c = A / path_cm * F

Default coefficients (editable in the tab):

=========  ==========  ===================================================
molecule   wavelength  F (µg/mL per A, 1 cm)
=========  ==========  ===================================================
RNA        260 nm      40
ssDNA      260 nm      33
dsDNA      260 nm      50
protein    280 nm      MW / ε280 × 1000, ε280 (M⁻¹cm⁻¹) from the sequence
=========  ==========  ===================================================

ε280 by Pace et al. (1995), as ExPASy ProtParam: 5500 per Trp, 1490 per Tyr,
125 per cystine (pair of Cys in a disulfide); MW from average residue
masses plus one water.

Estimate for SAXS frames N1–N2 (``estimate``): every frame N of the range is
placed on the UV profile at its elution volume V(N) (after the two profiles
have been aligned), the UV absorbance is interpolated there, the UV baseline
(mean over the buffer ranges) is subtracted, and the concentrations are
averaged over the frames.  This is the concentration of the sample as it
passed the UV cell.

The SAXS peak is broader than the UV peak because the sample is smeared in
the SAXS capillary.  A second value describes that: the excess SAXS integral
of each frame (integral minus buffer level) is proportional to the
concentration in the capillary, for one species.  Scaled so that its
integral over a peak window equals the mass the UV gives there::

    c(k) = excess(k) * ∫ c_UV dV / ∫ excess dV

it is the frame-averaged concentration in the capillary.  It assumes one
species in the window (aggregates scatter more per mg).
"""

from __future__ import annotations

import re
from dataclasses import dataclass

import numpy as np

from .uv import UVTrace, frames_to_volume

_trapz = getattr(np, "trapezoid", None) or np.trapz      # numpy < 2 has only trapz

#: Default OD → concentration coefficients, µg/mL per A260 (1 cm).
NUCLEIC_COEFFICIENTS = {"RNA": 40.0, "ssDNA": 33.0, "dsDNA": 50.0}
#: The same in mg/mL per AU.
NUCLEIC_FACTORS = {key: value / 1000 for key, value in NUCLEIC_COEFFICIENTS.items()}
#: Common UV flow-cell path lengths, mm (2 mm: ÄKTAmicro, as used at 12-ID-B).
PATH_PRESETS_MM = (2.0, 5.0, 10.0)
#: Above this the UV detector is usually no longer linear (rule of thumb).
UV_LINEAR_LIMIT_MAU = 2000.0
DEFAULT_PATH_MM = 2.0

# Average residue masses (Da) as ExPASy ProtParam; U selenocysteine, O pyrrolysine.
RESIDUE_MASS = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388,
    "E": 129.1155, "Q": 128.1307, "G": 57.0519, "H": 137.1411, "I": 113.1594,
    "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766, "P": 97.1167,
    "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326,
    "U": 150.0388, "O": 237.3018,
}
WATER = 18.01524
EPS_TRP, EPS_TYR, EPS_CYSTINE = 5500, 1490, 125


def clean_sequence(text: str) -> str:
    """One-letter sequence: FASTA header lines, spaces, digits and ``*`` removed."""
    lines = [line for line in text.splitlines() if not line.lstrip().startswith(">")]
    sequence = re.sub(r"[\s\d*\-.]", "", "".join(lines)).upper()
    unknown = sorted(set(sequence) - set(RESIDUE_MASS))
    if unknown:
        raise ValueError("not amino-acid letters: " + " ".join(unknown))
    if not sequence:
        raise ValueError("no sequence")
    return sequence


@dataclass
class ProteinParameters:
    length: int
    mw: float                 # Da
    eps280: float             # M⁻¹cm⁻¹
    n_trp: int
    n_tyr: int
    n_cys: int
    cystines: bool

    @property
    def factor(self) -> float:
        """mg/mL per AU (1 cm): MW / ε280."""
        if self.eps280 <= 0:
            raise ValueError("ε280 is 0 (no Trp, Tyr or cystine): the protein cannot be measured at 280 nm")
        return self.mw / self.eps280

    @property
    def abs_01_percent(self) -> float:
        """A280 of 1 mg/mL (ε280 / MW), as ProtParam's 'Abs 0.1%'."""
        return self.eps280 / self.mw


def protein_parameters(sequence: str, cystines: bool = True) -> ProteinParameters:
    """ε280 and MW from a protein sequence (Pace et al. 1995 / ProtParam).

    ``cystines`` -- all Cys pairs form disulfides (ProtParam's first value);
    False for reduced Cys (no contribution).
    """
    seq = clean_sequence(sequence)
    n_trp, n_tyr, n_cys = seq.count("W"), seq.count("Y"), seq.count("C")
    eps = EPS_TRP * n_trp + EPS_TYR * n_tyr + (EPS_CYSTINE * (n_cys // 2) if cystines else 0)
    mw = sum(RESIDUE_MASS[a] for a in seq) + WATER
    return ProteinParameters(len(seq), mw, float(eps), n_trp, n_tyr, n_cys, cystines)


def absorbance_to_mg_ml(a_mau, path_mm: float, factor: float):
    """mAU over ``path_mm`` -> mg/mL with ``factor`` (mg/mL per AU, 1 cm)."""
    if path_mm <= 0:
        raise ValueError("path length must be positive")
    return np.asarray(a_mau, dtype=float) / 1000.0 / (path_mm / 10.0) * factor


def mean_in_windows(trace: UVTrace, windows) -> tuple[float | None, int]:
    """Mean absorbance (mAU) of the points inside any of the volume windows."""
    volume = np.asarray(trace.volume, float)
    inside = np.zeros(len(volume), dtype=bool)
    for low, high in windows:
        inside |= (volume >= min(low, high)) & (volume <= max(low, high))
    if not np.any(inside):
        return None, 0
    return float(np.mean(trace.absorbance[inside])), int(np.count_nonzero(inside))


@dataclass
class ConcentrationResult:
    tag: str
    frame_range: tuple[int, int]
    volume_range: tuple[float, float]
    n_frames: int                 # good SAXS frames in the range
    n_uv: int                     # frames of the range that fall on the UV data
    uv_mau: float                 # UV at the frames' volumes, averaged, baseline subtracted
    uv_max_mau: float             # highest raw absorbance in the window
    c_uv: float                   # mg/mL, from the UV at the frames' volumes
    c_saxs: float | None          # mg/mL in the SAXS capillary (scaled SAXS profile)

    def micromolar(self, mw: float, which: str = "c_uv") -> float | None:
        value = getattr(self, which)
        return None if value is None or not mw else value / mw * 1e6


@dataclass
class MassBalance:
    window: tuple[float, float]   # mL
    mass_mg: float                # from UV over the window
    saxs_integral: float          # ∫ excess dV over the window
    scale: float                  # mg/mL per unit of excess integral

    def concentration(self, excess) -> np.ndarray:
        return self.scale * np.asarray(excess, dtype=float)


def mass_balance(trace: UVTrace, uv_baseline_mau: float, factor: float, path_mm: float,
                 frames, excess, period: float, delay: float, flow: float, window) -> MassBalance:
    """Scale the SAXS excess profile so that its integral over ``window`` (mL)
    is the mass the UV profile gives there."""
    low, high = min(window), max(window)
    volume = np.asarray(trace.volume, float)
    keep = (volume >= low) & (volume <= high)
    if np.count_nonzero(keep) < 2:
        raise ValueError(f"fewer than 2 UV points in {low:.3g}–{high:.3g} mL")
    c_uv = absorbance_to_mg_ml(trace.absorbance[keep] - uv_baseline_mau, path_mm, factor)
    mass = float(_trapz(c_uv, volume[keep]))
    v_saxs = frames_to_volume(frames, period, delay, flow)
    inside = (v_saxs >= low) & (v_saxs <= high)
    if np.count_nonzero(inside) < 2:
        raise ValueError(f"fewer than 2 SAXS frames in {low:.3g}–{high:.3g} mL (align first?)")
    order = np.argsort(v_saxs[inside])
    integral = float(_trapz(np.asarray(excess, float)[inside][order], v_saxs[inside][order]))
    if integral <= 0 or mass <= 0:
        raise ValueError("no positive SAXS excess or UV mass in the window")
    return MassBalance((low, high), mass, integral, mass / integral)


def estimate(trace: UVTrace, factor: float, path_mm: float, frames, ranges, period: float, delay: float,
             flow: float, uv_baseline_mau: float = 0.0, excess=None, balance: MassBalance | None = None
             ) -> list[ConcentrationResult]:
    """Concentration of each (tag, first, last) frame range; see the module notes.

    ``factor`` is in mg/mL per AU (1 cm).  ``frames`` are the good SAXS frames;
    ``excess`` (one value per good frame) and ``balance`` give the capillary
    estimate; without them ``c_saxs`` is None.
    """
    frames = np.asarray(frames, dtype=int)
    volume = np.asarray(trace.volume, float)
    order = np.argsort(volume)
    v_sorted, a_sorted = volume[order], np.asarray(trace.absorbance, float)[order]
    results = []
    for tag, first, last in ranges:
        first, last = sorted((int(first), int(last)))
        numbers = np.arange(first, last + 1)
        v_frames = frames_to_volume(numbers, period, delay, flow)
        on_uv = (v_frames >= v_sorted[0]) & (v_frames <= v_sorted[-1])
        if not np.any(on_uv):
            raise ValueError(f"frames {first}–{last} map to {v_frames.min():.3g}–{v_frames.max():.3g} mL, outside "
                             f"the UV data ({v_sorted[0]:.3g}–{v_sorted[-1]:.3g} mL); align first?")
        at_frames = np.interp(v_frames[on_uv], v_sorted, a_sorted)
        v1, v2 = float(v_frames[0]), float(v_frames[-1])
        window = (volume >= min(v1, v2)) & (volume <= max(v1, v2))
        top = float(max(at_frames.max(), trace.absorbance[window].max() if np.any(window) else -np.inf))
        uv = float(np.mean(at_frames)) - uv_baseline_mau
        in_range = (frames >= first) & (frames <= last)
        c_saxs = None
        if balance is not None and excess is not None and np.any(in_range):
            c_saxs = float(np.mean(balance.concentration(np.asarray(excess, float)[in_range])))
        results.append(ConcentrationResult(tag, (first, last), (v1, v2), int(np.count_nonzero(in_range)),
                                           int(np.count_nonzero(on_uv)), uv, top,
                                           float(absorbance_to_mg_ml(uv, path_mm, factor)), c_saxs))
    return results


def write_concentrations(path: str, results: list[ConcentrationResult], header: list[str], mw: float = 0.0) -> str:
    """CSV of the results, with ``# `` header lines."""
    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        for line in header:
            handle.write(f"# {line}\n")
        handle.write("tag,first_frame,last_frame,V1_mL,V2_mL,good_frames,UV_points,UV_mAU,UV_max_mAU,"
                     "c_UV_mg_per_mL,c_SAXS_profile_mg_per_mL,c_UV_uM,c_SAXS_profile_uM\n")
        for r in results:
            um_uv, um_saxs = r.micromolar(mw, "c_uv"), r.micromolar(mw, "c_saxs")
            fields = [r.tag, r.frame_range[0], r.frame_range[1], f"{r.volume_range[0]:.4f}",
                      f"{r.volume_range[1]:.4f}", r.n_frames, r.n_uv, f"{r.uv_mau:.3f}", f"{r.uv_max_mau:.3f}",
                      f"{r.c_uv:.5g}", "" if r.c_saxs is None else f"{r.c_saxs:.5g}",
                      "" if um_uv is None else f"{um_uv:.4g}", "" if um_saxs is None else f"{um_saxs:.4g}"]
            handle.write(",".join(str(f) for f in fields) + "\n")
    return path
