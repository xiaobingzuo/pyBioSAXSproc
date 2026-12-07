"""Synthetic stopped-flow TR-SAXS series for the TR tests.

Injections SERIALS (serial1; 34 is not measured), N_SHOTS shots each,
``Strial_<serial1>_<shot>.dat``.  Shot k = buffer + sphere of radius R(k)
(a compaction from R_START to R_END), with noise.  The curve of injection
BUBBLE_SERIAL at shot BUBBLE_SHOT is scaled by BUBBLE_SCALE (an air bubble),
and MISSING (serial1, shot) is not written.  ``bkg.dat`` is the buffer, and
another sample in the folder must be ignored.
"""

import os

import numpy as np

Q = np.concatenate([np.arange(0.006, 0.1, 0.0005), np.arange(0.1, 0.5, 0.002)])
SAMPLE = "trial"                   # the files carry the detector letter: Strial_...
FILE_NAME = "Strial"
SERIALS = [31, 32, 33, 35, 36, 37]
SEQUENCE = "31:33, 35:37"
N_SHOTS = 12
R_START, R_END = 32.0, 22.0
BUBBLE_SERIAL, BUBBLE_SHOT, BUBBLE_SCALE = 33, 5, 0.6
MISSING = (36, 9)
REL_NOISE = 0.004


def buffer_curve(q):
    return 0.05 + 0.002 / np.sqrt(q) + 0.01 * q ** 2


def sphere(q, radius):
    x = q * radius
    return (3 * (np.sin(x) - x * np.cos(x)) / x ** 3) ** 2


def radius(shot):
    return R_END + (R_START - R_END) * np.exp(-(shot - 1) / 3.0)


def rg_true(shot):
    return np.sqrt(3.0 / 5.0) * radius(shot)


def protein(q, shot):
    return 0.4 * sphere(q, radius(shot))


def _write(path, q, intensity, error):
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("# synthetic TR-SAXS\n# q I err\n")
        for row in zip(q, intensity, error):
            handle.write("%.6e %.6e %.6e\n" % row)


def make_tr(root, seed=5):
    """Write the shots to root/SAXS/Averaged and the buffer to root/bkg.dat;
    returns (folder, background path)."""
    rng = np.random.default_rng(seed)
    folder = os.path.join(root, "SAXS", "Averaged")
    os.makedirs(folder, exist_ok=True)
    for serial1 in SERIALS:
        for shot in range(1, N_SHOTS + 1):
            if (serial1, shot) == MISSING:
                continue
            truth = buffer_curve(Q) + protein(Q, shot)
            error = REL_NOISE * truth
            intensity = truth + rng.normal(0.0, 1.0, len(Q)) * error
            if (serial1, shot) == (BUBBLE_SERIAL, BUBBLE_SHOT):
                intensity = intensity * BUBBLE_SCALE
            _write(os.path.join(folder, f"{FILE_NAME}_{serial1:05d}_{shot:05d}.dat"), Q, intensity, error)
    for shot in (1, 2):
        _write(os.path.join(folder, f"Sother_00040_{shot:05d}.dat"), Q, buffer_curve(Q), 0.01 * buffer_curve(Q))
    bkg = os.path.join(root, "bkg.dat")
    _write(bkg, Q, buffer_curve(Q), 0.002 * buffer_curve(Q))
    return folder, bkg
