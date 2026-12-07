"""Synthetic SEC-SAXS series for the SEC tests.

Frame k = (buffer + c(k) * protein) * drift(k), with c(k) a Gaussian elution
peak at PEAK_FRAME and drift(k) = 1 + DSC * (k - J0) a slow scaling of the
baseline.  Frame OUTLIER_FRAME is not normalised (x 100, area far above the
cut-off) and MISSING_FRAME is not written.  A UV file in ÄKTA's .asc layout
has its 280 nm peak at UV_PEAK_ML.
"""

import datetime
import os

import numpy as np

Q = np.concatenate([np.arange(0.0035, 0.1, 0.00025), np.arange(0.1, 0.9, 0.001)])
N_FRAMES = 300
PEAK_FRAME = 150
PEAK_WIDTH = 12.0
DSC = 2e-4
J0 = 45                    # floor(mean(zone 1)) for ZONE1 below
ZONE1 = (20, 70)
ZONE2 = (230, 280)
OUTLIER_FRAME = 37
MISSING_FRAME = 201
TEMPLATE = "Sprot_00012"
SERIAL1 = 12
PERIOD = 1.5               # s per frame, written into the headers
UV_PEAK_ML = 2.0


def buffer_curve(q):
    return 0.03 + 0.002 / np.sqrt(q) + 0.01 * q ** 2


def protein(q, radius=25.0):
    x = q * radius
    return 0.5 * (3 * (np.sin(x) - x * np.cos(x)) / x ** 3) ** 2


def concentration(k):
    return np.exp(-0.5 * ((k - PEAK_FRAME) / PEAK_WIDTH) ** 2)


def drift(k):
    return 1.0 + DSC * (k - J0)


def truth(k):
    return (buffer_curve(Q) + concentration(k) * protein(Q)) * drift(k)


def make_sec(root, seed=3, noise=True):
    """Write the frames to root/SAXS/Averaged; returns that folder."""
    rng = np.random.default_rng(seed)
    folder = os.path.join(root, "SAXS", "Averaged")
    os.makedirs(folder, exist_ok=True)
    start = datetime.datetime(2026, 9, 23, 17, 33, 5)
    for k in range(1, N_FRAMES + 1):
        if k == MISSING_FRAME:
            continue
        intensity = truth(k)
        error = 0.002 * intensity
        if noise:
            intensity = intensity + rng.normal(0, error)
        if k == OUTLIER_FRAME:
            intensity = intensity * 100
        stamp = start + datetime.timedelta(seconds=int(round((k - 1) * PERIOD)))
        with open(os.path.join(folder, f"{TEMPLATE}_{k:05d}.dat"), "w") as handle:
            handle.write(f"% Filename : {TEMPLATE}_{k:05d}.h5\n")
            handle.write(f"% Date & Time : {stamp:%d-%b-%Y %H:%M:%S}\n% \n% q(A^-1)   I(q)    sqrt(I(q))\n")
            for row in zip(Q, intensity, error):
                handle.write("\t".join(f"{v:.8e}" for v in row) + "\n")
    # Distractors: another serial1, an averaged file, a bsub file.
    with open(os.path.join(folder, "Sother_00013_00001.dat"), "w") as handle:
        handle.write("0.01 1 0.1\n0.02 1 0.1\n0.03 1 0.1\n")
    with open(os.path.join(folder, f"{TEMPLATE}.avg"), "w") as handle:
        handle.write("0.01 1 0.1\n")
    return folder


def make_uv(path, peak_ml=UV_PEAK_ML):
    """Two channels (260 / 280 nm) of different lengths, blanks at the end."""
    v260 = np.round(np.arange(0, 4.0, 0.005), 3)
    v280 = v260[:-10]
    a260 = 100 * np.exp(-0.5 * ((v260 - peak_ml) / 0.1) ** 2) + 900 * np.exp(-0.5 * ((v260 - 0.3) / 0.02) ** 2)
    a280 = 50 * np.exp(-0.5 * ((v280 - peak_ml) / 0.1) ** 2)
    with open(path, "w") as handle:
        handle.write("10\t\t10\t\n")
        handle.write("Superdex 200 Increase 5 150 run001:10_UV1_260nm\t\tSuperdex 200 Increase 5 150 run001:10_UV2_280nm\t\n")
        handle.write("ml\t mAU\tml\t mAU\n")
        for i, v in enumerate(v260):
            right = f"{v280[i]:8.3f}\t{a280[i]:12.6f}" if i < len(v280) else "         \t            "
            handle.write(f"{v:8.3f}\t{a260[i]:12.6f}\t{right}\n")
        handle.write("         \t            \t         \t            \n")
    return path
