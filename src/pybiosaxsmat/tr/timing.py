"""Reaction times of a stopped-flow TR-SAXS series (bioSAXSmat2's
``calculateSFAtimes`` / ``mapTRtime`` / ``mapTRtime1``).

Two clocks run together, both in ms from the detector trigger (t = 0):

* **Detector** -- shot k (1 … N) is exposed from ``(k-1)·period`` to
  ``(k-1)·period + exposure``.
* **Stopped flow** -- the mixed sample needs the *dead time*
  ``dead volume / flow rate`` (µL ÷ mL/s = ms) to travel from the mixer to the
  X-ray beam.  The extra delay, the dead time and the injection duration give
  three regimes of the sample's age in the beam (bioSAXSmat2's ``mapTRtime1``)::

      t <  |delay| + dead                      previous injection: age = -50
      t <  |delay| + dead + duration           flowing: always   age = dead
      after                                    stopped: age = dead + t - (|delay| + dead + duration)

  The injection duration is counted from the arrival of the mixed sample in
  the beam, as in the MATLAB code.

Reaction time of a shot -- bioSAXSmat2's ``mapTRtime``: the mean of the ages
at the start and at the end of its exposure.  Before the new mixed sample
arrives, the beam sees the previous injection, given the age -50 ms, so

* **-50 ms**: the exposure sees only the previous injection ("previous");
* **a negative value above -50**: the exposure starts on the previous
  injection and ends on the new one ("partial").  Such a shot is a mixture and
  of no use; the negative value is the warning (the user's reason for this
  method, 2026-12-06).  The timing should be changed so that no shot is partial;
* otherwise the new injection, flowing (age = dead time) or stopped (aging).

(For a few days the tab used the mean age over the whole exposure instead;
the user chose the MATLAB method on 2026-12-06.)
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

#: bioSAXSmat2's age for "the mixed sample has not reached the beam yet".
MATLAB_PRE_MIX = -50.0
PHASES = 4
SYRINGES = 4


@dataclass
class DetectorTiming:
    exposure_ms: float = 10.0
    period_ms: float = 50.0
    n_shots: int = 20

    def windows(self) -> tuple[np.ndarray, np.ndarray]:
        start = np.arange(self.n_shots, dtype=float) * self.period_ms
        return start, start + self.exposure_ms


@dataclass
class FlowTiming:
    dead_volume_ul: float = 18.0
    flow_ml_s: float = 8.0           # defaults (user, 2026-12-05): 8 mL/s, 15 ms, delay 150 ms
    duration_ms: float = 15.0
    delay_ms: float = 150.0

    @property
    def dead_ms(self) -> float:
        """Mixer → beam: µL / (mL/s) = ms; NaN without flow."""
        return self.dead_volume_ul / self.flow_ml_s if self.flow_ml_s > 0 else math.nan

    @property
    def arrival_ms(self) -> float:
        """Detector time when the mixed sample reaches the beam."""
        return abs(self.delay_ms) + self.dead_ms

    @property
    def stop_ms(self) -> float:
        """Detector time when the flow stops (start of the aging)."""
        return self.arrival_ms + self.duration_ms


def age(t, flow: FlowTiming, pre_mix: float = MATLAB_PRE_MIX):
    """Age (ms) of the sample in the beam at detector time(s) ``t``;
    ``pre_mix`` (-50) while the beam still sees the previous injection."""
    t = np.asarray(t, dtype=float)
    dead = flow.dead_ms
    result = np.where(t < flow.arrival_ms, pre_mix,
                      np.where(t < flow.stop_ms, dead, dead + t - flow.stop_ms))
    return float(result) if result.ndim == 0 else result


def regime(t: float, flow: FlowTiming) -> str:
    if t < flow.arrival_ms:
        return "previous"
    return "flowing" if t < flow.stop_ms else "stopped"


@dataclass
class ShotTimes:
    shot: np.ndarray           # 1 … N
    start: np.ndarray          # exposure start, detector clock (ms)
    end: np.ndarray
    time: np.ndarray           # bioSAXSmat2: mean of the start and end ages (ms); -50 = previous only
    state: list[str] = field(default_factory=list)   # previous / partial / flowing / stop / stopped

    def __len__(self) -> int:
        return len(self.shot)

    def first(self, n: int = 10) -> str:
        """``"[-22.75, 4.50, …]"`` like bioSAXSmat2's "first time points" field."""
        return "[" + ", ".join("nan" if math.isnan(v) else f"{v:.2f}" for v in self.time[:n]) + "]"

    @property
    def partial(self) -> list[int]:
        """Shots whose exposure covers both the previous and the new injection."""
        return [int(k) for k, state in zip(self.shot, self.state) if state == "partial"]


def shot_times(detector: DetectorTiming, flow: FlowTiming) -> ShotTimes:
    start, end = detector.windows()
    times, states = [], []
    for t0, t1 in zip(start, end):
        times.append(0.5 * (age(t0, flow) + age(t1, flow)))      # bioSAXSmat2 mapTRtime
        r0, r1 = regime(t0, flow), regime(t1, flow)
        states.append(r0 if r0 == r1 else ("partial" if r0 == "previous" else "stop"))
    return ShotTimes(np.arange(1, detector.n_shots + 1), start, end, np.array(times, dtype=float), states)


def scheme(detector: DetectorTiming, flow: FlowTiming, n_points: int = 2001,
           span_ms: float | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(t, age, exposing) for the Data Collection Scheme plot.  The span
    covers every shot (and the stop), unless ``span_ms`` is given."""
    if span_ms is None:
        span_ms = max(detector.n_shots * detector.period_ms, flow.stop_ms + 2 * detector.period_ms
                      if math.isfinite(flow.stop_ms) else 0.0, detector.period_ms)
    t = np.linspace(0.0, span_ms, n_points)
    exposing = np.zeros_like(t, dtype=bool)
    if detector.period_ms > 0:
        shot = np.floor(t / detector.period_ms)
        exposing = (t - shot * detector.period_ms <= detector.exposure_ms) & (shot < detector.n_shots)
    return t, age(t, flow), exposing


# -- the stopped-flow program table ---------------------------------------------------------

@dataclass
class StoppedFlowProgram:
    """The stopped-flow table of bioSAXSmat2: per phase a time (ms), the
    volume pushed by each syringe (µL) and the synchro flag; the samples in
    the syringes are labels only."""
    # defaults (user, 2026-12-05): Phase1 1000 ms, Phase2 150 ms, Phase3 15 ms with
    # 60 µL from syringes 3 and 4 (8 mL/s); syringes 1 and 2 idle
    times_ms: list[float] = field(default_factory=lambda: [1000.0, 150.0, 15.0, 0.0])
    volumes_ul: list[list[float]] = field(default_factory=lambda: [[0.0, 0.0, 0.0, 0.0],
                                                                   [0.0, 0.0, 0.0, 0.0],
                                                                   [0.0, 0.0, 60.0, 0.0],
                                                                   [0.0, 0.0, 60.0, 0.0]])
    samples: list[str] = field(default_factory=lambda: ["", "", "", ""])
    synchro: list[bool] = field(default_factory=lambda: [True, False, False, False])

    def total_ul(self, phase: int) -> float:
        return float(sum(row[phase] for row in self.volumes_ul))

    def speed(self, phase: int) -> float:
        """Total flow (mL/s) of a phase: sum of the syringe volumes / time (µL/ms);
        0 when the phase is empty (bioSAXSmat2's *Check Flow Speed*)."""
        total, time = self.total_ul(phase), self.times_ms[phase]
        return total / time if total > 0 and time > 0 else 0.0

    def speeds(self) -> list[float]:
        return [self.speed(p) for p in range(PHASES)]

    def as_text(self) -> list[str]:
        """The table as text lines (results file header)."""
        width = 12
        lines = ["Stopped-flow program".ljust(18) + "".join(f"Phase{p + 1}".rjust(width) for p in range(PHASES))]
        lines.append("Time (ms)".ljust(18) + "".join(f"{v:{width}.2f}" for v in self.times_ms))
        for s, row in enumerate(self.volumes_ul):
            label = f"Syr{s + 1} (uL)" + (f" {self.samples[s]}" if self.samples[s] else "")
            lines.append(label[:17].ljust(18) + "".join(f"{v:{width}.2f}" for v in row))
        lines.append("Synchro".ljust(18) + "".join(("on" if v else "off").rjust(width) for v in self.synchro))
        lines.append("Speed (mL/s)".ljust(18) + "".join(f"{v:{width}.3f}" for v in self.speeds()))
        return lines

    def to_dict(self) -> dict:
        return {"times_ms": list(self.times_ms), "volumes_ul": [list(r) for r in self.volumes_ul],
                "samples": list(self.samples), "synchro": list(self.synchro)}

    @classmethod
    def from_dict(cls, data: dict) -> "StoppedFlowProgram":
        program = cls()
        program.times_ms = [float(v) for v in data.get("times_ms", program.times_ms)][:PHASES]
        volumes = data.get("volumes_ul", program.volumes_ul)
        program.volumes_ul = [[float(v) for v in row][:PHASES] for row in volumes][:SYRINGES]
        program.samples = [str(v) for v in data.get("samples", program.samples)][:SYRINGES]
        program.synchro = [bool(v) for v in data.get("synchro", program.synchro)][:PHASES]
        return program
