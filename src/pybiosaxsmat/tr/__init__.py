"""TR-SAXS (stopped-flow time-resolved SAXS; bioSAXSmat2's TRSAXS tab):
reaction times of the shots, and averaging the injections shot by shot after
removing outliers, background subtraction and Rg / I(0) vs time.

Everything importable from here is Qt-free; the tab is
:mod:`pybiosaxsmat.tr.panel`.
"""

from .process import (ShotResult, TRFiles, TRRun, TRSettings, available, find_tr_files, read_results,
                      run_tr, scan_folder)
from .timing import (MATLAB_PRE_MIX, DetectorTiming, FlowTiming, ShotTimes, StoppedFlowProgram, age, scheme,
                     shot_times)

__all__ = [
    "DetectorTiming", "FlowTiming", "MATLAB_PRE_MIX", "ShotResult", "ShotTimes", "StoppedFlowProgram",
    "TRFiles", "TRRun", "TRSettings", "age", "available", "find_tr_files", "read_results", "run_tr",
    "scan_folder", "scheme", "shot_times",
]
