"""pyBioSAXSmat -- 1-D BioSAXS data processing.

Averaging repeated shots and SAXS/WAXS merging, background subtraction, and
batch processing of buffer/sample series with outlier rejection, Guinier and
P(r) analysis (ATSAS) and a Word report.  SEC-SAXS and TR-SAXS are planned.

Started on 2026-12-04 as an independent copy of three tabs of pySAXSproc
(1D Process, Background Subtraction, 1D Batch Process).  See README.md and
PROGRESS.md.

Importing this package does not import Qt: :mod:`pybiosaxsmat.oned` and
:mod:`pybiosaxsmat.batch` (except their ``*panel`` modules) are usable
headlessly.  The GUI lives in :mod:`pybiosaxsmat.app`.
"""

__version__ = "0.1.0.dev0"

__all__ = ["__version__"]
