# pyBioSAXSmat — Progress & Roadmap

## Status (2026-12-04): split from pySAXSproc; five tabs working (SEC-SAXS, TR-SAXS added)

pyBioSAXSmat was created on 2026-12-04 from pySAXSproc's *1D Process*, *Background
Subtraction* and *1D Batch Process* tabs, copied with their tests. The functions
are exactly those of pySAXSproc on that date. 85 tests pass.

### Differences from pySAXSproc (made at the split)

- Package `pysaxsproc` → `pybiosaxsmat`; settings file `pyBioSAXSmat.ini`; tests use
  the environment variable `PYBIOSAXSMAT_SETTINGS` (not `PYSAXSPROC_SETTINGS`).
- `model/session.py` is cut down to the home folder (`home_directory`,
  `start_directory()`), the only part the 1-D tabs use. pySAXSproc's session also
  holds the image, geometry, mask and conversion settings.
- `conversion/metadata.py` moved to `oned/metadata.py` (only `.meta` parsing is used
  here); `oned/panel.py` imports it from there.
- `viewer/` keeps only `qtcompat.py` and `typed_spin.py`.
- The home folder is set with **File › Set home folder…**. In pySAXSproc it was set by
  the Image Viewer's Open folder.
- New tests: `test_modules.py` (every module parses and imports; no imports from
  pySAXSproc or pySAXSImageProc) and `test_gui.py` `TestMainWindow` (tabs, home
  folder). The other tests are pySAXSproc's: `test_oned.py`, `test_subtract.py`,
  `test_batch.py`, and the 1D/Subtract/Batch classes of `test_gui.py`.

### Verified

- All tests, including the offscreen GUI tests and a real ATSAS 4.1.2 run
  (C:\ATSAS\ATSAS-4.1.2\bin).
- Before the split, in pySAXSproc: batch processing of real 12-ID-B data
  (W:/S12IDB/2026_Data/2026_2/Zuo_July8_Bio, serials 24:26,28:32, 45 shots each),
  with `.doc` report append via Word.

### Not yet verified

- 1D Process (Log-based averaging/merging) on a real Log file and real SAXS/WAXS pairs.
- Background Subtraction on real data by a user.
- SEC-SAXS tab by the user (checked by me on serial 95, see Phase 7).

## Phase 7 — SEC-SAXS tab (bioSAXSmat2 SEC) — **done; checked on real data by me, not yet by the user**

User's scope (2026-12-04): a SEC-SAXS run has hundreds of frames with one serial1.
Read the 1-D SAXS data and plot the integrated intensity against serial2
(IqArea_vs_N) to find the buffer and sample regions. Average the frames of the
buffer ranges and the sample ranges. Correct a baseline drift when there is one.
Overlay IqArea_vs_N on the SEC UV elution profile. Reload a saved IqArea_vs_N file
and reprocess it. Reference: `../bioSAXSmat2.txt` (text of the binary
`bioSAXSmat2.mlapp`) and `../bioSAXSmat_SEC-SAXS.png` (screenshot of the MATLAB tab).
Example data: W:/S12IDB/2026_Data/2026_3/Zuo_Sep22_2026, serial 95, with MATLAB
results in `Processed/SEC`.

Read: bioSAXSmat2 `secIqAreaVsN`, `avgSECsaxsScans`, `plotSAXSSeries`,
`linearBaselineFit`, `DoBaselineCorrectionButtonPushed`, `RunSAXSIntegration…`,
`Averaging…`, `LoadSAXSIntegrationButtonPushed`, `LoadFPLCElutionFile…`,
`LoadMultiFPLCElutionFiles…`, `LoadSAXS_vs_SerFile…`, `AlignUVSAXSatPeak…`,
`Save/LoadSECSAXSMetaResults…`, the x/y limit callbacks; `../bioSAXSproc/curveArea.m`,
`secIqvsN.m`, `avgSECsaxs2.m`, `SEC_SAXS_process.m`. `findQrange.p` and `readData.p`
are p-coded.

Implemented: `sec/series.py`, `sec/uv.py` (Qt-free) and `sec/panel.py` (see README).
Checked against MATLAB's files for serial 95 (data copied to %TEMP%; nothing written
to W:):
- the integrals agree to 2e-7 relative, i.e. MATLAB's 7 printed digits;
- the 150–250 buffer average agrees to 5e-7 in I (MATLAB's `%.6E`).

findQrange's convention was worked out from those numbers: first q ≥ q_low to the
last q < q_high. Of the variants tried, only that one matched exactly; the others
were off by 0.07–0.5 %.

Also checked on serial 95:
- frame period from the header time stamps: 1.498 s/frame;
- UV1 260 nm peak at 1.978 mL;
- SAXS peak at frame 348;
- the buffer zones 150–250 / 550–650 give a drift of only +0.05 % over the run.

Departures (by choice, documented in the code and README):
- Baseline zones, ranges and frames are looked up by frame number. MATLAB indexed
  the area array by position (`areas(numLow3:numHigh3)`), which shifts as soon as a
  frame is missing or rejected.
- A negative dSc is corrected. MATLAB set dSc = 0 when negative. Here every factor
  1 + dSc·(k − J0) must stay positive, otherwise the fit is refused.
- Align at peak searches each maximum within the part of its plot on screen (MATLAB
  took the global maxima), so an injection spike can be skipped.
- The frame period can be read from the frames' `Date & Time` headers (new).
- Ranges are set by dragging across the plot (MATLAB had typed fields only). There is
  any number of rows, instead of 2 buffer + 2 data rows.
- The settings are saved as JSON, not `.mat`; MATLAB's `secSAXS_metaInfo.mat` is not
  read (none was available to test).
- The IqArea_vs_N header gains `# q range (A^-1):` and `# Area cut-off:` lines.
  MATLAB's loader searches for 'data folder', 'result folder', 'data file',
  'missing' and 'outlier'; none of those occur in the new lines, so MATLAB still
  reads the file.
- The `.avg` header gains the number of frames averaged and the list of frames left
  out.

Not done (not asked): buffer subtraction inside the tab (use Background
Subtraction); Guinier / Rg across the peak; MATLAB's per-curve style strings
(`'-or'`; colours are fixed here); interactive figure editor (the matplotlib toolbar
has zoom, axes settings and save).

### Phase 7b — UV wavelength and sample concentration — **done; user check pending**

User's scope (2026-12-04): choose the 260 nm or the 280 nm UV profile (260 nm for
RNA / DNA). After aligning the IqArea_vs_N and UV profiles, estimate the
concentration of a frame range (sample). The OD → mg/mL factors for RNA and DNA are
known; for proteins the factor depends on the sequence.

MATLAB had `MWEditField` / `ExtCoeffEditField` (MW 14320, Ext. coeff. 5000 in the
screenshot) but no code used them, so there was nothing to port.

Implemented: `sec/concentration.py` (Qt-free) and the *Sample concentration* box (see
README).
- The UV curve shown and used follows *UV wavelength*. Choosing a molecule switches
  to 260 nm (RNA, ssDNA, dsDNA) or 280 nm (protein).
- Factors: RNA 40, ssDNA 33, dsDNA 50 µg/mL per A260 (1 cm). For protein the
  factor is MW/ε280. ε280 is computed from the sequence by Pace 1995, as ProtParam
  does, and checked on hen lysozyme: 37970 / 37470, MW 14313.14 Da, the ProtParam
  values. A custom factor can also be typed in.
- The UV cell path length is a field (default 2 mm). The user's detector cell is
  not known: **ask the user which cell they use**.

Two estimates for each range:
1. The mean UV over V(N1)..V(N2) after the alignment, minus the UV baseline (mean
   over the buffer ranges mapped to volume).
2. The excess SAXS integral scaled so that its integral over a peak window equals
   the mass the UV gives there. This is not affected by spreading between the UV
   cell and the capillary; it assumes one species.

The second was added because on serial 95 the SAXS peak is much broader than the
UV peak. For `_peak1` (frames 340–356, RNA, 260 nm, path 2 mm) the results are:
- c UV = 0.67 mg/mL;
- c SAXS-scaled = 0.41 mg/mL;
- but the 260 nm profile is saturated at about 3400 mAU (flat top), so both are
  underestimates. The tab warns above 2000 mAU (rule-of-thumb linear limit).

Output: table in the tab, Messages, `<template>_concentration.csv`. The ticked ranges
are now also shaded on the UV overlay.

### Phase 7c — coefficients, path choices, N-range estimate, background subtraction — **done; user check pending**

User's requests (2026-12-04):
- ÄKTAmicro, UV path probably 2 mm: offer path options, default 2 mm.
- Editable OD → mg/mL coefficients for 1 cm (RNA 40, ssDNA 33, dsDNA 50 µg/mL at
  260 nm; protein at 280 nm), written in the README.
- The SAXS peak is broader because the UV peak is smeared *in the SAXS capillary*
  (Phase 7b had said "on its way to the capillary"; wording corrected everywhere).
- A button that estimates the concentration of a frame range N1–N2 by mapping each
  frame onto the UV profile and averaging over the frames.
- A background-subtraction panel: first `*_bkg1` as background and first `*_peak1`
  as sample by default, changeable. The user wrote α = 0, β = 0; asked, the user
  chose **α = 1, β = 0** (α = 0 would subtract nothing). Save the result and plot
  it on the Averaged curves plot; the panel may go below that plot if the left side
  is too busy (it went there).

The ÄKTAmicro cell path could not be checked online: web search is not available
through the gateway, and DuckDuckGo returned a bot check. The 2 mm default is the
user's value.

Changes:
- `concentration.estimate` now interpolates the UV at every frame's V(N) and
  averages over the frames. It used to average the UV points between V(N1) and
  V(N2); the two agree closely, but the new one is what the user described.
  `n_uv` = frames that fall on the UV data.
- `NUCLEIC_COEFFICIENTS` (µg/mL), `PATH_PRESETS_MM` (2, 5, 10).
- Panel:
  - the coefficient is editable and filled in by the molecule (protein: MW/ε×1000,
    0 = not set until ε and MW are known; *Other* keeps the typed value);
  - path combo with *Other*;
  - Frames N fields with *From ranges table*; dragging a Sample row fills them;
  - one estimate per press, kept in a history table; the CSV holds every row of
    the session.
  - The ticked-rows button is gone.
- Background subtraction reuses `oned.subtract` (`subtract`, `bsub_path`,
  `write_bsub`), so the file format is that of the Background Subtraction tab.
  - Lists: this session's averages plus the results folder's `.avg`, refreshed
    after averaging, integration or reload, and when the results folder is edited.
    Browsed files stay in the list.
  - On Windows `<sample>_bsub.dat` is the same file as a MATLAB `<sample>_Bsub.dat`
    in that folder (replaced).

Serial 95, N = 343–352 (RNA, 260 nm, 2 mm):
- c = 0.674 mg/mL;
- capillary 0.422 mg/mL;
- the UV saturation warning fires (3408 mAU), so both are low.

Background subtraction (peak1 − bkg1) gives the expected flat low-q plateau.

### Phase 8 — TR-SAXS tab (bioSAXSmat2 TRSAXS) — **done on synthetic data; no real data yet; user check pending**

User's request (2026-12-04): implement TR-SAXS with two functions:
1. calculate the timing:
   - detector: exposure, period, number of shots;
   - stopped flow: dead time from the dead volume and flow rate, injection duration
     (Phase 2 time of the stopped-flow program) and delay;
2. process the data: M injections (same name, serial1 differs) × N shots (serial2
   1…N, each a reaction time); group by serial2, remove outliers (air bubbles),
   average.

References: `../bioSAXSmat2.txt` (`avgTRSAXS5`, `calDatRg5`, `calculateSFAtimes`,
`mapTRtime`, `mapTRtime1`, `CheckFlowSpeedButtonPushed`, field callbacks) and
`../bioSAXSmat_TR-SAXS.png`.

Files:
- `tr/timing.py`:
  - `DetectorTiming`, `FlowTiming` (`dead_ms` = µL / (mL/s), `arrival_ms`,
    `stop_ms`);
  - `age` (`mapTRtime1`), `shot_times` (mean age over each exposure, plus the
    MATLAB end-point mean and the regime), `scheme`;
  - `StoppedFlowProgram` (speeds = Σ volumes / time, text for the results file,
    dict).
- `tr/process.py`:
  - `scan_folder` / `find_tr_files`: serials read from the names; S prefix
    optional; missing files listed;
  - `process_shot`: `batch.outliers.find_outliers` → `oned.curves.average_curves`
    → `oned.subtract.subtract` → `batch.atsas.run_autorg`;
  - `run_tr` with progress, stop and per-shot callbacks;
  - `write_results` / `read_results` (ours and MATLAB's `_Rg_rst.txt`).
- `tr/panel.py`, the TR-SAXS tab:
  - left: Folders, TR data, Detector timing, Stopped flow (with the program table,
    *Check flow speed* and *Use phase*), Processing, Settings file, Messages;
  - right: Timing scheme plus shot table, Rg / I(0), I(q), Kratky, Shot check;
  - the ATSAS folder setting is shared with the batch tab.

Decisions and departures (also in the README):
- **Timing semantics kept from MATLAB.** The duration counts from the arrival of
  the mixed sample in the beam (flow stop = |delay| + dead + duration), and only
  the size of the delay is used.
  - The user wrote "delay time (phase 2 duration time)", which is probably a
    slip. The fields stay independent.
  - *Use phase* (default Phase2) copies a phase's speed and time into the flow
    rate and duration.
  - **To confirm with the user**: whether the duration should instead count from
    the start of the flow (stop = |delay| + duration).
- Reaction time = mean age over the exposure (replaced on 2026-12-06 by MATLAB's
  start/end mean; see the changelog).
  - It equals MATLAB's mean of the two ends inside one regime. The MATLAB value is
    shown next to it.
  - 2026-12-05, user correction: MATLAB's convention for negative times.
    - −50 ms = the exposure covers only the previous injection.
    - −50 < t < 0 = part previous, part new injection.
    - The NaN that had been used before arrival is gone; the previous
      injection counts as −50 in the exposure mean, which is now computed
      exactly, piece by piece.
    - States: previous / partial / flowing / stop / stopped.
- Errors: sqrt(Σσ²)/M (MATLAB had sqrt(Σ I²)/N, a bug).
- Outliers: the batch tab's two-pass robust test, applied per shot across
  injections; it needs ≥ 3 injections.
  - Injections rejected in more than 30 % of the shots are named in a message.
- No Word report (MATLAB's *Save TRSAXS Report*). Per-shot figures were added on
  2026-12-05 as PNG (see the changelog).
  The `_Rg_rst.txt` header holds the stopped-flow table, the timing and the
  settings.

Synthetic check (tests/tr_data.py):
- 6 injections × 12 shots; a sphere compacting from R 32 to 22 Å;
- one bubble curve (×0.6) and one missing file.
- The bubble is the only outlier found.
- Averages and subtraction match by-hand values.
- autorg Rg is within 5 % of the truth and decreases monotonically.

## Roadmap

1. **TR-SAXS on real data**: run a real stopped-flow series, confirm the timing
   convention (duration from arrival or from flow start) and the outlier settings.
2. SEC-SAXS follow-ups if the user asks: buffer subtraction and Rg / I(0) across the
   peak, reading MATLAB's `secSAXS_metaInfo.mat`.
3. Other bioSAXSmatV4 functions not yet ported (only if asked): manual Guinier fit and
   extrapolation, Kratky plot, zero-concentration merging, α/β fitting of buffer
   subtraction (`fitAlphaBeta_Callback`, `simultSAXSbacksubFit.m`), metadata save/load.

## Decisions carried over from pySAXSproc

- PyQt6; Qt-free processing modules with unit tests; GUI tests offscreen.
- `.mat` read-compatibility where MATLAB files are involved.
- Number fields typed only (no arrows, wheel or step keys) where the user asked.
- Out of scope (decided with the user, 2026-10-17): EPICS, DICVOL, space groups,
  GISAXSLee (GISAXS will be done in pySAXSImageProc instead).

## History inherited from pySAXSproc

The phase notes below are copied from pySAXSproc's PROGRESS.md (2026-12-04). They
record what was read in the MATLAB code, what was implemented and why.

### Phase 4 — 1D averaging and SAXS/WAXS merging (SAXSLee, SWAXSmerge) — **done, pending real-data run**

User's scope (2026-12-03): SAXSLee's basic 1-D functions (read the Log file, extract
S/W file names, choose curves to display in linear/log, remove outliers, average) and
SWAXSmerge's SAXS/WAXS merge. Default input `SAXS/Averaged`, `WAXS/Averaged`; averaged
output `Processed`; folders changeable.

Read: `SAXSLee.m` (menus, toolbar, controls), `SAXSLee_openspec.m` (Log parsing:
`#B` beamline, `#Z <file>` per shot), `SAXSLee_selectscan.m` (filter = all words),
`SAXSLee_scanplot.m` (12IDB/12IDC: `S…`→`SAXS/<averageDir>/S….dat` + `WAXS/…/W….dat`,
`P…`→`PE/`), `SAXSLee_loaddata.m` (2-column files get err = √|I|), `SAXSLee_plot.m`,
`SAXSLee_scanmerge_old.m` (the Σ button: S and W averaged separately, name = common
prefix cut at last space/underscore, `.avg` to `<path>/Processed`, metadata means in
the header), `SAXSLee_scanmerge.m`, `SAXSLee_mrgker.m` (mean I, err √Σσ²/N, first
curve's q), `SAXSLee_loadmeta.m` (`SAXS\Averaged\S`→`Log\L`, `.dat`→`.meta`),
`SAXSLee_saveresult.m`, `SAXSLee_getfolders.m`, `SAXSLee_dataControlmenu.m`
(Remove = the outlier tool); `CMS_SAXS/SWAXSmerge.m` in full (computeMerge,
buildMergedData, save/append log, single/batch/two-curve modes, default q range).
Not ported (outside the stated scope): SAXSLee's background/solvent subtraction,
absolute-scale tools, normalisation, Guinier/model fitting, peak finder, monitor.

Implemented: 1D tab — Open Log / Open data folder; measurement tree (shots under
`S<sample>_<serial1>`, dates, filter); per-shot colours with S and W sharing one;
plot styles, error bars, legend, SAXS/WAXS toggles; **click a curve to identify it**,
*Untick picked* removes it (SAXSLee's Remove); Average ticked shots (per measurement,
S and W separately, `.avg` in Processed with metadata means); Merge ticked
measurements (average of ticked shots → `SW….dat` + `SWAXS_merging.txt`; one shot →
named after the shot, as SWAXSmerge), Merge two curves, extra files, q1/q2 lines.

Departures (documented in code): curves on different q grids are interpolated onto
the first (SAXSLee assumed identical grids); averaging uses `nanmean`/`nansum` over
the interpolated range; `.avg` header column label says `I(q)_err` (SAXSLee wrote
`sqrt(I(q))` though the column is the propagated error); colours per shot, not per
sample (SWAXSmerge) — so repeats are distinguishable for outlier removal.

Known property (not a bug, also in SWAXSmerge): when WAXS is featureless in the
overlap, α and β are nearly degenerate — on the synthetic data with 2 % noise the fit
gave α = 3.54 instead of 2.5 while the merged curve stayed continuous. README tells
users to fix β in that case.

### Phase 5 — Background subtraction of averaged 1-D data — **done, pending real-data run**

User's scope (2026-12-03): I_sub = I_sample − α·I_bg − β (α ≈ 1, β ≈ 0); up to 12
sample/background sets; plot sample, background and subtracted; adjust α; with one
set, option to plot α·background; save `*_bsub.dat`, default in the sample's folder,
output folder selectable; header gives parent files, α and β.

Implemented: `oned/subtract.py` (`subtract`, `scaled_background`,
`background_on_sample_q`, `bsub_name`, `bsub_path`, `write_bsub`) and the Subtract tab
(`oned/subtract_panel.py`): 12-row table (Use, Sample, Background, α, β — typed-only
fields), Load samples / Background for all / per-row setters / Clear, fine α slider
0.8–1.2 for the selected row, copy α/β to all rows, plot toggles (sample, background,
subtracted, α·background enabled only with one row in use, error bars, legend),
click/right-click on curves, output folder, Messages panel as in the 1D tab.

Choices (not specified by the user): background interpolated onto the sample's q,
result limited to the shared q range (no extrapolation); σ_sub = √(σ_s² + (α σ_b)²)
with α, β exact; α·background drawn as α·I_bg + β so it is exactly what is subtracted;
an existing `_bsub.dat` is overwritten.

### Phase 6 — Batch SAXS processing (bioSAXSmatV4) — **done, pending real-data run**

User's scope (2026-12-04): given SAXS/WAXS 1-D folders and a serial1 sequence
(`1-5,8, 25-30, 12-15` = `1:5;8,25:30,12:15`, processed in that order): reject
outliers, average, subtract the latest background (name containing "buf"/"bkg";
α = 1, β = 0), Guinier (autorg) and P(r) (datgnom) for SAXS only; WAXS averaged and
subtracted. Folders default `SAXS/Averaged`, `WAXS/Averaged`, `Processed`,
changeable. ATSAS location settable (tested with C:\ATSAS\ATSAS-4.1.2\bin). Figures
(averaging with outliers, I(low q) vs serial2, subtraction, Guinier, PDDF) and the
results in a Word report, default `myReport.doc`, name changeable.

Read: `bioSAXSmatV4.m` `AvgbySerials_Callback` (file search `*_%05d_*.dat`, ≥3 shots,
`findCurveOutliers` on q1–q2 with qSeg segments, mean of good shots, err √Σσ²/N, `.avg`
header with outlier scan #, figures 1001/1002, buffer/sample by "buf"/"bkg" with
`newFn(1)=='S'`, bsub = samp − buf, autoRgMat, Word via ActiveX, Auto_Avg.log /
Auto_result.log), `bioSAXSdefault` (Q1 0.01, Q2 0.5, algorithm [1 1 1], nMAD 4,
alpha 0.05, critP 0.2, damage on, qSeg 2, report `myReport.doc`, result dir
`Processed`), `findCurveOutliers.m`, `y2distances.m`, `chebyDistances.m`,
`mtCrossCorrelation.m`, `autoRgMat.m`, `callAutoRg.m`, `callAutoGnom.m`, `calDatRg.m`,
`autoGNOM_Callback`. **Unreadable (p-coded):** `outlierIndex.p`, `detectDamage.p`,
`findFilesbySerNum.p`, `findQrange.p`, `readGNOM.p`, `readData.p`.

Implemented: `batch/` package and the Batch tab (see README). ATSAS 4.1.2 checked:
`autorg -f ssv` prints `Rg σ I0 σ first last quality aggregation file`; `datgnom
-r Rg -o out` writes a GNOM 5 `.out` (Real space Rg/I(0) with ±, "Real space range:
0 to Dmax", "Total Estimate: x (text)", fit rows of 5 columns, P(r) rows of 3).

Departures (by choice, documented):
- Outlier rule is ours (the MATLAB one is p-coded): default robust scale + shape χ²
  against the leave-one-out median; MATLAB-like metrics as an option. Since
  2026-12-04 both run in two passes (severe 6σ, then minor 4σ on the remaining shots,
  robust σ both times, pass 2 not iterated) -- see the changelog for why. Measured on
  simulated 10-shot series (README numbers). A first version on plain χ² against the
  all-shot median gave ~0.7 false rejections per clean series with 0.2 % beam jitter
  -- both the χ² tail and the even-N median bias contributed.
- Damage: linear trend of I(low q ≤ 0.03) vs serial2 with σ-significance classes 2/3/5
  and a 1 % minimum drift (MATLAB classes 1/3/5 from an unreadable function).
- 1–2 shots: averaged without outlier test (MATLAB skipped them).
- WAXS outliers default to the SAXS outlier shots; WAXS is subtracted too (MATLAB batch
  subtracted SAXS only).
- datgnom given `--first` = autorg's first point and `--last` = last point with
  q <= 0.35 Å⁻¹ (setting `pddf_q_max`, user request 2026-12-04); `_bsub.dat` drops points with no
  error estimate (masked bins) so ATSAS point numbers match the file.
- Figures are PNG composites; report built with python-docx, `.doc` via Word COM when
  available (else `.docx`); no table of contents (Word would prompt to update fields),
  a summary table instead.

### Changelog entries (pySAXSproc) for these tabs

- **2026-12-02 (evening)**: **Phase 3 implemented** — Mask tab, 2D → 1D tab, setup
- **2026-12-03 (later)**: 2D→1D tab: **Load mask… / No mask** in the Mask and sector
- **2026-12-03 (evening)**: **Show maps…** button (2D→1D Setup box), the user's
- **2026-12-03 (late night)**: 2D→1D tab number fields are typed-only (user request): `viewer/typed_spin.py` (`TypedDoubleSpinBox`, `TypedSpinBox`) — no arrow buttons, and the wheel and ↑/↓/PgUp/PgDn keys are passed on unhandled, so the wheel scrolls the panel instead of silently changing a value. Values commit on Enter or focus-out. Other tabs unchanged; reuse these classes there if the user wants the same. 176 tests pass.
- **2026-12-03 (error model)**: user chose an **I(q) error** choice in the 2D→1D tab: **SEM** (default; `circularavgnew2c` column 3, MATLAB's batch output) or **Poisson** (`integrate.intensity_error`). Poisson uses sqrt(Σ raw)/N -- raw, not raw − offset as the C code's column 4 does: on a photon-counting detector every count is a photon and a subtracted constant does not remove noise; a noiseless pedestal only exists on integrating detectors, where Poisson does not apply (first test draft modelled a pedestal and 'failed' by sqrt(90/50) -- the test, not the code, was wrong). Column 4 itself is unchanged in `Profile` (C comparison test). New `Profile.raw_sum`. Recorded in the .dat header ('# I(q) error model: ...') and setup file (`errorModel`, ignored by MATLAB; absent -> SEM). Not done (offered earlier, not chosen): zero-count floor, n−1 variance, gain-corrected Poisson. 196 tests pass.
- **2026-12-03 (display defaults)**, user report: Calibration / Mask / 2D→1D did not open on Max 5. Their canvases were seeded with DEFAULT_LIMITS (log 0–5) but every new image was drawn with `keep_limits=False`, i.e. auto-scaled. Now `keep_limits=True` always, as in the Viewer's Manual mode: open on log 0–5, user limits survive further images, Auto scale is one-off. 2D→1D gained a Display box (Scale, typed-only Min/Max, Auto scale), which it lacked. 204 tests pass.
- **2026-12-03 (Phase 4)**: 1D tab — SAXSLee averaging and SWAXSmerge merging (see the
- **2026-12-03 (1D plot fixes)**, user report + request. **Plot shrank with a long legend**: reproduced in the real tab (40 shots → 80 entries): with the legend counted by the "constrained" layout, matplotlib warns 'axes sizes collapsed to zero' and the axes jump between redraws (a bare-Figure repro did *not* show it -- the tab's window size matters). Fix: `legend.set_in_layout(False)` + draggable legend; one entry per shot (WAXS twin omitted, same colour), 1–3 columns, capped at 40 ('... and N more'). **Right-click removal**: `CurvePlot` replaced pick events with its own nearest-curve search (`nearest_line`: distance to line segments in screen pixels, 8 px; ties go to the curve drawn on top -- found by a test where an average lay exactly on identical shots and the shot underneath was removed). Right-click: shot curve (S or W) → untick the shot; average / merged / extra → off the plot (files kept). Left-click still identifies. Ignored in toolbar zoom/pan mode and on the legend. 228 tests pass.
- **2026-12-03 (1D: open any folder)**, user request: *Open data folder…* lists every 1-D file (.dat/.avg/.txt/.csv/.chi/.xy) of any folder -- e.g. Processed, to merge averaged S/W pairs. `logfile.files_in_folder`, `DataFolders.single_folder` (SAXS = WAXS = PE = the folder; names keep their extension, `DataFolders.extension = ""`; output root = parent, or grandparent for SAXS|WAXS|PE/Averaged). `strip_data_extension` removes only data extensions (sample names may contain dots -- a first draft used splitext and would have cut 'Ssample1.5_…'). A W file is listed on its own only if its S twin is absent; WAXS plot labels are now built from the shot name ('W'+stem[1:]) so picking finds the row in both modes. A folder with no data files but a SAXS/Averaged subfolder keeps the old measurement-root behaviour. 231 tests pass.
- **2026-12-03 (1D merge usability)**, user requests: (1) **zoom kept while setting q1/q2** -- q spins and *Show q1/q2* now only move/show the two axvlines (`CurvePlot.set_q_lines`, no redraw); in addition every redraw keeps a user zoom: `draw` compares the current limits with the last autoscaled view (`_auto_view`, computed with `relim(visible_only=True)` so hidden q lines never stretch the axes) and restores them; full view returns on a style change or via Home (the toolbar nav stack is reset with the full view as Home, then the zoom pushed on top). (2) **Fix β ticked by default** (β = 0) -- the degeneracy noted in Phase 4; tests whose synthetic data has β = 0.01 now untick it. (3) **Merge dialog**: Select all / Clear, dark-grey selection (`SELECTION_STYLE`, #505050 / white), and >2 selected → every S/W twin pair merged (`pair_saxs_waxs`), unpaired reported -- 'select all' would otherwise contradict 'exactly two'. 235 tests pass.
- **2026-12-03 (1D: merge shots individually)**, user request: *Merge ticked shots individually* -- each ticked shot's own S/W pair fitted and written as SW<shot>.dat (+ merge log), no averaging (SWAXSmerge's batch was per shot). Kept in `merged_shots[stem]`, drawn as kind "merged_shot" in the shot's colour (the averaged merge stays black -- many black curves would be indistinguishable); right-click removes it. Result box adds mean/spread of α across shots. The fit-build-write step is now one helper `_write_merge` shared with *Merge ticked measurements*. 237 tests pass.
- **2026-12-03 (1D Messages panel)**, user request: the result label became a **Messages** group box with a read-only, scrollable, copyable `QTextEdit` (min 6 lines), keeping a timestamped history per run and a Clear button. Result lines now carry a level -- `("ok"|"warn"|"error", text)` -- rendered by `_report` (orange #c86400 for skipped, red #c8281e for failed; text HTML-escaped). Previously the 1D tab coloured nothing. `merge_two_curves(report=False)` when called per pair so pair merges log once; its failures (no overlap, bad fit) are now reported too, not only in the status bar. 239 tests pass.
- **2026-12-03 (Phase 5: background subtraction)**, user request: new **Subtract** tab and Qt-free `oned/subtract.py`. I_sub = I_sample − α·I_bg − β for up to 12 pairs, each with its own α and β (typed fields, defaults 1 and 0); fine α slider (0.8–1.2) on the selected row with live redraw; plot sample / background (dashed) / subtracted (thick), and with exactly one pair α·background (dotted, includes β); save `<sample>_bsub.dat` beside the sample or in a chosen folder, header with full parent paths, α, β, error formula, date. Background interpolated onto the sample q over the overlap only. CurvePlot got kinds `sample`, `background`, `subtracted`, `scaled_bg`. New `tests/test_subtract.py` (7) and `TestSubtractTab` in `test_gui.py` (4). 250 tests pass.
- **2026-12-04 (Phase 6: batch processing)**, user request: new **Batch** tab and Qt-free `batch/` package replacing bioSAXSmatV4's "Avg by serials": serial1 sequences (`-`/`:` ranges, `,`/`;` separators, order kept), outlier rejection (robust scale + shape χ² vs leave-one-out median, or bioSAXSmat metrics), averaging, background = last "buf"/"bkg" serial, subtraction α = 1 (SAXS and WAXS), ATSAS autorg + datgnom for SAXS samples (bin folder setting, auto-detected, remembered), radiation-damage trend, PNG figures, Auto_Avg.log / Auto_result.log, `<report>_summary.csv`, Word report (`myReport.doc` via Word COM, else `.docx`). Runs in a QThread with progress and Stop; closing the window waits for it. QSettings created before the tabs so the Batch tab can use it. New deps: python-docx, pywin32 (Windows). Tests: `tests/test_batch.py` (23, incl. a real ATSAS run when found, skipped otherwise), `TestBatchTab` (5), synthetic series in `tests/batch_data.py`, fixture `testdata/gnom_example.out`. 278 tests pass.
- **2026-12-04 (P(r) q range)**, user request: P(r)/GNOM fit range is q_min = autorg's first Guinier point (`--first`, as before) to q_max = 0.35 Å⁻¹ by default (`--last` = last point with q <= q_max; `BatchSettings.pddf_q_max`, *P(r) q max* field in the Batch tab). Fewer than 10 points in the range -> P(r) skipped with an error. A stale `.out` is deleted before datgnom runs. Report shows the q range fitted. 279 tests pass.
- **2026-12-04 (two-pass outliers, live figures)**, user report: (1) figures did not update during the batch -- the view only showed the selected row and only row 0 was ever selected; (2) the χ² method missed minor outliers next to severe ones. Fixes: the averaging/damage figure is embedded in the tab and follows the latest serial (*Follow the latest serial while running*); subtraction + Guinier/GNOM/P(r) are in a detached `FigureWindow` that opens at the first sample, follows too, and stays closed if the user closes it (button *Figure window* reopens). Outliers: two passes, `OutlierParams.n_severe` (6) then `n_mad` (4) on the shots left, reference and spread recomputed; χ² tested on log scale; `OutlierResult.severe` / `.minor`, `DetectorResult.severe` / `.minor`; red/orange in the figure; separate lists in messages, `.avg` header, Auto_Avg.log, report; GUI fields *Threshold, severe* and *Threshold, minor*. Developed on real data (W:/S12IDB/2026_Data/2026_2/Zuo_July8_Bio, serials 24:26,28:32, 45 shots each, copied locally -- nothing written to W:). Findings there: error bars ~2-3x the shot-to-shot scatter (χ² ≈ 0.13-0.4); shot 45 is half-exposed in every serial; shots ~39-44 of samples drift (sample running out); buffers show small periodic scale dips (~every 4.4 shots). Tried and rejected: (a) binned shape deviation without error bars -- less sensitive than χ², missed shots 39-41; (b) std-based pass 2 -- masked by groups of moderate outliers; (c) iterating the robust pass 2 -- erodes good shots (stripped the periodic dips in buffers). Result per serial (severe | minor): 24: 45 | -; 25: 43 44 45 | 26 40; 26: 2 42-45 | 39 40; 28: 45 | 44; 29: 42 | 11 43 44 45; 30: 43 45 | 20 33 42; 31: 43 45 | 20 29 33 42 44; 32: 45 | -. The samples also show a real 6-8 % fall of I(low q) over 45 shots (buffers flat), reported as radiation-induced break-down. Guinier figure x ticks fixed. Tests: two-pass and figure-window tests added. 281 tests pass.
- **2026-12-04 (report appended, not overwritten)**, user request: an existing report is extended with each new run (page break + title with date/time). `.docx`: python-docx opens it and `build_document(run, document)` appends. `.doc`: the new part is built as a temp `.docx` and Word inserts it (`Range.InsertFile` at the end, after `InsertBreak(wdPageBreak)`), then saves -- format stays Word 97-2003. Never touches a file it cannot patch: `.docx` locked/unreadable -> `<name>_<YYYYmmdd_HHMMSS>.docx`; `.doc` open in Word (opens read-only in our Word instance -> refused) or no Word -> `<name>.docx` beside it (appended to on later fallbacks). `BatchRun.report_note` explains; shown in Messages (orange when it fell back). Checked by hand with the `.doc` held open in a second Word instance: original unchanged, run went to `held.docx`. Tests: `TestReportAppend` (docx append, read-only file -> time-stamped file, `.doc` append via Word, skipped without Word). 284 tests pass.
- **2026-12-04 (tab names)**, user request: Viewer → **Image Viewer**, 1D → **1D Process**, Subtract → **Background Subtraction**, Batch → **1D Batch Process** (Calibration, Mask, 2D → 1D unchanged). Only the visible labels changed (`app.py` `addTab`); the attribute names (`window.viewer`, `.oned`, `.subtract`, `.batch`) and module names stay, so tests and code are unaffected. README headings/references and module docstrings updated. Earlier changelog entries keep the old names.

## Changelog

- **2026-12-04** — Created from pySAXSproc (see "Differences" above). 85 tests pass.
- **2026-12-04 (Phase 7: SEC-SAXS)**, user request: new **SEC-SAXS** tab and Qt-free
  `sec/` package (see Phase 7 above). Tests: `tests/test_sec.py` (17) and
  `TestSecTab` in `test_gui.py` (6), with synthetic data in `tests/sec_data.py`.
  The synthetic data has a Gaussian elution peak, a 2e-4/frame baseline drift, a
  non-normalised frame, a missing frame and a two-channel `.asc` UV file.
  `TestMainWindow.test_tabs` expects the fourth tab.
  - The tab draws synchronously (`canvas.draw()`, not `draw_idle()`). Queued idle
    draws fired after a test window had been deleted ("wrapped C/C++ object …
    deleted"), and an exception inside a Qt slot can end a test run with no
    summary.
  - `read_iqarea` refuses files whose first column is not whole frame numbers. A UV
    `.asc` file used to load as frames.
  - README: SEC-SAXS user guide; fixed the stray "python ```" line in the conda
    instructions.

  108 tests pass.
- **2026-12-04 (Phase 7b: UV wavelength, concentration)**, user request: *UV
  wavelength* choice (260 / 280 nm / all) and the *Sample concentration* box (see
  Phase 7b).
  - `UVTrace.wavelength` is parsed from the channel name.
  - `numpy.trapezoid` is used when present, else `trapz` (numpy < 2).
  - Tests: `tests/test_concentration.py` (7: factors, lysozyme against ProtParam, a
    synthetic narrow-UV / broad-SAXS peak where the scaled estimate recovers the
    capillary concentration to 0.2 %, CSV), and 2 GUI tests (wavelength follows the
    molecule; estimate, protein from sequence, settings round trip).

  117 tests pass.
- **2026-12-04 (Phase 7c)**, user request: see Phase 7c.
  - Tests: `test_concentration` updated to the per-frame mapping.
  - GUI: `test_coefficients_and_path_choices`,
    `test_concentration_of_a_frame_range` (checked by hand against
    interpolate–subtract–convert), `test_background_subtraction_panel`
    (defaults, α/β, file from elsewhere, refresh keeps choices).

  119 tests pass.
- **2026-12-04 (Phase 8)**, user request: the TR-SAXS tab (see Phase 8).
  - `tests/test_tr.py` has 13 tests:
    - timing against a transcription of `mapTRtime` on 30 random settings;
    - screenshot defaults, before-mixing, scheme, stopped-flow speeds;
    - files, bubble removal, averages, subtraction, results file, MATLAB results
      file, stop, autorg.
  - `TestTrTab` has 6 GUI tests.

  138 tests pass.
- **2026-12-05**, user request: negative reaction times as in MATLAB (−50 ms =
  previous injection only, −50…0 = partial), no NaN; exact piecewise mean over the
  exposure. Timing tests updated. 138 tests pass.
- **2026-12-05**, user report: editing a table cell (SEC-SAXS frame ranges, TR-SAXS
  stopped-flow table) showed a black editor.
  - Cause: Qt 6.7's windows11 style.
  - Fix: `viewer/style.py` `apply_style_fixes`, called in `app.main`. Item-view
    editors (line edit, spin box, combo) get the palette's base and text colours.
  - Checked on the real windows11 style: the editor pixel was #000000 before and
    #ffffff after.
  - Test: `test_table_editors_not_black`. 139 tests pass.
- **2026-12-05**, user request: the default q range of the outlier test is now
  0.005–0.6 Å⁻¹ (was 0.01–0.5).
  - It is set in one place, `OutlierParams`, and used by the 1D Batch Process tab
    (*Outliers before averaging*) and the TR-SAXS tab (*Processing*).
  - Side effect in the batch tab: the radiation-damage trend uses q1 as its lower
    bound, so its low-q window is now 0.005–0.03 Å⁻¹.
  - Test: `test_outlier_q_range_defaults`. 140 tests pass.
- **2026-12-05**, user request, TR-SAXS plots:
  - I(q) and Kratky get a control row (shared by the two plots):
    - legend on/off (off by default);
    - shots shown (serial-sequence syntax; *All*; *Every n*, last shot always
      included);
    - data: subtracted or averaged.
  - Colours follow the shot number over the whole series, so a shot keeps its
    colour whatever subset is shown.
  - The Shot check figure is saved automatically for every shot as
    `<sample>_<shot>_check.png` (`tr/figures.py`, `draw_shot` / `save_shot_figure`,
    Agg, safe in the worker thread). Checkbox *Save shot-check figures* (on), kept
    in the settings file. The tab draws the same figure.
  - Tests: `test_shot_check_figures_saved`, `test_curve_display_options`. 142 tests
    pass.
- **2026-12-05**, user request: new default stopped-flow program.
  - Phase1/2/3 times are 1000 / 150 / 15 ms.
  - Syr1 and Syr2 are 0; Syr3 and Syr4 are 0, 0, 60 µL. Phase4 stays 0; synchro
    is unchanged (on for Phase1).
  - Speeds are 0, 0, 8 mL/s, so *Use* now starts at Phase3 (Phase2 has no flow).
  - Timing tests updated. 142 tests pass.
- **2026-12-05**, user request: new stopped-flow field defaults (panel and
  `FlowTiming`).
  - Flow rate 8.0 mL/s, Duration 15.0 ms, Extra delay 150.0 ms. Dead volume stays
    18 µL.
  - Dead time 2.25 ms; the new injection arrives at 152.25 ms and the flow stops
    at 167.25 ms.
  - With 10 ms / 50 ms shots, the first times are −50, −50, −50, −9.51 (partial),
    40, 90 … ms.
  - GUI timing test updated; it also checks the MATLAB screenshot settings.
    142 tests pass.
- **2026-12-05**, user request: GUI font 11 pt (was the Windows default, Segoe UI
  9 pt).
  - `viewer/style.py`: `GUI_POINT_SIZE = 11`, `apply_gui_font` (application font),
    called in `app.main` before the window is built.
  - The size is also in the application style sheet (`QWidget { font-size: 11pt }`).
    Reason: once the cell-editor style sheet is set, Qt stops passing the
    application font to tables, headers, the menu bar and the status bar, which
    stayed at 9 pt.
  - Left control panels (batch, subtraction, SEC, TR):
    - Their fixed width caps (320–480 px) clipped the "…" buttons at 11 pt; the
      batch tab was already slightly clipped at 9 pt.
    - `panel_width` now sizes them from their content plus the scroll bar, up to
      760 px.
    - The TR dead-time line and the subtraction tab's formula line wrap.
  - Checked with the real windows11 style on all five tabs.
  - Plots unchanged.
  - Test: `test_gui_font_is_11pt_everywhere`. 143 tests pass.
- **2026-12-06**, user decision: the reaction time is bioSAXSmat2's `mapTRtime`, the
  mean of the start and end ages, as the only time.
  - Reason (user): an X-ray pulse covering part of the previous injection and part
    of the new one is a useless measurement. The MATLAB value gives it a negative
    time (between −50 and 0) as a warning. The time-weighted mean had diluted that
    warning (−9.5 instead of −23.9 for the default shot 4).
  - `mean_age` and `ShotTimes.matlab` are removed; `ShotTimes.partial` lists the
    partial shots.
  - Shot table: Shot, Exposure, Reaction time (ms), Regime. Partial rows are
    orange, and a warning line under *First times* names the partial shots.
  - Tests: times equal the `mapTRtime` transcription on 30 random settings;
    defaults give −23.875 for shot 4. 143 tests pass.
- **2026-12-07**, user requests:
  1. **1D Process: Stop plotting.** Ticking too many curves could take forever.
     - `redraw` reads and draws giving the GUI a turn every 50 ms
       (`EVENT_INTERVAL_S`). `CurvePlot.draw` takes `keep_going`.
     - *Stop plotting* (below the list) ends it with the curves read so far; the
       message says how many.
     - A tick change during the plot restarts it with the new selection (a
       re-entrant `redraw` sets a pending flag instead of nesting).
     - Test: `test_stop_plotting_and_new_selection`.
  2. **1D Batch Process: figures option and parallel processing.**
     - `BatchSettings.save_figures` (Report › *Save figures*, remembered). Off: no
       PNGs; the report has text and tables only.
     - `BatchSettings.workers` (Report › *Parallel processes*, default
       `default_workers()` = CPUs − 1, at most 8; remembered).
     - The run is planned as jobs (`plan_jobs`: one per sample-name group of each
       serial1, in sequence order). `run_job` processes one job and is picklable.
     - Parallel run (`_run_parallel`, `ProcessPoolExecutor`):
       - backgrounds first, in parallel;
       - then each sample gets `background_before(job)` = the last *successful*
         background earlier in the sequence (same as the sequential run, including
         a failed background), and the samples run in parallel.
     - `_Collector` passes results on in sequence order (table, logs); the summary
       and report keep the order.
     - Any failure of the pool → the remaining jobs run sequentially, noted in
       `BatchRun.note`. Stop cancels jobs not started; running ones finish.
     - `process_serial` was removed (replaced by `run_job`).
     - Verified:
       - parallel results are identical to sequential (messages, backgrounds,
         outliers, and every .avg / _bsub.dat file), also with real autorg/datgnom
         side by side;
       - timing: 22 serials 30 s → 7 s with 8 processes, 2 s without figures.
     - Tests: `TestParallel` (4), `test_parallel_run_without_figures`. 149 tests
       pass.
- **2026-12-08**, user requests:
  1. **1D Process: Update list.** The Log file keeps growing during measurements.
     - *Update list* (under Open Log… / Open data folder…) re-reads the loaded Log
       (or folder: `_reload` remembers the source) via `update_list()`.
     - Kept: ticks, expanded measurements, the filter, edited folders, averages,
       merges and cached curves (cache entries for files that were missing are
       dropped, so they are read now).
     - New shots of a fully ticked measurement are ticked too (its average can
       include them); new measurements come unticked.
     - Reported in Messages: new measurements and shots, or "No new measurements
       or shots."; shots no longer listed as a warning.
     - Reload icon on the button. *Auto-update (10 s)* checkbox (off by default,
       `AUTO_UPDATE_S`): a `QTimer` calls `update_list(auto=True)`, skipped while
       plotting; reports only when something is new, errors go to Messages.
       (Same behaviour as pySAXSproc, user request 2026-12-08.)
     - Tests: `test_update_list_adds_shots_written_to_the_log_since`,
       `test_update_list_of_a_data_folder`,
       `test_update_list_ticks_new_shots_of_fully_ticked_measurements_and_auto`.
  2. **Background Subtraction: 20 pairs and aligned α labels.**
     - `MAX_PAIRS` 12 → 20; row colours `ROW_COLOURS` (C0–C9, then their tab20
       light partners) so rows 11–20 differ from rows 1–10.
     - The 0.8/1.0/1.2 labels were three plain labels in a row, not aligned to the
       slider. Now `SliderScale` paints 0.8, 0.9, 1.0, 1.1, 1.2 under the slider,
       each centred on the handle position for that value as the style computes it
       (`slider_value_x`, `QStyle.subControlRect`), at any width; ticks every 0.1.
     - Tests: `test_slider_labels_line_up_with_the_handle` (two widths),
       20-row check. 153 tests pass.
- **2026-12-13**, user request: *Auto-update* interval 30 s → 10 s (`AUTO_UPDATE_S = 10.0`).
- **2026-12-14**, user requests:
  1. **SEC-SAXS › Averaged curves › Background subtraction:** Background and Sample
     in one row, each half the former width (`setMinimumContentsLength` 28 → 14,
     equal stretch, narrow "…" buttons); α and β in one row with fixed-width fields
     and the labels right next to them. Test `test_background_subtraction_layout`.
  2. **Blue button labels** everywhere: `button_style_sheet()` (`QPushButton`
     colour `BUTTON_TEXT_COLOUR` #0b57d0, grey when disabled) added once by
     `apply_style_fixes`; the native windows11 button look is kept (checked on a
     real-platform grab). Test `test_button_text_is_blue`. 155 tests pass.
  3. **SEC-SAXS › Averaged curves: choices and plot.**
     - `choose_just_averaged`: after *Average ticked ranges* the Background / Sample
       lists take the first Buffer / Sample range just averaged (a list keeps its
       choice if no range of that kind was averaged).
     - `draw_curves`: the averages (an average redone is drawn once); the chosen
       background (dashed) and sample when not already drawn (e.g. a file chosen
       with …), redrawn when the choice changes; every subtraction (thick) with its
       sample and background. `bsub_curves` entries now carry the sample and
       background paths; redoing a subtraction replaces its entry. *Clear plot*
       empties the plot until the next choice, averaging or subtraction.
     - Tests: `test_averaging_chooses_the_background_and_sample_just_averaged`,
       `test_background_subtraction_panel` extended. 156 tests pass.
- **2026-12-14**, user request: *1D Process: plotting / stopping ≥ 1000 curves is
  very slow.* Measured (1000 curves, offscreen; W: for reading):
  | Step | Before | After |
  |---|---|---|
  | read 1000 files on W: (1406 rows) | 7.4 s (one by one) | 1.5 s (8 threads) |
  | plot with error bars | 25 s, each zoom 12 s | 2.6 s, each zoom 1.2 s |
  | tick all (cached files, real display) | 2.6 s | 1.6 s |
  | one canvas redraw (zoom/pan) | 0.77 s | 0.72 s (Agg rasterising: limit) |
  - `read_curve`: data lines parsed in one go with `np.loadtxt` (`_fast_rows`); any
    oddity (text lines, ragged columns, stray comma) falls back to the line-by-line
    `_slow_rows`. Identical results (`test_fast_reader_equals_line_by_line`).
  - `OneDPanel._prefetch`: the ticked shots' unread files are read by
    `READ_THREADS` = 8 threads, GUI live (processEvents every 50 ms); Stop while
    reading plots the files read so far.
  - `CurvePlot.draw`: error bars only on the first `ERRORBAR_MAX_CURVES` = 50
    curves (`error_bars_capped`, noted under the list). From
    `COLLECTION_MIN_CURVES` = 100 shot curves, shots are one `LineCollection`
    (zorder under averages/merges); each keeps an undrawn `Line2D` for picking
    (`nearest_line(..., axes=)`) and the legend; the highlighted (picked) curve is
    a normal line on top; three invisible-marker points carry the data limits
    (`relim` ignores collections).
  - Considered, not done: antialiasing off, path simplification, grid off (no
    gain: rasterising 600k-1.4M noisy points is the limit); decimating curves
    (would hide detail when zoomed in to look for outliers).
  - Test: `test_many_curves_one_collection_capped_error_bars_and_picking`.
    158 tests pass.
- **2026-12-14**, user: *"I didn't see much improvement"* (data on a network
  drive). Reproduced on `Y:\2026_Data\2026_3\Zuo_Dec12_2026` (read-only), Log
  `Log12122026`, measurement `Swat_00056` (1000 shots, 1428 rows each):
  tick 108.6 s, untick 72.3 s, tick again (cached) 76.0 s.
  - **Cause: not the network.** Ticking a measurement makes Qt (auto-tristate) tick
    each shot, one `itemChanged` per shot, and each started a full redraw: 1, 2,
    ..., 1000 curves = ~500 000 curve draws. Unticking the same. The earlier
    benchmarks used the *All* button, which does not do this.
  - Fix: `_on_item_changed` (re)starts a single-shot 0 ms `QTimer`; the redraw runs
    once when Qt is idle. `redraw()` cancels a pending one; `flush_redraw()` does it
    now (used by right-click remove and *Untick picked*, which update at once).
  - After: tick 2.8 s, untick 0.14 s, tick again 1.4 s, untick one shot 1.4 s.
  - Test: `test_ticking_a_measurement_plots_once`. 159 tests pass.
