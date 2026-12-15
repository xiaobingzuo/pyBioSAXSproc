# pyBioSAXSmat

1-D **BioSAXS** data processing in Python/PyQt6: averaging repeated shots and
SAXS/WAXS merging, background subtraction, and batch processing of
buffer/sample series with outlier rejection, Guinier and P(r) analysis (ATSAS)
and a Word report; **SEC-SAXS**: integrated intensity against frame, buffer and
sample ranges averaged, baseline correction, background subtraction, overlay on
the UV elution profile and the sample concentration from the UV; **TR-SAXS**
(stopped flow): the reaction time of every shot, the injections averaged shot by
shot after outlier removal, background subtraction, and Rg / I(0) against time.

## Origin and relation to the other programs

pyBioSAXSmat was started on 2026-12-04 as an **independent copy** of three tabs of
**pySAXSproc** (`../pySAXSproc`): *1D Process*, *Background Subtraction* and *1D
Batch Process*. The functions are exactly those of pySAXSproc on that date.
There is no shared code at run time — this folder has everything it needs and is
developed on its own. Its sibling **pySAXSImageProc** (`../pySAXSImageProc`) took
pySAXSproc's Image Viewer.

The module layout inside `src/pybiosaxsmat/` mirrors pySAXSproc's
(`oned/`, `batch/`, `viewer/qtcompat.py`, `viewer/typed_spin.py`). If a fix is made
in one program, it can be carried to the other by comparing the same file. The
differences from pySAXSproc are listed in `PROGRESS.md`.

MATLAB programs these functions replace: SAXSLee and SWAXSmerge (`../SAXSLee`,
`../CMS_SAXS`), bioSAXSmatV4's batch averaging (`../bioSAXSproc`) and
bioSAXSmat2's SEC and TRSAXS tabs (`../bioSAXSmat2.txt`, the text of `bioSAXSmat2.mlapp`).

## Current status

Five tabs work: **1D Process**, **Background Subtraction**, **1D Batch Process**,
**SEC-SAXS** and **TR-SAXS**. 159 tests pass, including offscreen tests that drive the real
widgets and a real ATSAS run (skipped where ATSAS is not installed). The batch tab
was tested on real 12-ID-B data (Zuo_July8_Bio serials 24–32) in pySAXSproc before
the split; the SEC-SAXS tab on Zuo_Sep22_2026 serial 95 (690 frames), where its
integrals and averages match those of bioSAXSmat2. The TR-SAXS tab has been
tested on synthetic data only; no real stopped-flow data has been run yet.

## Layout

```
pyBioSAXSmat/
├── run_pybiosaxsmat.py   ← launcher (no install needed)
├── requirements.txt / environment.yml
├── src/pybiosaxsmat/
│   ├── app.py            ← main window: the five tabs, File > Set home folder
│   ├── model/session.py  ← shared state (the home folder)
│   ├── oned/             ← 1-D curves
│   │   ├── curves.py     ← Qt-free: read, average, write .avg
│   │   ├── logfile.py    ← Qt-free: Log files, S/W/P names, measurements, folders
│   │   ├── metadata.py   ← Qt-free: .meta logs (It, I0, energy, exposure)
│   │   ├── merge.py      ← Qt-free: SAXS/WAXS merge (SWAXSmerge)
│   │   ├── subtract.py   ← Qt-free: background subtraction, _bsub.dat
│   │   ├── panel.py      ← the 1D Process tab
│   │   └── subtract_panel.py ← the Background Subtraction tab
│   ├── batch/            ← batch processing (bioSAXSmatV4)
│   │   ├── serials.py    ← Qt-free: serial1 sequences, shots of a serial
│   │   ├── outliers.py   ← Qt-free: two-pass outlier test, radiation-damage trend
│   │   ├── atsas.py      ← Qt-free: autorg / datgnom, GNOM output
│   │   ├── figures.py    ← Qt-free: batch figures (PNG)
│   │   ├── pipeline.py   ← Qt-free: the batch run, logs, summary table
│   │   ├── report.py     ← Qt-free: the Word report (appends to an existing one)
│   │   └── panel.py      ← the 1D Batch Process tab
│   ├── sec/              ← SEC-SAXS (bioSAXSmat2's SEC tab)
│   │   ├── series.py     ← Qt-free: frames, IqArea_vs_N, baseline, range averages
│   │   ├── uv.py         ← Qt-free: UV elution files, frame → volume, peak alignment
│   │   ├── concentration.py ← Qt-free: mg/mL from UV (nucleic acids, protein ε280)
│   │   └── panel.py      ← the SEC-SAXS tab
│   ├── tr/               ← TR-SAXS (bioSAXSmat2's TRSAXS tab)
│   │   ├── timing.py     ← Qt-free: dead time, reaction time per shot, stopped-flow table
│   │   ├── process.py    ← Qt-free: files per shot, outliers, averages, subtraction, autorg
│   │   ├── figures.py    ← Qt-free: the Shot check figure (screen and PNG)
│   │   └── panel.py      ← the TR-SAXS tab
│   └── viewer/           ← Qt helpers only (qtcompat, typed_spin); name kept from pySAXSproc
├── tests/                ← 159 tests; python -I -m unittest discover -s tests
├── testdata/             ← GNOM output fixture
└── tools/diagnose_qt.py  ← when PyQt6 fails to load
```

Everything except the `*panel.py` files and `app.py` is free of Qt, so the
processing can be scripted without the GUI.

## Installation and running

With conda (preferred — the compiled packages come from conda-forge):

```bash
cd pyBioSAXSmat
conda env create -f environment.yml
conda activate pybiosaxs
python run_pybiosaxsmat.py             # launch the GUI
```

`environment.yml` installs PyQt6 from pip on purpose: conda-forge's Qt6
packages and the PyQt6 pip wheels each bundle their own Qt libraries, and
having both in one environment causes "could not load the Qt platform plugin"
failures. Everything else comes from conda-forge.

With plain pip instead:

```bash
pip install -r requirements.txt
python run_pybiosaxsmat.py
```

Run the tests from this folder with:

```bash
python -I -m unittest discover -s tests
```

Check for the "Ran N tests … OK" line: if PyQt6 aborts on an exception inside a slot,
the run ends with no summary and no failure message.

Optional: ATSAS (autorg, datgnom) for Guinier and P(r) in the batch tab; Microsoft
Word to save the report as `.doc` (otherwise `.docx`).

### Home folder

**File › Set home folder…** chooses the folder every load and save dialog starts in.
It is remembered between runs, in `pyBioSAXSmat.ini` in `%APPDATA%\pyBioSAXSmat` on
Windows (separate from pySAXSproc's settings). A folder that no longer exists is
ignored, and dialogs start in your user folder instead.

### Font size

The whole window uses **11 pt** (Segoe UI on Windows; the system default is 9 pt).
The left control panels widen to fit the text, up to 760 px; anything wider
scrolls. Plots keep matplotlib's sizes (titles 12 pt, axes 10 pt, legends 7–8 pt).
To change the GUI size, edit `GUI_POINT_SIZE` in `src/pybiosaxsmat/viewer/style.py`.

Button labels are **blue** (`#0b57d0`) so they stand out from the other text; disabled
buttons are grey. The colour is `BUTTON_TEXT_COLOUR` in the same file.

## User guide

### 1D Process: averaging repeated shots and merging SAXS with WAXS

The **1D Process** tab replaces the 1-D side of **SAXSLee** and **SWAXSmerge**.

**File names.** A shot's SAXS curve is `S<sample>_<serial1>_<serial2>.dat`, and its
WAXS twin is the same name starting with `W`; PE-detector shots start with `P`.
`serial1` identifies a measurement and `serial2` numbers its repeated shots.

**1. Load.**
- **Open Log…** reads the measurement Log file: one `#Z <image file> …` line per
  shot; the `#B` beamline line is shown when present.
- **Open data folder…** lists every 1-D file (`.dat`, `.avg`, `.txt`, `.csv`, `.chi`,
  `.xy`) in **any folder** you choose. For example, open `Processed` to merge the
  averaged `S….avg` curves with their `W….avg` twins. An S file and its W twin in
  the same folder appear as one entry; other files are listed on their own. Output
  still goes to the measurement's own `Processed` and `SWAXS/Merged`: when you open
  `<root>/Processed` or `<root>/SAXS/Averaged`, `<root>` is taken as the measurement
  folder. Opening a measurement folder that holds `SAXS/Averaged` (and no data files
  of its own) lists its SAXS/WAXS/PE `Averaged` files instead.
- **Update list** (reload icon) reads the same Log file (or folder) again. During
  the beamtime the Log keeps growing; press it to add the measurements and shots
  written since.
  - Kept: your ticked shots, the expanded measurements, the filter, folders you
    edited, averages and merges, and the curves already read. Only new files are
    read; a file that was missing before is tried again.
  - New shots of a **fully ticked** measurement are ticked too, so its average can
    include them. New measurements come in unticked.
  - Messages says how many measurements and shots are new, or "No new measurements
    or shots."
  - **Auto-update (10 s)**, off by default, does this by itself every 10 seconds
    while an experiment is running (it reports only when something is new).

The list shows each measurement with its shots underneath, plus the date from the
Log. The *Filter* box keeps measurements whose name contains all the words you type.

**2. Folders.** The defaults are relative to the Log file's folder, and any of them
can be changed:
- input: `SAXS/Averaged`, `WAXS/Averaged`, `PE/Averaged`;
- averaged curves: `Processed`;
- merged curves: `SWAXS/Merged`.

**3. Plot and remove outliers.** Tick shots (or a whole measurement) to plot them.
Each shot gets its own colour, shared by its SAXS and WAXS curves.

Ticking very many curves can take a long time to read and draw. Meanwhile:
- **Stop plotting** (bottom of the list) ends it, showing the curves read so far
  (also when pressed while the files are still being read);
- changing the ticks starts the plot again with the new selection.

To keep 1000+ curves manageable:
- ticking a measurement plots once, however many shots it has (it used to redraw
  once per shot: ticking a 1000-shot measurement on the network drive took 109 s,
  unticking 72 s; now 2.8 s and 0.1 s);
- files are read 8 at a time (on the W: network drive 1000 files take ~1.5 s
  instead of ~7 s) and each file only once;
- from 100 shot curves on, they are drawn together in one go (ticking 1000
  curves: ~1.6 s instead of ~2.6 s); clicking a curve still picks it;
- **error bars** are drawn on the first 50 curves only: they are ~100 times slower
  than plain lines (1000 curves with error bars took 25 s, and 12 s again at every
  zoom). The line under the list says so when this happens.

A zoom or pan with 1000 curves still takes ~0.7 s: that is matplotlib drawing
every point. *Style* sets the
axes: logxy, logx, logy or linear. To remove an outlier:
- **left-click its curve** in the plot; the shot is named and selected in the list,
  then press **Untick picked**;
- or untick it in the list;

- or **right-click** on or near its curve. That unticks the shot, so its SAXS and
  WAXS curves both go.

Unticked shots leave both the plot and the average. Right-clicking an average, a
merged curve or an extra file removes it from the plot; files on disk are never
touched.

The **legend** has one entry per shot (its SAXS and WAXS curves share a colour).
Long lists use several columns and stop at 40 entries ("… and N more"). The legend
never shrinks the plot: drag it aside if it covers the curves. Mouse clicks on
curves are ignored while the toolbar's zoom or pan tool is active.

**4. Average ticked shots.** Each measurement's ticked shots are averaged, SAXS and
WAXS separately, as SAXSLee does: mean I, error √(Σσ²)/N. The results are
`Processed/S<sample>_<serial1>.avg` and `W…avg`, plotted as thick lines. Each
header holds the shots' mean It, I0, energy and exposure from their `Log/L….meta`
files, and the list of files averaged. Curves on different q points are
interpolated onto the first curve's q, and the header says so.

**5. Merge SAXS + WAXS.** As SWAXSmerge does, α·I_WAXS − β = I_SAXS is fitted by least
squares over the overlap **q1–q2**. The merged curve is SAXS below q1 and the scaled
WAXS above, with the fit's uncertainty included in the WAXS errors.
- **Default q range** sets q1 to the lowest WAXS q and q2 to the highest SAXS q.
  *Show q1/q2 lines* draws them (q1 red, q2 blue).
- **Choosing q1 and q2 while zoomed in:** zoom into the overlap with the toolbar's
  zoom tool, then type q1/q2. The lines move but the view stays put. The zoom is also
  kept through other redraws, such as after **Merge**, so you can check the merged
  curve in the overlap. The toolbar's **Home** button, or a change of *Style*,
  returns to the full view.
- **Fix β is ticked by default** (β = 0), so only the scale α is fitted. Untick it to
  fit a WAXS offset too; see the fitting tip below.
- α and β can each be fitted or fixed (**Fix α**, **Fix β**).
- **Merge ticked measurements** merges the average of each ticked measurement's
  shots, a batch when several are ticked. It writes `SWAXS/Merged/SW<…>.dat` and adds
  a line per merge to `SWAXS_merging.txt`.
- **Merge ticked shots individually** merges each ticked shot's own SAXS curve with
  its own WAXS twin, with no averaging:
  - each shot gets its own α/β fit and its own `SW<shot>.dat`, and is logged;
  - the merged curve is drawn thick in the shot's colour;
  - the result box lists every shot's α, β and the spread of α across them, a quick
    check that the shots agree;
  - shots without a WAXS file are reported and skipped.
- **Merge curves…** (the *Merge two curves…* button) lists the plotted curves.
  Selected rows are shown in dark grey; *Select all* and *Clear* help with long
  lists.
  - **Two curves selected:** they are merged with each other; the lower-q curve is
    kept below q1. They can be any curves, e.g. files added with
    **Extra files › Add files…**.
  - **More selected:** every `S…` curve is merged with its `W…` twin. Curves with no
    twin are listed and skipped.

  Results are `<lower-q name>_merged.dat`.

**Messages.** Results of averaging and merging go to the **Messages** box at the
bottom of the controls:
- each run is added below the last, under a timestamped heading;
- skipped items (no file, PE shot, no S/W twin) are shown in **orange**, failed fits
  in **red**;
- the box scrolls, its text can be selected and copied, and **Clear** empties it.

*Fitting tip:* if WAXS is nearly flat in the overlap, many (α, β) pairs fit equally
well. The merged curve is still continuous, but α and β alone mean little. Tick
**Fix β** (usually at 0) to get a meaningful scale factor.

### Background Subtraction

The **Background Subtraction** tab removes a background (buffer, solvent, empty cell) from averaged
1-D curves:

    I_sub(q) = I_sample(q) − α · I_background(q) − β

α is normally close to 1 and β close to 0 (the defaults are 1 and 0).

1. **Load samples…** — choose up to 20 sample files; they fill the empty rows in order.
2. **Background for all…** — one background for every row with a sample. Use
   **Sample for row…** / **Background for row…** to set a single row (select it first).
3. Type α and β in each row. The **Adjust α** slider changes the selected row's α
   finely between 0.8 and 1.2, and the plot follows as you drag. The labels 0.8, 0.9,
   1.0, 1.1 and 1.2 under the slider sit exactly where the handle is at that value. **Use this α and β
   for all rows** copies them to every row.
4. The plot shows, per row in its own colour: the sample (thin solid), the background
   (dashed) and the subtracted curve (thick). Untick *Sample*, *Background* or
   *Subtracted* to hide a kind. With exactly **one** row in use, tick
   **α·background** to draw α·I_bg + β (dotted) over the sample: where the sample
   is pure background the two should lie on top of each other. Click a curve to
   select its row; right-click it to take the row out of use.
5. **Save subtracted** writes `<sample>_bsub.dat` for every ticked row. By default
   each file goes next to its sample file; type or choose an **Output folder** to put
   them all elsewhere. The file header names the sample and background files (full
   paths) and gives α and β. Results, skipped rows and errors appear in **Messages**.

If the background is on a different q grid, it is linearly interpolated onto the
sample's q, and the result covers only the q range both share. Errors add in
quadrature: σ_sub = √(σ_sample² + (α·σ_bg)²).

### 1D Batch Process: processing a measurement series

The **1D Batch Process** tab processes a whole buffer/sample series in one go, as bioSAXSmatV4's
"Avg by serials" did. Shot files are named `S<sample>_<serial1>_<serial2>.dat` (SAXS)
and `W…` (WAXS); all shots with the same serial1 are one measurement.

1. **Data folder…** sets the three folders below the measurement folder:
   `SAXS/Averaged` and `WAXS/Averaged` (input) and `Processed` (results). Each can be
   changed with its **…** button. Untick *Process WAXS* for SAXS only.
2. Type the **serial1 sequence**: `1-5,8, 25-30, 12-15` and `1:5;8,25:30,12:15` both mean
   1, 2, 3, 4, 5, 8, 25, …, 30, 12, …, 15 — processed **in that order**. `a:step:b` also
   works. The line below shows how it was read. **Preview** lists each serial, its
   sample name, whether it is a background or a sample, the number of shots, and which
   background it will be subtracted with.
3. Set the outlier options (below), tick **Guinier** and **P(r)**, check the **ATSAS bin
   folder** (found automatically if possible; **Test** runs autorg; the folder is
   remembered), and choose the **Word file** name (default `myReport.doc`).
   - **Save figures** (on by default) draws the PNG figures and puts them in the
     report. Turn it off to save time; the report then has text and tables only.
   - **Parallel processes** (default: the number of CPUs less one, at most 8;
     remembered) is how many serials are processed at the same time; 1 means one
     after the other.
4. **Run batch**. The work runs in the background and the table fills in serial by
   serial. **Stop** ends the run after the current serial (in parallel: after the
   serials being processed).

**Parallel processing.** Each sample needs the background measured before it, so a
parallel run has two phases:

1. all backgrounds (names with "buf" or "bkg") are processed at the same time;
2. each sample gets the latest background before it in the sequence whose averaging
   worked, and all samples are processed at the same time.

That is the background a one-by-one run would use, including when a background fails
(the previous one stays in force). The results, the logs, the summary and the report
keep the order of the sequence. The work runs in separate processes, so autorg,
datgnom, the figures and the outlier tests all run side by side. If they cannot be
started, the rest of the run is done one by one and the Messages say so.

Timing on a 24-CPU PC, 2 buffers + 20 samples with SAXS + WAXS, Guinier and P(r):

| Setting | Time |
|---|---|
| 1 process | 30 s |
| 4 processes | 10 s |
| 8 processes | 7 s |
| 8 processes, figures off | 2 s |

**Figures while it runs.** Below the table, the tab shows the selected serial's averaging
figure: all shots with the outliers marked, the good shots with the average, and
I(low q) against serial2 for radiation damage. The combo box switches between SAXS and
WAXS. A separate **figure window** shows the background subtraction (SAXS and WAXS) and
the Guinier, GNOM-fit and P(r) plots. It opens by itself at the first sample; close it
and it stays closed for that run, and **Figure window** reopens it. With *Follow the
latest serial while running* ticked (the default), both move to each serial as soon as
it is done. Clicking a row shows that serial.

For each serial, in order:

- **Outliers** are found and left out (see below), then the good shots are averaged:
  `Processed/S<sample>_<serial1>.avg` (and `W…avg`), with the outlier shots listed in the
  header. WAXS rejects the same shots as SAXS (they are the same exposures), unless
  *WAXS: own outlier test* is ticked.
- **Background:** a sample name containing `buf` or `bkg` (any case) is a background. It
  is used for every following serial until the next background. Every other serial is a
  sample: `I_sub = I_sample − 1.0·I_background` (α = 1, β = 0) gives
  `S<sample>_<serial1>_bsub.dat` (and WAXS). The header names both parent files and gives
  α and β. A sample with no background before it in the sequence is averaged but not
  subtracted (you get a warning).
- **SAXS samples only:** ATSAS `autorg` gives Rg and I(0) (Guinier), then `datgnom -r Rg`
  gives P(r): `…_bsub.out` (GNOM output) and `…_bsub_pr.dat` (r, P(r), error). Dmax is
  read from the GNOM output. The P(r) fit uses q from **q min = autorg's first Guinier
  point** (so points hidden by the beamstop are left out) to **q max = 0.35 Å⁻¹**
  (*P(r) q max*, changeable). With fewer than 10 points in that range, P(r) is skipped
  with an error message. The report gives the q range actually fitted.

**Outputs in the results folder:** the `.avg` and `_bsub.dat` files; figures as PNG:
`_avg.png` (all shots with outliers in red | good shots with the average in blue |
I(low q) against serial2), `_bsub.png` (sample, background, subtracted) and
`_analysis.png` (Guinier plot | GNOM fit | P(r)); `Auto_Avg.log` and `Auto_result.log`
(appended to, as in MATLAB); `<report>_summary.csv` (one row per serial: shots,
outliers, background, Rg, I(0), Dmax, damage, file names); and the **Word report**. The
report starts with the folders, the sequence and the settings and a summary table, then
gives one page per serial with its text and figures.

The report is written as `.docx`. If the name ends in `.doc`, Microsoft Word, when
installed, is used to save it in the older `.doc` format. Without Word you get the
`.docx` and a message saying so.

**An existing report is never overwritten.** Each run is added to the end of the file,
after a page break, under its own title with the date and time. A `.docx` is extended
directly; a `.doc` is extended by Word, and stays a `.doc`. If the report cannot be
added to, the existing file is left as it is and the new run goes elsewhere:

- a `.docx` that is open in Word or unreadable → a new `<name>_<date>_<time>.docx`;
- a `.doc` that is open in Word, or when Word is not available → `<name>.docx` beside it.

The Messages box says which happened. Close the report in Word before a run to keep
everything in one file.

**Outlier detection** runs in **two passes**:

1. **Severe outliers**: each shot is compared with all the others. Shots beyond the
   *severe* threshold (default 6 robust σ) are removed — for example a half-exposed
   last shot.
2. **Minor outliers**: the reference curve and the spread are worked out again from
   the remaining shots only. Shots beyond the *minor* threshold (default 4 robust σ)
   are removed too.

Here σ = 1.4826 × the median absolute deviation, which a few bad shots cannot inflate.
The second pass is needed because gross outliers shift the reference curve and widen
the spread, so shots that are only slightly off would otherwise pass. Two details,
both learned on real data (serials 24–32 of Zuo_July8_Bio, 45 shots each):

- Pass 2 also uses the robust σ. With the ordinary standard deviation, a *group* of
  moderate outliers (the last few shots as the sample runs out) inflates the spread
  and hides itself.
- Pass 2 runs once. Repeating it keeps shrinking the spread and starts removing good
  shots.

Both passes look only at q from **q1 to q2** (default 0.005–0.6 Å⁻¹). Higher thresholds
reject fewer shots. bioSAXSmatV4's own decision rule (`outlierIndex.p`) is p-coded and
could not be read, so the rule is ours. Two methods are offered:

- *Robust χ² vs median curve* (default). Each shot is compared with the point-wise
  median of the **other** shots in two ways:
  - **Scale:** the least-squares factor that best matches the shot to that median.
    This catches bubbles, beam drops and transmission changes.
  - **Shape:** the χ² left after that scaling (on a log scale, because χ² is
    skewed), over the whole range and below q = 0.1 Å⁻¹. This catches aggregation
    and shape changes.

  A shot is rejected when its scale, or a shape χ², is far from those of the other
  shots. A shape χ² must also be at least 1.2× the typical value. On simulated series:
  no clean series lost a shot without beam jitter, 15 in 200 did with 0.2 % jitter
  (10 shots), and 7 in 200 did with 45 shots. Drops of 1 % and aggregates of 2 % were
  usually found.
- *bioSAXSmat metrics* — the three measures of findCurveOutliers.m: the y2 norm, the
  Chebyshev distance and the correlation (log scale). The same two passes apply, and a
  shot flagged by any measure is rejected, as in MATLAB. The Chebyshev and correlation
  values must also be at least 1.2× the typical value. This method rejects more shots
  (27 in 200 jittered 10-shot series, 49 in 200 with 45 shots).

The averaging figure draws severe outliers in red and minor ones in orange. Messages,
the `.avg` header, `Auto_Avg.log` and the report list them separately.

With fewer than 3 shots there is no outlier test (all are averaged, with a warning).
When more than a third of the shots are rejected, you get a warning to check the data.

**Radiation damage** (*Check radiation damage*): the mean I(q) for q1 ≤ q ≤ 0.03 Å⁻¹ of
each good shot, divided by its mean, is fitted with a straight line against serial2.
A rise means aggregation; a fall means break-down. The drift counts only if it is at
least 1 % over the series. It is then classed by significance (slope ÷ its error):
2–3σ detectable, 3–5σ significant, ≥ 5σ severe. The third panel of `_avg.png` shows the
trend and the verdict.

### SEC-SAXS: frames of a size-exclusion run

The **SEC-SAXS** tab replaces bioSAXSmat2's SEC tab. A SEC-SAXS run is one serial1
with hundreds of frames: `S<sample>_<serial1>_<frame>.dat`.

**1. Integrate.** **Measurement folder…** sets the input `SAXS/Averaged` and the
results folder `Processed/SEC`. Either can be changed. Type the **Serial1** and
press **Run SAXS integration**. Each frame's ∫ I(q) dq over the **q range** (default
0.01–0.6 Å⁻¹) is computed in the background, and the *SAXS integral vs frame* plot
shows the elution. **Stop** ends the run (nothing is written).
- Frames whose integral is outside the **area cut-off** (default 0–1) are
  outliers, for example frames not normalised by It. *Missing* frames are numbers
  that were not found.
- The integrals are saved as `IqArea_vs_N_<sample>_<serial1>.dat`, in the same
  layout as MATLAB's. **Load IqArea_vs_N file…** reloads one, from this program or
  from MATLAB, to process it again without integrating. The results folder becomes
  the file's folder. If the data folder named in the file no longer exists (for
  example `Z:\…` against `W:\…`), the one in the *1-D SAXS data* field is used.
- The integral uses the q points MATLAB used: from the first q ≥ q low to the last
  q < q high, with dq the mean of the spacings on either side of each point. On
  serial 95 the integrals agree with MATLAB's file to its 7 printed digits.

**2. Choose buffer and sample ranges.** The **Frame ranges** table lists the ranges
to average: *Use*, *Kind* (Buffer or Sample), *First*, *Last*, file *Tag*. The
defaults are those of the MATLAB tab (`_bkg1`, `_bkg2`, `_peak1`, `_peak2`).
- To set a range, select its row and **drag across the plot** from the first frame
  to the last. The row is ticked, and the range is shaded on the plot (blue for
  buffers, orange for samples) with its tag.
- *Drag on plot sets* can switch the drag to the baseline zones instead.
- Zoom in with the toolbar to pick frames precisely. The zoom is kept when a range
  changes. While the toolbar's zoom or pan tool is on, a drag zooms or pans
  instead of setting a range.
- *Good frames* shows how many good frames each range holds.

**3. Average.** **Average ticked ranges** averages the good frames of each ticked
row: mean I, error √(Σσ²)/N.
- Each range is written as `<sample><tag>_<serial1>.avg`, for example
  `SA2p2Mg65cRNA_peak1_00095.avg`, in the results folder.
- The header gives the data folder, the frame range, how many frames were
  averaged, which frames were left out, and the baseline parameters.
- The curves are drawn on the *Averaged curves* plot (buffers dashed).
- Subtract the buffer from the sample in the panel below the plot (step 6).

**4. Baseline correction (when the buffer level drifts).** Set two buffer zones,
one before and one after the peak(s). **Zones from buffer rows** copies the first
two buffer ranges. Then press **Fit baseline**.
- The drift is taken to be a scaling, as in MATLAB. A straight line
  area = a (k − J0) + b is fitted to the zones' integrals, with J0 the middle of
  zone 1, and frame k is scaled by 1/(1 + dSc·(k − J0)), with dSc = a/b.
- The plot shows the fit (dashed) and the corrected integrals (blue). The result
  line gives dSc, J0 and the drift in % over the run.
- **Apply baseline correction** (ticked by the fit) scales every frame before it
  is averaged, and is used in the UV overlay.
- Two departures from MATLAB:
  - the zones are found by frame number (MATLAB used array positions, which goes
    wrong once a frame is missing or rejected);
  - a falling baseline is corrected too (MATLAB ignored dSc < 0).

**5. Overlay on the UV elution profile.** **Load UV file(s)…** reads FPLC files:
the `.asc` export of UNICORN (every UV channel, e.g. UV1 260 nm and UV2 280 nm),
or plain x/y text or CSV. Several files can be loaded. **UV wavelength** (260 nm,
280 nm or all channels) chooses which curves are drawn. 260 nm is the one for RNA
and DNA. Single curves can still be ticked or unticked in the list.
- The *UV overlay* plot has UV on the left axis, the SAXS integral on the right
  axis (red), elution volume below and SAXS frame numbers along the top.
- Frames are placed at V = (k·period + delay)·flow/60, using **Flow rate**
  (mL/min), **Frame period** (s per frame) and **Delay** (s).
  **From file times** reads the period from the time stamps of the first and last
  frames (1.498 s on serial 95).
- **Align UV and SAXS at peak** sets the delay so that the two maxima fall on the
  same volume. Each maximum is looked for in the part of its plot that is on
  screen. Zoom in first if another peak (an injection spike, the void) is higher.
- **Title**, **Left label** and **Right label** change the plot's text. **Apply
  limits** sets the axis ranges typed below them (a min ≥ max leaves that axis
  automatic), and **Auto limits** returns to the full view. The toolbar's save
  button writes the figure.

**6. Background subtraction** (the panel below the *Averaged curves* plot):

    I_sub(q) = I_sample(q) − α·I_background(q) − β

- **Background** and **Sample** (side by side in one row) list the averages made
  in this session and the `.avg` files of the results folder.
- After **Average ticked ranges**, the first background and the first sample just
  averaged are chosen (otherwise the first `*_bkg1` and the first `*_peak1`). Either
  can be changed, and **…** picks any other 1-D file. The chosen background (dashed)
  and sample are drawn in the plot, also when they are files from elsewhere.
- α = 1 and β = 0 by default.
- **Subtract, save and plot** writes `<sample>_bsub.dat` to the results folder. The
  header names both files and gives α and β. The plot shows the subtracted curve
  (thick) **with its sample and background**, so the subtraction can be checked by eye
  — also after **Clear plot**. The errors add in quadrature, as in
  the Background Subtraction tab. The result is drawn as a thick line on the
  *Averaged curves* plot.
- Windows file names ignore case, so this file replaces a MATLAB
  `<sample>_Bsub.dat` of the same name in that folder.
- **Refresh list** reads the folder again. **Clear plot** removes the curves from
  the plot; the files are kept.

**7. Sample concentration from the UV profile.** Align the two profiles first
(step 5). Then type the sample's **Frames N** (for example 343 to 352) and press
**Estimate sample concentration**:
1. Each frame N is placed on the UV profile at its elution volume V(N).
2. The UV absorbance there is read, and the UV baseline (the mean UV over the
   buffer ranges) is subtracted.
3. The values are converted to mg/mL and averaged over the frames.

**From ranges table** copies the frames of the selected range row, or of the first
ticked Sample row. Dragging a Sample range on the plot fills them too. Every estimate
is added to the table and saved in `<sample>_<serial1>_concentration.csv` in the
results folder.

Conversion, with A in absorbance units over the cell's path length:

    c (µg/mL) = A / path (cm) × F

where F is the concentration that gives A = 1 over 1 cm. The defaults, all
editable in **OD → µg/mL (1 cm)**:

| Molecule | Wavelength | F (µg/mL per A, 1 cm) | A of 1 mg/mL (1 cm) |
|---|---|---|---|
| RNA | 260 nm | 40 | 25 |
| ssDNA | 260 nm | 33 | 30.3 |
| dsDNA | 260 nm | 50 | 20 |
| Protein | 280 nm | MW / ε280 × 1000 | ε280 / MW |
| Other | chosen UV wavelength | typed | — |

- Choosing the molecule fills in its coefficient and switches the UV curve to its
  wavelength.
- For a **protein**, type ε280 (M⁻¹cm⁻¹) and MW (Da), or paste the sequence and
  press **From sequence**. ε280 then follows Pace et al. (1995), as in ExPASy
  ProtParam: 5500 per Trp, 1490 per Tyr and 125 per cystine (untick *Cys pairs form
  disulfides* for reduced Cys). MW comes from the average residue masses.
- Example: lysozyme gives ε280 = 37970 M⁻¹cm⁻¹ and MW = 14313 Da, so F = 377 µg/mL
  per A280.
- Until ε280 and MW (or a typed coefficient) are given, a protein has no
  coefficient, and the estimate asks for one.
- **MW** also gives the result in µM, for any molecule.

**UV cell path**: 2 mm (ÄKTAmicro) by default. 5 mm, 10 mm or any other value can
be chosen. The result scales with 1/path.

Two values are reported:
- **c** is the method above: the sample as it passed the UV cell.
- **c capillary** is the concentration in the SAXS capillary. The SAXS peak is
  broader than the UV peak because the sample is smeared in the capillary, so
  there the peak concentration is lower and the tails higher.
  - Each frame's excess SAXS integral (the integral minus the buffer level: the
    baseline fit if there is one, otherwise the mean of the buffer ranges) is
    proportional to the concentration in the capillary.
  - It is scaled so that its integral over the **Peak window** (mL) equals the mass
    the UV gives over the same window. **From plot view** copies the volume range
    on screen; low ≥ high means the whole UV profile.
  - The scaled values are then averaged over frames N.
  - This assumes one species in the window (aggregates scatter more per mg).

*c or c capillary?* Both use the same UV calibration: coefficient, path length and
baseline. They describe different places.
- **c** is the sample as it passed the small UV cell, where the peak is sharp.
- **c capillary** is the concentration the SAXS frames were exposed to. The
  capillary smears the peak, so the mass is the same but spread over more frames:
  at the top of the peak c capillary is lower than c, and in the tails it is
  higher.
- Serial 95, N = 343–352: c = 0.674 mg/mL and c capillary = 0.422 mg/mL.

**For SAXS analysis (I(0) → MW, concentration series) use c capillary.** Using c
at the peak overestimates the concentration, so the MW comes out too low. c is
still useful to check the UV reading and the alignment.

What each value is sensitive to:
- **c** depends strongly on the alignment (delay), because the UV peak is narrow.
- **c capillary** hardly depends on the alignment. It needs one species in the
  peak window, a sensible SAXS buffer level and a sensible peak window.
- Both are too low when the UV detector saturates.

A warning is given when the UV goes above 2000 mAU, where UV detectors usually stop
being linear; c is then too low. On serial 95, the 260 nm profile flattens at about
3400 mAU, and the 280 nm profile peaks near 2960 mAU.

**Settings file.** **Save SEC settings…** writes the folders, serial1, q range,
cut-off, the ranges table, the baseline zones, the UV files and wavelength, flow,
period, delay, labels, limits and the concentration settings (molecule, coefficient, path, frames N) to `<sample>_<serial1>_secSAXS.json`. **Load SEC settings…**
restores all of these and reloads the IqArea_vs_N and UV files. It is the
counterpart of MATLAB's *Save/Load SEC-SAXS Meta-Results*. MATLAB's `.mat` files
are not read.

### TR-SAXS: stopped-flow time-resolved SAXS

A stopped-flow series repeats the same injection M times, each with its own
serial1, and takes N detector shots per injection (serial2 = 1 … N). Shot k has the
same reaction time in every injection, so the tab averages the M curves of each
shot after removing outliers, subtracts the buffer, and plots Rg and I(0) against
the reaction time. It replaces bioSAXSmat2's TRSAXS tab.

**1. Folders.** *Measurement folder…* sets `SAXS/Averaged` and `Processed/TR` below
it; both can be edited. The background file (a buffer `.avg` or `.dat`) is
subtracted from every averaged shot.

**2. TR data.** The sample name is picked from the names found in the data folder
(files `<sample>_<serial1>_<serial2>.dat`); typing it without the `S` works too.
*Serial1* takes the injections as in MATLAB (`35:46, 48:51, 55`; `a-b` also works;
empty = all; *All* fills in every serial1 of the sample). *Shots / injection* 0
means as many as there are files. *Find files* reports the injections, the shots
and any missing file.

**3. Timing.** Two clocks, both in ms from the detector trigger:

- **Detector**: shot k is exposed from (k−1)·period to (k−1)·period + exposure.
- **Stopped flow**: dead time = dead volume / flow rate (µL ÷ mL/s = ms) is the
  time the mixed sample takes to get from the mixer to the beam. With the extra
  delay and the injection duration, the age of the sample in the beam is:

  | Detector time t | Age of the sample in the beam |
  |---|---|
  | t < \|delay\| + dead | −50 ms: the beam still sees the previous injection |
  | t < \|delay\| + dead + duration | dead time (it is flowing, so always fresh) |
  | later (flow stopped) | dead + t − (\|delay\| + dead + duration) |

  The duration is counted from the arrival of the mixed sample in the beam, as in
  bioSAXSmat2's `mapTRtime1`.

The **reaction time** of a shot follows bioSAXSmat2's `mapTRtime`: it is the mean
of the ages at the start and the end of the exposure. Negative times are warnings:

- **−50 ms**: the X-ray exposure covers only the previous injection.
- **Between −50 ms and 0**: the exposure starts on the previous injection and ends on
  the new one ("partial"). Such a measurement is a mixture and of no use.
  - The shot table shows these rows in orange.
  - A warning under *First times* names the shots.
  - Change the extra delay, period or exposure until no shot is partial.
- **Dead time or more**: only the new injection, flowing or stopped.

Example: with dead time 2.25 ms (18 µL at 8 mL/s), delay 150 ms, 10 ms exposure and
a 50 ms period, the new injection arrives at 152.25 ms. Shot 4 (150–160 ms) is then
(−50 + 2.25) / 2 = −23.875 ms, a partial shot.

The dead time is recomputed from the dead volume and flow rate whenever either
changes. The dead time, the arrival and stop times, and the first 10 reaction times
update whenever a number changes. The *Timing scheme* plot shows the age against
detector time, the exposures and each shot's reaction time. The table below it lists
every shot: exposure window, reaction time and regime.

The **stopped-flow program** table (Phase1–4 × syringes 1–4, synchro, sample names)
is kept for the record and written into the results file. *Check flow speed*
computes each phase's speed = sum of the syringe volumes / phase time (µL/ms =
mL/s). *Use* copies a phase's speed and time into the flow rate and duration.

The default program:

| | Phase1 | Phase2 | Phase3 | Phase4 |
|---|---|---|---|---|
| Time (ms) | 1000 | 150 | 15 | 0 |
| Syr1, Syr2 (µL) | 0 | 0 | 0 | 0 |
| Syr3, Syr4 (µL) | 0 | 0 | 60 | 0 |
| Speed (mL/s) | 0 | 0 | 8 | 0 |

Phase3 is the injection, so *Use* starts at Phase3. The stopped-flow fields start at
dead volume 18 µL, flow rate 8 mL/s (dead time 2.25 ms), duration 15 ms and extra
delay 150 ms.

**4. Processing.** *Run TR-SAXS processing* goes through the shots in a worker
thread (*Stop* ends it after the current shot). For each shot k:

1. read `<sample>_<serial1>_<k>.dat` of every injection;
2. **remove outliers**, such as air bubbles or a failed injection, with the two-pass
   robust test of the batch tab (method, q range and thresholds as there; it needs
   at least 3 injections);
3. average: mean I, error sqrt(Σσ²)/M → `<sample>_<k>.avg` (the header lists the
   files used, the outliers removed and the reaction time);
4. subtract α × background → `<sample>_<k>_bsub.dat`;
5. if ticked, run ATSAS `autorg` to get Rg and I(0);
6. if ticked (the default), save the *Shot check* figure as
   `<sample>_<k>_check.png`.

`<sample>_Rg_rst.txt` lists, per shot, the file, shot number, reaction time, Rg,
RgErr, I0, I0Err, the number of curves used and the rejected serial1. Its header
holds the stopped-flow table, the timing, the serial numbers, the background, α
and the outlier settings. If an injection is rejected in more than 30 % of the
shots, a message names it, so it can be left out of the sequence.

**Plots.**

- *Rg / I(0)* against the reaction time (log axis optional) or the shot number.
  *Load results file…* plots a saved `_Rg_rst.txt`, also MATLAB's; MATLAB's file
  has no times, so they come from the timing settings.
- *I(q)* and *Kratky* show the shots coloured by shot number. A shot keeps its
  colour whatever else is shown. The row above each plot has these options; the
  two plots share them:
  - **Legend**: on or off; each entry reads `shot k (reaction time)`.
  - **Shots**: which shots to show, e.g. `1:5, 8, 12`; empty means all. *All*
    clears it, and *Every n* picks every n-th shot (always with the last one).
  - **Data**: background-subtracted (`_bsub.dat`) or averaged before subtraction
    (`.avg`).
- *Shot check* shows the M curves of one shot, with the outliers in red, and their
  average. The same figure is saved for every shot during processing.

**Differences from bioSAXSmat2.**

- Outliers are removed (MATLAB averaged every file).
- The error of the average is sqrt(Σσ²)/M. MATLAB used sqrt(Σ I²)/N: the
  intensities instead of the errors, divided by the number of shots.
- A missing file is skipped and reported (MATLAB stopped).
- There is no Word report; the results file is the record. The per-shot figures are
  PNG instead of MATLAB's JPG and show the injections, the outliers and the average.

**Settings file.** *Save TR settings…* writes the folders, background, sample,
serial numbers, shots, all timing values, the stopped-flow table, α, the outlier
and autorg settings and the notes to JSON; *Load TR settings…* restores them.

## For a future session picking this up

Read `PROGRESS.md` first: it records the decisions, what has been verified on real
data, and the open plans. The MATLAB sources are in the
sibling folders (`../bioSAXSproc`, `../SAXSLee`, `../CMS_SAXS`). Keep the processing
code Qt-free and covered by tests; GUI tests run offscreen.
