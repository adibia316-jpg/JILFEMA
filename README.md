# ⚗️ JILFEMA

Version 1.0.36 fixes feature-table processing in sessions started by the launcher, including the error “daemonic processes are not allowed to have children”. Read the [processing fix](docs/feature-processing-1.0.36.md), [MS/MS review](docs/library-review-1.0.35.md) and [change history](CHANGELOG.md). The launchers use a tested set of package constraints with Python 3.12.

**Before sharing a project**, inspect sample names, file information and notes. Older projects can include saved online credentials. Replace any key exposed by a previously shared archive.

Offline statistics for **chemical analysis**, with general statistics and a flexible chart builder.
Calculations run on your own computer. Optional online searches send only the inputs you explicitly submit; source references remain available.

![Calibration](docs/calibration.png)

## Focused GitHub checks

In **Actions → Tests → Run workflow**, choose **Linux and Windows** and **600 DPI and quantification** for focused export/processing checks, or **Quantification regression only** for a narrow arithmetic/safeguard follow-up. These profiles skip auxiliary launcher/legacy jobs to conserve minutes; the full/other profiles retain those checks. See [the recorded 1.0.31 CI results](docs/chart-export-600dpi-1.0.31.md#github-actions-follow-up--2-december-2026). No scheduled run is added.

## Quantification processing review

The 1.0.31 update also adds analyte-level low-IS flags, explicit unusable-blank handling and injection-preserving result matrices. See the [workflow notes](docs/chart-export-600dpi-1.0.31.md) before reporting corrected concentrations. Raw before-blank values remain available.

## Print-resolution chart export

Choose **Export chart → 600 DPI**, set the physical size and prepare the image. Compact MS charts, gallery ZIPs, EICs, TP pathways and report chart images have matching controls. See [the export review](docs/chart-export-600dpi-1.0.31.md) for sizing, renderer requirements, limits and verification.

## Existing-workflow quality update

See [the 1.0.30 review](docs/existing-workflow-quality-1.0.30.md) for integration-boundary fixes, dose-response input checks and recoverable interface errors.

## Numerical and TP review

See [the cross-section review](docs/analysis-and-tp-review-1.0.29.md) for corrected numerical edge cases, TP input scope, verification and remaining limits. [Published open-tool references](docs/published-tools-review-1.0.29.md) distinguish external software from installed engines.

## Workflow navigation and validation update

Choose a **Workflow** in the sidebar, then an **Analysis** within it. The home screen provides shortcuts for target, suspect/non-target, and cyanobacteria ecotoxicity work. Related statistics, method-development,
chemical/biological analysis, and reporting tools are grouped together; page names and help shortcuts remain
compatible. Multivariate analysis now runs only the selected view, with clustering and its heatmap together.
Excel worksheet selection remains available after loading. Save edits before switching worksheets.

Calibration explicitly parses exclusion flags and refuses blank correction without a usable blank. PLS uses
training-fold preprocessing, optional group-held-out validation, original complete rows, and component limits
based on training size. See **Help → Multivariate** and **Calibration & validation** for details and limitations.

## Interactive mass-spectrometry review

The chromatogram workspace supports desktop double-click peak selection with an adjacent fragment-evidence pane.
Follow the selected RT or use a peak-apex average, inspect each function/collision energy, and send the selected peak
to formula/library/candidate review. Standard single-click selection is also available, including on tablets.

Target data review offers four linked panels or an expanded peak-and-calibration layout. Instrument sequence imports
now preview matching metadata, validate ambiguous entries and handle Windows paths on other operating systems.
Compound-list imports have explicit retention-time units. See in-app Help → MS identification for acquisition limits,
scan-time behaviour, candidate evidence and detailed import instructions.

## Optional interface without Streamlit

Run `start_windows_workbench.bat` (or `python workbench.py`) for a small local validation interface with CSV preview, nested PLS, calibrated PCA, charts and downloadable review records. It uses the existing free dependencies and local assets. The complete MS/ecotoxicology application remains available through `start_windows.bat`. See [the update and its limitations](docs/validation-1.0.25.md).

## Prediction reliability review

The local prediction workflow now offers optional assumption checks and an independent comparison with your measured endpoints. Measurements are removed from model inputs before scoring predictions, so measured overrides cannot produce circular perfect agreement. TRIDENT is available as an external reference, with no bundled model or implied API connection. See [scope and verification](docs/prediction-review-and-mac-1.0.28.md).

## Projects and observation review

Start a named project (automatic Project 1, 2, 3 names are available), choose a local save folder and return to independent MS/ecotox inputs. Experimental ECx fitting supports reversible observation exclusions with required reasons. The approved badge and text labels adapt to smaller windows. See [what changed and practical limits](docs/projects-and-observation-review-1.0.27.md).

## Experimental ecotox workbooks

Dose-response now supports one compound per worksheet, a sheet panel, copying settings to a chosen subset, and independent edits after copying. Workbook data/settings/results travel with projects. Desktop uploads are configured at 30 GiB; large tables can use chunked local CSV export. Format, memory and project limits remain separate. See [workflow and limits](docs/workbook-ecotox-1.0.26.md).

## Updates

See [CHANGELOG.md](CHANGELOG.md) for release history and the in-app Help for workflow instructions.

## Getting started

1. Install **Python 3.10 or newer** (Python 3.12 is recommended and tested in CI) from <https://www.python.org/downloads/>
   (on Windows, tick *"Add Python to PATH"* during installation).
2. Double-click the launcher:
   - **Windows:** `start_windows.bat`
   - **macOS:** `start_mac.command`. The first time, macOS may say it is from an unidentified developer:
     right-click (or Control-click) the file → **Open** → **Open**. After that, a double-click is enough.
     If it says "permission denied", run `chmod +x start_mac.command` once in Terminal.
   - **Linux:** `start_mac_linux.sh` (or run `./start_mac_linux.sh` in a terminal)
3. JILFEMA opens in your web browser at `http://localhost:8501`.

The first launch downloads the required packages (internet needed once); they are updated automatically when a new
JILFEMA version changes `requirements.txt`. After that, JILFEMA works completely offline.

**Desktop app (own window, no Python needed):** install `JILFEMA-Setup-<version>.exe` (Windows) or open
`JILFEMA-<version>-x64.dmg` (Mac) and drag JILFEMA to Applications. The `x64` Mac version runs on Intel Macs and,
through Apple's built-in Rosetta 2, on Apple-silicon Macs (M1–M4); a native `arm64` version is built when GitHub has
an Apple-silicon machine free. The
installers are built by GitHub (*Actions → Desktop installers → Run workflow*, or a version tag such as `v1.0.0`,
which attaches them to a release with SHA-256 checksums). JILFEMA then opens in its own window from the desktop icon;
its menu has **Open in web browser**, and the Start menu also has *JILFEMA (in web browser)*. The browser version in
this zip keeps working as before: both run the same code. The installers are not code-signed: Windows shows
"unknown publisher" (*More info → Run anyway*), and on a Mac right-click → **Open** the first time.

**Windows Smart App Control / "app blocked":** Windows 11's Smart App Control blocks program files that are not
digitally signed. The scientific Python packages contain such files, so the browser version may stop with an
import error (e.g. in statsmodels), and the unsigned desktop installer may be blocked too. The launcher recognises
this and explains it. Options:
- **`start_windows_webassembly.bat`**: JILFEMA runs inside Edge or Chrome (WebAssembly), which Smart App Control
  does not block. It is slower and has no vendor converters, AI or parallel processing; it works offline after the
  first start.
- Turn Smart App Control off (*Windows Security → App & browser control → Smart App Control settings*). On some
  Windows versions it can only be switched on again by reinstalling Windows; on a managed computer, ask IT.
- Before unzipping, right-click the zip → *Properties* → tick **Unblock**, so the launchers are not marked as
  downloaded from the internet.
- A permanent fix is code-signing the installer and its files (planned before publishing).

If a package is merely damaged (an interrupted first install), the launcher now reinstalls it by itself.

**Security:**
- JILFEMA runs only on your computer. The server listens on 127.0.0.1 (never on the network), on a free port,
  with a new random access key at every start; a page opened without the key shows "Access denied".
- No usage statistics are sent.
- Optional compound/property/evidence searches send the identities or structures you explicitly submit to the selected provider. OECD QSAR Toolbox requests can use your configured local service. References and evidence types remain recorded.
- Other online operations you can start include installing or updating the packages (PyPI, HTTPS), downloading
  a free spectral library (HTTPS, approved sites only, size-limited, recorded with its SHA-256 checksum in
  `~/.jilfema/online_log.txt`), the optional chart-image engine, or the tablet version's first start. Downloaded
  files are never run as programs.
- Details: `jilfema/security.py` and `launch.py`; `tests/test_security.py` checks the rules.

**Help inside JILFEMA:** open **❓ Help** (in the Help & guidance workflow) and choose what you want in the drop-down:
- **💬 Chat & suggestions**, an offline assistant. It runs on your computer from JILFEMA's own help; it is not an
  AI service and sends nothing. It:
  - answers *how do I…* questions, with buttons to the right page;
  - suggests **what to try** when something does not work (EC50 fit fails, R² low, wide CI, outliers…);
  - goes through workflows step by step (type *next*);
  - looks at the columns of your loaded data to suggest analyses, the **best chart**, and the right
    **statistical test** (it checks normality and equal variances in your groups);
  - **remembers your questions** in `~/.jilfema/assistant_memory.json` on your computer only, to suggest related
    topics. This can be switched off, and *Forget my questions* deletes them.
  - When it has no answer, it writes the question for you to **copy and ask online**. That text describes your
    columns but never includes your values.
  - **🧠 JILFEMA AI** (optional, on computers): a language model that runs on your computer and writes the
    answers in its own words, grounded in JILFEMA's help and a summary of your data (column names, types, ranges).
    - Nothing is sent anywhere. It runs on llama.cpp (llama-cpp-python, MIT); the desktop app includes it, and in
      the browser version *Install the AI engine* installs it once.
    - Models (open licences that allow commercial use) are downloaded once from Hugging Face, with the size and
      SHA-256 checksum checked:
      - Qwen2.5 1.5B (default, 1.1 GB, Apache-2.0);
      - Phi-3 mini (2.4 GB, MIT);
      - Qwen2.5 7B (4.7 GB, needs 8 GB+ memory);
      - Qwen2.5 0.5B (0.4 GB).
    - Answers can be wrong: the help passage it used is shown under each answer.
- **🔎 Quick search** in your own words.
- **❔ Questions & what to try**: FAQ and troubleshooting.
- Read how to use every module, with step-by-step workflows (identify an unknown peak, find transformation
  products, EC50 and PNEC, method validation…).
- See **demo charts** for each section, and load the matching example data with one click.
- Download the whole help as Word.
- Every page also has a **❓ How to use this page** panel at the top.

**Projects, methods text and activity log:**
- **Projects:** sidebar → *💼 Project (save / open)* saves the data, all page settings, the report and the activity
  log in one `.jilfema` file, to continue later or on another computer. The file holds JSON only and is checked
  when opened. On a computer the session is also autosaved, and *Restore the last session* brings it back.
- **Methods paragraph:** *📄 Report → ✍️ Write the methods paragraph* drafts the statistical-analysis text and its
  references from what was used.
- **Activity log:** *📄 Report → 🧾 Activity log* records data loaded (SHA-256 checksum), pages, report items,
  downloads and software versions, and can be added to the report.

**Missing values and values below the LOQ:** leave cells empty when there is no measurement (codes such as `NA`,
`n.a.`, `-` are made empty on loading). Each analysis uses the rows complete in its columns and says how many it left
out. Values below the limit (`<0.5`, `n.d.`) are kept as such. If the data have gaps or below-limit values, **🏠 Data
→ 🧩 Missing and below-LOQ values** gives:
- an overview and a map of the gaps;
- ROS and Kaplan-Meier statistics for below-limit data (Helsel 2012);
- conversion to new numeric columns (ROS values, LOQ/2, …);
- filling in empty cells (iterative PCA, nearest neighbours, median), also offered in Multivariate;
- **multiple imputation (MICE)**, like the R package mice:
  - missing-data patterns (as `md.pattern`) and **Little's MCAR test**;
  - m imputations by chained equations with predictive mean matching (mice's algorithm: Bayesian regression
    draw and 5 donors), with convergence and observed-vs-imputed plots. About 0.3 s for 300 rows × 8 columns
    with m = 20.
  - Predictive mean matching only uses observed values, so when the gaps lie mostly at one end of the range the
    estimates are pulled slightly toward the middle. This is a known limit of the method, also in R mice.
  - means and regressions pooled with **Rubin's rules** (Barnard-Rubin degrees of freedom, fraction of missing
    information), compared with complete rows;
  - all imputed copies downloadable (long format).
  - Checks: Little's test equals R naniar on `airquality` (χ² 35.1, df 14, p 0.00142), and the patterns equal
    mice's `md.pattern`.

Nothing changes for complete data.

**Charts and reports:** every chart has **✏️ Edit chart**: title, axis titles, axis ranges, log axes, fonts,
legend and height. Calibration, standard addition and regression charts can show the **equation and R²** on the
chart, above it or in the legend. In **📄 Report** you can edit tables and charts, and **preview** the PDF pages
or the whole document before downloading.

**Switching pages:** loaded files, results and the settings of every page are kept while the browser tab is open.
You can leave MS identification for Ecotoxicology (or any other page) and come back where you were.

**User manual:** [docs/JILFEMA_user_manual.docx](docs/JILFEMA_user_manual.docx) — the whole in-app help (every
page, workflows, what to try when something does not work, FAQ) as one Word document.

Both the user manual and the validation guide are **inside JILFEMA**:
- *❓ Help → 📚 Browse → 📘 Validation guide (full text)* shows the guide;
- the chat assistant and JILFEMA AI answer from both documents;
- Help offers each as a Word download, also on a tablet.

After changing the guide (`docs/source/make_guide.js`, built with `node docs/source/make_guide.js
docs/JILFEMA_validation_guide.docx`), run `python tools/guide_to_text.py`. A test checks that the two match.

**Using JILFEMA for publications:** see [docs/JILFEMA_validation_guide.docx](docs/JILFEMA_validation_guide.docx)
for step-by-step validation (version records, built-in verification tests, cross-checks with independent software,
data integrity) and how to report and cite the analyses.

**Manual install:** `pip install -r requirements.txt`, then `streamlit run app.py`.

**Tablets and phones (Android, iPad, Chromebook):** the [`tablet/`](tablet/README.md) folder holds a version that
runs entirely inside the browser of the device (no Python installation, no computer, offline after the first
start). See [tablet/README.md](tablet/README.md) for what differs and how to install it.

## Modules

| Module | What it does |
|---|---|
| **Data** | Load CSV / Excel (several sheets), edit or paste data, try 24 example datasets; **instrument files** read directly: plate-reader exports (Tecan, BMG, BioTek, SoftMax: plate blocks, well lists, kinetics; sent straight to the 96-well plate test) and ICP-MS / GC-MS / LC-MS quantitation reports with several header rows |
| **Descriptive statistics** | Mean, SD, RSD %, confidence intervals, quartiles, skewness, normality; grouped; histograms and Q-Q plots |
| **Hypothesis tests** | One-sample t-test against a certified value; two-sample (Welch/Student), paired t-test with Bland-Altman plot; F-test; one- and two-way ANOVA with Tukey HSD; Mann-Whitney, Kruskal-Wallis, Wilcoxon; normality and equal-variance checks; Grubbs and Dixon Q outlier tests |
| **Correlation & regression** | Pearson/Spearman/Kendall matrix with p-values; polynomial and log regression with confidence bands; multiple regression with VIF |
| **Calibration & validation** | Linear or quadratic calibration, weighting (1/x, 1/x², 1/y, 1/y²), through-origin option; LOD/LOQ; lack-of-fit and Mandel tests; residual and back-calculated accuracy plots; quantifying unknowns with 95 % CI; standard addition; recovery, repeatability and intermediate precision; **measurement uncertainty** (Nordtest top-down; GUM budget with Monte Carlo, equal to Eurachem CG4 A1); **proficiency tests** (ISO 13528 Algorithm A, z, z′, ζ, Eₙ) and **precision experiments** (ISO 5725-2 r, R, Mandel h/k, Cochran); a **calibration panel** (standards, blanks, QCs and samples in one table; reference standard only or ratio to an internal standard; blank subtraction for all rows or row by row; result added to the data) — also in Ecotoxicology, the algae growth test, the 96-well plate and Water quality |
| **Design of experiments** | Six sections — see *Design of experiments in detail* below |
| **Multivariate (chemometrics)** | PCA (scree, scores, loadings, biplot); hierarchical clustering with dendrogram; clustered heatmap; PLS regression with cross-validation and VIP scores; autoscale/Pareto/centring and log pre-processing |
| **Fate & toxicity prediction** | EPI Suite / ECOSAR-style screening for a list of compounds: log Kow, solubility, log D, Koc, BCF, acute fish / Daphnia / algae toxicity (narcosis QSARs), biodegradation alerts, GHS class, PBT screening, PNEC; measured values replace estimates (part of *Ecotoxicology*) |
| **Algae & cyanobacteria growth (OECD 201)** | Cell calibration of OD / chlorophyll fluorescence / particle counts against counted cells (linear, quadratic, log-log; Mandel test, LOD/LOQ), growth rates, yield, inhibition and the OECD 201 validity criteria, sent to Dose-response for ErC10/ErC50 (part of *Ecotoxicology*) |
| **Kinetics & degradation** | Zero-, first- and second-order fits with DT50/DT90; consecutive parent → transformation-product model (k1, k2, formation fraction, time of TP maximum) |
| **Water quality** | Nutrients, organic load and anions in (waste)water: data checks, discharge-limit compliance, trends over time, treatment performance — see below |
| **Ecotoxicology** | EC10/EC50, NOEC/LOEC, SSD and HC5, PNEC, risk quotients and mixtures, EU EQS compliance, survival over time (Kaplan-Meier, LT50, LC50(t), GUTS-RED SD/IT) — see below |
| **MS identification** | LC-HRMS files (mzML, mzXML, MGF, MSP; Waters, Thermo, Agilent via converters): **interactive chromatogram workspace** (hover shows m/z, click opens the spectrum and fragments, 2D map, overlay, every acquisition function), viewer, XICs, MS/MS, formula calculator; **quantitation batch** (hundreds of files × 50+ compounds, full scan, MS/MS or triple-quad MRM/SIR, Gaussian/EMG peak fits, batches saved in the project, in-house library from your standards, EICs printed one per page, in grids or overlays, standards/QCs/blanks/samples, internal standard per injection and compound, weighted calibration, workspace with sample list, analyte and internal-standard peaks and calibration curve, results matrix, Excel export); **non-target screening of many samples** (from a folder, in parallel; feature detection, RT alignment, gap filling, blank/QC filters, PCA, volcano, database and library annotation with evidence scores and confidence levels) — see below |
| **Sequences & phylogeny** | DNA/RNA/protein sequences (FASTA, GenBank, …): checks, alignment, identity and distance heat maps, neighbour-joining/UPGMA trees with bootstrap, drawing tree files from IQ-TREE/MEGA, identification against a reference set, alpha/beta diversity with PCoA and PERMANOVA, clustered heat maps of OTU/ASV, expression or concentration tables — see below |
| **Mixed models & GLMs** | Linear mixed models for repeated measures and grouped data (random intercept and slope, ICC, likelihood-ratio test of the random effect); GLMs for counts (Poisson, negative binomial with offset), proportions (binomial) and skewed data (Gamma), with rate/odds ratios and over-dispersion checks. Agree with R lme4, glm and MASS |
| **Power & sample size** | Sample size or power for t-tests, ANOVA, proportions and correlations (as G*Power); minimum detectable difference of a NOEC (Dunnett) design; expected EC50 precision of a planned design by simulation |
| **Chart gallery** | Every chart of the session in one place: open each in its own browser tab, preview and download each at its own size and format (PNG, SVG, PDF, JPEG, HTML), all as a ZIP, merge charts into one figure |
| **Templates & batch** | Save a page's settings as a reusable template; batch dose-response (EC50 per compound/species/file) and batch calibration (all analytes and samples, LOD/LOQ, CIs) |
| **QC control charts** | Shewhart / Levey-Jennings and moving-range charts with Westgard rules (1-3s, 2-2s, R-4s, 4-1s, 10x) |
| **Spatial analysis** | Maps of sampling sites (offline, optional street map), Getis-Ord Gi* hot and cold spots, global and local Moran's I (LISA clusters and outliers), IDW interpolation with cross-validation; GeoJSON boundaries. Equal to PySAL |
| **Chart builder** | **Choose the columns** used by every chart; *Compare columns*: overlay, scaled overlay, pairwise scatter, correlation, or two columns coloured by a third, with columns hidden and shown again in one click. *General:* scatter, line, bar ± error, box, violin, strip, histogram, density, pie, bubble, scatter matrix, 3D, heatmap, parallel coordinates. *Chemistry:* spectrum/chromatogram with smoothing, normalisation and peak picking; stacked overlays; mass-spectrum stick plot with mirror comparison; ternary diagram; dose-response (EC50) and titration endpoint; receptor occupancy & response (Black-Leff operational model: EC50 vs Kd, response vs occupancy). *Scatter + fit statistics:* cross plots (predicted vs measured with 1:1 line, R², RMSE, bias) and log-log fits (slope/elasticity), coloured by group. *R-style options:* switch the same columns between box, violin, raincloud, ridgeline, bar/dots ± error, ECDF and histogram; ggpubr p-value brackets; ggstatsplot-style group and correlation plots with the statistics in the subtitle; ggrepel labels; annotated heat maps (ComplexHeatmap); networks (ggraph); Sankey/alluvial; ggplot2, ggpubr, cowplot, hrbrthemes and ggthemes styles; viridis, Brewer, ggsci and Okabe-Ito palettes; base-R cex/pch/lwd/lty; facet_wrap with free scales; panel composer with A, B, C labels (patchwork/cowplot); export at a fixed size in cm and dpi |

**Languages:** choose the language at the top of the sidebar (🌐): English, 简体中文, हिन्दी, Español, Français,
العربية, বাংলা, Português, Русский, اردو, Bahasa Indonesia, Deutsch, 日本語, Türkçe, Kiswahili, Hausa, Yorùbá, Igbo,
and an Abua template. Menus, page names, buttons and titles are translated, the AI assistant answers in that language,
and results are identical in every language. Hausa, Yorùbá and Igbo are drafts for native speakers to check;
*❓ Help → 🌐 Translations* collects the texts on screen and gives a file to translate.

**JILFEMA AI extras:** *🧠 Explain* under charts, tables and report items; *🪄 I can set this up* in the chat
proposes a page and settings from a request in your own words.

## Saving and reporting results

- **Charts:** save any chart as PNG, SVG, JPEG or WebP with the camera icon on the chart (format and
  resolution under *Plot settings* in the sidebar).
- **Tables:** every results table has **Download table (CSV)** and **Download Excel** buttons. Experimental
  designs download as Excel run sheets ready to fill in.
- **Reports:** click **➕ Add table to report** or **➕ Add chart to report** under any result. The **📄 Report**
  page collects them: add a title, author, summary, headings, text sections and a comment on each item,
  reorder or remove items, then **Build report files** to download:
  - **Word (.docx)** — numbered tables and figures with captions, ready to edit
  - **PDF** — A4 portrait or landscape, page numbers
  - **Excel (.xlsx)** — each table on its own sheet, a contents sheet, the dataset and a sheet of charts
  - **HTML** — a single file with interactive charts that opens in any browser and can be printed to PDF

Chart images in Word, PDF and Excel are drawn with Google Chrome or Microsoft Edge, which most computers
already have. If neither is installed, the Report page offers a one-time download of a private copy
(about 150 MB, needs internet); the HTML report never needs it.

![Report page](docs/report_page.png)

## MS identification (LC-HRMS)

The tools are grouped in three steps — **1 · Open & look at the data**, **2 · Quantify target compounds**,
**3 · Identify unknowns & suspects** — with one line under each tool saying what it does. Everything runs offline;
optional online look-ups are off until switched on (sidebar → ⚙️ Online services).

**New in this version (mass accuracy, peak quality, retention times):**
- **🎯 Mass accuracy** of every peak (intensity-weighted over the whole peak, with the scan-to-scan spread and
  trend), reports per compound and injection, a drift model (error vs m/z, RT, intensity) and **m/z
  recalibration** from known compounds (constant, linear in m/z, or in m/z and RT; robust, leave-one-out error).
- **📐 Peak quality**: FWHM, width at 5 %, USP tailing, asymmetry, plate number, resolution and peak purity with
  system-suitability limits (USP <621> / Ph. Eur. 2.2.46).
- **⏱️ Retention-time prediction** (QSRR) trained on your standards (logP, ridge on RDKit descriptors or random
  forest; cross-validated), used as evidence when ranking candidates, plus **projection** of retention times from
  another system (after PredRet).
- **🌐 Online candidates** (optional): PubChem, US EPA CompTox (own key) and MassBank for the top formulas of a peak.
- **📋 Data review** like vendor quantitation software (compound list, sample results with status and Excluded
  boxes, movable / resizable / minimisable windows for quan peak, internal standard, confirming ions, ion overlay
  and calibration), **blank subtraction** (per batch, compound and injection), **calibrate with** the IS ratio
  or the reference standard only, auto and manual integration, up to 5 confirming ions with Confirm ✓/✗,
  **QA/QC rules**,
  limit exceedances, group totals (ΣPFAS) and a re-injection list; **method comparison** (Passing–Bablok, Deming,
  Bland–Altman, TOST) under Calibration & validation.
- **Wastewater metabolites** (after Meyer, Stravs & Hollender 2024): metabolite suspect lists for many parents, RT plausibility from log D, internal standards chosen by relative recovery, wastewater-based epidemiology (loads, consumption, metabolite / parent ratios); **🌐 complete any compound from PubChem / MassBank**.
- **📋 Compound property table** for a list of compounds (ESI, use, CAS, masses, solubility, pKa, speciation, log Kow, log D, quantifier / qualifier ions, optional 2D structures) → Excel, Word, PDF, PNG.
- Instrument presets for non-target screening (Orbitrap, Q-TOF, HPLC, trace levels).
- Methods from **Bioconductor** packages, re-implemented: QC-based drift and batch correction (statTarget/pmp),
  moderated t-test (limma), PLS-DA/OPLS-DA with VIP and permutations (ropls), precursor purity (msPurity),
  settings estimated from the data (AutoTuner/IPO), run quality metrics (MsQuality), wavelet peak picking
  (MassSpecWavelet), missing-value imputation (impute, imputeLCMD, missForest, MAI), notame QC metrics, MassQL
  fragment search (SpectraQL), combining feature tables (metabCombiner), PQN/glog/outliers/feature selection
  (POMA, structToolbox), structure similarity (ChemmineR), GC-MS retention indices and SIM ions (SIMAT), consensus
  spectra (Spectra) and MassBank records (MsBackendMassbank).
- **🔗 Ion identity** (adducts, losses, dimers, isotopes → neutral mass), **🕸️ molecular networking** of MS/MS
  spectra (GNPS-style), and **⚖️ comparison** with MZmine / MS-DIAL / XCMS feature tables and vendor quantitation
  reports.

| Function | What it does |
|---|---|
| **Import & convert files** | Open **mzML, mzXML, MGF, MSP** and CSV peak lists (also `.gz`), by upload or by file path. **Vendor raw data opens directly**: give the path of a Waters MassLynx `.raw` folder, a Thermo Xcalibur `.raw` file or an Agilent MassHunter `.d` folder (also Sciex `.wiff`, Bruker `.d`). Waters full-scan and MSᴱ functions are **decoded directly** (each function verified against the TIC stored by MassLynx and refused if they disagree); other data and modes are converted in the background with the free converters below and cached. **Convert / export** writes any loaded file to mzML, MGF, MSP or CSV, filtered by MS level, polarity and retention time |
| **Data viewer** | File summary and **acquisition modes** found in the file; TIC/BPC; extracted-ion chromatograms with a tolerance in **ppm, mDa or Da** (or from a formula and adduct); MSᴱ functions; MS1 spectra by retention time; MS/MS precursor table and spectra; stick plots with peak labels; **mirror plots** with **spectral entropy similarity** (Li et al. 2021) and cosine score; peak lists |
| **Peak explorer (click a peak)** | Click a peak in the chromatogram and an ion in its spectrum. The peak is broken down into its **fragments in every acquisition function** of the file (DDA, PRM/ToF-MRM, DIA, MSᴱ/All-ions high energy at each collision energy, MRM transitions), its **co-eluting MS1 ions** (isotopes, adducts, in-source fragments). JILFEMA suggests a **quantifier and qualifiers** with ion-ratio windows (SANTE/11312/2021, EU 2021/808, 2002/657/EC) and predicts **formulas with probabilities** (exact mass, isotope pattern, fragment sub-formulas, adduct partners, Seven Golden Rules). It then ranks **candidate compounds with probabilities** from compound lists (built-in example suspects, PubChemLite, NORMAN SusDat, CompTox or your own), with **in-silico fragmentation** of each structure (MetFrag-style, RDKit), library matches and reference counts, and draws the structure and its fragments |
| **Transformation products & metabolites** | Predicts TPs of a parent (name, SMILES or formula) with JILFEMA's reaction rules for metabolism (phase I + II), microbial biodegradation, or hydrolysis/dehalogenation (after SyGMa, enviPath/EAWAG-BBD and BioTransformer). It draws the **pathway with structures and arrows**, lists TPs with likelihoods and m/z, saves them as a suspect list, and **searches the loaded LC-MS files** for them (results open in the Peak explorer) |
| **Fragments of a peak** | For one chromatographic peak: finds its fragment scans (DDA, PRM/ToF-MRM, DIA window, or MSᴱ/All-Ions high energy), plots the chromatograms of **3 or more fragments** with the precursor, scores **co-elution** (Pearson r, apex shift), annotates fragment **sub-formulas** of the precursor and **neutral losses**, and shows the fragment spectrum at the apex |
| **Spectral library search** | Search MS/MS spectra (DDA, PRM, or the fragment spectrum of an MSᴱ/DIA peak) in **MassBank, MoNA, GNPS**, in-house libraries or your **licensed NIST MS/MS library exported to MSP** — imported once, searched offline with weighted spectral entropy or cosine; hit table, mirror plots, and a batch search of every MS/MS spectrum in a file |
| **MRM / SIR quantification** | Q1/Q3 transition and SIR/SIM chromatograms, integration per compound (area, height, apex, FWHM, S/N), **qualifier/quantifier ion ratios**, batch areas over all loaded injections, sent straight to *Calibration & validation* |
| **Formula calculator** | **Formula → m/z** for 18 positive/negative adducts, RDBE, isotope pattern at nominal, QTof, Orbitrap or fine-structure resolution. **m/z → formula** with element-range presets (metabolites, pharmaceuticals, pesticides & contaminants, PFAS), the **Seven Golden Rules** filter (with a relaxed mode for PFAS and organochlorines) and isotope-pattern scoring. **Mass difference** explained by 26 common (bio)transformations and 23 neutral losses |
| **Mass defect & homologues** | **Kendrick mass defect** plots (CF₂ for PFAS, CH₂, C₂H₄O, …) with automatic **homologous-series** detection, and the **mass defect filter** (Zhang et al. 2003) for metabolites and transformation products |

**Acquisition modes.** JILFEMA recognises the mode of every function in a file and points to the right tool:

| Mode | Instruments (examples) | In JILFEMA |
|---|---|---|
| Full-scan MS, centroid or continuum | Waters QTof/Xevo G2/G3, Agilent 6500 Q-TOF, Orbitrap | Data viewer (TIC, XIC, spectra) |
| MSᴱ / All Ions / AIF | Waters MSᴱ, Agilent All Ions, Thermo AIF | Data viewer; *Fragments of a peak* (high-energy scans) |
| DDA | Waters Fast DDA, Agilent Auto MS/MS, Thermo ddMS² | Precursor table; *Fragments of a peak*; mirror plots |
| Targeted MS/MS (PRM, ToF-MRM) | Waters ToF-MRM, Agilent Targeted MS/MS, Thermo PRM | *Fragments of a peak* (product-ion chromatograms) |
| DIA / SWATH | Sciex SWATH, Agilent/Thermo DIA, Waters SONAR | *Fragments of a peak* (fragments from the window containing the precursor) |
| MRM / SRM | Waters Xevo TQ, Agilent 6400, Sciex QTRAP | *MRM / SIR quantification* |
| SIR / SIM | Waters SIR, Agilent SIM | *MRM / SIR quantification* |

Waters functions that store precursor or transition information this reader does not decode (DDA MS/MS, MRM,
SIR) are converted with msconvert automatically; full-scan and MSᴱ functions are read directly.

**Large files.** mzML/mzXML files over 300 MB are *indexed* rather than loaded: the first opening reads the
file once (about 40 s for a 2 GB run) and saves a compact index, after which the file opens in under a second
and uses a few hundred MB of memory instead of several GB. Chromatograms and quick XICs come from the index;
full spectra are read from disk when viewed; an *exact XIC* option reads every scan. Exports of large files are
written straight to disk.

**Waters quick look.** For a MassLynx `.raw` folder, JILFEMA shows the run header, method settings per
function (low/high collision energy, scan time, mass range), scan counts, the TIC of every function and the
analog channels (pressure, temperatures, PDA wavelengths) directly — no conversion needed.

**Converting vendor files.** Vendor formats are closed; their reading libraries cannot be shipped with
JILFEMA. Install one of these free tools and JILFEMA finds and runs it:

- **ProteoWizard** (includes `msconvert`, <https://proteowizard.sourceforge.io>) — Waters, Thermo, Agilent,
  Sciex, Bruker; Windows (on Mac/Linux via its Docker image).
- **ThermoRawFileParser** — Thermo `.raw` on Windows, Mac and Linux.

Masses use NIST isotope data; formula filtering follows Kind & Fiehn (2007), *BMC Bioinformatics* 8:105.
File reading uses pyteomics; mzML writing uses psims.

## Sequences & phylogeny

One page with a drop-down of functions, for marker-gene sequences (16S/18S rRNA, ITS, COI, rbcL …), genes or
proteins, and for abundance tables. Needs Biopython (installed with the requirements; also included in the
desktop app and the tablet version).

| Function | What it does |
|---|---|
| **Sequences (load & check)** | FASTA, GenBank, EMBL, Clustal, PHYLIP or pasted text; DNA/RNA/protein recognised; length, GC %, ambiguous bases (N), gaps, duplicates; a simulated example set |
| **Alignment** | Pairwise alignments with free end gaps joined into a multiple alignment (centre-star); MAFFT, MUSCLE or Clustal Omega are used instead when installed; coloured alignment view, conserved and variable sites; download as FASTA |
| **Identity / distance heat map** | % identity or distances (p, Jukes-Cantor, Kimura 2-parameter; protein p and Poisson), clustered heat map, download as Excel |
| **Phylogenetic tree** | Neighbour-joining or UPGMA, bootstrap support (column resampling), midpoint or outgroup rooting, tree with support values and scale bar, Newick file for iTOL, FigTree, MEGA or R (ape/ggtree) |
| **Identify sequences** | Unknowns against your reference set (or a FASTA exported from SILVA, NCBI, UNITE…): best hits with % identity and coverage; species/genus thresholds of 98.7 % and 94.5 % for 16S (Yarza et al. 2014) as a guide |
| **Draw a tree file** | Trees from IQ-TREE, RAxML-NG, MEGA, FigTree, MrBayes (Newick, Nexus, phyloXML; read with Bio.Phylo): support values (bootstrap, UFBoot, posterior), midpoint/outgroup rooting, tips coloured by a column of the data table |
| **Diversity (alpha & beta)** | For count tables (samples × taxa): observed taxa, Chao1, Shannon, Simpson, Pielou, Good's coverage, with Kruskal-Wallis between groups and optional rarefying; exact rarefaction curves; Bray-Curtis, Jaccard or Aitchison distances with PCoA, PERMANOVA and a dispersion test (PERMDISP) |
| **Heat map of a data table** | Any samples × features table (OTU/ASV counts, gene expression, metabolite intensities): log, relative abundance, z-score or centred log-ratio; most variable features; clustering of rows and columns (Euclidean, correlation, Bray-Curtis …; average, complete, single, Ward) with dendrograms |

**Maximum likelihood:** with IQ-TREE installed (free from iqtree.org, not included), *Phylogenetic tree → Maximum
likelihood (IQ-TREE)* runs it on your computer: ModelFinder chooses the model, with ultrafast bootstrap and
SH-aLRT support. JILFEMA draws, roots and exports the tree.

**Limits:** NJ/UPGMA trees suit identification and overviews of related strains. For publication trees of distant
taxa, use the maximum-likelihood option or export the alignment to RAxML-NG or MEGA. The centre-star alignment suits marker genes of similar length; for many or very different sequences
install MAFFT. Searching all of GenBank (BLAST) needs the internet, so it is not done in the app; download the
reference sequences you need and use *Identify sequences* offline.

Methods: Biopython (Cock et al. 2009, *Bioinformatics* 25:1422); neighbour joining (Saitou & Nei 1987, *Mol Biol
Evol* 4:406); Kimura 1980 (*J Mol Evol* 16:111); bootstrap (Felsenstein 1985, *Evolution* 39:783); centre-star
alignment (Gusfield 1993); 16S thresholds (Yarza et al. 2014, *Nat Rev Microbiol* 12:635). Checks:
Diversity: Anderson 2001 (PERMANOVA, *Austral Ecol* 26:32); Anderson 2006 (*Biometrics* 62:245); Chao 1987
(*Biometrics* 43:783); Hurlbert 1971 (*Ecology* 52:577). Checks: `tests/test_seq.py`:
- NJ reproduces an additive textbook tree exactly and equals Biopython's neighbour joining.
- UPGMA equals SciPy average linkage. Biopython's `upgma()` does not weight averages by cluster size, so it is
  not used.
- The true tree of simulated sequences is recovered with ≥ 90 % bootstrap support.
- Alpha diversity, Bray-Curtis, PCoA and PERMANOVA equal scikit-bio 0.7.4.

Open-source packages: Biopython (Biopython licence, BSD-style) is used inside the app. scikit-bio and R vegan
served as references for the diversity methods; scikit-bio is not needed to run JILFEMA.

## Water quality (nutrients, organic load, anions)

One page with a drop-down of functions, for monitoring data with one row per sample: a date, optionally a
sampling point (e.g. influent/effluent) and one column per parameter — COD, BOD₅, TOC, TSS, NH₄, NO₃, NO₂, TKN,
TN, PO₄, TP, Cl, SO₄, F, Br, HCO₃, Na, K, Ca, Mg, pH, conductivity, temperature, flow. Columns are recognised
from their names (e.g. `NH4-N (mg/L)` is ammonium as N; `NO3 (mg/L)` is nitrate as the ion).

| Function | What it does |
|---|---|
| **Data & quality checks** | Summary per parameter and sampling point (% below LOQ, median, P10/P90); **consistency checks** (BOD₅ ≤ COD, NH₄-N + NO₃-N + NO₂-N ≤ TN, NH₄-N ≤ TKN ≤ TN, PO₄-P ≤ TP, COD/TOC); **outlier flags** (robust, log scale); **ion balance** with APHA 1030 E acceptance criteria |
| **Compliance** | EU Urban Waste Water Directive 91/271/EEC limits as editable presets (or your permit): exceedances, compliance %, minimum % reduction, annual means |
| **Trends over time** | Time series with rolling median and limit lines; **Mann-Kendall** trend test with **Sen's slope** and its confidence interval; **seasonal Kendall** test; **Pettitt** change-point test; monthly box plots and year-on-year comparison |
| **Treatment performance** | Removal efficiency per parameter and over time, loads (kg/day from concentration × flow), process ratios (COD/TN, BOD₅/COD, BOD₅/TN, COD/TP) with rules of thumb, effluent ammonium vs temperature |

**Data setup:** values like `<0.5` or `n.d.` are kept as below-LOQ and used as LOQ/2, LOQ, 0 or excluded;
N and P species can be shown as N/P (mg NH₄-N/L) or as the ions (mg NH₄⁺/L); a **dilution factor** column
(or one factor for all samples) multiplies the measured values — including LOQs — for the chosen parameters;
dates are read with one consistent format per column (day-first when ambiguous) and the format used is shown.

Trend statistics agree with the independent `pymannkendall` package (Mann-Kendall and Sen slope to 10⁻¹⁶).

## Ecotoxicology (EC50, EC10, PNEC, risk quotients, EQS)

Open **🐟 Ecotoxicology** in the sidebar and pick a function from the drop-down:

| Function | What it does |
|---|---|
| **Dose-response (EC10, EC50)** | Log-logistic, log-normal (probit), Weibull 1 and 2 models; continuous data (2/3/4 parameters) or quantal data (binomial ML, optional control mortality/Abbott, heterogeneity factor); algal growth rate from biomass (OECD 201); any ECx with delta-method or bootstrap 95 % CI; AIC model comparison, lack-of-fit / χ² tests; separate curves per substance or species; charts one per group or combined, with EC10/EC50 (± 95 % CI), NOEC and LOEC markers you switch on or off |
| **96-well plate test (randomised layout)** | Plate map from **well lists** (e.g. Blank: A1, A2, C5, D9; Reference 50: B3-B8; ranges, blocks, rows, columns), a **randomised** or regular layout (edge wells empty, seed recorded) or your own map; pipetting list. Plate-reader readings pasted as 8 × 12 blocks (one or two readings → growth rate, several plates). Blank correction (blank wells, or blanks per concentration for coloured substances), response as growth rate, % of control or % inhibition. Plate checks: control CV, edge effect, row/column gradients, Grubbs outliers, Z′. EC10/EC20/EC50 with the chart. **Excel downloads**: the organised data before analysis, and the results with real Excel charts next to the data |
| **NOEC / LOEC** | OECD 54 tests: Dunnett, step-down Williams and Jonckheere-Terpstra (monotone responses) or Mann-Whitney with Holm for continuous data; Fisher's exact test with Holm or step-down Cochran-Armitage for quantal data; MATC, % effect, minimum detectable difference from the exact Dunnett critical value, normality and variance checks |
| **Species sensitivity (SSD, HC5)** | Six distributions of the Canadian/Australian guidance (log-normal, log-logistic, Weibull, gamma, log-Gumbel, log-normal mixture) fitted by maximum likelihood, AICc weights and the model-averaged HC5 (as R ssdtools); HC5 with bootstrap CI and the Aldenberg-Jaworska lower limit; Anderson-Darling fit test; PNEC = HC5/AF; potentially affected fraction (PAF) at a measured concentration |
| **PNEC from assessment factors** | ECHA R.10 Table R.10-4 factors (1000/100/50/10, marine × 10) with the most-sensitive-group rules; MAC-QS; acute-to-chronic ratios |
| **Risk quotients & mixtures** | RQ = MEC/PNEC (or AA/MAC-EQS) per sample or as site mean/P95/max; risk classes (< 0.1, 0.1–1, ≥ 1); detection and exceedance frequencies; LOQ-above-threshold flags; mixture sum of RQs, maximum cumulative ratio and WHO/IPCS groups; toxic units and RQ_STU |
| **EQS compliance (WFD)** | Built-in AA- and MAC-EQS of Directive 2008/105/EC as amended by 2013/39/EU (editable; add newer or national standards); cadmium by hardness class; annual means with the 2009/90/EC LOQ rules; LOQ ≤ 30 % of EQS check; status per site and year |

![Concentration-response curves with EC10, EC50 and NOEC](docs/ecotox_curves.png)

**Validated against R.** JILFEMA is pure Python; R is not needed. Its results were checked against the reference
R packages and statistical tables, and `tests/test_ecotox_validation.py` repeats the checks
(`python tests/test_ecotox_validation.py`):

| Check | Reference | Agreement |
|---|---|---|
| 4-parameter log-logistic fit of `ryegrass` | R **drc** (Ritz et al. 2015): b 2.982, c 0.481, d 7.793, EC50 3.058 and their SEs | estimates and SEs to 4–5 digits |
| Quantal LL.2 / probit fit of `finney71` | R drc (EC50 4.83) and a binomial GLM | 5 digits |
| Williams critical values | Williams (1971) table: 1.645, 1.716, 1.739, 1.750 | ± 0.01 (simulation) |
| Dunnett critical value | Dunnett (1955) table: 2.30 | 3 digits |
| NOEC/LOEC of the OECD 54 trout data | PMCMRplus `trout` | NOEC 10, LOEC 25 with Dunnett, Williams, Jonckheere |
| SSD of CCME boron (28 species) | R **ssdtools**: HC5 per distribution, AICc weights, model-averaged HC5 1.2568 | 4–5 digits |

Examples: *Algal growth inhibition (OECD 201)*, *Daphnia immobilisation (OECD 202)*, *Species sensitivity data (SSD)*
*Boron SSD (CCME, 28 species, real data)* and *Surface water monitoring (priority substances)*; all except boron are simulated. References are listed at the top of
`jilfema/ecotox.py`. The EQS list is the 2013 one; check the current Official Journal for later revisions.

## Design of experiments in detail

| Section | What it does |
|---|---|
| **Create design** | Full and fractional factorial (with generators), Plackett-Burman (optional dummy factors), **definitive screening** (Jones & Nachtsheim), central composite (rotatable, face-centred, inscribed), Box-Behnken, **Doehlert**, multi-level factorial. Categorical factors (e.g. solvent: MeOH, ACN), centre points, replicates, **blocking** (by replicate/day, factorial blocks, CCD blocks), randomisation within blocks, several response columns. A **design-quality check** shows term correlations / aliasing and which models the design can estimate |
| **Analyse results** | Numeric and **categorical** factors, block effect, response **transformations** (log, √, 1/y, Box-Cox λ), linear / interaction / quadratic models with **automatic hierarchical model reduction**; coefficients with VIF, ANOVA, R² / adjusted / predicted R², **lack-of-fit test**, **centre-point curvature test**; Pareto chart and **half-normal plot** (Lenth's method for saturated designs); **residual diagnostics** (normal plot, vs predicted, vs run order, Cook's distance, outlier flags) and **Box-Cox plot** with recommendation; main-effect, interaction, contour and 3D surface plots; optimisation with a 95 % prediction interval |
| **Multi-response (desirability)** | Fit a model for each response and find the best compromise with **Derringer–Suich desirability** (maximise, minimise, target, in range; weights and importance); desirability map with an overlay of each response's limits |
| **Design space (MODR)** | Analytical Quality by Design (ICH Q14): Monte Carlo probability that all acceptance criteria are met (coefficient uncertainty + experimental error), MODR boundary at a chosen probability π, recommended working point and robust ranges |
| **Robustness test** | ICH Q2(R2) style evaluation of Plackett-Burman / fractional designs: effects, % effects, critical effect from **dummy factors** or **Dong's algorithm**, half-normal plot, non-significant intervals |
| **Mixture designs** | Simplex-lattice and simplex-centroid designs, axial check blends, lower bounds (pseudo-components); **Scheffé models** (linear, quadratic, special and full cubic), ternary response map, Cox trace plot, optimal blend |

**Typical workflow:** screen many factors (Plackett-Burman, fractional factorial or definitive screening)
→ optimise the important ones (CCD, Box-Behnken or Doehlert) → combine responses (desirability)
→ define the design space (MODR) → confirm robustness (Plackett-Burman with dummy factors).

### Methods and references

- Derringer, G. & Suich, R. (1980). Simultaneous optimization of several response variables. *J. Quality Technology* 12, 214–219.
- Jones, B. & Nachtsheim, C. J. (2011). A class of three-level designs for definitive screening in the presence of second-order effects. *J. Quality Technology* 43, 1–15. Constructed here from Paley conference matrices (Xiao, Lin & Bai, 2012).
- Ferreira, S. L. C. et al. (2004). Doehlert matrix: a chemometric tool for analytical chemistry — review. *Talanta* 63, 1061–1067.
- Vander Heyden, Y. et al. (2001). Guidance for robustness/ruggedness tests in method validation. *J. Pharm. Biomed. Anal.* 24, 723–753 (dummy factors, Dong's algorithm, non-significant intervals).
- Lenth, R. V. (1989). Quick and easy analysis of unreplicated factorials. *Technometrics* 31, 469–473.
- Box, G. E. P. & Cox, D. R. (1964). An analysis of transformations. *J. R. Stat. Soc. B* 26, 211–252.
- Montgomery, D. C. *Design and Analysis of Experiments* (curvature test, lack of fit, blocking).
- Cornell, J. A. *Experiments with Mixtures* (Scheffé models, pseudo-components, Cox trace).
- ICH Q14 *Analytical Procedure Development* and ICH Q2(R2) *Validation of Analytical Procedures* (MODR, robustness).

## Data format

Use one row per sample or measurement and one column per variable, with column names in the first row:

```
Sample,Origin,Na,Ca,Mg
RI1,River,5.1,2.0,8.3
GW1,Groundwater,1.2,6.1,2.0
```

Text columns (e.g. lab, method, sample type) are used as groups. Commas, semicolons and tabs are all
recognised as separators, including European decimal commas when `;` separates the columns.

![DoE analysis](docs/doe.png)
![Design space](docs/modr.png)
![Desirability](docs/desirability.png)
![Parent → TP kinetics](docs/kinetics.png)

## Developer credit

Developed by **Adibia .U. Nathan**. The app and source metadata retain this credit.

Copyright (c) 2026 Adibia .U. Nathan. All rights reserved. See [COPYRIGHT.md](COPYRIGHT.md).
