"""User help: how to use every part of JILFEMA. Shown on the ❓ Help page and, per module, at the top of each page."""

GETTING_STARTED = """
### Feature-table processing fix · 1.0.36

If feature-table building reports “daemonic processes are not allowed to have children”, update to 1.0.36 and close and restart JILFEMA. The launcher can run its server as a Python daemon process. That server cannot create multiprocessing workers. The app now detects this and processes files one at a time in that session. The feature-detection, mass tolerance, peak integration and alignment settings are unchanged. Processing can take longer. Normal Python sessions that can start worker processes retain parallel reading. The same capability check protects target extraction.

For an earlier version, select Files processed in parallel = 1 before rebuilding the feature table. Preserve your project and original raw files before updating. Changing only this setting does not require changing your analytical method or reinstalling Python.

### MS/MS library review · 1.0.35

Open MS identification → Identify unknowns → Spectral library search. Import a free MassBank, MoNA or GNPS collection, or your measured standards. Importing a library makes it available offline. The app does not bundle a complete NIST library. Check the provider licence and choose LC-MS/MS reference spectra for your QTof experiment.

**Search and score.** Set precursor and fragment tolerances separately in ppm, Da or mDa. Choose weighted entropy, unweighted entropy or square-root-intensity cosine. This release fixes unweighted entropy, which previously applied weighting. Repeat older searches made with that option. Similarity scores are not probabilities, false-discovery estimates or NIST match factors. Validate score and fragment-count cutoffs against your standards and representative nonmatches.

**Prepare and compare.** Spectrum preparation controls the noise cutoff and the region excluded near the precursor. The default removes peaks above precursor minus 1.6 Da. Set exclusion to 0 to retain this region, especially when reviewing multiply charged ions. Peaks within twice the fragment tolerance are merged before scoring. The mirror plot starts with Scored peaks, showing the cleaned spectra used for comparison. Switch to Original peaks to inspect removed signals. Coverage reports how much of the cleaned intensity is matched. High coverage can still be ambiguous for sparse spectra or isomers.

**Review alternatives.** Batch search keeps a per-scan outcome, including no matches and invalid spectra, and up to the selected number of reference candidates. Spectrum index distinguishes repeated or missing scan identifiers. Function and RT remain visible. A search limit can leave spectra unsearched. A no-match result only describes this library, preparation and threshold combination. Repeated names can belong to distinct chromatographic peaks and must be reviewed separately.

**Keep the evidence.** Use Table columns to show sources, references, licences and other fields. CSV and Excel retain all result columns. Export scan outcomes, candidate spectra and search settings together. Changes to query spectra, selected file, thresholds or library files hide old batch results until Search all is run again. Single-spectrum results refresh with the controls. Library reference provenance is also retained in non-target annotation exports when present in the imported records.

**Review Waters MSᴱ.** Batch spectral search expects MS/MS spectra with a precursor. All-ions high-energy fragments can come from several co-eluting compounds. Use Fragments of a peak first to inspect association and then search the generated spectrum. Confirm polarity, acquisition function, adduct, charge, collision energy, peak purity and retention time. The app does not automatically establish a unique precursor-fragment association for every MSᴱ peak. Confirm identity with a reference standard on your system when available.

### Reviewing a batch and saving the evidence · 1.0.34

**Start a project.** Choose New project, Open project or Resume last project on the home screen. Resume prefers an open session or the newest readable copy of the selected project. After a recovery warning, save a separate backup before editing. A disabled autosave stays off during project switches. Save manually before closing. A project can contain sample names, results, log entries, notes, file errors and other private information. Keep it private. This version filters online settings and credentials from saved widget settings. Review old archives before sharing and replace any access key exposed in an earlier shared copy.

**Check the import.** Confirm the header, selected Excel sheet, decimal separator and identifiers in the preview. Store identifiers with leading zeros as text in Excel. A numeric cell with a display mask can lose its leading zeros. Convert old XLS workbooks to XLSX first if the legacy reader is unavailable. For large instrument runs, use local folders. A 30 GiB upload setting does not guarantee enough memory for processing. Saved projects have a separate 1 GB unpacked limit.

**Inspect the peak and curve.** Open Target analysis, choose the files, review the sample and compound lists and process the batch. The initial display shows Quan peak alongside Calibration curve. Use Change view for QA/QC and the other tools. Include concentration units before screening. A peak found by m/z alone needs identity review. With a supplied retention time, standards outside the expected window are excluded by default. In Standards outside expected RT, inspect the peak, record supporting evidence and accept a specific exception only if justified. Changing the extraction or peak can invalidate it. A manual exclusion still takes precedence.

**Review every injection.** Use Batch overview to locate failed files. Inspect unavailable checks as well as failures. A blank with no usable trace cannot establish a clean blank. A measured non-detection has different meaning. Check missing or ambiguous spike parents. Group totals use the reported sample dilution when substituting a fraction of LOQ. Mixed supported mass-per-volume units are converted to mg/L. Missing members and unsupported units block totals. Use Review queue to record decisions and reasons. A review does not remove a processing flag.

**Export the batch.** The preview lists sample analytes and the next check for withheld estimates. A screened value requires a positive detected estimate, specified units, a Reviewed decision, no flags, passing calibration R² and no failed or unavailable checks for that compound. A check absent from your design can still be required by your method. Review laboratory acceptance criteria before reporting. Choose Prepare Excel and processing record. The workbook includes Screened samples, QA checks, provisional concentrations, flags, calibration, all results and both input lists. JSON contains the method, decisions and settings. Source paths and file error details are omitted by default from source metadata. Check free text and sample identifiers separately. Rebuild the files after changes.

**Inspect spectra and features.** For weak peaks turn on Exact XIC. The faster preview keeps only the strongest 300 survey ions per scan. Check the function, polarity and MS level against the acquisition method, especially for alternating-energy data. Suspect screening and non-target analysis share the feature table. Choose Results view to switch tools. Rebuild when requested and refit after changing inputs. Treat multivariate scores as exploratory until evaluated on independent samples.

**Review growth and risk.** Inspect the excluded-replicate list. Growth plots and endpoint summaries use retained replicates. Align exposure intervals before interpreting yield or transferring data for dose-response modelling. Compare AUC only for common sampling schedules. An indeterminate maximum EQS check means that available reporting limits do not establish compliance. Partial mixture assessments show coverage. Check missing chemicals before interpreting the sum.

**Check images and the installation.** Select Export chart, set physical dimensions and choose 600 DPI for raster output. Compare simplified images with the interactive original. Use interactive HTML for unsupported charts. Report previews flag simplified or missing images and block outdated linked batch items. Under Help, open Check this installation and run local checks for versions, storage and chart rendering.

### Processing and review fidelity · 1.0.33
Quan-peak, compound-review and thumbnail plots, EIC printing and sample-report chromatograms now use the same baseline and area-model routine as quantification. The plotted region respects clipped nonnegative signal; horizontal and zero baselines are no longer drawn as endpoint-linear baselines in the main review pane. An accepted Gaussian/EMG fit is drawn and labelled. Its reported area includes the full fitted tails, so it can exceed the portion visible inside integration boundaries. A rejected/failed fit is explicitly labelled Numerical fallback. This does not demonstrate agreement with vendor integration.

Add Concentration units in Optional compound columns. Standards, QCs, nominal levels, limits and calculated concentrations must use the same units per compound. The label does not convert values. Blank labels export as Unspecified. The calibration axis, selected-compound context and result export retain the unit label. The Essential table separates processing Status from the human Review decision; a reviewed result can still have flags, and Reviewed is not batch approval. Changed concentrations, dilution context, boundaries and integration settings invalidate the saved review snapshot.

Source verification retains automatic metadata checks. For local raw files, optionally enable Verify raw file contents when processing. It reads all bytes before and after extraction and refuses observed changes. Verify raw contents now compares a fresh read with that processing reference, catching modifications with preserved timestamps/sizes. This can be slow for large batches. A mismatch or read failure hides previous numeric results until reprocessing. Content identity is not analytical validation. Simulated runs have no raw-byte identity, and restored traces need raw files reselected/reprocessed for a new check. The processing-record JSON preserves method, sample units, settings, source identity and actual runtime versions.

New projects use archive format 3 and require JILFEMA 1.0.33 or newer to open. This version still reads older projects. New saved method/sample tables also preserve floating-point values; old archives retain their original precision.

New projects carry payload checksums and runtime versions; opening verifies those checksums. They detect accidental changes, not authenticity or authorship. Older projects remain readable and explicitly lack checksum verification. New saved MS batches preserve float64 intensities; older float32 archives cannot regain discarded precision. The 1 GB unpacked project limit remains; keep large raw acquisitions in linked local folders. A 30 GiB upload setting does not promise that a laptop can process that volume in memory.

Python 3.12 source launchers select the tested constraints profile automatically. Other Python versions retain compatible dependency resolution. JILFEMA_DEPENDENCY_PROFILE=compatible opts out; tested explicitly requires Python 3.12. Constraint changes invalidate the launcher installation marker. The recorded profile was tested on the platforms listed in the verification notes; it is not proof of every Mac or tablet configuration. No new runtime package or paid service is added.


### Review tables and readable layouts · 1.0.32
MS review: choose Essential, Calibration, Peak and IS, Blank correction, All columns or Custom. Custom lets you hide/restore columns; table height is Compact or Expanded. The first checkbox selects the injection shown in the linked panels. Duplicate sample labels retain Filename in preset views. These views do not recalculate or discard underlying editor fields. No flags means no configured warnings, not analytical approval. Use Calibration view to edit sample types/levels or exclude standards; Peak and IS exposes per-injection ISTD settings. Blank correction exposes before-blank values and correction status even if no valid subtraction was possible. Review the reason before reporting a concentration.

Ecotox: expand Table options to hide/restore columns and optionally show source names beside values. Choose results and sources can focus on one compound; other compounds' saved choices remain. Each endpoint cell still contains one selected record. Evidence is not averaged and missing cyanobacteria data is not filled from green algae. Compact downloads follow displayed columns; the Excel evidence sheets retain the underlying evidence.

### Quantification and data-processing reliability · 1.0.31
Review the acquisition method before processing: choose the appropriate survey function, MS level and polarity, especially for MSᴱ. Function numbers alone do not identify collision energy. Verify target m/z, adjustable Da/ppm tolerance, RT units and the extraction window. An out-of-RT/full-run fallback is a candidate requiring identity review, not automatic confirmation. Reprocess when extraction settings change; retained old-method results are not measurements from a new extraction. Review the batch overview for missing files/traces before using numeric results. File signatures are not a full-content hash: explicitly clear/reprocess if raw contents were replaced while size/timestamps were preserved.

The internal-standard QC threshold is now editable in Batch setup as Minimum internal-standard response (% of retained standards), default 50%. The reference uses found, positive, retained standards; missing detections and excluded references do not dilute the reference. Low IS response is flagged on affected analytes as well as on the IS itself, using each row's actual assigned IS. A flag calls for review, not a proof of bias. Other validation/report acceptance rules remain independently configured; keep them consistent with the method/SOP.

Blank subtraction now distinguishes an acquired non-detection from an unusable measurement. A non-detected blank can contribute zero only with at least three finite extracted trace points, supported RT-window coverage when available, and a usable assigned IS. If an IS is assigned, a missing, nonpositive or below-threshold signal makes that blank unusable. Detected blank peaks with fewer than three signal-bearing scan times, or outside the expected RT, also require review instead of automatic subtraction. Finite negative blank estimates retain the existing lower-zero convention. If any planned blank is missing/unusable, or no blanks exist, selected corrected concentrations are unavailable rather than silently using zero or averaging only the remaining blanks. Before blank preserves the uncorrected result; Blank correction status and Flags record the reason. Valid correction still subtracts the mean blank amount before dilution. These are explicit processing assumptions, not a demonstration that a blank contains no compound.

Repair/reprocess a failed blank, or document a justified decision to mark its injection Skip. Turning correction off deliberately restores the uncorrected result; per-sample/compound opt-outs remain available. An intentionally unspiked blank can use an explicitly selected, method-appropriate external-standard/no-IS mode; the existing calibration is then fitted to the corresponding raw standard responses. Do not silently substitute zero for a missing assigned IS. A legacy saved batch without trace-support metadata may need its original data reloaded before a non-detected blank can be used as zero. Missing values are not automatically zeros.

The result matrix no longer silently takes the first injection for repeated sample labels. Such labels are indexed by sample name and File, preserving technical replicates. Completely unavailable rows/columns remain visible. The matrix displays four significant digits, preserving small nonzero values on screen; downloads retain numeric precision. Review Flags and Blank correction status before reporting; aggregate replicates only deliberately in the downstream analysis. Existing extraction channel, minimum-S/N, RT-fallback, manual-boundary, source-change and qualifier checks remain in place.

Recommended order: verify files and acquisition settings → assign sample types/nominal calibration levels/IS → extract and inspect representative peaks → review calibration residuals, back-calculation and QC accuracy rather than R² alone → review low/missing IS and blank validity → inspect all flags and unavailable results → review the report, then export/save the project. Compare a matched real batch with MassLynx/TargetLynx or the relevant vendor software, using Peak diagnostics · small ZIP and consistent RT/function/polarity, baseline and area units. The software checks here do not establish vendor-equivalent integration or validated analytical accuracy.

### 600 DPI chart exports and print sizing · 1.0.31
Every shared chart Export chart panel now includes format, width/height in cm, an editable Resolution (DPI) and a 600 DPI button. This includes compact MS quantification charts and spectra; they also appear in Chart gallery. Use PNG or JPEG for a 600 DPI raster image. Plot settings sets the defaults; changing its size/format/resolution resets local chart export defaults. Individual chart settings can then be edited. The download is invalidated when its chart or image settings change, so an earlier low-resolution image is not served as the new output.

Chart gallery provides the same 600 DPI option for single and merged charts. For a batch, choose Download every chart at once (ZIP), enable Use one resolution for all raster images in this ZIP, select 600 DPI and Prepare the ZIP. Each chart keeps its own physical size; the override does not overwrite individual saved resolutions. ZIP output is invalidated when the selection, chart content or export settings change. Interactive HTML has no fixed print DPI; prepare a raster image in the app rather than using a browser screenshot.

MS → Print EICs and Quantification → Print EICs now let you select PNG resolution for individual, grid and overlay layouts; PNGs are no longer fixed at 200 DPI. TP pathways retain vector SVG and offer a prepared PNG at 600 DPI, using the existing paper/custom sizing controls. Property-table and fate-summary PNG downloads also have editable DPI. Their on-screen previews stay small for responsiveness.

Report → Export includes Chart image resolution. Changing DPI invalidates the built-report signature and the chart-image cache. Batch export passes dimensions explicitly, including on Plotly versions affected by the earlier write_images size bug. Word/PDF/Excel placement can change effective print resolution; the selected DPI describes the rendered chart canvas. PDF/SVG lines and text remain vector graphics where supported; embedded raster elements retain their own resolution. Increasing DPI sharpens raster output, not scientific accuracy or underlying data resolution.

Raster export uses physical size × DPI, for example 5.08 × 2.54 cm at 600 DPI gives 1200 × 600 pixels. PNG/JPEG carry resolution metadata; WebP carries EXIF resolution, which some readers ignore. The fallback drawing uses the same CSS-to-inch conversion as the primary renderer. It remains a simplified drawing for supported line/bar charts, not a substitute for every Plotly feature. Complex charts and SVG-pathway rasterisation need the existing free Chrome/Edge + Kaleido engine on desktop. Unsupported SVG content is not replaced by a blank fallback image; SVG and interactive HTML remain available.

Raster requests are limited to 80 megapixels and 32768 pixels on either side to avoid excessive allocation. The requested DPI is never silently reduced: choose a smaller physical size, fewer table columns/rows, or vector output when the limit is reached. High-resolution images need more RAM, especially on tablets. This update adds no runtime dependency or paid service and does not change statistical or chemical calculations.

### Existing-workflow reliability update · 1.0.30
MS integration now respects a start-only or end-only boundary; the missing end defaults to the end of the trace and the missing start to the beginning. Nonfinite boundaries are rejected. Scan-based trapezoidal integration, baseline choices and area units are unchanged. This fixes boundary handling; it does not establish agreement with vendor peak areas on real acquisitions.

Experimental dose-response fitting now checks matching one-dimensional inputs, at least two distinct positive test concentrations, enough observations for residual degrees of freedom and at least as many distinct concentrations as fitted parameters. For binomial/quantal fits, complete observations require positive whole-number exposed counts and whole-number affected counts between zero and exposed. Missing/nonfinite observations retain the existing omission behaviour. Constant continuous responses and quantal data with all organisms unaffected or all affected are rejected as non-identifiable finite ECx cases; the raw observations remain available. Review a concentration bound and the experimental design rather than treating an arbitrary fitted number as an endpoint. Do not enter percentages or averaged fractional counts as affected/exposed counts; use the continuous-response workflow when appropriate.

The ECx editor accepts comma- or semicolon-separated percentages and removes duplicates. An unfinished/non-numeric entry displays guidance instead of crashing. If a group has no fitted model, its reason is shown and valid groups still produce their curves. ECx rows retain extrapolation notes and now identify failed convergence and unavailable/unbounded intervals with a visible review warning. Negative calculated variance no longer becomes a falsely zero-width ECx interval, parameter SE or curve band: the corresponding uncertainty is unavailable. This does not diagnose every weakly identified fit or provide new validated confidence intervals. Lowest AIC remains relative model comparison, not a biological validity guarantee.

TP screening and multi-parent suspect tables display Rule score consistently. The existing Likelihood data field is retained for compatibility; exports carry an explicit heuristic-score interpretation. TP screening also retains candidate evidence type. The summary distinguishes candidates from file/adduct result rows; a mass-window peak does not confirm TP identity. No reaction rules, pretrained models, paid service or runtime dependency were added.

### General analysis and transformation-product review · 1.0.29
General statistics: two-sided Fisher-z correlation power includes both tails; zero correlation gives the test size. Detection limits use the absolute calibration slope, including valid decreasing responses. Saturated DOE fits display unavailable predicted R² rather than an invalid PRESS result. Mixed-model optimisation rejects nonfinite fits and requires at least two random-effect groups. The random-intercept boundary likelihood-ratio test returns p=1 at zero improvement. Existing asymptotic inference limitations remain: these changes do not implement small-sample Satterthwaite or Kenward–Roger inference.

Measurement uncertainty: inputs must have nonnegative finite uncertainty and positive degrees of freedom. The first-order budget assumes independent inputs; no input covariance is inferred. Zero and constant models are supported. Monte Carlo rejects nonfinite output draws and Student-t inputs with no finite variance (DoF ≤2), rather than silently replacing their distribution. Review the input distributions and measurement model before interpreting a difference between GUM and Monte Carlo intervals.

TP prediction: the current structural rule/adduct engine accepts a single connected, neutral, unlabelled, closed-shell parent. It now refuses salts, net-charged molecules, radicals and isotope-labelled structures that it cannot represent correctly. This restriction is specific to TP prediction; ordinary MS extraction of ions and labelled internal standards is unchanged. Only use a neutral form when chemically valid; permanently charged compounds require a future charge-aware TP engine. Formula mode assumes a neutral formula and gives mass-shift hypotheses, not confirmed structures. Generated IDs are unique. Rule scores are heuristics, not calibrated occurrence probabilities; library-name matches do not establish detection or confirmation. Retain Evidence type and Score interpretation in exports.

Parent→TP kinetics assumes a single consecutive first-order pathway, no initial TP, and consistent concentration units. Use a molar basis to interpret formation scaling. A fitted scale above one is not a physical branching fraction. Near-equal rates use a stable TP-maximum calculation; zero TP loss has no finite maximum. Ill-conditioned covariance triggers a warning. A good curve fit alone does not identify the transformation pathway.

Published open projects are listed as external references with optional bibliography credits: TRIDENT, OPERA, Chemprop, matchms, BioTransformer, SyGMa and enviPath. Links do not install engines. Core-code, pretrained-weight, dataset and service licences can differ. The current release adds no paid service or runtime dependency and copies no external model weights. See docs/published-tools-review-1.0.29.md for papers, reuse considerations and proposed priorities.

Prediction review now calls a supplied measured endpoint Experimental value used. The independent comparison always recalculates the model prediction without that value. Enter actual experimental measurements in measured columns; other model outputs belong in source-labelled evidence records. This release improves checks and transparency, not demonstrated predictive accuracy.

### Prediction review, TRIDENT references and Mac verification · 1.0.28
About JILFEMA now displays only Developed by Adibia .U. Nathan. Source-code copyright notices remain intact and third-party credits are still available in Report → Credits & references.

Fate & toxicity prediction → Local baseline model → Prediction reliability and measured-value comparison offers an optional review. It identifies measured overrides separately from the independently recomputed baseline, and flags ionisation, out-of-range log Kow, structural reactivity, specific biological activity, disconnected fragments, large molecules and concentrations above estimated solubility. These checks are heuristics, not a statistically validated applicability domain. No alert does not establish reliability. Uncertainty is explicitly unquantified; no confidence interval is fabricated. Baseline-derived GHS/PBT/PNEC summaries are provisional, not regulatory conclusions.

To compare with your measurements, use the existing exact endpoint-specific measured mg/L columns in the property table. Verify matching organisms, effects, durations and conditions. The comparison removes all measured overrides before recomputing model predictions, preventing circular perfect agreement. Exports retain predictions, observations, log10 errors and absolute fold differences; summaries remain endpoint-specific. Qualified values such as <1 are not exact observations. These are retrospective agreement metrics, not untouched external validation or evidence of improved predictive accuracy. The underlying toxicity equations have not been retrained or changed.

TRIDENT is an external online model for EC10/EC50 endpoints. The link and optional bibliography entry do not install its models, establish an API connection or authorise copying its code/weights. Confirm model/weight reuse licences before bundling. Keep model/version, organism/effect, duration, units and the original reference when importing source-labelled endpoint records. Green algae are not substituted for cyanobacteria, receptor effects are separate from aquatic toxicity, and EC10 is not inferred from EC50. Publication: https://doi.org/10.1126/sciadv.adk6669 ; service: https://trident.serve.scilifelab.se/ .

Mac verification uses a Mac-only GitHub Actions run: the actual start_mac.command creates its environment, installs dependencies and starts a local server through --selftest before the full test suite. Normal double-click behaviour still opens the browser. This does not by itself verify Finder security prompts or every Mac hardware/OS configuration. If the app does not open, run bash start_mac.command from Terminal in the extracted folder and retain the complete error text; Python 3.12 is recommended.

### Projects, returning to your work and ECx observation review · 1.0.27
JILFEMA starts in a named project. Leave the new-project name empty for Project 1, Project 2 and so on. Open project on the home page, or Project · new, save or open in the sidebar. On Windows, enter an absolute Save folder on this computer and choose Use this folder, then Save project to folder. The folder belongs to the computer running the app, not a remote iPad. Saved projects have independent IDs and autosaves; identical names do not overwrite another project. You can keep different projects open in separate browser tabs. Avoid simultaneously editing the same project in two tabs: it is not a multi-user database.

Switching between MS, Ecotoxicology and the other sections retains their input tables and page settings. Separate section inputs are restored when you return. A section visited for the first time inherits the current table; after that, its inputs are independent. Loaded MS files remain available during section changes and when reopening a project from the saved-project list in the same running browser session. Saving a project does not embed large raw acquisition files or an active reader. After restarting, reload the original MS files or linked sample list. Charts are rebuilt from retained data/settings; browser-only pan/zoom and transient selections are not a saved scientific result. Save projects before closing; browser refresh is not an in-memory session backup. The tablet uses downloadable project files; its Python/browser filesystem is not a Windows save folder.

Ecotoxicology → Dose-response: open Review observations · exclude from ECx fit. Mark Exclude from fit and supply a scientific reason, then Apply observation decisions. A missing reason rejects the change and leaves the last applied decisions active. Clear an exclusion and apply again to include the observation. All selected ECx estimates (including EC10 and EC50), model comparisons and fitted charts use the same retained observations. Raw data remain unchanged. Exclusions are tied to this dataset/worksheet and saved in the project; Apply current settings to selected sheets never copies them. The observation-decision CSV/Excel table can also be added to the report. Record your exclusion rules before examining results; an unusual measurement alone is not evidence of an error.

The approved scientific badge is the app's brand image. Menus and action labels use text; scientific symbols, formulae, table values and functional form controls are retained. Layout wraps at narrower window sizes; wide scientific tables scroll horizontally. Use Windows browser full screen (F11) when useful. Edit chart includes Mouse drag action and axis bounds; Export chart provides a labelled image action and offline interactive HTML. Plotly's pictogram toolbar is hidden. A chart image may need the existing free image engine; HTML export works offline without it.

Review fixes: calculated PCA monitoring, censored-group comparisons and mixed-model bootstrap results now remain visible when adding their tables to the report or downloading. Changing an analysis input invalidates those cached results. Indexed MS spectra can retain calculated precursor purity. These software checks do not replace comparing a real acquisition batch with vendor software.

### Ecotox workbooks and larger local data files · 1.0.26
Ecotoxicology → Dose-response (EC10, EC50) now offers Analyse workbook sheets. Upload one Excel workbook there, or use the one loaded in the sidebar. Each compound can have its own worksheet using the same column arrangement. Choose Sheets to include and Sheet / compound to switch between data, curves and results. The data preview can show all rows. Sheets remain separate; measurements and controls are never pooled across compounds.

Configure concentration, response/count columns, units, grouping, models, ECx, confidence intervals and chart appearance on the active sheet. Select exactly which Sheets to receive the settings, then Apply current settings to selected sheets. Incompatible mappings are skipped with a reason. The copy is a snapshot: afterwards every sheet can be edited independently, and later edits are not automatically synchronised. Applying again deliberately replaces the target sheets' previous settings. Derived parameter-inspection choices stay sheet-specific. Review that units, control conventions and assay meanings really match; equal column names do not establish biological equivalence.

Switch to each selected sheet to fit/review it. Combined results from reviewed sheets retains workbook and worksheet labels in every row; it contains selected sheets already fitted, not a claim that unvisited sheets have been processed. Applying settings invalidates prior target results until those sheets are reviewed again. Save a .jilfema project to retain loaded worksheet data and each sheet's settings/results; workbook-only changes also trigger autosave. This new workflow covers experimental concentration-response and its biomass-to-growth-rate option, not every other ecotox submodule or automatic classification of QSAR workbooks.

Desktop upload configuration is now 30 GiB per file (30720 MiB; restart required). MS local paths and linked sample lists avoid browser upload buffering. Local MS-format export already writes to disk; generic result tables now offer Local CSV export · save directly to disk. The CSV writer uses chunks, a 30 GiB output ceiling and a temporary file, preserving an existing destination if the write fails. Tables above 64 MiB estimated in-memory size default to this local mode. The table itself must still fit in RAM.

This is not a guarantee that every 30 GiB file works on every laptop. Browser buffering, available RAM/disk and format limits still apply; physical 30 GiB transfers have not been benchmarked. XLSX has its own row limits. Project archives retain the 1 GB unpacked protection. The small independent validation workbench retains its 8 MiB request limit, and online API/model limits are separate. Very large acquisition files should use local paths, indexed reading and local exports rather than a browser download.

### Independent validation and MS uncertainty · 1.0.25
All new calculations use the existing free scientific stack. No paid licence, subscription or extra runtime dependency is required. Internet access is not needed for these calculations once the app dependencies are installed.

Multivariate → PLS: expand **Nested PLS validation** to select components inside each outer training fold. The outer fold is never used for scaling or choosing components. Whole-group splitting is used at both levels when related-sample groups are selected (at least four groups). This estimates the specified tuning procedure; it is not an untouched external validation. Inspect the selected-component/fold table and download outer predictions. Run again after changing inputs.

Multivariate → PCA: expand **PCA monitoring** and choose a dataset-label column with distinct training, calibration and evaluation labels. The monitoring model uses original finite complete predictors, not exploratory imputed values. Scaling/components are fitted to training data only. Split-conformal limits are calibrated separately for T² and residual Q under exchangeability. They are marginal limits, not a joint 95% guarantee or proof of an outlier. Pre-specify components and reserve datasets before exploring results. At 95%, fewer than 19 calibration samples give infinite limits; infinite limits flag no samples. Keep related replicates together and assess drift. With all components retained there is no residual subspace: Q is zero and cannot detect residual anomalies.

Data → Missing and below-LOQ → Below the limit: expand **Compare two groups**. Reverse-scale logrank compares two independent distributions while keeping known limits; it does not estimate means, EC50 or paired effects. Unknown limits are excluded and counted. Non-informative censoring within groups is required; few detections weaken the normal approximation. Do not substitute LOQ/2 before using this tool.

Mixed models: expand **Fixed-effect bootstrap test**. The selected fixed term is tested jointly by ML, with simulations under the reduced Gaussian mixed model, preserving the random intercept/slope structure. Higher-order interactions must be tested before their constituent terms. The corrected simulated p-value, Monte Carlo SE, seed, successful/failed counts and null distribution are downloadable. Any failed simulated fit suppresses the p-value. This is a free simulation-based alternative, not Satterthwaite/Kenward–Roger inference; it cannot repair a poor design or incorrect covariance model. 199 repetitions are exploratory; precision is limited and execution may take minutes.

Target batch → **Result uncertainty**: choose the compound, enter recovery and relative STANDARD uncertainties for dilution, recovery, common standard assignment and other independent inputs. The model is inverse(response) × dilution / recovery. It retains coefficient covariance and new-response residual variation conditional on the chosen WLS weights. Both calibration terms share the same residual-variance degrees of freedom in the coverage calculation. Avoid double-counting response/IS noise. Inputs of zero mean omitted, not demonstrated negligible. Recovery changes the budget concentration only, not the batch result. Negative interval bounds remain visible. Review units and complete the input budget from method evidence. Saved projects retain per-compound inputs. Blank subtraction, extrapolation, artificial-origin points, RF/point-to-point calibration, correlated preparation inputs and uncertain weights are explicitly unsupported, rather than assigned misleading intervals.

Optional **start_windows_workbench.bat** (or python workbench.py) opens a separate local browser interface for nested PLS and calibrated PCA without starting Streamlit. Use its private launcher link. It accepts small tabular CSVs (4–2000 rows, 2–100 columns; request limit 8 MiB), previews data and provides chart/CSV/full-review JSON downloads. Assets are local and no data goes online. The main app retains its larger MS import limit and all other workflows. This is a first independent interface, not a full replacement for JILFEMA or an iPad installer. Keep the terminal open; reload clears in-memory work. References for successfully used methods are available through the existing bibliography in the main app.

### Free statistical tools and project restoration · 1.0.23
Dunnett treatment/control comparisons are now available under equal-variance one-way ANOVA, using SciPy already installed. They assume independent normal observations with equal variances and do not replace Games–Howell when variances differ. Brunner–Munzel is available under non-parametric tests for independent samples with potentially unequal distributions; it tests a relative stochastic effect of 0.5, not equality of means/medians. Its small-sample/degenerate-data limitations remain relevant. No extra runtime package is needed for either method.

Saved projects now restore the actual property-input tables as well as evidence snapshots. Opening another project clears previous property-input tables. Property-only edits trigger autosave too. Alternative future packages are reviewed in docs/free-tools-review.md; installing a package does not itself validate an analytical method or make an online data service available offline.

### Project workspace and linked review · 1.0.23
Method-validation worksheet rows now travel with saved .jilfema projects. Compound notes, loaded evidence snapshots and batch-review history are also saved. Existing projects remain readable. Reopening a project replaces previous worksheet/review data, rather than leaking another project's notes into it. Property/endpoint source values and alternatives remain separate; no source search runs merely by opening a project.

Chemical & biological analysis → Compound evidence provides one filterable view over loaded property evidence, source/toxicity/MOA records and current processed MS results. Simple/Advanced display and visible-column controls keep the view compact. Exact compound names are navigation labels, not verified chemical-identity matches. Inspect salts, isomers, units, qualifiers, organism/assay conditions and citations. Notes do not alter source values. A dossier is a review snapshot, not a merged endpoint or confidence score. Current MS rows appear after reopening/processing the target batch; concentration units require method review.

In target results, Review queue links exceptions to the existing Workspace with the chosen compound/injection. Workspace now offers Spectrum at peak beside peak/calibration panels. Spectra require available raw data; saved extracted traces alone cannot reconstruct MS/MS. A saved review decision requires a reason and is not approval, flag removal or automatic exclusion. Method/result/source changes mark earlier decisions Changed since review. Existing raw-source and extraction-change warnings remain active.

Sample PDF reports now have content snapshots that include results, method, sample list, chosen files, labels, integration audit and selected extracted traces. Changed contents hide old downloads until rebuilt. First-page preview renders just one page, keeping large reports manageable; inspect all downloaded pages for full print review. Batch cover sheets keep their own preview/freshness checks.

PLS validation study adds repeatable independent-sample Q²-versus-component curves. Grouped curves use one fixed whole-group partition rather than pretending to repeat group validation. Curves are tuning diagnostics, not an unbiased best-component performance estimate. A reserved-label holdout tool fits preprocessing/model only on training rows and rejects related-group overlap. Ordinary exploratory CV above still uses complete rows: do not claim a subset selected after inspecting those results is an untouched external test. Choose the holdout and component count beforehand, or use genuinely independent data.

Streamlit remains the current interface. New review/evidence/report snapshot and model-validation calculations live in plain Python modules, so another interface can reuse them. No alternative GUI dependency is added merely for appearance.

### Local statistical review · 1.0.23 draft
General Calibration and target quantification now share weighted residual diagnostics: weighted R² and residual SD at the lowest measured calibration level. The displayed Sy/x remains unweighted. Residual LOD/LOQ estimates use the lowest-level SD and local slope; their agreement across pages does not establish a true experimental detection limit. The lowest/highest replicated-level spread check helps review weighting, but does not select it automatically. Inspect residuals and back-calculated errors instead of treating R² as a validation threshold.

General Calibration reports approximate 95% inverse-prediction intervals for linear/quadratic, weighted/unweighted and forced-origin fits. These include fitted-parameter covariance and new-response variance divided by replicate count. They condition on the weights: estimating weights, blank correction, sample preparation, dilution, reference purity and other uncertainty components are not covered. Intervals crossing a quadratic turning point are unavailable, not a valid symmetric interval. A quadratic that turns between zero and the highest standard is rejected by this page's zero-continuous inverse. Outside-range intervals need particular care. This is not yet expanded uncertainty per result throughout the MS batch.

Water-quality trend functions sort internally. Original Mann–Kendall remains available; the page offers Hamed–Rao rank-autocorrelation correction after Sen detrending. Reported lag-1 correlation describes raw ordered values. Use regularly sampled series and inspect the variance factor; no method guarantees control of false positives for every dependence structure. Sen slope intervals and Pettitt remain uncorrected. Seasonal Kendall here still assumes independent seasonal scores: Hirsch–Slack cross-season correction is not implemented. Repeated timestamps require an explicit aggregation decision.

QC charts sort by the selected numeric/date order before Westgard rules, moving ranges and EWMA. Duplicate order values retain input order and warn; supply a unique run sequence. Use a stable baseline period, baseline moving-range SD (MR mean / 1.128), or known target/SD. Estimated baseline limits do not independently validate the same baseline points. Whole-data limits remain a labelled retrospective option because drift/outliers can widen their own limits. EWMA is small-drift screening under independent-observation assumptions; it is not a validated run-release rule. Zero/invalid SD is rejected.

Hypothesis tests show neutral wording: failure to reject a null hypothesis does not prove equality. A reference value must be entered explicitly before one-sample bias testing. Certificate uncertainty is optional and converted using its stated coverage factor; the ERM comparison is |bias| versus twice the combined standard uncertainty of mean and reference, not an exact p-value. Two-sample tests report signed mean difference, Welch/Student degrees of freedom and confidence interval, and pooled-SD Hedges g. That interval is for the mean difference, not g. Paired tests report the mean-difference interval. TOST is available for independent/paired comparisons with a scientifically pre-specified positive margin in measurement units; independent TOST uses Welch variance. Equivalence uses the 1−2α interval, e.g. 90% at α=.05, not the ordinary 95% difference interval.

One-way ANOVA offers Welch with Games–Howell by default, or equal-variance ANOVA with Tukey. The latter reports η²/ω²; these classical effect sizes are not repurposed as Welch effect sizes. Levene and residual plots aid diagnostics rather than automatically choosing a model. Two-way ANOVA offers Type II or Type III with sum contrasts and rejects rank-deficient/saturated models; simple-effects follow-ups still need a planned analysis. Dunn pairwise comparisons after Kruskal–Wallis use Holm/BH or explicitly unadjusted p-values. Mann–Whitney/Wilcoxon report Hodges–Lehmann shifts and rank-biserial effect sizes; shift interpretation requires suitable distribution shapes and exact pairwise calculations have stated size limits. Location-effect confidence intervals for these rank estimates are not yet added.

Correlation adjustments count each unique variable pair once. Normality/variance adjustments operate across selected variables separately within each test family. Holm controls family-wise error; BH controls FDR under its assumptions; None retains raw p-values. Review the chosen family and independence/dependence assumptions. Missing p-values are excluded, not replaced with zero. Dixon remains a verified 95% r10 table for n=3–10; at another α it is explicitly skipped. Grubbs can be masked by multiple outliers. Investigate rather than delete; median/MAD and ISO 13528 Algorithm A remain alternatives.

Mixed models still use Wald z inference; fewer than six independent random groups triggers a warning. Satterthwaite/Kenward–Roger, fixed-effect bootstrap inference, PCA calibrated T²/Q limits and new PLS validation designs are not implemented by this update. Existing fold-wise/group-aware PLS validation is retained.

Descriptive statistics add geometric mean and multiplicative geometric SD for strictly positive data, median/P95 distribution-free binomial-order-statistic intervals, normal-scaled MAD and the existing ISO 13528 Algorithm A estimates. Infinite interval endpoints mean the sample does not support a finite distribution-free bound. No below-LOQ substitutions are introduced. ISO 11843 decision/detection limits, censored-data correlations and a fully general correlated/blank-corrected MS uncertainty model remain follow-up work; 1.0.25 adds a censored group test and conditional per-result MS budgets.


### Validation worksheets and batch review (1.0.22)
Calibration & method validation has an optional Method validation worksheet. Download its CSV template or enter rows directly. Choose the study, compound, condition and replicate; Measured and Reference must use matched units and study definitions. Matrix effect compares matrix and solvent calibration slopes; 100% means no slope effect and Change % reports enhancement/suppression. Absolute recovery compares native-corrected pre/post-extraction spike responses. Relative recovery compares matched pre/post-extraction analyte/IS response ratios with the same internal standard and native correction. Spike recovery compares spiked-minus-unspiked concentration with added concentration. Dilution integrity multiplies the diluted measurement by Factor before comparison with the undiluted nominal value. Stability compares stored/cycled with matched fresh measurements; record times, temperature and cycles in Condition. Carry-over compares the blank response with the preceding high response, not with LLOQ. No storage experiment is inferred from routine IS response trends.

Missing, negative or invalid measurements and zero references remain rows with explanations; they do not become zero recovery or a pass. This is a calculation worksheet, not an automatic SANTE/ICH M10 compliance decision. Use the applicable guideline version, study design, replicates and laboratory acceptance criteria. Worksheet edits are now saved in project files; CSV remains an optional interchange. The worksheet is not automatically linked to a processed batch.

In Target batch → QA/QC, expand Batch review cover sheet to preview counts by check and build a PDF. Categories without eligible checks say Not evaluated. This does not mean the experiment passed or failed. Review Batch completeness separately for failed/unprocessed injections. Keep the complete checks CSV, method, settings and project with the cover sheet. The PDF includes criteria, flagged-row count, manual-integration audit count, UTC time and data/settings SHA-256. Changes to current data, method, calibration, audit, criteria or labels hide the previous PDF until rebuilt. Review the displayed PDF before downloading; a signature line is not an electronic approval.

The general Calibration page retains a valid two-level linear fit and explains why Mandel's linear-versus-quadratic test cannot run with fewer than three distinct concentration levels. A non-significant test does not establish linearity. Zero/negligible quadratic residual variance is reported as not testable, not significant curvature.

Desktop rendering uses modern Streamlit width/iframe APIs when available; older tablet runtimes use feature-detected fallbacks. Python 3.10 or newer is supported; Python 3.12 is the CI-tested recommendation. Third-party package availability may limit newer interpreter versions.

Vendor validation still requires representative real standards, QCs, blanks and samples from each instrument method compared with MassLynx/TargetLynx or equivalent using Peak diagnostics · small ZIP. External mzML reader fixtures are not instrument-method validation. Cache identity uses source path, sizes and modification times rather than multi-GB content hashes; if different contents replace the same path with identical metadata, rebuild the cache before trusting results. Normal copies to new paths get a different cache identity.


### Ecotoxicity sources, regional dossiers and spectrum review (1.0.21)
In Fate & toxicity prediction, expand Find endpoint evidence · databases, literature and imports. The existing endpoint table is retained. The source directory distinguishes direct retrieval, existing connectors, tabular imports, external tools and websites; a link is not an automated connector. Sources cover EU ECHA/IUCLID/EFSA, Swiss Ecotox Centre/FOEN, Danish EPA/DTU, German UBA ETOX, Japanese NITE-CHRIP/J-CHECK, ECOTOX, EnviroTox, NORMAN and other resources. Some dossiers or exports require provider access; native IUCLID .i6z, PDFs and raw ECOTOX ZIP databases are not automatically parsed.

Search ChEMBL identities first and verify structure/salt/stereochemistry before retrieving reported EC10/EC50/LC/IC/AC/growth endpoints. Review organism/receptor, qualifier, units, exposure, evidence type and source citation before adding a record. ChEMBL target descriptions do not automatically become fish, Daphnia, cyanobacteria, AR or ER classifications. Original activity JSON is retained; the selected record can retrieve its original study citation. Europe PMC and PubMed retrieve paper metadata and abstracts where available; a paper hit does not supply a verified numerical EC50. Abstract publication types are retained so reviews are not automatically labelled primary experiments.

NORMAN's NSID service retrieves PNEC reference thresholds. These remain reference records, not experimental EC50. Source rows persist in the project and can be exported or collected into the bibliography. Source records from different databases may describe the same study; they are not automatically counted as independent replicates or pooled. Keep dossier evidence level, region, study reliability, test guideline and underlying original study citation when available.

Use Import source export for CSV/TSV/XLSX worksheet/header preview and explicit field mapping. Current compound names must match. Stage records, then review them individually before transferring to the existing endpoint table. Original rows and references remain available. Predictions/read-across cannot be relabelled as measured, and PNEC/EQS/NOEC/Ki/Kd cannot be relabelled as EC50. Native provider formats need a suitable export or manual extraction with a source citation.

In MS, NORMAN, MassBank and other MS resources appears in the existing spectral/compound managers and non-target workflow. Review SusDat Zenodo release metadata, file size, version and licence before requesting its download. Provider checksum verification precedes local import; the installed list retains source, DOI/version/licence and SHA-256. It is then available offline to suspect screening and annotation. SusDat contributor IDs, CAS, predicted RTI and predicted P-PNEC stay labelled metadata; RTI does not become measured RT and PNEC does not become EC50. Suspect-list membership alone does not confirm a structure. Spectra use the existing MSP/MGF/MassBank importers. mzCloud/mzVault and other restricted resources use their provider website or permitted exports; their proprietary native formats and private APIs are not fabricated as public connectors. Japanese resources include MassBank Japan/MSSJ, RIKEN/MS-DIAL and ReSpect compatible exports.

The spectrum viewer links actual chromatogram points to the nearest matching scan after MS-level/function/polarity/precursor filtering. A selected table row leaves chromatogram focus. It draws finite nonnegative signal points without altering the source arrays, exposes absolute/relative intensity, six-decimal hover masses, full/custom m/z range, recorded/profile/stick drawing and measured/reference colours. A drawing change does not centroid or smooth data. Relative scaling uses each spectrum's full-scan base peak and does not change with zoom. Mirror reference peaks are drawn below zero but hover reports their original positive intensity. Zero-signal cosine comparisons return zero with no matched peaks rather than NaN. Invalid excluded display-point counts are disclosed; original peak rows remain exportable.

EPI Web Suite now exposes organism, duration, endpoint, compound and class plot selection, multi-context comparisons, vertical/horizontal charts and log/linear concentration axes. The former chart was fixed to fish 96-hour LC50; it is now selectable. Every class and endpoint context remains separate. Only source-returned organisms are available: green algae are not relabelled cyanobacteria. Disable the LC50/EC50-only table filter to access returned chronic quantities.

For EPI discrepancies, choose CAS versus SMILES explicitly and inspect property overrides, selected log Kow/solubility, molecular weight/formula, source versions and cache policy. Set EPI default inputs sets CAS preferred with no property overrides; Fetch is a separate explicit action. Refresh can bypass the local 30-day response cache. Compare a saved website JSON/ECOSAR CSV against the current run without changing either set of values. Inputs and percentage differences can be exported. A screenshot alone cannot establish the original model inputs or full precision.

### Combined application review (1.0.20)
All sections remain in one Python application. The review covers shared imports, numerical analyses, plots, chemical/property evidence, ecotoxicity, MS workflows, projects and reports. Existing sections are retained where regression checks pass; a new script is not required for every section.

Property evidence imports now show an Excel worksheet selector, adjustable header row and a 100-row preview before import. Empty sheets or exports show a clear message. Use the long-form evidence template with explicit compound, property, value, units and provenance; a preview does not automatically map an arbitrary QSAR workbook to endpoints. Shared semicolon imports handle mixed integer and decimal-comma columns.

Kinetic decay rates and starting concentrations are constrained nonnegative. Fits require finite nonnegative measurements at three distinct times. The consecutive parent/product model uses the analytic equal-rate limit and a stable nearby-rate formula. Constant-response R² is undefined. A good fitted curve alone does not establish a transformation pathway.

General calibration rejects invalid weights, flat responses and underdetermined designs; inverse quadratic calculations avoid cancellation near a linear model. Standard addition needs a positive slope and dilution factor. Regression validates complete data, log domains, residual degrees of freedom and predictor rank. Correlation p-values stay missing when evidence is insufficient or constant; constant-data Shapiro/Grubbs output is not presented as a valid test. Short sequence alignments and single-scan Waters controls avoid invalid slider bounds.

Report → Review draft before building files displays current headings, notes, tables and charts before export preparation. After Build report files, inspect PDF pages/web view above the download buttons. Changes invalidate the previous downloads. Word pagination may differ from PDF; check the actual exported format before submission.

Interface references include MZmine raw-data overview, Agilent MassHunter batch review, Thermo TraceFinder quantitation review, jamovi results/annotations and JASP export documentation. These inform interaction patterns; JILFEMA does not reproduce proprietary code or claim instrument-vendor equivalence. Links can be credited through the reference-site directory and bibliography.

Validation uses synthetic examples, independent numerical checks, application smoke checks, and GitHub Actions. Live external services, every experimental dataset, physical iPad operation and agreement with vendor-integrated areas remain outside automated validation. Save your project before closing/restarting the local app.

### MS workflow audit and quantitative review states (1.0.20)
The app remains Python-based. R stats weighted least squares, XCMS preprocessing and CAMERA annotation documentation are method references; no R installation or script is required, and JILFEMA does not claim identical XCMS/CAMERA outputs. The reference-site panel includes these documentation sources for optional bibliography credit.

Target methods reject fractional MS levels/functions, nonpositive RT windows and ion masses, negative RTs, self-references and unmarked internal-standard assignments. Compound and m/z remain sufficient to start; optional settings retain defaults. Duplicate injection or file/compound result rows and invalid dilution factors are rejected before quantification. An explicit level table is authoritative: numeric-equivalent IDs match Excel headers, unmapped levels stay missing and are flagged, and IDs are not silently interpreted as concentrations. Ambiguous level headers are rejected. The physical nominal concentrations must be finite and nonnegative.

Calibrations use scaled least-squares design columns for numerical stability, reject flat/non-identifiable fits, report the actual fitted model/weighting/origin and distinguish measured standards from artificial origin fit points. A requested quadratic that falls back to linear is labelled Linear with the requested model retained. Single-point response-factor calibration is explicitly labelled. The fitted concentration range excludes an added artificial origin. LOD/LOQ remain residual-based screening estimates, not a substitute for experimental validation. Negative concentrations, extrapolation below range, missing calibration and missing internal standards are flagged; missing responses are not filled with plausible concentrations. Excluded standards do not set RT or ion-ratio references.

Confirm is a qualifier-ratio check: a ratio alone cannot pass without a retained positive reference and all configured qualifier observations. Reference missing, Qualifier missing, Peak review and RT review are distinct states. Sparse integrations retain their measured area but receive a review flag and are not automatically identified in target screening. Requested identification criteria must have passing evidence; missing criteria no longer count as passes. Peak sampling QA/QC is a screening cue at fewer than three signal-bearing scan times, not a regulatory acceptance threshold. Expected-RT picking requires a local maximum, so a rising tail does not become a false peak; opt-in full-run fallback and manual boundaries remain available. The shaded graph follows the chosen linear, horizontal or zero baseline.

Data viewer spectra can be filtered by acquisition function and polarity. Shared or unavailable RTs use a scan-number selector rather than an invalid equal-ended slider. Stored MRM traces retain their acquisition windows and their existing dedicated review flow. The quick MRM integration report labels both intensity × min and intensity × s; batch quantification uses intensity × s. Empty/nonfinite traces return empty results or readable errors.

Suspect annotation derives missing neutral masses from valid formulas while retaining explicit valid masses and recording the mass source; invalid formulas do not abort all records. Matching MS/MS evidence uses documented polarity, while library precursor and fragment windows include both boundaries. Library imports handle consecutive MSP records without blank separators and filter invalid/nonpositive peaks. Finite-data filters and tolerance validation prevent corrupt spectra from contaminating similarity or feature tracing; ppm, Da and mDa spectral tolerances remain supported. Scores and predictions remain evidence rankings, not proof of chemical identity.

Large gzip XML inputs use indexed reading and extraction-created readers close after use, including failure paths. Waters and converted-vendor cache keys include file-tree sizes and nanosecond modification times, including metadata files. These are metadata fingerprints rather than full file-content checksums. External vendor converters and their licences are still required where applicable; native proprietary decoding is not broadened by this audit.

For small real-data comparisons, open Quan peak → Peak diagnostics · small ZIP → Prepare peak diagnostic ZIP. Download the selected injection/compound traces, actual and requested method settings, processing options and result metadata. The large raw file is not included and no network request is made. Re-create diagnostics after changing extraction or integration. Compare against the vendor result using the same ion/scan selection, tolerance, RT boundaries, baseline and time units. Synthetic regression tests cannot establish agreement with the user's instrument files without such a comparison.

### Quan peak mass tolerance controls (1.0.19)
Quan peak display: Peak zoom is now the default, with a Full run switch above the chromatogram. Zoom uses the detected integration region and surrounding points, including when the selected peak was found by RT fallback outside the expected window. If no peak is detected, a supplied expected RT centers the view; without a usable focus the full trace remains visible. Zoom changes only the displayed range and retains original intensity points and integration results. Sparse views show markers for the actual trace points rather than inventing a smooth chromatographic shape. IS/qualifier overlays follow the zoomed range. The panel reports distinct finite scan times across integration and those with positive matching signal, warning when fewer than three signal-bearing times support the integration; this warning is a screening cue, not a validation threshold. Exact target m/z is displayed to six decimals. A narrow spike may reflect sparse extraction or noise and must not be assumed to be a resolved peak. For carbamazepine [M+H]+ the formula-derived target is about 237.102239; entering 237.100000 differs by about 9.45 ppm and can miss that ion with a ±5 ppm window.

In Target quantification → Data review, expand Mass tolerance · ppm / Da directly below the Quan peak graph. Select ppm or Da and edit the positive ± half-width. The equivalent Da and ppm values are shown for the selected quantifier m/z. Switching to ppm clears the Da override when applied; Da mode mirrors its ppm equivalent without fixing the tolerance to a hard-coded value. This updates the selected compound across the batch, including confirming ions according to the chosen unit.

Apply to method saves the setting for later extraction. The existing plotted areas remain from the processed method and the page marks extraction changes for reprocessing. Apply and reprocess batch re-extracts every active injection and recalculates results with the current method. Current processed and requested extraction widths are shown separately. Raw source files/runs must be loaded; a saved trace cannot recover ions excluded by its original window. Stored MRM/SIR acquisition windows cannot be altered with these controls. Hidden method settings, scan filters, internal standards, RT fallback and manual integration boundaries remain active. Wider mass windows may include interfering ions, so review peak identity and qualifiers after changing tolerance.

### Source credits, bibliography and developer notice (1.0.18)
Open Report → Credits & references · bibliography. Collect retained property, EPI/ECOSAR, Toolbox, endpoint, mode-of-action, biology and method references. Collection is based on saved provenance, not proof that every row was used in your final analysis. Review Include and context for each record. Sources without retained metadata must be added manually; imported files do not automatically reveal their original bibliography. The reference-site directory can add explicitly selected sites to this registry without claiming those sites supplied measured values.

Edit author, year, title, provider, version, DOI, URL, access date, original reference and licence/attribution; save edits before exporting. Missing authors and publication dates remain missing; APA-style draft uses n.d. rather than inventing a year. Unstructured references are kept verbatim and need metadata review for publication-quality APA formatting. Choose APA-style draft or Numbered reference list, download text/source CSV, or add Source bibliography to the report for Word/PDF/HTML exports. Source inclusion in the bibliography is separate from selecting analytical values; references persist in project files.

Include installed software credits inventories installed dependency metadata and licence labels, not only packages proved to have produced a particular result. Review the selected credits and package-specific citation guidance. This inventory is not a full legal licence audit and does not replace third-party licence notices. Adibia .U. Nathan is credited in the main source headers, package metadata and sidebar About JILFEMA, with Copyright (c) 2026 Adibia .U. Nathan. All rights reserved. See COPYRIGHT.md. An open-source licence has not been added.

### Minimal target method and checkbox imports (1.0.18)
Developer credit: Adibia .U. Nathan. Open About JILFEMA in the sidebar to view the app credit and version.

Quantification RT fallback: enable Search full run if no peak is found near the expected RT in Settings and processing, then process the batch again. The extractor retains the full chromatogram for each selected m/z/scan channel, tries the expected window first, and searches the full trace only if that peak is absent or below minimum S/N. This is part of batch quantification, not only the data viewer. Mass tolerances, MS level/function, precursor and polarity remain active. Outside-window candidates keep their measured area and actual RT but receive review flags and RT review confirmation. This does not confirm chemical identity. Missing RT already searches the whole trace; per-compound Full-run RT fallback is also available as an optional column. Changing fallback invalidates cached extraction settings; existing manual boundaries are respected. Full-run traces use more memory. Charts retain the Horizontal/Vertical switch under Chart options.

Target quantification accepts Compound and m/z alone. Start with the two visible columns; Optional compound columns adds RT, formula/adduct, Da/ppm tolerances, internal standards, polarity, MS level/function and other settings to the same editor. Hidden settings remain stored and active. Missing fields default to no internal standard, MS1, 5 ppm and unrestricted RT searching. For existing stored methods, their configured settings are retained. Enter expected RT to constrain peak selection when available. Formula/adduct can still calculate m/z if the mass is blank. Peak areas and responses can run without calibration; calculated concentrations need standards and known levels. See examples/target_minimum.csv.

Is internal standard is normalized to true/false before editing, importing, preparing calculations and reopening methods. Empty/NaN fields mean false; accepted explicit values include True/False, Yes/No, 1/0 and ISTD/analyte role labels. The text False is false, not a truthy string. Invalid nonempty flags produce an actionable error rather than being silently guessed. Blank subtraction checkboxes are similarly normalized, with blank meaning the existing default true. Optional text-selector columns are converted to text before the editor to prevent the next dtype mismatch. Numeric m/z validation and duplicate-compound checks remain active.

GitHub Tests now offers an optional manual Quantification and endpoint regressions suite on the chosen operating systems; pull requests and the default manual selection continue to run the full suite. Windows launcher checks remain included. No app publication or deployment is involved.

### Compact endpoint table and horizontal chart (1.0.17)
Fate & toxicity prediction now uses a compact comparison as the default endpoint table. Choose 50%, 10% or all effect levels, compounds and organisms. Columns to display adds or removes columns without deleting evidence; exports of the compact view use the displayed columns. Show source beside each value optionally adds provider names inside endpoint cells; the separate Data Source column can also be hidden or restored. References remain saved when source labels are hidden. More filters contains exact endpoint types and data sources. Study details and references expands the original records within the same view.

Choose results and sources selects one result per compound, organism, endpoint and unit when alternatives exist. Exposure hours and evidence type remain in each compact cell; fish LC50 is never renamed EC50. No data means missing under the current filters, while Choose result means alternatives need review. Results are not automatically pooled into medians and row counts are not represented as study counts. Reviewed selections persist in project files; changed structures or records require a new choice. Display choices do not overwrite model inputs or PNEC/GHS calculations.

Charts default to horizontal logarithmic concentration axes and the selected table results. Chart options offers all filtered evidence, vertical layout and organism selection; Chart colours retains palette, shades and custom colours. Bounds remain in the table and are omitted from exact-value bars. Aquatic mg/L and receptor nM remain separate. Excel exports include Comparison, Selected evidence and All filtered evidence sheets. Empty Toolbox responses now disable CSV export and show a diagnostic message; raw JSON remains available. This does not recover records absent from a Toolbox response.

### Modes of action and targets (1.0.16)
Open Mode of action · mechanisms, targets and biological context in Fate & toxicity prediction or the MS Compound property table. Review structure-matched offline mechanisms, targets, action type, organism relevance and source references. Enable Online look-ups to retrieve PubChem mechanism references for selected structures; unknown mechanisms remain unknown. Add/import referenced mechanisms, hypotheses or predictions and save CSV/JSON or a project.

Agonists activate receptors, antagonists block receptor activation, and inhibitors reduce target activity. EC50 alone does not establish a mechanism. Clinical pharmacological targets do not automatically explain cyanobacteria or aquatic toxicity. Structural screening alerts are available separately and never replace the actual mechanism evidence. See docs/mode-of-action.md.

### Cyanobacteria, AR/ER and EC10/EC50 views (1.0.15)
After resolving the compounds in Fate & toxicity prediction, use EC10 / EC50 endpoint table and plots. Filter 10% or 50% effect levels, exact measure (EC/LC/IC/AC/ErC/EyC), all or selected compounds, biological groups and sources. Plot only Cyanobacteria, Fish or Daphnia if desired; receptor nM results use a separate chart from aquatic mg/L results. Untick Show the fate/PBT summary to keep an endpoint-only view.

Add/reference/import cyanobacteria, AR (androgen receptor) and ER (estrogen receptor) data in the additional-evidence panel. Retain cyanobacteria species/strain and exposure time; retain AR/ER subtype and agonist/antagonist/binding mode. AR/ER is unrelated to the growth-rate prefix ErC. pEC50 conversion, qualifiers and original units are preserved. Confirm source context when transferring a retrieved Toolbox endpoint. Save additional JSON or a project for offline reuse. No green-algae-to-cyanobacteria substitution, EC10-from-EC50 guessing, or automatic inclusion of receptor activity in aquatic PNEC/GHS screening occurs. See docs/effect-endpoint-filters.md.

### Local QSAR Toolbox and MS source checks (1.0.14)
In Ecotoxicology → Fate & toxicity prediction, resolve your compounds and choose **OECD QSAR Toolbox (local)** as the results source. Keep Toolbox WebSuite running on the same laptop, enter `http://127.0.0.1:61410`, enable local requests and click **Connect and check Toolbox versions**. Match compounds, choose verified ChemIDs, load/select calculators, then run them in batch. Endpoint data include metadata, qualifiers and ranges; QSAR results include domain checks and references. Save evidence CSV/JSON or your project. This connector uses the supplied WebAPI v6 contract; the live laptop connection needs your local test. No internet switch is required. In the MS Compound property table, tick Show local QSAR Toolbox property connector to use the same source workflow there. Tablet clients review saved evidence rather than connecting to a laptop's localhost. See docs/toolbox-connector.md.

MS target review now rejects duplicate injection filenames, checks cached traces against source path/size/modification metadata, and hides old areas if the source changed. Only active injections contribute peak rows; an all-Skip list is explained. Metadata checks are not full file-content checksums. Reopened project traces remain reviewable without raw files.

### EPI Suite / ECOSAR source and chart controls (1.0.13)
In Ecotoxicology → Fate & toxicity prediction, resolve the compounds, select **Prediction results source → EPI Web Suite / ECOSAR**, enable Online look-ups and click **Fetch EPI Suite / ECOSAR predictions**. Default CAS lookup uses EPI-selected inputs; SMILES-only requests or explicit property overrides can differ. Review each chemical class, endpoint, exposure duration, solubility/domain warning and original model alert. Predictions are not measured values and are not automatically averaged into PNEC/GHS/PBT assessments. Save full evidence JSON for offline import and project reuse. EPI ECOSAR CSV imports retain available columns but cannot restore missing source metadata. See docs/episuite-connection.md.

EPI fate summary cards show BCF, BAF, log Koc and log Kow. Detailed evidence includes BIOWIN and distinct Arnot–Gobas/trophic-level variants. Enable Also retrieve physical properties and additional fate models for melting/boiling point, vapour pressure, Henry’s law constant, log Koa and other available fate outputs. Fish biotransformation half-life is not environmental degradation half-life; unavailable HYDROWIN rates are not invented.

OECD QSAR Toolbox 4.9 supports a separate self-hosted WebAPI. Start Toolbox WebSuite or LMC.Toolbox.WebAPI.exe locally before using the 1.0.14 connector. The development workspace has not connected to the laptop instance; see docs/qsar-toolbox-local-connection.md.

The local baseline model is separate from ECOSAR; its previous 1,000 mg/L display cap has been removed. High baseline values do not establish safety. Uploaded Name and SMILES columns now retain compound names for charts. Edit short names for structure-only inputs under Compound names on charts. Chart colours supports palettes, continuous shades and custom pickers; changes follow into chart exports.

### Referenced properties and target review (1.0.12)
Choose a preferred online provider; fallback providers fill gaps. In Compound properties or Effect concentration prediction, expand Property evidence to review values, citations, conditions and units, import other referenced parameters or save compounds for offline reuse. Alternative values are retained, not averaged. ECHA and QSAR Toolbox are reference/import workflows; EPI Web Suite now also has direct property/ECOSAR retrieval in ecotoxicology.

Target methods now include Polarity. From adduct keeps acquisition channels separate; Positive/Negative require matching metadata, and Any deliberately allows mixing. Changed extraction settings show a reprocessing report. The batch overview includes failed/unprocessed injections and missing traces without inventing measurements. See docs/property-source-workflow.md for details and validation limits.

### Starting JILFEMA
- **Windows:** double-click `start_windows.bat`.
- **Mac:** double-click `start_mac.command`. The first time, right-click it → **Open** → **Open**.
- **Linux:** run `./start_mac_linux.sh`.
- **Tablet / iPad / Android:** open the JILFEMA web address in the browser, then **Add to Home Screen**
  (see `tablet/README.md`).

JILFEMA opens in your web browser at `http://localhost:8501`. It runs only on your computer: your data are not
uploaded anywhere, and after the first start no internet is needed.

### Windows installation and long paths (1.0.7)
WinError 206 during pip installation means a package path is too long for Windows. Deeply nested ZIP
folders can trigger it. The Windows launcher now creates its Python environment under
%LOCALAPPDATA%\\JILFEMA\\v\\<id>, independently of the ZIP folder. The ID depends on the Python interpreter
and requirements. The application source and scientific data can stay in their existing locations.
Python 3.10+ and internet are required for initial package installation. Later launches reuse the environment;
a changed Python interpreter or requirements creates a separate environment. A failed installation is retried
on the next launch and is never marked complete. The launcher does not modify the Windows registry.

For an older ZIP: move the app so start_windows.bat is directly in C:\\JILFEMA, delete its partially installed
.venv directory, then launch again. Moving an existing virtual environment does not reliably repair it.
The new launcher ignores the old in-app .venv; it does not delete it automatically. Avoid extracting the same
long ZIP-name folder inside another copy of itself.

An optional JILFEMA_VENV environment variable selects an absolute custom runtime folder, such as
C:\\JILFEMA_env. Set it in Command Prompt with set "JILFEMA_VENV=C:\\JILFEMA_env", then run the launcher in
that same Command Prompt. The launcher prints the actual environment path. For diagnostics or running tests,
python windows_setup.py --python-path prints the runtime interpreter path without installing packages; use
that full quoted path instead of the older .venv\\Scripts\\python commands. To rebuild a broken environment,
close JILFEMA, remove or rename only that runtime directory, and launch again. macOS/Linux launchers continue
to use their existing in-app environment.

### The screen
- **Left sidebar:** choose a **Workflow**, then its **Analysis**. Related analyses are grouped under Start & data,
  MS · targets & screening, Statistics & modelling, Method development & QC, Chemical & biological analysis, Charts & reporting, and
  Help & guidance. Switching workflows keeps the current data loaded. Existing help shortcuts still open the
  matching analysis directly. The data loader and Plot settings are below the navigation.
- **Main area:** the module you chose. Most modules have a **Function** list or **tabs** at the top.
- **❓ How to use this page** (top of every page) opens the help for that module.

### Loading data
1. In the sidebar, **Upload** a CSV or Excel file, or choose **…or load an example** → **Load example**.
   For an Excel workbook choose **Sheet**; changing the sheet loads that worksheet and replaces the current table.
   Save or download manual edits before changing the source worksheet.
2. Open **🏠 Data** to see the table. You can edit cells, paste values and add rows; click **Apply edits**.
3. Use one row per sample (or measurement) and one column per variable; put names/groups in text columns and
   numbers in numeric columns. Use a dot as the decimal separator.

LC-MS files are loaded separately, under **🧬 MS identification → 📂 Import & convert files**.

### Batch review, suspect / non-target screening and TPs (1.0.6)
Target screening shows review required when a peak is present but S/N cannot be estimated. The S/N criterion
is unavailable (–), identification is withheld, and the screening matrix shows ?. This is distinct from not found.

Target Data review now has a Review filter: All results, Needs review, Not found, or Manual integrations.
The compound list and sample table follow that filter, with result and review counts. An expected missing
peak in a blank is not queued by itself as a problem. No configured flags does not mean confirmed identity.
Vendor report parsing keeps IS Area, Primary Flags, S/N, Quan Trace, IS# and standard concentration for review.

In Non-target screening, use Survey function selection and Survey polarity to restrict feature detection and
raw gap filling consistently. Indexed gap filling loads exact intensities only inside the feature RT window.
TP adducts are screened in their matching polarity, and a flat baseline is not a candidate peak. For your MSᴱ acquisition choose the low-energy survey channel from the actual
method; function number alone does not establish collision energy. Explicit polarity separates mixed-polarity
scans. Feature detection remains threshold-dependent and does not guarantee every chemical is detected.
Opening an aligned feature in the workspace converts aligned RT to its estimated raw RT and preserves an
explicitly selected survey function. Verify its raw apex. Rebuilding the table clears previous annotations.

Suspect mass matches are level 5 candidates, not identified structures. Annotation shows candidate origin,
parent/generation when available, RT source, evidence and confidence notes. A library score plus database RT
can support a candidate but cannot automatically establish level 1. To record a genuine reference-standard
comparison in your own suspect CSV, supply Reference standard verified = true, with measured RT and spectral
evidence. Level 4 likewise requires Formula verified = true with isotope support; one formula in the database
is insufficient. These flags record your verification, not an independently audited identification.

In Transformation products, Use this TP list in suspect / non-target annotation sends the current parent and
predicted products to Annotation & scores. Tick Include predicted TP suspect list there and Annotate. Parent,
generation, reaction and heuristic prior are retained where available. Predicted likelihood is not measured
presence or an identification probability. TP search offers explicit survey function/polarity and labels
mass-window peaks as unconfirmed; unavailable S/N remains unavailable. Change the list/files/settings and
search again to refresh. A new candidate list or annotation settings likewise requires Annotate again.
Automatic annotation uses precursor-linked MS2; MSᴱ high-energy MS1-labelled fragments require acquisition-role
and co-elution review in the workspace. Neither mass matching nor a predicted reaction confirms a TP.

The design review references MassLynx/TargetLynx, Xcalibur Quan Browser, MassHunter Quantitative/Qualitative and
TraceFinder. See docs/vendor-workflow-review.md for official sources, implemented changes and remaining work.
JILFEMA does not reproduce proprietary vendor algorithms; numerical agreement needs representative raw-data
validation. Da and ppm extraction options remain available and unchanged by these screening improvements.

### Online phylogeny and phenotype workflows (1.0.11)

Enable **Online look-ups** in sidebar → Online services; searches happen only when you press a lookup button.

- **Sequences & phylogeny → Find sequences online (NCBI):** search nucleotide/protein records by organism,
  marker/gene or accession. Choose a maximum record length (default 10,000), review the hits and tick **Use**.
  Download up to 20 selected records; the workflow accepts at most 100,000 symbols per sequence and 500,000 total.
- Save **FASTA**, **GenBank** and the **references CSV** locally. GenBank retains source annotations; metadata
  include accession.version, organism, strain/isolate where reported, source URL and UTC access date.
- **Use for alignment and phylogeny** loads the downloaded sequences into the existing local tools. Choose
  homologous markers and suitable taxa before alignment; sequence similarity does not establish phenotype.
- **Use as identification reference set** makes the downloaded FASTA available in **Identify sequences**.
  Uploaded/path references take precedence. Online-reference hits include source URLs and citations.
- Active sequence citations and downloaded reference sets are retained in saved **.jilfema** projects. The
  active source-reference download is available while working through alignment and trees.
- **Phenotype & observed effects**, available in both Ecotoxicology and Sequences & phylogeny, offers:
  **PubChem assay observations** by compound CID, with text filtering and assay-description/protocol retrieval;
  and **PubMed** organism/phenotype literature searches with PMID, DOI, paper metadata and references.
- Select an **AID** and **SID** (assay and substance record) and choose **Fetch detailed reported assay readouts**
  when summaries omit values. Endpoint/type, relation, value and units are retained as separate provider fields
  in long format; numeric values, depositor IDs, study PMIDs/DOIs and raw JSON references are exported.
- PubChem activity outcomes and strings/units are kept as reported, including qualifiers and missing entries.
  Inspect assay context: enzyme/cell screens are not automatically organism phenotypes. Active/inactive does
  not establish antibiotic resistance; activity values are not automatically EC50/LC50/MIC. Do not pool
  different organisms, strains, endpoints or exposure durations without a justified study design.
- **Use filtered observations as data table** loads that table for local review. Literature records identify
  papers to read; the app does not infer observed effects from titles. Save protocol JSON and reference CSV
  files for offline use. These observations remain separate from structure-based toxicity estimates.
- Source references include database IDs, URLs and access timestamps. Cached answers can be up to 30 days old;
  access time is not publication date. Only search terms/public IDs are sent, not loaded sample sequences.
- NCBI requests are spaced to respect its no-key limit. Service/network errors are shown for retry.
  Browser-worker lookups depend on service CORS/network support; physical iPad operation remains unverified.
  Sequence processing requires Biopython; public lookup tables do not require RDKit.

References: [NCBI E-utilities](https://www.ncbi.nlm.nih.gov/books/NBK25501/),
[PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest), and the downloaded record-specific references.

### Offline compounds and optional online discovery (1.0.10)

- Your 26 primary compounds remain available. **Extended compounds (built in)** adds 68 compounds,
  including 36 antibiotics across 12 classes, plus other pharmaceuticals, hormones and pesticides.
  Together with Example suspects, 124 distinct named structures are bundled offline.
- In **Compound property table** or **Fate & toxicity prediction**, choose **All offline compounds** or
  **Saved compound list** and filter by class. No internet is needed for those stored structures.
- **MS identification → Find compounds online** and **Ecotoxicology → Find compounds online** share a PubChem finder.
  Enable **Online look-ups** in Online services, then explicitly search names/CAS (one per line), **CID 2519**,
  a formula, or a **neutral monoisotopic mass** and ppm tolerance. Ion m/z needs conversion to neutral mass.
- **Find compounds online** is also an input choice directly in property and toxicity prediction pages.
  Tick the compounds to use, then run the calculation. Results are not restricted to the primary list.
- **Save selected to shared Online compounds list** keeps structures and citations locally. Select that database
  in Peak explorer / non-target annotation, select saved names as TP parents, or use it as an offline input list.
  The CSV download provides portable identities and references. Saving updates same-name entries in this list.
- Random examples sample CID integers **1–1,000,000**, with at most three attempts per requested entry.
  Missing entries are skipped. This is exploratory and is not representative of PubChem or environmental samples.
- Source, identifier, **Source URL**, **Accessed (UTC)** and **Reference** are retained in saved records.
  Reference is shown by default in property/prediction output; source fields are available in the column selector.
  PubChem responses may use the existing 30-day cache: the timestamp records access, not upstream publication date.
- PubChem supplies compound identities, not measured effects for these predictions. Calculated log Kow,
  solubility, toxicity and PNEC remain estimates with their own methods in Sources. Check model applicability,
  especially for antibiotics and other specifically acting chemicals; a structure alone does not validate toxicity.
- Target quantitation still requires a validated formula/adduct, RT, extraction method and calibration standards.
  A downloaded structure is neither a spectral-library match nor confirmation that a compound is in a sample.
- Tablet online access needs an internet connection and browser support for the service. Structure predictions
  additionally require RDKit in that browser runtime; saved data do not remove that requirement.

### Formula and numeric entry (1.0.8)
Formulas accept ordinary digits and Unicode subscript counts copied from documents, for example C15H12N2O
or C₁₅H₁₂N₂O. Ordinary and Unicode whitespace is ignored. Superscript isotope labels and charges in a formula
are not silently converted into atom counts: use supported formula syntax and put the ion in Adduct.
Copied superscript +/− signs are normalized in the Adduct field.

For carbamazepine, C15H12N2O with [M+H]+ gives approximately m/z 237.102239. Leave m/z blank to calculate it
from the formula/adduct; an empty adduct then defaults explicitly to [M+H]+. Select the correct adduct for your
acquisition, especially negative mode. An explicitly entered m/z is retained, even if rounded. The compound
editor warns when its MS1 mass differs from the formula/adduct mass by more than 5 ppm. This is an advisory
cross-check, not a change to your chosen ppm or Da extraction window. For example, 237.1 differs by about
9.45 ppm and can miss the theoretical ion with a ±5 ppm window.

Method numeric fields accept a decimal dot or comma: 237.1022 / 237,1022; 0.5 / 0,5; 0.05 / 0,05.
Do not include thousands separators or unit suffixes in numeric cells. Ambiguous/malformed numeric text is
reported with its field name rather than silently replaced by a default or formula-derived mass. Blank optional
values retain their documented defaults. A missing expected RT is allowed, but warns that automatic selection
searches the entire extracted trace. Enter the method RT and RT window to restrict the peak search.
For More qualifier m/z lists, use decimal dots and semicolons between ions; that text-list field uses commas as separators, not decimal marks. Standard/QC Level values are treated as concentrations unless a level table maps their identifiers to actual concentrations. If your 9/10 entries are level IDs, supply their concentration mapping rather than using those IDs as concentrations.
An invalid compound entry shows its specific error without the misleading additional Add at least one
compound message. The Windows short-path installation fix and both adjustable Da and ppm settings remain.

### Keep ppm and compare Da extraction windows (1.0.5)
The compound list retains Tolerance (ppm), with the existing default ±5 ppm. The optional Tolerance (Da)
column adds a symmetric ±Da half-width. Leave Da blank to use ppm; a positive Da value takes precedence
while preserving the original ppm entry in the editable compound list. Clear Da to return to that entry.
The Active mass windows → Da ↔ ppm preview shows the active quantifier window in both units and its
lower/upper m/z. The effective prepared/exported method reports the active equivalent ppm.

Formula: ppm half-width = Da half-width / target m/z × 1,000,000. At m/z 296.0240,
±0.10 Da = ±337.81 ppm; ±0.09 Da = ±304.03 ppm; ±0.05 Da = ±168.91 ppm.
If the vendor's setting denotes total width, divide it by two first: total 0.10 Da means ±0.05 Da.
An extraction window is not instrument mass accuracy. A wide window can include interfering ions;
compare chromatograms, blanks, standards, qualifiers and measured masses before accepting a method.

For MSᴱ, select the actual low-energy function used for quantification (Function 1 in the user's method),
plus the MS level recorded in the imported file. Do not infer MS level solely from function number.
Reprocess original files after changing the mass window. In Da mode each confirming ion uses the same
Da half-width; in ppm mode each uses the same ppm half-width, so a single ppm conversion only matches
the Da window at the quantifier's mass. Stored MRM/SIR chromatograms retain their acquisition windows.
Existing ppm-only methods remain usable; no Da value is added automatically to them.

### Target peak detection and response diagnostics (1.0.5)
The target workflow selects one quantification peak per compound per injection; it does not label every
chromatographic peak as that compound. Review co-eluting candidates, mass accuracy, qualifiers and spectra.
Each result now includes Detection status, finite trace-point count, points in the expected RT window and
maximum extracted intensity. These distinguish no extracted trace, no positive XIC, insufficient RT coverage,
no positive integrated peak and rejection below minimum S/N. Missing MS data are not proof of absence.

Area is integrated original XIC intensity × seconds after the selected baseline correction. Vendor software
may report intensity × minutes or apply different baseline, smoothing and peak boundaries; compare identical
ions, functions, time units and boundaries. Area is not normalized to a base peak of 100. Response uses the
accepted area or height and is divided by the internal-standard response when assigned. A measured candidate
area may remain visible even when S/N rejection makes its quantification response zero.

RT edits now invalidate cached integration results. Changes in scan function, MS level, precursor, confirming
ions or mass tolerance require reprocessing and cannot reuse the old extracted trace. Weak mass-window sums
are protected from numerical cancellation by very intense unrelated ions. No fixed intensity floor is used
for S/N: without a measurable noise estimate S/N is unavailable and the peak is flagged for review rather
than assigned a fabricated value. This flag does not establish detection or quantification limits. For method
validation compare representative low standards, blanks and real acquisitions against your validated method.
After installing this update, process the batch again from the original files. Previously saved traces cannot
recover intensity already lost during extraction. The improvements have synthetic regression coverage;
agreement with the user's MassLynx areas has not yet been established.

### Calibration and internal-standard review fixes (1.0.5)
Internal-standard stability now explicitly uses numeric responses and reference means, including empty string-typed tables. Missing, nonnumeric, nonfinite or zero-reference responses produce unavailable percentages rather than a division crash. Check that each internal standard has numeric responses and a positive mean in Standard injections; unavailable values are not a stability pass.

A batch may contain samples but no standards with assigned nominal concentrations. The calibration chart
now stays open and displays “No usable standards” instead of raising KeyError: Nominal. The model/weighting
comparison also handles this case. Check that calibration injections have Type = Standard, that their
Level values match the per-compound concentration table, and that standards have not all been excluded.
This fix does not assign concentrations automatically or create a calibration from unknown samples.
Calibration summary also handles batches with zero to five analytes: it shows all available curves without a slider, or an explanation when no analytes are present. Larger batches offer a valid curve-count slider that adjusts when batch size changes.

### Linked sample lists and large imports (1.0.4)
On desktop, open **MS identification → Import & convert files → Sample list → linked data files**.
Enter the local path of an exported CSV, TXT, TSV or XLSX sample list. Native MassLynx `.spl` and
TraceFinder `.sld` lists must first be exported to a supported table format.
Use a File / File name / Data file column; optional Sample name, Type, Level, Dilution factor,
Group and Batch columns carry sample metadata. Missing Type defaults to Sample. Keep filename
extensions when several formats share a name. A template is available in the importer.

Keep the list beside the data, in a folder with a Data subfolder, or in a MassLynx SampleDB folder
beside Data. You can also select a replacement data folder after moving a project. Explicit paths
are supported. Preview the resolved paths before opening: missing or ambiguous active rows block
import; Skip rows need no data. Found means the file exists; its reader validates it when opened.
Vendor RAW folders still need a supported reader or conversion; listing a file does not add reader support.

Choose **Open listed runs** to inspect spectra, or transfer the list to target quantification.
The target batch also offers the linked-list source directly. Standards, blanks, QC and dilution
factors carry through; per-compound standard concentrations still need the batch level table.
Non-target setup receives sample groups, batch and sequence order, with standards initially excluded
from study samples. Review those roles before processing. Paths refer to the computer running JILFEMA;
this workflow is not available in the tablet browser build.

The desktop upload limit is now **30 GiB per file** (30720 MiB; restart after updating).
Browser uploads still consume memory; for large acquisitions prefer local paths or linked sample lists,
which bypass the browser upload buffer. Upload staging hashes and writes bounded chunks, skips already
loaded uploads and requires explicit retry after failures. Compressed mzML/mzXML use indexed reads,
with expanded disk caches separated by source path, size and modification time. Allow sufficient disk
space for decompression and indexes. The limit is configured and browser-checked; a physical 30 GiB
upload and Windows/vendor-reader validation have not been performed in development.

Project format 2 preserves floating-point table values, including trace concentrations, and nanosecond
timestamps. Existing format 1 projects remain readable, but values already rounded by an older save
cannot be recovered. Older JILFEMA versions cannot open format 2 projects. Raw MS data remain external;
keep the sample list and data folder together when moving your analysis.

### Projects: continue later or share
In the sidebar, **💼 Project (save / open)**:
- **💾 Prepare the project file**, then **⬇️ Download**: one `.jilfema` file with the data, the settings of every
  page, the report contents and the activity log.
- **📂 Open the project** continues exactly where you stopped (also on another computer). The data checksum is
  checked when the project is opened.
- On a computer, everything is also **autosaved** to `~/.jilfema/autosave.jilfema`; *Restore the last session*
  brings it back after closing JILFEMA. Untick *Autosave* to stop this.
- Loaded MS files are not stored in the project (they can be very large); reload them.

### Help, chat and JILFEMA AI
Open **❓ Help** and choose in *What would you like to do?*:
- **💬 Chat & suggestions:** ask in your own words. The offline assistant answers from this help, suggests
  analyses, charts and tests for your loaded data, says what to try when something fails, and walks through
  workflows (type *next*).
- **🧠 JILFEMA AI** (computers only, optional): a language model that runs on your computer and writes the answers
  in its own words from this help and a summary of your data. Set it up in the chat's *🧠 JILFEMA AI* box:
  install the engine if asked (browser version), choose a model (small 1.1 GB recommended), download it once.
  Nothing is sent anywhere. It can be wrong: the help passage it used is shown under each answer.
  *Settings:* how much of the processor it may use, and when to free its memory after use.
- **🪄 I can set this up:** when you ask for an analysis in the chat (e.g. *compare Result between labs*, *EC50
  of Growth_rate vs Concentration*, *how many replicates do I need?*), the chat proposes the page and settings
  with your column names; **Apply** opens the page with them filled in. Check the choices before using results.
- **📚 Browse the help & demo charts**, **🔎 Quick search**, **❔ Questions & what to try**, **🌐 Translations**.

### Charts and exporting
- Every chart has a toolbar (top right): **camera icon** = save as PNG/SVG (set the format and resolution in
  *Plot settings*), zoom, pan, and **double-click** to reset the zoom.
- **✏️ Edit chart** (above every chart): title, axis titles, axis ranges (min/max), log axes, font size, height,
  grid lines and legend position. The edits are used in the image export and in the report; **↩️ Reset** undoes them.
- **Plot settings → Plot style** changes the look of all charts (publication styles, and ggplot2, ggpubr,
  cowplot, hrbrthemes and ggthemes looks). **Export size** can be fixed in cm at a chosen dpi (as R ggsave).
- **➕ Add chart to report** / **➕ Add table to report** collect results for **📄 Report**.
- **Download table (CSV)** under every table.

### Saving your work
JILFEMA keeps results while the browser tab is open. Save what you need: download tables, export charts, or build a
report (Word, PDF, HTML, Excel) under **📄 Report**. Closing the tab clears the session.
"""

TOPICS = {
    "🚀 Getting started": GETTING_STARTED,

    "🏠 Data": """
- **Instrument and matrix flexibility:** Waters Xevo G3 QTof is a main use case; Agilent LC-HRMS and other
  acquisitions can use the same downstream workflows via supported importers/converters or centroided mzML.
  Check import warnings, polarity, MS level, retention-time units and whether MS/MS is available. Direct vendor
  support varies; an instrument name alone does not guarantee that every acquisition can be read directly.
  Workflows also apply to matrices beyond wastewater.
- **Your chemical analysis workflow:** Target analysis opens the quantitation batch; Suspect screening and
  Non-target analysis open the shared feature-processing workflow under MS identification. Import & inspect
  MS files opens the importer. These buttons preserve the current data.
- **Target:** standards → calibration and internal standards → sample concentrations → QC and reporting.
- **Suspect:** process features → Suspects or annotation view → candidate list matching → review MS/MS,
  retention time and reference-standard evidence. A mass-only match is a candidate, not a confirmed identity.
- **Non-target:** detect and align centroided MS1 features → blanks/QCs → compare samples → annotate and
  investigate unknown features. Use the same feature table for suspect matching to avoid duplicate processing.

- Shows the current data set; edit cells, paste from Excel, add or delete rows, then **Apply edits**.
- **Download data (CSV)** saves the edited table.
- **Column types** shows which columns are numbers and which are text. A numeric column read as text usually
  contains a unit or a "<LOQ" entry.
- **Empty cells and codes:** leave a cell empty when there is no measurement. When a file is loaded, codes such as
  `NA`, `n.a.`, `-`, `missing`, `not measured` become empty cells; decimal commas are read as numbers.
  **Below-limit entries** (`<0.5`, `n.d.`, `<LOQ`) are *not* missing and are kept as written.
- **🧩 Missing and below-LOQ values** (appears only if the data have empty cells or below-limit values):
  - *Overview*: empty cells and below-limit values per column, complete rows, and a map of the gaps.
  - *Below the limit (ROS, Kaplan-Meier)*: statistics without substituting arbitrary numbers, with a ROS
    probability plot. Write `n.d.` as `<0.05` (with the limit) so it can be used.
  - *Convert <LOQ to numbers*: new columns for the other modules (ROS values, LOQ/2, LOQ, 0 or empty), e.g.
    `Diuron [ROS]`; the original column stays.
  - *Fill in empty cells*: new `… [filled]` columns (iterative PCA, nearest neighbours or median) and a column
    counting the filled cells per row. Filled values are estimates: say so when you report.
  - *Multiple imputation (MICE)*, as the R package mice:
    - missing-data patterns (md.pattern);
    - Little's test of whether values are missing completely at random;
    - m imputations by chained equations with predictive mean matching, with convergence and observed-vs-imputed
      plots;
    - pooled means and a pooled regression (Rubin's rules), compared with complete rows;
    - download of all imputed copies.
- **Each analysis** leaves out only the rows that are empty in the columns it uses, and shows a note like
  *ℹ️ 23 of 30 rows used; 7 left out because of empty cells in: Na (3), Ca (5)* when that happens.
- Load a new file or an example any time from the sidebar; the modules always use the current data set.
- **🔌 Instrument file** reads exports as the instrument software writes them:
  - plate readers (Tecan, BMG, BioTek Gen5, SoftMax and others): every 8 × 12 block (A–H × 1–12) in every sheet
    with its label, well lists (A1 or A01) and kinetic exports with one column per well. **Send plates** puts them
    in *🐟 Ecotoxicology → 96-well plate test → Readings*, or use all plates as one table (one row per well);
  - ICP-MS and quantitation reports (MassHunter, Qtegra, Syngistix, ChemStation, TargetLynx, Chromeleon …): title
    lines are skipped and two or three header rows are joined (e.g. *75 As [He] Conc. [ppb]*). '<0.1' and 'n.d.'
    are kept as written (for ROS / Kaplan-Meier) or left empty, as you choose.
""",

    "📊 Descriptive statistics": """
1. Load data, open **📊 Descriptive statistics**.
2. Choose the numeric columns; optionally **Group by** a text column (e.g. site, lab, treatment).
3. Read the table: n, mean, SD, RSD %, standard error and confidence interval of the mean, median, quartiles,
   min/max, skewness, kurtosis and the Shapiro-Wilk normality p-value.
4. **Distribution plots:** a histogram with a box plot on top (coloured by group) and a normal Q-Q plot.
5. **If** some columns contain values below the limit (`<0.5`, `n.d.`), a second table gives their mean, SD,
   median and P95 by ROS and Kaplan-Meier instead of substituting LOQ/2.

Tip: RSD % is the usual precision measure in analytical chemistry; check normality before using t-tests.
""",

    "🧪 Hypothesis tests": """
Choose the test from the list:
- **One-sample t-test:** your results vs a reference or certified value (e.g. CRM, trueness).
- **Two-sample t-test:** two groups (two labs, two methods on different samples).
- **Paired t-test:** two methods measured on the *same* samples.
- **F-test:** compare the precision (variance) of two groups.
- **One-way ANOVA + Tukey:** three or more groups; Tukey shows which pairs differ.
- **Two-way ANOVA:** two factors and their interaction.
- **Non-parametric:** Mann-Whitney, Kruskal-Wallis, Wilcoxon when data are not normal.
- **Normality & equal variance:** Shapiro-Wilk, Levene — check before the tests above.
- **Outlier tests:** Grubbs and Dixon Q.

Steps: choose the columns (value column and group column), set α (usually 0.05), read the verdict and p-value.
p < α means a significant difference.
""",

    "📈 Correlation & regression": """
- **Correlation matrix:** Pearson or Spearman for all numeric columns, with p-values and a heat map.
- **Simple / polynomial regression:** choose x and y, the polynomial degree, optional log10 of x or y; you get
  the equation, R², adjusted R², p-value, the 95 % confidence band of the line and residual plots.
- **Multiple regression:** several x variables, coefficients with p-values, VIF for collinearity.

Check the residual plots: a curved pattern means the model is wrong, a funnel means unequal variance.
""",

    "📏 Calibration & validation": """
- **Invertible calibration:** point-to-point curves require strictly monotonic mean responses (increasing or
  decreasing). Measured standards are not altered to manufacture a curve. Non-monotonic/flat responses and
  quadratics that turn within the standard range produce no valid calibration; review the standards/model.
  Nearly linear quadratics use numerically stable inversion. A single unreplicated standard cannot estimate
  residual variance, LOD or LOQ; these are shown as unavailable rather than zero.

- **Calibration input checks:** Use and Subtract blank accept True/False, Yes/No and 1/0 (including text).
  False excludes a standard or disables that row's blank correction. Ambiguous values are rejected.
  Blank correction requires a finite blank signal; amount-based correction also needs a calculable blank
  response (and a valid internal-standard signal when using a ratio). Invalid blanks are not replaced by zero.

Tabs:
- **🧪 Standards → samples (the calibration panel):** one table with every reading — Type (Standard, Blank, QC,
  Sample), known amount, signal and optionally the internal-standard signal and dilution factor (from the data
  table or typed in). Choose **Calibrate with: reference standard only or ratio to an internal standard** (the
  samples follow the same choice), model (linear, quadratic, average RF, point to point; one level =
  single-point), weighting, origin, and which standards go in the curve (*Use*). **➖ Blank subtraction:** switch
  it on for all rows, untick *Subtract blank* for single rows (buttons: every row / no row); subtract either the
  blanks' mean calculated amount from the samples (QCs too on request) or the mean blank signal from every
  reading, standards included (e.g. a medium blank in OD or fluorescence). **➕ Add … to the data table** puts the
  calculated result (× dilution) in a new column. The same panel is in Ecotoxicology (*📏 Calibration*, algae
  growth, 96-well plate) and Water quality (*📏 Calibration*).
- **Calibration curve / LOD / LOQ:** choose the concentration (x) and response (y) columns, the model, the
  weighting (e.g. 1/x, 1/x²) and whether to force through the origin. You get R², r, Sy/x, residuals, the
  lack-of-fit test (with replicates), LOD = 3.3·Sy/x/b and LOQ = 10·Sy/x/b. Under *Quantify unknown samples*
  enter measured responses to get concentrations.
- **Equation and R² on the chart:** *Show the equation and R²* places them **on the chart** (box), **above the
  chart** (under the title) and/or **in the legend**; tick *Equation* and/or *R²*. The same option is in standard
  addition and in *Correlation & regression*.
- **Standard addition:** for matrix effects; the concentration comes from the x-intercept.
- **Recovery & precision:** recovery %, repeatability and intermediate precision (ANOVA), as in ICH Q2 /
  Eurachem validation.

Typical acceptance: residuals within ±15 % (±20 % at the LOQ), recovery 70–120 %, RSD ≤ 20 % (SANTE).
MRM peak areas from **🧬 MS identification → 🎯 MRM / SIR quantification** can be sent here directly.

**🎯 Measurement uncertainty** (ISO/IEC 17025 §7.6; works without loaded data):
- *Top-down (Nordtest TR 537):* u(Rw) from repeated QC or control-sample results, u(bias) from certified
  reference materials, spikes or proficiency tests (RMS of the biases and the uncertainty of the reference
  values), combined u_c and expanded U = k·u_c in %.
- *Bottom-up (GUM / Eurachem CG4):* write the measurement model (e.g. `m * P / V * 1000`), give each input with
  its uncertainty and type (standard, expanded with k, rectangular, triangular, SD of n repeats) and degrees of
  freedom. You get the uncertainty budget (sensitivity coefficients, contributions, share of the variance),
  Welch-Satterthwaite degrees of freedom, k and U, and a **Monte Carlo** check (JCGM 101). The example is
  Eurachem CG4 Example A1 (calibration standard: 1002.7 mg/L, u_c 0.86, U 1.7).

**🏅 Proficiency tests & interlaboratory** (ISO 13528 and ISO 5725-2):
- *Proficiency test:* robust mean and SD of the participants (Algorithm A) or a reference value, u(x_pt), and the
  z, z′, ζ and Eₙ scores of every laboratory with *satisfactory / questionable / unsatisfactory*.
- *Precision experiment:* repeatability and reproducibility (s_r, s_R, r, R), Mandel's h and k with their 1 % and
  5 % critical values, and Cochran's test, to find laboratories with deviating means or spreads.
""",

    "🧭 Design of experiments": """
Sections (choose at the top):
1. **Create design:** full/fractional factorial, Plackett-Burman, central composite (CCD), Box-Behnken,
   Doehlert, definitive screening; categorical factors and blocks. Enter factor names and ranges, then
   download the run sheet (randomised).
2. **Analyse results:** add your response column(s) to the design, then fit the model: effects, Pareto and
   half-normal plots, ANOVA, lack-of-fit, curvature, response-surface and contour plots, automatic model
   reduction.
3. **Multi-response (desirability):** find settings that satisfy several responses together.
4. **Design space (MODR):** region where all responses meet their limits with a chosen probability.
5. **Robustness test:** effects of small changes (e.g. ±0.1 pH) on a method.
6. **Mixture designs:** simplex designs for solvent/mixture proportions.

Example data: *2³ factorial DoE*, *HPLC method CCD*, *Plackett-Burman robustness*, *Solvent mixture design*.
""",

    "🔬 Multivariate (PCA, HCA, PLS)": """
- **If** some samples have empty cells in the chosen variables: leave them out (default) or fill them in by
  iterative PCA, nearest neighbours or the median; filled samples are marked ◇ in the scores plot.
- **PCA:** choose the numeric variables (autoscaling recommended). Scores plot (samples), loadings plot
  (variables), biplot, explained variance. Samples close together are similar; loadings show which variables
  drive the separation.
- **Analysis view:** choose PCA, **Clustering & heatmap** (dendrogram and heatmap together), or PLS regression.
  Only the selected view runs, keeping the page focused and avoiding unrelated calculations.
- **Clustering & heatmap:** dendrogram of samples (Ward, average…) and samples × variables heatmap, scaled.
- **Log10:** requires strictly positive values; zeros and negative values are not silently substituted.
- **PLS regression:** predict a measured response from two or more predictor variables. Uses complete original
  rows, even if missing values were filled for exploratory PCA; responses are never imputed here.
  Scaling and log transforms are fitted within each training fold. Autoscale uses unit sample standard deviation;
  Pareto divides by its square root. PLS always centres X and Y, including when pre-processing is None.
  Choose a subject, batch or replicate-group column under **Keep related samples together during validation**
  to hold out whole groups; otherwise reproducibly shuffled sample folds are used. At least four complete
  samples are required. Components are limited by the smallest training fold.
  R²/RMSEC describe the fitted data; Q²/RMSECV describe held-out predictions. Download measured, fitted and
  cross-validated predictions. Tuning component count on these scores requires independent external validation
  (or nested validation) for a final performance claim. New nested validation and calibrated PCA monitoring
  controls are explained in the 1.0.25 update above.
""",

    "⏱️ Kinetics & degradation": """
- **Decay of a compound (half-life):** columns time and concentration; fits zero-, first- (SFO) and
  second-order models with DT50 and DT90. Choose the model with the highest R² / lowest RMSE and a sensible
  rate constant; tick *Log y-axis* to see first-order decay as a straight line.
- **Parent → transformation product:** consecutive first-order model (parent → TP → further products): DT50 of
  parent and TP, time of the TP maximum and the formation fraction.

Example data: *Degradation kinetics (parent → TP)*.
""",

    "💧 Water quality": """
Functions:
1. **🧹 Data & quality checks:** values below LOQ (“<0.5”), dilution factors, summary per parameter and site,
   consistency checks (BOD₅ ≤ COD, NH₄-N ≤ TKN…), possible outliers, ion balance.
2. **✅ Compliance with discharge limits:** compare with limits, exceedances per parameter and site.
3. **📈 Trends over time:** Mann-Kendall and seasonal Kendall tests with Sen's slope.
4. **🏭 Treatment performance:** removal efficiency (influent vs effluent) and loads.

Example data: *Wastewater treatment plant (2 years)*.

**💊 Wastewater-based epidemiology:** one row per compound and site (concentration ng/L, flow m³/day, population,
fraction of the dose excreted as this compound, MW, and the parent for metabolites) → daily loads, loads per 1000
inhabitants, consumption back-calculated from each compound (parent and metabolites should agree), and measured vs
expected metabolite / parent ratios with a chart (Meyer, Stravs & Hollender 2024).
""",

    "🐟 Ecotoxicology": """
- **Growth data checks:** each concentration/replicate must have unique time values and finite numeric
  readings. Combine technical readings explicitly or correct replicate IDs before analysis. Usable
  zero-concentration controls must survive preprocessing; an exposed group cannot replace missing controls.
  Control growth rate and yield must be positive to calculate inhibition.
  The control-biomass threshold stays at 16-fold; it is not lowered for a shortened time course. Non-72-hour
  exposures are flagged for protocol review, not automatically certified.

### Cyanobacteria and wastewater projects
The home-screen **Cyanobacteria ecotoxicity · OECD 201** shortcut opens cell calibration and growth analysis.
Use one row per concentration × replicate × time point, with concentration, replicate, time and biomass columns.
Include a zero-concentration untreated control; the lowest exposed concentration must not replace a control.
Calibrate OD/fluorescence against biomass where needed and assess wastewater colour or fluorescence interference
with appropriate matrix blanks and controls. Choose the species group and time units explicitly.
Growth-rate endpoints are ErC10/ErC50; yield endpoints are EyC10/EyC50. Report them separately. The displayed
control-growth checks do not establish full OECD compliance: document species/strain, exposure duration,
replication, pH, temperature, light, measured/nominal concentrations and matrix effects against your protocol.

Functions:
1. **📉 Dose-response (EC10, EC50):** columns concentration and response (or number affected / total for
   quantal data). Choose models (log-logistic, Weibull, log-normal); best model by AIC; ECx with confidence
   intervals; publication charts with EC10/EC50/NOEC markers.
2. **🧫 96-well plate test (randomised layout):**
   - Tab *1 · Plate layout*: **📝 Assign wells by list**: one row per group with its wells, e.g. Blank: `A1, A2, C5, D9`,
     Reference 50: `B3-B8`, Control: `row C`; any number of wells, ranges and blocks. Or create a **randomised** or
     regular layout (edge wells left empty, seed recorded), or paste/upload your own map. Download the pipetting list.
   - Tab *2 · Readings*: paste the 8 × 12 block from the plate reader (or upload the export), one or two readings
     (start/end → growth rate), several plates. **⬇️ Download the organised data (Excel)**: layout, readings and one
     row per well, ready for any calculation.
   - Tab *3 · Results & EC*: blank correction (blank wells, or a blank for every concentration for coloured
     substances), response (growth rate, % of control, % inhibition), plate checks (control CV, edge effect, row and
     column gradients, Grubbs outliers, Z′ with a positive control), exclude wells, EC10/EC20/EC50 with the chart.
     **⬇️ Download the results (Excel)**: tables with real Excel charts next to them. **Send to Dose-response** for
     model comparison, NOEC and publication styles.
3. **🦠 Algae & cyanobacteria growth (OECD 201):**
   - Tab *1 · Cell calibration*: counted cells vs OD or fluorescence → choose a model → **💾 Keep this
     calibration**. *Full calibration panel* instead: standards, medium blanks and samples in one table, blank
     subtracted from every reading or row by row, weighting, standards in or out, calculated cells added to the
     data — and kept for tab 2 the same way.
   - Tab *2 · Growth*: readings → cells/mL, growth rates, yield, % inhibition and the OECD 201 validity criteria
     (16-fold growth, CV limits). **Use growth rates … for Dose-response** gives ErC10/ErC50.
4. **🧪 NOEC / LOEC:** Dunnett, Williams, step-down Jonckheere, Mann-Whitney, Dunn (Holm), Welch (Holm), Fisher, Cochran-Armitage
   - Welch (Holm): normally distributed responses with unequal group variances; each treatment vs control.
   - Dunn (Holm): pooled ranks across all groups, tie-corrected normal approximation, each treatment vs control.
   - Both use one-sided tests in the selected effect direction and Holm familywise adjustment.
     They follow the methods documented by [PMCMRplus](https://CRAN.R-project.org/package=PMCMRplus);
     R is not required. Small samples limit rank-test power; assumptions need scientific assessment.
   - The lowest supplied concentration is the control: confirm it is the intended control. Supply at least
     two independent replicates per group. Technical repeated readings are not independent replicates.
   - MDD is provided for Dunnett only; a nonsignificant result does not establish absence of an effect.
   (OECD 54).
- **🔮 Fate & toxicity prediction (EPI Suite-style):** a list of compounds (names, CAS, SMILES; or all primary
  compounds) → log Kow, water solubility, log D at the water pH, log Koc (Sabljic 1995), BCF (Meylan 1999), fish /
  Daphnia / algae acute L(E)C50 from narcosis QSARs (EU TGD; polar narcosis for phenols and anilines), biodegradation
  alerts (Boethling rules of thumb), GHS acute class, PBT / vPvB screening and a screening PNEC (lowest / 1000).
  Select **EPI Web Suite / ECOSAR** as the results source to fetch real class-specific source predictions and EPI property evidence. Keep their original endpoint durations and model warnings. Offline JSON and ECOSAR CSV imports are supported.
  **✏️ Measured values** (log Kow, pKa, solubility, L(E)C50) replace the estimates and everything follows. Charts
  (toxicity bars with GHS lines, PBT plot), column choice, 2D structures, preview, CSV / Excel / Word / PDF / PNG,
  *Use as data table*. Screening only: narcosis gives the minimum toxicity — hormones, pharmaceuticals and
  pesticides are flagged as possibly far more toxic.
5. **🐟 Species sensitivity (SSD, HC5):** one toxicity value per species; six distributions with model
   averaging; HC5 with confidence interval.
6. **🛡️ PNEC from assessment factors:** ECHA R.10 factors.
7. **⚠️ Risk quotients & mixtures:** RQ = MEC/PNEC, risk classes, sum of RQs, MCR, toxic units.
8. **🇪🇺 EQS compliance (WFD):** annual average and MAC-EQS per site and year.
9. **⏳ Survival over time (LT50, GUTS):** for tests where survivors are counted over time (fish OECD 203,
   Daphnia, sediment tests): one row per observation with time, concentration, replicate and number alive.
   - *Survival curves:* Kaplan-Meier per concentration with 95 % bands, median time to death (LT50) and the
     log-rank test (equal to SciPy).
   - *LC50 over time:* the LC50 (or LCx) with CI at every observation time.
   - *GUTS-RED model* (EFSA 2018): stochastic death (SD) or individual tolerance (IT), fitted to all times and
     concentrations together, with parameter CIs, observed vs predicted survival and the LC50 for any exposure
     duration.

Example data: Algal growth, Cyanobacteria calibration and growth, Daphnia (OECD 202), SSD, Boron SSD,
Surface water monitoring.
""",

    "🧬 MS identification": """
### Function roles and exact fragment evidence (1.0.3)
The chromatogram inspector, Peak explorer and Fragments of a peak use explicit acquisition-role controls.
Select the precursor survey function and polarity. For MSᴱ stored as additional MS1 functions, select only the
high-energy functions identified by your acquisition method. Extra survey functions are not automatically used
as fragment evidence. MS2 sources remain separated by function and collision energy. Do not interpret inferred
acquisition labels alone as proof of a mode.

Co-elution calculations read complete measured ion signals inside the local RT window, including weaker ions
that may be absent from overview/index caches. This can take longer for large raw files, but avoids treating
an omitted cached ion as a measured zero. Selected-RT mode uses fragments actually observed in the selected scan;
an empty scan remains empty rather than borrowing fragments from the apex. Apex averaging merges measured
peaks before normalising relative intensities; profile scans are centroided individually before averaging.

Chromatogram overviews retain at most 4,000 extrema-preserving points. Narrow maxima and minima are retained
within each bin; these are display points, not quantitative integration points. Local spectra and evidence use
the full local data. Enter an RT to inspect another scan. When multiple scans share one RT, the clicked scan
identity is preserved; use **Scans recorded at this RT** to choose among them. MS/MS precursor metadata takes
precedence over the most intense product ion. When the precursor is unknown, enter it or select it from MS1;
a product-ion mass is not silently used as the precursor.


### Interactive peaks, fragments and acquisition functions
Open **MS identification → Chromatogram workspace (interactive)**. On computers, choose **Double-click to inspect**
and double-click a chromatogram data point. The right pane follows the selected peak. Standard single-click
selection remains available; tablets use this standard mode. Use XIC to keep one precursor fixed while selecting
the front, apex or tail of a peak. The **Precursor m/z to investigate** field can also be set explicitly.

**Fragment spectrum follows → Selected RT** shows the nearest available fragment scan within the chosen RT window;
the selected RT, actual scan RT and offset are displayed. This spectrum can change across a peak. No fragment scan
is invented where none was acquired. **Peak-apex average** instead combines up to three scans around the local apex.
Select the acquisition function/collision energy; review fragment masses, possible neutral losses and the co-elution
plot. Neutral-loss names assume singly charged precursor/product ions of the same charge. Co-elution, DIA and MSᴱ
fragment associations are supporting evidence, not confirmed identities. **Identify this peak** carries the precursor
and RT to the Peak explorer for formulas, library matches and candidate structures.

All acquisition functions present in a run are listed; there is no ten-function cap. A synthetic 14-function run is
covered by regression tests. Function labels and the acquisition-function table help distinguish MS, MS/MS, DDA,
PRM, DIA and candidate MSᴱ/all-ions functions. MSᴱ assignments inferred from function ordering must be checked against
the acquisition method. In direct Waters .raw reading, some DDA MS/MS functions lack per-scan precursor metadata;
they remain viewable but are excluded from precursor-specific evidence. Convert to mzML preserving precursor,
isolation-window and collision-energy metadata to interpret those scans. Direct-reader intensity checks do not
validate a complete acquisition method. Agilent and other supported exports use the same downstream workflow.

In non-target **Feature viewer** and **Suspects**, choose a raw file and **Inspect feature & fragments beside
chromatogram**. Feature m/z and RT are carried over. After alignment, use the raw chromatogram to verify the actual
apex. Suspect matching is a candidate-finding step and does not by itself confirm identity.

### TraceFinder-style target review and import
Open **Quantitation batch → Data review**. The compound list and injection results stay above linked detail panels.
**Four review panels** shows the analyte peak, internal standard, confirming ions and calibration curve together.
**Peak + calibration** gives two equal-width larger panels. Each panel's **⋮** menu controls position, size,
minimisation and closing. Compound settings and calibration settings are in expandable sections. Select an injection
with its ▶ checkbox; review QC flags, exclusions, integration boundaries and back-calculated standards.

The instrument sequence importer accepts exported CSV/TXT/TSV/Excel sample lists from TraceFinder/Xcalibur,
MassLynx and MassHunter. It previews matched metadata before applying it, including unmatched files. Windows and
POSIX paths match by file stem. Duplicate stems, unknown sample types and non-positive/invalid supplied dilution
factors are rejected. Correct them in the export before applying. Native proprietary method/batch formats are not
imported by this sequence tool. Compound/transition lists have column mapping, explicit minute/second RT units and
method validation before applying. Imported metadata does not replace raw spectra; load or convert the raw data too.

A **Load synthetic peak-inspection example** button is available when no MS runs are loaded. Synthetic examples are
learning and verification data, not compounds identified in a project sample.


Choose the **step** at the top (1 · Open & look at the data, 2 · Quantify target compounds, 3 · Identify unknowns
& suspects), then the **tool** of that step; one line under it says what the tool does.

**📋 Data review** (Quantitation batch, first view) — a vendor-style review screen:
- **Compounds** (left, with RT and R²), **Sample results** (top: status 🟢🟡🔴⚪, type, file, area, response, RT,
  level, %CV of replicates, nominal, calculated, %Diff, concentration, S/N, **Confirm ✓/✗**, ion ratio, flags);
  tick ▶ to show an injection below, **Excluded** to drop a standard from the curve; ◀ ▶ step through injections.
- **Windows**: quan peak, internal standard, confirming ions (one chart per ion with its ratio window), ion overlay
  (all ions in % of the quantifier) and calibration curve. Each window can be moved (◀ ▶), made wider (⇔), resized
  (↕: height and width), shown alone (⛶), **minimised** (➖) to the dock at the top right where it stays visible as
  a small live view, or closed (✕). Layouts: 4 windows, 2 windows, all 5, confirmation. Toggles: internal-standard
  window, IS trace and confirming ions drawn on the quan peak.
- **Integration**: *Auto* (batch settings) or *Manual* for each peak — drag a box across the peak, or type the start
  and end; copy the boundaries to every injection of the compound, or auto-integrate one compound or everything
  again. Manual peaks are marked ✋.
- **Confirming ions**: the first in *Qualifier m/z*, more in *More qualifier m/z* (e.g. `194.0964; 180.08`); each has
  its own expected ratio (median of the standards) and tolerance (±%, section 4).

**Whole folders of raw data** — the folder source of the *Quantitation batch* and the *Non-target screening*, and
*📂 Import → Open every file in a folder*, take a folder of injections: mzML / mzXML files and vendor raw data —
Waters .raw folders (Xevo G2/G3 QTof full scan, MSᴱ and TOF MS/MS functions — targeted MS/MS of fixed precursors —
are decoded directly, e.g. a MassLynx project's Data folder),
Thermo .raw, Agilent .d (converted once and cached). For 200 injections give the folder in the batch: files are
read several at a time and only the traces are kept.

**Simpler workflow** — a step bar (Files → Sample types → Compounds → Process → Review → Report) shows where you
are; after processing, the **focused display** folds the setup away so only the review is on screen. In the Data
review table the **Sample type** (drop-down), **Level** and **ISTD** of every injection can be changed and the
calibration is redone at once. **Method templates** save the compound list with all processing and calibration
settings; **mass-list import** reads any CSV/Excel target list and lets you map its columns (guessed from their
names). Batches of 200+ injections are fine (200 files read in 35 s, 3 in parallel; gallery and comparative view
page through them).

**Instrument sample lists** — *2. Sample list → 📥 Instrument sample list*: a MassLynx sample list exported as text /
CSV (FILE_NAME, FILE_TEXT, TYPE, CONC_A …), an Xcalibur / TraceFinder sequence or a MassHunter worklist fills in
the type (Analyte → Sample, Standard, QC, Blank / Solvent …), level, sample name and dilution of every file,
matched by file name.

**🔎 Screening (identify / confirm)** — every compound in every injection: detected (S/N), retention time, mass
accuracy, confirming ions and M+1 isotope ratio, each ✓ / ✗ / –; *identified* and *confirmed* by the criteria you
choose; a samples × compounds matrix (✔✔ confirmed, ✔ identified, ? detected only).

**🧾 Sample reports (PDF)** — for chosen injections: details, a results table (RT, area, internal standard,
concentration, confirmation, flags) and the chromatograms of every compound with the integrated area.

**Spectrum window** (Data review) — the MS1 spectrum at the apex with the quantifier and confirming ions marked,
the MS/MS spectrum of the precursor (DDA / PRM) and the best library match.

**Manual integrations and the activity log** — every manual integration (typed, dragged, other peak chosen,
copied) is recorded with time, boundaries and the reason chosen (baseline, split peak, wrong peak, interference …)
and listed in *✅ QA/QC → ✋ Manual integrations*; both this record and the general activity log can be switched off
in the sidebar (🗒️ Activity log). **📌 Use RT … as the expected RT** re-centres a compound's window on the current
peak (column ageing); within 0.5 min no files are read again.

**Vendor results for comparison** — TargetLynx *Complete Summary* text, MassHunter Quant exports and long tables
(TraceFinder …) are read directly in *⚖️ Compare with vendor software*.

**Internal standards and calibration points in the Data review** — under the compound list, choose for the compound
shown whether it is a *Target compound* or an *Internal standard*, and which internal standard it uses (or none;
one button gives every target the same one); single injections can use another one in the *ISTD* column. The
quan-peak window switches between the analyte and its internal standard. In the calibration window, **Levels in the
curve** ticks which levels are used (e.g. 7 or 8 of 11 — down to one level, a single-point calibration through the
origin; two levels give a straight line); single injections are left out with *Excluded*. *Origin* sets whether
the curve includes the origin (intercept fitted, forced through zero, or (0, 0) added as a point).

**Calibration types** — linear, quadratic, **average response factor** (with the RSD of the RFs, US EPA 8000D ≤
20 %), **point to point**; weighting none, 1/x, 1/x², 1/y, **1/y²**; origin included as intercept, forced through
zero, or **included as a point**. Each compound can have its own setting — chosen right in the *Calibration curve*
window of the Data review (or applied to all compounds), where **Compare weightings and models** lists R², Σ|%RE|
of the standards and the worst standard for every model × weighting, the best marked ⭐.

**✅ QA/QC, limits & groups** — calibration R², standard back-calculation, blank contamination, carry-over after
the highest standard, QC accuracy, duplicate RPD, internal-standard recovery and spike recovery (sample-list
columns *Spike of* and *Spike added*), all with adjustable criteria; **limit exceedances** (column *Limit* of the
compound list, e.g. EQS or 0.1 µg/L); **group totals** (column *Group*, e.g. ΣPFAS, with < LOQ as 0, LOQ/2 or LOQ);
and a **re-injection list** (dilutions for results above the range, failed QCs, carry-over).

**📊 Comparative view** — one compound in many injections: overlay, normalised overlay or stacked, quantifier or
qualifier.

**🎯 Mass accuracy** (Quantitation batch → view *🎯 Mass accuracy*; Non-target → tab *🎯 Mass accuracy &
recalibration*)
- The measured m/z of every peak is the intensity-weighted mean over all scans of the peak (more precise than the
  apex scan); its error in ppm, the scan-to-scan spread and the front-to-back trend (a sign of an interference or a
  saturated apex) are listed for every peak; peaks with an error above half the mass tolerance are flagged.
- Reports per compound and per injection (mean, SD, RMS, % within ± tolerance), charts of the error against m/z,
  RT, intensity and injection order, and a linear model showing which of these the error depends on.
- **Recalibration** from known compounds (internal standards, lock mass, confirmed suspects): a constant shift, a
  line in m/z, or a plane in m/z and RT, fitted robustly (wrong references dropped), with the leave-one-out error;
  in non-target screening it corrects the m/z of every feature (undo is possible).

**📐 Peak quality** (Quantitation batch → view *📐 Peak quality*)
- Width at half height (FWHM), width at 5 %, USP tailing factor, asymmetry factor at 10 %, plate number,
  resolution to the neighbouring peak and purity (correlation of the quantifier and qualifier traces across the
  peak), with system-suitability limits you set (default tailing ≤ 2, plates ≥ 2000, Rs ≥ 1.5, purity r ≥ 0.9).

**⏱️ Retention-time prediction**
- Train a model on your standards (Name, SMILES, RT; or the standards of the quantitation batch, SMILES filled
  from the compound databases or PubChem): logP only (≥ 5 standards), ridge regression on RDKit descriptors (≥ 10)
  or random forest (≥ 20). The error is cross-validated; the 95 % window is ±1.96 × RMSE.
- **Use this model for identification**: the Peak explorer and the non-target annotation then score candidates by
  their predicted RT (a predicted RT supports level 3; level 1 needs the reference standard).
- **Project from another system**: compounds measured on both systems map a public or old list of retention times
  onto your method.

**Bioconductor-style tools in non-target screening**
- **🪄 Estimate the settings from my data**: mass deviation and peak width measured in a QC injection fill in the
  tolerances (after AutoTuner / IPO).
- **Quality tab**: quality of every injection (TIC, scans, scan interval, MS/MS, features, RT of the TIC median),
  outliers flagged against injections of the same type (after MsQuality); **signal-drift and batch correction**
  with the pooled QCs (LOWESS against injection order per batch, QC-RLSC as in statTarget / pmp) — set the
  *Order* and *Batch* columns of the sample table; undo is possible.
- **Volcano**: Welch t-test or the **moderated t-test** (limma empirical Bayes), better with 3–5 replicates.
- **📊 PLS-DA / OPLS-DA**: scores, R²X, R²Y, Q² (cross-validated), VIP and a permutation test (after ropls).
- **Peak picking**: local maxima of the smoothed trace (sensitive) or the **wavelet** ridge-line method of
  MassSpecWavelet / centWave (fewer false peaks in noisy traces, misses some very weak ones).
- **Missing values in the statistics**: half of the feature minimum (below the detection limit), kNN or random
  forest (missing at random), QRILC (left-censored, imputeLCMD), or **mixed** (low-intensity features → half minimum,
  others → random forest; the idea of MAI). Tested: random forest best for random gaps, half minimum for values
  below detection, mixed when both occur.
- **Feature quality in the QCs (notame)**: robust RSD*, D-ratio* (technical / total variation) and QC detection,
  shown in the Quality tab and usable as a filter; a cubic smoothing spline as a second drift curve, and a drift
  plot of any feature before and after correction; Cohen's d in the volcano table.
- **PQN normalisation** (dilution), **glog** transformation, **sample outliers** in the PCA (Hotelling T², Q
  residuals) and **🎯 Feature selection (ML)**: elastic net or random forest with cross-validated accuracy (POMA,
  structToolbox).
- **Combine two feature tables** (Compare tab): anchors, retention-time mapping and one-to-one matching
  (metabCombiner) — for data from different columns, gradients, batches or labs.
- **Precursor purity** of the MS/MS scan used for each annotation (share of the isolation window that is the
  precursor and its isotopes, after msPurity): below about 0.5 the spectrum is chimeric.

**🔍 Fragment & neutral-loss search (MassQL)** — every scan with a diagnostic fragment, neutral loss, precursor
or MS1 isotope pattern in the loaded files, in the MassQL language (examples: PFAS fragments, glucuronide and
sulfate losses, phosphocholine, chlorine pattern).

**🧬 Structure similarity & clustering** — Tanimoto similarity of Morgan or MACCS fingerprints: similar structures in
a compound database, and Butina clustering of a list into structural families (ChemmineR ideas, RDKit).

**📏 GC-MS retention index & SIM ions** — van den Dool & Kratz (temperature programme) or Kováts (isothermal)
indices from an n-alkane series for single RTs or a whole table; SIM quantifier and qualifier ions not shared with
co-eluting targets (SIMAT).

**Libraries** — MassBank record files (.txt, a folder or a .zip of them) are imported like MSP/MGF; the in-house
library can use the **consensus** of all MS/MS scans across the peak.

**🔗 Ion identity** (Non-target → tab *🔗 Ion identity*)
- Co-eluting features with the same peak shape and correlated areas whose m/z difference fits two ion species of
  one neutral mass ([M+H]⁺, [M+Na]⁺, [M+NH₄]⁺, [M+K]⁺, water or ammonia loss, [2M+H]⁺, [M+2H]²⁺ …; negative mode
  likewise) and isotopes are grouped; each feature gets its ion and each group its neutral mass (after MZmine ion
  identity networking).

**🕸️ Molecular network** (Non-target → tab *🕸️ Molecular network*)
- The best MS/MS spectrum of each feature is compared with all others (modified cosine; GNPS rules: min cosine,
  min matched fragments, top-k edges per node, max cluster size). Parents and their transformation products or
  homologues form clusters; mass differences on the edges hint at the transformation. Edges and nodes download as
  CSV for Cytoscape.

**⚖️ Compare with other software**
- Non-target: load the feature table exported by MZmine, MS-DIAL or XCMS (or any table with m/z and RT); features
  are matched one-to-one and the areas compared per sample (log correlation, slope, median ratio, Bland–Altman).
- Quantitation batch: load a TargetLynx / TraceFinder / MassHunter / Skyline report (compound, sample,
  concentration or area) and compare per compound.

**🌐 Online look-ups** (off until switched on in the sidebar, ⚙️ Online services)
- In the Peak explorer, the top formulas can be sent to PubChem, US EPA CompTox (needs a free API key) and
  MassBank to get more candidate structures. Only formulas, masses or names are sent; every request is logged.
- GNPS2 MASST spectrum searches are done on its web page (copy the peak list).

**📂 Import & convert files**
- Open mzML, mzXML, MGF, MSP or CSV peak lists (upload, or give the path for large files).
- Vendor files: Waters `.raw` folders open directly (full scan, MSᴱ); Thermo `.raw`, Agilent `.d`, Sciex and
  others are converted in the background (msconvert / ThermoRawFileParser must be installed).
- *Convert / export* saves mzML, MGF, MSP or CSV.

**🖥️ Chromatogram workspace (interactive)** — in the spirit of MZmine's chromatogram and spectrum windows
- Hover over the chromatogram: retention time, intensity and the **m/z** behind each point (base peak, or the
  measured m/z of the extracted ion). **Click** a point: that scan's spectrum opens next to the chromatogram;
  click an ion of the spectrum to extract it (XIC).
- Views: *Chromatogram | spectrum*, *… | fragments* (MS/MS, MSᴱ high energy, DIA scans of the selected ion), *2D
  map* (retention time × m/z; click a spot to extract it) and *Overlay of files* (stacked or normalised).
- **🖨️ Print EICs:** a list of m/z values (with names) × several files → one EIC per page, a grid, or overlays per
  m/z or per file, as PDF or PNG images.
- **Every acquisition function** can be chosen: several full-scan MS functions, MSᴱ low/high energy, MS/MS, SIM,
  lock mass. The function list shows polarity, m/z range, scan time, collision energy and the scan filter. Waters
  functions come from the file; for Thermo (scan filters), Agilent (All Ions collision energies) and polarity
  switching, each acquisition event becomes a function automatically.

**📊 Quantitation batch (many samples & compounds)**
1. **Files:** loaded files, a **folder** with hundreds of mzML/mzXML files (each file is read once for all
   compounds, several files in parallel), or the simulated example (32 injections × 50 compounds).
2. **Sample list:** Standard (with its level), QC, Blank, Sample or Skip, dilution factor, and optionally another
   **internal standard** for that injection. Set many rows at once by file name; load or save the list (CSV or
   Excel).
3. **Compounds:** name, formula (or m/z), adduct, RT and window, tolerance, qualifier ion, internal standard; for
   each compound also the scans to use: **MS level, function and precursor** (e.g. MSᴱ function 2, a second
   full-scan function, or a product ion of a DDA/PRM precursor). **Triple quad:** give **Q1 (MRM/SIR)** and **Q3
   (MRM)** (and a **qualifier Q3**) to use the stored MRM transitions, or Q1 alone for a SIR/SIM channel. Load or
   save the list; an optional level table gives different concentrations per compound. Files with several MS1
   functions use the main survey function unless a function is given.
4. **Settings:** area or height, linear or quadratic, weighting (none, 1/x, 1/x², 1/y), intercept or through zero,
   minimum S/N, RT-shift and ion-ratio tolerances → **Process the batch**. *Peak integration:* baseline (linear
   between the boundaries, horizontal, or none), area from the points or from a fitted **Gaussian** or **tailing
   (EMG)** peak, and which peak when there are several in the window (largest, or closest to the expected RT;
   results with several peaks are flagged). **➖ Blank subtraction:** on/off for the batch, *QCs too*, the
   compounds to subtract (or a tick per compound in the Data review) and a *Subtract blank* column per injection
   in the sample list; the blanks' mean calculated amount is subtracted before the dilution factor (*Before
   blank* and *Blank subtracted* columns, flag *≤ blank*). In the Data review, **Calibrate with** — ratio to an
   internal standard or reference standard only — is chosen per compound.
5. **Views** (switch at any time; *👁️ Show on the charts* toggles equation, R², samples on the curve, LOD/LOQ):
   - *🪟 Workspace (several windows):* sample list, analyte peak, internal-standard peak, calibration curve,
     result details, compounds of the injection, qualifier ion and internal-standard stability side by side; ◀ ▶
     step through the injections.
   - *🧪 Compound view:* calibration curve with the selected injection, its peak (integrated area shaded), every
     injection with concentration and flags, per-compound model, excluded standards and **manual integration**,
     peak gallery.
   - *🧾 Sample view:* all compounds of one injection; *▦ Results matrix:* samples × compounds (concentration,
     area, RT, accuracy) with flagged cells coloured; *📈 Calibration summary:* every curve with R² and equation.
   - *⚖️ Internal standards:* stability of each internal standard over the batch (50–150 %), and one compound
     quantified with **each internal standard and without one** side by side (R², QC accuracy, response-factor
     RSD); apply the best one to all injections.
   - *🔍 Peak review:* every flagged result (above range, RT shift, ion ratio, low IS, accuracy, < LOQ).
   - **⚖️ Internal standard per injection and compound:** a table (also as CSV/Excel) that overrides the sample
     list and the compound list; a calibration is made for each internal standard in use.
6. **Export:** one Excel workbook (concentrations, flags, calibration, all peaks, sample and compound lists), or
   add to the report. **🖨️ Print EICs:** choose compounds and injections → one EIC per page, a grid (4–15 per
   A4 page) or overlays (per compound or per injection), as PDF or PNG images, with the integrated area, qualifier
   and internal standard drawn.
7. **💼 Save the project** (sidebar): the processed batch (all peaks, integrations, internal-standard choices) is
   kept in the project file and reopens instantly without the raw files.
8. **📚 In-house library:** from the standards, the retention time and MS/MS spectrum of every compound (DDA/PRM
   scans, or MSᴱ / All-ions high energy cleaned of co-eluting ions) → **Install**: a spectral library and a
   compound list with retention times, used by library search and non-target annotation (level 1 additionally requires an explicitly verified reference-standard
   comparison, with matching RT and spectrum).
Flags: not found, < LOD, < LOQ, above range, RT shift, ion ratio (±30 %, SANTE), IS < 50 % of the standards,
accuracy outside ±20 % for standards and QCs.

**📈 Data viewer**
- TIC/BPC, extracted-ion chromatograms (m/z list, tolerance in ppm, mDa or Da), spectra at any RT, MS/MS
  lists, mirror plots with entropy and cosine similarity, and the acquisition modes found in the file.

**🔎 Peak explorer (click a peak)** — the main identification tool
1. Choose the file and ion mode.
2. **Click a peak** in the chromatogram, then **click the ion** in the MS1 spectrum (or type RT and m/z).
3. Tabs:
   - *🧩 Fragments (all functions):* fragments in every function (DDA, PRM/ToF-MRM, DIA, MSᴱ high energy,
     each collision energy) with co-elution scores and fragment spectra; send a spectrum to library search.
   - *🔗 Co-eluting ions (MS1):* isotopes, adducts, in-source fragments.
   - *🎯 MRM transitions:* transitions of this precursor, areas and ion ratios.
   - *✅ Quantifier & qualifiers:* suggested ions with ion-ratio windows (SANTE, EU 2021/808).
   - *🧪 Formula prediction:* choose adducts and element ranges → **Predict formulas** → probabilities.
   - *🏷️ Compound candidates:* choose compound lists → **Rank candidate compounds** → probabilities, structure
     and explained fragments. Import PubChemLite or NORMAN SusDat in *📦 Compound databases* for real work.

**🧩 Fragments of a peak**
- The same fragment check as the Peak explorer, by typing the precursor m/z (or formula) and RT.

**🧬 Transformation products & metabolites**
1. Give the parent — **any compound**: pick it from the list or type its name (searched in every compound list
   at once: *Primary compounds* (EE2, E2, azithromycin, amoxicillin, carbamazepine, celecoxib, citalopram,
   clarithromycin, diclofenac, erythromycin, flecainide, fluoxetine, furosemide, ibuprofen, naproxen, oxycodone,
   permethrin, primidone, sertraline, sitagliptin, spironolactone, sulfamethoxazole, temazepam, oxazepam,
   venlafaxine, irbesartan — built in, offline), the built-in examples, *My compounds* and every imported suspect list such as NORMAN SusDat or PubChemLite); if it is in
   none, **🌐 Find it on PubChem** (when *Online look-ups* is on in the sidebar; only the name is sent) and
   **💾 Keep** it in *My compounds*. Or give the SMILES (and keep it), or the formula only. **➕ Add compounds to
   your lists**: type names and SMILES, or import a whole list (CSV / Excel).
   **Many parents → one suspect list:** paste parents (or the primary compounds) → their predicted phase I, phase II
   and phase I + II metabolites in one list with exact masses (as the wastewater suspect list of Meyer, Stravs &
   Hollender 2024) → download or save as a compound list for suspect screening.
2. Choose the scenario (metabolism, biodegradation, hydrolysis), generations and how many TPs per generation.
3. *🗺️ Pathway:* structures with arrows (download SVG). *📋 TP list:* masses and m/z; **💾 Save** as a compound
   list. *🔍 Find the TPs in my data:* searches the loaded files; select a hit → open it in the Peak explorer.

**📋 Compound property table**
1. Give the compounds: type or paste names (one per line; abbreviations such as EE2, CAS numbers, SMILES and
   close spellings are recognised — check the *closest spelling* note), upload a list (its Category and CAS
   columns are used) or take all *Primary compounds*.
2. **📋 Make the table:** ESI mode, compound, category / use, CAS, formula, molecular weight, monoisotopic mass,
   [M+H]⁺ and [M−H]⁻, water solubility, pKa, speciation and log D at the chosen pH, log Kow, quantifier and
   qualifier ions — plus optional columns (2D structure, adducts, M+1/M+2, RDBE, TPSA, H-bond donors/acceptors,
   SMILES, InChIKey, fragment source, sources).
3. **✏️ Edit values:** type measured / literature pKa, log Kow, solubility, CAS, use or ions; speciation and log D
   are recalculated. Online (optional), for **any compound**: **🌐 Complete from the internet** — CAS, category / use
   (MeSH pharmacological class), measured pKa, log Kow and solubility from PubChem, quantifier / qualifier ions
   from MassBank spectra; measured / OPERA values from CompTox (own key). Imported lists with CAS and use columns
   (e.g. NORMAN SusDat: CAS_RN, Use_groups) fill those columns offline.
4. **Columns:** choose and order them (✕ removes, *All*, *Default*); tick **2D structure** to draw structures.
5. **👁️ Preview** shows the table as it will be printed; download **CSV, Excel, Word, PDF (A4/A3) or PNG**, with or
   without the method notes.
Values say where they come from: masses exact; log Kow Wildman–Crippen, solubility ESOL and pKa group estimates
(± 1–2 units) unless replaced; ions from your spectral library, typical literature transitions (nominal, for the
primary compounds) or predicted neutral losses — confirm with reference standards.

**📚 Spectral library search**
- *Libraries:* import MSP/MGF files (MassBank, MoNA, GNPS, NIST exported with lib2nist, in-house).
- *Search one spectrum* or *Search all MS/MS of a file*; hit table and mirror plots.

**🎯 MRM / SIR quantification**
- Triple-quadrupole MRM or SIR chromatograms: integration windows, areas, S/N, ion ratios; batch areas for all
  files → **Use this table as the data set** → *Calibration & validation*.

**🧮 Formula calculator**
- Formula → m/z and isotope pattern; m/z → formulas (Seven Golden Rules, isotope score); mass differences
  explained by transformations and neutral losses.

**🔬 Mass defect & homologues**
- Kendrick mass defect plots (CH₂, CF₂, …), homologous series (e.g. PFAS), mass defect filter.

**🧪 Non-target screening (many samples)** (LC-HRMS, like XCMS / MZmine):
- Add the runs with their type (sample, blank, QC) and group; choose the mass tolerance, minimum height and
  scans; **Build the feature table**.
- Peaks are found in every run (mass traces, smoothing, peak boundaries), aligned across runs with a
  retention-time correction (LOWESS on landmark features), and missing peaks are filled from the raw data.
- Filters: blank subtraction (fold change over blanks), QC RSD, minimum frequency; isotopes and adducts are
  annotated.
- *Quality* (QC RSD, RT drift), *PCA*, *Volcano* (fold change and Benjamini-Hochberg p between two groups),
  *Feature viewer* (EIC overlay of one feature in all runs) and *Suspects* (match a list by formula or mass).

**🏷️ Annotation & scores** (tab of the non-target results): every feature matched to compound databases and
suspect lists (your own CSV with Name, Formula or Mass, optional RT and SMILES) and to spectral libraries. Each
candidate gets a score for each line of evidence — mass error, isotope ratio (M+1/M), retention time (when the
list has one), MS/MS library match, in-silico fragments — a combined score (missing evidence counts as 0) and an
identification level. Hundreds of files: **📁 Read them from a folder** (files processed in parallel, few in
memory at a time).

**Identification confidence (Schymanski et al. 2014):** level 1 = reference standard; 2 = library or
diagnostic evidence; 3 = tentative structure (fragments explained); 4 = formula; 5 = exact mass.
""",

    "🌳 Sequences & phylogeny": """
Choose the **Function** at the top.

1. **📂 Sequences (load & check):** upload or paste FASTA (also aligned FASTA from MEGA/MAFFT/Clustal) or GenBank.
   You get length, GC %, ambiguous bases and flags (very short, many N, identical sequences); keep a subset;
   download FASTA. *Load the example* gives 7 sequences evolved along a known tree, useful for learning.
2. **🧩 Alignment:** JILFEMA's built-in center-star alignment (good for related sequences, e.g. 16S of one genus or
   family), or MAFFT / MUSCLE / Clustal Omega if installed. Aligned files are used as they are. Viewer with
   coloured bases; download the aligned FASTA.
3. **🔥 Identity / distance heat map:** % identity or evolutionary distance (p, Jukes-Cantor, Kimura 2-parameter;
   p or Poisson for proteins) between all sequences, in clustered order; download the matrix.
4. **🌳 Phylogenetic tree:** neighbour-joining or UPGMA, bootstrap (100–1000 replicates, support shown in red),
   midpoint or outgroup root. Download as Newick (MEGA, iTOL, FigTree, R ape) or as an image.
5. **🔎 Identify sequences:** compare your sequences with a reference FASTA you provide (your strain collection,
   NCBI 16S RefSeq, SILVA, PR2…): best hits with % identity and coverage, offline.
6. **🌲 Draw a tree file:** a tree made elsewhere (IQ-TREE, RAxML-NG, MEGA, FigTree, MrBayes; Newick, Nexus or
   phyloXML, read with Biopython): support values, re-rooting, and tips coloured by a column of the data table
   (e.g. origin or habitat).
7. **🧮 Diversity:** for a count table (samples × taxa, e.g. the example *Microbial community*): alpha diversity
   (observed, Chao1, Shannon, Simpson, Pielou, Good's coverage) with Kruskal-Wallis between groups, rarefaction
   curves, beta diversity (Bray-Curtis, Jaccard, Aitchison) with PCoA, PERMANOVA and a dispersion test. Results
   agree with scikit-bio.
8. **🗺️ Heat map of a data table:** samples × features (OTU/ASV counts, gene expression, metabolites,
   concentrations): log, relative abundance, z-score or CLR; most variable features; clustering of samples and
   features with dendrograms.

9. **🌐 Find sequences online (NCBI):** retrieve accession-referenced public records for local alignment, trees or reference identification.
10. **🌐 Phenotype & observed effects:** PubChem assay observations/protocols and PubMed literature, with source references.

Guide for 16S rRNA (Yarza et al. 2014): ≥ 98.7 % identity — same species likely, ≥ 94.5 % — same genus. For
publication-grade trees of divergent taxa, compare with a maximum-likelihood tree (IQ-TREE, RAxML).
""",

    "🧮 Mixed models & GLMs": """
Choose the **Model** at the top.

**Mixed model (repeated measures, random groups):** for measurements that belong together — the same flask,
plate, animal or site measured several times, or replicates in batches.
1. Choose the **Response** and the **Random group** (flask, plate, subject…).
2. Choose the **Fixed effects** you want to test (e.g. Treatment and Day); text columns are categories, the first
   level is the reference. Tick *interactions* to test whether the effect of time differs between treatments.
3. Optional **random slope**: each group gets its own slope (e.g. its own growth rate).
4. Read the fixed effects (estimate, CI, p), the variance components and the **ICC** (share of variation between
   groups); *Test whether the random group is needed* compares with an ordinary regression.

**GLM (counts, proportions, skewed data):**
- **Poisson** or **negative binomial** for counts (organisms, colonies); add the **exposure** (area, volume, time)
  as offset to model rates.
- **Binomial** for proportions: the number affected and the **number of trials**, or 0/1 values.
- **Gamma** for positive, right-skewed values (concentrations, times).
- exp(Estimate) gives **rate ratios** (log link) or **odds ratios** (logit). A dispersion (Pearson χ²/df) well
  above 1 means over-dispersion: use the negative binomial for counts.

Coefficient/variance checks use R lme4, glm and MASS reference values (see `tests/test_models.py`).
Mixed-model Wald p-values are asymptotic, not small-sample lmerTest/Kenward–Roger results.
The fixed-term Gaussian parametric-bootstrap alternative is described in the 1.0.25 update above.
""",

    "📐 Power & sample size": """
Plan an experiment before doing it. Choose **What do you want to plan?**:
- **Compare two groups / several groups / two proportions / detect a correlation:** give the smallest effect worth
  detecting (difference and SD, expected means, proportions, r) and get the **sample size** for the power you want
  (usually 80 %), or the **power** of a planned sample size, with a power curve. Same results as G*Power.
- **NOEC test: minimum detectable difference:** the smallest effect (% of control) a Dunnett test would detect with
  your replicates, treatments and control CV, and the replicates needed for a target MDD (OECD 2006).
- **EC50 precision of a planned design:** simulates your concentrations, replicates and expected EC50/slope/
  variability many times and fits each, giving the expected width of the EC50 confidence interval. Use it to choose
  concentrations around the expected EC50.
""",

    "🧰 Templates & batch": """
**📑 Templates:** save the settings of a page (models, tests, ECx, limits, chart options…) under a name, e.g.
*Algae test OECD 201*, and **▶️ Apply** them to new data in one click. Templates hold settings only, never data;
**⬇️ Share** downloads one as a small file that colleagues can **Import**.

**📉 Batch: dose-response:** EC10/EC50 for many compounds, species, plates or files at once. Use one table with a
group column, or upload **several files** (one per compound). Each group gets the same models and limits, the best
model by AIC, and all curves in one chart. Same calculations as *🐟 Ecotoxicology → Dose-response*.

**📏 Batch: calibration:** one table with an analyte column: standards have a concentration, samples have it
**empty**. You get each calibration line with R², LOD and LOQ, and every sample's concentration with its 95 %
confidence interval and flags (< LOD, < LOQ, above the range).
""",

    "🗺️ Spatial analysis": """
For sampling sites with coordinates (soil, sediment, water, air): one row per site with **longitude/latitude** (degrees)
or projected **x/y** (metres or km) and the measured values. Choose the coordinate and value columns and how
**neighbours** are defined (distance band, k nearest, or inverse distance; the smallest band that gives every site a
neighbour is suggested).
- **🗺️ Map:** the sites coloured (and optionally sized) by the value, drawn offline with a scale bar and the true
  shape of the area. Add boundaries or rivers from a **GeoJSON** file. A **street-map background** is optional and
  online (map tiles from OpenStreetMap; your values are not sent).
- **🔥 Hot spots (Gi\\*):** Getis-Ord Gi\\* z-scores per site: hot spots (high values together) and cold spots at 90,
  95 and 99 % confidence, with a false-discovery-rate correction (as ArcGIS Hot Spot Analysis).
- **🧩 Clusters (Moran's I):** global Moran's I (clustered, random or dispersed), local Moran (LISA) clusters
  High-High / Low-Low and spatial outliers High-Low / Low-High, and the Moran scatter plot.
- **🌈 Interpolation (IDW):** an interpolated surface between the sites; the power is chosen by leave-one-out
  cross-validation, and the grid can be downloaded.
Results equal PySAL (esda/libpysal).
""",

    "🌐 Languages": """
Choose the language at the top of the sidebar (**🌐 Language**): English, 简体中文 (Chinese), हिन्दी (Hindi), Español,
Français, العربية (Arabic), বাংলা (Bengali), Português, Русский (Russian), اردو (Urdu), Bahasa Indonesia, Deutsch,
日本語 (Japanese), Türkçe, Kiswahili, Hausa, Yorùbá, Igbo and Abua. The choice is remembered on this computer.
- Translated: page names, the sidebar, common buttons (download, add to report, edit chart, explain), page
  titles, the help menu and the report fields. Other texts stay in English until they are translated.
- The **AI assistant** (chat and *🧠 Explain*) answers in the chosen language.
- Never translated: settings, column names, numbers, units and results, so analyses are identical in every
  language. Arabic and Urdu are shown right-to-left.
- **Hausa, Yorùbá and Igbo** are first drafts to be checked by native speakers; **Abua** is an empty template.
- **❓ Help → 🌐 Translations**: tick *Collect the texts on screen*, open the pages you use, download the file,
  translate the empty values (keep emojis and **bold** marks) and load it back. Your file is kept in
  ~/.jilfema/locales and wins over the built-in one.
""",

    "✅ QC control charts": """
1. Load QC results (one row per run, e.g. a control sample).
2. Choose the **QC measurement** and the **run order** column.
3. Control limits from the data, or from a known target and SD.
4. Shewhart chart (warning ±2 SD, action ±3 SD) with Westgard rule violations listed, and the moving-range
   chart.

Example data: *QC control samples*.
""",

    "🖼️ Chart gallery": """
Every chart made in this session, from every section, collected automatically (the latest version of each).
1. **🖼️ All charts:** filter by section or title; choose charts per row and height. Under each chart
   **⬇️ Download**: format (PNG, SVG, PDF, JPEG or interactive HTML), width and height in cm and dpi — set for
   each chart separately (one column ≈ 8.5 cm, two columns ≈ 17.5 cm).
2. **↗️ Open in browser tabs / ⬇️ Download all:** one button per chart opens it full-window in a new browser tab
   (interactive, offline; allow pop-ups if nothing opens), or *Open all*. **Prepare the ZIP** downloads every
   chart in its own size and format, or all in one format.
3. **🧩 Merge charts:** pick charts in order (A, B, C …), columns, panel labels and a shared legend; the merged
   figure has its own format and size, can be added to the report or kept in the gallery.
PNG, SVG, PDF and JPEG need the chart engine (Chrome or Edge; see 📄 Report); without it PNG is a simplified
drawing and interactive HTML always works.
""",

    "🎨 Chart builder": """
1. **🧮 Columns used** (top): keep only the columns you want; remove one with ✕ and add it back later.
2. Choose the chart type. General: *Compare columns* (overlay, scaled overlay, pairwise scatter, correlation, two
   columns coloured by a third — use **Hide temporarily** to take a column out and add another), scatter,
   line, bar ± error, box, violin, histogram, density, pie, bubble, scatter matrix, 3D, heat map, parallel
   coordinates, cross plots with log-log fits. Chemistry: spectra/chromatograms, MS stick plots, stacked traces,
   ternary diagrams, dose-response/titration, receptor occupancy model.
3. Set titles, axis labels, colours and the plot style; export with the camera icon.

**R-style options** (the ideas of popular R packages, drawn with JILFEMA's own code):
- **Show as** (box, violin, box + violin, strip, bar or dots ± error, raincloud, ridgeline, ECDF, histogram): one
  set of columns, switch the view without choosing again. **Flip** turns it horizontal (coord_flip).
- **➕ Add p-values** (ggpubr *stat_compare_means*): brackets with stars or p-values for all pairs or against a
  reference group (Welch t or Mann-Whitney, Holm/BH/Bonferroni adjusted), and a global ANOVA or Kruskal-Wallis.
- **Statistics & R-style**: *Groups with statistics* (ggbetweenstats: violin + box + points, Welch ANOVA or
  Kruskal-Wallis with effect size in the subtitle, Games-Howell or Dunn brackets), *Correlation with statistics*
  (ggscatterstats: r or ρ with CI, fit band and marginal histograms), *Annotated heat map* (ComplexHeatmap /
  pheatmap: clustering, dendrograms and colour strips for groups), *Network* (ggraph: correlation or edge-list
  networks), *Sankey / alluvial* (ggsankey: flows between categories). Results equal R and pingouin /
  scikit-posthocs.
- **Label points** on scatter plots (ggrepel): labels pushed apart from each other and from the points, with
  leader lines.
- **Appearance**: palettes (viridis, magma, cividis, mako, Brewer, ggsci Nature/Science/Lancet/NEJM/JAMA/JCO,
  Okabe-Ito, ggplot2 hue, ggthemes), facets per row and free scales (facet_wrap, lattice panels), and base-R
  **cex** (point size), **pch** (symbol 0–25, or one per group), **lwd**, **lty** and **alpha**.
- **Plot style** (sidebar → Plot settings): ggplot2 theme_bw / classic / minimal / grey / dark, ggpubr theme_pubr,
  cowplot, hrbrthemes ipsum, ggthemes economist / fivethirtyeight / tufte / few / wsj / solarized. **Export size**
  can be a fixed size in cm at a chosen dpi (as ggsave).
- **🧩 Add to panel** collects charts; the **Panel composer** (patchwork / cowplot plot_grid) puts them in one
  figure with A, B, C labels, 1–3 columns and one legend.
Maps of sampling sites (sf / tmap / leaflet) are in **🗺️ Spatial analysis**. All charts are interactive (as plotly
and ggiraph): hover, zoom and click legend entries.
""",

    "📄 Report": """
1. In any module, click **➕ Add chart to report** or **➕ Add table to report** under the result.
2. Open **📄 Report**: reorder or delete items, change titles, write comments, **Add section** for your own text.
   - **✏️ Edit chart** on each chart: title, axis titles and ranges, log axes, fonts, legend, height.
   - **✏️ Edit table** on each table: change values, add or delete rows.
3. Click **📄 Build report files**, then look at **👁️ Preview before downloading**: the PDF pages as they will
   print, or the whole document as a web page. Change anything above and build again.
4. Download as **Word**, **PDF**, **HTML** or **Excel**.

Charts in Word/PDF are drawn as images; if Chrome is not available they are redrawn in a simpler style.

**✍️ Methods paragraph:** *Write the methods paragraph* drafts a *Statistical analysis* text from the analyses in
the report (models, tests, settings, software versions) with the references to cite. It is added at the top as
editable text: check it against what you did.

**🧾 Activity log:** what was done, when, with which data (SHA-256 checksum) and software versions. *Add the log and
software versions to the report* puts both in the report for traceability.

**🧠 Explain this result** (under charts and tables, and on each report item): a short explanation of what the
result shows and how to read it, written from a summary of the result (p-values, estimates, CIs, fit). With
JILFEMA AI switched on it is written by the local model; otherwise by built-in rules. *Explain this result into
the comment* puts it in the item's comment; *Summarise the whole report* drafts a summary. Check every statement.
""",

    "📱 Tablet, Mac and iPad": """
- **Desktop app (own window):** install `JILFEMA-Setup-….exe` (Windows) or the `.dmg` (Mac) and start JILFEMA from
  its icon; no Python needed. The window's menu has **Open in web browser**; on Windows the Start menu also has
  *JILFEMA (in web browser)*. The browser launchers in the zip keep working too.
- **Mac:** `start_mac.command` (right-click → Open the first time). Agilent/Sciex raw files need conversion on
  Windows (msconvert); Waters and Thermo work on the Mac.
- **Tablet / iPad / Android:** the `tablet` folder runs in the browser. Run `python tablet/build.py` on a
  computer, put the `tablet` folder on an https web host, open it on the device and **Add to Home Screen**.
  It works offline after the first start; calculations are slower; no vendor raw files. Structure features
  need RDKit, which is loaded if the tablet's Python offers it.
""",

    "✔️ Validation and publishing": """
See `docs/JILFEMA_validation_guide.docx`:
1. Record the JILFEMA version (commit) and package versions.
2. Run the built-in tests (`python tests/test_*.py`).
3. Cross-check your own data once with independent software (R drc, ssdtools, vendor software…).
4. Keep the exported tables, charts and reports as raw evidence.
5. In the paper, cite JILFEMA and the methods used (each page names its references).
""",
}

def _references_topic():
    from jilfema.methods import REFS
    groups = [
        ("Software", ["numpy", "scipy", "pandas", "statsmodels", "sklearn", "biopython", "pyteomics", "iqtree"]),
        ("Validation, uncertainty and proficiency testing", ["ich", "gum", "gum_mc", "eurachem", "nordtest",
                                                              "iso13528", "iso5725", "westgard"]),
        ("Statistics", ["tukey", "welch_anova", "games_howell", "kruskal", "dunn", "holm", "bh", "hedges", "cohen",
                        "glm", "mixed"]),
        ("Missing and censored values", ["helsel", "little", "rubin", "mice"]),
        ("Ecotoxicology", ["drc", "oecd54", "ssdtools", "aldenberg", "km", "logrank", "guts", "efsa_tktd"]),
        ("Water quality", ["mk", "sen"]),
        ("Mass spectrometry", ["schymanski", "entropy", "xcms", "centwave", "sante", "usp621", "qsrr", "predret",
                               "projection", "recal", "iimn", "fbmn", "gnps_net", "qcrlsc", "limma", "opls", "mspurity",
                               "autotuner", "cwt", "qrilc", "missforest", "mai", "notame", "pqn",
                               "massql", "metabcombiner", "butina", "vandendool", "poma"]),
        ("Sequences and diversity", ["nj", "kimura", "felsenstein", "anderson"]),
        ("Spatial statistics", ["moran", "cliff_ord", "anselin", "getis_ord", "ord_getis", "shepard"]),
        ("Charts", ["ggstatsplot"]),
    ]
    used = {k for _, ks in groups for k in ks}
    groups.append(("Other", [k for k in REFS if k not in used]))
    out = ["**📄 Report → ✍️ Write the methods paragraph** cites only the references of the analyses you used. "
           "The full list:"]
    for title, keys in groups:
        keys = [k for k in keys if k in REFS]
        if keys:
            out.append(f"\n**{title}**\n" + "\n".join(f"- {REFS[k]}" for k in keys))
    out.append("""
**Databases and reference data** (downloaded only when you choose, from approved sites):
- MS libraries: MassBank (Horai H. et al. 2010, J. Mass Spectrom. 45:703–714), MoNA (MassBank of North America),
  GNPS (Wang M. et al. 2016, Nat. Biotechnol. 34:828–837), and your own licensed NIST library (exported to MSP).
- Compound lists: PubChemLite for Exposomics (Schymanski E.L. et al. 2021, J. Cheminform. 13:19, via Zenodo) and
  the NORMAN Substance Database (SusDat). Cite the release you downloaded.
- Sequence references you load: SILVA (Quast C. et al. 2013, Nucleic Acids Res. 41:D590–D596), NCBI, UNITE; 16S
  thresholds from Yarza P. et al. (2014) Nat. Rev. Microbiol. 12:635–645.
- Formula rules: Kind T., Fiehn O. (2007) Seven Golden Rules, BMC Bioinformatics 8:105; in-silico fragmentation
  ideas from MetFrag (Ruttkies C. et al. 2016, J. Cheminform. 8:3).
- Regulatory values: Directive 2013/39/EU (EQS; check the current Official Journal) and ECHA Guidance R.10
  (assessment factors).
- Validation data sets: R drc (ryegrass, finney71), R datasets (airquality), MASS (budworm), Dobson (1990) GLM
  example, dietox (lme4 comparison), OECD 54 trout data, CCME (2009) boron.
- Plot ideas: ggplot2 (Wickham H. 2016, ggplot2: Elegant Graphics for Data Analysis, Springer), ggpubr,
  ggstatsplot, ggrepel, ComplexHeatmap (Gu Z. et al. 2016, Bioinformatics 32:2847–2849), ggridges, raincloud plots
  (Allen M. et al. 2019, Wellcome Open Res. 4:63), patchwork, cowplot, viridis, ggsci, Okabe-Ito colours.
- Results checked against: R, PySAL (Rey S.J., Anselin L. 2007, Rev. Reg. Stud. 37:5–27), pingouin, scikit-posthocs,
  scikit-bio, G*Power.
- AI models (optional): Qwen2.5 and Phi-3, run with llama.cpp, downloaded from Hugging Face.
- Map backgrounds (optional, online): © OpenStreetMap contributors; CARTO; Esri World Imagery (Esri, Maxar,
  Earthstar Geographics); OpenTopoMap (CC-BY-SA).
- Online look-ups (optional): PubChem (Kim S. et al. 2023, Nucleic Acids Res. 51:D1373–D1380), US EPA CompTox
  Chemicals Dashboard (Williams A.J. et al. 2017, J. Cheminform. 9:61), MassBank.

Check every reference against the original before citing it.""")
    return "\n".join(out)


TOPICS["📚 References & databases"] = _references_topic()


WORKFLOWS = {
    "Identify an unknown peak in LC-HRMS data": [
        "🧬 MS identification → 📂 Import & convert files: load the file.",
        "🔎 Peak explorer: click the peak, then click its ion in the MS1 spectrum.",
        "🧩 Fragments tab: check that ≥ 3 fragments co-elute (r ≥ 0.8).",
        "🧪 Formula prediction: Predict formulas → note the top formula, mass error, isotope deviation.",
        "🏷️ Compound candidates: Rank candidate compounds (with PubChemLite or your suspect list imported).",
        "Optional: send the fragment spectrum to 📚 Spectral library search for a library match.",
        "Report the confidence level (1–5) and confirm with a reference standard if possible.",
    ],
    "Find transformation products of a pharmaceutical or pesticide": [
        "🧬 MS identification → 🧬 Transformation products & metabolites.",
        "Choose the parent (name, SMILES or formula) and the scenario (e.g. biodegradation for wastewater).",
        "Look at the 🗺️ Pathway; download the SVG for your report.",
        "🔍 Find the TPs in my data: search the loaded files.",
        "Select a hit → Open in the Peak explorer → check fragments and formula.",
    ],
    "Develop an MRM method from HRMS data": [
        "🔎 Peak explorer on a standard: click the peak and the precursor ion.",
        "✅ Quantifier & qualifiers tab: note the suggested transitions and ion ratios.",
        "Use these on the triple quadrupole; optimise the collision energy per transition.",
        "Measure standards → 🎯 MRM / SIR quantification → batch areas → Calibration & validation.",
    ],
    "Calculate EC50 / EC10 and a PNEC": [
        "Load your test data (or an example such as Daphnia OECD 202).",
        "🐟 Ecotoxicology → 📉 Dose-response: choose concentration and response columns, read EC10/EC50.",
        "🧪 NOEC / LOEC if needed (Dunnett or Williams).",
        "🐟 Species sensitivity: HC5 from several species; or 🛡️ PNEC from assessment factors.",
        "⚠️ Risk quotients: compare measured concentrations with the PNEC.",
    ],
    "96-well plate toxicity test → EC50 and Excel": [
        "🐟 Ecotoxicology → 🧫 96-well plate test.",
        "Tab 1: 📝 Assign wells by list (Blank, Control, each concentration with its wells) or create a randomised "
        "layout; download the pipetting list.",
        "Tab 2: paste the plate-reader block(s) (start and end for growth rate); download the organised data (Excel).",
        "Tab 3: choose blank correction and response; check the plate quality table; exclude bad wells.",
        "Read EC10/EC50; download the results Excel (tables + charts); optionally Send to Dose-response.",
    ],
    "Algae / cyanobacteria growth test (OECD 201)": [
        "Ecotoxicology → 🦠 Algae & cyanobacteria growth → tab 1: calibrate OD/fluorescence against cell counts.",
        "💾 Keep this calibration.",
        "Tab 2: load the time course; check the validity criteria.",
        "Use growth rates for Dose-response → ErC10 / ErC50.",
    ],
    "Validate an analytical method": [
        "📏 Calibration & validation → Calibration curve: linearity, LOD/LOQ, back-calculation.",
        "Recovery & precision tab: recovery and repeatability / intermediate precision.",
        "🧪 Hypothesis tests: t-test against the certified value (trueness).",
        "🧭 Design of experiments → Robustness test.",
        "✅ QC control charts for routine use; collect everything in 📄 Report.",
    ],
    "Phylogenetic tree from 16S/18S sequences": [
        "🌳 Sequences & phylogeny → 📂 Sequences: upload the FASTA file; check the flags (short or ambiguous sequences).",
        "🧩 Alignment: align (or load an alignment made in MEGA/MAFFT).",
        "🔥 Identity / distance heat map: look at % identity between the strains.",
        "🌳 Phylogenetic tree: neighbour-joining, Kimura 2-parameter, 1000 bootstrap replicates, outgroup root.",
        "Download the Newick file and the image; 🔎 Identify sequences against a reference set if needed.",
    ],
    "Compare columns in a chart": [
        "🎨 Chart builder → Compare columns.",
        "Pick columns 1, 2 and 3; click column 3 under Hide temporarily; add column 4.",
        "Switch view: overlay, scaled overlay, pairwise scatter, correlation, or colour by a third column.",
    ],
}

# which help topic belongs to which sidebar page
TOPICS["🗂️ Compound evidence"] = """### Compound evidence workspace
Choose Chemical & biological analysis → Compound evidence. Filter loaded compounds/sections and choose Simple or Advanced columns. The page collects existing project evidence and current processed MS results; it never requests online data automatically. Names do not establish chemical identity. Keep source, qualifiers, units and assay conditions when interpreting observations. Review notes are saved with the project and do not overwrite source measurements. Save the .jilfema project before moving computers. MS spectra still require raw acquisitions.
"""

PAGE_TOPIC = {t: t for t in TOPICS}


def topic_for(page):
    """Help topic for a sidebar page label (e.g. '🧬 MS identification')."""
    return TOPICS.get(page)


def full_markdown():
    parts = ["# JILFEMA — user help\n"]
    for name, text in TOPICS.items():
        parts.append(f"## {name}\n{text.strip()}\n")
    parts.append("## Step-by-step workflows\n")
    for name, steps in WORKFLOWS.items():
        parts.append(f"### {name}\n" + "\n".join(f"{i}. {s}" for i, s in enumerate(steps, 1)) + "\n")
    fixes = [f for f in FAQ if f[0].startswith("What can I try")]
    parts.append("## When something does not work: what to try\n")
    parts += [f"**{q}** ({sec})  \n{a}\n" for q, sec, a in fixes]
    parts.append("## Frequently asked questions\n")
    parts += [f"**{q}**  \n{a}\n" for q, sec, a in FAQ if not q.startswith("What can I try")]
    return "\n".join(parts)


def to_docx(markdown):
    """Simple Markdown → Word (headings, bullets, numbered steps, bold, code)."""
    import io
    import re
    from docx import Document
    doc = Document()

    def add_runs(par, text):
        for k, piece in enumerate(re.split(r"(\*\*[^*]+\*\*|`[^`]+`|\*[^*]+\*)", text)):
            if not piece:
                continue
            if piece.startswith("**"):
                par.add_run(piece[2:-2]).bold = True
            elif piece.startswith("`"):
                r = par.add_run(piece[1:-1])
                r.font.name = "Consolas"
            elif piece.startswith("*") and len(piece) > 2:
                par.add_run(piece[1:-1]).italic = True
            else:
                par.add_run(piece)

    for line in markdown.splitlines():
        s = line.rstrip()
        if not s.strip():
            continue
        if s.startswith("#"):
            level = len(s) - len(s.lstrip("#"))
            doc.add_heading(s.lstrip("#").strip(), level=min(level, 3))
        elif re.match(r"^\s*[-*] ", s):
            indent = (len(s) - len(s.lstrip())) // 2
            p = doc.add_paragraph(style="List Bullet 2" if indent else "List Bullet")
            add_runs(p, re.sub(r"^\s*[-*] ", "", s))
        elif re.match(r"^\s*\d+\. ", s):
            p = doc.add_paragraph(style="List Number")
            add_runs(p, re.sub(r"^\s*\d+\. ", "", s))
        else:
            add_runs(doc.add_paragraph(), s.strip())
    buf = io.BytesIO()
    doc.save(buf)
    return buf.getvalue()


# ---------------------------------------------------------------- questions and answers (offline search)

FAQ = [
    ("Can I get CAS, pKa, log Kow and fragments for compounds that are not built in?", "🧬 MS identification",
     "Yes: in the **📋 Compound property table** (and the fate & toxicity prediction) press **🌐 Complete from the "
     "internet** with online look-ups switched on: CAS, use class, measured pKa / log Kow / solubility from PubChem "
     "and ions from MassBank spectra, for any compound. Offline, import a list such as NORMAN SusDat: its CAS and "
     "use columns are used."),
    ("How do I build a metabolite suspect list for wastewater?", "🧬 MS identification",
     "**🧬 Transformation products → Many parents → one suspect list**: paste the parents, choose the metabolism "
     "scenario; phase I / II metabolites come in one list with exact masses. Save it as a compound list for suspect "
     "screening, and add literature metabolites as a list of their own."),
    ("How do I choose internal standards for compounds without a labelled standard?", "🧬 MS identification",
     "Quantitation batch → **⚖️ Internal standards → 🎯 Suggest internal standards by relative recovery**: choose "
     "unspiked and spiked injections and the added amount; the internal standard with the recovery closest to 100 % "
     "(within an RT distance) is suggested and can be applied in one click."),
    ("Is there something like EPI Suite / ECOSAR to predict fate and toxicity?", "🐟 Ecotoxicology",
     "Yes: **🐟 Ecotoxicology → 🔮 Fate & toxicity prediction**. Paste compound names: log Kow, solubility, Koc, BCF, "
     "fish / Daphnia / algae acute toxicity, biodegradation alerts, GHS class, PBT screening and a screening PNEC, "
     "each with its method. Type measured values to replace estimates. Use it for screening, not as measured data."),
    ("Can I get a table of properties (CAS, masses, pKa, log Kow, log D, fragments) for my list of compounds?",
     "🧬 MS identification",
     "Yes: **🧬 MS identification → 3 · Identify → 📋 Compound property table**. Paste the names, choose the columns "
     "(2D structures optional), type in measured values if you have them, preview and download as Excel, Word, PDF "
     "or PNG."),
    ("Can I preview a chart or table before downloading it?", "🖼️ Chart gallery",
     "Yes: in the **🖼️ Chart gallery** every chart has *👁️ Preview at the download size* (and the merged figure "
     "its own preview); the compound property table shows a print preview; the pathway chart is shown at the "
     "chosen sheet size."),
    ("Can I see all my charts together, open one in its own browser tab or download them all?", "🖼️ Chart gallery",
     "Yes: **🖼️ Chart gallery** (sidebar) collects every chart of the session. Each has **⬇️ Download** with its own "
     "format and size; *↗️ Open in browser tabs* opens charts full-window in new tabs; *Prepare the ZIP* downloads "
     "all; *🧩 Merge charts* combines several into one figure with its own size."),
    ("The TP page only shows the built-in compounds — how do I use another parent?", "🧬 MS identification",
     "Type any name: all your compound lists are searched at once. If the compound is in none of them, switch on "
     "*Online look-ups* (sidebar → ⚙️ Online services) and press **🌐 Find … on PubChem** (only the name is sent), "
     "then **💾 Keep** it; or choose *Structure (SMILES)*; or open **➕ Add compounds to your lists** to type names "
     "and SMILES or import a whole suspect list (CSV / Excel, e.g. NORMAN SusDat). Added compounds are found by "
     "name in every MS tool."),
    ("Can I subtract the blank from some compounds or samples only?", "🧬 MS identification",
     "Yes. In the quantitation batch open *➖ Blank subtraction* (settings): switch it on for the batch, choose the "
     "compounds (or tick *Subtract the blank for this compound* in the Data review), and untick *Subtract blank* in "
     "the sample list for injections that should keep their value. The same choices are in every calibration panel."),
    ("Can I calibrate with the reference standard only instead of the ratio to the internal standard?",
     "🧬 MS identification",
     "Yes: Data review → the compound → *Calibrate with*: *Ratio to an internal standard* (choose which) or "
     "*Reference standard only*. Samples follow the same choice; single injections can still differ in the ISTD "
     "column. The calibration panels in other sections have the same switch."),
    ("Is there a calibration for cyanobacteria growth or other measurements outside MS?", "🐟 Ecotoxicology",
     "Yes: **🐟 Ecotoxicology → 📏 Calibration**, the *Full calibration panel* in the algae & cyanobacteria growth "
     "test, the 96-well plate (*📏 Calibration* tab), **💧 Water quality → 📏 Calibration** and **📏 Calibration & "
     "validation → 🧪 Standards → samples**. Each adds the calculated amounts as a new column to the data."),
    ("Can JILFEMA read my MassLynx sample list?", "🧬 MS identification",
     "Export it from MassLynx as text/CSV (FILE_NAME, TYPE, CONC_A …) and load it under *2. Sample list → 📥 "
     "Instrument sample list*: types, levels, names and dilutions are filled in for every file. Xcalibur / "
     "TraceFinder sequences and MassHunter worklists work the same way."),
    ("Can I switch off the activity log or the record of manual integrations?", "🚀 Getting started",
     "Yes: sidebar → 🗒️ Activity log has one switch for each."),
    ("How do I print a report per sample?", "🧬 MS identification",
     "**📊 Quantitation batch → 🧾 Sample reports (PDF)** below the results: choose the injections; each gets its "
     "results table and the chromatograms of all compounds."),
    ("How do I change which internal standard a compound uses?", "🧬 MS identification",
     "**📋 Data review**: choose the compound in the list; below it, *Internal standard used* is a drop-down of the "
     "compounds marked as internal standards (set *Role* to mark one). The *ISTD* column of the sample results "
     "changes it for single injections. The curve and all results update at once."),
    ("Can I use only some calibration levels, or a single point?", "🧬 MS identification",
     "Yes: in the calibration window untick levels under *Levels in the curve* (any number, down to one level = "
     "single-point calibration through the origin), or untick single injections with *Excluded*."),
    ("How do I load 200 Waters .raw files at once?", "🧬 MS identification",
     "In **📊 Quantitation batch → A folder on this computer** (or the folder source of the non-target screening) "
     "give the folder that holds the .raw folders, e.g. the MassLynx project's Data folder. All injections are "
     "listed and read in parallel — no converting or loading one by one. *📂 Import → Open every file in a folder* "
     "opens them all for viewing."),
    ("Can I mark standards, QCs and blanks while reviewing?", "🧬 MS identification",
     "Yes: in **📋 Data review** the *Sample type* column is a drop-down (Standard, QC, Blank, Sample, Skip) and "
     "*Level* and *ISTD* can be edited; the calibration curve and all results update immediately."),
    ("How many samples can a batch have?", "🧬 MS identification",
     "There is no fixed limit; 200 injections × 52 compounds were read in 35 s (3 files in parallel) with 450 MB of "
     "memory. For very large batches use the folder source and save the project: it reopens without the raw files."),
    ("Can I use average response factor or point-to-point calibration?", "🧬 MS identification",
     "Yes: choose *Average response factor* (RSD of the RFs is shown) or *Point to point* as the calibration model, "
     "for the whole batch or per compound."),
    ("Can I review a batch like in TraceFinder or TargetLynx?", "🧬 MS identification",
     "Yes: **📊 Quantitation batch → 📋 Data review** shows the compound list, the sample results with status and "
     "Excluded boxes, and movable, resizable windows (quan peak, internal standard, confirming ions, ion overlay, "
     "calibration curve) that can be minimised to a dock. Peaks are integrated automatically or by hand."),
    ("How do I add more confirming (qualifier) ions?", "🧬 MS identification",
     "In the compound list put the first in *Qualifier m/z* and the others in *More qualifier m/z*, separated by ; "
     "(up to 5). Each gets its own ion-ratio check and the *Confirm* column shows ✓ or ✗."),
    ("How do I compare two methods (Passing–Bablok, Bland–Altman)?", "📏 Calibration & validation",
     "**Calibration & validation → ⚖️ Method comparison**: choose the two columns; Passing–Bablok or Deming "
     "regression with confidence intervals, Bland–Altman bias and limits of agreement, and a TOST equivalence test."),
    ("Which samples are above a limit, and what is ΣPFAS?", "🧬 MS identification",
     "Add *Limit* and *Group* columns to the compound list; **✅ QA/QC, limits & groups** lists the exceedances and "
     "the group totals per sample."),
    ("How do I find all PFAS (or glucuronides) in my files?", "🧬 MS identification",
     "**🧬 MS identification → 3 · Identify → 🔍 Fragment & neutral-loss search (MassQL)**: choose the example "
     "query (CF₃⁻/C₂F₅⁻ fragments, the 176.0321 loss …) or write your own, and search all loaded files."),
    ("How do I compute GC-MS retention indices?", "🧬 MS identification",
     "**📏 GC-MS retention index & SIM ions**: enter the alkane retention times (carbon number and RT), then paste "
     "retention times or upload a table; van den Dool & Kratz for temperature programmes, Kováts for isothermal."),
    ("Can I merge data from two LC methods or two labs?", "🧬 MS identification",
     "Yes: in **🧪 Non-target screening → ⚖️ Compare with other software**, load the other feature table and press "
     "**🔗 Combine**: retention times are mapped through shared features and the tables merged (metabCombiner)."),
    ("Can I import MassBank records directly?", "🧬 MS identification",
     "Yes: under **📚 Spectral library search → library manager**, give the path of a MassBank record (.txt), a "
     "folder of records or a .zip of them."),
    ("How should missing values in the feature table be handled?", "🧬 MS identification",
     "Gap filling (re-integration from the raw data) first. For what is still missing choose under *Missing values "
     "in the statistics*: half minimum if they are below the detection limit, random forest or kNN if they are "
     "random, or the mixed method when both occur (the usual case)."),
    ("How do I correct signal drift over a long sequence?", "🧬 MS identification",
     "Inject a pooled QC regularly (e.g. every 5–10 injections). In **🧪 Non-target screening**, fill in the *Order* "
     "and *Batch* columns, build the feature table, then **Quality → 🧹 Correct signal drift and batches with the "
     "QCs**. The QC RSD before and after shows the gain."),
    ("Which test should I use for the volcano plot with few replicates?", "🧬 MS identification",
     "With 3–5 samples per group choose the **moderated t-test (limma)**: it shrinks each feature's variance "
     "towards the typical variance of all features, which gives more power without more false positives."),
    ("Does JILFEMA do OPLS-DA with VIP and permutation tests?", "🧬 MS identification",
     "Yes: **🧪 Non-target screening → 📊 PLS-DA / OPLS-DA**. Trust the model only with a clearly positive Q² and a "
     "small permutation p."),
    ("Which features are the same compound (adducts, isotopes, dimers)?", "🧬 MS identification",
     "**🧪 Non-target screening → 🔗 Ion identity** groups co-eluting features with the same peak shape whose m/z "
     "difference fits two ions of one neutral mass, and gives the neutral mass to search in databases."),
    ("How do I make a molecular network like GNPS?", "🧬 MS identification",
     "**🧪 Non-target screening → 🕸️ Molecular network** compares the MS/MS spectra of the features (modified "
     "cosine) and draws the clusters; download edges and nodes for Cytoscape. It needs DDA or PRM MS/MS scans."),
    ("How do I check JILFEMA against MZmine, MS-DIAL or my vendor software?", "🧬 MS identification",
     "Non-target: **⚖️ Compare with other software** tab — load the other program's feature table. Quantitation: "
     "**⚖️ Compare with vendor software** under the results — load the vendor report. Both show which "
     "features/results agree and how closely."),
    ("How accurate are the masses of my peaks?", "🧬 MS identification",
     "**🧬 MS identification → 📊 Quantitation batch → view 🎯 Mass accuracy** (or the tab *🎯 Mass accuracy & "
     "recalibration* of the non-target screening). Every peak's m/z is averaged over the whole peak; you get the "
     "error in ppm per peak, compound and injection, its dependence on m/z, RT and intensity, and a recalibration "
     "from known compounds."),
    ("How do I check peak shape, tailing, plates and resolution?", "🧬 MS identification",
     "**📊 Quantitation batch → view 📐 Peak quality**: FWHM, USP tailing, asymmetry, plate number, resolution and "
     "purity for every peak, with system-suitability limits."),
    ("Can JILFEMA predict retention times of candidate compounds?", "🧬 MS identification",
     "Yes: **🧬 MS identification → ⏱️ Retention-time prediction** trains a model on your standards (SMILES and RT) "
     "and checks it by cross-validation; then candidates in the Peak explorer and the non-target annotation are "
     "scored by their predicted retention time."),
    ("Can I search PubChem, CompTox or MassBank online?", "🧬 MS identification",
     "Yes, if you switch on *Compound & spectrum look-ups* in the sidebar (⚙️ Online services). The Peak explorer "
     "then sends the top formulas (nothing else) and adds the structures it gets back to the candidates."),
    ("How do I get satellite or street maps behind my sampling sites?", "🗺️ Spatial analysis",
     "Switch on *Map backgrounds* in the sidebar (⚙️ Online services), then choose the background on the map tab: "
     "street (OpenStreetMap or CARTO), satellite (Esri) or terrain (OpenTopoMap)."),
    ("How do I use newer EQS or national limit values?", "🐟 Ecotoxicology",
     "**🐟 Ecotoxicology → 🇪🇺 EQS compliance → EQS values**: edit the table and save it as your own list, import a "
     "CSV (Substance, CAS, AA and MAC in µg/L, ng/L or mg/L), or fetch a current CSV from an approved address."),
    ("How does JILFEMA update itself?", "🚀 Getting started",
     "Switch on *Check for new versions* in the sidebar (⚙️ Online services) and press **Check now**. The zip "
     "version can download and install the new release (checksum checked, old version backed up); the desktop app "
     "and the WebAssembly version show the release page instead."),
    ("How do I load my data?", "🏠 Data",
     "In the sidebar, **Upload** a CSV or Excel file (or choose an example → **Load example**). One row per "
     "sample, one column per variable, dot as decimal separator. Check it under **🏠 Data**."),
    ("How do I calculate EC50 or EC10?", "🐟 Ecotoxicology",
     "**🐟 Ecotoxicology → 📉 Dose-response**: choose the concentration and response columns (or affected / total "
     "for quantal data such as Daphnia immobilisation). The best model is chosen by AIC; EC10 and EC50 come with "
     "95 % confidence intervals and are marked on the chart."),
    ("How do I get NOEC and LOEC?", "🐟 Ecotoxicology",
     "**🐟 Ecotoxicology → 🧪 NOEC / LOEC**: Dunnett or Williams for continuous data, Fisher or Cochran-Armitage for "
     "quantal data (OECD 54). The NOEC is the highest concentration without a significant effect."),
    ("How do I calculate the HC5 / species sensitivity distribution?", "🐟 Ecotoxicology",
     "**🐟 Ecotoxicology → 🐟 Species sensitivity (SSD, HC5)**: one toxicity value per species (geometric mean if "
     "several). Six distributions are fitted and model-averaged; HC5 with its confidence interval."),
    ("How do I calculate a PNEC or risk quotient?", "🐟 Ecotoxicology",
     "**🛡️ PNEC from assessment factors** gives the PNEC (ECHA R.10). **⚠️ Risk quotients & mixtures**: RQ = "
     "measured concentration / PNEC; RQ ≥ 1 indicates a risk; sum of RQs for mixtures."),
    ("How do I analyse a 96-well plate test (randomised layout)?", "🐟 Ecotoxicology",
     "**🐟 Ecotoxicology → 🧫 96-well plate test**: tab 1 assign wells by list (e.g. Blank: A1, A2, C5, D9) or create a "
     "randomised layout; tab 2 paste the 8 × 12 plate-reader readings; tab 3 gives blank-corrected responses, plate "
     "checks, EC10/EC50 with the chart, and Excel downloads with charts."),
    ("Can I say which wells are blanks, controls or a concentration?", "🐟 Ecotoxicology",
     "Yes: **🧫 96-well plate test → 📝 Assign wells by list**. One row per group (Blank, Control, Reference 50, …) "
     "with its wells, e.g. `A1, A2, C5, D9`, ranges `B3-B8`, blocks `B2:D4`, `row C`, `column 5`."),
    ("Can I download the organised data and results in Excel with charts?", "🐟 Ecotoxicology",
     "Yes. In the 96-well plate test: *Download the organised data (Excel)* after loading the readings, and *Download "
     "the results (Excel)* with the tables and real Excel charts next to them (editable in Excel)."),
    ("Can I edit a chart (axis titles, ranges, log scale)?", "🚀 Getting started",
     "Yes: **✏️ Edit chart** above every chart: title, axis titles, min/max of each axis, log axes, font size, "
     "height, grid lines and legend position. In the report each chart has the same editor."),
    ("Can I see and edit the Word/PDF report before downloading?", "📄 Report",
     "Yes. In **📄 Report** edit titles, comments, tables (✏️ Edit table) and charts (✏️ Edit chart), click *Build "
     "report files* and check **👁️ Preview before downloading** (PDF pages or web view), then download."),
    ("How do I show the equation and R² on the calibration chart?", "📏 Calibration & validation",
     "Under the calibration chart choose *Show the equation and R²*: on the chart, above the chart and/or in the "
     "legend; tick *Equation* and *R²*."),
    ("How do I check the cell calibration in a cyanobacteria / algae test?", "🐟 Ecotoxicology",
     "**🐟 Ecotoxicology → 🦠 Algae & cyanobacteria growth → tab 1 · Cell calibration**: counted cells against OD or "
     "fluorescence, choose the model (Mandel test for linearity), check LOD/LOQ, then **💾 Keep this calibration** "
     "and use tab 2 for growth rates and the OECD 201 validity criteria."),
    ("How do I make a calibration curve and get LOD and LOQ?", "📏 Calibration & validation",
     "**📏 Calibration & validation → Calibration curve / LOD / LOQ**: choose concentration (x) and response (y), "
     "model and weighting. LOD = 3.3·Sy/x/b and LOQ = 10·Sy/x/b; enter sample responses under *Quantify unknown "
     "samples*."),
    ("How do I validate my analytical method (recovery, precision)?", "📏 Calibration & validation",
     "Use **Calibration curve** (linearity, LOD/LOQ), **Recovery & precision** (recovery %, repeatability, "
     "intermediate precision), **🧪 Hypothesis tests → one-sample t-test** against a certified value and "
     "**🧭 Design of experiments → Robustness test**. See the workflow *Validate an analytical method*."),
    ("How do I compare two methods or two groups?", "🧪 Hypothesis tests",
     "**🧪 Hypothesis tests**: paired t-test for two methods on the same samples, two-sample t-test for two "
     "independent groups, ANOVA + Tukey for three or more groups, F-test for precision. p < 0.05 = significant."),
    ("How do I find outliers?", "🧪 Hypothesis tests",
     "**🧪 Hypothesis tests → Outlier tests (Grubbs, Dixon Q)**. For time series of water data, *💧 Water quality → "
     "Data & quality checks* flags possible outliers too."),
    ("How do I plan an experiment (DoE)?", "🧭 Design of experiments",
     "**🧭 Design of experiments → Create design**: choose the design (factorial, Plackett-Burman, CCD, "
     "Box-Behnken…), enter factors and ranges, download the randomised run sheet. After the experiments add the "
     "results and use **Analyse results**."),
    ("How do I optimise several responses at once?", "🧭 Design of experiments",
     "**🧭 Design of experiments → Multi-response (desirability)**; for the region where all responses meet their "
     "limits use **Design space (MODR)**."),
    ("How do I do a PCA?", "🔬 Multivariate (PCA, HCA, PLS)",
     "**🔬 Multivariate → PCA**: choose the variables, autoscale (unit variance), read the scores plot (samples) "
     "and loadings plot (variables). Columns with one value are left out automatically."),
    ("How do I calculate a half-life / DT50?", "⏱️ Kinetics & degradation",
     "**⏱️ Kinetics & degradation → Decay of a compound**: time and concentration columns; zero-, first- and "
     "second-order fits with DT50 and DT90. *Parent → transformation product* for a TP formed from the parent."),
    ("How do I test a trend over time in water data?", "💧 Water quality",
     "**💧 Water quality → 📈 Trends over time**: Mann-Kendall (or seasonal Kendall by month) with Sen's slope per "
     "year."),
    ("How do I check compliance with discharge limits or EQS?", "💧 Water quality",
     "Discharge limits: **💧 Water quality → ✅ Compliance**. Surface-water EQS: **🐟 Ecotoxicology → 🇪🇺 EQS "
     "compliance (WFD)** (annual average and MAC per site and year)."),
    ("How do I open my LC-MS raw files?", "🧬 MS identification",
     "**🧬 MS identification → 📂 Import & convert files**: give the path (or upload). Waters .raw folders open "
     "directly (full scan, MSᴱ and TOF MS/MS functions; quadrupole MRM / SIR need msconvert); Thermo, Agilent and Sciex are converted with ThermoRawFileParser / msconvert; mzML/mzXML/MGF/MSP "
     "open directly."),
    ("How do I identify an unknown peak?", "🧬 MS identification",
     "**🧬 MS identification → 🔎 Peak explorer**: click the peak, click its ion, then use the tabs: fragments, "
     "co-eluting ions, **🧪 Formula prediction** (probabilities) and **🏷️ Compound candidates**. See the workflow "
     "*Identify an unknown peak*."),
    ("How do I see the fragments of a peak?", "🧬 MS identification",
     "**🔎 Peak explorer → 🧩 Fragments (all functions)** shows the fragments in every function (DDA, PRM, DIA, MSᴱ "
     "high energy, each collision energy) with co-elution scores. **🧩 Fragments of a peak** does the same from a "
     "typed m/z and RT."),
    ("How do I choose quantifier and qualifier ions / MRM transitions?", "🧬 MS identification",
     "**🔎 Peak explorer → ✅ Quantifier & qualifiers**: the most intense specific co-eluting fragment is the "
     "quantifier; the next ones are qualifiers with ion-ratio windows (SANTE ±30 %, EU 2021/808 ±40 %)."),
    ("How do I predict the formula of an ion?", "🧬 MS identification",
     "**🔎 Peak explorer → 🧪 Formula prediction** (uses isotopes, fragments and adducts; gives probabilities) or "
     "**🧮 Formula calculator → m/z → formula**."),
    ("How do I search a spectral library (NIST, MassBank, MoNA, GNPS)?", "🧬 MS identification",
     "**📚 Spectral library search → Libraries**: import the MSP/MGF file once (NIST: export with lib2nist). Then "
     "*Search one spectrum* or *Search all MS/MS of a file*."),
    ("How do I predict transformation products or metabolites?", "🧬 MS identification",
     "**🧬 MS identification → 🧬 Transformation products & metabolites**: give the parent (name, SMILES or "
     "formula), choose the scenario, see the pathway with arrows, save the TP list and search your files for it."),
    ("How do I quantify MRM or SIR data?", "🧬 MS identification",
     "**🎯 MRM / SIR quantification**: integration windows, areas, S/N, ion ratios; batch areas for all files → "
     "*Use this table as the data set* → **📏 Calibration & validation**."),
    ("How do I make a phylogenetic tree from sequences?", "🌳 Sequences & phylogeny",
     "**🌳 Sequences & phylogeny**: load FASTA → *🧩 Alignment* → *🌳 Phylogenetic tree* (neighbour-joining with "
     "bootstrap, midpoint or outgroup root); download the Newick file for MEGA, iTOL or FigTree."),
    ("How do I identify a strain from its 16S sequence?", "🌳 Sequences & phylogeny",
     "**🌳 Sequences & phylogeny → 🔎 Identify sequences**: load your sequences and a reference FASTA (e.g. NCBI 16S "
     "RefSeq or SILVA, or your own collection); the best hits are listed with % identity and coverage."),
    ("How do I make a heat map of an OTU / gene expression table?", "🌳 Sequences & phylogeny",
     "**🌳 Sequences & phylogeny → 🗺️ Heat map of a data table**: choose sample names and features, the "
     "transformation (relative abundance, CLR, log, z-score) and clustering; dendrograms are drawn."),
    ("How do I draw a tree from IQ-TREE, RAxML or MEGA?", "🌳 Sequences & phylogeny",
     "**🌳 Sequences & phylogeny → 🌲 Draw a tree file**: upload the .treefile/.nwk/.nex file; root by midpoint or "
     "outgroup, hide low support values, and colour the tips by a column of your data table."),
    ("How do I compare microbial communities (alpha and beta diversity)?", "🌳 Sequences & phylogeny",
     "**🌳 Sequences & phylogeny → 🧮 Diversity**: load the count table (one row per sample, one column per taxon), "
     "choose the sample-name and group columns; alpha diversity with Kruskal-Wallis, rarefaction curves, PCoA with "
     "PERMANOVA (Bray-Curtis, Jaccard or Aitchison)."),
    ("Does JILFEMA have its own AI?", "🚀 Getting started",
     "Yes: **JILFEMA AI**, a language model that runs **on your computer** (❓ Help → 💬 Chat → *🧠 JILFEMA AI*). "
     "Download a model once (small 1.1 GB recommended; larger ones give better answers but need more memory). It "
     "answers from JILFEMA's help and a summary of your data; nothing is sent anywhere. It can be wrong: check its "
     "answers, especially numbers and method choices. Not available in the WebAssembly version (tablets and "
     "start_windows_webassembly.bat): use start_windows.bat or the desktop app."),
    ("Can I chat with the help, and does it remember my questions?", "🚀 Getting started",
     "Yes: **❓ Help → 💬 Chat & suggestions**. It answers from the built-in help, offline, suggests analyses, charts "
     "and tests for your loaded data, and what to try when something fails. Your questions are kept in "
     "~/.jilfema/assistant_memory.json on this computer only (untick *Remember my questions* to stop; *Forget my "
     "questions* deletes them). When it has no answer it writes the question to copy and ask online, describing your "
     "columns but not your values."),
    # ---- what to try when something does not work (used by the chat assistant)
    ("What can I try if the EC50 fit fails or looks wrong?", "🐟 Ecotoxicology",
     "Check that concentrations are numbers (no units in the cells) and that controls are at concentration 0. Look at "
     "the response axis: inhibition (%) rises, survival falls — pick the matching direction. Compare the models in "
     "*📉 Dose-response* (the table ranks them by AIC) and try a 3-parameter model (lower limit fixed at 0) when the "
     "data do not reach a lower plateau. If the EC50 lies outside the tested range, report it as > highest "
     "concentration instead of extrapolating."),
    ("What can I try if the confidence interval of the EC50 is very wide?", "🐟 Ecotoxicology",
     "Wide intervals come from few concentrations near the EC50, a shallow curve or scattered replicates. Use the "
     "CI on the log scale (or bootstrap), check for outlying replicates, and fix a plateau that is known (e.g. upper "
     "limit 100 %) to reduce the number of parameters. For the next test, place more concentrations around the "
     "expected EC50."),
    ("What can I try if the calibration R² is low or the line is curved?", "📏 Calibration & validation",
     "Look at the residual plot: a curve means non-linearity — narrow the range or use the quadratic model (the "
     "Mandel and lack-of-fit tests say whether it is justified). A funnel shape (spread grows with concentration) "
     "calls for weighting 1/x or 1/x². Check single points with large residuals or poor back-calculated accuracy, "
     "and re-inject rather than delete without a reason."),
    ("What can I try if the LOD or LOQ is too high?", "📏 Calibration & validation",
     "The LOD from a calibration depends on the residual standard deviation, so a wide range inflates it: calibrate "
     "with low standards only, use weighting (1/x) and check the intercept. Alternatively estimate LOD from blank or "
     "low-level replicates. Report which approach was used."),
    ("What can I try if my data are not normally distributed?", "📊 Descriptive statistics",
     "Check the Q-Q plot and outliers first (one wrong value can make the test fail). Try a log transformation "
     "(concentrations are often log-normal). Otherwise use the non-parametric tests in *🧪 Hypothesis tests* "
     "(Mann-Whitney, Wilcoxon, Kruskal-Wallis). With small groups the normality test has little power, so judge "
     "from the plots too."),
    ("What can I try if I have outliers?", "🧪 Hypothesis tests",
     "Confirm with Grubbs or Dixon's Q test in *🧪 Hypothesis tests*, then look for a reason (typing error, failed "
     "injection, contaminated well). Remove a value only with a documented reason; otherwise use robust or "
     "non-parametric methods and report both analyses."),
    ("What can I try if my file does not load or columns look wrong?", "🏠 Data",
     "Save the sheet as .xlsx or .csv with one header row and one column per variable. Decimal commas and codes such "
     "as NA, n.a. or - are converted when loading; units belong in the header, not in the cells. For Excel files "
     "with several sheets choose the sheet. If a number column shows as text, look for stray characters (spaces, "
     "'<' signs: those are treated as below-limit values)."),
    ("What can I try if there are empty cells or values below the LOQ?", "🏠 Data",
     "Open *🏠 Data → 🧩 Missing and below-LOQ values*: see where the gaps are, use ROS or Kaplan-Meier statistics "
     "for below-limit values, convert them (LOQ/2, LOQ…) into new columns, or fill gaps for multivariate analysis. "
     "Each analysis also says how many rows it used."),
    ("What can I try if the chart is crowded or unreadable?", "🎨 Chart builder",
     "Limit the columns shown (*🧮 Columns used* in the Chart builder), facet by a group, use a log axis for data "
     "spanning orders of magnitude, and edit titles, axis ranges and fonts in the chart editor below each chart. "
     "For many variables a heat map or PCA biplot reads better than many lines."),
    ("What can I try if a peak or compound is not found in my MS data?", "🧬 MS identification",
     "Check the mass tolerance (ppm or Da) against your instrument's accuracy, the adduct (e.g. [M+H]⁺, [M+Na]⁺, "
     "[M−H]⁻) and the polarity of the run; widen the retention-time window. For Waters data confirm the right "
     "function is selected; if direct reading is not verified, convert with msconvert. Look at the XIC before the "
     "integration."),
    ("What can I try if bootstrap support in my tree is low?", "🌳 Sequences & phylogeny",
     "Low support means the data do not resolve that group. Check the alignment for badly aligned ends or a reversed "
     "sequence, trim to the region all sequences cover, use a longer marker or more informative gene, and try MAFFT. "
     "Very similar sequences (e.g. 16S within a genus) often cannot be resolved; collapse branches below 70 %."),
    ("What can I try if PERMANOVA is significant but groups overlap in the PCoA?", "🌳 Sequences & phylogeny",
     "Look at PERMDISP: if it is also significant, the groups differ in spread rather than in position. Check R² "
     "(effect size), not only p. Rarefy or use relative abundance or Aitchison distance so sequencing depth does not "
     "drive the result, and look at PC3 too."),
    ("What can I try if the DoE model fits poorly?", "🧭 Design of experiments",
     "Check lack of fit and the residual plots. Try a transformation of the response (log, square root), remove "
     "non-significant terms (auto-reduce), add curvature (centre points, axial runs) if the response bends, and "
     "look for a run that does not fit (wrong setting recorded?)."),
    ("What can I try if my results are lost when I switch pages?", "🚀 Getting started",
     "Settings and results are kept when you switch pages during a session. They are lost when the app is closed, "
     "so download tables (Excel), charts (camera icon) and the report before closing."),
    ("How do I save my work and continue later?", "🚀 Getting started",
     "Sidebar → **💼 Project (save / open)** → *Prepare the project file* → *Download*: one .jilfema file with the "
     "data, all page settings, the report and the activity log. *Open the project* continues where you stopped. On a "
     "computer the session is also autosaved and can be restored after closing JILFEMA."),
    ("Can JILFEMA write the methods section for my paper?", "📄 Report",
     "**📄 Report → ✍️ Methods paragraph and references → Write the methods paragraph** drafts it from the analyses "
     "in the report, their settings and the software versions, with the references. Edit it before use."),
    ("How do I run the same analysis on many compounds or files?", "🧰 Templates & batch",
     "**🧰 Templates & batch**: *Batch: dose-response* (EC50 for every compound, species or file) or *Batch: "
     "calibration* (every analyte and sample). For any page, save its settings as a **template** and apply it to new "
     "data."),
    ("How do I quantify 50 compounds in 150 samples with a calibration?", "🧬 MS identification",
     "**🧬 MS identification → 📊 Quantitation batch**: choose the folder with the mzML files, mark standards (with "
     "their level), QCs, blanks and samples, give the compound list (formula or m/z, RT, internal standard) and "
     "**Process the batch**. Switch between the workspace (sample list, analyte and internal-standard peaks, "
     "calibration), compound view, results matrix and calibration summary; export everything to Excel."),
    ("JILFEMA does not start on Windows: an import error, 'blocked', or Smart App Control.", "🌐 Languages",
     "Windows 11 Smart App Control blocks unsigned program files, which the scientific Python packages contain. Use "
     "**start_windows_webassembly.bat** (JILFEMA runs inside Edge/Chrome, not blocked), or turn Smart App Control "
     "off (Windows Security → App & browser control; on some versions it cannot be switched on again without "
     "reinstalling Windows), or ask IT on a managed computer. A damaged install (interrupted first start) is "
     "repaired by the launcher automatically; if not, recreate the Python environment printed by the Windows launcher (or the in-app .venv on macOS/Linux) and start again."),
    ("Can I print several EICs at once?", "🧬 MS identification",
     "Yes: **🖨️ Print EICs** in the quantitation batch (choose compounds and injections) or in the chromatogram "
     "workspace (a list of m/z × files): one EIC per page, a grid of 4–15 per A4 page, or overlays, as a PDF or PNG "
     "images."),
    ("Can I quantify triple-quad MRM data in the batch?", "🧬 MS identification",
     "Yes: in the compound list give Q1 (MRM/SIR) and Q3 (MRM), and a qualifier Q3 for the ion ratio; the stored MRM "
     "chromatograms of each file are used (Q1 alone = SIR/SIM channel). Try the simulated triple-quad MRM batch."),
    ("Can I build a library from my own standards?", "🧬 MS identification",
     "Yes: after processing a quantitation batch, **📚 Build an in-house library from the standards** collects the "
     "retention time and MS/MS spectrum of every compound and installs them as a library and a compound list with "
     "RT, used by library search and non-target annotation."),
    ("Can I choose a different internal standard for some samples?", "🧬 MS identification",
     "Yes: in the quantitation batch, the sample list has an *Internal standard* column (for all compounds of that "
     "injection, or (none)), and *⚖️ Internal standard per injection and compound* overrides single results; both "
     "can be loaded from Excel. *⚖️ Internal standards* compares the results with each internal standard."),
    ("My file has several MS functions (MSᴱ, two full scans, lock mass). Can I see and use each one?",
     "🧬 MS identification",
     "Yes: *🖥️ Chromatogram workspace* and *📈 Data viewer* list every function (polarity, m/z range, scan time, "
     "collision energy, scan filter) and let you choose one; in the quantitation batch each compound can use its "
     "own MS level, function and precursor. Thermo scan filters, Agilent All Ions energies and polarity switching "
     "are separated into functions automatically."),
    ("What should I cite? Which papers and databases does JILFEMA use?", "📚 References & databases",
     "**📄 Report → ✍️ Write the methods paragraph** writes the methods text with the references of exactly the "
     "analyses you used. The full list of papers, standards, software and databases is in **❓ Help → 📚 Browse → "
     "📚 References & databases**. Also cite the release of any database you downloaded (MassBank, PubChemLite, "
     "SILVA …)."),
    ("Can I use JILFEMA in my language (French, Arabic, Chinese, Hausa, Yorùbá, Igbo …)?", "🌐 Languages",
     "Yes: **🌐 Language** at the top of the sidebar: English, 简体中文, हिन्दी, Español, Français, العربية, বাংলা, "
     "Português, Русский, اردو, Bahasa Indonesia, Deutsch, 日本語, Türkçe, Kiswahili, Hausa, Yorùbá, Igbo and Abua. "
     "Menus, page names, buttons and titles are translated and the AI assistant answers in that language; other "
     "texts stay in English until translated. Hausa, Yorùbá and Igbo are drafts for native speakers to check, "
     "Abua is an empty template: **❓ Help → 🌐 Translations** collects the texts on screen and gives a file to "
     "translate and load back. Results are the same in every language."),
    ("Can I make ggplot2 / ggpubr style figures with p-value brackets?", "🎨 Chart builder",
     "Yes: **🎨 Chart builder** → *Box plot* (or any group view) → **➕ Add p-values** for ggpubr brackets, or "
     "*Statistics & R-style → Groups with statistics* for a ggbetweenstats figure. Choose a ggplot2/ggpubr theme "
     "under *Plot settings*, a viridis or ggsci palette under *Appearance*, and combine charts with **🧩 Add to "
     "panel** (patchwork)."),
    ("Where are the hot spots of contamination on my map?", "🗺️ Spatial analysis",
     "**🗺️ Spatial analysis → 🔥 Hot spots (Gi*)** with one row per site (longitude, latitude, value). Sites whose "
     "value and neighbours are high together are hot spots (90/95/99 % confidence). **🧩 Clusters** gives Moran's I "
     "(is there a pattern at all?) and spatial outliers; **🌈 Interpolation** draws a surface between the sites."),
    ("Can I load the file from my plate reader, ICP-MS or GC-MS directly?", "🏠 Data",
     "Yes: **🏠 Data → 🔌 Instrument file**. Plate-reader exports (Tecan, BMG, BioTek Gen5, SoftMax; plate blocks, "
     "well lists, kinetic well columns) are found in every sheet and can be sent to the 96-well plate test. ICP-MS "
     "and quantitation reports with two or three header rows become one table with joined column names; '<LOD' "
     "and 'n.d.' are left empty and counted."),
    ("How many replicates do I need?", "📐 Power & sample size",
     "**📐 Power & sample size**: give the smallest effect worth detecting and its variability; it gives the sample "
     "size for 80 % power (as G*Power), the minimum detectable difference of a NOEC design, or the expected precision "
     "of an EC50 for a planned design."),
    ("How do I analyse repeated measurements of the same flasks or animals?", "🧮 Mixed models & GLMs",
     "**🧮 Mixed models & GLMs → Mixed model**: the flask/animal is the random group, treatment and time are fixed "
     "effects (with their interaction). This avoids pseudo-replication. Results agree with R lme4."),
    ("How do I analyse counts or proportions?", "🧮 Mixed models & GLMs",
     "**🧮 Mixed models & GLMs → GLM**: Poisson or negative binomial for counts (with the sampled area or volume as "
     "offset), binomial for affected/total, Gamma for skewed positive values. exp(Estimate) gives rate or odds "
     "ratios."),
    ("Can JILFEMA make maximum-likelihood trees?", "🌳 Sequences & phylogeny",
     "Yes, with **IQ-TREE** installed (free from iqtree.org): *🌳 Phylogenetic tree → Method: Maximum likelihood "
     "(IQ-TREE)*. ModelFinder chooses the model; ultrafast bootstrap and SH-aLRT give support. JILFEMA runs IQ-TREE "
     "on your computer and draws the tree."),
    ("Is there an activity log or audit trail?", "📄 Report",
     "**📄 Report → 🧾 Activity log** records data loaded (with a checksum), pages, report items, downloads and "
     "projects, with software versions; it is saved with the project and can be added to the report. It supports "
     "traceability but is not a tamper-proof audit trail."),
    ("How do I find PFAS or homologous series?", "🧬 MS identification",
     "**🔬 Mass defect & homologues**: Kendrick mass defect with CF₂ (PFAS) or CH₂; homologues line up "
     "horizontally."),
    ("How do I compare some columns in a chart and hide others?", "🎨 Chart builder",
     "**🎨 Chart builder**: *🧮 Columns used* at the top limits all charts; chart *Compare columns* has **Hide "
     "temporarily** to take a column out and add another."),
    ("How do I export a chart for a publication?", "🚀 Getting started",
     "Choose the style and format in the sidebar **Plot settings** (e.g. SVG, scale 3), then click the **camera "
     "icon** on the chart. **➕ Add chart to report** collects it for Word/PDF."),
    ("How do I make a report?", "📄 Report",
     "Click **➕ Add chart/table to report** under results, then open **📄 Report**, add text sections and download "
     "Word, PDF, HTML or Excel."),
    ("Do I lose my work when I switch pages?", "🚀 Getting started",
     "No. Loaded files, results and the settings of every page are kept while the browser tab is open; switch "
     "freely between MS, Ecotoxicology and all other pages. Closing the tab clears the session, so download or "
     "report what you need."),
    ("Is JILFEMA secure? Can someone else open my session?", "🚀 Getting started",
     "JILFEMA's server listens only on your own computer (127.0.0.1), never on the network, and every start uses a new "
     "random access key in the address; pages opened without it show *Access denied*. Downloads (only when you start "
     "them) go over HTTPS to approved sites only and are recorded with a checksum in ~/.jilfema/online_log.txt."),
    ("Is there a desktop app without a browser?", "📱 Tablet, Mac and iPad",
     "Yes: the desktop installers (Windows .exe, Mac .dmg) open JILFEMA in its own window from a desktop icon, with "
     "no Python installation. *Open in web browser* is in the window's menu; the browser version stays available."),
    ("Is my data sent to the internet?", "🚀 Getting started",
     "No. JILFEMA runs only on your computer (or tablet). Nothing is uploaded; the internet is needed only for the "
     "first installation and optional downloads (e.g. libraries)."),
    ("Does it work on a Mac or iPad?", "📱 Tablet, Mac and iPad",
     "Mac: double-click `start_mac.command` (right-click → Open the first time). iPad/Android: use the `tablet` "
     "folder in the browser and Add to Home Screen; see **📱 Tablet, Mac and iPad**."),
    ("How do I validate JILFEMA for a publication?", "✔️ Validation and publishing",
     "Follow `docs/JILFEMA_validation_guide.docx`: record the version, run the built-in tests, cross-check your data "
     "once with independent software, keep the exported results, and cite the methods."),
    ("Can I analyse data with missing values?", "🏠 Data",
     "Yes. Leave the cell empty (codes like NA, n.a., - are made empty when the file is loaded). Each analysis uses "
     "the rows that are complete in its columns and says how many it left out. For PCA/PLS you can also fill the gaps "
     "(iterative PCA, nearest neighbours, median), or use **multiple imputation (MICE, as R mice)**, which also tests "
     "whether values are missing at random and pools the results with Rubin's rules. See **🏠 Data → 🧩 Missing and "
     "below-LOQ values**."),
    ("Is there something like the R package mice for missing data?", "🏠 Data",
     "Yes: **🏠 Data → 🧩 Missing and below-LOQ values → Multiple imputation (MICE)**. It shows the missing-data "
     "patterns (as md.pattern) and Little's MCAR test, fills the gaps m times by chained equations with predictive "
     "mean matching (mice's algorithm), and pools means and regression coefficients with Rubin's rules (as "
     "mice::pool), with convergence and observed-vs-imputed plots. All imputed copies can be downloaded (long "
     "format, as mice::complete)."),
    ("How do I handle values below the LOQ (<0.5, n.d.)?", "🏠 Data",
     "They are kept as below-limit values (not missing). Water quality and Ecotoxicology read them directly. For "
     "means and SDs use ROS or Kaplan-Meier (Descriptive statistics, or Data → 🧩 Missing and below-LOQ values); to "
     "use them elsewhere, convert them to new columns (ROS values recommended over LOQ/2)."),
    ("Why is a column not in the list?", "🏠 Data",
     "Most functions list only numeric columns. A column with a comma decimal, units or '<LOQ' text is read as "
     "text: fix it in the file or under **🏠 Data** (Column types shows how each column was read)."),
]

SYNONYMS = {
    "ec50": "dose response ec10 effect concentration", "ec10": "dose response ec50", "lc50": "dose response ec50",
    "loq": "limit quantification lod calibration below",
    "halflife": "dt50 half life kinetics degradation", "dt50": "half life kinetics",
    "metabolite": "transformation product tp pathway", "metabolites": "transformation products tp pathway",
    "tp": "transformation product", "tps": "transformation products", "unknown": "identify peak formula",
    "fragment": "fragments ms/ms peak", "mrm": "transition quantifier qualifier", "qualifier": "ion ratio mrm",
    "nist": "library spectral search", "massbank": "library spectral search", "pfas": "kendrick mass defect cf2",
    "raw": "import convert waters thermo agilent", "doe": "design of experiments", "anova": "hypothesis tests groups",
    "ttest": "t-test compare", "pca": "multivariate principal component", "cyanobacteria": "algae growth oecd 201",
    "algae": "growth oecd 201 cyanobacteria", "plate": "96-well wells microplate", "well": "96-well plate wells",
    "wells": "96-well plate", "microplate": "96-well plate", "randomised": "randomized random layout plate",
    "randomized": "randomised layout plate", "excel": "download xlsx", "axis": "edit chart axes",
    "equation": "r² calibration chart", "r2": "r² equation", "preview": "report before downloading", "noec": "loec dunnett williams", "hc5": "ssd species sensitivity",
    "pnec": "assessment factor risk quotient", "eqs": "wfd compliance", "trend": "mann kendall sen",
    "export": "camera report download", "mac": "macos start_mac", "ipad": "tablet android browser",
    "switch": "pages keep settings", "tree": "phylogenetic tree sequences", "phylogenetic": "tree sequences",
    "phylogeny": "tree sequences", "fasta": "sequences alignment", "sequence": "sequences fasta alignment",
    "sequences": "fasta alignment tree", "16s": "sequences tree identify strain", "dna": "sequences", "genome": "sequences",
    "genomic": "sequences heat map", "otu": "heat map table abundance", "asv": "heat map table abundance",
    "heatmap": "heat map clustering", "dendrogram": "heat map clustering tree", "blast": "identify sequences", "diversity": "alpha beta shannon pcoa permanova",
    "shannon": "diversity alpha", "simpson": "diversity alpha", "chao1": "diversity alpha richness",
    "richness": "diversity alpha", "pcoa": "diversity beta permanova", "permanova": "diversity beta pcoa",
    "bray": "diversity beta", "rarefaction": "diversity curves", "microbiome": "diversity otu asv",
    "community": "diversity", "iqtree": "tree file draw maximum likelihood", "raxml": "tree file draw", "newick": "tree file",
    "mega": "tree file newick", "missing": "empty cells gaps fill", "mice": "multiple imputation missing",
    "imputation": "fill missing mice", "mcar": "missing completely random little", "little": "mcar missing",
    "rubin": "pooled multiple imputation", "project": "save open continue later",
    "save": "project file continue", "autosave": "project restore",
    "template": "templates batch reuse settings", "templates": "reuse settings batch", "batch": "many compounds files", "once": "batch many at once", "several": "batch many",
    "power": "sample size replicates", "replicates": "power sample size mdd", "mdd": "minimum detectable difference",
    "mixed": "mixed model random repeated", "repeated": "mixed model random flask", "glm": "counts proportions poisson",
    "poisson": "glm counts", "binomial": "glm proportions", "counts": "glm poisson", "lme4": "mixed model",
    "likelihood": "iqtree tree", "audit": "activity log", "log": "activity log", "empty": "missing cells",
    "gaps": "missing empty", "impute": "fill missing", "nd": "below limit loq", "censored": "below limit loq ros",
    "ros": "below limit loq", "kaplan": "below limit", "lod": "limit detection loq calibration below", "secure": "security access key", "security": "secure access key hacked",
    "hack": "security access key", "hacked": "security access key", "desktop": "installer own window app",
    "installer": "desktop app install", "window": "desktop app", "lab": "groups anova compare interlaboratory",
    "labs": "groups anova compare interlaboratory", "methods": "paired t-test compare two methods paragraph", "lose": "keep settings switch pages", "structure": "smiles compound candidates", "chat": "help remember questions ai", "ai": "jilfema ai local model chat",
    "llm": "jilfema ai local model", "gpt": "jilfema ai local model", "chatgpt": "jilfema ai local model", "remember": "chat memory questions", "fails": "what can i try",
    "wrong": "what can i try", "problem": "what can i try", "issue": "what can i try", "error": "what can i try",
    "wide": "confidence interval", "curved": "calibration non linear", "crowded": "chart unreadable",
    "outlier": "outliers grubbs dixon", "load": "file", "plot": "chart", "graph": "chart",
}


GUIDE = "📘 Validation guide"


def guide_sections():
    """[(chapter, heading, text)] of the validation guide (docs/JILFEMA_validation_guide.docx)."""
    from jilfema.guide_text import SECTIONS
    return [(c or "Introduction", h or "Introduction", t) for c, h, t in SECTIONS]


def guide_markdown():
    parts, chapter = ["# JILFEMA — validation guide\n"], None
    for c, h, t in guide_sections():
        if c != chapter:
            parts.append(f"## {c}\n")
            chapter = c
        if h != c:
            parts.append(f"### {h}\n")
        parts.append(t + "\n")
    return "\n".join(parts)


def _passages():
    out = [(q, sec, a, "faq") for q, sec, a in FAQ]
    out += [(h, GUIDE, t, "guide") for _, h, t in guide_sections()]
    for sec, text in TOPICS.items():
        block, head = [], sec
        for line in text.strip().splitlines() + [""]:
            if line.startswith("###") or line.startswith("**") and line.rstrip().endswith("**") or not line.strip():
                if block:
                    out.append((head, sec, "\n".join(block), "help"))
                    block = []
                if line.strip():
                    head = line.strip("#* ").strip()
                continue
            block.append(line)
    for name, steps in WORKFLOWS.items():
        out.append((name, "🧭 Step-by-step workflows", "\n".join(f"{i}. {s}" for i, s in enumerate(steps, 1)),
                    "workflow"))
    return out


def _expand(text):
    import re
    words = re.findall(r"[a-z0-9]+", text.lower().replace("half-life", "halflife").replace("t-test", "ttest"))
    return " ".join(words + [SYNONYMS[w] for w in words if w in SYNONYMS])


_INDEX = None


def ask(question, top=4):
    """Best-matching help passages for a question: [(score, title, section, text, kind)]."""
    global _INDEX
    from sklearn.feature_extraction.text import TfidfVectorizer
    if _INDEX is None:
        ps = _passages()
        docs = [_expand(f"{t} {t} {s} {txt}") for t, s, txt, _ in ps]
        vec = TfidfVectorizer(ngram_range=(1, 2), sublinear_tf=True, stop_words="english")
        _INDEX = (ps, vec, vec.fit_transform(docs))
    ps, vec, mat = _INDEX
    q = vec.transform([_expand(question)])
    scores = (mat @ q.T).toarray().ravel()
    for i, p in enumerate(ps):
        if p[3] == "faq":
            scores[i] *= 1.25  # a ready answer is preferred when equally relevant
    order = scores.argsort()[::-1][:top]
    return [(float(scores[i]), *ps[i]) for i in order if scores[i] > 0.05]
