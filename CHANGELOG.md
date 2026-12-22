# Changelog

## 1.0.36 · Feature-processing worker fix

- Detect daemon processes before enabling multiprocessing for feature detection and target extraction.
- Use sequential feature processing in restricted sessions and explain this in the interface. Preserve parallel processing where supported.
- Add real spawned-daemon and regular-process regression coverage using synthetic mzML files, and update Help and tablet source.

## 1.0.35 · MS/MS library evidence

- Correct unweighted entropy selection and validate spectral scoring controls.
- Expose spectrum preparation, matched intensity coverage and source metadata. Show the scored peak lists in mirror plots, with original spectra available.
- Keep alternative reference candidates, unmatched scans and invalid spectra in batch searches. Preserve scan/function identity and hide stale results after input changes.
- Enforce the requested precursor/RT window in feature annotation, reject empty-name identity matches and conflicting InChIKeys or adducts, and retain library references.
- Add regression fixtures, illustrated Help, manuals and tablet source updates. This release adds no commercial libraries or paid packages.

## 1.0.34 · Batch review and recovery

- Filter credentials and online settings from portable widget data, recover the newest valid save and track additional project edits.
- Start with linked peak and calibration panels. Simplify the home page and load one non-target results view at a time.
- Exclude unexpected-RT standards until supported by a recorded decision. Keep unavailable blank, QC, spike and trace checks visible. Preserve injection identity, correct diluted LOQ substitutions and handle mixed mass-per-volume units.
- Separate provisional and screened results, export the review evidence and guard linked report items against stale results.
- Align target and viewer mass boundaries, update automatic survey selection for transformation products and label approximate chromatograms.
- Correct weighted lack of fit, unbalanced precision, missing-data and growth comparisons. Add guards for incomplete mixtures, censored maximum EQS assessments, PLS-DA and feature selection.
- Preserve common text identifiers and single-column CSV input. Add local installation checks, 600 DPI fallback coverage, Help, manuals and regression tests.

## 1.0.33 · Processing fidelity and reproducible review

- Share baseline/fit calculations with primary/thumbnail peak displays, EIC printing and sample PDF plots; label accepted fits and numerical fallback.
- Preserve float64 intensities in new saved batches, validate nested trace inventory and index, and checksum project payloads with runtime-version records.
- Add optional streamed raw-content verification and a processing-record export.
- Carry explicit concentration-unit labels through results and calibration; show human review decisions separately and invalidate decisions on changed result context.
- Supply a constrained Python 3.12 install profile, launcher invalidation and focused Linux/Windows Actions checks.
- Update Help/guides/tablet and record real-data validation limits and the follow-up critique.

## 1.0.32 · Focused MS and ecotox review tables

- Add MS review column presets, custom visibility and compact/expanded heights while retaining full editor data and linked injection selection.
- Replace colour-only status icons with text. Keep duplicate sample filenames visible in presets.
- Expose uncorrected before-blank values and correction status even when every subtraction is unavailable.
- Group ecotox column/source controls and allow compound-focused source review without pooling records or changing other saved choices.
- Update Help/guides/tablet and add real browser demonstration screenshots and focused interface regression checks.

## 1.0.31 · 600 DPI exports and quantification processing quality

- CI follow-up: record completed Linux/Windows focused coverage and launcher/older-Streamlit checks; generate coherent synthetic contaminated-blank traces for the arithmetic fixture. Application runtime and safeguards are unchanged by this follow-up.

- Add visible 600 DPI/custom-resolution controls to normal/compact charts, gallery/merged/batch exports, EIC PNGs, TP pathway PNGs, report chart images and property/fate PNGs.
- Correct physical pixel sizing, PNG/JPEG metadata and fallback CSS-inch conversion; keep WebP EXIF resolution and vector SVG/PDF options.
- Invalidate image/report/ZIP caches when resolution, dimensions or content change. Pass explicit batch report dimensions to avoid older Plotly write_images behaviour.
- Guard excessive raster allocations and stop blank SVG fallbacks; close EIC figures on failed export.
- Propagate low-IS flags to analytes using retained positive references; expose the method-specific threshold. Withhold requested blank-corrected concentrations when planned blanks are missing/unusable, preserving raw before-blank values and audit status.
- Keep repeated injection labels and unavailable rows/columns in result matrices rather than silently taking the first value.
- Review current upstream releases, test current/latest/legacy export paths, update Help/guides/tablet and retain existing dependencies.

## 1.0.30 · Improve existing integration and dose-response workflows

- Respect one-sided MS integration bounds and reject nonfinite boundaries.
- Validate binomial counts and dose-response input shapes/design support before fitting.
- Handle unfinished ECx text and partially unfittable groups without stopping valid results; flag extrapolation/convergence/interval limits.
- Stop displaying negative calculated variance as zero uncertainty.
- Make TP rule-score labels and screening evidence clearer without changing compatibility fields or reaction rules.
- Update Help, guides, tablet copy and targeted reference/UI checks. No new runtime dependency or prediction engine.

## 1.0.29 · Cross-section numerical and TP review

- Correct two-sided correlation power, negative-slope calibration limits, saturated-design PRESS and mixed-model boundary/finite-fit handling.
- Validate uncertainty distributions and nonfinite outputs, including constant/zero-uncertainty models.
- Guard unsupported charged, disconnected, radical and isotope-labelled TP parents; retain evidence meaning and unique formula-hypothesis IDs. Improve consecutive parent–TP kinetics interpretation and near-equal-rate peak times.
- Add paper-linked external tool references and licensing distinctions; no model weights, paid services or new runtime dependencies.
- Strengthen PLS reproducibility tests with independent fold refits and numerical tolerance. Retain the 1.0.28 prediction review and simplified developer credit.
- Update Help, guides, tablet copy and regression tests. Platform verification is recorded in the review document.

## 1.0.28 · Prediction reliability and Mac startup verification

- Simplify About to the developer credit while preserving source notices and report bibliography.
- Add optional endpoint-specific baseline assumption review and independent measured-value benchmarking. Do not score measured overrides as predictions or invent uncertainty intervals.
- Add an external TRIDENT reference and credit option; no copied model, API connector or changed toxicity equations.
- Add Mac-only Actions and first-run launcher/server self-test support.
- Update Help, Word guides, tablet source and targeted regression checks; no new dependencies.

## 1.0.27 · Named projects, plain interface and auditable ECx exclusions

- Apply the approved badge and plain-text labels, preserving saved canonical page names and scientific symbols. Improve responsive layouts and chart actions.
- Add automatic project names, chosen local folders, separate autosaves and live-session project switching; restore separate MS/ecotox input tables. Raw acquisitions remain external.
- Add per-observation ECx exclusions with required reasons, worksheet isolation, reversal, export and project persistence. Raw data are unchanged.
- Keep PCA, censored-group and mixed-bootstrap results available for report/export actions, invalidating them when their inputs change. Retain indexed-spectrum precursor purity.
- Update Help, Windows/tablet branding and regression checks. No new runtime dependencies or paid services.

## 1.0.26 · Ecotox workbook sheets and local file sizes

- Switch experimental dose-response worksheets in one workbook, copy settings to an explicit subset, then edit each sheet independently.
- Validate mapped columns before copying; preserve workbook/sheet identity in curves and results; save/reopen workbook data and per-sheet settings through projects and autosave.
- Configure desktop uploads at 30 GiB and add atomic chunked local CSV exports with a 30 GiB ceiling. Format, memory, project, online-service and small-workbench limits remain separate and documented.
- Update Help, Word guides, tablet source and regression checks. No new dependencies or paid services.

## 1.0.25 · Independent validation and MS uncertainty

- Add nested/grouped PLS component selection and split-conformal PCA monitoring with separate training/calibration/evaluation datasets.
- Add reverse-scale logrank comparisons for independent left-censored groups and Gaussian mixed-model fixed-term parametric-bootstrap tests with failure/precision reporting.
- Retain target calibration-coefficient covariance and add reviewable conditional per-result uncertainty budgets, component exports and project-persistent inputs.
- Add a free local validation workbench without Streamlit, using the same scientific engines, local Plotly assets, CSV preview and review exports. Main app workflows remain available.
- Update Help, source credits, Windows startup options and numerical/API/UI regression tests. No new runtime dependency or paid service.

## 1.0.24 · Property restoration and free statistical tools

- Save/restore the actual property-input tables, clear prior project inputs on replacement and detect property-only autosave edits.
- Add SciPy-backed Dunnett treatment/control comparisons and Brunner–Munzel inference, with assumptions and matching report descriptions.
- Record selected free-package metadata and keep runtime dependencies unchanged; all 1.0.23 workspaces/statistical improvements are included.

## 1.0.23 · Project, evidence and statistical review

- Align weighted calibration diagnostics across general/target workflows and add conditional delta inverse-prediction intervals and endpoint spread review.
- Sort trend/QC inputs internally, offer Hamed–Rao trend correction with explicit remaining assumptions, baseline/MR control limits and EWMA.
- Add mean-difference intervals, effect estimates, certificate-aware bias comparison, TOST, Welch/Games–Howell, Dunn and multiplicity controls.
- Clarify two-way sums of squares, mixed-model small-group warnings, Dixon alpha limits and report-method wording; add robust/geometric summaries and order-statistic quantile intervals.
- Add project-persistent validation/evidence/notes, a content-linked review queue, linked spectrum panel, fresh sample-PDF previews, repeated component curves and reserved-label PLS evaluation.
- Keep new calculation/persistence helpers independent of Streamlit; document interface migration options. Release validation is recorded separately.

## 1.0.22 · Compatibility and validation review

- Replace legacy full-width calls with feature-detected modern width and migrate report/gallery HTML previews to st.iframe, retaining old tablet fallbacks. Declare Jinja2 directly on desktop and tablet.
- Skip non-estimable Mandel tests with an explanation while retaining the valid linear calibration. Add independent DOE coefficient/ANOVA, orthogonality, response-surface and leave-one-out checks.
- Add an optional method-validation worksheet with explicit matrix-effect, recovery, dilution, storage-stability and carry-over definitions; retain invalid rows with reasons.
- Add a batch QA/QC cover sheet with preview, explicit not-evaluated checks, settings/data fingerprint, PDF and stale-result protection.
- Add a pinned, licensed external mzML fixture with independent complete-array checks for eager/indexed readers; this does not validate native Waters data or quantitative method performance.
- Consolidate release history here, clarify Python support, remove unused code/imports and reformat evidence/toolbox/EPI/endpoint modules. Update Help, review documentation and tablet source.

## 1.0.21 · Source evidence, EPI plots and spectrum review

- Add 30 ecotoxicity source entries, direct ChEMBL/Europe PMC/PubMed/NORMAN retrieval and reviewed tabular imports, regional dossier metadata, primary abstracts and bibliography/project persistence. Keep thresholds, predictions and measured endpoints distinct.
- Add 21 MS resource entries, versioned/checksummed NORMAN SusDat download/import, additional SusDat identifier/property mappings and retained MassBank licence/study metadata.
- Link chromatogram points to matching spectra; improve finite-signal handling, mass precision, zero-signal similarity, full/custom range and mirror/display controls without modifying source arrays.
- Replace fish-only EPI charts with organism/context/compound/endpoint and orientation selectors. Add exact-input provenance, cache bypass and saved-result comparisons. Preserve provider-returned predictions.
- Update source-access guidance, help/manuals, screenshots, tests and generated tablet source.


## 1.0.20 · Combined application and MS workflow review

- Add pre-build report review and show built previews before downloads; add Excel evidence worksheet/header preview, mixed decimal-comma imports and interface-reference credits.
- Correct equal-rate parent/TP kinetics and nonnegative decay fitting; validate regression, general calibration, statistical edge cases and short sequence controls.
- Make empty internal-standard lookup arithmetic explicitly numeric with pandas 2/3 and Arrow-backed strings; include new audit checks in the focused Actions suite.
- Tighten method/sample/level mapping validation and numerical calibration stability; report actual fallback models and measured versus added-origin fit points.
- Correct internal-standard, missing calibration, qualifier-reference and sparse-peak review states; exclude rejected standards from RT/ratio references and require available identification evidence.
- Fix rising-tail selection, baseline shading, shared-RT spectrum selection, polarity/function review, suspect formula fallbacks, library bounds/MSP records and invalid spectral points.
- Improve large compressed-file reading, owned-reader cleanup and vendor cache identity; add a small selected-peak diagnostic ZIP.
- Keep Python execution, add R method-reference links, and update help, manuals, audit notes, screenshots and tablet copy.

## 1.0.19 · Editable mass tolerance on the Quan peak

- Default Quan peak to a switchable peak-centered view; retain full-run review, original signal points, source-aligned overlays, six-decimal target mass and sparse-scan support warnings. Zoom does not change measured intensities or integration.

- Add per-compound ppm/Da controls within the Quan peak panel, with equivalent widths and separate processed/requested settings.
- Offer apply-to-method or explicit active-batch re-extraction; disable unavailable raw-source and stored MRM/SIR re-extraction rather than changing cached trace labels. Switching to ppm clears the Da override.
- Validate numeric/string-typed inputs, preserve other compounds and run regression checks for real re-extraction, method-only edits and offline projects. Update help, manuals and tablet copy.

## 1.0.18 · Minimal target methods and checkbox dtype fix

- Add a shared editable source-credit registry, APA-style/numbered bibliography drafts, software attribution inventory, reference-site credit choices and report/project exports. Preserve missing metadata and original references without inventing authors or dates.

- Provide explicit/context-managed indexed-reader cleanup for Windows and correct the old vertical-chart test assumption found by Actions. Add copyright notices to original source entry points and COPYRIGHT.md.

- Add the requested developer credit for Adibia .U. Nathan in source metadata and the app About panel.

- Add opt-in full-run RT fallback to batch quantification, with full-trace extraction, cache invalidation, out-of-window identity-review flags and manual-boundary preservation. Keep the Horizontal/Vertical endpoint chart switch; update its regression checks.

- Normalize internal-standard and blank-subtraction checkbox values for CSV/Excel imports, restored methods, editor inputs and calculations; reject unknown flags and preserve explicit false values.
- Keep Compound and m/z visible as the minimum method inputs; expose optional fields through one column selector while retaining their stored settings. Normalize text-selector dtypes and retain formula-derived masses, RT warnings and adjustable Da/ppm windows.
- Add extraction/integration and real-editor regression tests, a two-column CSV example, updated help/manuals/tablet and a focused manual Linux/Windows Actions suite.

## 1.0.17 · Compact endpoint comparison

- Reuse the existing endpoint view as a compact compound-by-organism comparison with removable/restorable columns, expandable study details and source-result choices.
- Keep endpoint labels, qualifiers, exposure time, missing values and prediction labels; do not silently pool alternatives or invent study counts. Persist reviewed choices with source/structure invalidation.
- Default to horizontal log-axis charts linked to selected results; retain chart colours, vertical layout, filters and all-evidence review.
- Export nonempty compact CSV and multi-sheet Excel with selected and supporting evidence; prevent empty Toolbox evidence CSV downloads. Update help, manuals, screenshots and tablet copy.

## 1.0.16 · Source-linked modes of action and targets

- Add an MoA panel in ecotoxicology and MS properties with 15 structure-linked offline pharmacological summaries, targets, biological context and original references.
- Retrieve optional PubChem mechanism evidence only after exact structure verification; preserve source status and access dates.
- Add referenced manual/CSV/JSON annotations, hypotheses and project persistence; keep structural screening classes separate from confirmed mechanisms and potency endpoints.
- Update help, manuals and tablet copy.

## 1.0.15 · Cyanobacteria and AR/ER endpoint evidence and filters

- Add reference-linked cyanobacteria and androgen/estrogen receptor endpoint records, preserving assay mode, receptor subtype, species, exposure, qualifiers and original units.
- Filter EC10/50% endpoint tables by effect level, measure, compounds, organism/target and source; select plot groups independently.
- Keep receptor and aquatic concentration axes separate, retain EPI classes and map Toolbox endpoint records only after explicit context confirmation.
- Add CSV/JSON templates and project persistence; missing EC10/cyanobacteria/AR/ER predictions are not fabricated. Update help, manuals and tablet copy.

## 1.0.14 · Local Toolbox connector and MS source accounting

- Add a loopback-only OECD Toolbox WebAPI v6 connector using the supplied contract: verified structure matching, selected property calculators, endpoint data and QSAR/domain results.
- Retain bounds, units, metadata, object references, API versions and offline/project evidence; prohibit automatic structure registration and remote/redirected connections.
- Detect changed target data sources, reject duplicate injection filenames and remove inactive injections from peak recalculation.
- Update help, manuals and tablet bundle; include all local 1.0.13 EPI and chart changes.

## 1.0.13 · Local update: direct EPI/ECOSAR evidence and chart controls

- Fetch source EPI Web Suite property and ECOSAR class-specific predictions, keeping inputs, warnings, endpoint durations and provenance.
- Expose BCF/BAF summary cards, distinct Arnot–Gobas alternatives, BIOWIN and optional extended physical/fate models; add Toolbox 4.9 WebAPI setup guidance.
- Add offline EPI JSON/ECOSAR CSV imports, full evidence downloads and project persistence; verify returned compound structures.
- Preserve uploaded compound names when SMILES is provided; add short editable chart labels and palette/shade/custom-colour controls.
- Remove the artificial 1,000 mg/L cap from the separate local baseline model and clarify its limitations.
- Verify the live clarithromycin CAS results against the supplied screenshot; update help, manuals and tablet bundle. No GitHub Actions or push required.

## 1.0.12 · Referenced properties and acquisition-aware target review

- Prefer one online provider for required inputs, fill gaps from another, and optionally collect alternatives.
- Preserve per-property values, units, original references, source types and conditions; review/import/export evidence and save it for offline reuse.
- Add context-specific CompTox, ECHA, EPA EPI/ECOSAR and OECD QSAR reference workflows.
- Separate target extraction polarity channels, report extraction-setting changes and retain all planned injections in a batch-completeness overview.
- Review official Xcalibur, TraceFinder, MassHunter and MZmine workflows; update help, manuals and tablet code.

## 1.0.11 · Online phylogeny and phenotype evidence workflows

- Search NCBI nucleotide/protein records, download selected GenBank/FASTA records with accession references, and use them in local alignment, phylogeny and reference identification.
- Add PubChem BioAssay summaries, detailed reported readouts and protocol retrieval and PubMed phenotype-literature searches in ecotoxicology and genomics; retain original reported activity fields and evidence context.
- Keep sequence provenance and downloaded reference-set citations in project files and identification exports; expose source-reference downloads for active sequences.
- Extend the optional transport to cached UTF-8 text and public browser-worker requests; space NCBI requests within its no-key usage limit.
- Update help, manuals, sidebar descriptions and tablet bundle. Physical iPad execution remains unverified.


## 1.0.10 · Offline compound coverage and optional online discovery

- Bundle 68 additional source-referenced compounds, including 36 antibiotics across 12 classes; preserve the original primary and example lists.
- Add a shared opt-in PubChem finder in MS and ecotoxicology, with name/CAS/CID, formula, neutral-mass and bounded random-example searches.
- Select online results directly for property/toxicity calculations, save them locally for MS/suspect/TP reuse, and filter offline input by chemical class.
- Preserve compound source URLs, access timestamps and references through saved libraries, candidate tables and prediction/property exports; retain calculated-method provenance.
- Prefer imported metadata when resolving local compound names; update help, manuals and tablet bundle.


## 1.0.9 · PMCMRplus-informed ecotoxicology comparisons

- Add one-sided Dunn many-to-control tests with tie correction and Welch unequal-variance comparisons, both Holm adjusted.
- Validate continuous NOEC inputs, disclose the selected control and p-value procedure, and restrict Dunnett MDD to Dunnett results.
- Update method reports, help and reference documentation; add independent analytic regression checks.


## 1.0.8 · Chemical formula and decimal inputs

- Accept Unicode subscript atom counts and whitespace in formula parsing; preserve strict rejection of unsupported isotope/charge notation.
- Accept decimal commas in method numeric fields and report invalid explicit values instead of silently falling back.
- Calculate exact ion mass from a blank m/z and formula/adduct; retain explicit masses and add advisory formula-mass and missing-RT checks.
- Remove the misleading empty-compound prompt after an input validation error; update help, manuals and tablet bundle.

## 1.0.7 · Windows installation paths

- Move Windows source-ZIP dependencies to a short per-user runtime path outside the extraction folder to avoid WinError 206 from nested ZIP names.
- Key environments by Python/requirements, retain explicit install-success markers, retry partial installs and support an absolute custom runtime path.
- Print the actual interpreter path for diagnostics and update repair instructions. Add portable bootstrap regression checks and a native Windows CI job.

## 1.0.6 · Vendor-informed review and screening evidence

- Distinguish detected peaks with unavailable S/N as review required in screening, rather than not found; withhold identification until the detection criterion is supported. Update in-house library regression to require explicit standard verification.

- Add linked target-review exception filters and counts; retain TargetLynx integration/IS metadata and safely parse commas in tab-separated names.
- Add survey function/polarity selection to NT detection, gap filling and TP screening; open aligned features at their corresponding raw RT.
- Require explicit reference-standard verification for level 1 and formula verification for level 4; preserve candidate provenance and measured/predicted RT distinctions.
- Link predicted TP lists to suspect annotation; label TP hits as unconfirmed and avoid fabricated infinite S/N. Invalidate stale annotation/TP search results.
- Add official vendor workflow review, updated help/Word guides, tablet bundle and regression coverage. Real vendor-method numerical equivalence remains unvalidated.

## 1.0.5 · Peak detection and quantitation review fixes

- Retain ppm extraction and add optional Da half-widths with active Da/ppm/bounds preview. Blank Da keeps existing ppm methods; explicit Da overrides and mirrors its quantifier ppm equivalent. Mass-window changes invalidate extraction.

- Add per-injection peak-detection diagnostics and more area/response display precision. Fix stale RT integration caches and invalidate extraction when acquisition selectors or confirming ions change.
- Protect weak-ion extraction sums from cancellation; keep extracted intensities in float64. Remove the fixed-intensity S/N fallback and flag unavailable noise estimates for review. Correct the qualifier fallback RT window.

- Use explicit numeric responses and reference means for internal-standard stability; missing or invalid references produce unavailable percentages. Cover empty string-typed tables and pandas 2/3 compatibility.

- Fix `KeyError: Nominal` when calibration review has no standards with nominal levels, including empty internal-standard subsets. Preserve columns in empty exclusion filters and show an explanation instead of crashing.
- Fix equal slider bounds in calibration summary for five or fewer analytes; handle empty batches and clamp curve counts when the batch changes.
- Apply the same fix to the model/weighting comparison; add regression tests for missing levels, empty subsets and excluded standards.

## 1.0.4 · Linked sample lists and large-data reliability

- Resolve exported CSV/TXT/TSV/XLSX sample lists against local data, preview missing/ambiguous paths, browse listed runs and transfer metadata to target and non-target workflows.
- Raise desktop upload limit to 10 GB per file; stage uploads in bounded chunks, avoid duplicate reads and explicitly retry failures. Browser upload buffering still requires adequate memory.
- Index compressed mzML/mzXML automatically; isolate decompression caches by source identity and invalidate indexes at nanosecond timestamp precision.
- Preserve exact floating-point table values and nanosecond timestamps in project format 2, while retaining format 1 read support.
- Update in-app help, both Word guides, tablet bundle and synthetic workflow screenshots. Regression and browser checks use small synthetic files; physical 10 GB uploads and Windows vendor readers remain unverified.

## 1.0.3 · Scientific reliability and inspector refactor
- Separated fragment-inspection calculations from the Streamlit UI; shared acquisition-role controls across
  fragment tools, scoped survey/polarity evidence, and used complete local ion traces.
- Preserved coincident scan identity and MS/MS precursor metadata; empty selected spectra remain empty.
- Bounded overview payloads to 4,000 extrema-preserving points while retaining full local calculation data.
- Refused non-monotonic point-to-point and ambiguous quadratic calibration, stabilised quadratic inversion,
  and stopped estimating zero LOD/LOQ from a lone unreplicated standard.
- Rejected duplicate growth times, non-finite readings and missing/invalid untreated controls; kept the
  16-fold biomass threshold and flagged non-standard durations for protocol review.
- Updated help, Word guides, tablet source and scientific regression coverage.


## 1.0.2 · Interactive MS review
- Added offline desktop double-click chromatograms, selected-RT and apex-average fragment modes, co-elution and
  neutral-loss evidence, and feature-to-inspector handoff for suspect/non-target workflows.
- Added four-panel and peak-plus-calibration target review presets with compact panel controls.
- Previewed instrument sequence imports; rejected ambiguous stems/roles/dilutions; supported cross-platform paths
  and explicit retention-time units for compound-list imports.
- Confirmed 14-function handling and excluded precursor-unknown direct Waters MS/MS from precursor evidence.
- Updated in-app help, Word guides, offline assistant text, desktop packaging and tablet fallback.


## Workflow and analysis reliability update
- Added chemistry home shortcuts and cyanobacteria OECD 201 guidance, requiring an untreated control and
  clarifying control-check scope. Updated both Word guides and the searchable validation guide.
- Grouped workflow navigation preserves existing page names, help links and project settings.
- Combined clustering and heatmap view; only the selected multivariate analysis runs.
- Fixed textual False calibration flags and refused missing/unusable blank correction.
- PLS now uses fold-local preprocessing, original complete rows, optional grouped validation, training-fold
  component limits, and downloadable held-out predictions. Log transforms require positive values.
- Excel worksheets can be changed after upload. In-app help and README updated together.


## Waters TOF MS/MS functions read directly
- Waters .raw runs with **TOF MSMS functions** (targeted MS/MS / ToF-MS/MS of fixed precursors, e.g. Xevo G3
  methods without a survey function) open without msconvert: every function becomes MS/MS scans with its set mass
  and collision energy from _extern.inf, after the same check against the stored TIC (a function that does not
  match is still refused). Data-dependent MS/MS functions without a fixed set mass open with the precursor marked
  as not stored. Quadrupole MRM, SIR and daughter scans still need msconvert.

## Any compound online, and the wastewater-metabolite paper (Meyer, Stravs & Hollender 2024)
- **🌐 Complete from the internet** (property table, fate & toxicity): for any compound, CAS, use class, measured
  pKa / log Kow / solubility (PubChem) and quantifier / qualifier ions (MassBank spectra); imported lists' CAS and
  use columns (NORMAN SusDat) used offline.
- **Metabolite suspect list** for many parents at once (phase I, II, I + II) → compound list for suspect screening.
- **RT from log D** at the eluent pH (2.7 ESI+, 4.8 ESI−) as a retention-time model, with the 95 % window.
- **Internal standards by relative recovery** from spiked / unspiked samples, applied in one click.
- **💊 Wastewater-based epidemiology** (Water quality): loads, loads per 1000 inhabitants, consumption from parents
  and metabolites, measured vs expected metabolite / parent ratios.
- MassQL presets for phase II metabolites: glucuronate and sulfate fragments (negative), glutathione conjugates.

## Chart gallery, compound property table, fate & toxicity prediction, printable pathway sizes
- **🔮 Fate & toxicity prediction (EPI Suite-style)** in Ecotoxicology: log Kow, solubility, log D, Koc, BCF, acute
  fish / Daphnia / algae toxicity (narcosis QSARs), biodegradation alerts, GHS class, PBT screening, screening PNEC;
  measured values replace estimates; charts, column choice, structures, CSV / Excel / Word / PDF / PNG. Names not
  in the compound lists can be looked up on PubChem (opt-in) here and in the property table.
- **📋 Compound property table** (MS identification): from a list of names (typos, abbreviations, CAS, SMILES
  recognised): ESI, use, CAS, formula, MW, monoisotopic mass, [M+H]⁺/[M−H]⁻, solubility (ESOL), pKa (group
  estimates, editable), speciation and log D at any pH, log Kow (Crippen), quantifier / qualifier ions (library,
  literature transitions for the primary compounds, or predicted), optional 2D structures and more columns;
  choose / order columns; preview; CSV, Excel, Word, PDF, PNG. Optional PubChem (CAS) and CompTox values.
- **👁️ Previews** of every chart at its download size in the gallery (and of the merged figure).
- **🖼️ Chart gallery** (sidebar): every chart of the session in one place; each opens full-window in its own
  browser tab (interactive, offline), downloads at its own format and size (PNG, SVG, PDF, JPEG, interactive
  HTML; cm and dpi), all at once as a ZIP, and charts merge into one figure (A, B, C …) with its own size.
- **Pathway chart size:** natural, A5–A3 or Letter (portrait / landscape) or any size in mm, structure size,
  long generations wrapped into columns (automatic choice for the largest structures on the sheet), zoom; the
  SVG downloads at the chosen size.

## Transformation products: any parent compound
- **Primary compounds (built in, offline):** 26 pharmaceuticals, hormones, macrolides and permethrin with checked
  structures (formula and InChIKey equal to the published ones); available in every MS tool. Each gets the
  pathway diagram; TPs that are themselves in the list are named (temazepam → oxazepam).
- Pathway diagrams and structure drawings are shown as images, so they appear with every Streamlit version (some
  versions removed the inline drawing, leaving an empty box).
- The parent's name is searched in **every compound list at once** (built-in, *My compounds*, imported lists).
- Not found → **🌐 Find it on PubChem** (opt-in online look-ups; only the name is sent) and **💾 Keep** it.
- **➕ Add compounds to your lists** on the page: type names and SMILES, or import a whole list (CSV / Excel);
  SMILES typed for a parent can be kept too.

## Blank subtraction, "calibrate with" choice, a calibration panel for every section, simpler layouts
- **Quantitation batch — ➖ blank subtraction:** on/off for the batch, QCs too, which compounds (also a tick per
  compound in the Data review) and a *Subtract blank* column per injection; *Before blank* / *Blank subtracted*
  columns and the flag *≤ blank*. Saved with the batch.
- **Calibrate with** per compound (Data review): ratio to an internal standard or the reference standard only.
- **Calibration panel** (standards, blanks, QCs and samples in one table; reference standard only or IS ratio;
  model, weighting, origin, standards in or out; blank subtracted from the calculated amount or from the signal,
  for all rows or row by row; result × dilution added to the data): Calibration & validation (*🧪 Standards →
  samples*), Ecotoxicology (*📏 Calibration*, algae/cyanobacteria growth, 96-well plate), Water quality
  (*📏 Calibration*).
- **Simpler layouts:** Ecotoxicology, Water quality and Sequences show what each function does and its steps under
  the function picker, as in the MS pages.

## Quantitation: sample lists, screening, sample reports, integration audit, spectrum window, RT update
- **Instrument sample lists**: MassLynx (text/CSV export), Xcalibur / TraceFinder sequences, MassHunter worklists
  fill type, level, name and dilution by file name.
- **Vendor results**: TargetLynx Complete Summary and MassHunter Quant exports read for the comparison.
- **Spectrum window**: MS1 at the apex (ions marked), MS/MS of the precursor and the best library match.
- **🔎 Screening**: detected / RT / mass / confirming ions / M+1 isotope per compound and injection; identified and
  confirmed by chosen criteria; samples × compounds matrix.
- **🧾 Sample reports (PDF)** with results and chromatograms.
- **Manual-integration audit** (time, boundaries, reason) and the **activity log** — each can be switched off.
- **📌 Use this RT as the expected RT**; RT changes within 0.5 min need no re-reading.

## Data review: internal standards and calibration levels
- Role (target / internal standard) and the internal standard used chosen per compound in the Data review (one
  button for all targets); quan-peak window switches between the analyte and its internal standard.
- *Levels in the curve*: choose the calibration levels (e.g. 7 of 11, down to 1); one level = single-point
  calibration through the origin, two = straight line; quadratic falls back to linear with < 3 levels.

## Quantitation data review (vendor-style), confirming ions, QA/QC; method comparison
- **📋 Data review** view: compound list, sample results (status, Excluded, %CV, %Diff, S/N, Confirm), and detail
  windows (quan peak, internal standard, confirming ions, ion overlay, calibration curve) that can be moved,
  resized, shown alone, minimised to a dock (small live view) or closed; layout presets; IS window and overlays
  toggled.
- **Integration**: auto or manual per peak (drag a box or type start/end), copy to all injections, auto-integrate
  a compound or everything again.
- **Confirming ions**: up to 5 per compound (*More qualifier m/z*), each with its own ratio check; *Confirm* ✓/✗.
- **✅ QA/QC, limits & groups**: calibration, blanks, carry-over, QCs, duplicates, IS and spike recovery; limit
  exceedances; group totals (ΣPFAS …); re-injection list with dilutions. **📊 Comparative view** of one compound
  across injections.
- **⚖️ Method comparison** (Calibration & validation): Passing–Bablok, Deming, OLS, Bland–Altman, TOST equivalence.
- **Workflow**: step bar, focused display after processing, sample type / level / ISTD editable in the review
  table (calibration redone at once), method templates (compound list + settings), mass-list import with column
  mapping, choice among the detected peaks in the window.
- **Calibration**: average response factor (RF RSD), point to point, 1/y² weighting, origin included as a point;
  model / weighting (none, 1/x, 1/x², 1/y, 1/y²) / origin chosen in the calibration window, with a comparison
  of all weightings (R², Σ|%RE|, worst standard).
- **Folders of raw data**: the batch and non-target folder sources and *Import → Open every file in a folder*
  take Waters .raw folders (read directly), Thermo .raw and Agilent .d (converted once) as well as mzML — a whole
  Xevo G3 run of 200 injections without loading files one by one.
- **Big batches**: 200 injections verified (35 s, 450 MB); gallery and comparative view page through hundreds.

## MS: Bioconductor list (notame, SpectraQL, metabCombiner, POMA/structToolbox, ChemmineR, SIMAT, Spectra, MsBackendMassbank)
- **notame**: robust RSD*, D-ratio*, QC detection as quality metrics and filter; cubic smoothing spline drift
  curve; drift plot per feature; Cohen's d in the volcano table.
- **🔍 Fragment & neutral-loss search** in the MassQL language (fragments, neutral losses, precursors, MS1 isotope
  patterns), with examples (PFAS, glucuronides, sulfates, phosphocholines, chlorine).
- **Combine two feature tables** (metabCombiner): anchors, LOWESS RT mapping, scored one-to-one matching.
- **PQN** normalisation, **glog**, PCA **sample outliers** (T², Q), **feature selection** by elastic net or random
  forest with cross-validated accuracy.
- **🧬 Structure similarity & clustering** (Tanimoto, Butina) and **📏 GC-MS retention index & SIM ions**.
- **Consensus MS/MS spectra** for the in-house library; **MassBank record** import (.txt, folder, .zip).

## MS: wavelet peak picking and missing-value imputation (Bioconductor methods)
- **Wavelet peak picking** (continuous wavelet transform with ridge lines, MassSpecWavelet / centWave) as an option
  in non-target feature detection: fewer false peaks in noisy traces.
- **Missing values in the statistics**: half minimum, kNN (impute.knn), random forest (missForest), QRILC
  (imputeLCMD) and a mixed method (below detection → half minimum, random → random forest; after MAI), used in PCA,
  volcano and PLS-DA / OPLS-DA; compared on simulated data.

## MS: methods from Bioconductor packages (re-implemented from their papers)
- **QC-based signal-drift and batch correction** (QC-RLSC, as statTarget / pmp) with QC RSD before/after; sample
  table gains *Order* and *Batch*.
- **Moderated t-test** (limma empirical Bayes) for the volcano plot.
- **PLS-DA / OPLS-DA** with R²X, R²Y, Q², VIP and permutation test (as ropls).
- **Precursor purity** of the MS/MS scan in the annotation table (as msPurity).
- **🪄 Settings estimated from the data** (mass deviation, peak width; as AutoTuner / IPO).
- **Run quality metrics** with outliers flagged per sample type (as MsQuality).

## MS: ion identity, molecular networking, comparison with other software
- **🔗 Ion identity** (non-target): adducts, water/ammonia losses, dimers, doubly charged ions and isotopes of the
  same compound grouped by peak-shape and area correlation and m/z rules; neutral mass per group (after MZmine
  IIMN).
- **🕸️ Molecular network** (non-target): GNPS-style feature-based network from the MS/MS spectra (modified cosine,
  top-k, cluster-size limit), drawn with the clusters; edges/nodes CSV for Cytoscape; annotations shown on nodes.
- **⚖️ Compare with other software:** MZmine, MS-DIAL and XCMS feature tables (one-to-one matching, area
  agreement per sample) and vendor quantitation reports (per-compound agreement).
- Methods paragraph and references (Schmid 2021, Nothias 2020, Wang 2016); help, FAQ, validation guide.

## MS: mass accuracy, peak quality, retention-time prediction, online look-ups; maps, limit lists, updates
- **Mass accuracy of chromatographic peaks:** the measured m/z of every peak is the intensity-weighted mean over
  all its scans; error (ppm), scan-to-scan spread and front/back trend per peak; flag when the error exceeds half
  the tolerance; reports per compound and injection, charts against m/z, RT, intensity and injection; drift model
  (OLS). Saved batches keep the m/z traces.
- **m/z recalibration** from reference compounds (constant, m/z, m/z + RT; outliers dropped; leave-one-out error),
  per injection in the quantitation batch and for the whole feature table in non-target screening (undo possible).
- **Peak quality:** FWHM, width at 5 %, USP tailing, asymmetry at 10 %, plate number, resolution to the
  neighbouring peak and purity (quantifier–qualifier correlation), with system-suitability limits.
- **Retention-time prediction** (new tool): QSRR models (logP, ridge on RDKit descriptors, random forest) trained
  on your standards, cross-validated, applicability-domain check, saved as JSON; SMILES filled from the compound
  databases or PubChem; projection of retention times between systems (LOWESS). Predicted RTs score candidates
  in the Peak explorer and in non-target annotation (supporting evidence; never level 1).
- **Online look-ups** (off by default): PubChem (formula, mass, name), US EPA CompTox (API key), MassBank records;
  only formulas, masses or names are sent; HTTPS to approved sites only; logged; cached.
- **Simpler MS layout:** tools grouped in three steps with a one-line description; instrument presets for
  non-target screening. The simulated non-target study now contains six known compounds with a small mass error.
- **Map backgrounds** for the spatial page: street (OpenStreetMap, CARTO), satellite (Esri World Imagery) and
  terrain (OpenTopoMap), off until switched on.
- **Limit-value lists:** save an edited EQS list, import a CSV (µg/L, ng/L or mg/L converted), or fetch a current
  CSV from an approved address; choose which list a compliance check uses.
- **Updates:** check for a new release (off by default) and, for the zip version, download, verify the SHA-256
  checksum, back up and install it; undo restores the backup.
- New tests: `test_science.py` (19 tests).

## Starting on Windows: damaged packages and Smart App Control
- Fix: start_windows_webassembly.bat found no browser engine (stlite is not stored in the repository); it now
  downloads it once on the first start (checksum checked), and the zip includes it.
- The launcher says what it is doing while it checks the packages (it looked frozen) and checks them in one pass.
- The launcher checks that numpy, SciPy, pandas, statsmodels, scikit-learn, Plotly and Streamlit import before
  starting; a damaged or mismatched install is reinstalled cleanly by itself (tested on a deliberately broken
  statsmodels). If that is not enough, it says what to do (delete .venv, antivirus, Python 3.11–3.13, short path).
- Windows Smart App Control blocks are recognised and explained; new **start_windows_webassembly.bat** starts
  JILFEMA inside the browser (WebAssembly), which Smart App Control does not block.
- requirements: statsmodels ≥ 0.14.2 (built for NumPy 2).

## Quantitation: MRM/SIR, peak models, saved batches, in-house library, EIC printing
- **MRM / SIR** compounds in the quantitation batch: Q1, Q3 and a qualifier Q3 use the stored triple-quad
  transitions (SIR/SIM with Q1 only); simulated MRM example batch.
- **Peak integration:** baseline (linear, horizontal, none), area from the points or a fitted Gaussian or tailing
  (EMG) peak, peak choice (largest or closest to the expected RT), flag for several peaks in the window.
- **Saved batches:** a processed batch is stored in the project file (0.7 MB for 160 files) and reopens instantly
  without the raw files.
- **📚 In-house library** from your standards: retention time and MS/MS spectrum (DDA/PRM, or MSᴱ high energy
  cleaned by co-elution) installed as a library and a compound list with RT → level 1 annotation. Compound lists
  now keep a retention-time column.
- **🖨️ Print EICs** from the quantitation batch and the chromatogram workspace: several at once, one per page, a
  grid or overlays, as PDF (A4) or PNG images.
- Fix: in files with several MS1 functions (MSᴱ), the quantitation batch now uses the main survey function instead of
  mixing low- and high-energy scans.
- New tests: `test_inhouse.py`, `test_eicprint.py`, more in `test_quant.py`.

## Fix: large mzML files ("Error -3 while decompressing data")
- Large files (over 300 MB) are read on demand through one open file handle. When Streamlit started a new
  rerun while the previous one was still reading (e.g. after a quick click), both read from the same handle at
  once and got mixed-up bytes; with compressed mzML this shows as *Error -3 while decompressing data*. Reads are now
  serialised per file, a failed read is retried once with a fresh handle, and a really damaged scan gives a clear
  message (convert or copy the file again) instead of a traceback.
- The peak explorer's chromatogram of an ion now uses the peaks stored in the index instead of reading every
  spectrum from disk (much faster on large files).
- New `tests/test_large_files.py` (on-demand spectra equal loaded ones, four threads reading at once, traces from
  the index, damaged file).

## MS: chromatogram workspace, quantitation batches, internal standards, annotation, functions
- **🖥️ Chromatogram workspace:**
  - hovering shows retention time, intensity and m/z;
  - clicking opens the spectrum and its fragments next to the chromatogram;
  - 2D map (RT × m/z), overlay of files, and any acquisition function.
- **📊 Quantitation batch:**
  - hundreds of mzML/mzXML files from a folder, each read once for all compounds (in parallel);
  - sample list (Standard / QC / Blank / Sample, level, dilution) and compound list (formula or m/z, RT, qualifier,
    internal standard, MS level / function / precursor), both loadable from Excel;
  - weighted linear or quadratic calibration; manual integration; flags;
  - views to switch between: a multi-window workspace (sample list, analyte peak, internal-standard peak,
    calibration curve, details), compound view, sample view, results matrix, calibration summary, peak review;
  - Excel export.
- **⚖️ Internal standards:**
  - choose them per injection (sample list) or per injection and compound (override table, CSV/Excel);
  - a calibration for every internal standard in use;
  - stability over the batch;
  - side-by-side comparison of the results with each internal standard and without one.
- **Non-target screening:**
  - hundreds of files from a folder, processed in parallel;
  - **🏷️ Annotation & scores** against compound databases, suspect lists and spectral libraries, with mass, isotope,
    RT, library and in-silico scores, a combined score and Schymanski levels.
- **Acquisition functions:**
  - Thermo scan filters, Agilent All Ions collision energies and polarity switching become separate functions;
  - the function list shows polarity, m/z range, scan time, collision energy and scan filter;
  - files with several MS1 functions use the main survey function for detection.
- Methods paragraph describes quantitation batches and annotation; new tests in `test_quant.py` and
  `test_features.py`.

## References
- The methods paragraph (*📄 Report → ✍️ Write the methods paragraph*) now also describes and cites measurement
  uncertainty (GUM, Eurachem, Nordtest), proficiency tests (ISO 13528), precision experiments (ISO 5725-2),
  survival and GUTS, non-target screening (XCMS/centWave, Benjamini-Hochberg), spatial statistics (Moran, Anselin,
  Getis-Ord, Shepard) and the statistics on charts (Welch ANOVA, Games-Howell, Kruskal-Wallis, Dunn, Holm,
  ggstatsplot) — only for the analyses used.
- New help section **📚 References & databases** with every reference, standard, database and validation data
  set; it is also in the user manual and the assistant's knowledge.

## Explain, setup from a request, non-target screening, uncertainty, PT, survival, instruments, maps, R-style plots, languages
- **JILFEMA AI:** engine installed as a pre-built package only; processor share setting; memory freed after a chosen
  idle time. **🧠 Explain this result** under charts, tables and report items (local model, or built-in rules),
  *Summarise the whole report*. **🪄 I can set this up:** a request in the chat (e.g. *EC50 of Growth vs
  Concentration*) becomes a page with settings filled in, after you click Apply.
- **🧪 Non-target screening (many samples)** in *MS identification*: centWave-like feature detection,
  retention-time correction, alignment, gap filling, blank / QC RSD / frequency filters, isotope and adduct
  annotation, PCA, volcano with BH correction, EIC overlay, suspect matching. Simulated study: all 40 compounds
  found, areas 95–97 %.
- **🎯 Measurement uncertainty** (Nordtest; GUM budget with Welch-Satterthwaite and Monte Carlo; Eurachem A1
  reproduced) and **🏅 Proficiency tests & interlaboratory** (ISO 13528 Algorithm A and z, z′, ζ, Eₙ; ISO 5725-2 r,
  R, Mandel h/k, Cochran with the tabulated critical values) in *Calibration & validation*.
- **⏳ Survival over time** in *Ecotoxicology*: Kaplan-Meier with log-rank (equal to SciPy), LT50, LC50 at every
  time, GUTS-RED SD and IT with LC50 for any duration.
- **🔌 Instrument files** on the Data page: plate-reader exports (Tecan, BMG, BioTek, SoftMax; blocks, well lists,
  kinetics) sent to the 96-well plate test; ICP-MS / GC-MS / LC-MS reports with joined multi-row headers and a
  choice for '<LOD' values.
- **🗺️ Spatial analysis:** offline site maps (optional OpenStreetMap background), Gi* hot spots with FDR, global and
  local Moran's I, Moran scatter plot, IDW with cross-validation, GeoJSON outlines. Equal to PySAL esda/libpysal.
- **🎨 R-style chart options:** show-as switch (box, violin, raincloud, ridgeline, ECDF …), ggpubr p-value brackets,
  ggstatsplot-style group and correlation plots (Welch ANOVA + Games-Howell, Kruskal-Wallis + Dunn), ggrepel
  labels, annotated heat maps, networks, Sankey, 14 ggplot2/ggpubr/cowplot/hrbrthemes/ggthemes styles, viridis /
  Brewer / ggsci / Okabe-Ito palettes, base-R cex/pch/lwd/lty/alpha, facet_wrap with free scales, panel composer
  (A, B, C), export at a fixed size in cm and dpi. Statistics equal pingouin, statsmodels, scikit-posthocs and R.
- **🌐 Languages:** 18 languages and an Abua template; AI answers in the chosen language; translation files that
  native speakers can complete (*❓ Help → 🌐 Translations*). Hausa, Yorùbá and Igbo are drafts for review.
- **Tests on GitHub** (Linux, Windows, macOS) on every push. New tests: `test_explain.py`, `test_setup.py`,
  `test_features.py`, `test_uncertainty.py`, `test_pt.py`, `test_survival.py`, `test_instruments.py`,
  `test_spatial.py`, `test_plotkit.py`, `test_i18n.py`.
- Fixes found by the all-pages stress test: chart builder with the same column as value and group; spatial page
  with constant values; proficiency-test tab without numeric columns.

## JILFEMA AI (local language model)
- *❓ Help → 💬 Chat → 🧠 JILFEMA AI*: answers written by a local model (llama.cpp) from JILFEMA's help and a
  summary of the loaded data. Nothing leaves the computer.
- Model choice:
  - Qwen2.5 1.5B (default);
  - Phi-3 mini;
  - Qwen2.5 7B;
  - Qwen2.5 0.5B.
- Models are downloaded once from Hugging Face (added to the approved sites), with size and SHA-256 checked
  against the published file list; they can be deleted.
- The desktop builds include the engine (pre-built llama-cpp-python; optional build step); the self-test reports
  it. The browser version can install it from the app. Not available on tablets.
- The offline assistant stays the fallback, and its answer is shown as the source under each AI answer.
- The **validation guide is part of the help**:
  - *📚 Browse → 📘 Validation guide (full text)* shows it;
  - the offline assistant, the quick search and JILFEMA AI answer from it as well as from the user manual;
  - Help downloads the user manual and the guide as Word files (also on tablets).
- `docs/JILFEMA_user_manual.docx` added; the guide's source (`docs/source/make_guide.js`) and its converter
  (`tools/guide_to_text.py`) are now in the repository.
- Prompts are kept within the model's context; the data summary gives ranges, not individual values.
- Checks: `tests/test_ai.py` (prompt contents, checksum refusal, HTTPS-only hosts, streaming, context fitting).
  The real engine was run here with a tiny test model. Answer quality with the real models still has to be
  checked on a computer.

## Projects, methods text, templates, power, mixed models and GLMs, ML trees
- **Projects:** a `.jilfema` file holds the data, page settings, report and activity log. Opening one checks the
  file and the data checksum. On a computer the session is autosaved and can be restored.
- **Activity log:** data checksums, pages, report items, downloads and software versions; can be added to the
  report.
- **Methods paragraph and references**, written from the analyses in the report and their settings.
- **🧰 Templates & batch:**
  - reusable page settings;
  - batch dose-response, with the same fits as the Dose-response page;
  - batch calibration with LOD/LOQ and sample CIs.
- **📐 Power & sample size:**
  - t-tests, ANOVA, proportions and correlations (equal to G*Power);
  - Dunnett MDD for NOEC designs;
  - EC50 precision of a planned design by simulation.
- **🧮 Mixed models & GLMs:**
  - mixed models: random intercept/slope, ICC, likelihood-ratio test;
  - GLMs: Poisson, negative binomial with estimated dispersion, binomial with trials, Gamma, offsets.
  - Results equal R (glm example, MASS budworm, lme4 on dietox).
- **Maximum-likelihood trees** with IQ-TREE when installed (ModelFinder, UFBoot, SH-aLRT).
- Four new example datasets.
- New tests: `test_project.py`, `test_batch.py`, `test_power.py`, `test_models.py`, plus additions to
  `test_seq.py`.

## Multiple imputation (MICE), like R mice
- New tab **Multiple imputation (MICE)** under *🏠 Data → 🧩 Missing and below-LOQ values*:
  - missing-data patterns and Little's MCAR test;
  - imputation by chained equations with predictive mean matching (mice's algorithm, in numpy; about 170 times
    faster than statsmodels' MICEData, with the same results in simulations);
  - convergence traces and observed-vs-imputed plots;
  - pooled means and regression with Rubin's rules;
  - download of the imputed copies in long format.
- The existing tabs and the default (complete rows per analysis) are unchanged.
- Checks (`tests/test_missing.py`):
  - Little's test equals R naniar and the patterns equal mice's `md.pattern` on R's airquality data;
  - Rubin's rules checked against hand calculation;
  - multiple imputation removes the bias of complete-row means when values are missing at random.

## Help: chat assistant
- **❓ Help** has a drop-down: 💬 Chat & suggestions, 📚 Browse the help & demo charts, 🔎 Quick search,
  ❔ Questions & what to try. Everything that was there is kept.
- Offline chat assistant (`jilfema/assistant.py`):
  - help answers with *Go to* buttons and follow-up suggestions;
  - short follow-ups ("how do I export it?");
  - workflows step by step (*next*);
  - suggestions from the loaded data's columns;
  - chart advisor, which opens the chosen chart in the Chart builder;
  - test chooser, which checks normality and equal variances of your groups;
  - troubleshooting answers ("What can I try if…", 14 new entries);
  - memory of questions on this computer (can be switched off and cleared);
  - for unanswered questions, a question to copy and ask online, describing the columns but not the values.
- Checks: `tests/test_help.py`.

## Sequences & phylogeny
- New page **🌳 Sequences & phylogeny** (Biopython), with six functions:
  - loading and checking sequences (FASTA, GenBank, EMBL, Clustal, PHYLIP, pasted);
  - alignment (centre-star, or MAFFT/MUSCLE/Clustal Omega when installed);
  - identity and distance heat maps (p, JC69, K2P; protein p and Poisson);
  - neighbour-joining and UPGMA trees with bootstrap, midpoint/outgroup rooting and Newick export;
  - identification against a reference set (k-mer prefilter, then alignment);
  - clustered heat maps of any data table (log, relative, z-score, CLR; dendrograms).
- Two more functions, using open-source packages:
  - **🌲 Draw a tree file**: IQ-TREE/RAxML/MEGA/MrBayes trees (Newick, Nexus, phyloXML) read with Bio.Phylo;
    support values, re-rooting, tips coloured by a data-table column.
  - **🧮 Diversity**: alpha diversity with group tests, rarefaction curves, Bray-Curtis/Jaccard/Aitchison, PCoA,
    PERMANOVA and PERMDISP. Results equal scikit-bio.
- Example dataset *Microbial community (ASV counts, 3 habitats)*.
- Help: topic, demos, FAQ and a workflow for 16S/18S trees.
- Biopython added to the requirements, the desktop build and the tablet version.
- Checks: `tests/test_seq.py`.

## Missing values and values below the limit
- Loading a file: no-measurement codes (`NA`, `n.a.`, `-`, `missing`, `not measured` …) become empty cells and
  decimal commas become numbers. Below-limit entries (`<0.5`, `n.d.`, `<LOQ`) are kept as below-limit values.
  Nothing changes for files without such entries.
- Data page: **🧩 Missing and below-LOQ values**, shown only when needed, with four tabs:
  - overview and map of gaps;
  - ROS (several detection limits, estimates capped at their limit) and Kaplan-Meier statistics, with a probability
    plot;
  - conversion to new columns (ROS values, LOQ/2, LOQ, 0, empty);
  - filling in empty cells (iterative PCA, nearest neighbours, median) into new columns.
- "ℹ️ … rows used; … left out" notes added where rows are left out: calibration, regression, kinetics, QC, tests,
  DoE and dose-response. The calculations themselves are unchanged.
- Multivariate: if the chosen variables have gaps, the samples are left out as before (default) or filled in;
  filled samples are marked in the scores plot.
- Descriptive statistics: ROS/Kaplan-Meier table for columns with below-limit values, shown only when present.
- Checks: `tests/test_missing.py`.
  - Without censoring, ROS and Kaplan-Meier equal the plain mean.
  - The ROS mean is within 3 % on simulated data with 30 % below the limit.
  - Iterative PCA fills hidden values more accurately than nearest neighbours, which beats the median.

## Desktop app and security
- **Desktop app**: `launch.py` opens JILFEMA in its own window (pywebview), with *Open in web browser* in the menu.
  - Installers are built by GitHub Actions (`.github/workflows/desktop.yml`, PyInstaller recipe in `desktop/`):
    a Windows setup (per user, no admin rights, desktop and Start-menu icons, also "JILFEMA (in web browser)") and
    Mac disk images for Apple silicon and Intel, each self-tested and published with SHA-256 checksums.
  - The browser version (zip and launchers) stays as before.
- **Security**:
  - The server listens on 127.0.0.1 only, on a free port, with a new random access key at every start; pages
    without the key are refused.
  - XSRF protection is on and usage statistics are off.
  - Library downloads go through `jilfema/security.py`: HTTPS only, approved sites only (redirects too), library/data
    file types only, a size limit, and a log with the SHA-256 checksum in `~/.jilfema/online_log.txt`.
  - The launchers use `launch.py` and update the packages automatically when `requirements.txt` changes.
  - `tests/test_security.py` checks the rules.
- Docs: README, Help (desktop and security questions), validation guide section 13.

## 96-well plate tests, chart editing, report preview, equation and R² on charts
- Ecotoxicology: new **🧫 96-well plate test (randomised layout)**:
  - Plate maps:
    - from well lists (`A1, A2, C5, D9`, ranges, blocks, rows, columns; a well given to two groups is refused);
    - randomised or regular layouts;
    - pasted or uploaded maps.
  - Plate-reader blocks pasted or uploaded; one or two readings per well, several plates.
  - Blank correction by blank wells or per concentration; response as growth rate, % of control or % inhibition.
  - Plate checks: control CV, edge effect, row/column gradients, Grubbs outliers, Z′.
  - EC10/20/50 with the chart, and *Send to Dose-response*.
  - Excel downloads: the organised data, and the results with native Excel charts.
  - Tested on a simulated plate: EC50 0.993 mg/L [0.962–1.024] against a true value of 1.0.
- **✏️ Edit chart** on every chart (title, axis titles and ranges, log axes, fonts, height, grid, legend). The edits
  go into image exports and the report.
- Calibration, standard addition and regression: **equation and R²** on the chart, above the chart and/or in the
  legend.
- Report: edit tables (✏️ Edit table) and charts before building; **preview** the PDF pages (pypdfium2) or the
  whole document before downloading.
- Help: new section, questions, a workflow and two demo charts for the plate test. Validation guide: new section
  12 (Help, chart editing, report preview, Excel outputs) and plate-test checks.

## Help page, settings kept between pages
- New **❓ Help** page:
  - *Ask a question*: offline search of the help and of 33 common questions, with buttons to open the section or
    go to the page;
  - how-to for every module and step-by-step workflows;
  - demo charts per section (32 charts from the example data, with *Load the example data*);
  - FAQ, and the help as a Word or Markdown download.
- **❓ How to use this page** panel at the top of every page.
- The settings of every page (chosen function, columns, RT, m/z, tolerances…) are kept when you switch to another
  page and back (`jilfema/state.py`). Switch it off with `JILFEMA_KEEP_SETTINGS=0`.
- Fixes found by a page-switching stress test:
  - Regression, calibration and standard addition: a warning instead of an error when x and y are the same column.
  - Regression: the intercept is kept for constant columns.
  - PCA: columns with a single value are left out.
- Fix: the labels of EC/NOEC/HC5 marker lines on log axes were placed far off the chart (Plotly places vline/hline
  labels at the raw value on log axes); `show_fig` now corrects them for every chart.

## Mac launcher; RDKit on tablets
- `start_mac.command`: double-click launcher for macOS, with first-run steps in the README.
- Tablet/iPad: RDKit is loaded when the Pyodide release provides it, so structures, compound candidates and
  transformation-product prediction work on tablets too. index.html checks Pyodide's package list first, so a
  missing package cannot stop JILFEMA from starting.

## Peak explorer, formula and compound probabilities, transformation products
- MS: new *Peak explorer (click a peak)*:
  - click a peak in the chromatogram and an ion of its spectrum;
  - fragments in every acquisition function and collision energy, MRM transitions of the precursor, and co-eluting
    MS1 ions (isotopes, adducts, in-source fragments);
  - quantifier and qualifier suggestions with ion-ratio windows;
  - formula prediction with probabilities;
  - candidate compounds with probabilities and RDKit in-silico fragmentation.
- MS: new *Transformation products & metabolites*:
  - rule-based TP prediction for three scenarios (metabolism, biodegradation, hydrolysis);
  - pathway diagram with structures and arrows (SVG download);
  - TP list saved as a suspect list, and screening of the loaded files.
- Compound lists: import PubChemLite, NORMAN SusDat, CompTox or in-house lists; a built-in list of 36 example
  suspects.
- RDKit added to the requirements. It is optional, and without it the structure steps are skipped. Tablet: not
  included yet.

## Library search, cyanobacteria growth, column selection
- MS: *Spectral library search* — import MSP/MGF libraries (MassBank, MoNA, GNPS, in-house, NIST exported to MSP),
  offline search by precursor with weighted entropy or cosine, mirror plots, batch search of a whole file; links
  and an optional download for the free libraries.
- Ecotox: *Algae & cyanobacteria growth (OECD 201)* — biomass calibration (OD, fluorescence, particle counts vs
  counted cells), growth rates, yield, inhibition, validity criteria; results to Dose-response.
- Chart builder: choose the columns for every chart; new *Compare columns* chart with hide/show toggles.

## MS: acquisition modes, raw files, fragments
- Vendor raw data opens directly: Waters .raw folders (full scan, MSᴱ) decoded and verified against the stored TIC;
  Thermo, Agilent, Sciex, Bruker and the other Waters modes converted in the background and cached.
- Acquisition modes recognised per function: full scan, MSᴱ/All Ions, DDA, PRM/ToF-MRM, DIA/SWATH, MRM/SRM,
  SIR/SIM; product-ion chromatograms by precursor or DIA window; MS/MS precursor table.
- New *Fragments of a peak*: ≥ 3 fragment chromatograms with co-elution scores, fragment sub-formulas and neutral
  losses. New *MRM / SIR quantification*: integration, S/N, ion ratios, batch areas to calibration.
- New *Mass defect & homologues*: Kendrick mass defect with homologous-series detection, mass defect filter.
- Spectral entropy similarity (Li et al. 2021) next to cosine in mirror plots.
- Mass tolerances in ppm, mDa or Da everywhere.

## Renamed to JILFEMA
- The software is now called **JILFEMA** (previously ChemStat). The Python package is `jilfema`, the cache folder
  `~/.jilfema`, and the browser switch `JILFEMA_BROWSER`. Earlier entries below use the new name.

## Tablet version
- New `tablet/` folder: JILFEMA in the browser through stlite/Pyodide, for Android tablets, iPads and other
  devices, offline after the first start (service worker, installable web app). `python tablet/build.py` refreshes
  the copy; `tests/test_tablet.py` checks it is up to date.
- `jilfema/platform.py` (`IS_BROWSER`): in the browser the vendor converters and file paths are hidden, and
  bootstrap and Williams simulations use fewer resamples.
- Reports: when Chrome/Kaleido is not available, charts in Word/PDF/Excel are redrawn with matplotlib instead of
  being left out (also on computers). matplotlib added to the requirements.
- Fix: the y-axis label of dose-response charts now follows the chosen response column.

## Ecotoxicology module
- New **🐟 Ecotoxicology** page: dose-response models with EC10/EC50 and confidence intervals (continuous and
  quantal data), NOEC/LOEC (Dunnett, Mann-Whitney, Fisher), species sensitivity distributions with HC5,
  PNEC from assessment factors, risk quotients and mixture risk (sum of RQs, MCR, toxic units), and EU WFD
  EQS compliance (2013/39/EU values, 2009/90/EC LOQ rules).
- Four simulated example datasets (OECD 201 algae, OECD 202 Daphnia, SSD, surface-water monitoring) and the
  real CCME boron SSD data.
- Validated against R (drc, ssdtools, PMCMRplus data) and statistical tables; see `tests/test_ecotox_validation.py`.
  Dose-response standard errors now use the observed information (as drc); ECx CIs on the log or linear scale.
- NOEC/LOEC: step-down Williams, Jonckheere-Terpstra and Cochran-Armitage tests; exact Dunnett critical value for
  the minimum detectable difference.
- SSD: gamma, log-Gumbel and log-normal mixture distributions, AICc weights and model-averaged HC5 (as ssdtools).
- Chart builder: scatter with fit statistics (cross plot with 1:1 line, R², RMSE; log-log slope/elasticity) and
  receptor occupancy/response (operational model).

## Water-quality module
- New **💧 Water quality** page: data & quality checks (below-LOQ values, unit conversion N/P ↔ ions, dilution
  factors, consistency checks, outlier flags, ion balance), compliance with discharge limits (91/271/EEC presets),
  trends over time (Mann-Kendall, Sen's slope, seasonal Kendall, Pettitt), treatment performance (removal, loads,
  process ratios).
- Example dataset: two years of weekly influent/effluent samples from a nutrient-removal plant.

## v2.2 — MS identification, phase 1
- New **🧬 MS identification** page with a function drop-down: *Import & convert files*, *Data viewer*,
  *Formula calculator*.
- Reads mzML, mzXML, MGF, MSP, CSV (and .gz); writes mzML, MGF, MSP, CSV.
- Converts Waters, Thermo and Agilent raw data via ProteoWizard msconvert / ThermoRawFileParser
  (vendor centroiding, Waters lock-mass correction).
- Large-file mode: mzML/mzXML over 300 MB are indexed (saved index, on-demand spectra, quick and exact XICs);
  a 1.7 GB MSᴱ run opens in 0.4 s after the first indexing, using ~300 MB instead of 2.2 GB.
- Waters quick look: header, per-function settings, TIC per function and analog/PDA channels read directly
  from a .raw folder (30- and 22-byte index layouts); UV/PDA spectra in mzML are kept out of the MS data.
- Exact masses, 18 adducts, isotope patterns at chosen resolution, formula generation with the Seven Golden
  Rules (relaxed mode for PFAS/organochlorines), isotope scoring, mass-difference and neutral-loss explanation.

## v2.1 — Export and reports
- Every results table: **Download table (CSV)**, **Download Excel** and **➕ Add table to report**;
  experimental designs download as Excel run sheets.
- Every chart: **➕ Add chart to report** (PNG/SVG export via the camera icon as before).
- New **📄 Report** page: title, author, summary, text sections, comments per item, reordering; exports
  to Word (.docx), PDF (portrait/landscape), Excel (.xlsx, one sheet per table plus charts and data) and
  interactive HTML.
- Charts now use real colours and honour the *Plot style* setting on screen and in exports.

## v2.0 — Design of experiments upgrade
Based on current literature on DoE in analytical chemistry (see README → Methods and references).
All v1 features are unchanged.

**New designs:** definitive screening (Jones & Nachtsheim), Doehlert, Plackett-Burman with dummy factors,
categorical factors, blocking, several response columns, design-quality / aliasing check.

**Analysis:** categorical factors and block effects, response transformations with Box-Cox
recommendation, automatic hierarchical model reduction, VIF, lack-of-fit and centre-point curvature
tests, half-normal plot, residual diagnostics (normal plot, run order, Cook's distance, outliers),
prediction intervals at the optimum.

**New sections:** multi-response optimisation (Derringer–Suich desirability), design space / MODR with
Monte Carlo probability (ICH Q14), robustness testing (ICH Q2(R2); dummy factors, Dong's algorithm,
non-significant intervals), mixture designs (simplex lattice/centroid, Scheffé models, ternary maps).

**Examples:** HPLC method CCD with two responses, HPLC robustness test, solvent mixture design.

## v1.0
Initial release: descriptive statistics, hypothesis tests, regression, calibration & validation,
DoE, multivariate analysis, kinetics, QC charts and chart builder.
