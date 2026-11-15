# JILFEMA 1.0.20 · combined review

### Combined application review (1.0.20)
All sections remain in one Python application. The review covers shared imports, numerical analyses, plots, chemical/property evidence, ecotoxicity, MS workflows, projects and reports. Existing sections are retained where regression checks pass; a new script is not required for every section.

Property evidence imports now show an Excel worksheet selector, adjustable header row and a 100-row preview before import. Empty sheets or exports show a clear message. Use the long-form evidence template with explicit compound, property, value, units and provenance; a preview does not automatically map an arbitrary QSAR workbook to endpoints. Shared semicolon imports handle mixed integer and decimal-comma columns.

Kinetic decay rates and starting concentrations are constrained nonnegative. Fits require finite nonnegative measurements at three distinct times. The consecutive parent/product model uses the analytic equal-rate limit and a stable nearby-rate formula. Constant-response R² is undefined. A good fitted curve alone does not establish a transformation pathway.

General calibration rejects invalid weights, flat responses and underdetermined designs; inverse quadratic calculations avoid cancellation near a linear model. Standard addition needs a positive slope and dilution factor. Regression validates complete data, log domains, residual degrees of freedom and predictor rank. Correlation p-values stay missing when evidence is insufficient or constant; constant-data Shapiro/Grubbs output is not presented as a valid test. Short sequence alignments and single-scan Waters controls avoid invalid slider bounds.

Report → Review draft before building files displays current headings, notes, tables and charts before export preparation. After Build report files, inspect PDF pages/web view above the download buttons. Changes invalidate the previous downloads. Word pagination may differ from PDF; check the actual exported format before submission.

Interface references include MZmine raw-data overview, Agilent MassHunter batch review, Thermo TraceFinder quantitation review, jamovi results/annotations and JASP export documentation. These inform interaction patterns; JILFEMA does not reproduce proprietary code or claim instrument-vendor equivalence. Links can be credited through the reference-site directory and bibliography.

Validation uses synthetic examples, independent numerical checks, application smoke checks, and GitHub Actions. Live external services, every experimental dataset, physical iPad operation and agreement with vendor-integrated areas remain outside automated validation. Save your project before closing/restarting the local app.

## Section coverage

| Area | Review and concrete checks |
|---|---|
| Shared imports and missing values | Mixed decimal-comma and worksheet/header correction; missing/censored-value and project round-trip tests. |
| Descriptive statistics and hypothesis tests | Constant/short data guards, distinct comparison groups, zero-reference bias; independent science benchmarks. |
| Regression and calibration | Log-domain/rank/weight checks, stable inverse; uncertainty, proficiency, method-comparison and science checks. |
| Multivariate, mixed models, power and DOE | Existing PCA/PLS validation, models, power, design and UI regression checks; retained numerical implementations. |
| Kinetics and transformation products | Stable equal-rate parent/product solution, constrained decay and finite-data checks; synthetic curves. |
| Water quality, QC, spatial and survival | Existing science, spatial, survival and application regression checks; no new environmental limit values asserted. |
| Ecotoxicity, receptors, properties and phenotype | Existing growth/ECx, cyanobacteria, AR/ER, EPI/ECOSAR, source selection, endpoint, MOA and biology checks; Excel evidence preview added. Online tests use controlled fixtures, not all live services. |
| Target/suspect/non-target MS and fragments | Extraction, integration, scan filters, calibration, confirmation, libraries, feature detection, diagnostics and reader/cache fixes; see MS audit. |
| Sequences, plates and genomics | Short-alignment control fix; sequence, growth, plate and science checks. |
| Charts, reports, bibliography and projects | Existing plot/export/provenance tests plus pre-build live draft and built-preview ordering; report edits invalidate stale downloads. |
| Help, Windows launcher and tablet bundle | Updated manuals/help and generated tablet source; launcher tests and bundle equality. No physical iPad test claimed. |

## Screenshots

Synthetic demonstrations, not experimental results:

- [MS selected-peak diagnostics](progress/1.0.20-ms-peak-diagnostics.png)
- [Draft report review](progress/1.0.20-report-draft-preview.png)
- [Parent/product kinetics](progress/1.0.20-parent-tp-kinetics.png)
- [Excel evidence preview](progress/1.0.20-evidence-excel-preview.png)

## Interface sources consulted

- MZmine. (n.d.). *Raw data overview*. https://mzmine.github.io/mzmine_documentation/latest/visualization_modules/raw_data_overview/raw_data_overview.html
- Agilent Technologies. (n.d.). *MassHunter quantitative analysis*. https://www.agilent.com/en/p/software-informatics/mass-spectrometry/quantitative-analysis
- Thermo Fisher Scientific. (n.d.). *TraceFinder user guide, version 5.0*. https://documents.thermofisher.com/TFS-Assets/CMD/manuals/man-xcali-97863-tracefinder-50-user-efs-manxcali97863-en.pdf
- The jamovi project. (n.d.). *Getting started*. https://www.jamovi.org/getting-started.html
- Goss-Sampson, M. (2020). *Statistical analysis in JASP: A student's guide*. https://jasp-stats.org/wp-content/uploads/2020/11/Statistical-Analysis-in-JASP-A-Students-Guide-v14-Nov2020.pdf
- Waters. (n.d.). *TargetLynx does not integrate some of the peaks in the method* (WKB2423). https://support.waters.com/KB_Inf/MassLynx/WKB2423_Targetlynx_will_not_integrate_some_peaks_in_the_method_but_will_integrate_others_peaks

Accessed 15 November 2026. These are interface/method references, not the provenance of measured compound values. Third parties retain their rights. [Detailed MS review](ms-workflow-audit.md).

## Verification results

See the [validation record](validation-1.0.20.md) for the full local run, the pandas 3 issue discovered by the first full Actions runs, and the corrected Linux/Windows regression results.
