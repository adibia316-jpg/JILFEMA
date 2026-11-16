# JILFEMA 1.0.22 · compatibility and validation

Copyright © 2026 Adibia .U. Nathan. All rights reserved (third-party fixture licence retained separately).

## What changed

The confirmed two-level Calibration crash is fixed. Mandel testing is skipped with a reason when the quadratic fit cannot be estimated or has numerically negligible residual variance. Valid linear results remain visible. An independent numerical reference and the actual Streamlit page are regression-tested.

The 38 legacy width calls now use a shared signature-inspecting bridge. Modern commands receive `width="stretch"`/`"content"`; older commands receive their legacy boolean. Gallery and report HTML use `st.iframe` when available, with legacy HTML confined to the older-runtime fallback. Renderer errors are not swallowed and widgets are not retried. This is migration, not a claim about an unverified removal date. `Jinja2>=3.1.6` is explicitly required on desktop and tablet.

## Method validation worksheet

Open Calibration & method validation → Method validation worksheet. Start empty, load the provided CSV template, or reload a saved worksheet. Inputs and calculation definitions are explicit. Matrix effect uses slope ratios; absolute recovery uses corrected pre/post-extraction responses, relative recovery uses their matched analyte/IS ratios, and spike recovery uses concentration difference divided by added concentration; dilution uses a declared dilution factor; storage studies use matched fresh controls. Keep replicate and condition metadata. The full reviewed CSV contains inputs, ratios, changes and reasons for invalid rows.

This first worksheet deliberately does not pool replicates, infer experiment designs, assign SANTE/ICH pass criteria or claim regulatory approval. Storage-stability measurements must be supplied; IS trends alone are not evidence of storage stability. The worksheet is session-only and separately downloadable, not silently merged into target results or project persistence.

## Batch cover sheet

Target batch → QA/QC → Batch review cover sheet displays the check-category summary first. Build to preview the PDF and then download. It contains applicable check counts/failures, Not evaluated categories, current numeric criteria, data/settings hash, flagged result counts and manual audit count. The full detailed checks CSV remains available in QA/QC. Failed file processing remains in Batch completeness and must be reviewed separately. A changed batch/settings/calibration/method/audit/label requires rebuilding. This is a one-page review cover sheet for normal rule categories, not a replacement for the full lab record or an electronic signature.

## Independent test coverage

- Full/fractional factorial and Plackett–Burman balance/orthogonality, design rank and known aliases.
- Linear/interactions and quadratic DOE coefficients/predictions against direct least squares; interaction ANOVA against an independently calculated F statistic; PRESS against explicit leave-one-out refits.
- Modern and legacy renderer paths, error propagation, general calibration UI regression and independent Mandel F calculation.
- Known validation ratios, invalid/missing inputs, missing QA categories, PDF page count/text and changed-input fingerprints.
- External pinned Apache-2.0 Pyteomics mzML fixture with checksum and independent XML/base64 array decoding for eager/indexed readers. Embedded metadata describes acquisition-derived Thermo profile data; it is an upstream test fixture, not an independent quantitative batch or native Waters decoder test. See tests/data/public_mzml/README.md.

## Screenshots (synthetic examples)

![Two-level calibration](progress/1.0.22-two-level-calibration.png)

![Validation worksheet](progress/1.0.22-method-validation.png)

![Batch review PDF](progress/1.0.22-batch-review.png)

## Still requiring real data or a larger project

Vendor area/RT/fragment agreement needs one representative real batch per instrument method, including blanks and low standards. The diagnostic ZIP makes this review smaller; synthetic and public reader fixtures cannot prove vendor equivalence. Native Waters TOF MS/MS remains unverified on the user's real files.

Source-path/size/mtime cache keys avoid hashing multi-GB files. Replacing a file in place while preserving both size and modification time can retain stale cached data. New-path copies normally re-index; preserve projects, close/reopen readers and rebuild relevant caches when replacing same-identity contents.

Ionisation-efficiency suspect semi-quantification is deferred until a suitable licensed trained model, applicability domain and validation data exist. mzTab-M and Skyline interoperability need specific mappings and round-trip validation; no generic CSV has been relabelled as compliant export. Versioned SANTE/ICH study profiles and replicate-aware validation summaries are next steps, not implemented compliance claims.

## Interface and scientific references

These changes use the existing target/evidence/report workflows. References are conceptual guidance, not copied proprietary code: Streamlit API documentation (`st.iframe`, dataframe/button/image width), NumPy least-squares documentation, statsmodels OLS/ANOVA documentation, ICH M10 Bioanalytical Method Validation and Study Sample Analysis, and European Commission analytical quality-control guidance (SANTE). The app bibliography retains provider/study references; a worksheet calculation is not a database observation. Verify the applicable guideline version for the laboratory's specific use.
