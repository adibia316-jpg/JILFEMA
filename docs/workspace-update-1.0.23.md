# JILFEMA 1.0.23 · connected project and review workflow

Copyright © 2026 Adibia .U. Nathan. All rights reserved; separate upstream fixture rights remain intact.

## What changed

Validation worksheet rows, compound notes, actual property-input tables and loaded property/endpoint snapshots and result-review history now save in `.jilfema` projects. Reopening an empty/other project clears previous records. Worksheet-only changes also trigger local autosave. CSV export remains available. Existing projects remain supported; models are recomputed rather than pickled. Prepare a fresh project snapshot after edits before downloading it.

Chemical & biological analysis → **Compound evidence** gathers loaded properties, EPI property/predicted toxicity records, reviewed source observations, MOA records and current processed target results. Filter compounds/sections and select Simple/Advanced columns. Original values, qualifiers, identity metadata, organism/class/duration, citations and alternatives remain separate. Exact names are navigation labels, not verified salt/isomer identity. The page does not go online automatically or fill missing observations. Source evidence and notes persist; current MS rows appear after opening/processing the batch. Check concentration units against the method.

Target batch → **Review queue** lists exceptions and review decisions. Select an injection/compound to open the existing linked Workspace. A reason is required to record Investigating/Reviewed; that decision never clears flags, changes concentrations or approves a batch. Result/method/source changes mark earlier decisions as changed. Review history is downloadable and project-persistent.

Workspace gains **Spectrum at peak**, reusing the apex diagnostic display. Raw spectra are required; project traces cannot reconstruct fragments. Channel selection now respects method polarity, survey/acquisition function, and MS/MS precursor where specified. Nearest matching MS/MS is used; unisolated MSE is not assigned to a precursor simply by RT coincidence. Review high-energy roles/coelution in Peak explorer. Co-isolation, library scores and temporal proximity do not establish identity. Display filters exclude invalid points without altering raw arrays.

Sample PDFs now check result/method/sample/label/audit and selected-trace content before allowing an existing download. Changes require rebuilding. First-page preview renders just one page; inspect the entire PDF for full print review. Batch cover sheets retain their separate freshness checks.

PLS adds repeated independent-sample component curves, with preprocessing learned inside each fold. Grouped curves use the fixed whole-group partition, not fictitious repetitions. These are tuning diagnostics. The reserved-label tool fits preprocessing/model on training rows only and rejects related-group overlap; missing split labels are excluded. The ordinary view above still uses all complete rows for exploration. A subset chosen after inspecting it is not an untouched external test: pre-specify the holdout/components or use genuinely independent data. No automatic “best Q²” claim, calibrated PCA T²/Q limits, fixed-effect bootstrap or permutation inference is introduced.

The earlier statistical improvements are included: shared weighted calibration diagnostics, conditional inverse intervals, trend/QC ordering, Hamed–Rao option, baseline/EWMA, effect estimates, certificate-aware bias, TOST, unequal-variance comparisons, multiplicity control, robust summaries and clearer reporting. See [statistical review](statistical-review-1.0.23.md) for its item-by-item scope and limitations.

Dunnett treatment/control comparisons and Brunner–Munzel tests also reuse the existing SciPy installation. Their assumptions and interpretation are shown in Help. No additional runtime packages are required.

## Interface independence

The new review/evidence snapshots, report fingerprints, project serialization and validation engines are plain Python modules. The Streamlit pages call those engines. No unused alternative GUI package is added to the Windows runtime. [Interface roadmap](interface-roadmap.md) explains the migration options and work still required.

## Running screenshots — synthetic data

![Review queue](progress/1.0.23-review-queue.png)

![Linked apex spectrum workspace](progress/1.0.23-linked-workspace.png)

![Compound evidence](progress/1.0.23-compound-workspace.png)

![Repeated component curves](progress/1.0.23-pls-components.png)

![Reserved-label model evaluation](progress/1.0.23-pls-holdout.png)

These are actual running components with synthetic examples. Real instrument benchmarking remains pending representative standards, blanks, QCs, samples and vendor outputs for each instrument method. Use Peak diagnostics · small ZIP and the existing vendor-result comparison. No agreement with real Waters/Agilent areas or native-reader performance is implied.

Release check results are recorded in `validation-1.0.23.md` when complete. No deployment or public release is part of this update.
