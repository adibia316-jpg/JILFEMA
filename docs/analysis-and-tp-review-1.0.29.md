# JILFEMA 1.0.29 — general analysis and TP review

### General analysis and transformation-product review · 1.0.29
General statistics: two-sided Fisher-z correlation power includes both tails; zero correlation gives the test size. Detection limits use the absolute calibration slope, including valid decreasing responses. Saturated DOE fits display unavailable predicted R² rather than an invalid PRESS result. Mixed-model optimisation rejects nonfinite fits and requires at least two random-effect groups. The random-intercept boundary likelihood-ratio test returns p=1 at zero improvement. Existing asymptotic inference limitations remain: these changes do not implement small-sample Satterthwaite or Kenward–Roger inference.

Measurement uncertainty: inputs must have nonnegative finite uncertainty and positive degrees of freedom. The first-order budget assumes independent inputs; no input covariance is inferred. Zero and constant models are supported. Monte Carlo rejects nonfinite output draws and Student-t inputs with no finite variance (DoF ≤2), rather than silently replacing their distribution. Review the input distributions and measurement model before interpreting a difference between GUM and Monte Carlo intervals.

TP prediction: the current structural rule/adduct engine accepts a single connected, neutral, unlabelled, closed-shell parent. It now refuses salts, net-charged molecules, radicals and isotope-labelled structures that it cannot represent correctly. This restriction is specific to TP prediction; ordinary MS extraction of ions and labelled internal standards is unchanged. Only use a neutral form when chemically valid; permanently charged compounds require a future charge-aware TP engine. Formula mode assumes a neutral formula and gives mass-shift hypotheses, not confirmed structures. Generated IDs are unique. Rule scores are heuristics, not calibrated occurrence probabilities; library-name matches do not establish detection or confirmation. Retain Evidence type and Score interpretation in exports.

Parent→TP kinetics assumes a single consecutive first-order pathway, no initial TP, and consistent concentration units. Use a molar basis to interpret formation scaling. A fitted scale above one is not a physical branching fraction. Near-equal rates use a stable TP-maximum calculation; zero TP loss has no finite maximum. Ill-conditioned covariance triggers a warning. A good curve fit alone does not identify the transformation pathway.

Published open projects are listed as external references with optional bibliography credits: TRIDENT, OPERA, Chemprop, matchms, BioTransformer, SyGMa and enviPath. Links do not install engines. Core-code, pretrained-weight, dataset and service licences can differ. The current release adds no paid service or runtime dependency and copies no external model weights. See docs/published-tools-review-1.0.29.md for papers, reuse considerations and proposed priorities.

Prediction review now calls a supplied measured endpoint Experimental value used. The independent comparison always recalculates the model prediction without that value. Enter actual experimental measurements in measured columns; other model outputs belong in source-labelled evidence records. This release improves checks and transparency, not demonstrated predictive accuracy.

## Verification

The full local run passed all 74 non-tablet test scripts; the separate tablet synchronisation check also passed (75 scripts total). New prediction-review and numerical/TP audit scripts also passed with Streamlit 1.45. Changed-code unused-name/import checks and Python compilation passed. Cross-platform Actions results are recorded below. Reference calculations test software behaviour; real instrument-batch and biological endpoint validation remain necessary.

## Review scope

The local regression suite covers general statistics, calibration, uncertainty, power, DOE, mixed models, multivariate analysis, ecotox/growth/endpoint workflows, MS readers and quantification, source connectors, reports, projects, workbook settings and tablet synchronisation. A passing suite is not a guarantee that every scientific use case or platform configuration has been validated. No new measured dataset or trained toxicity model is supplied in this release.

## Decisions from the broader review

- Keep current calculations that already agree with independent references; avoid rewriting a section solely to change its appearance or replace a working Python method with an R dependency.
- Prefer explicit invalid/unavailable results over apparently precise values from unsupported inputs, saturated designs, nonfinite fits or unvalidated models.
- Prioritise real batch validation and endpoint-matched evidence over increasing the number of model names. Vendor peak-area agreement still needs real acquisitions and matched extraction/integration settings.
- Preserve compact existing tables and optional review panels. Additional model outputs should retain source and endpoint context instead of creating a second contradictory summary table.
- Keep advanced ML/spectral engines optional until their benefit, platform support, package versions, trained weights and reuse terms are checked. An open-source framework alone does not provide a validated model.
- Future CI improvement: split the large scientific UI smoke script from shorter numerical regressions so routine audits can target changed areas without repeatedly paying for long Mac interface runs. The present verification includes that script deliberately; no scheduled Actions were added.

## Cross-platform verification · 26 November 2026

Tested runtime commit: `3188f97d01bcb8ec4d7ad9d1b9dab6dc58a0ebbe`.

- [Linux and Windows Actions run 45860769640](https://github.com/adibia316-jpg/JILFEMA/actions/runs/45860769640): all four jobs passed — the 13-script Analysis and TP audit on both systems, actual Windows launcher installation/import, and older Streamlit compatibility.
- [Intel Mac Actions run 45860794368](https://github.com/adibia316-jpg/JILFEMA/actions/runs/45860794368): passed all 13 audit scripts. The actual `start_mac.command` created a fresh environment, installed dependencies and started the local server successfully. Runner reported Darwin x86_64 and Python 3.12.10.
- The earlier full Mac run passed 73 of 74 scripts but failed an exact repeated floating-point equality assertion in PLS validation. The strengthened regression preserves exact fold/component metadata, compares numerical metrics at 1e-12 and independently refits all folds. On the passing follow-up, the maximum repeated-metric difference was 4.440892098500626e-16; the independent fold comparisons passed. No PLS algorithm was changed for this precision issue.
- Full local suite: 74 non-tablet scripts plus the separate tablet synchronisation check passed (75 scripts). Prediction-review and numerical/TP audit scripts passed with Streamlit 1.45 too. Changed-code unused-name/import checks, compilation and browser demonstration checks passed.

The final follow-up commit changes verification documentation only. No public release, deployment, installer build or tag was created. The source ZIP is rebuilt from its final Git commit and checked against every tracked file and ZIP CRC.

This verifies the tested Intel Mac/Python configuration, not Apple Silicon, all macOS versions or Finder/quarantine prompts on the user's laptop. If double-clicking fails, open Terminal in the extracted folder and run `bash start_mac.command`, using Python 3.12, and retain the error text. Software regressions do not replace matched real-vendor batch comparisons or experimental toxicity validation. The new review improves transparency and input handling; it does not establish new predictive accuracy.
