# JILFEMA 1.0.29 — general analysis and TP review

### General analysis and transformation-product review · 1.0.29
General statistics: two-sided Fisher-z correlation power includes both tails; zero correlation gives the test size. Detection limits use the absolute calibration slope, including valid decreasing responses. Saturated DOE fits display unavailable predicted R² rather than an invalid PRESS result. Mixed-model optimisation rejects nonfinite fits and requires at least two random-effect groups. The random-intercept boundary likelihood-ratio test returns p=1 at zero improvement. Existing asymptotic inference limitations remain: these changes do not implement small-sample Satterthwaite or Kenward–Roger inference.

Measurement uncertainty: inputs must have nonnegative finite uncertainty and positive degrees of freedom. The first-order budget assumes independent inputs; no input covariance is inferred. Zero and constant models are supported. Monte Carlo rejects nonfinite output draws and Student-t inputs with no finite variance (DoF ≤2), rather than silently replacing their distribution. Review the input distributions and measurement model before interpreting a difference between GUM and Monte Carlo intervals.

TP prediction: the current structural rule/adduct engine accepts a single connected, neutral, unlabelled, closed-shell parent. It now refuses salts, net-charged molecules, radicals and isotope-labelled structures that it cannot represent correctly. This restriction is specific to TP prediction; ordinary MS extraction of ions and labelled internal standards is unchanged. Only use a neutral form when chemically valid; permanently charged compounds require a future charge-aware TP engine. Formula mode assumes a neutral formula and gives mass-shift hypotheses, not confirmed structures. Generated IDs are unique. Rule scores are heuristics, not calibrated occurrence probabilities; library-name matches do not establish detection or confirmation. Retain Evidence type and Score interpretation in exports.

Parent→TP kinetics assumes a single consecutive first-order pathway, no initial TP, and consistent concentration units. Use a molar basis to interpret formation scaling. A fitted scale above one is not a physical branching fraction. Near-equal rates use a stable TP-maximum calculation; zero TP loss has no finite maximum. Ill-conditioned covariance triggers a warning. A good curve fit alone does not identify the transformation pathway.

Published open projects are listed as external references with optional bibliography credits: TRIDENT, OPERA, Chemprop, matchms, BioTransformer, SyGMa and enviPath. Links do not install engines. Core-code, pretrained-weight, dataset and service licences can differ. The current release adds no paid service or runtime dependency and copies no external model weights. See docs/published-tools-review-1.0.29.md for papers, reuse considerations and proposed priorities.

Prediction review now calls a supplied measured endpoint Experimental value used. The independent comparison always recalculates the model prediction without that value. Enter actual experimental measurements in measured columns; other model outputs belong in source-labelled evidence records. This release improves checks and transparency, not demonstrated predictive accuracy.

## Verification

Verification results will be recorded after the focused cross-platform run. Reference calculations test software behaviour; real instrument-batch and biological endpoint validation remain necessary.

## Review scope

The local regression suite covers general statistics, calibration, uncertainty, power, DOE, mixed models, multivariate analysis, ecotox/growth/endpoint workflows, MS readers and quantification, source connectors, reports, projects, workbook settings and tablet synchronisation. A passing suite is not a guarantee that every scientific use case or platform configuration has been validated. No new measured dataset or trained toxicity model is supplied in this release.
