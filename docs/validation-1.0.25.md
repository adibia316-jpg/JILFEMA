# JILFEMA 1.0.25 · independent validation and uncertainty

18 November 2026 · Europe/Brussels

This update uses the existing free Python packages. There is no new runtime dependency, paid licence, subscription, hosted service or paid model. Initial Python/package installation still needs an internet connection. Scientific calculations and the new interface work locally afterwards.

## Changes and how to find them

| Area | Where | Result |
|---|---|---|
| Nested PLS | Multivariate → PLS → Nested PLS validation | Components selected inside inner folds; outer predictions remain separate; preprocessing fitted within training folds. Whole-group isolation at both levels when group IDs are selected. |
| PCA monitoring | Multivariate → PCA → PCA monitoring | Separate original training/calibration/evaluation rows; training-only preprocessing; split-conformal marginal limits for T² and residual Q. |
| Below-LOQ group comparison | Data → Missing and below-LOQ → Below the limit → Compare two groups | Reverse-scale two-sided logrank with known left-censoring limits; unknown limits excluded/count disclosed; no LOQ/2 replacement. |
| Mixed-model fixed effects | Mixed models → Fixed-effect bootstrap test | Joint fixed-term Gaussian parametric-bootstrap ML likelihood-ratio test; random intercept/slope structure retained; seed, simulation counts, Monte Carlo SE and null distribution exported. |
| MS uncertainty | Target batch → Result uncertainty | Coefficient covariance, independent unknown-response variance, dilution/recovery/standard-assignment/other independent contributions; effective df, coverage factor, expanded uncertainty and component table. Per-compound inputs saved with projects. |
| Independent local interface | `start_windows_workbench.bat` or `python workbench.py` | CSV preview, nested PLS/PCA, local interactive charts, result CSV and complete review JSON; no Streamlit server/import. |

The main application retains all its existing workflows. The independent workbench is a working first interface for two validation tools, not a full migration of MS, ecotoxicology, source evidence or reports. It is loopback-only and is not an iPad server or installer. For the complete application, continue using `start_windows.bat`.

## Statistical boundaries

- Nested validation evaluates the specified component-selection procedure; independently reserved external data remain valuable. It does not remove bias from decisions made after examining the entire dataset. At least eight samples or four independent groups are required.
- PCA limits assume exchangeability between independently reserved calibration and evaluation samples. Each distance has its own 95% marginal calibration, not a simultaneous 95% guarantee. At 95%, fewer than 19 calibration samples give infinite limits. Related replicates and temporal drift need appropriate designs. Retaining all components leaves no residual subspace: Q is reported as zero with no Q flags, rather than testing numerical roundoff. Large distances trigger investigation, not automatic deletion.
- Reverse-scale logrank tests distributions of independent groups, not mean concentrations, EC50 or paired changes. Non-informative censoring within groups and sufficient detections are required. No new censored-correlation method is claimed.
- The mixed-model bootstrap is a simulation-based alternative, **not Satterthwaite or Kenward–Roger inference**. Any failed simulated fit suppresses the p-value rather than changing its denominator. 199 simulations are exploratory; report Monte Carlo precision. Gaussian/random-effect assumptions and limited independent replication still matter.
- MS uncertainty is first order, within the measured calibration range and conditional on fixed WLS weights. Coefficient covariance is retained. Both calibration variance contributions share the residual-variance df in Welch–Satterthwaite, avoiding a false independence assumption. User inputs must complete the method-specific budget; zero means omitted. Additional components are independent, with supplied df or effectively infinite df.
- Recovery correction affects the budget value only; original batch concentrations are untouched. Response/IS repeatability already represented in calibration residuals must not be counted twice. Blank subtraction, extrapolation, artificial-origin points, RF/point-to-point calibration, uncertain weights and additional correlated inputs need dedicated models and are explicitly not assigned intervals. A quadratic interval reaching its turning point is rejected. A fully general correlated/blank-corrected MS budget is not claimed.

## Independent-interface security and scope

The optional workbench uses the Python standard-library HTTP server on `127.0.0.1`, a new random calculation key each launch, strict Host/Origin checks, bounded request/data dimensions and local Plotly assets. Submitted files stay in memory and are not written or transmitted to external services. It is a small local tool, not a public/multi-user service. Reload clears unsaved browser results. Download the review JSON for source-file/example label, settings, timestamp, metrics, folds and result rows; retain the source CSV separately.

Its tabular limit is 4–2000 rows, 2–100 columns, with an 8 MiB request ceiling. This does not change the main application's MS import limit. The Windows launcher shares the main app's short-path Python environment.

## Validation

Independent numerical checks compare nested fold predictions with a separately constructed scikit-learn procedure, verify whole-group isolation at both levels, calculate PCA distances/finite-sample ranks directly, compare the censored test against a hand-built event table, and compare MS covariance/budgets against statsmodels WLS across all five weighting choices. Tests cover invalid designs, project/input isolation, rendering, an actual mixed-model bootstrap and deliberately failed simulations. HTTP tests check key/origin/Host/request-size restrictions and agreement with the shared scientific core.

Actual browser checks load synthetic data, run both independent-interface methods, download/inspect the full review JSON and exercise the main-app uncertainty/nested/censored components. These screenshots show synthetic demonstrations, not laboratory validation:

![Independent nested PLS interface](progress/1.0.25-independent-pls.png)
![Independent PCA interface](progress/1.0.25-independent-pca.png)
![MS uncertainty review](progress/1.0.25-uncertainty.png)
![Nested PLS within the main app](progress/1.0.25-nested.png)
![Censored group comparison](progress/1.0.25-censored.png)

### Completed GitHub Actions checks

| Tested revision | Coverage | Outcome |
|---|---|---|
| `7f46b5d86345aba85a5affbbcab9c5ff7c22c664` | Full 70-script suite on Linux and Windows, older Streamlit API compatibility and native Windows startup | All four jobs passed |
| `3b67aeff298b8d44059a0b05ec4ac9e617abcd7f` | Focused validation-extension scripts on Linux and Windows, including the full-rank PCA residual guard and per-compound uncertainty df | Both platform jobs passed; duplicate launcher/legacy jobs intentionally skipped |

- [Full run 44416473406](https://github.com/adibia316-jpg/JILFEMA/actions/runs/44416473406)
- [Focused follow-up 44417922440](https://github.com/adibia316-jpg/JILFEMA/actions/runs/44417922440)

The follow-up also passed locally with pandas 3 and older Streamlit. A fresh complete-app browser start displayed version 1.0.25. The independent workbench's browser download was parsed to verify version, synthetic-source label and all prediction rows. New Python modules pass Ruff and compilation checks. Tablet source is regenerated and checked.

This final record changes documentation only after the tested code revisions. Private main history is reconciled without altering the tested application source. The source ZIP is built from the final committed revision and every archived file is checked against its Git blob, in addition to ZIP CRC verification. No public app deployment or release is made. Extract to a short folder such as `C:\JILFEMA` and run `start_windows.bat`; use `start_windows_workbench.bat` for the optional independent validation interface.

Real agreement with MassLynx/TargetLynx or another instrument package still requires the user's representative source data, acquisition settings and vendor results. No payment or vendor contract is implied. Synthetic/reference tests cannot establish that agreement. No new physical iPad validation is claimed.

## Method references and credits

- Varma, S., & Simon, R. (2006). Bias in error estimation when using cross-validation for model selection. *BMC Bioinformatics, 7*, 91. https://doi.org/10.1186/1471-2105-7-91
- Vovk, V., Gammerman, A., & Shafer, G. (2005). *Algorithmic learning in a random world*. Springer. https://doi.org/10.1007/b106715
- Davison, A. C., & Hinkley, D. V. (1997). *Bootstrap methods and their application*. Cambridge University Press. https://doi.org/10.1017/CBO9780511802843
- Mantel, N. (1966). Evaluation of survival data and two new rank order statistics arising in its consideration. *Cancer Chemotherapy Reports, 50*, 163–170.
- JCGM. (2008). *Evaluation of measurement data—Guide to the expression of uncertainty in measurement* (JCGM 100:2008).
- Eurachem/CITAC. (2012). *Quantifying uncertainty in analytical measurement* (3rd ed.).

Successfully used methods add their references to the main app's existing bibliography; retained references travel with project files. The independent workbench cites this document and its installed scientific libraries. Existing software/data licences and notices remain intact; JILFEMA's own licence has not changed.

Copyright © 2026 Adibia .U. Nathan. All rights reserved.
