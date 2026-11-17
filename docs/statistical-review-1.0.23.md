# Statistical recommendations: development-stage review

This records the earlier local stage. The release also adds project persistence, review/evidence workspaces and additional PLS validation tools; see [release walkthrough](workspace-update-1.0.23.md) for current scope and verification.

17 November 2026 · JILFEMA 1.0.23-dev · local branch only. No source push, GitHub Actions, deployment or release was performed for this draft.

| Recommendation | Existing behaviour and decision |
|---|---|
| 1 Weighted LOD/LOQ | Confirmed page discrepancy. General and target workflows now share residual diagnostic calculations and disclose the method. Parameter-fitting backends are retained; this is not a wholesale engine rewrite. The attachment's claimed true LOD cannot be established from its summary. |
| 2 Autocorrelated/unsorted trends | Internal date sorting, raw lag-1 correlation and optional Hamed–Rao inference added. Original inference retained. Seasonal sorting fixed; cross-season correction remains unimplemented and explicitly labelled. |
| 3 Sequential QC flags/limits | Sort before all sequential calculations; preserve source-row IDs; warn on ties. Baseline, baseline MR and known target/SD available. Whole-data limits warn about self-influence. EWMA added as screening. |
| 4 Inverse intervals | Approximate delta prediction intervals now include coefficient covariance and response noise for weighted/quadratic/origin fits. Conditional-weight assumption, unstable turning points and extrapolation are disclosed. Not a full uncertainty budget. |
| 5 Mandel crash | Already fixed in 1.0.22; retained and checked. |
| 6 Effects and CRM bias | Mean-difference CIs, pooled-SD Hedges g, classical one-way η²/ω², rank shifts/rank-biserial effects and certificate-aware ERM comparison added. Rank-effect and g CIs remain incomplete; displayed CIs are explicitly labelled. |
| 7 Equivalence | Existing paired TOST in method comparison retained; independent/paired hypothesis views now offer it with explicit margin and interval interpretation. Neutral verdict wording. |
| 8 ANOVA | Welch/Games–Howell, Dunn/Holm/BH, two-way II/III sum contrasts, residual diagnostics. Planned simple effects remain follow-up. |
| 9 Multiplicity | Correlation matrix unique-pair adjustment and per-family selected-variable normality/variance adjustment added, with raw values preserved. |
| 10 Mixed-model df | Existing asymptotic Wald inference is now labelled and warns below six groups. No fabricated Satterthwaite/Kenward–Roger approximation. Existing random-effect LRT is not a replacement for small-sample fixed-effect inference. |
| 11 Outliers | Unsupported Dixon α explicitly skipped; verified 95% n=3–10 table retained. Masking/investigation/robust-estimator guidance added. No unsupported larger-n tables copied. |
| 12 Multivariate | Existing fold-learned/group-held-out PLS remains. New permutation/repeated/external-set workflows and calibrated PCA T²/Q limits deferred for dedicated validation. |
| 13 Environmental summaries | Positive-only geometric summaries, robust Algorithm A/MAD and distribution-free median/P95 intervals added. Infinite endpoints are honest small-sample bounds. |
| 14 Linearity/weighting | Existing residual/back-calculated plots retained; local-slope detection labels and replicated endpoint spread diagnostic added. No automatic R²-only method approval. |
| 15 More detection methods | Blank-based/ISO 11843 α/β decision limits deferred: require explicit experimental design and separate implementation. |
| 16 Direct censored inference | Existing ROS/KM summaries retained. Gehan/Peto–Prentice/censored Kendall not claimed implemented; no new substitution-based tests added. |
| 17 Expanded uncertainty per MS result | Existing uncertainty tools retained. General inverse intervals are not mislabelled as batch-wide expanded uncertainty; the complete link remains follow-up. |

## Validation and references

Local tests compare Welch confidence intervals/TOST with statsmodels; Games–Howell with SciPy reference output; Dunn with scikit-posthocs; and Hamed–Rao with pyMannKendall 1.4.3. The external packages were numerical references only; they are not new runtime dependencies and no R runtime is required. Shared diagnostics are compared across all available calibration weights and supported polynomial models. Existing calibration, quantification, water/model and report checks are run locally. These checks establish the implemented examples, not regulatory approval or performance on every data-generating process.

Sources: Hamed & Rao (1998), *Journal of Hydrology*, 204, 182–196; Games & Howell (1976), *Journal of Educational Statistics*, 1, 113–125; Dunn (1964), *Technometrics*, 6, 241–252; Holm (1979), *Scandinavian Journal of Statistics*, 6, 65–70; Benjamini & Hochberg (1995), *JRSS B*, 57, 289–300; ERM Application Note 1 (European Commission/JRC; consult applicable edition); ISO 13528 Algorithm A; SciPy/statsmodels statistical documentation. References are guidance and validation comparisons, not copied proprietary or R code. The report reference catalogue includes the new named methods.

## Running screenshots — synthetic examples

![Weighted calibration](progress/1.0.23-weighted-calibration.png)

![Ordered baseline QC](progress/1.0.23-qc-baseline.png)

![Welch and Games–Howell](progress/1.0.23-welch-anova.png)

![Effects and equivalence controls](progress/1.0.23-effect-equivalence.png)

No physical iPad, Windows execution or new vendor-data benchmark has been performed for this draft. Generated tablet code is refreshed locally; a future GitHub check can be requested when desired.

## Completed local check record

- New statistical review script: eight reference/UI checks passed with pandas 2.2.3 and 3.1.1, and with Streamlit 1.45.0 compatibility imports.
- Existing scripts passed locally: quantification, general application audit, MS audit, workflow setup/UI, bibliography, Help, Streamlit compatibility and generated tablet copy. Relevant existing water/model/QC/PLS reference functions also passed. This was a targeted local review, not a new full Windows or GitHub suite.
- Real browser checks passed for weighted calibration, sorted baseline QC, Welch/Games–Howell and interactive effect/TOST controls. Screenshot inputs are synthetic.
- Source compilation and selected unused/undefined-name lint checks passed. No GitHub writes, Actions dispatches or external app publication were performed.
