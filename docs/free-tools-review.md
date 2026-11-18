# Free scientific tools: selected review

Reviewed 18 November 2026. This is a selection for JILFEMA, not an endorsement or complete licence audit of every suggested package. No runtime dependencies were added in 1.0.24.

## Used now

SciPy already provides Dunnett treatment/control comparisons and Brunner–Munzel tests; these are now exposed with their assumptions and reference checks. The existing SciPy/statsmodels stack also covers Welch, Holm/BH, TOST and the model-validation work. NumPy, pandas and scikit-learn remain the reusable calculation/data layers.

pyMannKendall and scikit-posthocs have been used to obtain numerical reference results during testing. The application retains independently implemented, checked calculations; these packages are not required at runtime. Source/code comparisons do not replace method applicability checks.

## Package metadata checked

The following is what PyPI reported for the inspected versions. A metadata licence label is not a complete review of dependencies, optional components, model weights or datasets.

| Package | Inspected version | Reported licence | Decision |
|---|---|---|---|
| [pyMannKendall](https://pypi.org/project/pymannkendall/) | 1.4.3 | MIT | Numerical reference; current trend implementation is already checked against it. |
| [scikit-posthocs](https://pypi.org/project/scikit-posthocs/) | 0.18.0 | MIT classifier | Numerical reference. Do not assume every post-hoc method is available in every version; current Games–Howell is checked separately against SciPy. |
| [PyBaselines](https://pypi.org/project/pybaselines/) | 1.2.1 | BSD-3-Clause | Strong candidate for a dedicated baseline/integration benchmark. Changing baselines can materially change measured peak areas, so it is not silently substituted into current quantification. |
| [uncertainties](https://pypi.org/project/uncertainties/) | 3.2.3 | Revised BSD metadata | Useful first-order propagation/reference tool. Existing GUM/Monte Carlo tools remain; nonlinear and correlated inputs still require an explicit model. |
| [PubChemPy](https://pypi.org/project/pubchempy/) | 1.0.5 | MIT | API wrapper, not an offline copy of PubChem. Existing online connectors/cache remain sufficient for this release. |

## Further candidates

- Lifelines: worth investigating for explicitly left-/interval-censored experimental designs. Default right-censored survival methods are not automatically suitable for concentrations below LOQ.
- MAPIE: a possible conformal prediction-interval layer, with separate calibration/test sets and justified exchangeability. Grouped/time-dependent samples and tuning need a dedicated design.
- Ruptures: a promising optional change-point diagnostic. Compare it with the current QC/trend tools before enabling automatic flags.
- lmfit, DOE libraries and resampling libraries: adopt only where they add capability beyond the existing validated stack.
- matchms/spectrum_utils/PyOpenMS: useful MS integration candidates, but assess duplicate functionality, binary size, Windows support, tablet compatibility and numerical agreement first.
- MS2DeepScore: source-package permission alone does not settle model-weight/data permissions or applicability to chimeric MSE spectra. A trained similarity score is not chemical identification.
- Structure standardisers: preserve original structures, salts, charge states and identifiers; show proposed transformations rather than silently altering target masses.
- Ruff/pytest/Hypothesis/Pandera/uv: development and validation options; adding unused tools to production requirements provides no user-facing benefit.

## Qualifications to the original list

Free of charge does not mean every function works offline: PubChemPy/CIRpy require network access for uncached service queries, and models/databases may need separate downloads. Permissive licences still have conditions such as notice retention; exact versions and redistributed artefacts matter. GPL/AGPL implications depend on the component and how it is combined/distributed, so a blanket statement about every tool automatically forcing the entire app under GPL is too broad. Missing PyPI licence metadata alone does not prove a project lacks a licence: consult its authoritative repository/release files.

JILFEMA's own licence/copyright choice has not been changed by this review. New generic engines are kept outside Streamlit page modules where practical; a complete interface migration remains a separate milestone.
