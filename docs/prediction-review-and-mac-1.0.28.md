# JILFEMA 1.0.28

### Prediction review, TRIDENT references and Mac verification · 1.0.28
About JILFEMA now displays only Developed by Adibia .U. Nathan. Source-code copyright notices remain intact and third-party credits are still available in Report → Credits & references.

Fate & toxicity prediction → Local baseline model → Prediction reliability and measured-value comparison offers an optional review. It identifies measured overrides separately from the independently recomputed baseline, and flags ionisation, out-of-range log Kow, structural reactivity, specific biological activity, disconnected fragments, large molecules and concentrations above estimated solubility. These checks are heuristics, not a statistically validated applicability domain. No alert does not establish reliability. Uncertainty is explicitly unquantified; no confidence interval is fabricated. Baseline-derived GHS/PBT/PNEC summaries are provisional, not regulatory conclusions.

To compare with your measurements, use the existing exact endpoint-specific measured mg/L columns in the property table. Verify matching organisms, effects, durations and conditions. The comparison removes all measured overrides before recomputing model predictions, preventing circular perfect agreement. Exports retain predictions, observations, log10 errors and absolute fold differences; summaries remain endpoint-specific. Qualified values such as <1 are not exact observations. These are retrospective agreement metrics, not untouched external validation or evidence of improved predictive accuracy. The underlying toxicity equations have not been retrained or changed.

TRIDENT is an external online model for EC10/EC50 endpoints. The link and optional bibliography entry do not install its models, establish an API connection or authorise copying its code/weights. Confirm model/weight reuse licences before bundling. Keep model/version, organism/effect, duration, units and the original reference when importing source-labelled endpoint records. Green algae are not substituted for cyanobacteria, receptor effects are separate from aquatic toxicity, and EC10 is not inferred from EC50. Publication: https://doi.org/10.1126/sciadv.adk6669 ; service: https://trident.serve.scilifelab.se/ .

Mac verification uses a Mac-only GitHub Actions run: the actual start_mac.command creates its environment, installs dependencies and starts a local server through --selftest before the full test suite. Normal double-click behaviour still opens the browser. This does not by itself verify Finder security prompts or every Mac hardware/OS configuration. If the app does not open, run bash start_mac.command from Terminal in the extracted folder and retain the complete error text; Python 3.12 is recommended.

## Verification

Verification results are recorded once the Mac run completes.
