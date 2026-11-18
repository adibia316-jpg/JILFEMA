# Reducing dependence on Streamlit

The calculation packages are already independent libraries: NumPy, SciPy, pandas, statsmodels and scikit-learn. New review/project/validation work continues separating calculations and state from widget rendering. Some older page modules still contain both and need gradual extraction. The complete application still uses Streamlit. Version 1.0.25 also supplies a separate local validation workbench for nested PLS/calibrated PCA; this is not feature parity with the main interface.

| Option | Best use | Required work and limitation |
|---|---|---|
| FastAPI + a dedicated web frontend | A shared Windows/browser/iPad interface | Typed API contracts, job/progress handling, authentication, file access, frontend tables/charts and offline deployment. An iPad needs a reachable service or a separately supported browser runtime. |
| PySide6 (Qt for Python) | A native Windows desktop interface | Desktop tables/dialogs/charts, worker-thread jobs and packaging. Does not by itself deliver the same app on iPad. Review distribution/licensing requirements. |
| Plotly / Plotly.js | Reusable interactive scientific charts | Already used. Browser selection events must be connected to the new frontend without changing extraction/integration calculations. |
| Current Streamlit adapter | Maintain the working app during migration | Retain regression checks and desktop/tablet compatibility helpers while moving more logic into plain Python. |

Recommended direction: preserve one tested scientific core and build one alternative interface in a separate, reviewable milestone. Start with importing a small batch and linked peak/spectrum review, compare its numerical output with the current app, then extend it. Do not replace all scientific methods and the interface simultaneously. Alternative packages are not installed as unused dependencies in this release.

This is an architectural proposal, not a deployed API, an iPad installer or a completed GUI migration. Sources: official documentation for FastAPI, Qt for Python/PySide6, Plotly and Streamlit; verify current packaging and licence terms when implementing that milestone.

## First independent interface · 1.0.25

`python workbench.py` or `start_windows_workbench.bat` serves the new validation engines via a loopback-only, token-protected standard-library HTTP server. Vanilla browser controls and bundled Plotly assets provide CSV preview, nested PLS/PCA charts and review exports. No Streamlit import or additional runtime dependency is needed. This small local tool is not a public server, complete interface migration or iPad deployment. Existing MS/ecotoxicology features stay in the main app.
