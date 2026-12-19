# Real-batch validation procedure

Status: awaiting user raw/diagnostic data and matching vendor results. No real-data agreement is claimed.

Use the existing Peak diagnostics · small ZIP for representative injections, together with a TargetLynx/MassLynx or MassHunter CSV export. Keep the original raw data locally. Include blanks, low and high standards, QCs, ordinary samples, interference/shoulder examples and expected non-detections. Start with one Waters acquisition method; validate Agilent separately when available.

Record instrument/method, acquisition mode, function/MS level/polarity, centroid versus profile, exact m/z, symmetric tolerance half-width and units, RT units/window, extraction scan policy, smoothing, integration bounds/baseline/model, internal standard, calibration levels/weighting/model, concentration units, dilution and blank policy. A vendor full width and an app ± half-width are not the same setting. Check area intensity×seconds versus intensity×minutes before interpreting a factor-of-60 difference.

First compare extracted trace shape and peak identity; then boundaries, baseline and area; then IS response/ratios; finally calibration and concentrations. Do not tune a concentration to match while leaving extraction differences unresolved. Non-detection and missing extraction are separate cases. Predefine method/SOP-specific acceptance criteria and record failures as well as passes. Use Compare with vendor software for matched rows and save the processing-record JSON and diagnostic ZIP.

Screenshots, high R² and passing synthetic tests do not establish peak identity, analytical accuracy or regulatory validation. User input is needed to complete this procedure.
