# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Transparent validation worksheet calculations; no automatic regulatory approval."""

import numpy as np
import pandas as pd

STUDIES = {
    "Matrix effect": "Measured = matrix calibration slope; Reference = solvent slope (same units and weighting).",
    "Absolute recovery": "Measured = pre-extraction spike response minus native response; Reference = matched post-extraction spike response minus native response.",
    "Relative recovery": "Measured = pre-extraction analyte/IS response ratio; Reference = matched post-extraction analyte/IS response ratio. Use the same internal standard and native correction.",
    "Spike recovery": "Measured = spiked minus unspiked concentration; Reference = added concentration (same units).",
    "Dilution integrity": "Measured = diluted measured concentration; Factor = dilution factor; Reference = nominal undiluted concentration.",
    "Bench-top stability": "Measured = stored result; Reference = matched fresh result. Record time and temperature in Condition.",
    "Freeze-thaw stability": "Measured = cycled result; Reference = matched fresh result. Record cycles and temperatures in Condition.",
    "Autosampler stability": "Measured = stored result; Reference = matched fresh result. Record time and temperature in Condition.",
    "Carry-over": "Measured = blank response; Reference = preceding high injection response. This response ratio is not an LLOQ-based acceptance test.",
}
COLUMNS = ["Study", "Compound", "Condition", "Replicate", "Measured", "Reference", "Factor"]


def evaluate(table):
    """Retain invalid rows with reasons rather than converting missing results to zero."""
    missing = set(COLUMNS) - set(table.columns)
    if missing:
        raise ValueError("Missing worksheet columns: " + ", ".join(sorted(missing)))
    out = table[COLUMNS].copy()
    results, notes = [], []
    for _, row in out.iterrows():
        study = str(row["Study"]) if pd.notna(row["Study"]) else ""
        values = pd.to_numeric(pd.Series([row["Measured"], row["Reference"]]), errors="coerce")
        factor = pd.to_numeric(row["Factor"], errors="coerce") if study == "Dilution integrity" else 1.0
        if study not in STUDIES:
            value, note = np.nan, "Choose a supported study."
        elif pd.isna(row["Compound"]) or not str(row["Compound"]).strip():
            value, note = np.nan, "Compound is required."
        elif not np.isfinite(values).all() or values.iloc[0] < 0 or values.iloc[1] <= 0:
            value, note = np.nan, "Use a finite nonnegative measured value and a positive reference."
        elif not np.isfinite(factor) or factor < 1:
            value, note = np.nan, "Dilution factor must be finite and at least 1."
        else:
            value = 100 * values.iloc[0] * factor / values.iloc[1]
            note = "Calculated; acceptance requires the laboratory's study-specific criteria."
            if not np.isfinite(value):
                value, note = np.nan, "Ratio overflow; check units and scale."
        results.append(value)
        notes.append(note)
    out["Ratio %"] = results
    out["Change %"] = out["Ratio %"] - 100
    out.loc[out["Study"] == "Carry-over", "Change %"] = np.nan
    out["Review"] = notes
    return out
