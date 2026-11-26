# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Review baseline assumptions and benchmark independent, unoverridden predictions."""

import math

import numpy as np
import pandas as pd

from jilfema import ecopredict as E


def review(properties, use_logd=True):
    records, pairs, errors = [], [], []
    for _, source in properties.iterrows():
        original = source.to_dict()
        clean = {k: v for k, v in original.items() if k not in E.MEASURED}
        name = str(original.get("Compound", ""))
        try:
            prediction = E.predict(clean, use_logd)
        except (
            Exception
        ) as exc:  # report a failed compound without losing the rest of the batch
            errors.append({"Compound": name, "Issue": str(exc)})
            continue
        concerns = []
        lx = E._num(original.get("Log Kow"))
        neutral = E._num(original.get("Neutral fraction"))
        if np.isfinite(neutral) and neutral < 0.5:
            concerns.append(
                "Mostly ionised; substituting log D is a screening approximation"
            )
        if not np.isfinite(lx) or not -1 <= lx <= 6:
            concerns.append(
                "Log Kow outside the stated approximate baseline range −1 to 6, or missing"
            )
        if E._num(original.get("Molecular weight (g/mol)")) > 1000:
            concerns.append(
                "Large molecule; baseline bioavailability assumptions need review"
            )
        if E.verhaar_class(original.get("SMILES")) >= 3:
            concerns.append(
                "Structural reactivity alert; baseline narcosis may miss specific effects"
            )
        use = str(original.get("Category/Use", "")).casefold()
        if any(
            term in use
            for term in (
                "antibiotic",
                "hormone",
                "estrogen",
                "pesticide",
                "insecticide",
                "herbicide",
                "fungicide",
                "antidepressant",
                "ssri",
                "snri",
                "nsaid",
                "opioid",
            )
        ):
            concerns.append(
                "Known use suggests specific biological activity; check mode of action"
            )
        from rdkit import Chem

        mol = Chem.MolFromSmiles(str(original.get("SMILES", "")))
        if mol is not None and len(Chem.GetMolFrags(mol)) > 1:
            concerns.append(
                "Multiple disconnected fragments; review salt/mixture identity and mass basis"
            )
        for endpoint in E.ENDPOINTS:
            predicted = E._num(prediction[endpoint + " (mg/L)"])
            measured = E._num(original.get(endpoint + " measured (mg/L)"))
            reasons = list(concerns)
            if not np.isfinite(predicted) or predicted <= 0:
                reasons.append("Invalid baseline result; do not use")
            solubility = E._num(prediction.get("Water solubility (mg/L)"))
            if np.isfinite(solubility) and predicted > solubility:
                reasons.append("Predicted concentration exceeds estimated solubility")
            records.append(
                {
                    "Compound": name,
                    "Endpoint / duration": endpoint,
                    "Baseline prediction (mg/L)": predicted,
                    "Displayed endpoint basis": "Experimental value used"
                    if np.isfinite(measured) and measured > 0
                    else "Baseline prediction",
                    "Assumption review": "Review flagged assumptions"
                    if reasons
                    else "Screening assumptions only; domain not validated",
                    "Reasons": "; ".join(reasons)
                    or "Absence of a structural alert does not rule out specific toxicity",
                    "Uncertainty": "Not quantified; no validated prediction interval",
                    "Model": "JILFEMA local narcosis equations; not ECOSAR or TRIDENT",
                }
            )
            if (
                np.isfinite(predicted)
                and predicted > 0
                and np.isfinite(measured)
                and measured > 0
            ):
                error = math.log10(predicted) - math.log10(measured)
                pairs.append(
                    {
                        "Compound": name,
                        "Endpoint / duration": endpoint,
                        "Independent prediction (mg/L)": predicted,
                        "Measured (mg/L)": measured,
                        "Log10 prediction/measured": error,
                        "Absolute fold difference": 10 ** abs(error),
                    }
                )
    return pd.DataFrame(records), pd.DataFrame(pairs), pd.DataFrame(errors)


def agreement(pairs):
    rows = []
    if pairs.empty:
        return pd.DataFrame()
    for endpoint, data in pairs.groupby("Endpoint / duration", sort=False):
        errors = data["Log10 prediction/measured"].to_numpy(float)
        rows.append(
            {
                "Endpoint / duration": endpoint,
                "Exact pairs": len(data),
                "Mean log10 bias": float(np.mean(errors)),
                "RMSE (log10 units)": float(np.sqrt(np.mean(errors**2))),
                "Median absolute fold difference": float(
                    np.median(data["Absolute fold difference"])
                ),
            }
        )
    return pd.DataFrame(rows)
