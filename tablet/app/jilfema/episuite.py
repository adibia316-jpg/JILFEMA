"""Opt-in EPI Web Suite adapter. Preserve ECOSAR classes, endpoints and source inputs."""

import datetime as dt
import hashlib
import io
import json
import re
import urllib.parse

import numpy as np
import pandas as pd

BASE = "https://episuite.dev"
MODULES = "logKow,waterSolubilityFromLogKow,logKoc,bioconcentration,biodegradationRate,ecosar.organics"
EXTENDED_MODULES = "physicalProperties,henrysLawConstant,logKoa,atmosphericHalfLife,waterVolatilization,fishBiotransformationRate,hydrolysis"
FLAGS = {
    "aboveWaterSolubility": "Above water solubility; no effects at saturation (NES) may apply",
    "aboveLogKowCutoff": "Above endpoint log Kow cutoff; outside model domain",
    "acuteToChronicRatioApplied": "Estimated using acute-to-chronic ratio (ACR)",
}


def fingerprint(row):
    return hashlib.sha256(str(row.get("SMILES", "")).encode()).hexdigest()


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def identity_note(payload, row):
    """Reject a different connectivity; disclose unspecified stereo in the EPI database."""
    from rdkit import Chem

    supplied = Chem.MolFromSmiles(str(row.get("SMILES", "")))
    returned = Chem.MolFromSmiles(str(payload.get("chemicalProperties", {}).get("smiles", "")))
    if supplied is None or returned is None:
        raise ValueError("A valid returned structure is required to verify EPI compound identity.")
    a, b = Chem.MolToInchiKey(supplied), Chem.MolToInchiKey(returned)
    if a[:14] != b[:14]:
        raise ValueError("EPI returned a different chemical connectivity; results were not attached.")
    return (
        "Same connectivity; stereochemistry differs or is unspecified in the EPI record. Review identity."
        if a != b
        else "Structure identity matched"
    )


def lookup(row, prefer_cas=True, overrides=False, opener=None, extended=False, refresh=False):
    from jilfema import online
    from jilfema.ms.props import cas_ok

    params = {"modules": MODULES + ("," + EXTENDED_MODULES if extended else "")}
    cas = str(row.get("CAS No", "")).strip()
    if prefer_cas and cas_ok(cas):
        params["cas"] = cas
    else:
        params["smiles"] = str(row["SMILES"])
    if overrides:
        for key, field, multiplier in [
            ("logKow", "Log Kow", 1),
            (
                "waterSolubilityMgPerL",
                "Water solubility (mol/L)",
                float(row["Molecular weight (g/mol)"]) * 1000,
            ),
        ]:
            val = row.get(field)
            if pd.notna(val) and np.isfinite(float(val)):
                params[key] = float(val) * multiplier
    url = BASE + "/api/submit?" + urllib.parse.urlencode(params)
    payload = online.fetch(url, opener=opener, cache_days=0 if refresh else 30)
    if not isinstance(payload, dict) or "chemicalProperties" not in payload:
        raise ValueError("The service did not return an EPI result document.")
    try:
        info = online.fetch(BASE + "/api", opener=opener, cache_days=0 if refresh else 30)
    except Exception:
        info = {}
    result = envelope(payload, row, url, info.get("info", {}).get("version", "Unspecified"))
    result["Service status"] = info.get("x-epi-status", "Unspecified")
    result["Cache policy"] = (
        "Bypass cache; fresh request" if refresh else "Cached responses allowed for 30 days"
    )
    return result


def envelope(payload, row, url="", version="Unspecified", accessed=None):
    note = identity_note(payload, row)
    return {
        "format": "JILFEMA EPI evidence 1",
        "Compound": str(row["Compound"]),
        "Structure fingerprint": fingerprint(row),
        "Accessed (UTC)": accessed or now(),
        "Source URL": url or BASE,
        "API version": version,
        "Identity check": note,
        "payload": payload,
        "Request inputs": dict(urllib.parse.parse_qsl(urllib.parse.urlparse(url).query))
        if url.startswith(BASE + "/api/submit?")
        else {},
    }


def matched(records, base):
    current = {str(r["Compound"]): fingerprint(r) for _, r in base.iterrows()}
    return [r for r in records if current.get(r["Compound"]) == r.get("Structure fingerprint")]


def _number(value):
    try:
        n = float(value)
        return n if np.isfinite(n) else np.nan
    except (TypeError, ValueError):
        return np.nan


def _selected(payload, module):
    node = payload.get(module) or {}
    value = node.get("selectedValue") if isinstance(node, dict) else None
    return value if isinstance(value, dict) else {}


def _meta(record):
    p = record["payload"]
    cp = p.get("chemicalProperties", {})
    output = str((p.get("ecosar") or {}).get("output", ""))
    version = re.search(r"ECOSAR[^\n]{0,30}?(?:v(?:ersion)?\s*)([0-9.]+)", output, re.I)
    return {
        "Compound": record["Compound"],
        "CAS": cp.get("cas") or "",
        "SMILES": cp.get("smiles") or "",
        "Source": "EPI Web Suite / ECOSAR",
        "Source URL": record["Source URL"],
        "Accessed (UTC)": record["Accessed (UTC)"],
        "API version": record["API version"],
        "Identity check": record["Identity check"],
        "Evidence type": "Predicted",
        "ECOSAR version": version[1] if version else "Not supplied by source; see raw output",
        "EPI molecular weight (g/mol)": _number(cp.get("molecularWeight")),
        "EPI molecular formula": cp.get("molecularFormula") or "",
        "EPI log Kow source": _selected(p, "logKow").get("source") or "",
        "Identity input": "CAS"
        if record.get("Request inputs", {}).get("cas")
        else "SMILES"
        if record.get("Request inputs", {}).get("smiles")
        else "Not retained",
        "Input log Kow override": record.get("Request inputs", {}).get(
            "logKow", "Not sent / unknown for imported output"
        ),
        "Input solubility override (mg/L)": record.get("Request inputs", {}).get(
            "waterSolubilityMgPerL", "Not sent / unknown for imported output"
        ),
        "Cache policy": record.get("Cache policy", "Not retained"),
    }


def toxicity(records):
    rows = []
    for record in records:
        p = record["payload"]
        module = p.get("ecosar", {})
        if not isinstance(module, dict):
            continue
        alerts = module.get("alerts") or []
        for item in module.get("modelResults", []):
            unit = item.get("unit") or "mg/L"
            val = _number(item.get("concentration"))
            if unit not in ("mg/L", "mg/l") or not np.isfinite(val) or val <= 0:
                continue
            flags = item.get("flags") or []
            if isinstance(flags, str):
                flags = [flags]
            rows.append(
                _meta(record)
                | {
                    "ECOSAR class": item.get("qsarClass", ""),
                    "Organism": item.get("organism", ""),
                    "Duration": item.get("duration", ""),
                    "Endpoint": item.get("endpoint", ""),
                    "Concentration (mg/L)": val,
                    "Max log Kow": _number(item.get("maxLogKow")),
                    "Warnings": "; ".join(FLAGS.get(f, str(f)) for f in flags),
                    "Raw flags": json.dumps(flags),
                    "Model alerts": json.dumps(alerts, ensure_ascii=False),
                    "Import note": record.get("Import note", ""),
                    "EPI selected log Kow": _selected(p, "logKow").get("value"),
                    "EPI selected solubility (mg/L)": _selected(p, "waterSolubilityFromLogKow").get("value"),
                }
            )
    return pd.DataFrame(rows)


def properties(records):
    rows = []
    for record in records:
        p = record["payload"]
        for key, prop, unit in [
            ("logKow", "Log Kow", "dimensionless"),
            ("waterSolubilityFromLogKow", "Water solubility", "mg/L"),
            ("logKoc", "Log Koc", "dimensionless"),
            ("meltingPoint", "Melting point", "celsius"),
            ("boilingPoint", "Boiling point", "celsius"),
            ("vaporPressure", "Vapour pressure", "mmHg"),
            ("henrysLawConstant", "Henry's law constant", "atm-m3/mol"),
            ("logKoa", "Log Koa", "dimensionless"),
            ("atmosphericHalfLife", "Atmospheric half-life", "hours"),
        ]:
            module = p.get(key, {})
            if not isinstance(module, dict):
                continue
            observations = [
                ("Selected", module.get("selectedValue")),
                ("Estimated", module.get("estimatedValue")),
            ]
            observations += [("Packaged evidence", v) for v in module.get("experimentalValues", [])]
            for role, ob in observations:
                if not isinstance(ob, dict) or not np.isfinite(_number(ob.get("value"))):
                    continue
                rows.append(
                    _meta(record)
                    | {
                        "Property": prop,
                        "Value": float(ob["value"]),
                        "Units": ob.get("units") or unit,
                        "Role": role,
                        "Evidence type": ob.get("valueType", "Unspecified"),
                        "Model / source": ob.get("source", ""),
                        "Reference": "; ".join(
                            str(ob[k])
                            for k in ("author", "year", "reference", "method", "source")
                            if ob.get(k) is not None
                        ),
                    }
                )
        bcf = p.get("bioconcentration", {})
        if isinstance(bcf, dict):
            for key, prop, unit in [
                ("bioconcentrationFactor", "BCF", "L/kg"),
                ("logBioconcentrationFactor", "Log BCF", "dimensionless"),
                ("bioaccumulationFactor", "BAF", "L/kg"),
            ]:
                if np.isfinite(_number(bcf.get(key))):
                    rows.append(
                        _meta(record)
                        | {
                            "Property": prop,
                            "Value": float(bcf[key]),
                            "Units": unit,
                            "Role": "Estimated",
                            "Model / source": "BCFBAF",
                            "Reference": "EPI Web Suite BCFBAF; see raw model output",
                        }
                    )
            for key, prop, unit, role in [
                ("logBioaccumulationFactor", "Log BAF", "dimensionless", "Estimated"),
                ("biotransformationHalfLife", "Fish biotransformation half-life", "days", "Estimated"),
                ("experimentalBioconcentrationFactor", "BCF", "L/kg", "Packaged experimental"),
                (
                    "experimentalLogBioconcentrationFactor",
                    "Log BCF",
                    "dimensionless",
                    "Packaged experimental",
                ),
            ]:
                if np.isfinite(_number(bcf.get(key))):
                    rows.append(
                        _meta(record)
                        | {
                            "Property": prop,
                            "Value": float(bcf[key]),
                            "Units": unit,
                            "Role": role,
                            "Evidence type": "Predicted"
                            if role == "Estimated"
                            else "Packaged evidence (review)",
                            "Model / source": "BCFBAF",
                            "Reference": json.dumps(bcf.get("experimentalEvidence", {}))
                            if role != "Estimated"
                            else "EPI Web Suite BCFBAF",
                        }
                    )
            for item in bcf.get("arnotGobasBcfBafEstimates", []):
                title = str(item.get("title", "Arnot–Gobas estimate"))
                for key, label, unit in [
                    ("value", title.replace("Log ", ""), item.get("unit", "L/kg wet-wt")),
                    ("logValue", title, "dimensionless"),
                ]:
                    if np.isfinite(_number(item.get(key))):
                        rows.append(
                            _meta(record)
                            | {
                                "Property": label,
                                "Value": float(item[key]),
                                "Units": unit,
                                "Role": "Estimated",
                                "Model / source": "BCFBAF / Arnot–Gobas",
                                "Reference": "EPI Web Suite; trophic level and zero-biotransformation assumptions retained in property name",
                            }
                        )
        for module, key, prop, unit in [
            ("waterVolatilization", "riverHalfLifeHours", "Model-river volatilisation half-life", "hours"),
            ("waterVolatilization", "lakeHalfLifeHours", "Model-lake volatilisation half-life", "hours"),
            (
                "fishBiotransformationRate",
                "halfLifeDays",
                "Fish biotransformation half-life (detailed model)",
                "days",
            ),
        ]:
            value = _number((p.get(module) or {}).get(key))
            if np.isfinite(value):
                rows.append(
                    _meta(record)
                    | {
                        "Property": prop,
                        "Value": value,
                        "Units": unit,
                        "Role": "Estimated",
                        "Model / source": module,
                        "Reference": "EPI Web Suite; conditions and assumptions in raw module output",
                    }
                )
        bio = p.get("biodegradationRate", {})
        if isinstance(bio, dict):
            for model in bio.get("models", []):
                val = _number(model.get("calculatedValue", model.get("nativeValue")))
                if np.isfinite(val):
                    rows.append(
                        _meta(record)
                        | {
                            "Property": model.get("shortName", "BIOWIN"),
                            "Value": val,
                            "Units": "model score",
                            "Role": "Estimated",
                            "Model / source": model.get("name", ""),
                            "Reference": model.get("interpretation", ""),
                        }
                    )
    return pd.DataFrame(rows)


def import_json(data, base):
    """Our evidence bundle or a canonical EPI aggregate result; attach by verified structure."""
    doc = json.loads(data)
    items = doc if isinstance(doc, list) else [doc]
    records = []
    for item in items:
        source = item.get("payload", item)
        for _, row in base.iterrows():
            try:
                rec = envelope(
                    source,
                    row,
                    item.get("Source URL", ""),
                    item.get("API version", "Unspecified"),
                    item.get("Accessed (UTC)"),
                )
            except ValueError:
                continue
            if item.get("Compound") and item["Compound"] != row["Compound"]:
                continue
            if item.get("Cache policy"):
                rec["Cache policy"] = str(item["Cache policy"])
            records.append(rec)
    if not records:
        raise ValueError("No uploaded EPI structures match the current compounds.")
    return records


def import_csv(data, base):
    """Read ECOSAR CSV exported by EPI Web Suite, retaining original flags and class rows."""
    frame = pd.read_csv(io.StringIO(data.decode("utf-8-sig"))).fillna("")
    required = {"SMILES", "QSAR Class", "Organism", "Duration", "Endpoint", "Concentration (mg/L)"}
    if not required <= set(frame):
        raise ValueError(
            "Use the EPI Web Suite ECOSAR CSV export, with columns: " + ", ".join(sorted(required))
        )
    records = []
    for smiles, group in frame.groupby("SMILES", sort=False):
        if not smiles:
            continue
        payload = {
            "chemicalProperties": {"smiles": smiles, "cas": str(group.iloc[0].get("CAS", ""))},
            "ecosar": {"modelResults": []},
            "logKow": {"selectedValue": {}},
            "waterSolubilityFromLogKow": {"selectedValue": {}},
        }
        for column, key in [
            ("Selected Log Kow", "logKow"),
            ("Selected Water Solubility", "waterSolubilityFromLogKow"),
        ]:
            value = _number(group.iloc[0].get(column))
            if np.isfinite(value):
                payload[key]["selectedValue"] = {"value": value, "valueType": "UNSPECIFIED (CSV import)"}
        for _, r in group.iterrows():
            flags = str(r.get("Flags", "")).strip()
            try:
                parsed = (
                    json.loads(flags)
                    if flags.startswith("[")
                    else [s.strip() for s in flags.split(",") if s.strip()]
                )
            except ValueError:
                parsed = [flags]
            payload["ecosar"]["modelResults"].append(
                {
                    "qsarClass": r["QSAR Class"],
                    "organism": r["Organism"],
                    "duration": r["Duration"],
                    "endpoint": r["Endpoint"],
                    "concentration": r["Concentration (mg/L)"],
                    "maxLogKow": r.get("Max Log Kow"),
                    "flags": parsed,
                }
            )
        for _, row in base.iterrows():
            try:
                rec = envelope(payload, row)
            except ValueError:
                continue
            rec["Import note"] = (
                "ECOSAR CSV import; retrieval date/version and full EPI inputs unavailable. Timestamp is import time."
            )
            records.append(rec)
    if not records or toxicity(records).empty:
        raise ValueError("No valid ECOSAR rows with matching chemical structures were found.")
    return records


def inputs_table(records):
    rows = []
    for record in records:
        row = _meta(record)
        params = record.get("Request inputs", {})
        p = record["payload"]
        row.update(
            {
                "Requested CAS": params.get("cas", ""),
                "Requested SMILES": params.get("smiles", ""),
                "Selected log Kow": _selected(p, "logKow").get("value"),
                "Selected water solubility (mg/L)": _selected(p, "waterSolubilityFromLogKow").get("value"),
                "Property overrides": "Yes"
                if any(k in params for k in ("logKow", "waterSolubilityMgPerL"))
                else "No"
                if params
                else "Unknown",
                "Input modules": params.get("modules", "Unknown"),
            }
        )
        rows.append(row)
    return pd.DataFrame(rows)


def compare_results(current_records, reference_records):
    """Compare source-returned values only; never recalibrate them to a screenshot."""
    keys = ["Compound", "ECOSAR class", "Organism", "Duration", "Endpoint"]
    left, right = toxicity(current_records), toxicity(reference_records)
    if left.empty or right.empty:
        raise ValueError("Both sets need usable ECOSAR results.")
    if left.duplicated(keys).any() or right.duplicated(keys).any():
        raise ValueError(
            "More than one record has the same compound/class/organism/duration/endpoint. Select one source run before comparing."
        )
    result = (
        left[keys + ["Concentration (mg/L)"]]
        .rename(columns={"Concentration (mg/L)": "Current (mg/L)"})
        .merge(
            right[keys + ["Concentration (mg/L)"]].rename(
                columns={"Concentration (mg/L)": "Reference (mg/L)"}
            ),
            on=keys,
            how="outer",
            validate="one_to_one",
        )
    )
    result["Difference (mg/L)"] = result["Current (mg/L)"] - result["Reference (mg/L)"]
    result["Difference (% of reference)"] = 100 * result["Difference (mg/L)"] / result["Reference (mg/L)"]
    result["Comparison"] = np.where(
        result["Current (mg/L)"].isna(),
        "Missing in current",
        np.where(result["Reference (mg/L)"].isna(), "Missing in reference", "Compared"),
    )
    return result
