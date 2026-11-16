"""Source-labelled effect concentrations, with separate organism/target and assay contexts."""

import hashlib
import json
import re
from datetime import datetime, timezone
import numpy as np
import pandas as pd

GROUPS = ["Fish", "Daphnia", "Green algae", "Cyanobacteria", "AR", "ER"]
FIELDS = [
    "Compound",
    "Group",
    "Endpoint",
    "Value",
    "Units",
    "Qualifier",
    "Species / strain",
    "Duration (h)",
    "Assay mode",
    "Receptor subtype",
    "Evidence type",
    "Source",
    "Reference",
    "Source URL",
    "Applicability / warnings",
    "Notes",
    "Evidence level",
    "Country / region",
    "Study reliability",
    "Test guideline",
    "Original study reference",
]
MOLAR = {"M": 1.0, "mM": 1e-3, "µM": 1e-6, "uM": 1e-6, "nM": 1e-9, "pM": 1e-12}
MASS = {"mg/L": 1.0, "µg/L": 1e-3, "ug/L": 1e-3, "ng/L": 1e-6}


def parsed_endpoint(text):
    m = re.fullmatch(r"(EC|LC|IC|AC|ErC|EyC)(10|50)", str(text).strip(), re.I)
    if not m:
        raise ValueError("Use EC10/EC50, LC10/LC50, IC10/IC50, AC10/AC50, ErC10/ErC50 or EyC10/EyC50.")
    prefix = {"ec": "EC", "lc": "LC", "ic": "IC", "ac": "AC", "erc": "ErC", "eyc": "EyC"}[m[1].lower()]
    return prefix + str(m[2]), prefix, int(m[2])


def normalised(value, unit, group, mw):
    value = float(value)
    if not np.isfinite(value):
        raise ValueError("Concentrations must be finite.")
    unit = str(unit).strip().replace("μ", "µ")
    unit = {
        "mol/L": "M",
        "mmol/L": "mM",
        "µmol/L": "µM",
        "umol/L": "µM",
        "nmol/L": "nM",
        "pmol/L": "pM",
        "mg/l": "mg/L",
        "µg/l": "µg/L",
        "ng/l": "ng/L",
    }.get(unit, unit)
    if unit == "pEC50":
        if not -100 < value < 100:
            raise ValueError("pEC50 is outside the supported numeric range.")
        mol = 10.0 ** (-value)
        return (mol * 1e9, "nM") if group in ("AR", "ER") else (mol * mw * 1000, "mg/L")
    if value <= 0:
        raise ValueError("Concentrations must be positive; keep non-detects as qualified evidence.")
    if group in ("AR", "ER"):
        if unit in MOLAR:
            return value * MOLAR[unit] * 1e9, "nM"
        if unit in MASS:
            return value * MASS[unit] / (mw * 1000) * 1e9, "nM"
    else:
        if unit in MASS:
            return value * MASS[unit], "mg/L"
        if unit in MOLAR:
            return value * MOLAR[unit] * mw * 1000, "mg/L"
    raise ValueError("Unsupported units. Use mg/L, µg/L, ng/L, M, mM, µM, nM, pM or pEC50.")


def import_rows(frame, base):
    required = {"Compound", "Group", "Endpoint", "Value", "Units"}
    if not required <= set(frame):
        raise ValueError("Endpoint CSV needs: " + ", ".join(sorted(required)))
    if base["Compound"].astype(str).str.casefold().duplicated().any():
        raise ValueError("Use unique compound names before adding endpoint evidence.")
    by_name = {str(r["Compound"]).casefold(): r for _, r in base.iterrows()}
    records = []
    clean = frame.dropna(subset=["Compound", "Group", "Endpoint", "Value"])
    if clean.empty:
        raise ValueError("Enter at least one endpoint record.")
    for _, entry in clean.iterrows():
        r = {k: ("" if pd.isna(v) else v) for k, v in entry.items()}
        name = str(r["Compound"]).strip().casefold()
        if name not in by_name:
            raise ValueError(f"{r['Compound']}: compound must match the current compound list.")
        row = by_name[name]
        group = str(r["Group"]).strip()
        if any(r.get(k) not in ("", None) for k in ("MinValue", "MaxValue", "Lower value", "Upper value")):
            raise ValueError(
                "Range results cannot be imported as exact endpoint points. Retain them in the original source-evidence table."
            )
        aliases = {
            "cyano": "Cyanobacteria",
            "cyano bacteria": "Cyanobacteria",
            "cyanobacteria": "Cyanobacteria",
            "cyanobacterium": "Cyanobacteria",
            "fish": "Fish",
            "daphnia": "Daphnia",
            "daphnid": "Daphnia",
            "green algae": "Green algae",
            "ar": "AR",
            "er": "ER",
        }
        group = aliases.get(group.lower(), group)
        if group not in GROUPS:
            raise ValueError("Choose Fish, Daphnia, Green algae, Cyanobacteria, AR or ER.")
        subtype = str(r.get("Receptor subtype") or "").strip().upper()
        mode = str(r.get("Assay mode") or "").strip()
        if (group == "AR" and subtype.startswith("ER")) or (group == "ER" and subtype == "AR"):
            raise ValueError("The receptor subtype conflicts with the AR/ER target group.")
        if group in ("AR", "ER") and mode == "Growth inhibition":
            raise ValueError("Choose a receptor assay mode for AR/ER, not a cyanobacteria growth endpoint.")
        endpoint, prefix, level = parsed_endpoint(r["Endpoint"])
        if group in ("AR", "ER") and prefix in ("LC", "ErC", "EyC"):
            raise ValueError(
                "Receptor activity needs an EC, IC or AC endpoint, not a lethality/growth endpoint."
            )
        if str(r["Units"]).strip() == "pEC50" and endpoint != "EC50":
            raise ValueError("pEC50 units can only represent EC50.")
        value, unit = normalised(r["Value"], r["Units"], group, float(row["Molecular weight (g/mol)"]))
        qualifier = str(r.get("Qualifier") or "=")
        if qualifier not in ("=", "<", ">", "<=", ">="):
            raise ValueError("Qualifier must be =, <, >, <= or >=.")
        q = (
            {"<": ">", ">": "<", "<=": ">=", ">=": "<="}.get(qualifier, qualifier)
            if str(r["Units"]).strip() == "pEC50"
            else qualifier
        )
        source = str(r.get("Source") or "User-linked evidence")
        reference = str(r.get("Reference") or "").strip()
        url = str(r.get("Source URL") or "").strip()
        if not reference and not url:
            raise ValueError("Supply a study/sample reference or a source record URL.")
        if url and not url.startswith("https://"):
            raise ValueError("Source record links must use https://.")
        duration = r.get("Duration (h)")
        if duration not in ("", None) and (not np.isfinite(float(duration)) or float(duration) <= 0):
            raise ValueError("Exposure duration must be positive hours.")
        record = {k: r.get(k, "") for k in FIELDS}
        record.update(
            {
                "Compound": str(row["Compound"]),
                "SMILES": str(row["SMILES"]),
                "Group": group,
                "Endpoint": endpoint,
                "Measure": prefix,
                "Effect level (%)": level,
                "Value": float(r["Value"]),
                "Qualifier": qualifier,
                "Concentration": value,
                "Concentration units": unit,
                "Normalised qualifier": q,
                "Source": source,
                "Warnings": str(r.get("Applicability / warnings") or ""),
                "Evidence type": str(r.get("Evidence type") or "Unspecified"),
                "Accessed (UTC)": str(
                    r.get("Accessed (UTC)") or datetime.now(timezone.utc).isoformat(timespec="seconds")
                ),
                "Duration (h)": float(duration) if duration not in ("", None) else None,
            }
        )
        stable = {k: v for k, v in record.items() if k not in ("Accessed (UTC)", "Record ID")}
        record["Record ID"] = hashlib.sha256(
            json.dumps(stable, sort_keys=True, ensure_ascii=False).encode()
        ).hexdigest()[:20]
        records.append(record)
    return records


def merge(existing, new):
    rows = {r["Record ID"]: r for r in existing}
    for r in new:
        rows[r["Record ID"]] = r
    return list(rows.values())


def current(records, base):
    names = {(str(r["Compound"]), str(r["SMILES"])) for _, r in base.iterrows()}
    return [r for r in records if (r.get("Compound"), r.get("SMILES")) in names]


def local_rows(results):
    rows = []
    for _, r in results.iterrows():
        for group, endpoint, field, duration in [
            ("Fish", "LC50", "Fish 96 h LC50", 96),
            ("Daphnia", "EC50", "Daphnia 48 h EC50", 48),
            ("Green algae", "EC50", "Algae 72 h EC50", 72),
        ]:
            value = r.get(field + " (mg/L)")
            if pd.isna(value):
                continue
            measured = r.get(field + " measured (mg/L)")
            measured = pd.notna(measured) and float(measured) > 0
            ep, prefix, level = parsed_endpoint(endpoint)
            rows.append(
                {
                    "Compound": r["Compound"],
                    "Group": group,
                    "Endpoint": ep,
                    "Measure": prefix,
                    "Effect level (%)": level,
                    "Concentration": float(value),
                    "Concentration units": "mg/L",
                    "Normalised qualifier": "=",
                    "Duration (h)": duration,
                    "Species / strain": "",
                    "Assay mode": "",
                    "Receptor subtype": "",
                    "Evidence type": "User-entered measured endpoint"
                    if measured
                    else "Predicted (local baseline)",
                    "Source": "Local table",
                    "Model / class": field,
                    "Reference": r.get(field + " measured (mg/L) source", r.get("Sources", "")),
                    "Source URL": "",
                    "Warnings": r.get("Flags", ""),
                }
            )
    return pd.DataFrame(rows)


def epi_rows(records):
    from jilfema import episuite

    frame = episuite.toxicity(records)
    rows = []
    for _, r in frame.iterrows():
        organism = str(r["Organism"]).lower()
        group = (
            "Fish"
            if organism == "fish"
            else "Daphnia"
            if organism in ("daphnia", "daphnid")
            else "Green algae"
            if organism == "green algae"
            else None
        )
        if group is None:
            continue  # marine, earthworm and unspecified groups are not recast as freshwater organisms
        try:
            ep, prefix, level = parsed_endpoint(r["Endpoint"])
        except ValueError:
            continue
        duration = re.fullmatch(r"(\d+(?:\.\d+)?)[- ]?(hr|h|day)", str(r.get("Duration", "")), re.I)
        hours = float(duration[1]) * (24 if duration[2].lower() == "day" else 1) if duration else None
        rows.append(
            dict(r)
            | {
                "Duration (h)": hours,
                "Group": group,
                "Endpoint": ep,
                "Measure": prefix,
                "Effect level (%)": level,
                "Concentration": r["Concentration (mg/L)"],
                "Concentration units": "mg/L",
                "Normalised qualifier": "=",
                "Species / strain": r["Organism"],
                "Source": "EPI Web Suite / ECOSAR",
                "Model / class": r["ECOSAR class"],
            }
        )
    return pd.DataFrame(rows)


def combined(base, local, extra, epi=None):
    frames = [local_rows(local), pd.DataFrame(current(extra, base))]
    if epi:
        frames.append(epi_rows(epi))
    frames = [f for f in frames if not f.empty]
    if not frames:
        return pd.DataFrame()
    out = pd.concat(frames, ignore_index=True, sort=False)
    for c in out:
        if c in ("Value", "Concentration", "Duration (h)", "Effect level (%)"):
            out[c] = pd.to_numeric(out[c], errors="coerce")
        elif not pd.api.types.is_numeric_dtype(out[c]):
            out[c] = out[c].fillna("")
    return out


def filtered(table, compounds, groups, levels, measures):
    if table.empty:
        return table
    return table[
        table.Compound.isin(compounds)
        & table.Group.isin(groups)
        & table["Effect level (%)"].isin(levels)
        & table.Measure.isin(measures)
    ].copy()


def toolbox_entry(record, base, group, endpoint, species="", duration=None, mode="Unspecified", target=""):
    original = re.search(
        r"(?<![A-Za-z])(ErC|EyC|EC|LC|IC|AC)(\d+)(?!\d)", str(record.get("Endpoint", "")), re.I
    )
    if original and (original[1] + original[2]).casefold() != str(endpoint).casefold():
        raise ValueError("Keep the original source endpoint; EC10/EC50 and LC/EC/IC/AC cannot be relabelled.")
    if record.get("Kind") not in ("Database", "QSAR prediction"):
        raise ValueError("Choose an endpoint record, not a general property calculator.")
    if any(pd.notna(record.get(k)) and str(record.get(k, "")).strip() for k in ("MinValue", "MaxValue")):
        raise ValueError("This Toolbox record is a range; it cannot be charted as an exact point.")
    ref = (
        "OECD QSAR Toolbox; "
        + str(record.get("Source URL", ""))
        + "; original metadata: "
        + str(record.get("MetaData", ""))
        + "; object/study reference: "
        + str(record.get("Reference", ""))
    )
    entry = {
        "Compound": record["Compound"],
        "Group": group,
        "Endpoint": endpoint,
        "Value": record["Value"],
        "Units": record["Unit"],
        "Qualifier": record.get("Qualifier") or "=",
        "Species / strain": species,
        "Duration (h)": duration,
        "Assay mode": mode,
        "Receptor subtype": target,
        "Evidence type": "Predicted"
        if record["Kind"] == "QSAR prediction"
        else "Unspecified (review Toolbox DataType)",
        "Source": "OECD QSAR Toolbox",
        "Reference": ref,
        "Applicability / warnings": "Domain: "
        + str(record.get("Domain check", ""))
        + " "
        + str(record.get("DomainExplain", "")),
        "Notes": "Original endpoint: "
        + str(record.get("Endpoint", ""))
        + "; Domain: "
        + str(record.get("Domain check", ""))
        + "; DataType: "
        + str(record.get("DataType", "")),
    }
    return import_rows(pd.DataFrame([entry]), base)
