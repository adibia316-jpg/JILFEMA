"""Per-property source evidence. Preferred-provider retrieval first; fallbacks fill gaps.

One compound can have many values/references per parameter. A selected value is
explicit; conflicting observations are never averaged. Numeric inputs use declared
canonical units; bounds and incompatible identities remain evidence, not point inputs.
"""

import hashlib
import json
from datetime import datetime, timezone
import numpy as np
import pandas as pd

LEDGER = "Property evidence"
SUMMARY = "Property sources"
UNITS = {
    "Log Kow": "dimensionless",
    "Water solubility (mol/L)": "mol/L",
    "pKa (acid)": "dimensionless",
    "pKa (base)": "dimensionless",
    "Quantifier ion (m/z)": "m/z",
    "Qualifier ion (m/z)": "m/z",
    "Fish 96 h LC50 measured (mg/L)": "mg/L",
    "Daphnia 48 h EC50 measured (mg/L)": "mg/L",
    "Algae 72 h EC50 measured (mg/L)": "mg/L",
}
BASE_FIELDS = ["Log Kow", "Water solubility (mol/L)", "pKa (acid)", "pKa (base)"]


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def finite(v):
    try:
        return np.isfinite(float(v))
    except (ValueError, TypeError):
        return False


def records(value):
    if isinstance(value, list):
        return [dict(r) for r in value]
    if isinstance(value, str) and value.strip():
        try:
            data = json.loads(value)
            if isinstance(data, list):
                return [dict(r) for r in data if isinstance(r, dict)]
        except (ValueError, TypeError):
            pass
    return []


def evidence(
    compound,
    prop,
    value,
    source,
    *,
    unit=None,
    kind="Reported (review)",
    url="",
    reference="",
    identifier="",
    details="",
    model="",
    qualifier="=",
    pinned=False,
    identity_review=False,
):
    if not finite(value):
        raise ValueError("A finite numeric value is required for property evidence.")
    unit = unit if unit is not None else UNITS.get(prop, "")
    record = {
        "Compound": str(compound),
        "Property": str(prop),
        "Value": float(value),
        "Units": unit,
        "Provider": source,
        "Evidence type": kind,
        "Record URL": url,
        "Reference": reference,
        "Record ID": str(identifier),
        "Conditions / original text": details,
        "Model / version": model,
        "Qualifier": qualifier or "=",
        "Accessed (UTC)": now(),
        "Pinned": bool(pinned),
        "Identity review required": bool(identity_review),
        "Selected": False,
    }
    stable = {k: v for k, v in record.items() if k not in ("Accessed (UTC)", "Selected", "Pinned")}
    record["Evidence ID"] = hashlib.sha256(
        json.dumps(stable, sort_keys=True, ensure_ascii=False).encode()
    ).hexdigest()[:20]
    return record


def seed(row):
    ledger = records(row.get(LEDGER))
    if ledger:
        return ledger
    for prop, unit in UNITS.items():
        if not finite(row.get(prop)):
            continue
        model = {
            "Log Kow": "Wildman–Crippen",
            "Water solubility (mol/L)": "ESOL",
            "pKa (acid)": "Functional-group pKa estimate",
            "pKa (base)": "Functional-group pKa estimate",
        }.get(prop, "")
        fragment = prop in ("Quantifier ion (m/z)", "Qualifier ion (m/z)")
        source = (
            str(row.get("Fragment source", "JILFEMA local estimate"))
            if fragment
            else "JILFEMA local estimate"
        )
        kind = "Predicted" if model or source.startswith("predicted") else "User-entered / existing"
        if "measured (mg/L)" in prop:
            source, kind = "User-entered / existing", "User-entered / existing"
        r = evidence(
            row["Compound"],
            prop,
            row[prop],
            source,
            unit=unit,
            kind=kind,
            model=model,
            reference=model + "; see JILFEMA method notes"
            if model
            else "Existing value; detailed reference not supplied",
            pinned=kind == "User-entered / existing",
        )
        r["Selected"] = True
        ledger.append(r)
    return ledger


def add(ledger, new):
    indexed = {r["Evidence ID"]: r for r in ledger}
    for r in new:
        old = indexed.get(r["Evidence ID"])
        if old is None:
            ledger.append(r)
            indexed[r["Evidence ID"]] = r
        elif r.get("Selected"):
            old.update({"Selected": True, "Pinned": r.get("Pinned", False)})
    return ledger


def apply(row, ledger):
    """Apply explicit choices and produce a compact, parameter-specific reference summary."""
    from jilfema.ms import props

    row = dict(row)
    parts = []
    for prop in dict.fromkeys(r["Property"] for r in ledger):
        chosen = [r for r in ledger if r["Property"] == prop and r.get("Selected")]
        if not chosen:
            continue
        if prop not in UNITS:
            raise ValueError(f"{prop}: reference-only parameter; no calculation input is defined.")
        if any(r.get("Qualifier", "=") != "=" or r.get("Identity review required") for r in chosen):
            raise ValueError(f"{prop}: bounds or identity mismatches cannot be applied as exact inputs.")
        values = {float(r["Value"]) for r in chosen}
        if len(values) != 1:
            raise ValueError(f"{prop}: select one value; multiple references for the same value are allowed.")
        if any(r.get("Units") != UNITS[prop] for r in chosen):
            raise ValueError(f"{prop}: normalize units to {UNITS[prop]} before applying.")
        if "measured (mg/L)" in prop and any(r["Evidence type"] == "Predicted" for r in chosen):
            raise ValueError(f"{prop}: predicted results cannot be entered as measured toxicity.")
        value = values.pop()
        row[prop] = value
        refs = list(
            dict.fromkeys(
                f"{r['Provider']} ({r['Evidence type']})"
                + (f" · {r['Record URL']}" if r.get("Record URL") else "")
                + (f" · {r['Reference']}" if r.get("Reference") else "")
                for r in chosen
            )
        )
        parts.append(f"{prop} = {value:g} {UNITS[prop]}: " + " | ".join(refs))
        row[prop + " source"] = " | ".join(refs)
    # Preserve identity and mass notes; active property attribution comes from the ledger.
    original = row.get("Property identity notes", row.get("Sources", ""))
    identity = [
        p.strip()
        for p in str(original).split(";")
        if not any(w in p.lower() for w in ("log kow:", "solubility:", "pka:", "selected property"))
    ]
    row["Property identity notes"] = "; ".join(dict.fromkeys(identity))
    row[SUMMARY] = "; ".join(parts)
    row[LEDGER] = json.dumps(ledger, ensure_ascii=False, allow_nan=False)
    row["Sources"] = "; ".join(dict.fromkeys(identity)) + "; Selected property evidence: " + row[SUMMARY]
    return props.finish(row)


def choose(ledger, preferred="PubChem"):
    """Use the preferred provider where present; other providers only fill its gaps."""
    for prop in dict.fromkeys(r["Property"] for r in ledger):
        group = [r for r in ledger if r["Property"] == prop]
        if prop not in UNITS:
            for r in group:
                r["Selected"] = False
            continue
        pinned = [r for r in group if r.get("Selected") and r.get("Pinned")]
        if pinned:
            continue
        candidates = [
            r for r in group if r.get("Qualifier", "=") == "=" and not r.get("Identity review required")
        ]
        providers = [preferred] + [s for s in ("PubChem", "CompTox") if s != preferred]
        picked = None
        for source in providers:
            available = [r for r in candidates if r["Provider"] == source]
            if available:
                # Within one provider, prefer its reported experimental observation over a prediction.
                available.sort(key=lambda r: r["Evidence type"] == "Predicted")
                picked = available[0]
                break
        if picked is None:
            picked = next((r for r in candidates if r.get("Selected")), None)
        if picked:
            for r in group:
                r["Selected"] = (
                    r["Provider"] == picked["Provider"]
                    and r["Value"] == picked["Value"]
                    and r.get("Units") == picked.get("Units")
                    and r.get("Evidence type") == picked.get("Evidence type")
                    and r.get("Qualifier", "=") == "="
                    and not r.get("Identity review required")
                )
    return ledger


def _pubchem(row, data):
    out = []
    cid = data.get("CID", "")
    url = data.get("Link") or f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"
    items = data.get("Property observations") or []
    if not items:
        items = [
            {"Property": p, "Value": data[p]}
            for p in ("Log Kow", "Water solubility (mol/L)")
            if finite(data.get(p))
        ]
        items += [{"Property": "pKa", "Value": v} for v in data.get("pKa values", []) if finite(v)]
    sites = row.get("_sites") or []
    acid = any(s[0] == "acid" for s in sites)
    base = any(s[0] == "base" for s in sites)
    pk = [float(r["Value"]) for r in items if r["Property"] == "pKa"]
    for item in items:
        prop = item["Property"]
        if prop == "pKa":
            import re

            text = item.get("Conditions / original text", "").lower()
            if re.search(r"acidic\s*pka|pka\s*\(acid\)", text):
                prop = "pKa (acid)"
            elif re.search(r"basic\s*pka|pka\s*\(base\)", text):
                prop = "pKa (base)"
            elif len(set(pk)) == 1 and acid != base:
                prop = "pKa (acid)" if acid else "pKa (base)"
                item = dict(item)
                item["Conditions / original text"] = (
                    item.get("Conditions / original text", "")
                    + "; site assignment inferred from the single modeled acid/base class; verify source."
                )
            else:
                prop = "pKa (unassigned; reference only)"
        if not finite(item.get("Value")):
            continue
        out.append(
            evidence(
                row["Compound"],
                prop,
                item["Value"],
                "PubChem",
                unit=UNITS.get(prop, "dimensionless"),
                kind=item.get("Evidence type", "Reported (review)"),
                url=item.get("Record URL") or url,
                reference=item.get("Reference") or f"PubChem CID {cid}",
                identifier=str(cid),
                details=item.get("Conditions / original text", ""),
                qualifier=item.get("Qualifier", "="),
            )
        )
    return out


def _comptox(row, data):
    out = []
    sid = data.get("DTXSID", "")
    url = (
        f"https://comptox.epa.gov/dashboard/chemical/details/{sid}"
        if sid
        else "https://comptox.epa.gov/dashboard/"
    )
    old = str(row.get("CAS No") or "").strip()
    new = str(data.get("CAS") or "").strip()
    from jilfema.ms.props import cas_ok

    mismatch = bool(cas_ok(old) and cas_ok(new) and old != new)
    if row.get("InChIKey") and data.get("SMILES"):
        try:
            from rdkit import Chem

            mol = Chem.MolFromSmiles(data["SMILES"])
            if mol is not None and Chem.MolToInchiKey(mol) != row["InChIKey"]:
                mismatch = True
        except ImportError:
            pass
    items = data.get("Property observations") or [
        {
            "Property": p,
            "Value": data[p],
            "Evidence type": "Experimental (reported)"
            if "experimental" in data.get(p + " source", "")
            else "Predicted",
        }
        for p in BASE_FIELDS
        if finite(data.get(p))
    ]
    for item in items:
        if item["Property"] not in UNITS or not finite(item.get("Value")):
            continue
        out.append(
            evidence(
                row["Compound"],
                item["Property"],
                item["Value"],
                "CompTox",
                kind=item.get("Evidence type", "Reported (review)"),
                url=item.get("Record URL") or url,
                identifier=sid,
                reference=f"CompTox {sid}; {url}; " + item.get("Reference", ""),
                model=item.get("Model / version", ""),
                details=item.get("Conditions / original text", ""),
                qualifier=item.get("Qualifier", "="),
                identity_review=mismatch,
            )
        )
    return out


def enrich(
    table, ph=6.5, fragments=True, opener=None, progress=None, preferred="PubChem", alternatives=False
):
    from jilfema import online
    from jilfema.ms import props

    if preferred not in ("PubChem", "CompTox"):
        raise ValueError("Choose PubChem or CompTox as the automated preferred source.")
    rows = []
    messages = []
    order = [preferred] + [s for s in ("PubChem", "CompTox") if s != preferred]
    for k, (_, original) in enumerate(table.iterrows()):
        row = dict(original)
        ledger = seed(row)
        name = str(row["Compound"]).split(" (")[0]
        if progress:
            progress((k + 1) / max(len(table), 1), name)
        required = ["Log Kow", "Water solubility (mol/L)"]
        sites = row.get("_sites") or []
        required += [
            p
            for kind, p in [("acid", "pKa (acid)"), ("base", "pKa (base)")]
            if any(s[0] == kind for s in sites)
        ]
        for provider in order:
            primary_available = {
                r["Property"]
                for r in ledger
                if r["Provider"] == preferred
                and r.get("Qualifier", "=") == "="
                and not r.get("Identity review required")
            }
            if provider != preferred and not alternatives and set(required) <= primary_available:
                break
            if provider == "CompTox" and not online.settings().get("comptox_key"):
                if provider == preferred:
                    messages.append(
                        f"{name}: preferred CompTox needs an API key; trying available fallback sources."
                    )
                continue
            try:
                if provider == "PubChem":
                    ik = row.get("InChIKey")
                    data = (
                        online.pubchem_details(
                            inchikey=ik, mw=row.get("Molecular weight (g/mol)"), opener=opener
                        )
                        if ik
                        else {}
                    )
                    if not data:
                        data = online.pubchem_details(
                            name=name, mw=row.get("Molecular weight (g/mol)"), opener=opener
                        )
                    entries = _pubchem(row, data)
                    messages.extend(f"{name}: PubChem — {m}" for m in data.get("Warnings", []))
                    for key, target in [("CAS", "CAS No"), ("Category/Use", "Category/Use")]:
                        if data.get(key) and not str(row.get(target) or "").strip():
                            row[target] = data[key]
                else:
                    query = row.get("CAS No") if props.cas_ok(str(row.get("CAS No") or "")) else name
                    data = online.comptox_properties(query, opener=opener)
                    entries = _comptox(row, data)
                    messages.extend(f"{name}: CompTox — {m}" for m in data.get("Warnings", []))
                if any(r.get("Identity review required") for r in entries):
                    messages.append(
                        f"{name}: {provider} identity differs from the displayed compound; values retained for review, not applied."
                    )
                ledger = add(ledger, entries)
            except Exception as exc:
                messages.append(f"{name}: {provider} — {exc}")
        ledger = choose(ledger, preferred)
        if fragments and str(row.get("Fragment source", "")).startswith("predicted"):
            try:
                negative = str(row.get("ESI", "+")).startswith("−")
                fr = online.massbank_fragments(
                    row["Chemical formula"],
                    row["Exact mass [M-H]-"] if negative else row["Exact mass [M+H]+"],
                    "NEGATIVE" if negative else "POSITIVE",
                    name=name,
                    opener=opener,
                )
                if fr:
                    for prop, value in zip(("Quantifier ion (m/z)", "Qualifier ion (m/z)"), fr[:2]):
                        entry = evidence(
                            row["Compound"],
                            prop,
                            value,
                            "MassBank",
                            kind="Spectral library",
                            identifier=fr[2],
                            url=f"https://massbank.eu/MassBank-api/records/{fr[2]}",
                            reference=f"MassBank {fr[2]}",
                        )
                        for old in ledger:
                            if old["Property"] == prop:
                                old["Selected"] = False
                        entry["Selected"] = True
                        ledger = add(ledger, [entry])
                    row["Fragment source"] = f"MassBank {fr[2]} (two most intense fragments)"
            except Exception as exc:
                messages.append(f"{name}: MassBank — {exc}")
        unresolved = [
            prop
            for prop in required
            if not any(
                r["Property"] == prop
                and r.get("Selected")
                and (r.get("Pinned") or r["Provider"] in ("PubChem", "CompTox"))
                for r in ledger
            )
        ]
        if unresolved:
            messages.append(
                f"{name}: no usable external value for {', '.join(unresolved)}; existing/local values retained with their source labels."
            )
        rows.append(props.finish(apply(row, ledger), ph))
    return pd.DataFrame(rows), messages


def normalized(prop, value, unit, mw):
    value = float(str(value).strip().replace(",", "."))
    if not np.isfinite(value):
        raise ValueError("Property values must be finite.")
    canonical = UNITS.get(prop)
    u = str(unit).strip().lower().replace("µ", "u").replace("μ", "u").replace(" ", "")
    if canonical in ("mol/L", "mg/L") and u.startswith("log10"):
        if abs(value) > 300:
            raise ValueError("Log concentration is outside the supported numeric range.")
        value = 10.0**value
        u = u[5:].strip("()")
    if canonical in ("mol/L", "mg/L", "m/z") and value <= 0:
        raise ValueError(
            "Concentrations and ion masses must be positive; retain non-detects as qualified evidence."
        )
    if canonical == "dimensionless":
        if u not in (
            "",
            "dimensionless",
            "unitless",
            "1",
            "log",
            "log unit",
            "logunit",
            "logunits",
            "log10",
            "pka",
        ):
            raise ValueError(f"{prop} requires dimensionless units.")
        return value
    if canonical == "m/z":
        if u not in ("m/z", "mz", "da"):
            raise ValueError("Ion masses require m/z units.")
        return value
    mol = {
        "mol/l": 1.0,
        "m": 1.0,
        "mmol/l": 1e-3,
        "mm": 1e-3,
        "umol/l": 1e-6,
        "um": 1e-6,
        "nmol/l": 1e-9,
        "nm": 1e-9,
    }
    mass = {"g/l": 1.0, "mg/l": 1e-3, "ug/l": 1e-6, "ug/ml": 1e-3, "mg/ml": 1.0, "g/ml": 1000.0}
    if canonical == "mol/L":
        if u in mol:
            return value * mol[u]
        if u in mass and finite(mw) and float(mw) > 0:
            return value * mass[u] / float(mw)
    if canonical == "mg/L":
        if u in mass:
            return value * mass[u] * 1000
        if u in mol and finite(mw) and float(mw) > 0:
            return value * mol[u] * float(mw) * 1000
    raise ValueError(f"Unsupported units {unit!r} for {prop}.")


def import_evidence(table, frame):
    """Import referenced values. Exact compound names, explicit units, no fuzzy matching."""
    required = {"Compound", "Property", "Value", "Units", "Provider", "Record URL"}
    if not required <= set(frame):
        raise ValueError("Evidence CSV needs: " + ", ".join(sorted(required)))
    rows = [dict(r) for _, r in table.iterrows()]
    known = {str(r["Compound"]).casefold(): r for r in rows}
    pending = {}
    clean = frame.dropna(subset=["Compound", "Property", "Value"])
    if clean.empty:
        raise ValueError("Enter at least one referenced property value.")
    for _, r in clean.iterrows():
        r = r.fillna("")
        name = str(r["Compound"]).strip().casefold()
        if name not in known:
            raise ValueError(f"Compound {r['Compound']!r} does not match a displayed compound.")
        row = known[name]
        prop = str(r["Property"]).strip()
        if not prop:
            raise ValueError("Supply a parameter name.")
        url = str(r.get("Record URL") or "").strip()
        if url and not url.startswith("https://"):
            raise ValueError("Reference record links must use https://.")
        if not str(r.get("Provider") or "").strip():
            raise ValueError("Give the source/provider for each imported value.")
        if not url and not str(r.get("Reference") or "").strip():
            raise ValueError("Supply a record URL or study reference for each imported value.")
        value = (
            normalized(prop, r["Value"], r["Units"], row.get("Molecular weight (g/mol)"))
            if prop in UNITS
            else float(str(r["Value"]).replace(",", "."))
        )
        record = evidence(
            row["Compound"],
            prop,
            value,
            str(r["Provider"]),
            unit=UNITS.get(prop, str(r["Units"])),
            kind=str(r.get("Evidence type") or "User-entered / existing"),
            url=url,
            reference=str(r.get("Reference") or ""),
            identifier=str(r.get("Record ID") or ""),
            details=f"Original value: {r['Value']} {r['Units']}; "
            + str(r.get("Conditions / original text") or ""),
            model=str(r.get("Model / version") or ""),
            qualifier=str(r.get("Qualifier") or "="),
        )
        pending.setdefault(name, []).append(record)
    for row in rows:
        ledger = add(seed(row), pending.get(str(row["Compound"]).casefold(), []))
        row[LEDGER] = json.dumps(ledger, ensure_ascii=False)
    return pd.DataFrame(rows)


def capture_edits(before, after, fields):
    result = before.copy()
    for i in result.index:
        row = dict(result.loc[i])
        ledger = seed(row)
        for prop in fields:
            if prop not in UNITS or prop not in after:
                continue
            value = after.loc[i, prop]
            old = row.get(prop)
            same = (not finite(value) and not finite(old)) or (
                finite(value) and finite(old) and float(value) == float(old)
            )
            if same:
                continue
            for r in ledger:
                if r["Property"] == prop:
                    r["Selected"] = False
            if finite(value):
                entry = evidence(
                    row["Compound"],
                    prop,
                    value,
                    "User entered",
                    kind="User-entered / existing",
                    reference="User-edited value; reference not supplied",
                    pinned=True,
                )
                entry["Selected"] = True
                ledger = add(ledger, [entry])
            else:
                row[prop] = np.nan
        updated = apply(row, ledger)
        for prop in fields:
            if prop not in UNITS:
                updated[prop] = after.loc[i, prop]
        for col, value in updated.items():
            if col not in result:
                result[col] = ""
            result.at[i, col] = value
    return result
