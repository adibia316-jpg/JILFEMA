# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Compact endpoint display derived from the existing evidence, without pooling studies."""

import hashlib
import json
import math
import pandas as pd


def _text(value):
    return "" if pd.isna(value) else str(value)


def candidates(table, base):
    """Stable identities include structure and context; changing a source invalidates its choice."""
    out = table.copy()
    identity = {str(r["Compound"]): str(r["SMILES"]) for _, r in base.iterrows()}
    cells = []
    ids = []
    for _, row in out.iterrows():
        r = {str(k): _text(v) for k, v in row.items() if k != "Accessed (UTC)"}
        cell = [
            r["Compound"],
            identity.get(r["Compound"], ""),
            r["Group"],
            r["Endpoint"],
            r["Concentration units"],
        ]
        cells.append(hashlib.sha256(json.dumps(cell).encode()).hexdigest()[:20])
        ids.append(hashlib.sha256(json.dumps([cell, r], sort_keys=True).encode()).hexdigest()[:24])
    out["_cell"] = cells
    out["_choice"] = ids
    return out.drop_duplicates("_choice")


def select(table, choices):
    """A single candidate is automatic. Multiple alternatives require a reviewed choice."""
    accepted = []
    for cell, part in table.groupby("_cell", sort=False):
        chosen = choices.get(cell)
        found = part[part["_choice"].eq(chosen)]
        if len(found) == 1:
            accepted.append(found)
        elif len(part) == 1 and chosen is None:
            accepted.append(part)
    return pd.concat(accepted, ignore_index=True) if accepted else table.iloc[:0].copy()


def column(group, endpoint, unit):
    return f"{group} {endpoint} ({unit})"


def matrix(table, selected, base, compounds, groups, levels, include_source=False):
    headers = []
    for group in groups:
        part = table[table.Group.eq(group)]
        present = list(dict.fromkeys((r["Endpoint"], r["Concentration units"]) for _, r in part.iterrows()))
        if not present:
            present = [
                (("LC" if group == "Fish" else "EC") + str(level), "nM" if group in ("AR", "ER") else "mg/L")
                for level in levels
            ]
        headers.extend(column(group, ep, unit) for ep, unit in present)
    rows = []
    byname = base.set_index("Compound")
    for name in compounds:
        row = {"CAS Number": _text(byname.loc[name].get("CAS No", "")), "Compound Name": str(name)}
        row.update({h: "No data" for h in headers})
        sources = []
        for _, r in table[table.Compound.eq(name)].iterrows():
            header = column(r["Group"], r["Endpoint"], r["Concentration units"])
            if header in row:
                row[header] = "Choose result"
        for _, r in selected[selected.Compound.eq(name)].iterrows():
            header = column(r["Group"], r["Endpoint"], r["Concentration units"])
            if header not in row:
                continue
            kind = _text(r.get("Evidence type", "")) or "Unspecified"
            if "predict" in kind.lower() or "qsar" in kind.lower():
                kind = "Predicted"
            elif "measured" in kind.lower():
                kind = "Measured"
            q = _text(r.get("Normalised qualifier", "="))
            try:
                value = float(r["Concentration"])
            except (TypeError, ValueError):
                continue
            if not math.isfinite(value):
                continue
            duration = _text(r.get("Duration (h)", ""))
            duration = (" · " + f"{float(duration):g}" + " h") if duration else ""
            row[header] = (q if q != "=" else "") + f"{value:.5g}" + duration + " · " + kind
            if include_source:
                row[header] += " · " + _text(r.get("Source", ""))
            sources.append(f"{r['Group']} {r['Endpoint']}: {r['Source']}")
        row["Data Source"] = "; ".join(dict.fromkeys(sources)) or "No result selected"
        rows.append(row)
    return pd.DataFrame(rows, columns=["CAS Number", "Compound Name"] + headers + ["Data Source"])


def spreadsheet_safe(frame):
    """Write source text literally, including text beginning with spreadsheet operators."""
    return frame.apply(
        lambda column: column.map(
            lambda v: "'" + v if isinstance(v, str) and v.lstrip().startswith(("=", "+", "-", "@")) else v
        )
    )


def workbook(compact, selected, evidence):
    import io

    output = io.BytesIO()
    with pd.ExcelWriter(output, engine="openpyxl") as writer:
        for name, frame in [
            ("Comparison", compact),
            ("Selected evidence", selected),
            ("All filtered evidence", evidence),
        ]:
            spreadsheet_safe(frame).to_excel(writer, sheet_name=name, index=False)
    return output.getvalue()
