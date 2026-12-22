# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Content-linked review decisions and conservative consolidated evidence views."""

import hashlib
import json
import numpy as np
import pandas as pd


def snapshot(*items):
    digest = hashlib.sha256()
    for item in items:
        text = (
            item.to_csv(index=False)
            if isinstance(item, pd.DataFrame)
            else json.dumps(item, sort_keys=True, default=str)
        )
        digest.update(text.encode())
        digest.update(b"\0")
    return digest.hexdigest()


def review_state(records, file, compound, fingerprint):
    matches = [r for r in records if r.get("File") == file and r.get("Compound") == compound]
    if not matches:
        return "Unreviewed"
    last = matches[-1]
    return (
        last.get("Decision", "Unreviewed") if last.get("Snapshot") == fingerprint else "Changed since review"
    )


def report_snapshot(results, samples, method, traces, files, labels, audit):
    digest = hashlib.sha256(snapshot(results, samples, method, files, labels, audit).encode())
    for file in files:
        for key, arrays in sorted(traces.get(file, {}).items(), key=lambda kv: str(kv[0])):
            digest.update(str((file, key)).encode())
            for a in arrays:
                data = np.ascontiguousarray(a, dtype="<f8")
                digest.update(str(data.shape).encode())
                digest.update(memoryview(data))
    return digest.hexdigest()


def dossier(state, include_ms=True):
    """Existing observations only: no inferred identity matching or endpoint relabelling."""
    from jilfema.property_evidence import records, LEDGER

    rows = [dict(r) for r in state.get("compound_evidence_records", []) if isinstance(r, dict)]
    for key in ("df", "ep_base", "pp_base", "pp_table"):
        frame = state.get(key)
        if isinstance(frame, pd.DataFrame) and LEDGER in frame:
            for cell in frame[LEDGER]:
                for r in records(cell):
                    rows.append({**r, "Section": "Properties"})
    for key in ("ec_source_records", "ec_extra_records", "tb_records", "moa_records"):
        for record in state.get(key, []) or []:
            if isinstance(record, dict):
                rows.append(
                    {
                        **record,
                        "Section": "Mode of action" if key == "moa_records" else "Toxicity / source evidence",
                    }
                )
    epi = [
        r
        for r in (state.get("ep_epi_records") or [])
        if isinstance(r, dict)
        and isinstance(r.get("payload"), dict)
        and all(k in r for k in ("Compound", "Source URL", "Accessed (UTC)", "API version", "Identity check"))
    ]
    if epi:
        from jilfema import episuite

        for r in episuite.properties(epi).to_dict("records"):
            rows.append({**r, "Section": "EPI property evidence"})
        for r in episuite.toxicity(epi).to_dict("records"):
            rows.append(
                {
                    **r,
                    "Section": "EPI predicted toxicity",
                    "Property": r.get("Endpoint"),
                    "Value": r.get("Concentration (mg/L)"),
                    "Units": "mg/L",
                }
            )
    last = state.get("qb_last")
    if include_ms and isinstance(last, (list, tuple)) and len(last) > 1 and isinstance(last[1], pd.DataFrame):
        for r in last[1].to_dict("records"):
            rows.append(
                {
                    **r,
                    "Section": "MS batch result",
                    "Property": "Concentration",
                    "Value": r.get("Concentration"),
                    "Source": "Current processed batch",
                    "Evidence type": "Analytical result; review flags",
                    "Conditions / original text": str(r.get("File", "")) + " | " + str(r.get("Flags", "")),
                }
            )
    if not rows:
        return pd.DataFrame(
            columns=["Compound", "Section", "Property", "Value", "Units", "Source", "Reference"]
        )
    # Deduplicate identical displayed observations, never pool different source values.
    out = pd.DataFrame(rows)
    out["Property"] = out.get("Property", pd.Series(index=out.index, dtype=object)).combine_first(
        out.get("Endpoint", pd.Series(index=out.index, dtype=object))
    )
    out["Source"] = out.get("Source", pd.Series(index=out.index, dtype=object)).combine_first(
        out.get("Provider", pd.Series(index=out.index, dtype=object))
    )
    out["Source URL"] = out.get("Source URL", pd.Series(index=out.index, dtype=object)).combine_first(
        out.get("Record URL", pd.Series(index=out.index, dtype=object))
    )
    out = out.astype(object).where(out.notna(), None)
    ids = out.apply(lambda row: snapshot(row.to_dict()), axis=1)
    return out.loc[~ids.duplicated()].reset_index(drop=True)


def annotate_reviews(overview,method,sources,records):
    """Hash shared method/source once, then index history once for large batches."""
    table=overview.reset_index(drop=True).copy()
    from jilfema.ms.quant_review import portable_signatures
    context=snapshot(method, portable_signatures(sources))
    latest={(r.get('File'),r.get('Compound')):r for r in records}
    snapshots={i:snapshot(row.to_dict(),context) for i,row in table.iterrows()}
    table['Review decision']=[review_state([latest[(r['File'],r['Compound'])]] if (r['File'],r['Compound']) in latest else [],
                                          r['File'],r['Compound'],snapshots[i]) for i,r in table.iterrows()]
    return table,snapshots
