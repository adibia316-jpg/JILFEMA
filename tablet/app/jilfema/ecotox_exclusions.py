# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Auditable, dataset-specific exclusions; raw measurements are never modified."""

import hashlib
import json

import numpy as np
import pandas as pd


def identity(state, frame):
    from jilfema.activity import fingerprint

    sheet = state.get("_ec_sheet_context", {})
    workbook = state.get("ec_workbook", {}) if sheet else {}
    context = [
        state.get("project_id", ""),
        sheet,
        workbook.get("Fingerprint", ""),
        state.get("data_name", "") if not sheet else "",
        fingerprint(frame),
    ]
    return hashlib.sha256(json.dumps(context, sort_keys=True).encode()).hexdigest()


def validate(rows, count):
    """Positional row IDs remain unambiguous even with duplicate input indices."""
    records = []
    for item in rows:
        row = int(item["Row"])
        if not 1 <= row <= count:
            raise ValueError("An exclusion references a row outside this dataset.")
        if bool(item.get("Exclude", False)):
            reason = str(item.get("Reason", "") or "").strip()
            if not reason or reason.lower() == "nan":
                raise ValueError(f"Enter a reason for excluding row {row}.")
            records.append({"Row": row, "Exclude": True, "Reason": reason})
    if len({r["Row"] for r in records}) != len(records):
        raise ValueError("Duplicate exclusion row IDs.")
    return records


def mask(count, records):
    kept = np.ones(count, dtype=bool)
    for record in validate(records, count):
        kept[record["Row"] - 1] = False
    return kept


def panel(frame):
    import streamlit as st

    from jilfema.common import download_df

    state = st.session_state
    key = identity(state, frame)
    ledger = state.setdefault("ecotox_exclusion_records", {})
    records = ledger.get(key, [])
    with st.expander("Review observations · exclude from ECx fit"):
        st.caption(
            "Exclude only with a scientific reason. This affects EC10, EC50 and all selected ECx estimates. "
            "Original observations remain unchanged. Exclusions are independent for every worksheet."
        )
        table = pd.DataFrame(
            {"Row": np.arange(1, len(frame) + 1), "Exclude": False, "Reason": ""}
        )
        for record in records:
            table.loc[record["Row"] - 1, ["Exclude", "Reason"]] = [
                True,
                record["Reason"],
            ]
        preview = frame.reset_index(drop=True).copy()
        preview.columns = [f"Data · {c}" for c in preview.columns]
        table = pd.concat([table, preview], axis=1)
        edited = st.data_editor(
            table,
            hide_index=True,
            disabled=["Row"] + list(preview.columns),
            key="ec_exclusion_editor_" + key,
            column_config={
                "Exclude": st.column_config.CheckboxColumn("Exclude from fit")
            },
        )
        if st.button("Apply observation decisions", key="ec_exclusion_apply_" + key):
            try:
                records = validate(edited.to_dict("records"), len(frame))
                ledger[key] = records
                st.success("Observation decisions applied.")
            except ValueError as exc:
                st.error(str(exc))
        audit = table.copy()
        audit["Exclude"] = False
        audit["Reason"] = ""
        for record in records:
            audit.loc[record["Row"] - 1, ["Exclude", "Reason"]] = [
                True,
                record["Reason"],
            ]
        download_df(audit, "ecx_observation_decisions")
    if records:
        st.caption(
            f"{len(records)} of {len(frame)} observations excluded from this ECx fit; originals preserved."
        )
    return mask(len(frame), records)
