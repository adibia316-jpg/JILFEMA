# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Separate experimental worksheets with explicit, validated settings transfer."""

import copy
import hashlib
import io

import pandas as pd

from jilfema.missing import clean_codes
from jilfema.project import df_from_json, df_to_json


def load(data, name):
    frames = {}
    with pd.ExcelFile(io.BytesIO(data)) as book:
        for sheet in book.sheet_names:
            frame, _ = clean_codes(book.parse(sheet))
            frames[sheet] = df_to_json(frame)
    if not frames:
        raise ValueError("The workbook contains no worksheets.")
    return {
        "Name": name,
        "Fingerprint": hashlib.sha256(data).hexdigest(),
        "Frames": frames,
        "Settings": {},
        "Results": {},
        "Selected": list(frames),
        "Active": next(iter(frames)),
    }


def settings(state):
    return {k: copy.deepcopy(v) for k, v in state.items() if str(k).startswith("dr_")}


def incompatibility(frame, values):
    if frame.empty:
        return "Empty worksheet"
    if not values.get("dr_x"):
        return "Configure the concentration and response on the active sheet first"
    required = [values["dr_x"]]
    if str(values.get("dr_kind", "")).startswith("Quantal"):
        required += [values.get("dr_r"), values.get("dr_n")]
    elif str(values.get("dr_how", "Use")).startswith("Use"):
        required += [values.get("dr_y")]
    else:
        required += [values.get("dr_b1")]
        if values.get("dr_b0") != "(value below)":
            required += [values.get("dr_b0")]
    missing = [str(c) for c in required if c not in frame]
    if missing:
        return "Missing mapped column(s): " + ", ".join(missing)
    if len(required) != len(set(required)):
        return "Concentration and response/count columns must be distinct"
    numeric = frame.select_dtypes("number").columns
    bad = [c for c in required if c not in numeric]
    if bad:
        return "Mapped column(s) are not numeric: " + ", ".join(bad)
    group = values.get("dr_group", "(none)")
    if group != "(none)" and group not in frame:
        return f"Missing grouping column: {group}"
    return ""


def apply_all(workspace, values, selected):
    """Copy settings only; neither data nor curves are pooled or renamed."""
    outcomes = []
    for sheet in selected:
        frame = df_from_json(workspace["Frames"][sheet])
        reason = incompatibility(frame, values)
        if not reason:
            copied = copy.deepcopy(values)
            # These inspect derived, sheet-specific fit/group options, rather than methods.
            copied.pop("dr_par", None)
            groups = copied.get("dr_group", "(none)")
            count = frame[groups].nunique() if groups != "(none)" else 1
            if count <= 1:
                copied["dr_layout"] = "One chart"
            elif copied.get("dr_layout") == "One chart":
                copied["dr_layout"] = "All groups in one chart"
            workspace["Settings"][sheet] = copied
            workspace["Results"].pop(sheet, None)
        outcomes.append({"Sheet": sheet, "Status": reason or "Settings applied"})
    return pd.DataFrame(outcomes)


def restore(state, values):
    for mapping in (state, state.get("_jilfema_kept_widgets", {})):
        for key in list(mapping):
            if str(key).startswith("dr_"):
                del mapping[key]
    state.update(copy.deepcopy(values))
