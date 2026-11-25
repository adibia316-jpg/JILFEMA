# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""One experimental workbook, independent compound sheets and shareable settings."""

import hashlib

import pandas as pd
import streamlit as st

from jilfema import ecotox_workbook as W
from jilfema.common import download_df
from jilfema.project import df_from_json, df_to_json


def render(sidebar_data, analyse):
    state = st.session_state
    source = state.get("_ec_excel_upload")
    workspace = state.get("ec_workbook")
    enabled = st.toggle(
        "Analyse workbook sheets · one compound per sheet",
        value=bool(workspace or source),
        key="ecwb_enabled",
    )
    if not enabled:
        if state.pop("_ec_wb_live", None):
            W.restore(state, state.get("_ec_sidebar_dr_settings", {}))
        if sidebar_data is None or sidebar_data.empty:
            st.info("Load a table in the sidebar, or enable workbook sheets above.")
        else:
            analyse(sidebar_data)
        return
    st.caption(
        "Each sheet is analysed separately. Shared settings assume the same column meanings, units and response conventions. "
        "Apply settings, then switch sheets to review their individual curves and EC10/EC50 results."
    )
    upload = st.file_uploader(
        "Experimental ecotox workbook", type=["xlsx", "xls"], key="ecwb_upload"
    )
    incoming = None
    if upload is not None:
        incoming = {"Name": upload.name, "Data": upload.getvalue()}
    elif (
        source
        and not workspace
        or (
            source
            and workspace
            and hashlib.sha256(source["Data"]).hexdigest() != workspace["Fingerprint"]
            and st.button(
                "Use the workbook loaded in the sidebar", key="ecwb_use_sidebar"
            )
        )
    ):
        incoming = source
    if incoming:
        identity = hashlib.sha256(incoming["Data"]).hexdigest()
        if not workspace or workspace["Fingerprint"] != identity:
            try:
                with st.spinner("Reading workbook worksheets…"):
                    workspace = W.load(incoming["Data"], incoming["Name"])
                state["ec_workbook"] = workspace
                state.pop("_ec_wb_apply_status", None)
            except Exception as exc:  # noqa: BLE001 - reader errors need a user-facing explanation
                st.error(f"Could not read workbook: {exc}")
                return
    if not workspace:
        st.info(
            "Upload one workbook here, or load Excel in the sidebar. Original sheets remain separate."
        )
        return
    identity = workspace["Fingerprint"][:16]
    names = list(workspace["Frames"])
    selected = st.multiselect(
        "Sheets to include",
        names,
        default=workspace["Selected"],
        key="ecwb_selected_" + identity,
    )
    workspace["Selected"] = selected
    if not selected:
        st.info("Select at least one worksheet.")
        return
    active_key = "ecwb_active_" + identity
    if state.get(active_key) not in selected:
        state.pop(active_key, None)
    active = st.selectbox(
        "Sheet / compound",
        selected,
        index=selected.index(workspace["Active"])
        if workspace["Active"] in selected
        else 0,
        key=active_key,
    )
    context = (workspace["Fingerprint"], active)
    if state.get("_ec_wb_live") != context:
        if "_ec_wb_live" not in state:
            state["_ec_sidebar_dr_settings"] = W.settings(state)
        W.restore(state, workspace["Settings"].get(active, {}))
        state["_ec_wb_live"] = context
    workspace["Active"] = active
    frame = df_from_json(workspace["Frames"][active])
    with st.expander("Workbook data preview"):
        st.caption(
            f"{workspace['Name']} → {active} · {len(frame)} rows. Data are not pooled across compounds."
        )
        full = st.checkbox(
            "Show all rows of this sheet", False, key="ecwb_full_" + identity
        )
        st.dataframe(frame if full else frame.head(100), hide_index=True)
    target_key = "ecwb_targets_" + identity
    if target_key in state:
        state[target_key] = [name for name in state[target_key] if name in selected]
    targets = st.multiselect(
        "Sheets to receive the settings",
        selected,
        default=[
            name for name in workspace.get("Targets", selected) if name in selected
        ],
        key=target_key,
    )
    workspace["Targets"] = targets
    st.caption(
        f"Settings will be copied to {len(targets)} of {len(selected)} included sheets. Other sheets keep their own settings."
    )
    # Application happens before any dose-response widgets are instantiated this run.
    if st.button(
        "Apply current settings to selected sheets",
        key="ecwb_apply",
        disabled=not targets,
    ):
        values = W.settings(state)
        workspace["Settings"][active] = values
        outcomes = W.apply_all(workspace, values, targets)
        state["_ec_wb_apply_status"] = outcomes.to_dict("records")
        W.restore(state, workspace["Settings"].get(active, values))
    if state.get("_ec_wb_apply_status"):
        st.caption("Last settings copy · later sheet edits remain independent")
        st.dataframe(pd.DataFrame(state["_ec_wb_apply_status"]), hide_index=True)
    st.caption(
        "Configure the active sheet below before applying settings. Incompatible sheets are skipped with a reason. "
        "The copy includes mappings, models, ECx, units, confidence-interval choices and chart styling. "
        "It does not copy measurements or pool compounds; derived fit-inspection choices stay sheet-specific."
    )
    reason = W.incompatibility(frame, workspace["Settings"].get(active, {}))
    if frame.empty or len(frame.select_dtypes("number").columns) < 2:
        st.warning(
            f"{active}: {reason or 'Needs at least two numeric columns'}. Select another sheet."
        )
        return
    st.subheader(f"Worksheet: {active}")
    state["_ec_sheet_label"] = f"{workspace['Name']} · {active}"
    state["_ec_sheet_context"] = {"Workbook": workspace["Name"], "Worksheet": active}
    workspace["Results"].pop(active, None)
    try:
        result = analyse(frame)
        if result is not None:
            workspace["Results"][active] = df_to_json(result)
    except (KeyError, ValueError, TypeError) as exc:
        st.error(
            f"Could not analyse {active}: {exc}. Check this sheet’s column selections and ECx values."
        )
    finally:
        workspace["Settings"][active] = W.settings(state)
        state.pop("_ec_sheet_label", None)
        state.pop("_ec_sheet_context", None)
    with st.expander("Combined results from reviewed sheets"):
        st.caption(
            "Contains the selected sheets already fitted under their current saved settings. "
            "Applying settings clears earlier results until those sheets are reviewed again. Sheets are identified in every row."
        )
        results = [
            df_from_json(workspace["Results"][name])
            for name in selected
            if name in workspace["Results"]
        ]
        if results:
            combined = pd.concat(results, ignore_index=True)
            st.dataframe(combined, hide_index=True)
            download_df(combined, "ecotox_workbook_results")
        else:
            st.info("No reviewed results yet.")
