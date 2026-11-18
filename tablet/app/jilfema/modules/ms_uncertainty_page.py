# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Reviewable uncertainty budgets associated with current target batch results."""

import numpy as np
import pandas as pd
import streamlit as st

from jilfema.common import download_df
from jilfema.ms.uncertainty import result_budget


def render(results, fits, analytes):
    st.subheader("MS result uncertainty")
    st.caption(
        "Conditional first-order budget for linear/quadratic calibration within the measured range. "
        "Coefficient covariance and independent unknown-response residual variance are included. "
        "Supply remaining standard uncertainties from your method evidence. Zero means omitted, not proven zero. "
        "No paid package or online service is used."
    )
    if not analytes:
        st.info("No analytes available.")
        return
    compound = st.selectbox(
        "Compound for uncertainty review", analytes, key="msu_compound"
    )
    stored = st.session_state.get("ms_uncertainty_inputs", {})
    defaults = {
        "Recovery fraction": 1.0,
        "Dilution u (%)": 0.0,
        "Recovery u (%)": 0.0,
        "Standard assignment u (%)": 0.0,
        "Other independent u (%)": 0.0,
    }
    defaults.update(
        {
            name: stored.get(compound, {}).get(name, value)
            for name, value in defaults.items()
        }
    )
    frame = pd.DataFrame([defaults])
    edited = st.data_editor(
        frame,
        hide_index=True,
        key=f"msu_editor_{compound}",
        column_config={
            name: st.column_config.NumberColumn(min_value=0.0, format="%.5g")
            for name in frame
        },
    )
    inputs = edited.iloc[0].to_dict()
    stored = dict(stored)
    df = st.number_input(
        "Degrees of freedom for each additional component (0 = effectively infinite)",
        0,
        1000000,
        int(stored.get(compound, {}).get("Input df", 0)),
        key=f"msu_df_{compound}",
    )
    stored[compound] = {**inputs, "Input df": int(df)}
    st.session_state["ms_uncertainty_inputs"] = stored
    st.warning(
        "Do not count repeatability/internal-standard noise twice: the residual response term already "
        "represents routine response variation. Additional components are independent, except the retained "
        "calibration-coefficient covariance. Correlated preparation/recovery effects, uncertain weights and "
        "blank subtraction need a dedicated joint model. These budgets are not calculated here."
    )
    rows, details = [], {}
    selected = results[
        (results["Compound"] == compound) & results["Type"].isin(["Sample", "QC"])
    ]
    for _, row in selected.iterrows():
        record = {
            "File": row["File"],
            "Compound": compound,
            "Reported concentration": row.get("Concentration", np.nan),
        }
        try:
            if not row.get("Found", False):
                raise ValueError("Peak not detected.")
            if pd.notna(row.get("Blank subtracted", np.nan)):
                raise ValueError(
                    "Blank subtraction requires a dedicated joint covariance model; no interval calculated."
                )
            fit = fits.get((compound, row.get("IS used", "")), fits.get(compound))
            summary, budget = result_budget(
                fit,
                float(row["Response"]),
                dilution=float(row.get("Dilution factor", 1.0)),
                recovery=float(inputs["Recovery fraction"]),
                dilution_u_rel=float(inputs["Dilution u (%)"]) / 100,
                recovery_u_rel=float(inputs["Recovery u (%)"]) / 100,
                standard_u_rel=float(inputs["Standard assignment u (%)"]) / 100,
                additional_u_rel=float(inputs["Other independent u (%)"]) / 100,
                input_df=float(df) if df else np.inf,
            )
            record.update(summary)
            record["Status"] = "Conditional budget · review assumptions"
            details[row["File"]] = budget
        except (ValueError, TypeError, KeyError) as exc:
            record["Status"] = str(exc)
        rows.append(record)
    if not rows:
        st.info("This compound has no Sample/QC rows in the current batch.")
        return
    if details:
        from jilfema.modules.validation_tools import remember_reference

        remember_reference("gum", "eurachem")
    output = pd.DataFrame(rows)
    st.caption(
        "Recovery correction changes the budget's concentration only; it does not overwrite batch results. "
        "Intervals may extend below zero and are not silently truncated. Units follow the calibration method."
    )
    st.dataframe(output, hide_index=True)
    download_df(output, "ms_uncertainty_results")
    download_df(
        edited.assign(Compound=compound, **{"Input df (0=infinite)": int(df)}),
        "ms_uncertainty_inputs",
    )
    if details:
        sample = st.selectbox(
            "Contribution details for injection", list(details), key="msu_sample"
        )
        table = pd.DataFrame(details[sample])
        st.dataframe(table, hide_index=True)
        download_df(table, "ms_uncertainty_components")
