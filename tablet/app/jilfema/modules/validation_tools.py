# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Explicitly run validation studies; calculated results stay tied to their inputs."""

import hashlib

import numpy as np
import pandas as pd
import streamlit as st

from jilfema import validation as V
from jilfema.common import download_df


def remember_reference(*keys):
    st.session_state["validation_method_keys"] = sorted(
        set(st.session_state.get("validation_method_keys", [])) | set(keys)
    )


def nested_panel(raw, predictors, response, how, log, groups):
    with st.expander(
        "Nested PLS validation · component selection inside training folds"
    ):
        maximum = st.number_input(
            "Maximum nested components",
            1,
            min(10, len(predictors)),
            min(5, len(predictors)),
            key="nested_max",
        )
        st.caption(
            "Outer test rows never choose the component count or preprocessing. Related samples need "
            "whole-group folds. This estimates the specified tuning procedure; it is not an external validation."
        )
        signature = hashlib.sha256(
            raw.to_csv().encode()
            + repr(
                (
                    predictors,
                    response,
                    how,
                    log,
                    maximum,
                    None if groups is None else list(groups),
                )
            ).encode()
        ).hexdigest()
        if st.button("Run nested PLS validation", key="nested_run"):
            try:
                with st.spinner(
                    "Selecting components within each outer training fold…"
                ):
                    prediction, folds, metrics = V.nested_pls(
                        raw[predictors], raw[response], int(maximum), how, log, groups
                    )
                remember_reference("nestedcv", "sklearn")
                rows = pd.DataFrame(
                    {
                        "Sample": raw.index.astype(str),
                        "Measured": raw[response].to_numpy(),
                        "Outer-fold prediction": prediction,
                    }
                )
                st.session_state["nested_result"] = (
                    signature,
                    rows,
                    pd.DataFrame(folds),
                    metrics,
                )
            except ValueError as exc:
                st.error(str(exc))
        saved = st.session_state.get("nested_result")
        if saved and saved[0] == signature:
            st.dataframe(pd.DataFrame([saved[3]]), hide_index=True)
            st.dataframe(saved[2], hide_index=True)
            download_df(saved[1], "nested_pls_predictions")
            download_df(saved[2], "nested_pls_folds")
        elif saved:
            st.info("Inputs changed; rerun nested validation.")


def pca_panel(raw, predictors, how, log):
    with st.expander("PCA monitoring · separate training, calibration and evaluation"):
        st.caption(
            "Assign the three datasets before examining their results. Limits are calibrated separately for "
            "T² and residual Q, assuming exchangeable independent calibration/future samples. They are not "
            "simultaneous limits, identity checks or proof of an outlier. Keep related replicates together."
        )
        columns = [c for c in raw.columns if c not in predictors]
        split = st.selectbox(
            "PCA dataset label column", ["(none)"] + columns, key="pca_split"
        )
        if split == "(none)":
            return
        labels = raw[split].dropna().astype(str).unique().tolist()
        if len(labels) < 3:
            st.info(
                "Use at least three distinct labels for training, calibration and evaluation."
            )
            return
        training = st.selectbox("Training label", labels, key="pca_training")
        remaining = [v for v in labels if v != training]
        calibration = st.selectbox(
            "Calibration label", remaining, key="pca_calibration"
        )
        evaluation = st.multiselect(
            "Evaluation labels",
            [v for v in remaining if v != calibration],
            key="pca_evaluation",
        )
        count = st.number_input(
            "Monitoring components",
            1,
            len(predictors),
            min(2, len(predictors)),
            key="pca_monitor_nc",
        )
        alpha = st.number_input(
            "Tail probability per distance",
            0.001,
            0.5,
            0.05,
            format="%.3f",
            key="pca_alpha",
        )
        signature = hashlib.sha256(
            pd.util.hash_pandas_object(raw, index=True).values.tobytes()
            + repr(
                (
                    predictors,
                    how,
                    log,
                    split,
                    training,
                    calibration,
                    evaluation,
                    count,
                    alpha,
                )
            ).encode()
        ).hexdigest()
        if st.session_state.get("pca_monitor_signature") != signature:
            st.session_state.pop("pca_monitor_result", None)
        if st.button(
            "Calculate calibrated PCA distances",
            disabled=not evaluation,
            key="pca_monitor_run",
        ):
            try:
                numeric = raw[predictors].apply(pd.to_numeric, errors="coerce")
                valid = (
                    np.isfinite(numeric.to_numpy()).all(axis=1)
                    & raw[split].notna().to_numpy()
                )
                label = raw[split].astype(str)
                train = valid & (label == training).to_numpy()
                cal = valid & (label == calibration).to_numpy()
                test = valid & label.isin(evaluation).to_numpy()
                rows, limits = V.pca_monitor(
                    numeric.loc[train],
                    numeric.loc[cal],
                    numeric.loc[test],
                    int(count),
                    how,
                    log,
                    float(alpha),
                )
                remember_reference("conformal", "sklearn")
                result = pd.DataFrame(rows)
                result.insert(0, "Sample", raw.index[test].astype(str))
                st.session_state["pca_monitor_result"] = (
                    result,
                    limits,
                    int((~valid).sum()),
                )
                st.session_state["pca_monitor_signature"] = signature
            except ValueError as exc:
                st.error(str(exc))

        saved = st.session_state.get("pca_monitor_result")
        if saved is not None:
            result, limits, excluded = saved
            st.caption(
                f"Excluded {excluded} rows with missing labels or nonfinite predictors."
            )
            st.dataframe(pd.DataFrame([limits]), hide_index=True)
            if int(count) == len(predictors):
                st.info(
                    "All predictor components are retained: there is no residual subspace. Q is zero and cannot detect residual anomalies."
                )
            if not np.isfinite(limits["T² limit"]):
                st.warning(
                    "Too few calibration samples for a finite limit at this tail probability. "
                    "Add independent calibration samples; an infinite limit flags no observations."
                )
            st.dataframe(result, hide_index=True)
            download_df(result, "pca_monitor_distances")
            download_df(pd.DataFrame([limits]), "pca_monitor_limits")


def censored_panel(df):
    from jilfema import missing

    with st.expander("Compare two groups without substituting below-limit values"):
        columns = list(missing.censored_columns(df))
        if not columns:
            return
        value = st.selectbox("Censored measurement", columns, key="cens_compare_value")
        group_columns = [c for c in df if c != value]
        if not group_columns:
            st.info("Add a group-label column to compare groups.")
            return
        group = st.selectbox(
            "Group-label column", group_columns, key="cens_compare_group"
        )
        labels = df[group].dropna().astype(str).unique().tolist()
        selected = st.multiselect(
            "Two independent groups",
            labels,
            max_selections=2,
            key="cens_compare_labels",
        )
        st.caption(
            "Reverse-scale logrank compares distributions, not means or EC50. It needs independent observations "
            "and non-informative censoring within each group. Unknown limits (n.d.) are excluded and counted. "
            "Do not use this test for paired/repeated data. With few detections its normal approximation is weak."
        )
        signature = hashlib.sha256(
            pd.util.hash_pandas_object(df, index=True).values.tobytes()
            + repr((value, group, selected)).encode()
        ).hexdigest()
        if st.session_state.get("cens_compare_signature") != signature:
            st.session_state.pop("cens_compare_result", None)
        if st.button(
            "Compare censored distributions",
            disabled=len(selected) != 2,
            key="cens_compare_run",
        ):
            values, flags = missing.censored_flags(df[value])
            masks = [
                (df[group].notna() & (df[group].astype(str) == label)).to_numpy()
                for label in selected
            ]
            keep = np.isfinite(values)
            try:
                result = V.left_censored_logrank(
                    values[masks[0] & keep],
                    flags[masks[0] & keep],
                    values[masks[1] & keep],
                    flags[masks[1] & keep],
                )
                remember_reference("logrank", "helsel")
                result.update(
                    {
                        "Group A": selected[0],
                        "Group B": selected[1],
                        "Excluded unknown/missing values": int(
                            ((masks[0] | masks[1]) & ~keep).sum()
                        ),
                    }
                )
                table = pd.DataFrame([result])
                st.session_state["cens_compare_result"] = table
                st.session_state["cens_compare_signature"] = signature
            except ValueError as exc:
                st.error(str(exc))

        saved = st.session_state.get("cens_compare_result")
        if saved is not None:
            st.dataframe(saved, hide_index=True)
            download_df(saved, "left_censored_group_comparison")
