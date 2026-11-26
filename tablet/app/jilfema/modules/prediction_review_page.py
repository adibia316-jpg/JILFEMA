# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Transparent baseline review and independent measured-value comparisons."""

import streamlit as st

from jilfema import prediction_review as R
from jilfema.common import download_df


def render(base, use_logd=True):
    with st.expander("Prediction reliability and measured-value comparison"):
        st.caption(
            "These are heuristic assumption checks, not a validated applicability-domain test. "
            "No alert does not establish accuracy. EC10, chronic toxicity, cyanobacteria and AR/ER "
            "require matching evidence or a separately validated model; they are not inferred from these EC50/LC50 equations."
        )
        if not st.checkbox(
            "Review baseline predictions", False, key="ep_review_predictions"
        ):
            return
        records, pairs, errors = R.review(base, use_logd)
        st.dataframe(records, hide_index=True)
        download_df(records, "baseline_prediction_review")
        st.warning(
            "PNEC, GHS and PBT values derived from these screening estimates are provisional. "
            "They do not establish regulatory classification, safety or absence of specific toxicity."
        )
        if not errors.empty:
            st.dataframe(errors, hide_index=True)
        st.markdown("**Compare with measured endpoints**")
        st.caption(
            "Uses the explicitly named measured mg/L endpoint columns in the property table. Verify "
            "matching taxon, endpoint, duration and assay conditions. Predictions are recomputed without "
            "measured overrides. Only use actual experimental results in these measured columns; "
            "keep other model predictions in the source-labelled endpoint table. "
            "This is retrospective agreement, not independent external validation; "
            "do not use the same data to tune the model and claim validation."
        )
        if pairs.empty:
            st.info(
                "No positive, exact measured/predicted pairs are available. Qualified values such as <1 are not treated as exact measurements."
            )
        else:
            st.caption("Positive log10 bias means predicted effect concentrations are too high (toxicity underestimated); negative bias means the reverse. Fold difference 1 means exact agreement.")
            st.dataframe(R.agreement(pairs), hide_index=True)
            download_df(pairs, "prediction_measured_pairs")
        st.link_button("Open TRIDENT online", "https://trident.serve.scilifelab.se/")
        st.caption(
            "TRIDENT is an external model, not an installed JILFEMA engine or API connection. "
            "Retain its model version, species/effect, duration, units, reference and applicability "
            "when entering results in the source-labelled endpoint table. Reuse rights for bundling are not confirmed."
        )
