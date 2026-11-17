# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""One filterable view over evidence already loaded into the project."""

import streamlit as st
from jilfema import review
from jilfema.common import download_df


def render(df=None):
    st.header("Compound evidence workspace")
    st.caption(
        "Review loaded properties, source observations, mode-of-action records and processed MS results together. "
        "Compound names are navigation labels, not proof that salts, isomers or assay contexts match. "
        "Nothing is fetched online or merged automatically. MS results appear after processing/reopening a batch."
    )
    table = review.dossier(st.session_state)
    if table.empty or "Compound" not in table:
        st.info(
            "Load property/endpoint evidence or process an MS batch first. Original source workflows remain available."
        )
        return
    names = sorted(table.Compound.dropna().astype(str).unique())
    for key, options in [("dossier_compounds", names), ("dossier_sections", sorted(table.Section.unique()))]:
        if key in st.session_state:
            filtered = [v for v in st.session_state[key] if v in options]
            if filtered != st.session_state[key]:
                st.session_state[key] = filtered
    selected = st.multiselect("Compounds", names, default=names[:1], key="dossier_compounds")
    sections = st.multiselect(
        "Evidence sections",
        sorted(table.Section.unique()),
        default=sorted(table.Section.unique()),
        key="dossier_sections",
    )
    shown = table[table.Compound.astype(str).isin(selected) & table.Section.isin(sections)]
    preferred = [
        "Compound",
        "Section",
        "Property",
        "Value",
        "Units",
        "Qualifier",
        "Evidence type",
        "Source",
        "Source URL",
        "Reference",
        "Group",
        "Species / strain",
        "Duration (h)",
        "Conditions / original text",
    ]
    options = [c for c in preferred if c in shown] + [c for c in shown if c not in preferred]
    mode = st.radio("Display", ["Simple", "Advanced"], horizontal=True, key="dossier_mode")
    defaults = [
        c
        for c in ["Compound", "Section", "Property", "Value", "Units", "Evidence type", "Source"]
        if c in options
    ]
    column_key = "dossier_columns_" + mode
    if column_key in st.session_state:
        filtered = [v for v in st.session_state[column_key] if v in options]
        if filtered != st.session_state[column_key]:
            st.session_state[column_key] = filtered
    columns = st.multiselect(
        "Visible columns",
        options,
        default=options if mode == "Advanced" else defaults,
        key="dossier_columns_" + mode,
    )
    if columns:
        st.dataframe(shown[columns], hide_index=True)
    if len(shown):
        download_df(shown, "compound_evidence_snapshot")
    st.caption(
        "Missing values remain missing; bounds, predictions, experimental endpoints and alternative sources stay separate. "
        "This snapshot is for review, not a combined confidence score. Current MS concentration units must be checked against the method."
    )
    notes = st.session_state.setdefault("compound_review_notes", {})
    if len(selected) == 1:
        name = selected[0]
        note = st.text_area("Compound review notes", value=notes.get(name, ""), key="dossier_note_" + name)
        if st.button("Save compound note", key="dossier_note_save"):
            notes[name] = note
            st.success("Note saved in the project workspace. Save the .jilfema project to retain it.")
