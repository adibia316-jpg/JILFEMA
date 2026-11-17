# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""One optional worksheet for complementary method-validation studies."""

import pandas as pd
import streamlit as st

from jilfema import method_validation as V
from jilfema.streamlit_compat import responsive


def render():
    with st.expander("Method validation worksheet · matrix, recovery, dilution, stability and carry-over"):
        st.caption(
            "Use actual study measurements. This worksheet calculates ratios, not regulatory approval. "
            "Keep SANTE and ICH M10 study designs and acceptance criteria separate. "
            "Worksheet rows are saved in your JILFEMA project; CSV export is also available."
        )
        with st.popover("How to arrange the measurements"):
            for study, instruction in V.STUDIES.items():
                st.markdown(f"**{study}:** {instruction}")
            st.caption(
                "Matrix effect: 100% means equal slopes; Change % is enhancement (+) or suppression (−). "
                "Use matched matrices, levels, units and normalisation. Recovery definitions are explicit; "
                "Relative recovery here means IS-normalised pre/post-extraction recovery; "
                "spike recovery uses concentration difference divided by the added concentration. "
                "Stability requires independent matched replicates and recorded storage conditions."
            )
        template = pd.DataFrame(st.session_state.get("mv_worksheet_records", []), columns=V.COLUMNS)
        st.download_button(
            "Download validation CSV template",
            template.to_csv(index=False),
            "method_validation_template.csv",
            "text/csv",
            key="mv_template",
        )
        upload = st.file_uploader("Load a saved validation worksheet (CSV)", type=["csv"], key="mv_upload")
        if upload is not None:
            import hashlib

            payload = upload.getvalue()
            try:
                template = pd.read_csv(upload)
                V.evaluate(template)
            except (ValueError, pd.errors.ParserError) as exc:
                st.error(str(exc))
                return
            editor_key = "mv_editor_" + hashlib.sha256(payload).hexdigest()[:12]
        else:
            editor_key = "mv_editor_saved"
        for column in ["Measured", "Reference", "Factor"]:
            template[column] = pd.to_numeric(template[column], errors="coerce")
        table = st.data_editor(
            template[V.COLUMNS],
            num_rows="dynamic",
            hide_index=True,
            key=editor_key + "_" + str(st.session_state.get("mv_revision", 0)),
            column_config={
                "Study": st.column_config.SelectboxColumn(options=list(V.STUDIES)),
                **{name: st.column_config.NumberColumn(name) for name in ["Measured", "Reference", "Factor"]},
            },
        )
        st.session_state["mv_worksheet_records"] = (
            table.astype(object).where(pd.notna(table), None).to_dict("records")
        )
        if table.empty:
            st.info("Add a study row or load a worksheet to calculate results.")
            return
        results = V.evaluate(table)
        responsive(st.dataframe, results, hide_index=True)
        st.download_button(
            "Download reviewed worksheet",
            results.to_csv(index=False),
            "method_validation_results.csv",
            "text/csv",
            key="mv_results",
        )
