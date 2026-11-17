# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Link batch exceptions to the existing peak/spectrum/calibration review workspace."""

from datetime import datetime, timezone
import pandas as pd
import streamlit as st
from jilfema import review


def panel(overview, method, state, workspace_label, stale=False):
    with st.expander("Review queue · decisions and linked peak review"):
        if overview.empty:
            return
        records = state.setdefault("batch_review_records", [])
        snapshots = {
            i: review.snapshot(row.to_dict(), method, state.get("qb_source_signatures"))
            for i, row in overview.iterrows()
        }
        table = overview.copy()
        table["Review decision"] = [
            review.review_state(records, r["File"], r["Compound"], snapshots[i]) for i, r in table.iterrows()
        ]
        exceptions = st.checkbox("Only exceptions or unreviewed results", True, key="rq_exceptions")
        if exceptions:
            table = table[(table["Review status"] != "Detected") | (table["Review decision"] != "Reviewed")]
        front = [
            c for c in ["File", "Compound", "Type", "Review status", "Review decision", "Flags"] if c in table
        ]
        st.dataframe(table[front], hide_index=True)
        if table.empty:
            st.info("No rows match this filter. Review decisions are not batch approval.")
            return
        options = list(table.index)
        if state.get("rq_selected") not in options:
            state["rq_selected"] = options[0]
        selected = st.selectbox(
            "Result to review",
            options,
            format_func=lambda i: f"{table.loc[i, 'File']} · {table.loc[i, 'Compound']}",
            key="rq_selected",
        )
        row = table.loc[selected]
        file, compound = row["File"], row["Compound"]

        def open_linked():
            state["qb_ws_file"] = file
            state["qb_ws_cmp"] = compound
            state["qb_view"] = workspace_label

        st.button(
            "Open linked peak, calibration and spectra",
            key="rq_open",
            on_click=open_linked,
            disabled=row["Review status"] in ("File error", "Not processed", "No extracted trace"),
        )
        decision = st.selectbox("Decision", ["Investigating", "Reviewed"], key="rq_decision")
        note = st.text_area(
            "Reason / evidence reviewed",
            key="rq_note_" + review.snapshot(file, compound, snapshots[selected])[:12],
        )
        if st.button("Save review decision", key="rq_save", disabled=stale or not note.strip()):
            records.append(
                {
                    "File": file,
                    "Compound": compound,
                    "Decision": decision,
                    "Note": note.strip(),
                    "Snapshot": snapshots[selected],
                    "UTC": datetime.now(timezone.utc).isoformat(),
                }
            )
            st.success("Saved. Save your project to retain the review history.")
            st.rerun()
        st.caption(
            "A decision never removes flags, changes a concentration or excludes a result. "
            "Changed result/method/source snapshots invalidate earlier decisions. Re-extract before signing off a stale method."
        )
        if records:
            history = pd.DataFrame(records)
            st.download_button(
                "Download review history CSV",
                history.to_csv(index=False),
                "review_history.csv",
                "text/csv",
                key="rq_csv",
            )
