# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""One compact endpoint table, with source choices and expandable original evidence."""

from jilfema.streamlit_compat import responsive

import streamlit as st
from jilfema import endpoint_display as D


def render(filtered, base, compounds, groups, levels):
    S = st.session_state
    table = D.candidates(filtered, base)
    choices = dict(S.get("ep_endpoint_choices", {}))
    with st.expander("Choose results and sources"):
        st.caption(
            "Each cell shows one source result. Choose between alternatives here; exposure time, species, endpoint and evidence type remain visible. Records are not averaged."
        )
        alternatives = [(cell, part) for cell, part in table.groupby("_cell", sort=False) if len(part) > 1]
        if alternatives:
            names = list(dict.fromkeys(str(part.iloc[0]["Compound"]) for _, part in alternatives))
            focus = st.selectbox("Review sources for compound", ["All compounds", *names], key="ep_source_focus")
            st.caption(f"Cells with alternative results: {len(alternatives)}. Choices for other compounds remain saved.")
        else:
            focus = "All compounds"
            st.caption("No alternative results under the current filters.")
        for cell, part in alternatives:
            if focus != "All compounds" and str(part.iloc[0]["Compound"]) != focus:
                continue
            row = part.iloc[0]
            options = [""] + part["_choice"].tolist()
            current = choices.get(cell, "")
            if current not in options:
                current = ""
            lookup = {r["_choice"]: r for _, r in part.iterrows()}

            def label(k, lookup=lookup):
                if not k:
                    return "Choose a source result"
                r = lookup[k]
                return " · ".join(
                    str(r.get(c, ""))
                    for c in [
                        "Concentration",
                        "Concentration units",
                        "Evidence type",
                        "Source",
                        "Model / class",
                        "Species / strain",
                        "Duration (h)",
                        "Assay mode",
                        "Receptor subtype",
                        "Reference",
                        "Warnings",
                    ]
                )

            picked = st.selectbox(
                f"{row['Compound']} · {row['Group']} {row['Endpoint']}",
                options,
                index=options.index(current),
                format_func=label,
                key="ep_compact_pick_" + cell + "_" + str(S.get("ep_endpoint_choice_version", 0)),
            )
            if picked:
                choices[cell] = picked
            else:
                choices.pop(cell, None)
        S["ep_endpoint_choices"] = choices
    selected = D.select(table, choices)
    with st.expander("Table options · columns and source labels"):
        include_source = st.checkbox(
            "Show source beside each value",
            False,
            key="ep_compact_inline_source",
            help="Optional source names inside endpoint cells. You can also hide or restore the separate Data Source column below; references remain saved.",
        )
        compact = D.matrix(table, selected, base, compounds, groups, levels, include_source=include_source)
        columns = list(compact)
        # Keep a stable widget even when effect-level/source filters change its options.
        saved = S.get("ep_compact_columns")
        old = S.get("_ep_compact_available", [])
        if saved is not None:
            S["ep_compact_columns"] = [c for c in saved if c in columns] + [c for c in columns if c not in old]
        S["_ep_compact_available"] = columns
        if saved is None:
            S["ep_compact_columns"] = columns
        visible = st.multiselect(
            "Columns to display",
            columns,
            key="ep_compact_columns",
            help="Remove a column with ×; choose it again to restore it. This changes the display and compact export, not your saved evidence.",
        )
    responsive(st.dataframe, compact[visible], hide_index=True, height=min(560, max(180, 38 + 35 * len(compact))), stretch=True)
    st.caption(
        "No data = no evidence under these filters. Choose result = several alternatives. Each displayed number is one record, not a median or a study count. Predictions stay labelled; table choices do not change PNEC/GHS calculations."
    )
    S["ep_compact_table"] = compact[visible]
    S["ep_compact_selected"] = selected.drop(columns=["_cell", "_choice"])
    if visible and not compact.empty:
        csv = D.spreadsheet_safe(compact[visible]).to_csv(index=False).encode("utf-8-sig")
        st.download_button(
            "Download displayed table · CSV", csv, "endpoint_comparison.csv", "text/csv", key="ep_compact_csv"
        )
        output = D.workbook(compact[visible], selected.drop(columns=["_cell", "_choice"]), filtered)
        st.download_button(
            "Download table and evidence · Excel",
            output,
            "endpoint_comparison.xlsx",
            "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
            key="ep_compact_xlsx",
        )
    return S["ep_compact_selected"]
