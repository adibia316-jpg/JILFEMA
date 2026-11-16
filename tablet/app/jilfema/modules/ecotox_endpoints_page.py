"""Filterable effect-concentration evidence for organisms and AR/ER assays."""

from jilfema.streamlit_compat import responsive

import json
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from jilfema import ecotox_endpoints as E
from jilfema.common import show_fig


def render(base, local, labels):
    S = st.session_state
    st.subheader("EC10 / EC50 endpoint table and plots")
    st.caption(
        "Keep cyanobacteria separate from green algae. AR = androgen receptor; ER = estrogen receptor. "
        "Receptor assays are not aquatic-toxicity endpoints. EC10 needs its own source value or fitted dose–response; "
        "it is not calculated from EC50 alone. Fish LC50 retains its LC50 label."
    )
    from jilfema.modules.ecotox_sources_page import panel as source_panel

    source_panel(base)
    with st.expander("Add or import cyanobacteria, AR/ER and other endpoint evidence"):
        st.caption(
            "Add one row per compound/assay/endpoint. Retain species/strain and exposure duration for cyanobacteria, "
            "and receptor subtype and agonist/antagonist/binding mode for AR/ER. Measured and predicted values remain source-labelled. "
            "No validated local cyanobacteria or receptor prediction model is substituted for missing data."
        )
        blank = pd.DataFrame(columns=E.FIELDS)
        entry = st.data_editor(
            blank,
            num_rows="dynamic",
            hide_index=True,
            key="ep_endpoint_entry",
            column_config={
                "Compound": st.column_config.SelectboxColumn(options=base.Compound.tolist()),
                "Group": st.column_config.SelectboxColumn(options=E.GROUPS),
                "Endpoint": st.column_config.SelectboxColumn(
                    options=[
                        "EC10",
                        "EC50",
                        "LC10",
                        "LC50",
                        "IC10",
                        "IC50",
                        "AC10",
                        "AC50",
                        "ErC10",
                        "ErC50",
                        "EyC10",
                        "EyC50",
                    ]
                ),
                "Units": st.column_config.SelectboxColumn(
                    options=["mg/L", "µg/L", "ng/L", "M", "mM", "µM", "nM", "pM", "pEC50"]
                ),
                "Qualifier": st.column_config.SelectboxColumn(options=["=", "<", ">", "<=", ">="]),
                "Assay mode": st.column_config.SelectboxColumn(
                    options=["Growth inhibition", "Agonist", "Antagonist", "Binding", "Unspecified"]
                ),
                "Receptor subtype": st.column_config.SelectboxColumn(
                    options=["AR", "ERα / ESR1", "ERβ / ESR2", "ER (unspecified)", "Not applicable"]
                ),
                "Evidence type": st.column_config.SelectboxColumn(
                    options=["Measured", "Predicted", "Read-across", "Unspecified"]
                ),
                "Value": st.column_config.NumberColumn(format="%.6g"),
                "Duration (h)": st.column_config.NumberColumn(min_value=0.0),
            },
        )
        if st.button("Save endpoint evidence rows", key="ep_endpoint_save"):
            try:
                S["ec_extra_records"] = E.merge(S.get("ec_extra_records", []), E.import_rows(entry, base))
                st.success(
                    "Endpoint evidence saved. Original values, units, qualifiers and sources retained."
                )
            except (ValueError, TypeError, KeyError) as exc:
                st.error(str(exc))
        upload = st.file_uploader(
            "Endpoint evidence CSV or JILFEMA endpoint JSON", type=["csv", "json"], key="ep_endpoint_upload"
        )
        if upload is not None and st.button("Import endpoint evidence", key="ep_endpoint_import"):
            try:
                if upload.name.lower().endswith(".json"):
                    incoming = json.loads(upload.getvalue())
                    if not isinstance(incoming, list):
                        raise ValueError("Use a JILFEMA endpoint evidence JSON export.")
                    # Preserve stored source identity: a JSON file for another structure is not rebound by name.
                    accepted = E.current(incoming, base)
                    if not accepted:
                        raise ValueError("No records match the current names and structures.")
                    new = E.import_rows(pd.DataFrame(accepted), base)
                else:
                    new = E.import_rows(pd.read_csv(upload), base)
                S["ec_extra_records"] = E.merge(S.get("ec_extra_records", []), new)
                st.success("Endpoint evidence imported; no network request made.")
            except (ValueError, TypeError, KeyError) as exc:
                st.error(str(exc))
        st.download_button(
            "Download endpoint CSV template",
            blank.to_csv(index=False).encode("utf-8-sig"),
            "effect_endpoint_template.csv",
            "text/csv",
            key="ep_endpoint_template",
        )
        if S.get("tb_records"):
            from jilfema import toolbox

            tb = toolbox.records_table(toolbox.current_records(S["tb_records"], base))
            if not tb.empty:
                tb = tb[tb.Kind.isin(["Database", "QSAR prediction"])]
                if len(tb):
                    st.markdown("**Use a retrieved Toolbox endpoint**")
                    selected = st.selectbox(
                        "Toolbox record to classify",
                        list(range(len(tb))),
                        format_func=lambda i: " · ".join(
                            str(tb.iloc[i].get(k, "")) for k in ("Compound", "Endpoint", "Value", "Unit")
                        ),
                        key="ep_tb_endpoint_row",
                    )
                    r = tb.iloc[selected]
                    st.caption(
                        "Confirm the biological target, effect level, assay mode and exposure from the original metadata. No automatic organism or endpoint conversion is applied."
                    )
                    grid = st.columns(3)
                    group = grid[0].selectbox("Confirmed organism / target", E.GROUPS, key="ep_tb_group")
                    endpoint = grid[1].selectbox(
                        "Confirmed endpoint",
                        [
                            "EC10",
                            "EC50",
                            "LC10",
                            "LC50",
                            "IC10",
                            "IC50",
                            "AC10",
                            "AC50",
                            "ErC10",
                            "ErC50",
                            "EyC10",
                            "EyC50",
                        ],
                        index=1,
                        key="ep_tb_metric",
                    )
                    mode = grid[2].selectbox(
                        "Confirmed assay mode",
                        ["Unspecified", "Growth inhibition", "Agonist", "Antagonist", "Binding"],
                        key="ep_tb_mode",
                    )
                    grid = st.columns(3)
                    species = grid[0].text_input("Confirmed species / strain", key="ep_tb_species")
                    duration = grid[1].number_input(
                        "Confirmed duration (h); 0 = unspecified", 0.0, value=0.0, key="ep_tb_duration"
                    )
                    target = grid[2].text_input("Confirmed receptor subtype", key="ep_tb_target")
                    if st.button("Add confirmed Toolbox endpoint", key="ep_tb_apply"):
                        try:
                            new = E.toolbox_entry(
                                r.to_dict(), base, group, endpoint, species, duration or None, mode, target
                            )
                            S["ec_extra_records"] = E.merge(S.get("ec_extra_records", []), new)
                            st.success("Toolbox endpoint added with its original metadata and references.")
                        except (ValueError, KeyError, TypeError) as exc:
                            st.error(str(exc))
        st.caption(
            "EPI green-algae rows are never relabelled as cyanobacteria. For online evidence, use the existing "
            "PubChem BioAssay/phenotype workflow or your local Toolbox endpoint retrieval; transfer only explicitly identified assay endpoints with their references."
        )
    st.button(
        "Refresh endpoint view after source retrieval",
        key="ep_endpoint_refresh",
        help="Updates this table from EPI/Toolbox results already retrieved below. Makes no new network request.",
    )
    extra = E.current(S.get("ec_extra_records", []), base)
    from jilfema import episuite

    epi = episuite.matched(S.get("ep_epi_records", []), base)
    table = E.combined(base, local, extra, epi)
    if table.empty:
        st.info("No endpoint data available. Add or retrieve endpoint evidence first.")
        return
    control = st.columns([1, 1.1, 1.3])
    level = control[0].selectbox(
        "Effect level to show",
        ["50%", "10%", "All levels"],
        key="ep_endpoint_level",
        help="50% includes source-labelled EC50, LC50, IC50, AC50, ErC50 or EyC50. Use Measure to show only EC.",
    )
    compounds_mode = control[1].selectbox(
        "Compounds to show", ["All compounds", "Select compounds"], key="ep_endpoint_compound_mode"
    )
    available = base.Compound.tolist()
    compounds = (
        available
        if compounds_mode == "All compounds"
        else control[2].multiselect(
            "Selected compounds", available, default=available[:1], key="ep_endpoint_compounds"
        )
    )
    groups = st.multiselect(
        "Organisms / targets in the table", E.GROUPS, default=E.GROUPS[:4], key="ep_endpoint_groups"
    )
    with st.expander("More filters · endpoint type and data source"):
        measures = list(dict.fromkeys(table.Measure))
        selected_measures = st.multiselect(
            "Measure (EC, LC, IC, AC, ErC, EyC)",
            measures,
            default=measures,
            key="ep_endpoint_measures",
            help="Choose EC and 50% for exact EC50-only rows. LC50 is lethality; ErC/EyC are growth rate/yield, not estrogen receptors.",
        )
        sources = list(dict.fromkeys(table.Source))
        selected_sources = st.multiselect(
            "Endpoint sources", sources, default=sources, key="ep_endpoint_sources"
        )
    levels = [10, 50] if level == "All levels" else [int(level[:2])]
    filtered = E.filtered(table, compounds, groups, levels, selected_measures)
    filtered = filtered[filtered.Source.isin(selected_sources)]
    S["ep_endpoint_table"] = filtered
    front = [
        "Compound",
        "Group",
        "Endpoint",
        "Concentration",
        "Concentration units",
        "Normalised qualifier",
        "Species / strain",
        "Duration (h)",
        "Assay mode",
        "Receptor subtype",
        "Evidence type",
        "Warnings",
        "Source",
        "Model / class",
        "Reference",
        "Source URL",
    ]
    ordered = filtered[[c for c in front if c in filtered] + [c for c in filtered if c not in front]]
    if filtered.empty:
        st.info(
            "No records match these filters. Missing cyanobacteria/AR/ER or EC10 data remain missing, not substituted."
        )
    from jilfema.modules.endpoint_display import render as compact_view

    selected = compact_view(filtered, base, compounds, groups, levels)
    with st.expander("Study details and references"):
        visible_details = st.multiselect(
            "Detail columns", list(ordered), default=front, key="ep_endpoint_detail_columns"
        )
        responsive(st.dataframe, ordered[visible_details], hide_index=True, stretch=True)
        if not ordered.empty and visible_details:
            st.download_button(
                "Download filtered EC10 / EC50 endpoint table",
                ordered[visible_details].to_csv(index=False).encode("utf-8-sig"),
                "filtered_effect_endpoints.csv",
                "text/csv",
                key="ep_endpoint_csv",
            )
    with st.expander("Chart options"):
        plot_mode = st.radio(
            "Chart results",
            ["Selected table results", "All filtered evidence"],
            horizontal=True,
            key="ep_endpoint_chart_mode",
        )
        horizontal = (
            st.radio(
                "Chart layout", ["Horizontal", "Vertical"], horizontal=True, key="ep_endpoint_chart_layout"
            )
            == "Horizontal"
        )
        plot_groups = st.multiselect(
            "Plot only these organisms / targets",
            E.GROUPS,
            default=["Fish", "Daphnia", "Green algae", "Cyanobacteria"],
            key="ep_endpoint_plot_groups",
        )
    from jilfema.modules.episuite_page import colours

    cmap = colours(plot_groups, "ep_endpoint")
    plot_source = selected if plot_mode == "Selected table results" else filtered
    chart = plot_source[
        plot_source.Group.isin(plot_groups) & plot_source["Normalised qualifier"].eq("=")
    ].copy()
    if len(chart) < len(plot_source[plot_source.Group.isin(plot_groups)]):
        st.caption("Qualified bounds are retained in the table and excluded from exact-value bars.")
    if chart.empty:
        st.info("No exact endpoint values for the selected plot groups and filters.")
    chart = chart[pd.to_numeric(chart.Concentration, errors="coerce").gt(0)]
    for unit in list(dict.fromkeys(chart["Concentration units"])):
        data = chart[chart["Concentration units"] == unit].copy()
        fig = go.Figure()
        legends = set()
        for group in plot_groups:
            part = data[data.Group == group]
            # Separate source/model/endpoint contexts; do not silently average repeated observations.
            contexts = [
                "Group",
                "Endpoint",
                "Source",
                "Model / class",
                "Species / strain",
                "Duration (h)",
                "Assay mode",
                "Receptor subtype",
            ]
            for context, subset in part.groupby(contexts, dropna=False, sort=False):
                _, ep, source, model, species, duration, mode, target = context
                subset = subset.copy()
                subset["_observation"] = subset.groupby("Compound", sort=False).cumcount() + 1
                for observation, obs in subset.groupby("_observation", sort=False):
                    hover = (
                        obs[
                            [
                                "Species / strain",
                                "Duration (h)",
                                "Assay mode",
                                "Receptor subtype",
                                "Evidence type",
                                "Warnings",
                                "Source",
                                "Model / class",
                                "Reference",
                            ]
                        ]
                        .astype(str)
                        .to_numpy()
                    )
                    label = f"{group} ({ep})"
                    show_legend = label not in legends
                    legends.add(label)
                    fig.add_bar(
                        x=obs.Concentration if horizontal else obs.Compound.map(labels).fillna(obs.Compound),
                        y=obs.Compound.map(labels).fillna(obs.Compound) if horizontal else obs.Concentration,
                        orientation="h" if horizontal else "v",
                        name=label,
                        legendgroup=label,
                        showlegend=show_legend,
                        marker_color=cmap[group],
                        text=obs.Concentration.map(lambda v: f"{v:.4g}") if len(data) <= 30 else None,
                        textposition="outside",
                        customdata=hover,
                        hovertemplate=("%{y}<br>%{x:.5g} " if horizontal else "%{x}<br>%{y:.5g} ")
                        + unit
                        + "<br>Species: %{customdata[0]}<br>Duration (h): %{customdata[1]}<br>Mode: %{customdata[2]}<br>Target: %{customdata[3]}<br>%{customdata[4]}<br>%{customdata[5]}<br>Source: %{customdata[6]}<br>Model: %{customdata[7]}<br>Reference: %{customdata[8]}<extra>%{fullData.name}</extra>",
                    )
        title = (
            "Aquatic effect concentrations · source endpoint evidence"
            if unit == "mg/L"
            else "AR/ER receptor activity · source assay endpoints"
        )
        fig.update_layout(
            title=title,
            barmode="group",
            xaxis_title="Effect concentration (" + unit + ")" if horizontal else "Compound",
            yaxis_title="Compound" if horizontal else "Effect concentration (" + unit + ")",
            legend_title="Endpoint and source",
            height=max(430, 110 * data.Compound.nunique()) if horizontal else 500,
        )
        if horizontal:
            fig.update_xaxes(type="log", tickformat=".3g", dtick=1)
            fig.update_yaxes(autorange="reversed")
        else:
            fig.update_yaxes(type="log", tickformat=".3g", dtick=1)
        show_fig(fig, key="ep_endpoint_plot_" + unit.replace("/", "_"))
    if extra:
        st.download_button(
            "Save additional endpoint evidence JSON",
            json.dumps(extra, indent=2, ensure_ascii=False),
            "additional_endpoints.json",
            "application/json",
            key="ep_endpoint_json",
        )
        if st.button("Clear additional endpoint evidence", key="ep_endpoint_clear"):
            S.pop("ec_extra_records", None)
            st.rerun()
