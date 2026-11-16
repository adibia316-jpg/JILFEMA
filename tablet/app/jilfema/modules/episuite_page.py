"""EPI Web Suite evidence display; no local fallback masquerades as ECOSAR."""

from jilfema.streamlit_compat import responsive

import hashlib
import json
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from jilfema import episuite as E, online
from jilfema.common import show_fig


def colours(labels, key):
    from jilfema import plotkit as K

    with st.expander("Chart colours · palettes, shades and custom colours"):
        palette = st.selectbox(
            "Colour palette", K.PALETTES, index=K.PALETTES.index("Tableau 10"), key=key + "_palette"
        )
        mode = st.radio(
            "Colour choice", ["Palette", "Custom colours"], horizontal=True, key=key + "_colour_mode"
        )
        chosen = K.palette(palette, max(1, len(labels)))
        if mode == "Custom colours":
            cols = st.columns(min(4, max(1, len(labels))))
            for i, label in enumerate(labels):
                stable = hashlib.sha256(str(label).encode()).hexdigest()[:12]
                chosen[i] = cols[i % len(cols)].color_picker(
                    str(label), chosen[i], key=key + "_custom_" + stable
                )
        st.caption(
            "Continuous palettes provide shades of one or several colours. Custom colours override the palette."
        )
    return dict(zip(labels, chosen))


def endpoint_figure(frame, labels, colmap, orientation="Vertical", log_axis=True, values=True):
    fig = go.Figure()
    contexts = list(
        dict.fromkeys(tuple(r) for r in frame[["Organism", "Duration", "Endpoint"]].fillna("").to_numpy())
    )
    for (chemical_class, organism, duration, endpoint), data in frame.groupby(
        ["ECOSAR class", "Organism", "Duration", "Endpoint"], sort=False, dropna=False
    ):
        names = data.Compound.map(lambda v: labels.get(v, v))
        trace_name = (
            chemical_class
            if len(contexts) == 1
            else chemical_class
            + " · "
            + " · ".join(str(v) or "Not stated" for v in (organism, duration, endpoint))
        )
        horizontal = orientation == "Horizontal"
        fig.add_bar(
            x=data["Concentration (mg/L)"] if horizontal else names,
            y=names if horizontal else data["Concentration (mg/L)"],
            orientation="h" if horizontal else "v",
            name=trace_name,
            marker_color=colmap.get(chemical_class, "#1f6f8b"),
            text=data["Concentration (mg/L)"].map(lambda v: f"{v:.4g}") if values else None,
            textposition="outside" if values else "none",
            customdata=data[["Organism", "Duration", "Endpoint", "Warnings", "Compound"]].to_numpy(),
            hovertemplate=("%{y}: %{x:.6g} mg/L" if horizontal else "%{x}: %{y:.6g} mg/L")
            + "<br>%{customdata[0]} · %{customdata[1]} · %{customdata[2]}<br>%{customdata[3]}<extra>%{fullData.name}</extra>",
        )
    context = contexts[0] if len(contexts) == 1 else None
    title = (
        ("ECOSAR " + str(context[0]).lower() + " " + str(context[1]) + " " + str(context[2]))
        if context
        else "ECOSAR selected organisms and endpoints"
    )
    fig.update_layout(
        title=title + " · separate chemical classes",
        barmode="group",
        xaxis_title="Predicted effect concentration (mg/L)" if orientation == "Horizontal" else "Compound",
        yaxis_title="Compound" if orientation == "Horizontal" else "Predicted effect concentration (mg/L)",
        height=max(480, len(frame.Compound.unique()) * 32) if orientation == "Horizontal" else 520,
    )
    if orientation == "Horizontal":
        fig.update_xaxes(type="log" if log_axis else "linear", tickformat=".3g")
    else:
        fig.update_yaxes(type="log" if log_axis else "linear", tickformat=".3g")
    return fig


def _default_inputs():
    st.session_state["ep_epi_identity"] = "Prefer CAS when available"
    st.session_state["ep_epi_override"] = False


def render(base, labels=None):
    labels = labels or dict(zip(base.Compound, base.Compound))
    st.subheader("EPI Web Suite / ECOSAR results")
    st.caption(
        "Requests go to episuite.dev only when you click Fetch. CAS lookup uses EPI’s packaged identity and "
        "property evidence; structure lookup can use different inputs and produce different values. "
        "No sample files are sent. All ECOSAR predictions remain separate from measured endpoints and the local model."
    )
    st.link_button("Open EPI Web Suite", "https://episuite.dev/")
    selected = st.multiselect(
        "Compounds to retrieve",
        base.Compound.tolist(),
        default=base.Compound.tolist()[:10],
        key="ep_epi_compounds",
    )
    st.button(
        "Set EPI default inputs (CAS preferred, no property overrides)",
        on_click=_default_inputs,
        key="ep_epi_defaults",
    )
    mode = st.radio(
        "EPI identity input",
        ["Prefer CAS when available", "Use the supplied SMILES"],
        horizontal=True,
        key="ep_epi_identity",
    )
    override = st.checkbox(
        "Send current log Kow and solubility as explicit EPI input overrides",
        False,
        key="ep_epi_override",
        help="Leave off to reproduce EPI default property selection. Turning on sends the displayed input values, not log D.",
    )
    extended = st.checkbox(
        "Also retrieve physical properties and additional fate models",
        False,
        key="ep_epi_extended",
        help="Adds melting/boiling point, vapour pressure, Henry constant, log Koa, atmospheric/volatilisation estimates and available hydrolysis information. Unsupported modules are disclosed.",
    )
    if not online.enabled():
        st.info(
            "Enable Online look-ups in Online services to fetch. Previously saved JSON/ECOSAR CSV can be imported offline."
        )
    fresh = st.checkbox(
        "Refresh from EPI instead of reusing the local 30-day response cache", False, key="ep_epi_fresh"
    )
    if st.button(
        "Fetch EPI Suite / ECOSAR predictions",
        type="primary",
        disabled=not online.enabled() or not selected,
        key="ep_epi_fetch",
    ):
        records = st.session_state.get("ep_epi_records", [])
        errors = []
        bar = st.progress(0.0)
        for i, (_, row) in enumerate(base[base.Compound.isin(selected)].iterrows()):
            try:
                result = E.lookup(
                    row,
                    prefer_cas=mode.startswith("Prefer"),
                    overrides=override,
                    extended=extended,
                    refresh=fresh,
                )
                records = [r for r in records if r["Compound"] != row["Compound"]] + [result]
            except Exception as exc:
                # A failed new request must not leave an old successful result labelled as the new run.
                records = [r for r in records if r["Compound"] != row["Compound"]]
                errors.append(f"{row['Compound']}: {exc}")
            bar.progress((i + 1) / len(selected))
        bar.empty()
        st.session_state["ep_epi_records"] = records
        st.session_state["ep_epi_errors"] = errors
    with st.expander("Import saved EPI results for offline use"):
        uploaded = st.file_uploader("EPI JSON or ECOSAR CSV", type=["json", "csv"], key="ep_epi_upload")
        if uploaded is not None and st.button("Import EPI results", key="ep_epi_import"):
            try:
                imported = (
                    E.import_csv(uploaded.getvalue(), base)
                    if uploaded.name.lower().endswith(".csv")
                    else E.import_json(uploaded.getvalue(), base)
                )
                names = {r["Compound"] for r in imported}
                st.session_state["ep_epi_records"] = [
                    r for r in st.session_state.get("ep_epi_records", []) if r["Compound"] not in names
                ] + imported
                st.success("Referenced EPI results imported; no network request made.")
            except (ValueError, KeyError, TypeError) as exc:
                st.error(str(exc))
    for error in st.session_state.get("ep_epi_errors", []):
        st.warning(error)
    saved = st.session_state.get("ep_epi_records", [])
    records = E.matched(saved, base)
    if len(records) < len(saved):
        st.warning(
            "Some saved results belong to a different compound name/structure and are hidden. Fetch or import again."
        )
    if not records:
        st.info(
            "Fetch or import EPI results. The app does not substitute local narcosis values for unavailable ECOSAR predictions."
        )
        return
    for r in records:
        if r.get("Import note"):
            st.caption(r["Import note"])
        if r.get("Service status") == "degraded":
            st.caption(
                "The EPI service reports degraded availability. Review individual module outputs and errors."
            )
        for alert in r["payload"].get("ecosar", {}).get("alerts") or []:
            st.warning(r["Compound"] + ": " + str(alert))
        if r["Identity check"] != "Structure identity matched":
            st.info(r["Compound"] + ": " + r["Identity check"])
        for key, value in r["payload"].items():
            if isinstance(value, dict) and (value.get("error") or value.get("code") == "estimation_failed"):
                st.warning(f"{r['Compound']} / {key}: {value.get('message') or value.get('error')}")
    with st.expander("Request provenance · exact inputs, versions and source outputs"):
        st.dataframe(E.inputs_table(records), hide_index=True)
        st.caption(
            "Selected properties are the values returned by EPI. Compare identity mode, overrides, molecular weight/formula, selected log Kow/solubility, model versions and retrieval time. A cached response can predate a provider update."
        )
        st.download_button(
            "Download exact EPI input/provenance comparison",
            E.inputs_table(records).to_csv(index=False).encode(),
            "epi_inputs_and_provenance.csv",
            "text/csv",
            key="ep_epi_inputs_csv",
        )
        for r in records:
            with st.expander(r["Compound"] + " · source model output"):
                st.json(r["payload"])
    with st.expander("Compare with an EPI website export or another saved run"):
        st.caption(
            "Import the website JSON/ECOSAR CSV to compare the same compound, class, organism, duration and endpoint. Values remain unchanged; missing rows are not filled with zeros. Images alone do not contain the complete inputs or precision."
        )
        comparison = st.file_uploader(
            "Reference EPI result (JSON or ECOSAR CSV)", type=["json", "csv"], key="ep_epi_compare_file"
        )
        if comparison is not None:
            try:
                refs = (
                    E.import_csv(comparison.getvalue(), base)
                    if comparison.name.lower().endswith(".csv")
                    else E.import_json(comparison.getvalue(), base)
                )
                delta = E.compare_results(records, refs)
                st.dataframe(
                    delta,
                    hide_index=True,
                    column_config={
                        c: st.column_config.NumberColumn(format="%.6g")
                        for c in delta
                        if c.startswith(("Current", "Reference", "Difference"))
                    },
                )
                st.dataframe(E.inputs_table(refs), hide_index=True)
                st.download_button(
                    "Download EPI result differences",
                    delta.to_csv(index=False).encode(),
                    "epi_result_comparison.csv",
                    "text/csv",
                    key="ep_epi_comparison_csv",
                )
            except (ValueError, TypeError, KeyError) as exc:
                st.error(f"EPI comparison: {exc}")
    tox = E.toxicity(records)
    props = E.properties(records)
    if not props.empty:
        st.subheader("EPI bioconcentration and environmental fate")
        compound = st.selectbox(
            "Compound for fate summary", list(dict.fromkeys(props.Compound)), key="ep_epi_fate_compound"
        )
        summary = props[props.Compound == compound]
        cards = st.columns(4)
        for card, (prop, role, label) in zip(
            cards,
            [
                ("BCF", "Estimated", "BCF · EPI aggregate (L/kg)"),
                ("BAF", "Estimated", "BAF · EPI aggregate (L/kg)"),
                ("Log Koc", "Selected", "Log Koc · EPI selected"),
                ("Log Kow", "Selected", "Log Kow · EPI selected"),
            ],
        ):
            subset = summary[(summary.Property == prop) & (summary.Role == role)]
            card.metric(label, f"{subset.Value.iloc[0]:.4g}" if len(subset) else "Not returned")
        st.caption(
            "BCF and BAF are distinct. The detailed table retains regression and Arnot–Gobas variants, trophic levels and biotransformation assumptions separately. Fish biotransformation half-life is not an environmental degradation half-life."
        )
        for r in records:
            hydro = r["payload"].get("hydrolysis") or {}
            if hydro.get("disposition") == "detected-only":
                st.info(
                    r["Compound"]
                    + ": HYDROWIN detected a hydrolysable group but cannot estimate rates for this structure. No hydrolysis half-life is invented."
                )
        with st.expander(
            "EPI fate and property evidence · selected, estimated and packaged values", expanded=True
        ):
            front = [
                "Compound",
                "Property",
                "Value",
                "Units",
                "Role",
                "Evidence type",
                "Model / source",
                "Reference",
            ]
            ordered = props[[c for c in front if c in props] + [c for c in props if c not in front]]
            st.dataframe(
                ordered,
                hide_index=True,
                column_config={
                    "Value": st.column_config.NumberColumn(format="%.5g"),
                    "Source URL": st.column_config.LinkColumn("Source record"),
                },
            )
            st.download_button(
                "Download EPI property evidence CSV",
                props.to_csv(index=False),
                "epi_property_evidence.csv",
                "text/csv",
                key="ep_epi_props_csv",
            )
    if tox.empty:
        st.warning(
            "EPI returned no usable ECOSAR organic-class predictions. Inspect the source output; no local fallback is applied."
        )
    else:
        st.warning(
            "ECOSAR values are predictions. Retain solubility, domain and model alerts; do not average classes or treat them as measured data. Green algae predictions are not cyanobacteria-specific results."
        )
        with st.expander("Chemical family versus ECOSAR model classes"):
            st.markdown(
                "A compound can match several ECOSAR functional-group models. These are not alternative identities, purity grades or pharmaceutical families. For example, clarithromycin is a macrolide antibiotic; its amine and lactone groups can lead to Aliphatic Amines and Esters model rows. Keep applicable class predictions and domain/solubility warnings separate. Do not average classes or choose one solely because it is popular or gives a lower concentration."
            )
            st.caption(
                "For biological interpretation, compare reliable measured endpoints for the relevant species and exposure. An abstract alone does not supply a verified numerical EC50."
            )
        st.session_state["ep_epi_toxicity"] = tox
        classes = st.multiselect(
            "ECOSAR classes to display",
            list(dict.fromkeys(tox["ECOSAR class"])),
            default=list(dict.fromkeys(tox["ECOSAR class"])),
            key="ep_epi_classes",
        )
        acute = st.checkbox("Show LC50/EC50 only (hide ChV)", True, key="ep_epi_acute")
        shown = tox[tox["ECOSAR class"].isin(classes)]
        if acute:
            shown = shown[shown.Endpoint.str.upper().isin(["LC50", "EC50"])]
        front = [
            "Compound",
            "ECOSAR class",
            "Organism",
            "Duration",
            "Endpoint",
            "Concentration (mg/L)",
            "Max log Kow",
            "Warnings",
            "EPI selected log Kow",
            "EPI selected solubility (mg/L)",
        ]
        responsive(
            st.dataframe,
            shown[front],
            hide_index=True,
            stretch=True,
            column_config={"Concentration (mg/L)": st.column_config.NumberColumn(format="%.4g")},
        )
        with st.expander("ECOSAR plot controls · organisms, endpoints and compounds", expanded=True):
            c = st.columns(3)
            organisms = list(dict.fromkeys(shown.Organism))
            organism = (
                c[0].selectbox("Organism to plot", organisms, key="ep_epi_plot_organism")
                if organisms
                else None
            )
            subset = shown[shown.Organism.eq(organism)]
            durations = list(dict.fromkeys(subset.Duration.fillna("")))
            duration = (
                c[1].selectbox(
                    "Exposure duration to plot",
                    durations,
                    format_func=lambda v: v or "Not stated by source",
                    key="ep_epi_plot_duration",
                )
                if durations
                else None
            )
            endpoints = list(dict.fromkeys(subset.loc[subset.Duration.fillna("").eq(duration), "Endpoint"]))
            endpoint = (
                c[2].selectbox("Endpoint to plot", endpoints, key="ep_epi_plot_endpoint")
                if endpoints
                else None
            )
            compare = st.checkbox(
                "Compare several organism / duration / endpoint contexts", False, key="ep_epi_plot_compare"
            )
            contexts = []
            if compare:
                options = list(
                    dict.fromkeys(
                        tuple(r) for r in shown[["Organism", "Duration", "Endpoint"]].fillna("").to_numpy()
                    )
                )
                contexts = st.multiselect(
                    "Source endpoint contexts",
                    options,
                    default=options[:3],
                    format_func=lambda v: " · ".join(x or "Not stated" for x in v),
                    key="ep_epi_plot_contexts",
                )
            c = st.columns(3)
            compounds = c[0].multiselect(
                "Compounds in ECOSAR plot",
                list(dict.fromkeys(shown.Compound)),
                default=list(dict.fromkeys(shown.Compound)),
                key="ep_epi_plot_compounds",
            )
            orientation = c[1].radio(
                "ECOSAR chart orientation",
                ["Vertical", "Horizontal"],
                horizontal=True,
                key="ep_epi_plot_orientation",
            )
            log_axis = c[2].checkbox("Log concentration axis", True, key="ep_epi_plot_log")
            values = c[2].checkbox(
                "Show concentration labels", len(compounds) <= 10, key="ep_epi_plot_values"
            )
        colmap = colours(classes, "ep_epi")
        if compare:
            selected_contexts = set(contexts)
            plotted = shown.loc[
                pd.Series(
                    [
                        tuple(r) in selected_contexts
                        for r in shown[["Organism", "Duration", "Endpoint"]]
                        .fillna("")
                        .itertuples(index=False, name=None)
                    ],
                    index=shown.index,
                    dtype=bool,
                )
            ]
        else:
            plotted = shown[
                shown.Organism.eq(organism)
                & shown.Duration.fillna("").eq(duration)
                & shown.Endpoint.eq(endpoint)
            ]
        plotted = plotted[plotted.Compound.isin(compounds)]
        if plotted.empty:
            st.info(
                "No ECOSAR results match these plot selections. Green algae are not substituted for cyanobacteria."
            )
        else:
            fig = endpoint_figure(plotted, labels, colmap, orientation, log_axis, values)
            show_fig(fig, key="ep_epi_endpoint_fig")
        st.caption(
            "Each chemical class and organism/duration/endpoint context is kept separate. No class average is calculated. "
            "Uncheck the LC50/EC50-only table filter to make returned chronic endpoints available. ECOSAR green algae results are not cyanobacteria-specific predictions."
        )
        st.download_button(
            "Download all ECOSAR endpoints and references",
            tox.to_csv(index=False),
            "ecosar_predictions.csv",
            "text/csv",
            key="ep_epi_tox_csv",
        )
    st.download_button(
        "Save full EPI evidence for offline reuse (JSON)",
        json.dumps(records, indent=2, ensure_ascii=False),
        "epi_evidence.json",
        "application/json",
        key="ep_epi_json",
    )
