"""🐟 Ecotoxicology → 🔮 Fate & toxicity prediction: EPI Suite / ECOSAR-style screening estimates for a list of
compounds (log Kow, solubility, Koc, BCF, fish / Daphnia / algae acute toxicity, biodegradation alerts, GHS class,
PBT screening, screening PNEC), with measured values typed in replacing the estimates."""

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from jilfema import ecopredict as E
from jilfema.common import show_fig
from jilfema.ms import props as P
from jilfema.ms import props_export as X

S = st.session_state
EDIT = ["Log Kow", "pKa (acid)", "pKa (base)", "Water solubility (mol/L)"] + E.MEASURED


def _predict(base, ph, use_logd):
    rows = [P.finish(dict(r), ph) for _, r in base.iterrows()]
    return E.table(pd.DataFrame(rows), use_logd)


def page(df=None):
    from jilfema.modules import props_page as PP
    from jilfema.ms import insilico
    st.caption("Screening estimates of environmental fate and acute aquatic toxicity from the structure, in the "
               "spirit of the US EPA EPI Suite and ECOSAR, with published open equations (method and reference under "
               "*How the estimates are made*). Type measured values where you have them: everything is recalculated. "
               "Use the results to prioritise compounds, not as measured data.")
    if not insilico.available():
        from jilfema.platform import RDKIT_MISSING
        st.warning(RDKIT_MISSING + " The predictions need it to read the structures.")
        return
    names, extra = PP._input()
    c = st.columns([1, 1.4, 2])
    ph = c[0].number_input("pH of the water", 4.0, 10.0, 7.0, 0.1, key="ep_ph")
    use_logd = c[1].checkbox("Ionised compounds: use log D", True, key="ep_logd",
                             help="Sorption, bioconcentration and narcosis depend on the neutral form; log D at the "
                                  "chosen pH is used for compounds that are mostly ionised.")
    if c[2].button(f"🔮 Predict ({len(names)} compound(s))", key="ep_go", type="primary", disabled=len(names) == 0,
                   use_container_width=True):
        bar = st.progress(0.0)
        base, missing = P.table(names, ph, [], progress=lambda f, n: bar.progress(f, text=n))
        bar.empty()
        base = PP._apply_upload_columns(base, extra, names)
        for col in E.MEASURED:
            base[col] = np.nan
        S["ep_base"], S["ep_missing"], S["ep_ver"] = base, missing, S.get("ep_ver", 0) + 1
    base = S.get("ep_base")
    if base is None or base.empty:
        if S.get("ep_missing"):
            st.warning("Not found: " + ", ".join(S["ep_missing"]))
            found = PP.find_missing_online(S["ep_missing"], "ep_web_initial")
            if found is not None:
                more, still = P.table(found, ph, [])
                for col in E.MEASURED:
                    more[col] = np.nan
                S["ep_base"], S["ep_missing"] = more, still
                S["ep_ver"] = S.get("ep_ver", 0) + 1
                st.rerun()
        return
    if S.get("ep_missing"):
        st.warning("Not found: " + ", ".join(S["ep_missing"]) + " — give the SMILES instead.")
        found = PP.find_missing_online(S["ep_missing"], "ep_web")
        if found is not None:
            more, still = P.table(found, ph, [])
            for col in E.MEASURED:
                more[col] = np.nan
            base = pd.concat([base, more], ignore_index=True)
            S["ep_base"] = base
            S["ep_missing"] = [m for m in S["ep_missing"] if m not in set(found["Query"])] + still
            S["ep_ver"] = S.get("ep_ver", 0) + 1
    from jilfema.modules.property_sources import preferences
    preferred,alternatives=preferences('ep_lookup')
    from jilfema import online
    if online.enabled() and st.button("🌐 Complete from the internet (measured pKa, log Kow, solubility, CAS, use)",
                                      key="ep_full"):
        bar = st.progress(0.0)
        meas = base[E.MEASURED].copy()
        base, msgs = P.enrich_online(base, ph, fragments=False, preferred=preferred, alternatives=alternatives, progress=lambda f, n: bar.progress(f, text=n))
        bar.empty()
        for col in E.MEASURED:
            base[col] = meas[col].values
        for m in msgs[:10]:
            st.warning(m)
        S["ep_base"], S["ep_ver"] = base, S.get("ep_ver", 0) + 1
    elif not online.enabled():
        st.caption("Optional: switch on *Online look-ups* (sidebar → ⚙️ Online services) to replace the estimates by "
                   "measured pKa, log Kow and solubility from PubChem for any compound.")
    guessed = base[base["Matched as"].astype(str).str.startswith("closest")]
    if len(guessed):
        st.info("Matched by the closest spelling — check: " + "; ".join(
            m.split(": ", 1)[1] for m in guessed["Matched as"]))
    with st.expander("✏️ Measured values (replace the estimates)"):
        ed = st.data_editor(base[["Compound"] + EDIT], hide_index=True, disabled=["Compound"],
                            key=f"ep_ed_{S.get('ep_ver', 0)}",
                            column_config={c: st.column_config.NumberColumn(format="%.4g") for c in EDIT})
        from jilfema.property_evidence import capture_edits
        base = capture_edits(base,ed,EDIT)
        S['ep_base'] = base
        st.caption("Log Kow and pKa change speciation, log D, Koc, BCF and the predicted toxicity; measured L(E)C50 "
                   "values replace the predicted ones in the lowest value, GHS class, PNEC and the T criterion.")
    from jilfema.modules.property_sources import panel as evidence_panel
    base=evidence_panel(base,ph,'ep_sources')
    S['ep_base']=base
    if S.pop('ep_sources_needs_rerun',False):
        S['ep_ver']=S.get('ep_ver',0)+1
        st.rerun()
    res = _predict(base, ph, use_logd)
    S["ep_result"] = res

    allc = [X.STRUCT] + E.COLUMNS + [c for c in E.EXTRA + E.MEASURED if c not in E.COLUMNS]
    c = st.columns([5, 1, 1])
    cols = c[0].multiselect("Columns (in this order; remove ✕ or add any)", allc, default=E.COLUMNS + ["Reference", "Property sources"], key="ep_cols")
    if c[1].button("All", key="ep_all", use_container_width=True):
        S["ep_cols"] = allc
        st.rerun()
    if c[2].button("Default", key="ep_def", use_container_width=True):
        S["ep_cols"] = list(E.COLUMNS) + ["Reference", "Property sources"]
        st.rerun()
    shown = [x for x in cols if x != X.STRUCT and x in res.columns]
    ren = {"Log D (pH)": f"Log D (pH {ph:g})", "Speciation (pH)": f"Speciation (pH {ph:g})"}
    view = res[shown].rename(columns=ren)
    st.dataframe(view, hide_index=True)

    # charts (collected in the chart gallery too)
    tox = res[["Compound"] + [f"{ep} (mg/L)" for ep in E.ENDPOINTS]].melt("Compound", var_name="Endpoint",
                                                                           value_name="mg/L")
    fig = go.Figure()
    for ep, colr in zip(E.ENDPOINTS, ["#1f6f8b", "#edae49", "#2a9d8f"]):
        d = tox[tox["Endpoint"] == f"{ep} (mg/L)"]
        fig.add_bar(x=d["Compound"], y=d["mg/L"], name=ep, marker_color=colr)
    for v, lab in ((1, "GHS Acute 1"), (10, "Acute 2"), (100, "Acute 3")):
        fig.add_hline(y=v, line_dash="dot", line_color="#d1495b", annotation_text=lab, annotation_position="right")
    fig.update_yaxes(type="log", title="Predicted acute L(E)C50 (mg/L)")
    fig.update_layout(title="Predicted acute aquatic toxicity (narcosis QSARs; measured where given)",
                      barmode="group", height=460, legend_title="")
    show_fig(fig, key="ep_tox_fig")
    fig2 = go.Figure(go.Scatter(x=res["Log Kow"], y=res["Lowest L(E)C50 (mg/L)"], mode="markers+text",
                                text=res["Compound"], textposition="top center", marker=dict(size=11,
                                color=["#d1495b" if p.startswith(("PBT", "vPvB")) else "#1f6f8b"
                                       for p in res["PBT screening"]])))
    fig2.add_vline(x=4.5, line_dash="dot", annotation_text="B (log Kow 4.5)")
    fig2.add_hline(y=0.1, line_dash="dot", annotation_text="T screening (0.1 mg/L)")
    fig2.update_yaxes(type="log", title="Lowest L(E)C50 (mg/L)")
    fig2.update_layout(title="PBT screening: bioaccumulation vs toxicity", xaxis_title="log Kow", height=460)
    show_fig(fig2, key="ep_pbt_fig")

    # preview and downloads
    exp = X.frame_for_export(res, cols).rename(columns=ren)
    ecols = [ren.get(x, x) for x in cols]
    title = st.text_input("Title", "Predicted environmental fate and acute aquatic toxicity (screening)", key="ep_title")
    notes = E.__doc__.split("Methods", 1)[1].strip() if st.checkbox("Add the methods", True, key="ep_notes") else ""
    with st.expander("👁️ Preview (as it will be printed)", expanded=False):
        st.image(X.to_png(exp.head(30), ecols, title, dpi=110), use_container_width=True)
    c = st.columns(6)
    c[0].download_button("⬇️ CSV", view.to_csv(index=False).encode("utf-8"), "fate_toxicity_predictions.csv",
                         "text/csv", key="ep_csv", use_container_width=True)
    for col, (lab, ext, mime) in zip(c[1:5], [
            ("⬇️ Excel", "xlsx", "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"),
            ("⬇️ Word", "docx", "application/vnd.openxmlformats-officedocument.wordprocessingml.document"),
            ("⬇️ PDF", "pdf", "application/pdf"), ("⬇️ PNG", "png", "image/png")]):
        try:
            data = {"xlsx": lambda: X.to_excel(exp, ecols, title, notes),
                    "docx": lambda: X.to_docx(exp, ecols, title, notes),
                    "pdf": lambda: X.to_pdf(exp, ecols, title, notes, "A3" if len(ecols) > 14 else "A4"),
                    "png": lambda: X.to_png(exp, ecols, title)}[ext]()
            col.download_button(lab, data, f"fate_toxicity_predictions.{ext}", mime, key=f"ep_dl_{ext}",
                                use_container_width=True)
        except Exception as e:  # noqa: BLE001
            col.warning(f"{ext}: {e}")
    if c[5].button("Use as data table", key="ep_to_df", use_container_width=True,
                   help="For the PNEC, risk-quotient or chart pages"):
        S["df"] = view
        S["data_name"] = "Fate and toxicity predictions"
        S["data_version"] = S.get("data_version", 0) + 1
        st.success("Loaded as the current data table.")
    with st.expander("How the estimates are made (methods and references)"):
        st.markdown(E.__doc__.split("Methods", 1)[1].replace("\n- ", "\n\n- "))
        st.caption("Screening estimates (as EPI Suite / ECOSAR results): report them as predicted, with the method, "
                   "and prefer measured data. The narcosis QSARs give the minimum (baseline) toxicity; hormones, "
                   "pharmaceuticals and pesticides with specific modes of action are often far more toxic.")
