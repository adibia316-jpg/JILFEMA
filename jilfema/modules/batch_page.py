"""🧰 Templates & batch: save the settings of a page as a reusable template, and run the same dose-response or
calibration analysis on many compounds, analytes or files at once."""

import json

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from jilfema import batch as B
from jilfema import ecotox as E
from jilfema import templates as T
from jilfema.common import download_df, numeric_cols, read_table_clean, show_fig
from jilfema.platform import IS_BROWSER

S = st.session_state
COLORS = ["#1f6f8b", "#d1495b", "#2a9d8f", "#e9c46a", "#6a4c93", "#f4a261", "#264653", "#8ab17d"]


def render(df):
    st.header("Templates & batch")
    t1, t2, t3 = st.tabs(["📑 Templates (reuse settings)", "📉 Batch: dose-response", "📏 Batch: calibration"])
    with t1:
        templates_tab()
    with t2:
        dose_tab(df)
    with t3:
        calibration_tab(df)


# ------------------------------------------------------------------------------------------------ templates
def _templates():
    if IS_BROWSER:
        return S.setdefault("_templates", [])
    return T.load_all()


def _apply(tpl):
    from jilfema import activity
    n = T.apply(S, tpl, S.get("_page_names", []))
    activity.log("Template applied", f"{tpl['name']} ({n} settings, page {tpl['page']})")
    S["_tpl_msg"] = f"Applied “{tpl['name']}”: {n} settings. Its page is now open."


def _delete(tpl):
    if IS_BROWSER:
        S["_templates"] = [t for t in S.get("_templates", []) if t["name"] != tpl["name"]]
    else:
        T.delete(tpl["name"])


def templates_tab():
    st.caption("A template keeps the **settings of one page** — models, tests, ECx values, limits, columns, "
               "chart options — under a name, so a routine analysis (e.g. *Algae test OECD 201*, *Daphnia 48 h*, "
               "*Pesticide MRM batch*) is set up again in one click on new data. Templates contain settings only, "
               "never data." + ("" if IS_BROWSER else " They are stored in ~/.jilfema/templates on this computer."))
    msg = S.pop("_tpl_msg", None)
    if msg:
        st.success(msg)
    pages = sorted({p for p in S.get(T.PAGE_OF, {}).values() if p and p not in ("Templates & batch", "Help")})
    st.markdown("**Save a template**")
    if not pages:
        st.info("Use a page first (choose its settings), then come back here to save them as a template.")
    else:
        c1, c2 = st.columns([1, 1.4])
        page = c1.selectbox("Settings of the page", pages, key="tpl_page")
        name = c2.text_input("Template name", key="tpl_name", placeholder="e.g. Algae test OECD 201")
        note = st.text_input("Note (optional)", key="tpl_note", placeholder="what it is for, which guideline…")
        settings = T.page_settings(S, page)
        with st.expander(f"{len(settings)} settings will be saved"):
            st.json(json.loads(json.dumps(T._enc(settings))), expanded=False)
        if st.button("💾 Save the template", key="tpl_save", disabled=not name.strip() or not settings):
            tpl = T.make(S, page, name.strip(), note)
            if IS_BROWSER:
                S["_templates"] = [t for t in S.get("_templates", []) if t["name"] != tpl["name"]] + [tpl]
            else:
                T.save(tpl)
            st.success(f"Saved “{tpl['name']}”.")
    st.markdown("**Your templates**")
    tpls = _templates()
    if not tpls:
        st.caption("No templates yet.")
    for i, tpl in enumerate(tpls):
        with st.container(border=True):
            c1, c2, c3, c4 = st.columns([3, 1, 1, 1])
            c1.markdown(f"**{tpl['name']}** — {tpl['page']}  \n"
                        f"<span style='font-size:0.85em;color:#666'>{tpl.get('note', '')} · "
                        f"{len(tpl['settings'])} settings · saved {tpl.get('saved', '')[:16]}</span>",
                        unsafe_allow_html=True)
            c2.button("▶️ Apply", key=f"tpl_apply_{i}", on_click=_apply, args=(tpl,))
            c3.download_button("⬇️ Share", json.dumps(tpl, ensure_ascii=False, indent=1), f"{T._safe(tpl['name'])}.json",
                               "application/json", key=f"tpl_dl_{i}")
            c4.button("🗑️ Delete", key=f"tpl_del_{i}", on_click=_delete, args=(tpl,))
    up = st.file_uploader("Import a template (.json)", type=["json"], key="tpl_up")
    if up is not None and st.button("Import", key="tpl_import"):
        try:
            tpl = T.parse(up.getvalue().decode("utf-8"))
            if IS_BROWSER:
                S.setdefault("_templates", []).append(tpl)
            else:
                T.save(tpl)
            st.success(f"Imported “{tpl['name']}”.")
        except (ValueError, UnicodeDecodeError) as e:
            st.error(str(e))


# ------------------------------------------------------------------------------------------------ data source
def _source(df, prefix, example):
    """Current data, several files (one group per file), or the example. Returns a DataFrame or None."""
    how = st.radio("Data", ["Current data set", "Several files (one per compound/analyte/plate)", "Example"],
                   horizontal=True, key=f"{prefix}_src")
    if how == "Example":
        return example()
    if how.startswith("Several"):
        ups = st.file_uploader("Files (CSV or Excel, same columns)", type=["csv", "txt", "xlsx", "xls"],
                               accept_multiple_files=True, key=f"{prefix}_files")
        frames = []
        for u in ups or []:
            try:
                frames.append((u.name.rsplit(".", 1)[0], read_table_clean(u)))
            except Exception as e:  # noqa: BLE001
                st.error(f"{u.name}: {e}")
        if frames:
            st.caption(f"{len(frames)} files combined; the file name is in the column **Source**.")
            return B.stack_files(frames)
        return None
    if df is None or df.empty:
        st.info("Load data in the sidebar, choose *Several files*, or try the *Example*.")
        return None
    return df


# ------------------------------------------------------------------------------------------------ dose-response
def dose_tab(df):
    st.caption("EC10/EC50 for many compounds, species, plates or files at once: every group gets the same models "
               "and settings, the best model is chosen by AIC, and all results come in one table and one chart. "
               "The calculations are those of *🐟 Ecotoxicology → Dose-response* (validated against R drc).")
    d = _source(df, "bdr", B.example_dose_response)
    if d is None:
        return
    num = numeric_cols(d)
    other = [c for c in d.columns if c not in num]
    c1, c2, c3 = st.columns(3)
    group = c1.selectbox("Group by (one curve each)", other or ["(none)"], key="bdr_group")
    conc = c2.selectbox("Concentration", num, key="bdr_conc")
    kind = c3.radio("Response", ["Continuous (e.g. % inhibition, growth rate)", "Quantal (affected / total)"],
                    key="bdr_kind")
    c1, c2, c3 = st.columns(3)
    if kind.startswith("Continuous"):
        resp = c1.selectbox("Response column", [c for c in num if c != conc], key="bdr_resp")
        aff = tot = None
        limits = c2.radio("Model limits", list(B.LIMITS), index=1, key="bdr_lim",
                          help="As on the Dose-response page: 2 parameters for data already in % effect.")
    else:
        resp = None
        aff = c1.selectbox("Affected", [c for c in num if c != conc], key="bdr_aff")
        tot = c2.selectbox("Total", [c for c in num if c not in (conc, aff)], key="bdr_tot")
        limits = list(B.LIMITS)[1]
    models = c3.multiselect("Models", list(E.MODELS), default=list(E.MODELS), key="bdr_models")
    c1, c2 = st.columns(2)
    ecx_txt = c1.text_input("ECx", "10, 50", key="bdr_ecx")
    scale = "linear" if c2.radio("CI", ["log scale", "linear (as R drc)"], horizontal=True,
                                 key="bdr_ci").startswith("linear") else "log"
    try:
        ecx = [float(v) for v in ecx_txt.replace(";", ",").split(",") if v.strip()]
    except ValueError:
        st.warning("ECx: numbers between 0 and 100, separated by commas.")
        return
    if not models or not ecx or not all(0 < v < 100 for v in ecx):
        st.warning("Choose models and ECx values between 0 and 100.")
        return
    if st.button("▶️ Run the batch", type="primary", key="bdr_go"):
        bar = st.progress(0.0, text="Fitting…")
        tab, fits = B.dose_response(d, None if group == "(none)" else group, conc, resp, aff, tot, models, ecx,
                                    scale, limits, progress=lambda f: bar.progress(f, text="Fitting…"))
        bar.empty()
        S["bdr_result"] = (tab, fits, conc)
        from jilfema import activity
        activity.log("Batch dose-response", f"{len(tab)} groups; models {', '.join(models)}; {limits}")
    res = S.get("bdr_result")
    if not res:
        return
    tab, fits, conc_col = res
    st.dataframe(tab.style.format({c: "{:.4g}" for c in tab.columns if tab[c].dtype.kind == "f"}), hide_index=True)
    download_df(tab, "batch_dose_response")
    if fits:
        fig = go.Figure()
        for i, (g, f) in enumerate(fits.items()):
            col = COLORS[i % len(COLORS)]
            pos = f.x[f.x > 0]
            xs = np.geomspace(pos.min() / 2, pos.max() * 2, 200)
            fig.add_scatter(x=np.where(f.x > 0, f.x, pos.min() / 3), y=f.y, mode="markers", name=str(g),
                            legendgroup=str(g), marker=dict(color=col, size=7, opacity=0.7))
            fig.add_scatter(x=xs, y=f.predict(xs), mode="lines", legendgroup=str(g), showlegend=False,
                            line=dict(color=col, width=2))
        fig.update_layout(title="Concentration-response curves (best model per group)", xaxis_type="log",
                          xaxis_title=f"{conc_col} (controls drawn at the left)", yaxis_title="Response", height=480)
        show_fig(fig, key="bdr_fig")


# ------------------------------------------------------------------------------------------------ calibration
def calibration_tab(df):
    st.caption("One calibration line per analyte, LOD/LOQ, and every sample quantified with its 95 % confidence "
               "interval. Use one table with a column for the analyte: standards have a concentration, samples "
               "have it **empty** (their concentration is calculated).")
    d = _source(df, "bcal", B.example_calibration)
    if d is None:
        return
    num = numeric_cols(d)
    other = [c for c in d.columns if c not in num]
    c1, c2, c3, c4 = st.columns(4)
    analyte = c1.selectbox("Analyte", other or ["(none)"], key="bcal_an")
    sample = c2.selectbox("Sample name", ["(row number)"] + [c for c in other if c != analyte], key="bcal_sample")
    conc = c3.selectbox("Concentration (empty for samples)", num, key="bcal_conc")
    resp = c4.selectbox("Response (area, height…)", [c for c in num if c != conc], key="bcal_resp")
    weight = st.radio("Weighting", ["None", "1/x", "1/x²"], horizontal=True, key="bcal_w",
                      help="Weighted fits give no confidence interval for the samples here; use the Calibration page "
                           "for the full weighted treatment.")
    if st.button("▶️ Run the batch", type="primary", key="bcal_go"):
        cal, unk = B.calibration(d, None if analyte == "(none)" else analyte, conc, resp,
                                 None if sample == "(row number)" else sample, weight)
        S["bcal_result"] = (cal, unk, d, analyte, conc, resp)
        from jilfema import activity
        activity.log("Batch calibration", f"{len(cal)} analytes, {len(unk)} samples, weighting {weight}")
    res = S.get("bcal_result")
    if not res:
        return
    cal, unk, data, an, cc, rc = res
    st.markdown("**Calibrations**")
    st.dataframe(cal.style.format({c: "{:.4g}" for c in cal.columns if cal[c].dtype.kind == "f"}), hide_index=True)
    download_df(cal, "batch_calibrations")
    st.markdown("**Samples**")
    if len(unk):
        st.dataframe(unk.style.format({c: "{:.4g}" for c in unk.columns if unk[c].dtype.kind == "f"}),
                     hide_index=True)
        download_df(unk, "batch_sample_concentrations")
    else:
        st.caption("No samples (rows with an empty concentration).")
    fig = go.Figure()
    groups = list(data.groupby(an, sort=False)) if an != "(none)" else [("All", data)]
    for i, (g, dd) in enumerate(groups):
        col = COLORS[i % len(COLORS)]
        std = pd.to_numeric(dd[cc], errors="coerce").notna()
        fig.add_scatter(x=dd.loc[std, cc], y=dd.loc[std, rc], mode="markers", name=str(g), legendgroup=str(g),
                        marker=dict(color=col, size=7))
        row = cal[cal["Analyte"] == g]
        if len(row) and "Slope" in row and np.isfinite(row["Slope"].iloc[0]):
            xs = np.linspace(0, pd.to_numeric(dd[cc], errors="coerce").max(), 50)
            fig.add_scatter(x=xs, y=row["Intercept"].iloc[0] + row["Slope"].iloc[0] * xs, mode="lines",
                            legendgroup=str(g), showlegend=False, line=dict(color=col))
    fig.update_layout(title="Calibration lines", xaxis_title=cc, yaxis_title=rc, height=460)
    show_fig(fig, key="bcal_fig")
