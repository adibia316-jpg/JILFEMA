"""MS identification → Peak explorer: click a peak, break it into its fragments in every acquisition function, pick
quantifier and qualifier ions, and predict formulas and compounds with probabilities."""

import os

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from jilfema.common import download_df, show_fig, show_svg
from jilfema.platform import IS_BROWSER, RDKIT_MISSING
from jilfema.ms import acquisition as acq
from jilfema.ms import chem
from jilfema.ms import compounds as mscomp
from jilfema.ms import insilico
from jilfema.ms import library as mslib
from jilfema.ms import predict
from jilfema.modules import ms_ident as ui
from jilfema.modules.acquisition_controls import function_roles

COLORS = ui.FRAG_COLORS


def _on_click(chart_key, target):
    """Callback: copy the x value of the clicked point into the widget `target`."""
    def cb():
        try:
            pts = st.session_state[chart_key]["selection"]["points"]
        except (KeyError, TypeError):
            return
        if pts:
            st.session_state[target] = round(float(pts[0]["x"]), 5)
    return cb


def _polarity(run):
    pols = [s.polarity for s in run.spectra[:500] if s.polarity]
    if not pols:
        pols = [getattr(c, "polarity", "") for c in run.chromatograms if getattr(c, "polarity", "")]
    return -1 if pols and max(set(pols), key=pols.count).startswith("neg") else 1


def page():
    if not ui.runs():
        st.info("Load a file under *Import & convert files* first.")
        return
    st.caption("Click a chromatographic peak, then an ion of its spectrum (or type the values). JILFEMA then breaks "
               "the peak down: its fragments in **every** acquisition function of the file (DDA, PRM/ToF-MRM, DIA, "
               "MSᴱ/All-ions high energy at each collision energy, MRM transitions), the ions that co-elute in MS1 "
               "(isotopes, adducts, in-source fragments), the best quantifier and qualifier ions, and the most "
               "probable formulas and compounds. (Plotly charts use one click to select; double-click resets the zoom.)")
    c1, c2, c3 = st.columns(3)
    name = c1.selectbox("File", list(ui.runs()), key="pe_run")
    run = ui.runs()[name]
    pol = c2.radio("Ion mode", ["Positive", "Negative"], index=0 if _polarity(run) > 0 else 1, horizontal=True,
                   key=f"pe_pol_{name}")
    polarity = 1 if pol == "Positive" else -1
    with c3:
        tol, tol_u = ui.tolerance_input(st, "Mass tolerance", "pe_tol", default=10.0)
    k_rt, k_mz = f"pe_rt_{name}", f"pe_mz_{name}"

    polarity_scope=("positive" if polarity==1 else "negative") if any(s.polarity for s in run.spectra) else None
    with st.expander("Acquisition roles · precursor survey and MSᴱ"):
        survey_function,mse_functions=function_roles(run,f"pe_roles_{name}",polarity_scope)
    ms1 = [s for s in run.spectra if s.ms_level == 1 and np.isfinite(s.rt)
           and s.function==survey_function and (polarity_scope is None or s.polarity==polarity_scope)]
    transitions = [c for c in run.chromatograms if getattr(c, "is_transition", False)]
    if not ms1 and not transitions:
        st.warning("This file has no MS1 scans with retention times and no MRM chromatograms.")
        return

    # ---- 1. chromatogram (click = retention time)
    if ms1:
        funcs = sorted({s.function for s in ms1})
        survey = [s for s in ms1 if s.function == funcs[0]]
        rts = np.array([s.rt for s in survey])
        bpc = np.array([s.base_peak[1] for s in survey])
        if k_rt not in st.session_state:
            st.session_state[k_rt] = round(float(rts[int(np.argmax(bpc))]), 3)
        fig = go.Figure()
        fig.add_scatter(x=rts, y=bpc, mode="lines+markers", marker=dict(size=3), line=dict(color="#555", width=1),
                        name="BPC", hovertemplate="%{x:.3f} min<br>%{y:.3g}<extra></extra>")
        if st.session_state.get(k_mz):
            t, y = acq._trace(survey, st.session_state[k_mz], chem.tol_da(st.session_state[k_mz], tol, tol_u))
            fig.add_scatter(x=t, y=y, mode="lines", name=f"XIC {st.session_state[k_mz]:.4f}",
                            line=dict(color="#d1495b", width=1.6), hoverinfo="skip")
        fig.add_vline(x=st.session_state[k_rt], line_dash="dash", line_color="#2a9d8f")
        fig.update_layout(title=f"Base-peak chromatogram — click a peak ({name})", xaxis_title="Retention time (min)",
                          yaxis_title="Intensity", height=330, legend=dict(orientation="h", y=-0.3))
        show_fig(fig, key=f"pe_chrom_{name}", on_select=_on_click(f"pe_chrom_{name}", k_rt))
    else:
        q1s = sorted({round(c.q1, 3) for c in transitions if np.isfinite(c.q1)})
        if k_mz not in st.session_state and q1s:
            st.session_state[k_mz] = float(q1s[0])
        fig = go.Figure()
        for i, c in enumerate(transitions[:40]):
            fig.add_scatter(x=c[2], y=c[3], mode="lines", name=c[0][:40], line=dict(width=1.2, color=COLORS[i % 10]))
        if k_rt not in st.session_state:
            c0 = max(transitions, key=lambda c: np.max(c[3]))
            st.session_state[k_rt] = round(float(c0[2][int(np.argmax(c0[3]))]), 3)
        fig.update_layout(title="MRM transitions — click a peak", xaxis_title="Retention time (min)",
                          yaxis_title="Intensity", height=330, showlegend=False)
        show_fig(fig, key=f"pe_mrm_{name}", on_select=_on_click(f"pe_mrm_{name}", k_rt))
        st.selectbox("Precursor (Q1)", q1s, key=f"pe_q1_{name}",
                     on_change=lambda: st.session_state.update({k_mz: st.session_state[f"pe_q1_{name}"]}))

    c1, c2, c3 = st.columns(3)
    rt = c1.number_input("Peak RT (min)", key=k_rt, step=0.01, format="%.3f")
    win = c2.number_input("RT window (± min)", 0.05, 5.0, 0.3, 0.05, key="pe_win")
    nfr = c3.number_input("Fragments per function", 1, 15, 5, key="pe_nfr")

    # ---- 2. MS1 spectrum at the apex (click = precursor m/z)
    ap = acq.apex_ms1(run,rt,0.05,survey_function=survey_function,polarity=polarity_scope) if ms1 else None
    if ap is not None:
        mz1, it1, art = ap
        if k_mz not in st.session_state:
            st.session_state[k_mz] = round(float(mz1[int(np.argmax(it1))]), 5)
        rel = it1 / it1.max() * 100
        f2 = go.Figure()
        f2.add_bar(x=mz1, y=rel, marker_color="#1f6f8b", width=max((mz1.max() - mz1.min()) / 250, 0.3),
                   hovertemplate="m/z %{x:.4f}<br>%{y:.1f} %<extra></extra>", name="MS1")
        for i in np.argsort(rel)[::-1][:8]:
            f2.add_annotation(x=mz1[i], y=rel[i], text=f"{mz1[i]:.4f}", showarrow=False, yshift=9,
                              font=dict(size=10))
        f2.add_vline(x=st.session_state[k_mz], line_dash="dot", line_color="#d1495b")
        f2.update_layout(title=f"MS1 spectrum at {art:.2f} min — click the ion to examine", xaxis_title="m/z",
                         yaxis_title="Relative intensity (%)", height=330, showlegend=False)
        show_fig(f2, key=f"pe_ms1_{name}", on_select=_on_click(f"pe_ms1_{name}", k_mz))
    prec = st.number_input("Precursor m/z", key=k_mz, step=0.0001, format="%.5f")
    if not prec:
        return
    lo, hi = rt - win, rt + win

    sources = acq.fragment_sources(run,prec,lo,hi,survey_function=survey_function,
                                   mse_functions=mse_functions,polarity=polarity_scope)
    results = []
    with st.spinner("Breaking the peak into its fragments…"):
        for label, scans in sources:
            r = acq.fragment_check(run, prec, rt, win, tol, tol_u, int(nfr), source=(scans,label),survey_function=survey_function,polarity=polarity_scope)
            results.append((label, r))
    mrm_tab, mrm_traces = acq.mrm_for_precursor(run, prec, rt, win)
    co = acq.coeluting_ions(run, prec, rt, win, tol, tol_u, polarity=polarity,survey_function=survey_function,polarity_scope=polarity_scope) if ms1 else pd.DataFrame()
    tabs = st.tabs(["🧩 Fragments (all functions)", "🔗 Co-eluting ions (MS1)", "🎯 MRM transitions",
                    "✅ Quantifier & qualifiers", "🧪 Formula prediction", "🏷️ Compound candidates"])
    with tabs[0]:
        fragments_tab(results, prec, rt)
    with tabs[1]:
        coeluting_tab(run,co,prec,lo,hi,tol,tol_u,survey_function,polarity_scope)
    with tabs[2]:
        mrm_tab_view(mrm_tab, mrm_traces, prec)
    with tabs[3]:
        qualifier_tab(results, mrm_tab, co, prec)
    spec_choices = {label: r["apex_spectrum"] for label, r in results if r["apex_spectrum"] is not None}
    with tabs[4]:
        formula_tab(prec, polarity, ap, spec_choices, tol, tol_u, name)
    with tabs[5]:
        compound_tab(prec, polarity, spec_choices, tol, tol_u, name, rt)


# ---------------------------------------------------------------- tabs

def fragments_tab(results, prec, rt):
    if not results:
        st.info("No fragment scans of this precursor in the RT window (no DDA/PRM/DIA MS/MS selecting it, and no "
                "MSᴱ high-energy or all-ions function). See the other tabs for MS1 and MRM evidence.")
        return
    st.write(f"**{len(results)}** set(s) of fragment scans found for {prec:.4f} at {rt:.2f} min:")
    for n, (label, r) in enumerate(results):
        tab = r["table"]
        ok = int(tab["Co-elutes"].sum()) if len(tab) else 0
        with st.expander(f"{label} — {ok} of {len(tab)} fragments co-elute", expanded=n == 0):
            fig = go.Figure()
            if r["ms1"] is not None:
                t, y = r["ms1"]
                fig.add_scatter(x=t, y=y / y.max() * 100 if y.max() > 0 else y, mode="lines",
                                name=f"precursor {prec:.4f}", line=dict(color="#222", width=3))
            for i, (m, t, y) in enumerate(r["fragments"]):
                fig.add_scatter(x=t, y=y / y.max() * 100 if y.max() > 0 else y, mode="lines",
                                name=f"{m:.4f}", line=dict(color=COLORS[i % 10], width=2, dash="dot"))
            fig.update_layout(title=f"Precursor and fragments — {label}", xaxis_title="Retention time (min)",
                              yaxis_title="Relative intensity (%)", height=360, legend=dict(orientation="h", y=-0.3))
            c1, c2 = st.columns(2)
            with c1:
                show_fig(fig, key=f"pe_fx_{n}")
            if r["apex_spectrum"] is not None:
                mz, it, art = r["apex_spectrum"]
                sp = ui.msio.Spectrum(mz=mz, intensity=it, ms_level=2, rt=art, centroided=True, precursor_mz=prec)
                with c2:
                    show_fig(ui.spectrum_fig(sp, f"Fragment spectrum at {art:.2f} min", top=8), key=f"pe_fs_{n}")
            if len(tab):
                st.dataframe(tab.style.format({"Fragment m/z": "{:.5f}", "Relative intensity (%)": "{:.1f}",
                                               "Correlation with precursor": "{:.3f}", "Apex shift (s)": "{:+.1f}",
                                               "Neutral loss (Da)": "{:.4f}"}, na_rep="—"), hide_index=True)
                download_df(tab.assign(Source=label), f"fragments_{n}", key=f"pe_fdl_{n}")
            if r["apex_spectrum"] is not None and st.button("Search this spectrum in the libraries",
                                                            key=f"pe_lib_{n}"):
                st.session_state["lib_query"] = (sp, f"{label}: {prec:.4f} at {art:.2f} min")
                st.success("Open *📚 Spectral library search* → *Search one spectrum* → *Fragments of a peak*.")


def coeluting_tab(run, co, prec, lo, hi, tol, tol_u, survey_function=None, polarity_scope=None):
    if co is None or not len(co):
        st.info("No MS1 scans in the window, or nothing else co-elutes.")
        return
    st.caption("Ions in the MS1 scans whose chromatogram follows the precursor's (r ≥ 0.8). In full-scan-only data "
               "(and SIR), in-source fragments and adducts are the only qualifiers available.")
    survey = acq.survey_scans(run,lo,hi,function=survey_function,polarity=polarity_scope)
    fig = go.Figure()
    for i, r in co.iterrows():
        t, y = acq._trace(survey,r["m/z"],chem.tol_da(r["m/z"],tol,tol_u),exact=True)
        fig.add_scatter(x=t, y=y / y.max() * 100 if y.max() > 0 else y, mode="lines",
                        name=f"{r['m/z']:.4f} {r['Likely relation'][:25]}",
                        line=dict(width=3 if r["Likely relation"] == "precursor" else 1.5, color=COLORS[i % 10]))
    fig.update_layout(title=f"Co-eluting ions of {prec:.4f}", xaxis_title="Retention time (min)",
                      yaxis_title="Relative intensity (%)", height=380, legend=dict(orientation="h", y=-0.3))
    show_fig(fig, key="pe_co_fig")
    st.dataframe(co.style.format({"m/z": "{:.5f}", "Relative intensity (%)": "{:.1f}", "Δ m/z to precursor": "{:+.4f}",
                                  "Correlation with precursor": "{:.3f}"}, na_rep="—"), hide_index=True)
    download_df(co, "coeluting_ions", key="pe_co_dl")


def mrm_tab_view(tab, traces, prec):
    if not len(tab):
        st.info("No MRM/SRM transitions with this precursor (Q1 within ±0.5) in the file.")
        return
    fig = go.Figure()
    for i, (lab, t, y) in enumerate(traces):
        fig.add_scatter(x=t, y=y, mode="lines", name=lab, line=dict(color=COLORS[i % 10], width=1.8))
    fig.update_layout(title=f"MRM transitions of {prec:.3f}", xaxis_title="Retention time (min)",
                      yaxis_title="Intensity", height=360, legend=dict(orientation="h", y=-0.3))
    show_fig(fig, key="pe_mrm_fig")
    st.dataframe(tab.style.format({"Q3 (product)": "{:.3f}", "CE (eV)": "{:g}", "Area (×min)": "{:.4g}",
                                   "Area (×s)": "{:.4g}", "Height": "{:.4g}", "Apex RT": "{:.3f}",
                                   "FWHM (s)": "{:.1f}", "S/N": "{:.1f}", "Ion ratio (% of quantifier)": "{:.1f}"},
                                  na_rep="—"), hide_index=True)
    download_df(tab, "mrm_transitions_peak", key="pe_mrm_dl")


def qualifier_tab(results, mrm_tab, co, prec):
    options = {label: r["table"] for label, r in results if len(r["table"])}
    if len(mrm_tab):
        options["MRM transitions in the file"] = pd.DataFrame({
            "Fragment m/z": mrm_tab["Q3 (product)"], "Relative intensity (%)": mrm_tab["Ion ratio (% of quantifier)"],
            "Correlation with precursor": np.nan, "Co-elutes": True})
    if co is not None and len(co):
        ins = co[~co["Likely relation"].str.startswith("adduct")]
        if len(ins) > 1:
            options["MS1: isotopes, adducts and in-source fragments (SIR / full scan)"] = pd.DataFrame({
                "Fragment m/z": ins["m/z"], "Relative intensity (%)": ins["Relative intensity (%)"],
                "Correlation with precursor": ins["Correlation with precursor"], "Co-elutes": True})
    if not options:
        st.info("No fragments or co-eluting ions to choose from.")
        return
    c1, c2, c3 = st.columns([2, 2, 1])
    src = c1.selectbox("Ions from", list(options), key="pe_q_src")
    rule = c2.selectbox("Ion-ratio tolerance", list(predict.ION_RATIO_RULES), key="pe_q_rule")
    nq = c3.number_input("Qualifiers", 1, 6, 2, key="pe_q_n")
    sug = predict.suggest_ions(options[src], prec, int(nq), rule, sir=src.startswith("MS1"))
    if not len(sug):
        st.info("No suitable ions.")
        return
    st.success(f"Quantifier **{sug.iloc[0]['Transition']}**; qualifiers: " +
               ", ".join(f"{t} ({r:.0f} %)" for t, r in zip(sug["Transition"][1:], sug["Ion ratio (% of quantifier)"][1:])))
    cols = [c for c in ["Role", "Transition", "Fragment m/z", "Relative intensity (%)", "Ion ratio (% of quantifier)",
                        "Accepted ratio range (%)", "Correlation with precursor", "Specific", "Neutral loss (Da)"]
            if c in sug]
    st.dataframe(sug[cols].style.format({"Fragment m/z": "{:.4f}", "Relative intensity (%)": "{:.1f}",
                                         "Ion ratio (% of quantifier)": "{:.1f}",
                                         "Correlation with precursor": "{:.3f}", "Neutral loss (Da)": "{:.4f}"},
                                        na_rep="—"), hide_index=True)
    download_df(sug[cols], "quantifier_qualifiers", key="pe_q_dl")
    st.caption("MS1 / SIR: the precursor is the quantifier; isotopes and in-source fragments are qualifiers (adducts "
               "are left out: their ratio depends on the matrix). MS/MS: quantifier = the most intense co-eluting, specific fragment (m/z ≥ 70 and ≥ 25 % of the precursor; "
               "small common ions are down-weighted). Qualifiers: the next ones. Ion ratios measured here are the "
               "reference values; in samples they must fall within the accepted range. For a triple-quadrupole "
               "method, use these as starting transitions and optimise the collision energy per transition.")


ADDUCT_DEFAULTS = {1: ["[M+H]+", "[M+Na]+", "[M+NH4]+"], -1: ["[M-H]-", "[M+HCOO]-", "[M+Cl]-"]}


def formula_tab(prec, polarity, ap, spec_choices, tol, tol_u, name):
    names = chem.POSITIVE if polarity > 0 else chem.NEGATIVE
    c1, c2 = st.columns(2)
    adducts = c1.multiselect("Adducts to consider", names, default=ADDUCT_DEFAULTS[polarity], key=f"pe_f_add_{polarity}")
    preset = c2.selectbox("Element ranges", list(ui.PRESETS), key="pe_f_preset")
    c1, c2, c3 = st.columns(3)
    use_iso = c1.checkbox("Use the isotope pattern (MS1)", ap is not None, key="pe_f_iso", disabled=ap is None)
    spec = c2.selectbox("Fragment spectrum", ["none"] + list(spec_choices), index=1 if spec_choices else 0,
                        key="pe_f_spec")
    relax = chem.HALOGENATED if c3.checkbox("Relax ratio rules (PFAS, organohalogens)",
                                            preset.startswith(("PFAS", "Pesticides")), key=f"pe_f_relax_{preset}") else ()
    if not adducts:
        return
    params = (name, round(prec, 5), tuple(adducts), preset, use_iso, spec, tol, tol_u, bool(relax))
    if st.button("🧪 Predict formulas", type="primary", key="pe_f_go"):
        ms1 = (ap[0], ap[1]) if use_iso and ap is not None else None
        frag = spec_choices[spec][:2] if spec != "none" else None
        with st.spinner("Scoring candidate formulas…"):
            res, ann = predict.rank_formulas(prec, adducts, tol, tol_u, ui.PRESETS[preset], True, relax, ms1, frag,
                                             tol, tol_u)
        st.session_state["pe_formulas"] = (params, res, ann, frag)
    stored = st.session_state.get("pe_formulas")
    if not stored or stored[0] != params:
        st.caption("Press *Predict formulas*. Evidence used: exact mass, isotope pattern (M+1, M+2, M+3), fragment "
                   "explanation by sub-formulas, adduct partners in MS1, and the Seven Golden Rules.")
        return
    _, res, ann, frag = stored
    if not len(res):
        st.warning("No formula found. Widen the tolerance, the element ranges or the adducts.")
        return
    top = res.head(10)
    fig = go.Figure(go.Bar(x=top["Probability (%)"], y=[f"{f} {a}" for f, a in zip(top["Formula"], top["Adduct"])],
                           orientation="h", marker_color="#2a9d8f",
                           text=[f"{p:.1f} %" for p in top["Probability (%)"]], textposition="outside"))
    fig.update_layout(title=f"Most probable formulas for m/z {prec:.4f}", xaxis_title="Probability (%)",
                      yaxis=dict(autorange="reversed"), height=360)
    show_fig(fig, key="pe_f_fig")
    view = predict.public(res).head(100)
    st.dataframe(view.style.format({"Theoretical m/z": "{:.5f}", "ppm error": "{:+.2f}", "Error (mDa)": "{:+.2f}",
                                    "RDBE": "{:g}", "Isotope deviation (%)": "{:.1f}", "Fragments explained (%)": "{:.0f}",
                                    "LL mass": "{:.2f}", "LL isotopes": "{:.2f}", "LL adduct": "{:.2f}",
                                    "LL prior": "{:.2f}", "LL fragments": "{:.2f}", "Score": "{:.2f}",
                                    "Probability (%)": "{:.2f}"}, na_rep="—"))
    download_df(view, "formula_prediction", key="pe_f_dl")
    pick = st.selectbox("Show fragment formulas for", [f"{f} {a}" for f, a in zip(top["Formula"], top["Adduct"])],
                        key="pe_f_pick")
    k = (pick.split(" ")[0], pick.split(" ", 1)[1])
    if k in ann and frag is not None:
        t = pd.DataFrame([{"Fragment m/z": m, "Fragment formula": (chem.format_formula(f) + ("⁺" if polarity > 0 else "⁻"))
                           if f else "not explained", "Error (mDa)": e,
                           "Neutral loss": chem.format_formula(chem.add(res.set_index(["Formula", "Adduct"]).loc[k, "_ion"], f, -1))
                           if f else ""} for m, f, e in ann[k]])
        st.dataframe(t.style.format({"Fragment m/z": "{:.4f}", "Error (mDa)": "{:+.2f}"}, na_rep="—"), hide_index=True)
    st.caption("Probabilities are relative to the formulas within the element ranges and adducts chosen (softmax of "
               "the summed log-likelihoods); identical ion formulas from different adducts (e.g. [M+H]+ of X and "
               "[M+NH4]+ of X − NH3) are separated only by adduct partners. A formula alone is confidence level 4 "
               "(Schymanski et al. 2014).")


def compound_tab(prec, polarity, spec_choices, tol, tol_u, name, rt=None):
    stored = st.session_state.get("pe_formulas")
    with st.expander("📦 Compound databases (structures for the candidates)", expanded=not mscomp.installed()):
        db_manager()
    if not stored or not len(stored[1]) or stored[0][0] != name or stored[0][1] != round(prec, 5):
        st.info("Predict the formulas first (*🧪 Formula prediction* tab).")
        return
    _, res, _, frag = stored
    dbs_all = mscomp.builtin_lists() + mscomp.installed()
    c1, c2, c3 = st.columns(3)
    dbs = c1.multiselect("Databases", dbs_all, default=dbs_all, key="pe_c_dbs")
    libs = mslib.installed()
    use_lib = c2.checkbox(f"Spectral library match ({len(libs)} libraries)", bool(libs) and frag is not None,
                          key="pe_c_lib", disabled=not libs or frag is None)
    can = insilico.available()
    use_frag = c3.checkbox("In-silico fragmentation (RDKit)", can and frag is not None, key="pe_c_insilico",
                           disabled=not can or frag is None,
                           help=None if can else RDKIT_MISSING + " It scores structures by their "
                                                 "predicted fragments.")
    from jilfema import online
    c1, c2 = st.columns(2)
    rt_model = st.session_state.get("rt_model")
    use_rt = c1.checkbox(f"Predicted retention time ({rt_model['model']}, ±{rt_model['rmse_cv']:.2f} min)"
                         if rt_model else "Predicted retention time (train a model under ⏱️ Retention-time "
                                          "prediction)", bool(rt_model), key="pe_c_rt", disabled=not rt_model)
    on = online.enabled()
    use_pc = c2.multiselect("🌐 Also ask online for structures of the top 5 formulas", ["PubChem", "CompTox",
                                                                                         "MassBank"],
                            key="pe_c_online", disabled=not on,
                            help="Sends only the formulas (e.g. C8H14ClN5). CompTox needs an API key." if on else
                            "Switch on online look-ups in ⚙️ Settings → Online services.")
    if st.button("🏷️ Rank candidate compounds", type="primary", key="pe_c_go"):
        with st.spinner("Scoring candidate structures…"):
            tables = [mscomp.load(d) for d in dbs]
            if use_pc:
                rows, errs = [], {}
                for f in res.head(5)["Formula"]:
                    r_, e_ = online.candidates(formula=f, services=tuple(use_pc))
                    rows += r_
                    errs.update(e_)
                if errs:
                    st.warning("; ".join(f"{k}: {v}" for k, v in errs.items()))
                if rows:
                    tables.append(mscomp.standardise(pd.DataFrame(rows), "online"))
            hits = None
            if use_lib:
                hits = mslib.search([mslib.Library(n) for n in libs], frag[0], frag[1], prec, tol, tol_u, 0.02, "Da",
                                    polarity, min_score=0.3, top=20)
            cres, cann = mscomp.rank_compounds(res, tables, frag, prec, polarity, tol, tol_u, hits, use_frag,
                                               rt=rt, rt_model=rt_model if use_rt else None)
        st.session_state["pe_compounds"] = ((name, round(prec, 5)), cres, cann)
    cs = st.session_state.get("pe_compounds")
    if not cs or cs[0] != (name, round(prec, 5)):
        return
    _, cres, cann = cs
    if not len(cres):
        st.warning("No compound in the chosen databases has one of the predicted formulas. Import a larger "
                   "database (PubChemLite, NORMAN SusDat) or check the formula prediction.")
        return
    show = cres.drop(columns=["SMILES"]).head(50)
    if show["RT score"].isna().all():
        show = show.drop(columns=["RT predicted", "RT score"])
    ev = st.dataframe(show.style.format({"Formula probability (%)": "{:.2f}", "In-silico score": "{:.2f}",
                                         "RT predicted": "{:.2f}", "RT score": "{:.2f}",
                                         "Library score": "{:.3f}", "References": "{:.0f}", "Score": "{:.2f}",
                                         "Probability (%)": "{:.2f}"}, na_rep="—"),
                      on_select="rerun", selection_mode="single-row", key="pe_c_table")
    download_df(cres, "compound_candidates", key="pe_c_dl")
    rows = ev.selection.rows if ev and ev.selection else []
    i = (rows[0] if rows else 0) + 1
    r = cres.loc[i]
    st.write(f"**{r['Name']}** — {r['Formula']} {r['Adduct']}, probability {r['Probability (%)']:.1f} %")
    c1, c2 = st.columns([1, 2])
    if r["SMILES"] and can:
        try:
            show_svg(insilico.svg(r["SMILES"]), c1)
        except Exception:  # noqa: BLE001 - drawing only
            c1.code(r["SMILES"])
        c1.code(r["SMILES"])
    if i in cann:
        a = pd.DataFrame(cann[i], columns=["Peak m/z", "Fragment formula", "Fragment structure (SMILES)",
                                           "Bonds broken", "H shift", "Error (mDa)"])
        c2.dataframe(a.style.format({"Peak m/z": "{:.4f}", "Error (mDa)": "{:+.2f}"}), hide_index=True)
        if can:
            pick = c2.selectbox("Draw fragment", ["—"] + [f"{m:.4f} {f}" for m, f in zip(a["Peak m/z"], a["Fragment formula"])],
                                key="pe_c_fr")
            if pick != "—":
                smi = a.iloc[[f"{m:.4f} {f}" for m, f in zip(a["Peak m/z"], a["Fragment formula"])].index(pick)][
                    "Fragment structure (SMILES)"]
                try:
                    show_svg(insilico.svg(smi, 300, 200), c2)
                except Exception:  # noqa: BLE001
                    c2.code(smi)
    st.caption("Score = ln P(formula) + 6 × in-silico fragment score + 8 × library match + 4 × RT score "
               "(predicted RT, when a model is used) + 0.5 × ln(1 + references), "
               "after MetFrag (Ruttkies et al. 2016). Probabilities are relative to the candidates in the chosen "
               "databases. Confidence (Schymanski et al. 2014): library match → level 2a; in-silico and "
               "references only → level 3; confirm with a reference standard for level 1. Isomers with the same "
               "fragments (e.g. positional isomers) cannot be told apart by MS/MS alone: use retention time.")


def db_manager():
    from jilfema.modules.ms_sources_page import panel as sources_panel
    sources_panel('pe_sources')
    st.caption("Free compound lists with structures. Download one in your browser, then import it here once; it is "
               "stored on this computer and searched offline.")
    for label, url in mscomp.SOURCES:
        st.markdown(f"- [{label}]({url})")
    have = mscomp.installed()
    st.write("Installed: " + (", ".join(have) if have else "none (the built-in example suspect list is always "
                                                            "available)"))
    c1, c2 = st.columns(2)
    up = c1.file_uploader("Import a compound list (CSV, TSV, Excel)", type=["csv", "tsv", "txt", "xlsx", "gz"],
                          key="pe_db_up")
    path = "" if IS_BROWSER else c2.text_input("…or a file path (large files such as PubChemLite)", key="pe_db_path")
    dbname = c2.text_input("Name", key="pe_db_name", placeholder="PubChemLite_2026")
    if st.button("Import", key="pe_db_go") and (up or path) and dbname:
        try:
            with st.spinner("Reading and standardising…"):
                if up:
                    tmp = ui.msio.bytes_to_tempfile(up.getvalue(), os.path.splitext(up.name)[1] or ".csv")
                    n = mscomp.import_db(tmp, dbname)
                else:
                    n = mscomp.import_db(path.strip().strip('"'), dbname)
            st.success(f"Imported {n:,} compounds as “{dbname}”.")
        except (ValueError, OSError) as e:
            st.error(str(e))
    if have:
        rm = st.selectbox("Remove a database", ["—"] + have, key="pe_db_rm")
        if rm != "—" and st.button("Remove", key="pe_db_rm_go"):
            mscomp.remove(rm)
            st.rerun()
