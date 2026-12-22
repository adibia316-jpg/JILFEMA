"""🧬 MS identification → 🧪 Non-target screening (many samples): feature table from many LC-HRMS runs, with
blank/QC filters, isotope and adduct groups, PCA, volcano plot, feature viewer and suspect matches."""

import os

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from jilfema.common import download_df, show_fig
from jilfema.ms import features as F

S = st.session_state
TYPES = ["Sample", "Blank", "QC", "Skip"]


# instrument presets: (trace ppm, min height, S/N, min scans, alignment ppm, alignment RT tolerance)
PRESETS = {
    "— keep my settings —": None,
    "Orbitrap (high resolution, UHPLC)": (3.0, 1e5, 3.0, 5, 5.0, 0.1),
    "Q-TOF (UHPLC)": (10.0, 500.0, 3.0, 5, 15.0, 0.15),
    "Q-TOF / Orbitrap with HPLC (wide peaks)": (10.0, 1000.0, 3.0, 8, 15.0, 0.3),
    "Low intensity / trace analysis": (5.0, 100.0, 2.0, 4, 10.0, 0.15),
}


PRESET_KEYS = ("nt_ppm", "nt_minh", "nt_sn", "nt_scans", "nt_ppm_al", "nt_rttol")
DEFAULT_SETTINGS = (5.0, 1000.0, 3.0, 5, 10.0, 0.15)


def _auto_settings(runs, use):
    from jilfema.ms import qcstats
    qcs = list(use.loc[use["Type"] == "QC", "Sample"]) or list(use["Sample"])
    if not qcs:
        return
    try:
        est = qcstats.estimate_parameters(runs[qcs[0]])
    except Exception as e:  # noqa: BLE001
        S["nt_auto_info"] = f"Could not estimate the settings: {e}"
        return
    S["nt_ppm"] = est["Suggested trace tolerance (ppm)"]
    S["nt_scans"] = est["Suggested min scans"]
    S["nt_rttol"] = est["Suggested alignment RT tolerance (min)"]
    S["nt_ppm_al"] = est["Suggested alignment tolerance (ppm)"]
    S["nt_auto_info"] = {"Injection": qcs[0], **est}


def _apply_preset():
    p = PRESETS.get(S.get("nt_preset"))
    if p:
        for k, v in zip(PRESET_KEYS, p):
            S[k] = v


def _guess(name):
    n = name.lower()
    t = "Blank" if "blank" in n or "blk" in n else "QC" if "qc" in n or "pool" in n else "Sample"
    g = t if t != "Sample" else name.rsplit("_", 1)[0].rsplit("-", 1)[0]
    return t, g


def _runs():
    return S.get("nt_runs") or S.get("nt_folder_runs") or S.get("ms_runs", {})


def _folder_box():
    """Studies of hundreds of files: read from a folder file by file (desktop/computer version)."""
    import os
    from jilfema.platform import IS_BROWSER
    if IS_BROWSER:
        return
    with st.expander("📁 Many files? Read them from a folder (hundreds of samples)",
                     expanded=bool(S.get("nt_folder_runs"))):
        folder = st.text_input("Folder with the injections (mzML / mzXML, Waters .raw folders, Thermo .raw …)",
                               key="nt_folder",
                               placeholder=r"C:\Data\study  or  /Users/me/study")
        c1, c2 = st.columns(2)
        if c1.button("Use this folder", key="nt_folder_use") and folder:
            if not os.path.isdir(folder):
                st.error("Folder not found.")
            else:
                from jilfema.ms import quant as Q
                files = Q.list_files(folder)
                if not files:
                    st.warning("No mzML, mzXML or vendor raw data in this folder.")
                else:
                    S["nt_folder_runs"] = F.FolderRuns(files)
                    for k in ("nt_runs", "nt_info", "nt_result"):
                        S.pop(k, None)
                    st.rerun()
        if S.get("nt_folder_runs") and c2.button("Stop using the folder", key="nt_folder_off"):
            for k in ("nt_folder_runs", "nt_info", "nt_result"):
                S.pop(k, None)
            st.rerun()
        st.caption("Files are read one at a time (in parallel on a computer), so memory is needed for a few files "
                   "only; convert vendor files to mzML first.")


def _load_example():
    runs, info, truth = F.simulate_study()
    S["nt_runs"] = runs
    S["nt_info"] = info.assign(Use=True)
    S.pop("nt_result", None)


def render():
    from jilfema.modules.ms_sources_page import panel as sources_panel
    sources_panel('nt_sources')
    if S.get("nt_focus") == "Suspects":
        st.subheader("Suspect screening")
        st.caption("Build or reuse a feature table, then match the suspect list. Check fragments and retention time before assigning identity.")
    else:
        st.subheader("Non-target analysis")
        st.caption("Detect and align centroided MS1 features. Review blanks and pooled QC before interpreting unknowns.")
    _folder_box()
    runs = _runs()
    c1, c2 = st.columns([2, 1])
    if S.get("nt_runs"):
        c1.info(f"Using the simulated example study ({len(runs)} runs).")
        if c2.button("Use my loaded files instead", key="nt_mine"):
            S.pop("nt_runs", None)
            S.pop("nt_info", None)
            S.pop("nt_result", None)
            st.rerun()
    else:
        c1.write(f"**{len(runs)} file(s) loaded** (load them in *📂 Import & convert files*).")
        c2.button("Try the simulated example study", key="nt_example", on_click=_load_example)
    if len(runs) < 2:
        st.info("Load at least two LC-HRMS files (ideally samples, blanks and a pooled QC).")
        return
    names = list(runs)
    info = S.get("nt_info")
    refresh_sequence=bool(S.pop('_sequence_study_refresh',False))
    if info is None or set(info["Sample"]) != set(names) or refresh_sequence:
        previous=info.set_index('Sample').to_dict('index') if info is not None else {}
        records=[]
        for order,name in enumerate(names,start=1):
            kind,group=_guess(name)
            row={'Sample':name,'Type':kind,'Group':group,'Use':True,'Order':order,'Batch':'1'}
            row.update(previous.get(name,{}))
            if refresh_sequence or name not in previous:
                row.update({k:v for k,v in S.get('ms_sequence_metadata',{}).get(name,{}).items() if v!=''})
            records.append(row)
        info=pd.DataFrame(records)
    if "Order" not in info:
        info["Order"] = range(1, len(info) + 1)
    if "Batch" not in info:
        info["Batch"] = "1"
    st.markdown("**1. Samples** — set the type (Sample / Blank / QC), the group, the injection order and the batch "
                "of every file")
    info = st.data_editor(info, hide_index=True, key="nt_info_editor", disabled=["Sample"],
                          column_config={"Type": st.column_config.SelectboxColumn(options=TYPES, required=True)})
    S["nt_info"] = info
    use = info[(info["Use"]) & (info["Type"] != "Skip")]
    st.markdown("**2. Settings**")
    for k, v in zip(PRESET_KEYS, DEFAULT_SETTINGS):
        S.setdefault(k, v)
    cp = st.columns([3, 2])
    cp[0].selectbox("Start from the usual settings of", list(PRESETS), key="nt_preset", on_change=_apply_preset,
                    help="Typical values for the instrument type (as the presets of MZmine, MS-DIAL and patRoon); "
                         "adjust them below if needed.")
    cp[1].button("🪄 Estimate the settings from my data", key="nt_auto", on_click=_auto_settings, args=(runs, use),
                 help="Measures the mass deviation and the peak width in one injection (a QC if there is one), as "
                      "AutoTuner and IPO do, and fills in the settings.")
    if S.get("nt_auto_info"):
        a = S["nt_auto_info"]
        st.caption(a if isinstance(a, str) else
                   f"From {a['Injection']}: mass deviation {a['Mass deviation (ppm, SD)']:.1f} ppm (SD), peak width "
                   f"{60 * a['Peak width FWHM (min)']:.1f} s at half height, {a['Points per peak']} points per peak, "
                   f"{a['Ions used']} ions used.")
    c = st.columns(4)
    ppm = c[0].number_input("Mass tolerance in a trace (ppm)", 1.0, 50.0, key="nt_ppm",
                            help="Use about 2–3 × your instrument's mass accuracy.")
    min_h = c[1].number_input("Minimum peak height", 0.0, 1e9, key="nt_minh")
    sn = c[2].number_input("Minimum S/N", 1.0, 100.0, key="nt_sn")
    min_scans = c[3].number_input("Minimum scans per peak", 3, 50, key="nt_scans")
    c = st.columns(4)
    ppm_al = c[0].number_input("Alignment tolerance (ppm)", 1.0, 50.0, key="nt_ppm_al")
    rt_tol = c[1].number_input("Alignment RT tolerance (min)", 0.01, 2.0, key="nt_rttol")
    corr = c[2].checkbox("Correct retention-time drift", True, key="nt_rtcorr")
    pmeth = st.selectbox("Peak picking", F.PEAK_METHODS, key="nt_pmeth",
                         help="Wavelet (continuous wavelet transform with ridge lines, as MassSpecWavelet and XCMS "
                              "centWave): more robust for noisy or wide peaks, slower.")
    fill = c[3].checkbox("Fill in missing values from the raw data", True, key="nt_fill")
    workers = 1
    if isinstance(runs, F.FolderRuns):
        from jilfema.ms import quant as Q
        if Q.can_use_processes():
            workers = st.number_input("Files processed in parallel", 1, 32, Q.default_workers(), key="nt_workers")
        else:
            st.caption("This session processes files one at a time. The same feature-detection settings apply.")
    from jilfema.modules.acquisition_controls import survey_selection
    survey, survey_pol = survey_selection("nt_survey")
    params = (survey, survey_pol, tuple(use["Sample"]), ppm, min_h, sn, min_scans, ppm_al, rt_tol, corr, fill, id(runs), pmeth)
    if st.button("▶️ Build the feature table", type="primary", key="nt_go"):
        bar = st.progress(0.0, text="Detecting features…")
        try:
            per, errs = F.detect_many(runs, use["Sample"], int(workers),
                                      lambda f, n: bar.progress(0.85 * f, text=f"Detected features in {n}…"),
                                      ppm=ppm, min_height=min_h, min_scans=int(min_scans), sn_min=sn, method=pmeth, function=survey, polarity=survey_pol)
            if errs:
                st.warning("Not processed: " + "; ".join(f"{k}: {v}" for k, v in errs.items()))
            if len(per) < 2:
                raise ValueError("fewer than two files could be processed")
            bar.progress(0.9, text="Aligning…")
            table, long, model = F.align(per, ppm_al, rt_tol, corr)
            samples = [x for x in use["Sample"] if x in per]
            mask = pd.DataFrame(False, index=table.index, columns=samples)
            if fill:
                table, mask = F.gap_fill(table, runs, samples, model, ppm_al, function=survey, polarity=survey_pol,
                                         progress=lambda f: bar.progress(0.9 + 0.1 * f, text="Filling gaps…"))
            pol = survey_pol or next((sp.polarity for sp in next(iter(runs.values())).spectra[:50] if sp.polarity), "positive")
            table = F.annotate(table, samples, pol if pol in ("positive", "negative") else "positive")
            S["nt_result"] = {"params": params, "table": table, "long": long, "model": model, "mask": mask,
                              "per": {s: len(d) for s, d in per.items()}, "polarity": pol,
                              "survey_function": survey, "survey_polarity": survey_pol}
            S.pop("nt_ann", None)
            S.pop("nt_ann_params", None)
            from jilfema import activity
            activity.log("Non-target feature table", f"{len(samples)} samples, {len(table)} features; ppm {ppm}, "
                                                      f"RT tolerance {rt_tol}, RT correction {corr}, gap fill {fill}")
        except Exception as e:  # noqa: BLE001
            st.error(f"Could not build the feature table: {e}")
        bar.empty()
    res = S.get("nt_result")
    if not res:
        return
    if res["params"] != params:
        st.warning("The settings or samples changed. Rebuild the feature table before using its results.")
        return
    results(res, use, runs)


def results(res, info, runs):
    table, mask = res["table"], res["mask"]
    samples = [s for s in info["Sample"] if s in table.columns]
    st.markdown("**3. Filters**")
    c = st.columns(3)
    br = c[0].number_input("Sample / blank ratio at least", 1.0, 100.0, 3.0, key="nt_blank")
    qr = c[1].number_input("QC RSD at most (%)", 5.0, 100.0, 30.0, key="nt_qcrsd")
    mf = c[2].number_input("Detected in at least (% of a group)", 0, 100, 50, key="nt_freq")
    from jilfema.ms import qcstats as _qs
    imp = st.selectbox("Missing values for exploratory statistics", _qs.IMPUTE, key="nt_impute",
                       help="Values still missing after gap filling. Below the detection limit → half minimum (or "
                            "QRILC); missing at random → kNN or random forest; both → the mixed method. Random "
                            "forest is slow: above 1000 features kNN is used.")
    use_notame = st.checkbox("Also drop features of poor quality in the QCs (notame: robust RSD* > 20 %, "
                             "D-ratio* > 40 % or found in < 70 % of the QCs)", False, key="nt_notame",
                             help="D-ratio = variation of the QCs / variation of the samples: the share of the "
                                  "variation that is technical (Broadhurst et al. 2018). Needs pooled QCs.")
    flags = F.filters(table, info, br, qr, mf / 100)
    if use_notame and (info["Type"] == "QC").sum() >= 2:
        qq = _qs.qc_quality(table, info, samples)
        qf = _qs.qc_flags(qq)
        flags = flags.join(qq).assign(**{"QC flag": qf})
        flags["keep"] = flags["keep"] & (qf == "")
    keep = flags["keep"]
    st.write(f"**{int(keep.sum())} of {len(table)} features pass** — in blanks: {int(flags['Blank'].sum())}, unstable "
             f"in QCs: {int(flags['QC unstable'].sum())}, too rare: {int(flags['Rare'].sum())}; filled-in values: "
             f"{int(mask.values.sum())}.")
    panels = ["Feature table", "Quality", "PCA", "Volcano", "Feature viewer", "Suspects",
              "Annotation & scores", "Mass accuracy & recalibration", "Ion identity",
              "Molecular network", "Compare with other software", "PLS-DA / OPLS-DA", "Feature selection (ML)"]
    selected = st.selectbox("Results view", panels, key="nt_focus")
    panel = panels.index(selected)
    if panel == 7:
        recal_tab(res)
    if panel == 8:
        ion_identity_tab(res, table, keep, samples, runs)
    if panel == 9:
        network_tab(res, table, keep, runs)
    if panel == 10:
        compare_tab(table, samples)
    if panel == 11:
        oplsda_tab(table, keep, info, samples)
    if panel == 12:
        selection_tab(table, keep, info, samples)
    if panel == 6:
        annotation_tab(table, keep, samples, runs, res.get("polarity", "positive"))
    if panel == 0:
        only = st.checkbox("Only features that pass the filters", True, key="nt_only")
        shown = table.join(flags.drop(columns=["keep"]))
        shown = shown[keep] if only else shown
        cols = ["mz", "rt", "n_found", "Isotope", "Adduct", "Compound group"] + \
            [c for c in flags.columns if c != "keep"] + samples
        st.dataframe(shown[[c for c in cols if c in shown.columns]].style.format(
            {c: "{:.4f}" for c in ["mz"]} | {c: "{:.2f}" for c in ["rt"]} |
            {s: "{:.3g}" for s in samples}, na_rep="—"), height=380)
        download_df(shown.reset_index(), "feature_table")
        if st.button("➡️ Use this table as the data set (samples as rows)", key="nt_to_df"):
            d = shown[samples].T
            d.columns = [f"{f} ({shown.at[f, 'mz']:.4f} @ {shown.at[f, 'rt']:.2f})" for f in d.columns]
            d.insert(0, "Group", info.set_index("Sample").loc[d.index, "Group"].values)
            d.insert(0, "Type", info.set_index("Sample").loc[d.index, "Type"].values)
            d.insert(0, "Sample", d.index)
            S["df"] = d.reset_index(drop=True)
            S["data_name"] = "Non-target feature table"
            S["data_version"] = S.get("data_version", 0) + 1
            st.success("The feature table is now the data set (one row per sample) for the statistics pages.")
    if panel == 1:
        quality_extra(res, info, samples, runs)
        model = res["model"]
        if model:
            fig = go.Figure()
            for s, (gx, gy) in model.items():
                fig.add_scatter(x=gx, y=gy * 60, mode="lines", name=s)
            fig.update_layout(title="Retention-time drift corrected per sample", xaxis_title="Retention time (min)",
                              yaxis_title="Shift (s)", height=380)
            show_fig(fig, key="nt_drift")
        per = pd.Series(res["per"], name="Features detected")
        st.dataframe(per.to_frame().T)
        if "QC RSD %" in flags:
            fig = px.histogram(flags.loc[keep | ~keep, "QC RSD %"].dropna(), nbins=40,
                               title="QC precision of the features (RSD %)")
            fig.add_vline(x=qr, line_dash="dot")
            show_fig(fig, key="nt_qc")
    kept = table[keep]
    groups = sorted(info.loc[info["Type"] == "Sample", "Group"].astype(str).unique())
    norm = S.get("nt_norm", "None")
    if panel == 2:
        cn = st.columns(2)
        norm = cn[0].selectbox("Normalisation", F.NORMALISATIONS, key="nt_norm",
                               help="PQN (probabilistic quotient, Dieterle et al. 2006) corrects dilution differences "
                                    "between samples (urine, water extracts) and is robust to a few large changes.")
        trans = cn[1].selectbox("Transformation", ["log2", "glog (generalised log)"], key="nt_trans",
                                help="glog behaves like log for large values but stays finite and less noisy near zero "
                                     "(structToolbox / pmp).")
        use = [s for s in samples if info.set_index("Sample").at[s, "Type"] in ("Sample", "QC")]
        if len(kept) >= 3 and len(use) >= 3:
            sc, ev = F.pca_scores(kept, use, norm, impute=imp, transform=trans)
            sc["Group"] = info.set_index("Sample").loc[sc.index, "Group"].astype(str).values
            fig = px.scatter(sc.reset_index(names="Sample"), x="PC1", y="PC2", color="Group", hover_name="Sample",
                             labels={"PC1": f"PC1 ({100 * ev[0]:.1f} %)", "PC2": f"PC2 ({100 * ev[1]:.1f} %)"},
                             title="PCA of the samples (log2, autoscaled features)")
            fig.update_traces(marker=dict(size=11))
            show_fig(fig, key="nt_pca")
            st.caption("Pooled QCs should cluster tightly in the middle; spread QCs mean drift or poor precision.")
            try:
                Lm = F.log_matrix(F.normalise(kept, use, norm), imp).T.to_numpy()
                ol = _qs.sample_outliers(Lm)
                ol.insert(0, "Sample", use)
                bad = ol[ol["Outlier"] != ""]
                with st.expander(f"Sample outliers (Hotelling T² and Q residuals, 95 %): {len(bad)} flagged"):
                    st.dataframe(ol.round(3), hide_index=True)
                    st.caption("T²: far from the others within the PCA model; Q: not described by the model (an "
                               "unusual profile). Check flagged samples (injection problem, contamination) before "
                               "excluding them (POMA).")
            except Exception:  # noqa: BLE001
                pass
        else:
            st.info("Needs at least 3 samples and 3 features.")
    if panel == 3:
        if len(groups) < 2:
            st.info("Needs two groups of samples (set the Group column).")
        else:
            test = st.radio("Test", F.TESTS, horizontal=True, key="nt_test",
                            help="The moderated t-test (limma) borrows strength from all features for the variance: "
                                 "better with few replicates (3–5 per group).")
            c = st.columns(4)
            ga = c[0].selectbox("Reference group", groups, key="nt_ga")
            gb = c[1].selectbox("Compared group", [g for g in groups if g != ga], key="nt_gb")
            fct = c[2].number_input("Fold change at least", 1.0, 100.0, 2.0, key="nt_fc")
            q = c[3].number_input("FDR at most", 0.001, 0.5, 0.05, key="nt_q")
            v = F.volcano(kept, info, ga, gb, norm, test, imp)
            v["Significant"] = (v["FDR (BH)"] <= q) & (v["log2 fold change"].abs() >= np.log2(fct))
            v["−log10 p"] = -np.log10(v["p-value"])
            fig = px.scatter(v.reset_index(), x="log2 fold change", y="−log10 p", color="Significant",
                             hover_name="Feature", hover_data={"mz": ":.4f", "rt": ":.2f", "FDR (BH)": ":.3g"},
                             color_discrete_map={True: "#d1495b", False: "#9aa5b1"},
                             title=f"Volcano plot: {gb} vs {ga}")
            fig.add_vline(x=np.log2(fct), line_dash="dot")
            fig.add_vline(x=-np.log2(fct), line_dash="dot")
            show_fig(fig, key="nt_volcano")
            sig = v[v["Significant"]].sort_values("p-value")
            st.write(f"{len(sig)} feature(s) changed at least {fct:g}-fold with FDR ≤ {q}.")
            download_df(sig.reset_index(), "changed_features")
    if panel == 4:
        if len(kept):
            f = st.selectbox("Feature", list(kept.index), key="nt_feat",
                             format_func=lambda i: f"{i}: m/z {kept.at[i, 'mz']:.4f} @ {kept.at[i, 'rt']:.2f} min")
            mz, rt = kept.at[f, "mz"], kept.at[f, "rt"]
            _feature_inspector(kept, f, samples, runs, "nt_view_inspect")
            fig = go.Figure()
            for s in samples:
                x, y = runs[s].xic(mz, 10, function=F.main_function(runs[s]))
                sel = (x > rt - 1) & (x < rt + 1)
                fig.add_scatter(x=x[sel], y=y[sel], mode="lines", name=s)
            fig.update_layout(title=f"Extracted-ion chromatograms of {f} (m/z {mz:.4f}, ±10 ppm)",
                              xaxis_title="Retention time (min, raw)", yaxis_title="Intensity", height=420)
            show_fig(fig, key="nt_xic")
            bar = kept.loc[f, samples].astype(float).rename("Area").rename_axis("Sample").reset_index()
            bar["Group"] = info.set_index("Sample").loc[bar["Sample"], "Group"].astype(str).values
            bar["Filled in"] = mask.loc[f, samples].values
            show_fig(px.bar(bar, x="Sample", y="Area", color="Group", pattern_shape="Filled in",
                            title=f"Area of {f} per sample (hatched = filled in from the raw data)"), key="nt_bar")
    if panel == 5:
        from jilfema.ms import compounds as C
        lists = C.builtin_lists() + C.installed()
        name = st.selectbox("Suspect list", lists, key="nt_suspects",
                            help="Your own lists or downloaded ones (e.g. NORMAN, PubChemLite) are added in the "
                                 "compound databases of the Peak explorer.")
        tol = st.number_input("Mass tolerance (ppm)", 0.5, 50.0, 5.0, key="nt_sus_ppm")
        m = F.suspects(kept, C.load(name), res.get("polarity", "positive"), tol)
        if len(m):
            st.dataframe(m.style.format({"mz": "{:.4f}", "rt": "{:.2f}", "Error (ppm)": "{:.2f}"}), hide_index=True)
            download_df(m, "suspect_matches")
            candidates = list(kept.index)
            if candidates:
                feature = st.selectbox("Feature to inspect for fragment evidence", candidates, key="nt_sus_inspect",
                                       format_func=lambda f: f"{f}: {kept.at[f, 'mz']:.5f} @ {kept.at[f, 'rt']:.3f} min")
                _feature_inspector(kept, feature, samples, runs, "nt_sus_open")
            st.caption("A mass-only candidate is level 5 (Schymanski et al. 2014); formula and identity need further evidence. Check the isotope "
                       "pattern, MS/MS (Peak explorer) and a reference standard.")
        else:
            st.info("No suspect matched within the tolerance.")


def _open_feature_workspace(runs, sample, mz, rt):
    run = runs[sample]
    S.setdefault("ms_runs", {})[sample] = run
    S["ms_function"] = "🖥️ Chromatogram workspace (interactive)"
    S["ws_file"] = sample
    S["ws_kind"] = "XIC"
    S["ws_view"] = "Chromatogram | spectrum | fragments"
    S[f"ws_mz_{sample}"] = float(mz)
    S[f"ws_prec_{sample}"] = float(mz)
    result = S.get("nt_result") or {}
    model = result.get("model") or {}
    if sample in model:
        gx, gy = model[sample]
        rt = float(rt) + float(np.interp(float(rt), gx, gy))
    S[f"ws_rt_{sample}"] = float(rt)
    survey = result.get("survey_function")
    if survey is not None:
        S[f"ws_func_{sample}"] = survey
        S["ws_level"] = 1
    pol = result.get("survey_polarity")
    if pol is not None:
        S[f"ws_evidence_pol_{sample}"] = pol


def _feature_inspector(table, feature, samples, runs, key):
    available = [s for s in samples if s in runs]
    if not available:
        return
    best = max(available, key=lambda s: float(table.at[feature, s]) if pd.notna(table.at[feature, s]) else -1)
    sample = st.selectbox("Raw file for fragment inspection", available, index=available.index(best), key=key+"_file")
    st.button("Inspect feature & fragments beside chromatogram", key=key+"_open",
              on_click=_open_feature_workspace,
              args=(runs, sample, float(table.at[feature, "mz"]), float(table.at[feature, "rt"])))
    st.caption("The feature m/z and RT open as a starting point in the raw file. Verify the apex, especially after RT alignment.")


def quality_extra(res, info, samples, runs):
    """Run quality metrics (MsQuality-style) and QC-based signal-drift correction (QC-RLSC)."""
    from jilfema.ms import qcstats
    st.markdown("**Injections** — outliers are compared with the other injections of the same type")
    per = res.get("per", {})
    types = dict(zip(info["Sample"], info["Type"]))
    try:
        rm = qcstats.run_metrics(runs, [s_ for s_ in samples if s_ in runs], per, types)
        st.dataframe(rm.style.format({"Total ion current": "{:.3g}", "Median TIC": "{:.3g}",
                                      "Scan interval (s)": "{:.2f}", "RT of TIC median (min)": "{:.2f}"},
                                     na_rep="—"), hide_index=True)
        bad = rm[rm["Outlier"] != ""]
        if len(bad):
            st.warning("Check: " + "; ".join(f"{a} — {b}" for a, b in zip(bad["Injection"], bad["Outlier"])))
    except Exception as e:  # noqa: BLE001
        st.caption(f"Run metrics not available: {e}")
    if (info["Type"] == "QC").sum() >= 2 and (info["Type"] == "Sample").sum() >= 2:
        qq = qcstats.qc_quality(res["table"], info, samples)
        qf = qcstats.qc_flags(qq)
        st.markdown(f"**Feature quality in the QCs (notame)** — median RSD* {qq['RSD* (%)'].median():.1f} %, median "
                    f"D-ratio* {qq['D-ratio* (%)'].median():.1f} %; {int((qf != '').sum())} of {len(qq)} features "
                    "flagged (RSD* > 20 %, D-ratio* > 40 %, or in < 70 % of the QCs).")
        f = px.scatter(qq.reset_index(), x="D-ratio* (%)", y="RSD* (%)", hover_name=qq.index.name or "index",
                       log_x=True, log_y=True, template="plotly_white",
                       title="Each feature: technical variation (RSD*) vs share of technical variation (D-ratio*)")
        f.add_hline(y=20, line_dash="dot")
        f.add_vline(x=40, line_dash="dot")
        f.update_layout(height=340)
        show_fig(f, key="nt_dratio")
    st.markdown("**Signal drift** — intensity changes over the sequence corrected with the pooled QCs")
    if "table_before_drift" in res:
        st.success("The areas are drift-corrected (QC-RLSC).")
        if st.button("↩️ Undo the drift correction", key="nt_drift_undo"):
            res["table"] = res.pop("table_before_drift")
            st.rerun()
        if res.get("drift_report") is not None:
            st.dataframe(res["drift_report"].median().rename("Median").to_frame().T.round(1), hide_index=True)
            _drift_plot(res, info, samples)
        return
    n_qc = int((info["Type"] == "QC").sum())
    c = st.columns([2, 1])
    dm = c[1].selectbox("Curve", qcstats.DRIFT_METHODS, key="nt_drift_m")
    frac = c[1].slider("Smoothness (LOWESS span)", 0.3, 1.0, 0.75, key="nt_drift_frac",
                       disabled=dm != qcstats.DRIFT_METHODS[0])
    if c[0].button("🧹 Correct signal drift and batches with the QCs", key="nt_drift_go", disabled=n_qc < 3,
                   help=None if n_qc >= 3 else "Needs at least 3 QC injections spread over the sequence."):
        try:
            corr, rep = qcstats.drift_correct(res["table"], info, samples, frac, method=dm)
            res["table_before_drift"], res["table"], res["drift_report"] = res["table"], corr, rep
            from jilfema import activity
            activity.log("QC drift correction", f"QC RSD median {rep['QC RSD before %'].median():.1f} → "
                                                f"{rep['QC RSD after %'].median():.1f} %")
            st.rerun()
        except ValueError as e:
            st.error(str(e))
    st.caption("A curve through the QC injections (in injection order, per batch) is removed from every feature, "
               "and the batches are aligned (statTarget QC-RLSC, pmp QC-RSC; Dunn et al. 2011). Set the Order and "
               "Batch columns in the sample table first.")


def _drift_plot(res, info, samples):
    """One feature before and after the drift correction against injection order (notameViz)."""
    before, after = res["table_before_drift"], res["table"]
    rep = res["drift_report"]
    f = st.selectbox("Feature", list(rep.sort_values("QC RSD before %", ascending=False).index), key="nt_drift_f",
                     format_func=lambda i: f"{i}: m/z {before.at[i, 'mz']:.4f} @ {before.at[i, 'rt']:.2f} — QC RSD "
                                           f"{rep.at[i, 'QC RSD before %']:.0f} → {rep.at[i, 'QC RSD after %']:.0f} %")
    inf = info.set_index("Sample")
    d = pd.DataFrame({"Sample": samples, "Order": pd.to_numeric(inf.loc[samples, "Order"], errors="coerce").values,
                      "Type": inf.loc[samples, "Type"].values, "Batch": inf.loc[samples, "Batch"].astype(str).values,
                      "Before": before.loc[f, samples].astype(float).values,
                      "After": after.loc[f, samples].astype(float).values})
    m = d.melt(id_vars=["Sample", "Order", "Type", "Batch"], value_vars=["Before", "After"], var_name="Correction",
               value_name="Area")
    fig = px.scatter(m, x="Order", y="Area", color="Type", symbol="Batch", facet_col="Correction", hover_name="Sample",
                     log_y=True, template="plotly_white", title=f"Drift of {f} (QCs should lie on a flat line after)")
    show_fig(fig, key="nt_drift_fig")


def selection_tab(table, keep, info, samples):
    """Features that best separate the groups by machine learning, with cross-validated accuracy (POMA)."""
    from jilfema.ms import qcstats
    inf = info.set_index("Sample")
    smp = [s_ for s_ in samples if inf.at[s_, "Type"] == "Sample"]
    groups = sorted(inf.loc[smp, "Group"].astype(str).unique())
    if len(groups) < 2:
        st.info("Needs two or more groups of samples (set the Group column).")
        return
    c = st.columns(3)
    method = c[0].radio("Method", ["Elastic net (logistic)", "Random forest"], key="nt_fs_m",
                        help="Elastic net keeps a small set of features with non-zero weights; random forest ranks "
                             "all features and also catches non-linear patterns.")
    chosen = c[1].multiselect("Groups", groups, groups, key="nt_fs_g")
    folds = int(c[2].number_input("Cross-validation folds", 2, 10, 5, key="nt_fs_k"))
    kept = table[keep]
    use = [s_ for s_ in smp if str(inf.at[s_, "Group"]) in chosen]
    if len(chosen) < 2 or len(kept) < 3:
        return
    signature = _model_input(kept, use, inf, method, folds)
    if S.get("nt_fs") and S.get("nt_fs_signature") != signature:
        S.pop("nt_fs", None)
        st.info("Inputs changed. Select features again to update the ranking.")
    if st.button("▶️ Select features", type="primary", key="nt_fs_go"):
        L = F.log_matrix(kept[use], S.get("nt_impute")).T.to_numpy()
        try:
            with st.spinner("Fitting with cross-validation…"):
                S["nt_fs_signature"] = signature
                S["nt_fs"] = (qcstats.feature_selection(L, [str(inf.at[s_, "Group"]) for s_ in use], method, folds),
                              method)
        except ValueError as e:
            st.error(str(e))
    out = S.get("nt_fs")
    if not out:
        return
    r, m_ = out
    c = st.columns(3)
    c[0].metric("Cross-validated accuracy", f"{100 * r['accuracy']:.0f} % ± {100 * r['accuracy_sd']:.0f}")
    c[1].metric("Chance level", f"{100 / len(chosen):.0f} %")
    c[2].metric("Features with weight" if m_.startswith("Elastic") else "Features ranked", r["selected"])
    imp = pd.DataFrame({"Feature": kept.index, "m/z": kept["mz"].round(4), "RT": kept["rt"].round(2),
                        "Importance": r["importance"]}).sort_values("Importance", ascending=False)
    if m_.startswith("Elastic"):
        imp = imp[imp["Importance"] > 0]
    st.dataframe(imp.head(50).round(4), hide_index=True)
    download_df(imp, "feature_selection", key="nt_fs_dl")
    st.caption("An accuracy near the chance level means the groups cannot be told apart from these features. With "
               "few samples the accuracy varies a lot between folds: confirm selected features with the volcano "
               "plot and, ideally, new samples.")


def _model_input(kept, use, inf, *settings):
    import hashlib
    labels = [str(inf.at[s, "Group"]) for s in use]
    columns = ["mz", "rt"] + use
    digest = hashlib.sha256(repr((columns, labels, settings, S.get("nt_impute"))).encode())
    digest.update(pd.util.hash_pandas_object(kept[columns], index=True).values.tobytes())
    return digest.hexdigest()


def oplsda_tab(table, keep, info, samples):
    """Supervised multivariate model of two groups with VIP and a permutation test (ropls-style)."""
    from jilfema.ms import qcstats
    import plotly.express as px
    groups = sorted(info.loc[info["Type"] == "Sample", "Group"].astype(str).unique())
    if len(groups) < 2:
        st.info("Needs two groups of samples (set the Group column).")
        return
    c = st.columns(5)
    method = c[0].radio("Model", ["OPLS-DA", "PLS-DA"], key="nt_pls_m")
    ga = c[1].selectbox("Group 1", groups, key="nt_pls_a")
    gb = c[2].selectbox("Group 2", [g for g in groups if g != ga], key="nt_pls_b")
    perms = int(c[3].number_input("Permutations", 0, 1000, 100, 50, key="nt_pls_perm"))
    ncomp = int(c[4].number_input("Components (PLS-DA) / orthogonal (OPLS-DA)", 1, 5, 1 if method == "OPLS-DA" else 2,
                                  key="nt_pls_nc"))
    inf = info.set_index("Sample")
    use = [s_ for s_ in samples if inf.at[s_, "Type"] == "Sample" and str(inf.at[s_, "Group"]) in (ga, gb)]
    kept = table[keep]
    if len(use) < 6 or len(kept) < 3:
        st.info("Needs at least 6 samples and 3 features.")
        return
    signature = _model_input(kept, use, inf, method, ga, gb, ncomp, perms)
    if S.get("nt_pls") and S.get("nt_pls_signature") != signature:
        S.pop("nt_pls", None)
        st.info("The input features, groups or model changed. Fit again to calculate new scores.")
    st.caption("Use independent samples. PLS validation replaces missing values using half the training feature minimum within each fold.")
    if st.button("▶️ Fit the model", type="primary", key="nt_pls_go"):
        values = kept[use].to_numpy(float).T
        L = np.log2(np.where(values > 0, values, np.nan))
        S.pop("nt_pls", None)
        try:
            with st.spinner("Fitting and permuting…"):
                S["nt_pls"] = qcstats.plsda(L, [str(inf.at[s_, "Group"]) for s_ in use], method,
                                            n_comp=ncomp, n_ortho=ncomp, permutations=perms)
                S["nt_pls_samples"] = use
                S["nt_pls_signature"] = signature
        except (ValueError, np.linalg.LinAlgError) as exc:
            st.warning(str(exc))
    m = S.get("nt_pls")
    if not m:
        return
    c = st.columns(5)
    for k, name in enumerate(["R2X", "R2Y", "Q2", "p R2Y", "p Q2"]):
        c[k].metric(name.replace("2", "²"), "—" if not np.isfinite(m[name]) else f"{m[name]:.3f}")
    sc = m["scores"].assign(Sample=S.get("nt_pls_samples"))
    xs, ys = sc.columns[0], sc.columns[1] if sc.columns[1] != "Group" else sc.columns[0]
    show_fig(px.scatter(sc, x=xs, y=ys, color="Group", hover_name="Sample", title=f"{m['method']} scores",
                        template="plotly_white"), key="nt_pls_sc")
    vip = pd.DataFrame({"Feature": kept.index, "m/z": kept["mz"].round(4), "RT": kept["rt"].round(2),
                        "VIP": m["vip"]}).sort_values("VIP", ascending=False)
    st.dataframe(vip.head(50).round(3), hide_index=True)
    download_df(vip, "vip_scores", key="nt_pls_dl")
    if len(m["permutations"]):
        pm = pd.DataFrame(m["permutations"], columns=["R²Y", "Q²"])
        f = px.histogram(pm.melt(var_name="Statistic"), x="value", color="Statistic", barmode="overlay",
                         title="Permutation test (bars) and the real model (lines)", template="plotly_white")
        f.add_vline(x=m["R2Y"], line_color="#1f6f8b")
        f.add_vline(x=m["Q2"], line_color="#d1495b")
        show_fig(f, key="nt_pls_perm_fig")
    st.caption("Q² is the cross-validated predictive ability (> 0.5 good; negative = no real separation). With many "
               "features and few samples PLS-DA always separates the groups (R²Y high): trust the model only when Q² "
               "is clearly positive and the permutation p is small. VIP > 1 marks the features that drive the "
               "separation (ropls; Trygg & Wold 2002; Thévenot et al. 2015).")


def ion_identity_tab(res, table, keep, samples, runs):
    """Ion species of the same compound (MZmine-style ion identity): peak shape, area correlation, m/z rules."""
    from jilfema.ms import network as N
    st.caption("Features of one compound co-elute with the same peak shape: [M+H]⁺ with [M+Na]⁺, [M+NH₄]⁺, water "
               "loss, dimers [2M+H]⁺, doubly charged ions and isotopes. Grouping them gives the neutral mass of each "
               "compound and stops one compound from being counted (and annotated) several times.")
    c = st.columns(4)
    ppm = c[0].number_input("m/z tolerance (ppm)", 0.5, 50.0, 5.0, key="nt_iin_ppm")
    rtt = c[1].number_input("RT tolerance (min)", 0.005, 0.5, 0.05, key="nt_iin_rt")
    sr = c[2].number_input("Min peak-shape r", 0.0, 1.0, 0.8, key="nt_iin_shape")
    which = c[3].selectbox("Features", ["Passing the filters", "All"], key="nt_iin_which")
    if st.button("▶️ Find ion identities", type="primary", key="nt_iin_go"):
        t = table[keep] if which.startswith("Passing") else table
        with st.spinner("Comparing co-eluting features…"):
            S["nt_iin"] = N.ion_identity(t, samples, res.get("polarity", "positive"), ppm, rtt, min_shape_r=sr,
                                         runs=runs)
    out = S.get("nt_iin")
    if not out:
        return
    t, E = out
    g = t[t["IIN group"] > 0]
    c = st.columns(4)
    c[0].metric("Compound groups", int(g["IIN group"].nunique()))
    c[1].metric("Features in groups", len(g))
    c[2].metric("Ion identities", int((t["Ion"] != "").sum()))
    c[3].metric("Isotopes", int((t["Isotope of"] != "").sum()))
    cols = ["mz", "rt", "Ion", "Neutral mass", "Group neutral mass", "Isotope of", "IIN group", "Shape r"]
    st.dataframe(g.sort_values(["IIN group", "mz"])[[x for x in cols if x in g]].style.format(
        {"mz": "{:.4f}", "rt": "{:.2f}", "Neutral mass": "{:.4f}", "Group neutral mass": "{:.4f}", "Shape r": "{:.3f}"},
        na_rep="—"), height=360)
    download_df(t.reset_index(), "ion_identity", key="nt_iin_dl")
    st.caption("A compound's neutral mass (not the ion m/z) is what to search in compound databases.")


def network_tab(res, table, keep, runs):
    """Feature-based molecular network from the MS/MS spectra of the features (GNPS-style modified cosine)."""
    from jilfema import plotkit as PK
    from jilfema.ms import network as N
    st.caption("Features whose MS/MS spectra are similar (modified cosine, fragments matched directly or shifted "
               "by the mass difference) are connected: a parent and its transformation products or homologues form "
               "a cluster, so one identified compound helps to annotate its neighbours. Needs MS/MS scans (DDA, PRM).")
    c = st.columns(5)
    ms = c[0].number_input("Min cosine", 0.3, 1.0, 0.7, key="nt_mn_cos")
    mp = int(c[1].number_input("Min matched fragments", 1, 20, 4, key="nt_mn_peaks"))
    tk = int(c[2].number_input("Top-k edges per node", 1, 50, 10, key="nt_mn_topk"))
    mc = int(c[3].number_input("Max cluster size", 5, 1000, 100, key="nt_mn_max"))
    tol = c[4].number_input("Fragment tolerance (Da)", 0.001, 0.5, 0.02, key="nt_mn_tol")
    if st.button("▶️ Build the network", type="primary", key="nt_mn_go"):
        with st.spinner("Collecting MS/MS spectra and comparing them…"):
            spec = N.feature_spectra(table[keep], runs,polarity=res.get('polarity') if res.get('polarity') in ('positive','negative') else None)
            S["nt_net"] = (N.molecular_network(spec, ms, mp, tk, mc, tol), len(spec))
    out = S.get("nt_net")
    if not out:
        return
    E, n_spec = out
    if E.empty:
        st.info(f"{n_spec} features have an MS/MS spectrum; no pair is similar enough. Lower the cosine or the "
                "matched fragments, or acquire DDA/PRM data.")
        return
    names = {}
    ann = S.get("nt_ann")
    if ann is not None and len(ann):
        from jilfema.ms import annotate as A
        b = A.best(ann).set_index("Feature")
        names = {f: f"{f} {b.at[f, 'Name']}" for f in b.index}
    comps = N.components(E)
    st.write(f"{n_spec} features with MS/MS; {len(E)} edges; {len(comps)} clusters (largest {max(map(len, comps))}).")
    E2 = E.assign(source=E["source"].map(lambda f: names.get(f, f)), target=E["target"].map(lambda f: names.get(f, f)))
    groups = {}
    for k, cset in enumerate(sorted(comps, key=len, reverse=True)):
        for f in cset:
            groups[names.get(f, f)] = f"cluster {k + 1}"
    try:
        show_fig(PK.network_figure(E2, title="Molecular network (edge width = cosine)", node_groups=groups),
                 key="nt_mn_fig")
    except Exception as e:  # noqa: BLE001
        st.warning(f"Could not draw the network: {e}")
    st.dataframe(E.assign(**{"delta m/z": E["delta m/z"].round(4)}).round(3), hide_index=True)
    nodes = table.loc[sorted(set(E["source"]) | set(E["target"])), ["mz", "rt"]].copy()
    nodes["Cluster"] = [groups.get(names.get(f, f), "") for f in nodes.index]
    nodes["Name"] = [names.get(f, "") for f in nodes.index]
    c1, c2 = st.columns(2)
    c1.download_button("⬇️ Edges (CSV, for Cytoscape)", E.to_csv(index=False), "network_edges.csv", key="nt_mn_e")
    c2.download_button("⬇️ Nodes (CSV)", nodes.reset_index().to_csv(index=False), "network_nodes.csv", key="nt_mn_n")
    st.caption("A mass difference on an edge often names the change between the two compounds (e.g. +15.9949 "
               "hydroxylation, −14.0157 demethylation): check it in 🧮 Formula calculator → Mass difference.")


def compare_tab(table, samples):
    """Compare the feature table with one exported from MZmine, MS-DIAL, XCMS or other software."""
    from jilfema.ms import network as N
    st.caption("Process the same files in another program, export its feature table (MZmine: Export → CSV; "
               "MS-DIAL: Alignment result export; XCMS: featureDefinitions + featureValues), and load it here. "
               "JILFEMA matches the features by m/z and RT and compares the areas sample by sample.")
    up = st.file_uploader("Feature table from the other software (CSV / TSV / Excel)", type=["csv", "tsv", "txt", "xlsx"],
                          key="nt_cmp_up")
    if up is None:
        return
    import io as _io
    raw = up.getvalue()
    try:
        df = pd.read_excel(_io.BytesIO(raw)) if up.name.lower().endswith("xlsx") else \
            pd.read_csv(_io.BytesIO(raw), sep=None, engine="python")
        c = st.columns(3)
        unit = c[0].selectbox("RT unit of that table", ["auto", "minutes", "seconds"], key="nt_cmp_unit")
        ppm = c[1].number_input("m/z tolerance (ppm)", 1.0, 50.0, 10.0, key="nt_cmp_ppm")
        rtt = c[2].number_input("RT tolerance (min)", 0.01, 2.0, 0.2, key="nt_cmp_rt")
        other = N.read_external(df, unit)
    except Exception as e:  # noqa: BLE001
        st.error(str(e))
        return
    summary, m, per = N.compare_features(table, other, samples, ppm, rtt)
    cols = st.columns(len(summary))
    for k, (name, v) in enumerate(summary.items()):
        cols[k].metric(name, f"{v:.2f}" if isinstance(v, float) else v)
    if per.empty:
        st.info("No sample names in common: rename the columns of the other table to match the file names to compare "
                "the areas.")
    else:
        st.dataframe(per.round(3), hide_index=True)
        s = st.selectbox("Sample", list(per["Sample"]), key="nt_cmp_s")
        d = pd.DataFrame({"JILFEMA": table.loc[m["mine"], s].values, "Other": other.loc[m["other"], s].values})
        import plotly.express as px
        f = px.scatter(d, x="JILFEMA", y="Other", log_x=True, log_y=True, title=f"Areas in {s}",
                       template="plotly_white")
        show_fig(f, key="nt_cmp_fig")
    download_df(m, "feature_matches", key="nt_cmp_dl")
    st.markdown("**Combine the two tables into one** (different methods, columns or labs — metabCombiner)")
    cc = st.columns(3)
    unmatched = cc[0].checkbox("Keep features found in only one table", False, key="nt_cmb_un")
    crt = cc[1].number_input("RT tolerance after mapping (min)", 0.02, 2.0, 0.2, key="nt_cmb_rt")
    if cc[2].button("🔗 Combine", key="nt_cmb_go"):
        from jilfema.ms import combine as CB
        try:
            osamp = [c_ for c_ in other.columns if c_ not in ("mz", "rt")]
            S["nt_cmb"] = CB.combine(table, other, samples, osamp, ppm, crt, unmatched)
        except ValueError as e:
            st.error(str(e))
    cmb = S.get("nt_cmb")
    if cmb:
        out, rep = cmb
        cols = st.columns(5)
        for k, name in enumerate(["Anchors", "Matched", "Only in X", "Only in Y", "RT map error (min, LOO)"]):
            v = rep[name]
            cols[k].metric(name.replace("X", "JILFEMA").replace("Y", "other"),
                           f"{v:.3f}" if isinstance(v, float) else v)
        f = go.Figure()
        f.add_scatter(x=rep["anchor_rt"][0], y=rep["anchor_rt"][1], mode="markers", name="Anchor features")
        f.add_scatter(x=rep["map"]["x"], y=rep["map"]["y"], mode="lines", name="RT mapping")
        f.update_layout(xaxis_title="RT in JILFEMA's table (min)", yaxis_title="RT in the other table (min)",
                        height=360, template="plotly_white")
        show_fig(f, key="nt_cmb_fig")
        st.dataframe(out.head(300).round(4), hide_index=True)
        download_df(out, "combined_feature_table", key="nt_cmb_dl")
    st.caption("Areas differ by a constant factor between programs (different integration); the log correlation "
               "and the spread of the ratio show whether they agree. Features found by only one program are worth "
               "a look in the Feature viewer.")


def recal_tab(res):
    """Mass error of known compounds in the feature table and an m/z recalibration of the whole table."""
    from jilfema.ms import compounds as C
    from jilfema.ms import massacc as MA
    table = res["table"]
    st.caption("Known compounds in the samples (internal standards, lock mass, compounds confirmed with standards) "
               "show the mass error of the instrument. A model of that error (constant, or depending on m/z and RT) "
               "corrects the m/z of every feature, so annotation can use a narrower mass window.")
    if "mz (measured)" in table:
        st.success("This feature table is recalibrated (the original m/z is kept as 'mz (measured)').")
        if st.button("↩️ Undo the recalibration", key="nt_recal_undo"):
            t = table.copy()
            t["mz"] = t.pop("mz (measured)")
            res["table"] = t
            st.rerun()
        return
    c = st.columns(4)
    lists = C.builtin_lists() + C.installed()
    name = c[0].selectbox("Reference compounds", lists, key="nt_recal_list",
                          help="A list with Name and Formula (or Mass); an RT column makes the matching safer.")
    up = c[0].file_uploader("…or upload (CSV: Name, Formula or Mass, RT)", type=["csv"], key="nt_recal_up")
    win = c[1].number_input("Search window (± ppm)", 1.0, 100.0, 20.0, key="nt_recal_win")
    rtt = c[2].number_input("RT tolerance (min)", 0.01, 5.0, 0.2, key="nt_recal_rt")
    model = c[3].selectbox("Model", MA.MODELS, index=1, key="nt_recal_model")
    refs_db = pd.read_csv(up) if up is not None else C.load(name)
    refs = MA.references_from_features(table, refs_db, res.get("polarity", "positive"), win, rtt)
    if refs.empty:
        st.info("No reference compound found in the feature table within the window.")
        return
    try:
        fit = MA.fit_recalibration(refs["Measured m/z"], refs["Theoretical m/z"], refs["RT"], model)
    except ValueError as e:
        st.warning(str(e))
        st.dataframe(refs.round(5), hide_index=True)
        return
    refs["Used"] = fit["used"]
    refs["After (ppm)"] = MA.ppm(MA.apply(fit, refs["Measured m/z"], refs["RT"]), refs["Theoretical m/z"])
    c = st.columns(4)
    c[0].metric("References used", f"{fit['n']} (dropped {fit['dropped']})")
    c[1].metric("RMS before (ppm)", f"{fit['rmse_before']:.2f}")
    c[2].metric("RMS after (ppm)", f"{fit['rmse_after']:.2f}")
    c[3].metric("Leave-one-out RMS (ppm)", "—" if not np.isfinite(fit["loo_rmse"]) else f"{fit['loo_rmse']:.2f}",
                help="Error of each reference predicted from the others: the honest error for unknown features.")
    fig = go.Figure()
    fig.add_scatter(x=refs["Theoretical m/z"], y=refs["Error (ppm)"], mode="markers", name="Before",
                    text=refs["Name"])
    fig.add_scatter(x=refs["Theoretical m/z"], y=refs["After (ppm)"], mode="markers", name="After",
                    text=refs["Name"], marker_symbol="diamond")
    grid = np.linspace(table["mz"].min(), table["mz"].max(), 100)
    fig.add_scatter(x=grid, y=MA.predicted_error(fit, grid, np.full(100, refs["RT"].median())), mode="lines",
                    name="Error model", line_dash="dash")
    fig.add_hline(y=0, line_color="#555")
    fig.update_layout(xaxis_title="m/z", yaxis_title="Mass error (ppm)", height=380)
    show_fig(fig, key="nt_recal_fig")
    st.dataframe(refs.round(5), hide_index=True)
    if st.button("✅ Apply to the feature table", type="primary", key="nt_recal_go"):
        res["table"] = MA.recalibrate_table(table, fit)
        from jilfema import activity
        activity.log("m/z recalibration", f"{model}, {fit['n']} references, RMS {fit['rmse_before']:.2f} → "
                                          f"{fit['rmse_after']:.2f} ppm")
        st.rerun()


def annotation_tab(table, keep, samples, runs, polarity):
    """Candidates from compound databases and spectral libraries for every feature, with evidence scores and the
    identification-confidence level."""
    from jilfema.ms import annotate as A
    from jilfema.ms import compounds as C
    from jilfema.ms import library as L
    st.caption("Each feature is matched to compound databases (mass of the adduct), and every candidate is scored "
               "on the evidence available: mass error, isotope ratio (M+1/M), retention time (if the database has "
               "one, e.g. your standards), MS/MS library match and in-silico fragments. The combined score ranks "
               "the candidates; the level follows Schymanski et al. (2014). Install databases and libraries under "
               "*🔎 Peak explorer → 📦 Compound databases* and *📚 Spectral library search*.")
    dbs_all = C.builtin_lists() + C.installed()
    c = st.columns(3)
    dbs = c[0].multiselect("Compound databases / suspect lists", dbs_all, dbs_all[:1], key="nt_ann_dbs")
    libs_all = list(L.installed())
    libs = c[1].multiselect("Spectral libraries (MS/MS)", libs_all, libs_all, key="nt_ann_libs")
    up = c[2].file_uploader("…or your own suspect list (CSV: Name, Formula or Mass, optional RT, SMILES)",
                            type=["csv", "xlsx"], key="nt_ann_up")
    c = st.columns(4)
    ppm = c[0].number_input("Mass tolerance (ppm)", 0.5, 50.0, 5.0, key="nt_ann_ppm")
    rt_tol = c[1].number_input("RT tolerance (min, for databases with RT)", 0.01, 2.0, 0.2, key="nt_ann_rt")
    which = c[2].selectbox("Features", ["Passing the filters", "All"], key="nt_ann_which")
    top = c[3].number_input("At most (most intense first)", 10, 20000, 500, key="nt_ann_top")
    rm = S.get("rt_model")
    st.checkbox(f"Use predicted retention times ({rm['model']}, ±{rm['rmse_cv']:.2f} min) for candidates without a "
                "measured RT" if rm else "Use predicted retention times (train a model under ⏱️ Retention-time "
                                         "prediction)", bool(rm), key="nt_ann_userpred", disabled=not rm)
    tp_list = S.get("tp_annotation_suspects")
    include_tp = st.checkbox("Include predicted TP suspect list from Transformation products", False,
                             key="nt_ann_tp", disabled=tp_list is None)
    st.caption("Candidate scores rank evidence; they are not identification probabilities. Level 1 requires an "
               "explicitly verified reference-standard comparison. One database formula is not an unequivocal formula.")
    from jilfema import review
    from jilfema.ms import library_review
    input_fingerprint = review.snapshot(table.reset_index(), keep.reset_index() if hasattr(keep, "to_frame") else list(keep),
                                        samples, tp_list, rm)
    database_files = []
    for name in dbs:
        path = os.path.join(C.DB_DIR, name + ".csv.gz")
        if os.path.isfile(path):
            info = os.stat(path)
            database_files.append((name, info.st_size, info.st_mtime_ns, info.st_ctime_ns))
    library_fingerprint = library_review.signature("annotation", [], libs, {}, polarity, int(top))
    run_fingerprint = tuple((name, id(run), len(run.spectra)) for name, run in (runs or {}).items())
    ann_params = (input_fingerprint, library_fingerprint, run_fingerprint, tuple(database_files), polarity, tuple(dbs), tuple(libs), getattr(up, "file_id", None), ppm, rt_tol, which, int(top),
                  S.get("nt_ann_userpred"), id(rm), include_tp, id(tp_list))
    if st.button("▶️ Annotate", type="primary", key="nt_ann_go"):
        tables = [C.load(n) for n in dbs]
        if include_tp and tp_list is not None:
            tables.append(tp_list)
        if up is not None:
            t = pd.read_excel(up) if up.name.lower().endswith("xlsx") else pd.read_csv(up)
            tables.append(C.standardise(t, up.name) if hasattr(C, "standardise") else t)
        if not tables:
            st.warning("Choose at least one database or load a suspect list.")
            return
        feats = table[keep] if which.startswith("Passing") else table
        order = feats[samples].median(axis=1).sort_values(ascending=False).index[:int(top)]
        bar = st.progress(0.0, text="Annotating…")
        try:
            S["nt_ann"] = A.annotate(table, samples, polarity if polarity in ("positive", "negative") else "positive",
                                     tables, [L.Library(n) for n in libs], runs, ppm, rt_tol, order,
                                     progress=lambda f: bar.progress(f, text=f"Annotating… {int(100 * f)} %"),
                                     rt_model=S.get("rt_model") if S.get("nt_ann_userpred", True) else None)
            S["nt_ann_params"] = ann_params
        except Exception as e:  # noqa: BLE001
            st.error(f"Annotation failed: {e}")
        bar.empty()
    ann = S.get("nt_ann")
    if ann is None:
        return
    if S.get("nt_ann_params") != ann_params:
        st.info("Annotation settings or candidate lists changed. Input features, runs and library updates also require Annotate to refresh the evidence.")
        return
    if ann.empty:
        st.info("No feature matched a compound of the chosen databases.")
        return
    bestc = A.best(ann)
    st.caption("MS/MS annotation uses precursor-linked MS2 scans. For MSᴱ high-energy MS1-labelled data, "
               "review fragments and co-elution in the MS workspace; they are not automatically treated as isolated-precursor MS/MS.")
    lv = st.multiselect("Levels", sorted(bestc["Level"].unique()), sorted(bestc["Level"].unique()),
                        key="nt_ann_lv")
    shown = bestc[bestc["Level"].isin(lv)]
    st.write(f"**{len(shown)}** annotated features (best candidate each); levels: " +
             ", ".join(f"{k.split(' ')[0]}: {v}" for k, v in bestc["Level"].value_counts().sort_index().items()))
    cols = ["Feature", "m/z", "RT", "Name", "Formula", "Adduct", "Error (ppm)", "Combined score", "Level",
            "Evidence", "Candidate origin", "Parent", "Generation", "RT source", "Confidence note", "Isotope score", "RT score", "Library score", "In-silico score", "Library match"]
    cols = [c for c in cols if c in shown]
    ev = st.dataframe(shown[cols].style.format(precision=3, na_rep="").background_gradient(
        subset=["Combined score"], cmap="Greens", vmin=0, vmax=1), hide_index=True, height=360,
        on_select="rerun", selection_mode="single-row", key="nt_ann_tab")
    rows = ev.selection.rows if ev and ev.selection else []
    if rows:
        f = shown.iloc[rows[0]]["Feature"]
        st.markdown(f"**All candidates of feature {f}**")
        st.dataframe(ann[ann["Feature"] == f].drop(columns=["Feature"]).style.format(precision=3, na_rep=""),
                     hide_index=True)
    download_df(ann, "feature_annotations", key="nt_ann_dl")
