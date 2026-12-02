"""🧬 MS identification → 🖥️ Chromatogram workspace: an interactive chromatogram in the spirit of MZmine's
chromatogram and spectra windows. Hovering shows the retention time, intensity and the m/z behind every point
(base peak, or the measured m/z of an extracted ion); clicking a point opens that scan's spectrum and its fragments
(MS/MS, MSᴱ high energy, DIA) next to the chromatogram. Views: side by side, with fragments, a 2D map
(retention time × m/z) and an overlay of several files; every acquisition function can be chosen."""

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from jilfema.common import download_df, show_fig
from jilfema.ms import acquisition as acq
from jilfema.ms import chem
from jilfema.ms.inspection import inspect_fragments, peak_preserving_indices, precursor_for_scan
from jilfema.platform import IS_BROWSER
from jilfema.peak_ui import double_click_chart, valid_pick
from jilfema.modules.acquisition_controls import function_roles

S = st.session_state
VIEWS = ["Chromatogram | spectrum", "Chromatogram | spectrum | fragments", "2D map (RT × m/z)", "Overlay of files"]
COLORS = ["#1f6f8b", "#d1495b", "#2a9d8f", "#e9a03b", "#6d597a", "#3d5a80", "#ef476f", "#118ab2", "#8d6a9f",
          "#06d6a0"]


def _runs():
    return S.get("ms_runs", {})


def _scans(run, function, level):
    return sorted([s for s in run.spectra if s.ms_level == level and (function is None or s.function == function)
                   and np.isfinite(s.rt)],key=lambda s:s.rt)


def trace(scans, kind, mz=None, tol_da=None):
    """(rt, intensity, m/z behind each point): TIC with the base-peak m/z, BPC, or an XIC with the intensity-
    weighted measured m/z inside the window."""
    rt = np.array([s.rt for s in scans], float)
    if kind == "XIC":
        y, m = np.zeros(len(scans)), np.full(len(scans), np.nan)
        for i, s in enumerate(scans):
            lo, hi = np.searchsorted(s.mz, [mz - tol_da, mz + tol_da])
            if hi > lo:
                w = s.intensity[lo:hi]
                y[i] = w.sum()
                m[i] = float(np.sum(s.mz[lo:hi] * w) / w.sum()) if w.sum() > 0 else np.nan
        return rt, y, m
    bp = [s.base_peak for s in scans]
    m = np.array([b[0] for b in bp], float)
    y = np.array([s.tic for s in scans], float) if kind == "TIC" else np.array([b[1] for b in bp], float)
    return rt, y, m


def map_data(scans, top=150, rt_bins=300, mz_bins=300, mz_range=None):
    """2D histogram (log intensity) of the most intense peaks of every scan: rows = m/z bins, columns = RT bins."""
    rts, mzs, its = [], [], []
    for s in scans:
        if not len(s.mz):
            continue
        k = np.argsort(s.intensity)[-top:]
        rts.append(np.full(len(k), s.rt))
        mzs.append(s.mz[k])
        its.append(s.intensity[k])
    if not rts:
        return None
    rt, mz, it = np.concatenate(rts), np.concatenate(mzs), np.concatenate(its)
    lo, hi = mz_range or (float(mz.min()), float(mz.max()))
    keep = (mz >= lo) & (mz <= hi)
    H, xe, ye = np.histogram2d(rt[keep], mz[keep], bins=[rt_bins, mz_bins], weights=it[keep])
    return np.log10(H.T + 1), (xe[:-1] + xe[1:]) / 2, (ye[:-1] + ye[1:]) / 2


def _click(key, target_rt, target_mz=None):
    def cb():
        try:
            pts = S[key]["selection"]["points"]
        except (KeyError, TypeError):
            return
        if pts:
            p = pts[0]
            S[target_rt] = float(p["x"])
            S[f"ws_manual_rt_{S.get('ws_file', '')}"] = float(p["x"])
            if target_mz and p.get("y") is not None:
                S[target_mz] = float(p["y"])
            cd = p.get("customdata")
            if target_mz is None and cd is not None:
                v = cd[0] if isinstance(cd, (list, tuple, np.ndarray)) else cd
                try:
                    if isinstance(cd,(list,tuple,np.ndarray)) and len(cd)>1:
                        file=S.get('ws_file','')
                        S[f"ws_scan_index_{file}"]=int(cd[1])
                        S[f"ws_scan_context_{file}"]=S.get("_ws_active_context")
                        S["_ws_coincident_pending"]=(S.get("_ws_active_context"),float(p["x"]))
                    S["ws_click_mz"] = float(v)
                    if np.isfinite(float(v)) and float(v) > 0:
                        S[f"ws_prec_{S.get('ws_file', '')}"] = float(v)
                except (TypeError, ValueError):
                    pass
    return cb


def spectrum_figure(s, title, top=8, colour="#1f6f8b", mark=None, height=360):
    fig = go.Figure()
    if s is None or not len(s.mz):
        fig.update_layout(title=f"{title}: no peaks", height=height)
        return fig
    rel = 100 * s.intensity / s.intensity.max()
    fig.add_bar(x=s.mz, y=rel, width=max((s.mz.max() - s.mz.min()) / 600, 0.02), marker_color=colour,
                customdata=s.intensity, hovertemplate="m/z %{x:.4f}<br>%{y:.1f} % (%{customdata:.3g})<extra></extra>")
    for i in np.argsort(rel)[::-1][:top]:
        fig.add_annotation(x=s.mz[i], y=rel[i], text=f"{s.mz[i]:.4f}", showarrow=False, yshift=9, font_size=10)
    if mark is not None:
        fig.add_vline(x=mark, line_dash="dot", line_color="#d1495b")
    fig.update_layout(title=title, height=height, bargap=0, xaxis_title="m/z", yaxis_title="Relative intensity (%)",
                      showlegend=False, margin=dict(t=60))
    return fig


def render():
    runs = _runs()
    st.caption("Inspect a chromatographic peak with its spectrum and fragment evidence beside it. "
               "On computers, double-click a data point in the interactive chromatogram; standard single-click "
               "selection is also available. Choose the precursor ion before interpreting its fragments.")
    if not runs:
        st.info("Load files under *📂 Import & convert files*, or explore the synthetic example below.")
        if st.button("Load synthetic peak-inspection example", key="ws_demo"):
            from jilfema.ms.demo import peak_inspection_run
            demo = peak_inspection_run()
            S["ms_runs"] = {demo.name: demo}
            st.rerun()
        return
    if any(r.source_format == "synthetic" for r in runs.values()):
        st.info("Synthetic demonstration data — these peaks do not represent identified compounds in your samples.")
    c = st.columns([2, 2, 2])
    name = c[0].selectbox("File", list(runs), key="ws_file")
    run = runs[name]
    funcs = acq.describe(run)
    st.caption(f"{len(funcs)} acquisition function / MS-level entries detected. All available functions are listed; "
               "there is no ten-function limit.")
    if not funcs.empty and funcs["Mode"].str.contains("precursor metadata missing", regex=False).any():
        st.warning("Some MS/MS functions lack their precursor metadata in this import. Their spectra remain "
                   "viewable, but they are excluded from precursor-specific fragment evidence. Convert the run "
                   "to mzML with per-scan precursor and isolation information for DDA interpretation.")
    view = c[1].radio("View", VIEWS, index=1, key="ws_view")
    with c[2]:
        kind = st.radio("Trace", ["BPC", "TIC", "XIC"], horizontal=True, key="ws_kind")
        tol = st.number_input("XIC tolerance (ppm)", 0.5, 500.0, 10.0, key="ws_tol") if kind == "XIC" else 10.0
    with st.expander(f"Acquisition functions in this file ({len(funcs)})", expanded=False):
        st.dataframe(funcs, hide_index=True)
        st.caption("Every function the file contains: full-scan MS functions, MSᴱ/All-ions high energy, MS/MS "
                   "(DDA, PRM, DIA), SIM, lock mass — with polarity, m/z range, scan time and collision energy.")
    levels = sorted({s.ms_level for s in run.spectra})
    c = st.columns(3)
    level = c[0].selectbox("MS level", levels, key=f"ws_level_{name}")
    fl = sorted({s.function for s in run.spectra if s.function and s.ms_level == level})
    modes = {int(row["Function"]): str(row["Mode"]) for _, row in funcs.iterrows()
             if pd.notna(row["Function"])}
    func = c[1].selectbox("Function", ["all"] + fl, index=1 if len(fl) > 1 else 0,
                          format_func=lambda f: "All functions (mixed)" if f == "all" else f"Function {f} · {modes.get(f, '')}",
                          key=f"ws_func_{name}_{level}",
                          help="With several functions (e.g. MSᴱ low and high energy, or two full-scan functions) "
                               "the first is shown; 'all' mixes them.") if fl else "all"
    func = None if func == "all" else func
    scans = _scans(run, func, level)
    if not scans:
        st.warning("No scans with retention times for this MS level / function.")
        return
    mz_key = f"ws_mz_{name}"
    if kind == "XIC":
        mz = c[2].number_input("m/z to extract", 0.0, 1e5, float(S.get(mz_key, scans[len(scans) // 2].base_peak[0])),
                               format="%.4f", key=mz_key)
    else:
        mz = None
    print_box(runs, func, level, tol)
    if view == VIEWS[2]:
        map_view(run, scans, name)
        return
    if view == VIEWS[3]:
        overlay_view(runs, func, level, kind, mz, tol)
        return
    rt, y, mzs = trace(scans, kind, mz, chem.tol_da(mz, tol, "ppm") if mz else None)
    rt_key = f"ws_rt_{name}"
    if rt_key not in S:
        S[rt_key] = float(rt[int(np.argmax(y))])
    S[rt_key] = float(np.clip(S[rt_key], rt.min(), rt.max()))
    display = peak_preserving_indices(y)
    context=f"{name}|{level}|{func}|{kind}|{mz}|{len(rt)}"
    S["_ws_active_context"]=context
    mixed=(len({scan.function for scan in scans})>1 or
           (level>=2 and len({round(scan.precursor_mz,5) for scan in scans if np.isfinite(scan.precursor_mz)})>1))
    fig = go.Figure()
    fig.add_scatter(x=rt[display], y=y[display], mode="markers" if mixed else "lines+markers", marker=dict(size=3, color="#555"), line=dict(color="#555",
                                                                                              width=1),
                    customdata=np.c_[mzs[display], display], name=kind,
                    hovertemplate="RT %{x:.3f} min<br>intensity %{y:.4g}<br>m/z %{customdata[0]:.4f}"
                                  "<extra></extra>")
    fig.add_vline(x=S[rt_key], line_color="#d1495b", line_dash="dot")
    title = f"{kind}{f' {mz:.4f} ± {tol:g} ppm' if mz else ''} — {name}" + (f" (function {func})" if func else "")
    fig.update_layout(title=title, xaxis_title="Retention time (min)", yaxis_title="Intensity", height=430,
                      showlegend=False, hovermode="closest")
    left, right = st.columns([3, 2])
    with left:
        st.markdown("**Chromatogram · peak selection**")
        if mixed:
            st.caption("This overview contains multiple functions or MS/MS precursors. Points are not joined across different acquisition streams.")
        if len(display)<len(rt):
            st.caption(f"Overview: {len(display):,} extrema-preserving points from {len(rt):,} scans. Local spectra and evidence use the complete data; type an RT to inspect another scan.")
        if IS_BROWSER:
            S["ws_interaction"] = "Standard single-click"
        interaction = st.radio("Peak interaction", ["Double-click to inspect", "Standard single-click"],
                               index=1 if IS_BROWSER else 0, horizontal=True, key="ws_interaction",
                               disabled=IS_BROWSER)
        if interaction == "Double-click to inspect" and not IS_BROWSER:
            event = double_click_chart(fig, f"ws_double_{name}", context)
            picked = valid_pick(event, context, float(rt.min()), float(rt.max()))
            if picked and picked["event_id"] != S.get("_ws_last_pick"):
                S[rt_key] = picked["rt"]
                point_index=picked["point_index"]
                scan_index=int(display[point_index]) if point_index is not None and point_index<len(display) else int(np.argmin(np.abs(rt-picked["rt"])))
                S[f"ws_scan_index_{name}"]=scan_index
                S[f"ws_scan_context_{name}"]=context
                S["_ws_coincident_pending"]=(context,float(rt[scan_index]))
                selected_scan=scans[scan_index]
                S[f"ws_prec_{name}"] = precursor_for_scan(selected_scan,mz) or 0.
                S["_ws_last_pick"] = picked["event_id"]
                S[f"ws_manual_rt_{name}"] = picked["rt"]
                st.rerun()
        else:
            show_fig(fig, key=f"ws_chrom_{name}", on_select=_click(f"ws_chrom_{name}", rt_key))
        i = int(np.argmin(np.abs(rt-S[rt_key])))
        selected_index=S.get(f"ws_scan_index_{name}")
        if S.get(f"ws_scan_context_{name}")==context and isinstance(selected_index,int) and 0<=selected_index<len(rt) and np.isclose(rt[selected_index],S[rt_key],rtol=0,atol=1e-10):
            i=selected_index
        same_rt=np.flatnonzero(np.isclose(rt,rt[i],rtol=0,atol=1e-10)).tolist()
        if len(same_rt)>1:
            scan_key=f"ws_coincident_{context}_{rt[i]:.10f}"
            pending=S.get("_ws_coincident_pending")
            if pending==(context,rt[i]) or S.get(scan_key) not in same_rt:
                S[scan_key]=i
                S.pop("_ws_coincident_pending",None)
            i=st.selectbox("Scans recorded at this RT",same_rt,key=scan_key,
                           format_func=lambda j:f"{scans[j].scan_id or j+1} · precursor {scans[j].precursor_mz:.5f}")
            S[f"ws_scan_index_{name}"]=int(i)
            S[f"ws_scan_context_{name}"]=context
        spec=scans[i]
        st.caption(f"Selected scan: RT {spec.rt:.3f} min · {spec.scan_id or i + 1} · base peak "
                   f"{spec.base_peak[0]:.4f}")
        rt_value = st.number_input("Inspect RT (min)", min_value=float(rt.min()), max_value=float(rt.max()),
                                   value=float(np.clip(S[rt_key], rt.min(), rt.max())), key=f"ws_manual_rt_{name}",
                                   step=0.01, format="%.4f") if rt.min() < rt.max() else float(rt[0])
        if st.button("Inspect this retention time", key="ws_inspect_rt"):
            S[rt_key] = rt_value
            S.pop(f"ws_prec_{name}", None)
            st.rerun()
        basis=(name,spec.scan_id or i,level,mz)
        if S.get("_ws_prec_basis")!=basis:
            S[f"ws_prec_{name}"]=precursor_for_scan(spec,mz) or 0.
            S["_ws_prec_basis"]=basis
        precursor = st.number_input("Precursor m/z to investigate", min_value=0., max_value=1e5,
                                    value=float(precursor_for_scan(spec,mz) or 0.),
                                    key=f"ws_prec_{name}", step=0.0001, format="%.5f")
        st.button("Identify this peak · formulas, library & candidates", key="ws_identify",
                  on_click=_identify_peak, args=(name, float(spec.rt), float(precursor)))
        with st.expander("Peak list of the selected scan"):
            pk = pd.DataFrame({"m/z": spec.mz, "Intensity": spec.intensity})
            st.dataframe(pk.sort_values("Intensity", ascending=False), hide_index=True, height=240)
            download_df(pk, "scan_peaks", key="ws_pk_dl")
    with right:
        if view == VIEWS[1]:
            fragments, ms1_tab = st.tabs(["Fragments & evidence", "Selected spectrum"])
            with fragments:
                if precursor>0:
                    fragments_panel(run, spec, precursor, tol, preferred_survey=func if level==1 else None)
                else:
                    st.info("Select a precursor from MS1 or enter its m/z. This scan has no recorded precursor; a product ion is not automatically used as the precursor.")
            with ms1_tab:
                show_fig(spectrum_figure(spec, f"MS{level} at {spec.rt:.3f} min", mark=precursor, height=330),
                         key=f"ws_spec_{name}", on_select=_pick_mz(f"ws_spec_{name}", mz_key))
        else:
            show_fig(spectrum_figure(spec, f"MS{level} spectrum at {spec.rt:.3f} min", mark=precursor),
                     key=f"ws_spec_{name}", on_select=_pick_mz(f"ws_spec_{name}", mz_key))
        st.caption("Click a spectrum ion to extract its XIC. Use Identify this peak for formula and candidate review.")


def _identify_peak(name, rt, precursor):
    S["ms_function"] = "🔎 Peak explorer (click a peak)"
    S["pe_run"] = name
    S[f"pe_rt_{name}"] = rt
    S[f"pe_mz_{name}"] = precursor


def _pick_mz(key, mz_key):
    def cb():
        try:
            pts = S[key]["selection"]["points"]
        except (KeyError, TypeError):
            return
        if pts:
            S[mz_key] = round(float(pts[0]["x"]), 4)
            S["ws_kind"] = "XIC"
            file=S.get('ws_file','')
            if S.get(f"ws_level_{file}",1)==1:
                S[f"ws_prec_{file}"] = float(pts[0]["x"])
    return cb


def fragments_panel(run, spec, precursor, tol, preferred_survey=None):
    window = st.number_input("Fragment RT window (± min)", 0.05, 2.0, 0.25, 0.05, key="ws_frag_win")
    name = S.get("ws_file",run.name)
    polarities = sorted({scan.polarity for scan in run.spectra if scan.polarity})
    with st.expander("Acquisition roles · survey, polarity and MSᴱ"):
        pol = st.selectbox("Evidence polarity", ["Automatic"]+polarities, key=f"ws_evidence_pol_{name}")
        polarity = (spec.polarity or (polarities[0] if len(polarities)==1 else None)) if pol=="Automatic" else pol
        if polarity is None and len(polarities)>1:
            st.warning("Select an evidence polarity; this scan has no polarity label and the run contains both modes.")
            return
        survey,mse=function_roles(run,f"ws_roles_{name}",polarity,preferred_survey)
    srcs=acq.fragment_sources(run,precursor,spec.rt-window,spec.rt+window,
                              survey_function=survey,mse_functions=mse,polarity=polarity)
    st.markdown(f"**Precursor {precursor:.5f} · RT {spec.rt:.3f} min**")
    if not srcs:
        st.info("No matching fragment scans in this RT window. Check the precursor, polarity and acquisition roles; select confirmed MSᴱ functions above when needed.")
        return
    labels=[label for label,_ in srcs]
    if S.get("ws_frag_label") not in labels:
        S["ws_frag_label"]=labels[0]
    label=st.selectbox("Fragment acquisition / collision energy",labels,key="ws_frag_label")
    mode=st.radio("Fragment spectrum follows",["Selected RT","Peak-apex average"],horizontal=True,key="ws_fragment_mode")
    result=inspect_fragments(run,precursor,spec.rt,window,tol,srcs[labels.index(label)],
                             mode="selected" if mode=="Selected RT" else "apex",
                             survey_function=survey,polarity=polarity)
    if result is None:
        st.info("No fragment scan with matching polarity inside the selected RT window.")
        return
    if mode=="Selected RT":
        st.caption(f"Selected RT {spec.rt:.4f} min → nearest fragment scan {result['actual_rt']:.4f} min (offset {result['offset_s']:+.2f} s).")
    else:
        st.caption("Peak-apex average combines up to three neighbouring fragment scans around the local apex.")
    show_fig(spectrum_figure(result["spectrum"],f"Fragment spectrum · RT {result['actual_rt']:.3f} min",
                             colour="#d1495b",height=300),key="ws_frag_fig")
    if not result["table"].empty:
        st.dataframe(result["table"],hide_index=True,height=210)
        download_df(result["table"],"fragment_evidence",key="ws_frag_evidence_dl")
        with st.expander("Precursor and fragment co-elution"):
            fig=go.Figure()
            traces=[(f"Precursor {precursor:.4f}",result["precursor_trace"])] if result["precursor_trace"] is not None else []
            traces += [(f"{mz:.4f}",(t,y)) for mz,t,y in result["traces"]]
            for name_,(t,y) in traces:
                fig.add_scatter(x=t,y=100*y/y.max() if y.max()>0 else y,mode="lines",name=name_)
            fig.update_layout(height=300,xaxis_title="Retention time (min)",yaxis_title="Relative intensity (%)")
            show_fig(fig,key="ws_fragment_traces")
    st.caption("Co-elution uses complete measured local ion signals. Mass gaps and co-elution support candidate review; they do not confirm a structure. DIA/MSᴱ may contain interfering compounds. Loss names assume singly charged precursor/product ions of the same charge.")


def map_view(run, scans, name):
    c = st.columns(3)
    top = c[0].slider("Peaks per scan", 20, 500, 150, 10, key="ws_map_top")
    lo = c[1].number_input("m/z from", 0.0, 1e5, 0.0, key="ws_map_lo")
    hi = c[2].number_input("m/z to (0 = all)", 0.0, 1e5, 0.0, key="ws_map_hi")
    md = map_data(scans, top, mz_range=(lo, hi) if hi > lo else None)
    if md is None:
        st.info("No peaks.")
        return
    Z, x, y = md
    fig = go.Figure(go.Heatmap(z=Z, x=x, y=y, colorscale="Viridis", colorbar=dict(title="log₁₀ I"),
                               hovertemplate="RT %{x:.2f} min<br>m/z %{y:.3f}<br>log I %{z:.2f}<extra></extra>"))
    fig.update_layout(title=f"2D map — {name}", xaxis_title="Retention time (min)", yaxis_title="m/z", height=560)
    show_fig(fig, key=f"ws_map_{name}", on_select=_map_click(f"ws_map_{name}", name))
    st.caption("Click a spot to extract that m/z (XIC) and open its scan in *Chromatogram | spectrum*.")


def _map_click(key, name):
    def cb():
        try:
            pts = S[key]["selection"]["points"]
        except (KeyError, TypeError):
            return
        if pts:
            S[f"ws_rt_{name}"] = float(pts[0]["x"])
            S[f"ws_mz_{name}"] = round(float(pts[0]["y"]), 4)
            S["ws_kind"] = "XIC"
            S["ws_view"] = VIEWS[1]
    return cb


def overlay_view(runs, func, level, kind, mz, tol):
    names = st.multiselect("Files", list(runs), list(runs)[:6], key="ws_ov_files")
    norm = st.checkbox("Normalise each trace to its maximum", False, key="ws_ov_norm")
    offset = st.slider("Vertical offset (stacked)", 0.0, 1.0, 0.0, 0.05, key="ws_ov_off")
    fig = go.Figure()
    for i, n in enumerate(names):
        sc = _scans(runs[n], func, level)
        if not sc:
            continue
        rt, y, mzs = trace(sc, kind, mz, chem.tol_da(mz, tol, "ppm") if mz else None)
        if norm and y.max() > 0:
            y = y / y.max()
        y = y + i * offset * (1 if norm else (y.max() or 1))
        fig.add_scatter(x=rt, y=y, mode="lines", name=n, line=dict(color=COLORS[i % len(COLORS)], width=1.2),
                        customdata=mzs, hovertemplate=n + "<br>RT %{x:.3f}<br>%{y:.4g}<br>m/z %{customdata:.4f}"
                                                      "<extra></extra>")
    fig.update_layout(title=f"{kind}{f' {mz:.4f}' if mz else ''} in {len(names)} files", height=520,
                      xaxis_title="Retention time (min)", yaxis_title="Intensity" + (" (normalised)" if norm else ""),
                      legend=dict(orientation="h", y=-0.2), hovermode="x unified")
    show_fig(fig, key="ws_overlay")


def print_box(runs, func, level, tol):
    """Several EICs (m/z list × files) printed together: one per page, a grid, or overlays."""
    from jilfema.ms import eicprint as EP
    with st.expander("🖨️ Print EICs (several m/z and files at once)"):
        c = st.columns([3, 3])
        txt = c[0].text_area("m/z values (one per line, optionally with a name: 216.1010 Atrazine)",
                             key="ws_pr_mz", height=110, placeholder="195.0877 Caffeine\n237.1022 Carbamazepine")
        files = c[1].multiselect("Files", list(runs), list(runs)[:1], key="ws_pr_files")
        c = st.columns(4)
        layout = c[0].selectbox("Layout", EP.LAYOUTS, key="ws_pr_layout")
        group = c[1].selectbox("Overlay groups", ["One chart per m/z", "One chart per file"], key="ws_pr_group",
                               disabled=layout != EP.LAYOUTS[2])
        per = c[2].selectbox("Per page (grid)", [4, 6, 8, 12, 15], index=1, key="ws_pr_per")
        fmt = c[3].selectbox("Format", ["PDF (A4)", "PNG images (zip)"], key="ws_pr_fmt")
        from jilfema.image_export import dpi_control
        dpi = dpi_control("ws_pr_dpi", 300, disabled=fmt.startswith("PDF"))
        targets = []
        for line in txt.splitlines():
            parts = line.replace(",", " ").split(None, 1)
            if not parts:
                continue
            try:
                targets.append((float(parts[0]), parts[1].strip() if len(parts) > 1 else f"m/z {float(parts[0]):.4f}"))
            except ValueError:
                st.error(f"Not a number: {parts[0]}")
                return
        st.caption(f"{len(targets) * len(files)} EIC(s), ± {tol:g} ppm" + (f", function {func}" if func else ""))
        if not targets or not files or not st.button("Prepare the file", key="ws_pr_go"):
            return
        groups, traces = {}, []
        for f in files:
            sc = _scans(runs[f], func, level)
            for mz, nm in targets:
                rt, y, _ = trace(sc, "XIC", mz, chem.tol_da(mz, tol, "ppm"))
                tr = {"label": f"{nm} — {f}", "title": f"{nm} ({mz:.4f} ± {tol:g} ppm) in {f}", "rt": rt, "y": y,
                      "note": f"max {y.max():.3g} at {rt[int(np.argmax(y))]:.2f} min" if len(y) and y.max() > 0
                      else "no signal"}
                traces.append(tr)
                key = nm if group == "One chart per m/z" else f
                groups.setdefault(key, []).append({**tr, "label": f if group == "One chart per m/z" else nm})
        try:
            if layout == EP.LAYOUTS[2]:
                from jilfema.modules.quant_page import _overlay_files
                data = _overlay_files(EP, groups, fmt, dpi=dpi)
            else:
                kw = dict(layout=layout, per_page=per, ncol=2 if per <= 8 else 3, title="EICs")
                data = EP.to_pdf(traces, **kw) if fmt.startswith("PDF") else EP.to_png_zip(traces, dpi=dpi, **kw)
        except (ValueError, RuntimeError) as exc:
            st.warning(str(exc))
            return
        ext = "pdf" if fmt.startswith("PDF") else "zip"
        st.download_button(f"⬇️ Download ({ext.upper()})", data, f"EICs.{ext}",
                           "application/pdf" if ext == "pdf" else "application/zip", key="ws_pr_dl")
