"""Ecotoxicology → 96-well plate test: plate layout (randomised or regular), plate-reader readings, blank/control
correction, plate quality checks and the EC10/EC50 chart."""

import io

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from jilfema import ecotox as e
from jilfema import plate as P
from jilfema.common import download_df, show_fig

S = st.session_state
XLSX = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"


def _ver():
    return S.get("plate_ver", 0)


def _set_layout(m, lev):
    """New layout: the editors start again from it (their edits are kept in plate_map / plate_levels)."""
    S["plate_map"], S["plate_levels"] = m, lev
    S["plate_map_base"], S["plate_levels_base"] = m, lev
    S["plate_ver"] = _ver() + 1


def _load_example():
    m, lev, s0, s1 = P.example()
    _set_layout(m, lev)
    S["plate_reads"] = {1: {"start": s0, "end": s1}}
    S["plate_two"] = True
    S["plate_duration"] = 3.0
    S["plate_n"] = 1


def _map_picture(m, lev, title="Plate layout"):
    conc = dict(zip(lev["Label"].map(P.norm_label), lev["Concentration"]))
    z, text = [], []
    for r in P.ROWS:
        zr, tr = [], []
        for c in P.COLS:
            lab = P.norm_label(m.loc[r, str(c)])
            tr.append(lab)
            if not lab:
                zr.append(np.nan)
            elif lab == "Ctrl":
                zr.append(-1.0)
            elif lab == "Blank" or lab.startswith("B") and lab[1:].isdigit():
                zr.append(-2.0)
            elif lab == "Pos":
                zr.append(-3.0)
            else:
                v = conc.get(lab, np.nan)
                zr.append(np.log10(v) if v and v > 0 else np.nan)
        z.append(zr)
        text.append(tr)
    fig = go.Figure(go.Heatmap(z=z, x=[str(c) for c in P.COLS], y=P.ROWS, text=text, texttemplate="%{text}",
                               colorscale="Viridis", showscale=False, xgap=3, ygap=3, hoverinfo="text"))
    fig.update_layout(title=title, height=360, yaxis=dict(autorange="reversed"), xaxis=dict(side="top"))
    return fig


def _grid_picture(g, title, colorscale="Blues"):
    fig = go.Figure(go.Heatmap(z=g.to_numpy(float), x=[str(c) for c in P.COLS], y=P.ROWS,
                               text=np.vectorize(lambda v: "" if np.isnan(v) else f"{v:.3g}")(g.to_numpy(float)),
                               texttemplate="%{text}", colorscale=colorscale, xgap=2, ygap=2))
    fig.update_layout(title=title, height=360, yaxis=dict(autorange="reversed"), xaxis=dict(side="top"))
    return fig


def layout_tab():
    st.caption("Give every well a label: **T1, T2…** = test concentrations (set in the levels table), **Ctrl** = "
               "control, **Blank** = medium without organisms, **B1, B2…** = blank of T1, T2… (test substance "
               "without organisms, for coloured or turbid substances), **Pos** = positive control, empty = not used.")
    st.button("Load the example (randomised algal test, 72 h)", on_click=_load_example, key="pl_example")
    with st.expander("📝 Assign wells by list (e.g. Blank: A1, A2, C5, D9 · Reference 50: B3–B8)",
                     expanded="plate_map" not in S):
        st.caption("One row per group. **Wells**: any number of wells, separated by commas; ranges such as "
                   "`B2-B7` (a row), `B2:E2` (a column), `B2:D4` (a block), or `row C` / `column 5`. Use "
                   "*Blank of a treatment* for wells with the test substance but no organisms (give the treatment's "
                   "group name).")
        if "plate_assign" not in S:
            S["plate_assign"] = (P.assignments_from_map(S["plate_map"], S["plate_levels"]) if "plate_map" in S else
                                 pd.DataFrame([
                                     {"Group": "", "Type": "Blank (medium)", "Concentration": None,
                                      "Wells": "A1, A2, C5, D9"},
                                     {"Group": "", "Type": "Control", "Concentration": 0.0, "Wells": "B2-B7"},
                                     {"Group": "Ref 50", "Type": P.TYPES[0], "Concentration": 50.0, "Wells": "E2-E7"},
                                     {"Group": "Ref 50", "Type": "Blank of a treatment", "Concentration": None,
                                      "Wells": "F2, F3"}]))
        ed = st.data_editor(S["plate_assign"], num_rows="dynamic", hide_index=True, key=f"pl_assign_{_ver()}",
                            width="stretch",
                            column_config={"Type": st.column_config.SelectboxColumn("Type", options=P.TYPES,
                                                                                    required=True),
                                           "Concentration": st.column_config.NumberColumn("Concentration"),
                                           "Wells": st.column_config.TextColumn("Wells", width="large")})
        c1, c2 = st.columns(2)
        if c1.button("Build the plate map from these lists", type="primary", key="pl_assign_go"):
            try:
                m, lev = P.map_from_assignments(ed)
                S["plate_assign"] = ed
                _set_layout(m, lev)
                n = sum(1 for v in m.to_numpy().ravel() if P.norm_label(v))
                st.success(f"Plate map built: {n} wells in {ed['Wells'].astype(bool).sum()} groups.")
            except ValueError as ex:
                st.error(str(ex))
        if "plate_map" in S and c2.button("Show the current map as lists", key="pl_assign_from"):
            S["plate_assign"] = P.assignments_from_map(S["plate_map"], S["plate_levels"])
            S["plate_ver"] = _ver() + 1
            st.rerun()
    with st.expander("🎲 Create a layout (randomised or regular)", expanded=False):
        c1, c2, c3, c4 = st.columns(4)
        n_lev = c1.number_input("Test concentrations", 1, 40, 7, key="pl_nlev")
        n_rep = c2.number_input("Replicates per concentration", 1, 30, 6, key="pl_nrep")
        n_ctrl = c3.number_input("Control wells", 0, 40, 6, key="pl_nctrl")
        n_blank = c4.number_input("Blank wells", 0, 40, 4, key="pl_nblank")
        c1, c2, c3, c4 = st.columns(4)
        kind = c1.radio("Layout", ["Randomised", "Regular (columns = concentrations, rows = replicates)"],
                        key="pl_kind")
        skip = c2.checkbox("Leave the edge wells empty (fill them with water)", True, key="pl_skip",
                           help="Recommended: the outer wells evaporate faster and grow differently.")
        lblank = c2.checkbox("Blank for every concentration (B1, B2…)", False, key="pl_lblank",
                             disabled=not kind.startswith("Random"))
        top = c3.number_input("Highest concentration", 0.0, 1e9, 6.4, key="pl_top")
        fac = c3.number_input("Dilution factor", 1.01, 100.0, 2.0, key="pl_fac")
        seed = c4.number_input("Random seed (write it down)", 0, 10 ** 6, 2026, key="pl_seed",
                               help="The same seed gives the same layout again.")
        if st.button("Create layout", type="primary", key="pl_make"):
            try:
                m = (P.layout_random(n_lev, n_rep, n_ctrl, n_blank, skip, int(seed), lblank)
                     if kind.startswith("Random") else P.layout_regular(n_lev, n_rep, n_ctrl, n_blank, skip))
                _set_layout(m, P.default_levels(n_lev, top, fac))
            except ValueError as ex:
                st.error(str(ex))
    with st.expander("📋 Paste or upload my own plate map"):
        txt = st.text_area("Paste an 8 × 12 block of labels (from Excel)", key="pl_map_txt", height=150)
        up = st.file_uploader("…or upload a map (CSV/Excel, 8 rows × 12 columns of labels)", type=["csv", "xlsx"],
                              key="pl_map_up")
        if st.button("Use this map", key="pl_map_use"):
            try:
                if up is not None:
                    raw = pd.read_excel(up, header=None) if up.name.endswith("xlsx") else pd.read_csv(up, header=None)
                    lines = ["\t".join("" if pd.isna(v) else str(v) for v in row) for row in raw.itertuples(index=False)]
                else:
                    lines = txt.splitlines()
                rows = []
                for line in lines:
                    toks = line.split("\t") if "\t" in line else line.split(";") if ";" in line else line.split(",")
                    toks = [t.strip() for t in toks]
                    if toks and toks[0].upper() in P.ROWS and len(toks) >= 13:
                        toks = toks[1:]
                    if len(toks) >= 12 and not all(t == str(i + 1) for i, t in enumerate(toks[:12])):
                        rows.append(toks[:12])
                if len(rows) < 8:
                    raise ValueError(f"Found {len(rows)} rows of 12 labels; 8 are needed.")
                m = pd.DataFrame(rows[:8], index=P.ROWS, columns=[str(c) for c in P.COLS])
                labs = sorted({P.norm_label(v) for v in m.to_numpy().ravel()} - {"", "Ctrl", "Blank", "Pos"}
                              - {f"B{i}" for i in range(1, 200)})
                old = S.get("plate_levels")
                lev = pd.DataFrame({"Label": labs, "Concentration": [
                    float(old.set_index("Label")["Concentration"].get(lb, np.nan)) if old is not None else np.nan
                    for lb in labs]})
                _set_layout(m, lev)
                st.success(f"Map loaded: {len(labs)} treatment labels. Enter their concentrations below.")
            except (ValueError, KeyError) as ex:
                st.error(str(ex))
    if "plate_map" not in S:
        return
    c1, c2 = st.columns([3, 1.2])
    with c1:
        st.write("**Plate map** (edit any well)")
        S["plate_map"] = st.data_editor(S["plate_map_base"], key=f"pl_map_ed_{_ver()}", width="stretch")
    with c2:
        st.write("**Concentrations**")
        S["plate_levels"] = st.data_editor(S["plate_levels_base"], key=f"pl_lev_ed_{_ver()}", num_rows="dynamic",
                                           hide_index=True)
        st.text_input("Unit", "mg/L", key="pl_unit")
    show_fig(_map_picture(S["plate_map"], S["plate_levels"]), key="pl_map_fig")
    counts = pd.Series([P.norm_label(v) for v in S["plate_map"].to_numpy().ravel() if P.norm_label(v)]).value_counts()
    st.caption("Wells per label: " + ", ".join(f"{k} × {v}" for k, v in counts.sort_index().items()))
    pip = pd.DataFrame([{"Well": f"{r}{c}", "Label": P.norm_label(S["plate_map"].loc[r, str(c)])}
                        for r in P.ROWS for c in P.COLS if P.norm_label(S["plate_map"].loc[r, str(c)])])
    conc = dict(zip(S["plate_levels"]["Label"], S["plate_levels"]["Concentration"]))
    pip["Concentration"] = pip["Label"].map(lambda lb: 0.0 if lb == "Ctrl" else conc.get(lb, np.nan))
    download_df(pip, "pipetting_list", "Download pipetting list (CSV)")


def _read_input(label, key):
    c1, c2 = st.columns([2, 1])
    txt = c1.text_area(f"{label}: paste the 8 × 12 readings", key=f"{key}_txt", height=170,
                       placeholder="Copy the plate block from the plate-reader software or Excel (with or without "
                                   "A–H and 1–12).")
    up = c2.file_uploader(f"…or upload ({label})", type=["csv", "txt", "xlsx", "xls"], key=f"{key}_up")
    try:
        if up is not None:
            raw = pd.read_excel(up, header=None) if up.name.endswith(("xlsx", "xls")) else \
                pd.read_csv(io.StringIO(up.getvalue().decode("utf-8", "replace")), header=None, sep=None,
                            engine="python")
            return P.grid_from_table(raw)
        if txt.strip():
            return P.parse_grid(txt)
    except ValueError as ex:
        st.error(str(ex))
    return None


def readings_tab():
    if "plate_map" not in S:
        st.info("Create or load the plate layout first (tab 1).")
        return
    c1, c2, c3 = st.columns(3)
    n = c1.number_input("Number of plates (same layout)", 1, 10, S.get("plate_n", 1), key="pl_nplates")
    S["plate_n"] = n
    two = c2.radio("Readings per well", ["One (end of test)", "Two (start and end) → growth rate"],
                   index=1 if S.get("plate_two") else 0, key="pl_two") .startswith("Two")
    S["plate_two"] = two
    S["plate_duration"] = c3.number_input("Test duration (days)", 0.05, 60.0, S.get("plate_duration", 3.0),
                                          key="pl_dur", disabled=not two)
    reads = S.setdefault("plate_reads", {})
    for p in range(1, n + 1):
        with st.expander(f"Plate {p}", expanded=p == 1):
            cur = reads.get(p, {})
            if two:
                g0 = _read_input("Start (0 h)", f"pl_r{p}_0")
                if g0 is not None:
                    cur["start"] = g0
            g1 = _read_input("End" if two else "Reading", f"pl_r{p}_1")
            if g1 is not None:
                cur["end"] = g1
            reads[p] = cur
            if "end" in cur:
                st.success(f"Plate {p}: readings loaded" + (" (start and end)" if "start" in cur else ""))
                show_fig(_grid_picture(cur["end"], f"Plate {p} — end readings"), key=f"pl_raw_{p}")
    ready = {p: r for p, r in reads.items() if p <= n and "end" in r}
    if ready:
        try:
            st.download_button("⬇️ Download the organised data (Excel: layout, readings, one row per well)",
                               P.organised_workbook(S["plate_map"], S["plate_levels"], ready),
                               "plate_organised_data.xlsx", XLSX, key="pl_dl_org")
        except ValueError as ex:
            st.error(str(ex))


def results_tab():
    if "plate_map" not in S or not any("end" in v for v in S.get("plate_reads", {}).values()):
        st.info("Load the layout (tab 1) and the readings (tab 2) first.")
        return
    two = S.get("plate_two", False)
    c1, c2, c3 = st.columns(3)
    blank = c1.radio("Blank correction", ["Mean of Blank wells", "Per level (B1, B2… wells)", "None"], key="pl_blank")
    choices = (["Growth rate", "% of control", "% inhibition"] if two else
               ["Reading (blank-corrected)", "% of control", "% inhibition"])
    resp = c2.radio("Response", choices, key=f"pl_resp_{two}")
    edges = c3.checkbox("Exclude edge wells", False, key="pl_edges")
    frames = []
    try:
        for p, rd in S["plate_reads"].items():
            if p > S.get("plate_n", 1) or "end" not in rd:
                continue
            if two and "start" not in rd:
                st.warning(f"Plate {p}: start readings missing.")
                continue
            frames.append(P.long_table(S["plate_map"], rd["end"], S["plate_levels"], p, rd.get("start") if two else None))
        if not frames:
            return
        d = pd.concat(frames, ignore_index=True)
        # growth rate first, then expressed relative to the control if asked
        base = "Growth rate" if two else "Reading (blank-corrected)"
        d0, _ = P.analyse(d, blank, base, S.get("plate_duration", 3.0), exclude_edges=edges)
        excl = st.multiselect("Exclude wells (e.g. flagged outliers, pipetting errors)",
                              sorted(d["Plate"].astype(str) + ":" + d["Well"]),
                              default=[], key="pl_excl",
                              help="Format plate:well. Flagged outliers: " + ", ".join(
                                  d0.loc[d0["Outlier?"], "Plate"].astype(str) + ":" + d0.loc[d0["Outlier?"], "Well"]))
        d, summ = P.analyse(d, blank, base, S.get("plate_duration", 3.0), exclude=set(excl), exclude_edges=edges)
        if resp in ("% of control", "% inhibition"):
            cm = d.loc[~d["Excluded"] & (d["Label"] == "Ctrl"), "Response"].mean()
            d["Response"] = 100 * d["Response"] / cm if resp == "% of control" else 100 * (cm - d["Response"]) / cm
            t = d[~d["Excluded"] & ~d["Label"].isin(["Blank", "Pos"]) & ~d["Label"].str.match(r"^B\d+$")]
            summ = t.groupby(["Label", "Concentration"])["Response"].agg(["size", "mean", "std"]).reset_index()
            summ.columns = ["Label", "Concentration", "n", "Mean", "SD"]
            summ["CV %"] = 100 * summ["SD"] / summ["Mean"].abs()
            summ = summ.sort_values("Concentration").reset_index(drop=True)
    except ValueError as ex:
        st.error(str(ex))
        return
    unit = S.get("pl_unit", "mg/L")
    ylab = {"Growth rate": "Growth rate (per day)", "% of control": "Response (% of control)",
            "% inhibition": "Inhibition (%)"}.get(resp, "Blank-corrected reading")

    st.subheader("Plate quality checks")
    st.dataframe(pd.DataFrame(P.qc(d), columns=["Check", "Value", "Verdict"]), hide_index=True)
    resp_grid = P.empty_grid(np.nan).astype(float)
    for _, r in d[d["Plate"] == d["Plate"].min()].iterrows():
        resp_grid.loc[r["Row"], str(r["Column"])] = np.nan if r["Excluded"] else r["Response"]
    show_fig(_grid_picture(resp_grid, f"{ylab} per well (plate {d['Plate'].min()})", "RdYlGn"), key="pl_resp_fig")

    st.subheader("Concentration–response")
    st.dataframe(summ.style.format({"Concentration": "{:g}", "Mean": "{:.4g}", "SD": "{:.3g}", "CV %": "{:.1f}"}),
                 hide_index=True)
    download_df(summ, "plate_summary")
    tab = P.dose_table(d)
    c1, c2 = st.columns(2)
    model = c1.selectbox("Model", list(e.MODELS), key="pl_model")
    ecx = [float(v) for v in c2.text_input("ECx (%)", "10, 20, 50", key="pl_ecx").replace(";", ",").split(",")
           if v.strip()]
    y = tab["Response"].to_numpy(float)
    yfit = 100 - y if resp == "% inhibition" else y  # fit the decreasing response (100 − inhibition = % of control)
    try:
        f = e.fit_continuous(tab["Concentration"], yfit, model, fix_c=0.0,
                             fix_d=100.0 if resp in ("% of control", "% inhibition") else None)
    except Exception as ex:  # noqa: BLE001 - shown to the user
        st.error(f"The model could not be fitted: {ex}")
        return
    rows = []
    for x in ecx:
        est, lo, hi, _ = f.ecx(x)
        rows.append({"Endpoint": f"EC{x:g}", f"Estimate ({unit})": est, "95 % CI low": lo, "95 % CI high": hi})
    ect = pd.DataFrame(rows)
    st.dataframe(ect.style.format(precision=4), hide_index=True)
    download_df(ect, "plate_ecx")
    pos = tab[tab["Concentration"] > 0]
    xmin = pos["Concentration"].min() / 4
    xs = np.logspace(np.log10(xmin), np.log10(pos["Concentration"].max() * 2), 200)
    sgn = (lambda v: 100 - v) if resp == "% inhibition" else (lambda v: v)
    fig = go.Figure()
    lo_b, hi_b = f.band(xs)
    fig.add_scatter(x=np.r_[xs, xs[::-1]], y=sgn(np.r_[hi_b, lo_b[::-1]]), fill="toself", line=dict(width=0),
                    fillcolor="rgba(31,111,139,0.15)", name="95 % confidence band")
    fig.add_scatter(x=xs, y=sgn(f.predict(xs)), mode="lines", line=dict(color="#1f6f8b", width=2.5), name=model)
    ctrl = tab[tab["Concentration"] == 0]
    fig.add_scatter(x=[xmin] * len(ctrl), y=ctrl["Response"], mode="markers", marker=dict(color="#555", size=7,
                    symbol="diamond"), name="controls (plotted at the left)")
    fig.add_scatter(x=pos["Concentration"], y=pos["Response"], mode="markers", marker=dict(color="#888", size=6),
                    name="wells")
    m = summ[summ["Concentration"] > 0]
    fig.add_scatter(x=m["Concentration"], y=m["Mean"], error_y=dict(array=m["SD"]), mode="markers",
                    marker=dict(color="#d1495b", size=10), name="mean ± SD")
    ymin, ymax = float(np.nanmin(tab["Response"])), float(np.nanmax(tab["Response"]))
    for x, col in zip(ecx, ["#e9c46a", "#f4a261", "#d1495b", "#6d597a"]):
        est = f.ecx(x)[0]
        fig.add_scatter(x=[est, est], y=[ymin, ymax], mode="lines+text", text=["", f"EC{x:g} = {est:.3g}"],
                        textposition="top right", line=dict(color=col, dash="dot"), name=f"EC{x:g}")
    fig.update_layout(title=f"Concentration–response from the 96-well plate ({model})", xaxis_type="log",
                      xaxis_title=f"Concentration ({unit})", yaxis_title=ylab, height=520,
                      legend=dict(orientation="h", y=-0.2))
    show_fig(fig, key="pl_ec_fig")
    reads = {p: r for p, r in S["plate_reads"].items() if p <= S.get("plate_n", 1) and "end" in r}
    st.download_button("⬇️ Download the results (Excel with the data and charts next to them)",
                       P.results_workbook(S["plate_map"], S["plate_levels"], reads, d, summ, ect, f, unit, ylab,
                                          P.qc(d), model),
                       "plate_results.xlsx", XLSX, key="pl_dl_res", type="primary",
                       help="Sheets: Results (tables + Excel chart), Wells (all wells + chart), Layout, Readings, "
                            "Organised data. The charts are real Excel charts: edit them in Excel.")
    with st.expander("All wells"):
        st.dataframe(d, hide_index=True)
        download_df(d, "plate_wells")
    st.button("➡️ Send to 📉 Dose-response (model comparison, NOEC, publication styles)", key="pl_to_dr",
              on_click=_send, args=(tab.rename(columns={"Response": ylab, "Concentration": f"Concentration ({unit})"}),))


def _send(table):
    S["df"] = table
    S["data_name"] = "96-well plate test"
    S["data_version"] = S.get("data_version", 0) + 1
    S["et_function"] = "📉 Dose-response (EC10, EC50)"


def page(df=None):
    st.caption("For toxicity tests run in a 96-well microplate (algae, cyanobacteria, bacteria, cells): plan a "
               "randomised layout, read the plate, correct for blanks, check the plate (edge effects, gradients, "
               "control variability, outliers) and get EC10/EC50 with the concentration–response chart.")
    t1, t2, t3, t4 = st.tabs(["1 · Plate layout", "2 · Readings", "3 · Results & EC",
                              "📏 Calibration (OD / fluorescence → cells)"])
    with t1:
        layout_tab()
    with t2:
        readings_tab()
    with t3:
        results_tab()
    with t4:
        from jilfema.modules import calib_panel
        calib_panel.panel("plcal", df, amount="Cells per mL", signal="Reading",
                          intro="Optional: turn plate readings into cell densities (or any amount) with standards "
                                "read on the same plate type; blank wells (medium) can be subtracted from every "
                                "reading. The calculated column is added to the data table.",
                          levels=[5e4, 1e5, 2e5, 4e5, 8e5, 1.6e6])
