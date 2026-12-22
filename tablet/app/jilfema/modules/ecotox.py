"""Ecotoxicology: dose-response (EC10/EC50), NOEC/LOEC, species sensitivity distributions (HC5), PNEC by
assessment factors, risk quotients for single substances and mixtures, and EU WFD EQS compliance."""

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from jilfema import ecotox as e
from jilfema import growth as gr
from jilfema import water as w
from jilfema.common import download_df, function_picker, numeric_cols, show_fig
from jilfema.platform import IS_BROWSER

FUNCTIONS = ["📉 Dose-response (EC10, EC50)", "🧫 96-well plate test (randomised layout)",
             "🦠 Algae & cyanobacteria growth (OECD 201)", "🧪 NOEC / LOEC",
             "⏳ Survival over time (LT50, GUTS)", "🐟 Species sensitivity (SSD, HC5)",
             "🛡️ PNEC from assessment factors", "⚠️ Risk quotients & mixtures", "🇪🇺 EQS compliance (WFD)",
             "📏 Calibration (signal → amount)", "🔮 Fate & toxicity prediction (EPI Suite-style)"]
FUNCTIONS.append("🌐 Find compounds online")
FUNCTIONS.append("🌐 Phenotype & observed effects")
GUIDE = {
    "🌐 Phenotype & observed effects": ("Search published assay observations and phenotype literature.", ["Search", "Review protocol", "Save references"]),
    "🌐 Find compounds online": ("Find new compounds on PubChem for structure-based prediction.", ["Search", "Select", "Save / predict"]),
    FUNCTIONS[0]: ("EC10/EC50 from a concentration–response test, several models compared (drc-like).",
                   ["Columns", "Models & ECx", "Curves & ECx table", "Report"]),
    FUNCTIONS[1]: ("Plan a randomised 96-well plate, read it, correct for blanks, check the plate and fit the EC.",
                   ["Layout", "Readings", "Results & EC"]),
    FUNCTIONS[2]: ("OECD 201: cells from OD / fluorescence (calibration), growth rates, yield, inhibition, validity.",
                   ["Cell calibration", "Growth, inhibition & validity"]),
    FUNCTIONS[3]: ("NOEC / LOEC by Dunnett, Williams, step-down trend or quantal tests (OECD 54).",
                   ["Columns", "Test", "NOEC / LOEC"]),
    FUNCTIONS[4]: ("Survival over time: Kaplan-Meier, LC50 at each time, GUTS-RED.",
                   ["Data", "Survival curves", "LC50 over time", "GUTS"]),
    FUNCTIONS[5]: ("Species sensitivity distribution and HC5 (several distributions, model averaging).",
                   ["Species & values", "Fits", "HC5"]),
    FUNCTIONS[6]: ("PNEC and MAC-QS from the toxicity data with the assessment factors of ECHA R.10.",
                   ["Toxicity data", "Assessment factor", "PNEC"]),
    FUNCTIONS[7]: ("Risk quotients (measured / PNEC) and mixture risk per sample.",
                   ["Monitoring data", "PNECs", "Risk quotients"]),
    FUNCTIONS[8]: ("Compliance of monitoring data with the WFD environmental quality standards (AA- and MAC-EQS).",
                   ["Monitoring data", "EQS list", "Compliance"]),
    FUNCTIONS[9]: ("Any reading against standards → amounts, with blank subtraction and optional internal standard; "
                   "the result is added to the data.", ["Standards & samples", "Curve & blank", "Add to data"]),
    FUNCTIONS[10]: ("Screening estimates for a list of compounds: log Kow, solubility, Koc, BCF, fish / Daphnia / algae "
                    "acute toxicity, biodegradation alerts, GHS class, PBT screening, PNEC from local models; optional direct EPI Web Suite / ECOSAR results with references.",
                    ["Compounds", "Measured values", "Predictions & charts", "Download"]),
}
COLORS = px.colors.qualitative.Safe
BOOT = 200 if IS_BROWSER else 500  # bootstrap resamples; fewer in the browser (tablets), where Python is slower


def _pick(label, cols, words, key, optional=False):
    guess = next((c for c in cols if any(k in str(c).lower() for k in words)), None)
    opts = (["(none)"] if optional else []) + list(cols)
    return st.selectbox(label, opts, index=opts.index(guess) if guess in opts else 0, key=key)


def _fmt(v, digits=4):
    return "—" if v is None or not np.isfinite(v) else f"{v:.{digits}g}"


# ---------------------------------------------------------------- shared input for test data

def test_data(df, key):
    """Concentration and response columns for a toxicity test. Returns a dict or None."""
    cols = list(df.columns)
    num = numeric_cols(df)
    if len(num) < 2:
        st.warning("Needs a numeric concentration column and a response column (one row per replicate). "
                   "Try the example *Algal growth inhibition (OECD 201)* or *Daphnia immobilisation (OECD 202)*.")
        return None
    c1, c2, c3 = st.columns(3)
    kind = c1.radio("Type of data", ["Continuous (growth, reproduction, % effect…)",
                                     "Quantal (number affected out of number exposed)"], key=f"{key}_kind")
    quantal = kind.startswith("Quantal")
    xcol = c2.selectbox("Concentration", num, index=next((i for i, c in enumerate(num) if "conc" in c.lower()), 0),
                        key=f"{key}_x")
    unit = c3.text_input("Concentration unit", next((u for u in ("mg/L", "µg/L", "ng/L") if
                                                    u.replace("µ", "u").replace("/", "_").lower() in xcol.lower()
                                                    or u in xcol), "mg/L"), key=f"{key}_unit")
    rest = [c for c in num if c != xcol]
    out = {"quantal": quantal, "x": df[xcol].astype(float), "unit": unit, "xcol": xcol}
    if quantal:
        c1, c2, c3 = st.columns(3)
        with c1:
            r = _pick("Number affected", rest, ("immob", "dead", "affect", "mort", "effect"), f"{key}_r")
        with c2:
            n = _pick("Number exposed", [c for c in rest if c != r], ("expos", "total", "n_", "number"), f"{key}_n")
        out.update(r=df[r].astype(float), n=df[n].astype(float), ylabel=f"Fraction affected ({r}/{n})")
    else:
        c1, c2, c3 = st.columns(3)
        how = c1.radio("Response", ["Use a column as is", "Growth rate from biomass (OECD 201)"], key=f"{key}_how")
        if how.startswith("Use"):
            with c2:
                y = _pick("Response column", rest, ("growth", "rate", "yield", "repro", "length", "weight", "inhib",
                                                    "response", "effect"), f"{key}_y")
            out.update(y=df[y].astype(float), ylabel=y)
        else:
            with c2:
                b1 = _pick("Biomass at the end", rest, ("72", "end", "final", "96"), f"{key}_b1")
            with c3:
                b0 = _pick("Biomass at the start (column)", ["(value below)"] + [c for c in rest if c != b1],
                           ("0h", "start", "initial", "_0"), f"{key}_b0")
            c1, c2 = st.columns(2)
            x0 = c1.number_input("…or one starting biomass for all", 0.0, 1e12, 1e4, key=f"{key}_x0",
                                 disabled=b0 != "(value below)")
            days = c2.number_input("Test duration (days)", 0.1, 60.0, 3.0, key=f"{key}_days")
            start = df[b0] if b0 != "(value below)" else x0
            out.update(y=pd.Series(e.growth_rate(df[b1], start, days), index=df.index),
                       ylabel="Growth rate μ (per day)")
            st.caption("μ = (ln X_end − ln X_start) / t. OECD 201 bases ErC10/ErC50 on the growth rate.")
    groups = [c for c in cols if c not in num or df[c].nunique() <= 8]
    groups = [c for c in groups if c != xcol and df[c].nunique() > 1 and "rep" not in str(c).lower()]
    gcol = st.selectbox("Separate curves for (optional: substance, species, test…)", ["(none)"] + groups,
                        key=f"{key}_group")
    out["group"] = df[gcol].astype(str) if gcol != "(none)" else pd.Series("All", index=df.index)
    used = pd.concat([out["x"]] + [out[k] for k in ("y", "r", "n") if k in out], axis=1)
    n_left = int(used.isna().any(axis=1).sum())
    if n_left:  # only shown when some rows cannot be used
        st.caption(f"ℹ️ {len(df) - n_left} of {len(df)} rows used; {n_left} left out because of empty cells in the "
                   "concentration or response.")
    return out


# ---------------------------------------------------------------- 1. dose-response

def dose_response_page(df):
    d = test_data(df, "dr")
    if d is None:
        return
    from jilfema.ecotox_exclusions import panel as exclusion_panel
    included = exclusion_panel(df)
    original_groups = d["group"].copy()
    for key in ("x", "y", "r", "n", "group"):
        if key in d:
            d[key] = d[key].iloc[included]
    if not included.any():
        st.warning("All observations are excluded. Include measurements before fitting.")
        return
    c1, c2, c3, c4 = st.columns(4)
    models = c1.multiselect("Models", list(e.MODELS), default=list(e.MODELS), key="dr_models")
    ecx_text = c2.text_input("ECx to estimate (%)", "10, 20, 50", key="dr_ecx")
    try:
        xs = list(dict.fromkeys(float(v) for v in ecx_text.replace(";", ",").split(",") if v.strip()))
    except ValueError:
        st.warning("Enter ECx percentages as numbers separated by commas, for example 10, 20, 50.")
        return
    if d["quantal"]:
        limits = c3.radio("Control response", ["0 (no background)", "Estimate (Abbott correction)"], key="dr_bg")
    else:
        limits = c3.radio("Model limits", ["3 parameters: response falls to 0",
                                           "4 parameters: estimate both levels",
                                           "2 parameters: % effect from 0 to 100"], key="dr_lim",
                          help="Use 3 parameters for growth rate, yield or reproduction (OECD), 4 when the response "
                               "levels off above 0, 2 when the data are already % effect.")
    boot = c4.checkbox("Bootstrap confidence intervals (slower)", False, key="dr_boot")
    ci_scale = c4.radio("Delta-method CI", ["log scale", "linear (as R drc)"], key="dr_ciscale",
                        help="Log scale keeps the interval positive and asymmetric; linear is what R drc ED() reports.")
    scale = "linear" if ci_scale.startswith("linear") else "log"
    if not models or not xs or any(not 0 < v < 100 for v in xs):
        st.warning("Choose at least one model and ECx values between 0 and 100.")
        return
    fits, rows, comp = {}, [], []
    for grp in sorted(d["group"].unique()):
        m = d["group"] == grp
        for model in models:
            try:
                if d["quantal"]:
                    f = e.fit_quantal(d["x"][m], d["r"][m], d["n"][m], model, background=limits.startswith("Estimate"))
                else:
                    fix_c, fix_d = {"3": (0.0, None), "4": (None, None), "2": (100.0, 0.0)}[limits[0]]
                    f = e.fit_continuous(d["x"][m], d["y"][m], model, fix_c=fix_c, fix_d=fix_d)
            except (ValueError, np.linalg.LinAlgError) as err:
                st.warning(f"{grp} – {model}: {err}")
                continue
            fits[(grp, model)] = f
            comp.append({"Group": grp, "Model": model, "AIC": f.aic, "Parameters": f.k,
                         ("Goodness of fit p (Pearson χ²)" if d["quantal"] else "Lack-of-fit p"):
                             f.gof_p if d["quantal"] else f.lof_p,
                         "Converged": f.success})
    if not fits:
        return
    comp = pd.DataFrame(comp)
    comp["ΔAIC"] = comp["AIC"] - comp.groupby("Group")["AIC"].transform("min")
    best = {g: s.loc[s["AIC"].idxmin(), "Model"] for g, s in comp.groupby("Group")}
    with st.spinner("Bootstrapping…") if boot else st.empty():
        for (grp, model), f in fits.items():
            bt = e.bootstrap_ecx(f, xs, n_boot=BOOT) if boot else {}
            pos = f.x[f.x > 0]
            for x in xs:
                est, lo, hi, se = f.ecx(x, scale=scale)
                row = {"Group": grp, "Model": model, "Best (lowest AIC)": model == best[grp], "Endpoint": f"EC{x:g}",
                       f"Estimate ({d['unit']})": est, "SE": se, "95% CI low": lo, "95% CI high": hi}
                if boot:
                    row["Bootstrap CI low"], row["Bootstrap CI high"] = bt[x][:2]
                row["Note"] = ("extrapolated beyond tested range" if est < pos.min() or est > pos.max() else "")
                notes = [row["Note"]] if row["Note"] else []
                if not f.success:
                    notes.append("fit did not converge")
                if not all(np.isfinite(v) for v in (se, lo, hi)):
                    notes.append("interval/uncertainty unavailable or unbounded")
                row["Note"] = "; ".join(notes)
                rows.append(row)
    res = pd.DataFrame(rows)
    res["Observations retained"] = [len(fits[(r["Group"], r["Model"])].x) for r in rows]
    res["Observations excluded by review"] = [
        int(((original_groups == row["Group"]).to_numpy() & ~included).sum()) for row in rows
    ]
    context = st.session_state.get("_ec_sheet_context", {})
    for column, value in reversed(list(context.items())):
        res.insert(0, column, value)
        comp.insert(0, column, value)
    show_best = st.toggle("Show only the best model per group", True, key="dr_best")
    view = res[res["Best (lowest AIC)"]] if show_best else res
    st.subheader("Effect concentrations")
    st.dataframe(view.style.format(precision=4), hide_index=True)
    download_df(view, "effect_concentrations")
    if view["Note"].str.len().gt(0).any():
        st.warning("Some effect concentrations need review. See Note for extrapolation, convergence or interval limitations; a numeric estimate alone does not establish a reliable endpoint.")
    st.caption("ECx = concentration giving x % of the full effect predicted by the model (relative to the control "
               "level). Confidence intervals: delta method on the " + ci_scale.split(" (")[0] + " scale"
               + (", t-based with the heterogeneity factor when the χ² test shows extra-binomial variation."
                  if d["quantal"] else ", t distribution.")
               + " Estimates and standard errors agree with R drc (observed-information covariance)."
               + " Prefer EC10 over NOEC as the chronic endpoint where the model fits well (OECD 54; ECHA R.10).")

    st.subheader("Charts")
    curve_charts(d, fits, best, models, xs)

    with st.expander("Model comparison and parameters"):
        st.dataframe(comp.style.format(precision=3), hide_index=True)
        download_df(comp, "model_comparison")
        st.caption("Lower AIC is better; ΔAIC < 2 means the models fit about equally well. A small lack-of-fit / χ² "
                   "p-value (< 0.05) means the model does not describe the data.")
        pick = st.selectbox("Parameters of", [f"{g} – {m}" for g, m in fits], key="dr_par")
        g, m = pick.split(" – ", 1)
        f = fits[(g, m)]
        st.dataframe(f.param_table().style.format(precision=4), hide_index=True)
        st.caption("Model: y = d + (c − d)·F(b·(ln x − ln e)); for the log-logistic and log-normal models e is the "
                   "EC50." + (f" Heterogeneity factor {f.heterogeneity:.2f}." if f.kind == "quantal" else ""))

    return res


def _noec_for(d, m):
    """NOEC/LOEC of one group for marking on the chart (Dunnett or Fisher, α = 0.05)."""
    try:
        if d["quantal"]:
            return e.noec_quantal(d["x"][m], d["r"][m], d["n"][m])[1]
        y, x = d["y"][m], d["x"][m]
        direction = "decrease" if y[x == x.min()].mean() > y[x == x.max()].mean() else "increase"
        return e.noec_continuous(x, y, direction)[1]
    except (ValueError, ZeroDivisionError):
        return {"NOEC": np.nan, "LOEC": np.nan}


EC_COLORS = {10: "#2a9d8f", 20: "#e9c46a", 50: "#d1495b"}
PALETTES = {"Safe": px.colors.qualitative.Safe, "Plotly": px.colors.qualitative.Plotly,
            "Bold": px.colors.qualitative.Bold, "Dark": px.colors.qualitative.Dark24}
LEGEND = {"Inside, top left": dict(x=0.02, y=0.98, xanchor="left", yanchor="top"),
          "Inside, top right": dict(x=0.98, y=0.98, xanchor="right", yanchor="top"),
          "Inside, bottom right": dict(x=0.98, y=0.02, xanchor="right", yanchor="bottom"),
          "Below the chart": dict(orientation="h", x=0, y=-0.22, xanchor="left", yanchor="top"),
          "Right of the chart": dict(x=1.02, y=1, xanchor="left", yanchor="top")}


def _scale(f, mode):
    """Function converting responses of fit f to the chosen y-axis scale."""
    if f.kind == "quantal" or mode == "As measured":
        return (lambda y: 100 * np.asarray(y)) if f.kind == "quantal" and mode != "As measured" else (lambda y: y)
    d0 = f.theta[3]
    if mode == "% of control":
        return lambda y: 100 * np.asarray(y) / d0
    return lambda y: 100 * (d0 - np.asarray(y)) / d0  # % inhibition


def chart_style(d, groups):
    """Style settings shared by all concentration-response charts."""
    with st.expander("🎨 Chart style — titles, labels, legend, guide lines"):
        c1, c2, c3 = st.columns(3)
        prefix = c1.selectbox("Endpoint name", ["EC", "IC", "LC", "ED", "ErC", "EyC"], key="dr_prefix",
                              help="EC = effect, IC = inhibitory, LC = lethal concentration; ErC/EyC = growth rate / "
                                   "yield (OECD 201).")
        yscale = c2.selectbox("Y axis", ["As measured", "% inhibition", "% of control"] if not d["quantal"]
                              else ["% affected", "As measured"], key="dr_yscale",
                              help="% inhibition and % of control are relative to the fitted control level.")
        palette = c3.selectbox("Colours", list(PALETTES), key="dr_palette")
        c1, c2, c3 = st.columns(3)
        title = c1.text_input("Title (empty = automatic)", "", key="dr_title")
        xlab = c2.text_input("X-axis label", f"Concentration ({d['unit']})", key=f"dr_xlab_{d['unit']}")
        default_y = d["ylabel"] if yscale == "As measured" else {"% inhibition": "Inhibition (%)",
                                                                 "% of control": "Response (% of control)",
                                                                 "% affected": "Affected (%)"}[yscale]
        ylab = c3.text_input("Y-axis label", default_y, key=f"dr_ylab_{yscale}_{d['ylabel']}")
        c1, c2, c3 = st.columns(3)
        legend = c1.selectbox("Legend", list(LEGEND), key="dr_legend")
        ecstyle = c2.selectbox("ECx markers", ["Point + label", "Dashed lines to the axes", "Both"], key="dr_ecstyle")
        ref = c3.checkbox("Horizontal line at the EC50 response", True, key="dr_ref")
        c1, c2, c3 = st.columns(3)
        in_legend = c1.checkbox("EC50 value in the legend", True, key="dr_inleg")
        controls = c2.checkbox("Show controls (left of the axis)", True, key="dr_ctrl")
        gridlines = c3.checkbox("Gridlines", False, key="dr_grid")
        c1, c2 = st.columns(2)
        msize = c1.slider("Point size", 4, 16, 9, key="dr_msize")
        lwidth = c2.slider("Line width", 1.0, 5.0, 2.5, 0.5, key="dr_lwidth")
    return dict(prefix=prefix, yscale=yscale, colors=PALETTES[palette], title=title, xlab=xlab, ylab=ylab,
                legend=legend, ecstyle=ecstyle, ref=ref, in_legend=in_legend, controls=controls,
                gridlines=gridlines, msize=msize, lwidth=lwidth)


def curve_charts(d, fits, best, models, xs):
    """Concentration-response charts, one per group or combined, with optional ECx, NOEC and LOEC markers."""
    groups = [g for g in sorted(d["group"].unique()) if g in best]
    missing = [g for g in sorted(d["group"].unique()) if g not in best]
    if missing:
        st.info("No fitted curve is available for: " + ", ".join(map(str, missing)))
    c1, c2, c3 = st.columns([1.2, 1, 1])
    layout = c1.radio("Layout", ["One chart per group", "All groups in one chart"] if len(groups) > 1
                      else ["One chart"], index=1 if len(groups) > 1 else 0, horizontal=True, key="dr_layout")
    curves = c2.radio("Curves", ["Best model", "All models"], horizontal=True, key="dr_curves")
    points = c3.radio("Data", ["Replicates", "Mean ± SD", "Mean", "None"], horizontal=True, key="dr_points")
    sty = chart_style(d, groups)
    pre = sty["prefix"]
    ec_opts = [f"{pre}{x:g}" for x in xs]
    marks = st.multiselect("Show on the chart", ec_opts + [f"95 % CI of {pre}x", "NOEC", "LOEC", "Confidence band"],
                           default=[o for o in ec_opts if o in (f"{pre}10", f"{pre}50")] + [f"95 % CI of {pre}x",
                                                                                         "Confidence band"],
                           key=f"dr_marks_{pre}")
    pos_all = np.concatenate([f.x[f.x > 0] for f in fits.values()])
    xmax = max(f.x.max() for f in fits.values())
    grid = np.logspace(np.log10(pos_all.min()) - 0.7, np.log10(xmax) + 0.3, 300)
    ctrl_x = pos_all.min() / 10 ** 0.9  # controls drawn left of the lowest concentration on the log axis
    xleft = ctrl_x / 10 ** 0.15 if sty["controls"] else grid[0]
    sets = [[g] for g in groups] if layout == "One chart per group" else [groups]
    rows = []
    for gset in sets:
        fig = go.Figure()
        single = len(gset) == 1
        ymin = []
        for i, grp in enumerate(gset):
            col = sty["colors"][groups.index(grp) % len(sty["colors"])]
            tag = "" if grp == "All" or single else f"{grp} – "
            name = "Data" if grp == "All" else grp
            f0 = fits.get((grp, best[grp]))
            if f0 is None:
                continue
            T = _scale(f0, sty["yscale"])
            m = (d["group"] == grp).to_numpy()
            keep = (f0.x > 0) | sty["controls"]
            xp = np.where(f0.x > 0, f0.x, ctrl_x)[keep]
            yp = T(f0.y)[keep]
            ec50 = f0.ecx(50)[0]
            label = f"{name} ({pre}50 = {ec50:.3g} {d['unit']})" if sty["in_legend"] else name
            if points != "None":
                if points == "Replicates":
                    fig.add_scatter(x=xp, y=yp, mode="markers", name=label, legendgroup=grp, showlegend=False,
                                    marker=dict(color=col, size=sty["msize"], opacity=0.8,
                                                line=dict(color="white", width=1)))
                else:
                    agg = pd.DataFrame({"x": xp, "y": yp}).groupby("x")["y"].agg(["mean", "std"]).reset_index()
                    fig.add_scatter(x=agg["x"], y=agg["mean"], mode="markers", name=label, legendgroup=grp,
                                    showlegend=False, marker=dict(color=col, size=sty["msize"],
                                                                  line=dict(color="white", width=1)),
                                    error_y=dict(type="data", array=agg["std"].fillna(0), visible=True, color=col)
                                    if points == "Mean ± SD" else None)
                ymin.append(np.nanmin(yp))
            for j, model in enumerate(models if curves == "All models" else [best[grp]]):
                f = fits.get((grp, model))
                if f is None:
                    continue
                if model == best[grp] and "Confidence band" in marks:
                    lo, hi = f.band(grid)
                    fig.add_scatter(x=np.r_[grid, grid[::-1]], y=T(np.r_[lo, hi[::-1]]), fill="toself",
                                    line=dict(width=0), fillcolor=col, opacity=0.15, showlegend=False,
                                    hoverinfo="skip", legendgroup=grp)
                is_best = model == best[grp]
                fig.add_scatter(x=grid, y=T(f.predict(grid)), mode="lines", legendgroup=grp,
                                name=label if is_best and curves == "Best model" else f"{tag}{model}",
                                line=dict(color=col, width=sty["lwidth"],
                                          dash=["solid", "dash", "dot", "dashdot"][j % 4]))
                ymin.append(float(np.nanmin(T(f.predict(grid)))))
        y0 = min(ymin) if ymin else 0
        for i, grp in enumerate(gset):
            f = fits.get((grp, best[grp]))
            if f is None:
                continue
            T = _scale(f, sty["yscale"])
            col = sty["colors"][groups.index(grp) % len(sty["colors"])]
            tag = "" if grp == "All" or single else f"{grp} – "
            m = (d["group"] == grp).to_numpy()
            for x in xs:
                lab = f"{pre}{x:g}"
                if lab not in marks:
                    continue
                est, lo, hi, _ = f.ecx(x)
                yv = float(T(f.predict(est)))
                ecol = EC_COLORS.get(int(x), "#555") if single and len(xs) > 1 else col
                if sty["ecstyle"] != "Point + label":
                    fig.add_scatter(x=[est, est, xleft], y=[y0, yv, yv], mode="lines", showlegend=False,
                                    hoverinfo="skip", line=dict(color=ecol, width=1.2, dash="dash"))
                if sty["ecstyle"] != "Dashed lines to the axes" or f"95 % CI of {pre}x" in marks:
                    err = dict(type="data", symmetric=False, array=[hi - est], arrayminus=[est - lo], visible=True,
                               color=ecol) if f"95 % CI of {pre}x" in marks and np.isfinite(hi) else None
                    fig.add_scatter(x=[est], y=[yv], mode="markers", error_x=err, showlegend=False,
                                    marker=dict(color=ecol, symbol="diamond", size=sty["msize"] + 2,
                                                line=dict(color="white", width=1)),
                                    hovertemplate=f"{lab} %{{x:.4g}} ({lo:.3g}–{hi:.3g})<extra>{grp}</extra>")
                if sty["ecstyle"] != "Dashed lines to the axes":
                    k = xs.index(x)
                    fig.add_annotation(x=np.log10(est), y=yv, text=f"{tag}{lab} = {est:.3g}", showarrow=True,
                                       arrowhead=0, arrowcolor=ecol, ax=55, ay=-30 if (k + i) % 2 == 0 else 30,
                                       font=dict(color=ecol, size=12), bgcolor="rgba(255,255,255,0.85)")
                if x == 50 and sty["ref"] and i == 0 and (single or sty["yscale"] != "As measured"):
                    fig.add_hline(y=yv, line_dash="dot", line_color="#8a94a6", line_width=1,
                                  annotation_text="50 % effect", annotation_position="top right",
                                  annotation_font_color="#8a94a6")
                rows.append({"Group": grp, "Marker": lab, "Value": est, "95% CI low": lo, "95% CI high": hi})
            if "NOEC" in marks or "LOEC" in marks:
                info = _noec_for(d, m)
                for lab, dash, ncol in (("NOEC", "dash", "#2a9d8f"), ("LOEC", "dot", "#d1495b")):
                    v = info.get(lab, np.nan)
                    if lab in marks and np.isfinite(v):
                        fig.add_vline(x=v, line_dash=dash, line_color=ncol if single else col, line_width=1.5,
                                      annotation_text=f"{tag}{lab} = {v:g}", annotation_position="top left"
                                      if lab == "NOEC" else "top right", annotation_font_color=ncol if single else col)
                        rows.append({"Group": grp, "Marker": lab, "Value": v})
        auto = gset[0] if single and gset[0] != "All" else "Concentration-response curves"
        fig.update_xaxes(type="log", title=sty["xlab"] + (" — controls at the far left" if sty["controls"] and
                                                           sty["xlab"].startswith("Concentration (") else ""),
                         range=[np.log10(xleft), np.log10(grid[-1])], showgrid=sty["gridlines"],
                         minor=dict(showgrid=sty["gridlines"]), ticks="outside", showline=True, linecolor="#333")
        fig.update_yaxes(showgrid=sty["gridlines"], ticks="outside", showline=True, linecolor="#333", zeroline=False)
        sheet_label = st.session_state.get("_ec_sheet_label", "")
        title = (sheet_label + " · " if sheet_label else "") + (sty["title"] or auto)
        fig.update_layout(title=dict(text=title, x=0.5, xanchor="center"), yaxis_title=sty["ylab"],
                          height=520, showlegend=True, legend=dict(LEGEND[sty["legend"]], bgcolor="rgba(255,255,255,0.8)",
                                                                   bordercolor="#dde", borderwidth=1))
        show_fig(fig)
    if rows:
        mk = pd.DataFrame(rows)
        with st.expander("Values marked on the charts"):
            st.dataframe(mk.style.format(precision=4), hide_index=True)
            download_df(mk, "chart_markers")
            st.caption("NOEC/LOEC on the charts: Dunnett (continuous) or Fisher with Holm (quantal), α = 0.05; "
                       "use *NOEC / LOEC* for other tests and the full table.")


# ---------------------------------------------------------------- 2. NOEC / LOEC

def noec_page(df):
    d = test_data(df, "nc")
    if d is None:
        return
    c1, c2, c3 = st.columns(3)
    alpha = c3.number_input("Significance level α", 0.001, 0.2, 0.05, key="nc_alpha")
    if d["quantal"]:
        method = c1.selectbox("Test", e.NOEC_TESTS_QUANTAL, key="nc_qmethod",
                              help="Fisher: each concentration vs control (Holm). Cochran-Armitage: step-down trend "
                                   "test, more powerful for a monotone dose-response (OECD 54).")
        direction = "increase"
    else:
        method = c1.selectbox("Test", e.NOEC_TESTS, key="nc_method",
                              help="OECD 54: for a monotone response prefer the step-down Williams test (normal "
                                   "data) or Jonckheere-Terpstra (non-normal); Dunnett when monotonicity is doubtful. "
                                   "Welch (Holm) allows unequal variances; Dunn (Holm) compares pooled ranks with tie correction. "
                                   "Mann-Whitney with Holm has little power with 3 replicates.")
        direction = c2.radio("Effect looked for", ["decrease", "increase"], key="nc_dir", horizontal=True)
    for grp in sorted(d["group"].unique()):
        m = d["group"] == grp
        if d["group"].nunique() > 1:
            st.subheader(grp)
        if d["quantal"]:
            table, info = e.noec_quantal(d["x"][m], d["r"][m], d["n"][m], alpha, method)
        else:
            with st.spinner("Simulating Williams critical values…") if method.startswith("Williams") else st.empty():
                try:
                    table, info = e.noec_continuous(d["x"][m], d["y"][m], direction, method, alpha)
                except ValueError as exc:
                    st.warning(str(exc))
                    continue
        k = st.columns(3)
        k[0].metric(f"NOEC ({d['unit']})", _fmt(info["NOEC"]))
        k[1].metric(f"LOEC ({d['unit']})", _fmt(info["LOEC"]))
        k[2].metric(f"MATC ({d['unit']})", _fmt(info["MATC"]), help="Geometric mean of NOEC and LOEC")
        st.dataframe(table.style.format(precision=4), hide_index=True)
        download_df(table, f"noec_{grp}")
        notes = []
        if not np.isfinite(info["LOEC"]):
            notes.append("No concentration differs significantly from the control: NOEC ≥ highest tested concentration.")
        if info.get("non_monotonic"):
            notes.append("Not every concentration above the LOEC is significant: check for a non-monotonic response.")
        if not d["quantal"]:
            notes.append(f"Control concentration: {info['control_concentration']:g} (lowest supplied concentration). "
                         f"One-sided p-values: {info['p_adjustment']} procedure.")
            if info['control_concentration'] != 0:
                notes.append("No zero-concentration control was supplied; confirm that the lowest group is the intended control.")
            if info["shapiro_p"] < 0.05:
                notes.append(f"Residuals not normal (Shapiro-Wilk p = {info['shapiro_p']:.3f}): consider rank methods such as Dunn or Mann-Whitney.")
            if info["levene_p"] < 0.05:
                notes.append(f"Unequal variances (Levene p = {info['levene_p']:.3f}): consider Welch (Holm).")
            if method == "Dunnett":
                notes.append(f"MDD (%) uses a one-sided Dunnett critical value ({info['dunnett_critical']:.3f}); "
                             "a large MDD limits interpretation of a nonsignificant result.")
            else:
                notes.append("MDD is not calculated for this method; the Dunnett formula does not describe its detection limit.")
            if method.startswith("Williams"):
                notes.append(f"Williams critical values: Monte-Carlo simulation ({'50 000' if IS_BROWSER else '200 000'} runs) "
                             "for these group sizes; "
                             "they reproduce Williams' (1971) tables.")
            if "step-down" in method:
                notes.append("Step-down: the highest concentration is tested first; testing stops at the first "
                             "non-significant concentration.")
        st.caption(" ".join(notes))
    st.info("NOEC/LOEC depend on the tested concentrations and replication. Regulators (OECD 54, ECHA R.10) prefer "
            "EC10 from a fitted model as the chronic endpoint — see *Dose-response*.")


# ---------------------------------------------------------------- 3. species sensitivity distribution

def ssd_page(df):
    cols = list(df.columns)
    num = numeric_cols(df)
    text = [c for c in cols if c not in num]
    if not num or not text:
        st.warning("Needs a species column and a numeric toxicity value column (one row per species or test). "
                   "Try the example *Species sensitivity data (SSD)*.")
        return
    c1, c2, c3, c4 = st.columns(4)
    with c1:
        sp = _pick("Species", text, ("species", "organism", "taxon"), "ssd_sp")
    with c2:
        val = _pick("Toxicity value", num, ("value", "noec", "ec10", "ec50", "lc50", "conc"), "ssd_val")
    with c3:
        grp = _pick("Taxonomic group (optional)", [c for c in text if c != sp], ("group", "taxon", "class", "phylum"),
                    "ssd_grp", optional=True)
    unit = c4.text_input("Unit", "µg/L" if "ug" in val.lower() or "µg" in val else "mg/L", key="ssd_unit")
    s = e.species_means(df, sp, val, None if grp == "(none)" else grp)
    if len(s) < 5:
        st.warning(f"Only {len(s)} species with a positive value: an SSD needs at least 8–10.")
        return
    c1, c2, c3 = st.columns(3)
    p = c1.number_input("Hazardous concentration for (% of species)", 1.0, 50.0, 5.0, key="ssd_p") / 100
    af = c2.number_input("Assessment factor on the HC5", 1.0, 5.0, 3.0, 0.5, key="ssd_af",
                         help="ECHA R.10 / TGD 27: 1–5, depending on data quality, number of taxa and the fit.")
    pec = c3.number_input(f"Environmental concentration for PAF ({unit}, optional)", 0.0, 1e9, 0.0, key="ssd_pec")
    models = st.multiselect("Distributions", e.SSD_MODELS, default=e.SSD_DEFAULT, key="ssd_models",
                            help="The six distributions of the Canadian/Australian SSD guidance (as in R ssdtools). "
                                 "The model-averaged HC uses AICc weights.")
    if not models:
        return
    fits = {m: e.SSDFit(m, s["Value"]) for m in models}
    grid = np.logspace(np.log10(s["Value"].min()) - 1, np.log10(s["Value"].max()) + 0.5, 200)
    rows, bands = [], {}
    w = dict(zip(models, e.ssd_weights(list(fits.values()))))
    with st.spinner("Bootstrapping the HC and testing the fits…"):
        for m, f in fits.items():
            lo, hi, band = f.bootstrap(p, n_boot=BOOT, grid=grid)
            bands[m] = band
            ad, adp = f.goodness_of_fit()
            rows.append({"Model": m, f"HC{p * 100:g} ({unit})": f.hc(p), "95% CI low": lo, "95% CI high": hi,
                         "AICc": f.aicc, "Weight": w[m], "Anderson-Darling p": adp,
                         **({f"PAF at {pec:g} {unit} (%)": 100 * float(f.cdf(pec))} if pec > 0 else {})})
        avg = e.ssd_average(list(fits.values()), p, n_boot=2 * BOOT, grid=grid) if len(fits) > 1 else None
    res = pd.DataFrame(rows)
    res["ΔAICc"] = res["AICc"] - res["AICc"].min()
    if avg:
        res = pd.concat([res, pd.DataFrame([{"Model": "Model average", f"HC{p * 100:g} ({unit})": avg["est"],
                                             "95% CI low": avg["lcl"], "95% CI high": avg["ucl"], "Weight": 1.0,
                                             **({f"PAF at {pec:g} {unit} (%)": 100 * float(avg["cdf"](pec))}
                                                if pec > 0 else {})}])], ignore_index=True)
        bands["Model average"] = avg["band"]
    best = res.loc[res["AICc"].idxmin(), "Model"]
    med, lower, _ = e.aldenberg_jaworska(s["Value"], p)
    headline = st.radio("Headline HC", (["Model average"] if avg else []) + models, horizontal=True, key="ssd_head",
                        help="Model averaging (ssdtools, Canada/Australia) or a single distribution such as the "
                             "log-normal (EU guidance).")
    hc = avg["est"] if headline == "Model average" else fits[headline].hc(p)
    k = st.columns(4)
    k[0].metric(f"HC{p * 100:g}, {headline.lower()} ({unit})", _fmt(hc))
    k[1].metric("Lower 95 % limit (log-normal, Aldenberg-Jaworska)", _fmt(lower))
    k[2].metric(f"PNEC = HC{p * 100:g} / {af:g}", _fmt(hc / af))
    k[3].metric("Species / groups", f"{len(s)} / {s['Group'].nunique() if 'Group' in s else '—'}")
    st.dataframe(res.style.format(precision=4), hide_index=True)
    download_df(res, "ssd_fits")
    notes = [f"Lowest AICc: {best}. Maximum-likelihood fits and AICc weights reproduce R ssdtools; the model average "
             f"is where the weighted mixture of the distributions reaches {p * 100:g} %. Log-normal Aldenberg-Jaworska "
             f"median HC: {_fmt(med)} {unit}. Bootstrap: parametric ({BOOT} per distribution, {2 * BOOT} for the average)."]
    if len(s) < 10 or ("Group" in s and s["Group"].nunique() < 8):
        notes.append("⚠️ ECHA R.10 / TGD 27 ask for at least 10 (preferably 15) species from at least 8 taxonomic "
                     "groups for an SSD-based PNEC.")
    if (res["Anderson-Darling p"].dropna() < 0.05).all():
        notes.append("⚠️ No model fits well (Anderson-Darling p < 0.05): check for bimodality, e.g. a specific mode of "
                     "action that makes one group much more sensitive.")
    st.caption(" ".join(notes))

    opts = (["Model average"] if avg else []) + models
    model = st.radio("Curve", opts, index=0, horizontal=True, key="ssd_curve")
    cdf = avg["cdf"] if model == "Model average" else fits[model].cdf
    hc_curve = avg["est"] if model == "Model average" else fits[model].hc(p)
    fig = go.Figure()
    if bands.get(model) is not None:
        lo, hi = bands[model]
        fig.add_scatter(x=np.r_[grid, grid[::-1]], y=100 * np.r_[lo, hi[::-1]], fill="toself", line=dict(width=0),
                        fillcolor="#1f6f8b", opacity=0.15, name="95 % confidence band", hoverinfo="skip")
    fig.add_scatter(x=grid, y=100 * cdf(grid), mode="lines", name=model, line=dict(color="#1f6f8b", width=2.5))
    pp = 100 * e.plotting_positions(len(s))
    sd = s.assign(PP=pp)
    groups = sd["Group"] if "Group" in sd else pd.Series("Species", index=sd.index)
    for i, (gname, g) in enumerate(sd.groupby(groups)):
        fig.add_scatter(x=g["Value"], y=g["PP"], mode="markers+text", text=g["Species"], textposition="middle right",
                        textfont=dict(size=9), name=str(gname), marker=dict(size=9, color=COLORS[i % len(COLORS)]))
    fig.add_vline(x=hc_curve, line_dash="dash", line_color="#d1495b",
                  annotation_text=f"HC{p * 100:g} = {_fmt(hc_curve, 3)}")
    if pec > 0:
        fig.add_vline(x=pec, line_dash="dot", line_color="#555", annotation_text=f"PAF {100 * float(cdf(pec)):.1f} %",
                      annotation_position="bottom right")
    fig.update_xaxes(type="log", title=f"Toxicity value ({unit})")
    fig.update_layout(title="Species sensitivity distribution", yaxis_title="Potentially affected fraction (%)",
                      yaxis_range=[0, 100], height=560)
    show_fig(fig)
    with st.expander("Species values used"):
        st.dataframe(s.style.format(precision=4), hide_index=True)
        download_df(s, "ssd_species_values")
        st.caption("Several values for one species are combined as their geometric mean (ECHA R.10). Plotting "
                   "positions: Hazen, (i − 0.5)/n.")


# ---------------------------------------------------------------- 4. PNEC by assessment factors

def pnec_page(df):
    st.caption("Enter the toxicity data for one substance, or take them from the loaded table. PNEC and MAC-QS "
               "follow ECHA R.10 (Table R.10-4) and the WFD guidance No. 27.")
    start = pd.DataFrame([
        {"Species": "Raphidocelis subcapitata", "Trophic level": e.TROPHIC[0], "Duration": e.DURATIONS[0], "Value": None},
        {"Species": "Daphnia magna", "Trophic level": e.TROPHIC[1], "Duration": e.DURATIONS[0], "Value": None},
        {"Species": "Danio rerio", "Trophic level": e.TROPHIC[2], "Duration": e.DURATIONS[0], "Value": None},
        {"Species": "Raphidocelis subcapitata", "Trophic level": e.TROPHIC[0], "Duration": e.DURATIONS[1], "Value": None},
        {"Species": "Daphnia magna", "Trophic level": e.TROPHIC[1], "Duration": e.DURATIONS[1], "Value": None},
    ])
    c1, c2 = st.columns(2)
    unit = c1.text_input("Unit of the values", "µg/L", key="pn_unit")
    marine = c2.radio("Compartment", ["Freshwater", "Marine"], horizontal=True, key="pn_comp") == "Marine"
    data = st.data_editor(start, num_rows="dynamic", hide_index=True, key="pn_data",
                          column_config={"Trophic level": st.column_config.SelectboxColumn(options=e.TROPHIC),
                                         "Duration": st.column_config.SelectboxColumn(options=e.DURATIONS),
                                         "Value": st.column_config.NumberColumn(format="%.4g")})
    r = e.derive_pnec(data, marine)
    if not np.isfinite(r["PNEC"]):
        st.info("Enter toxicity values (L(E)C50 for short-term tests; EC10 or NOEC for long-term tests).")
        return
    k = st.columns(3)
    k[0].metric(f"PNEC ({unit})", _fmt(r["PNEC"]))
    k[1].metric("Assessment factor", f"{r['AF']:g}")
    k[2].metric(f"MAC-QS ({unit})", _fmt(r.get("MAC-QS", np.nan)),
                help="Short-term quality standard: lowest L(E)C50 / 100 (TGD 27); needs the acute base set. "
                     "The factor may be lowered to 10 with low variability or a known mode of action.")
    st.success(f"PNEC = {_fmt(r['critical'])} {unit} ({r['species']}) / {r['AF']:g} — {r['basis']}.")
    for n in r["notes"]:
        st.warning(n)
    st.dataframe(r["candidates"].style.format(precision=4), hide_index=True)
    download_df(r["candidates"], "pnec_derivation")
    if len(r["acr"]):
        st.subheader("Acute-to-chronic ratios")
        st.dataframe(r["acr"].style.format(precision=3), hide_index=True)
        st.caption("Typical ACRs are around 10; much larger values point to a specific chronic mode of action.")
    with st.expander("Assessment factors (ECHA R.10, Table R.10-4, freshwater)"):
        st.table(pd.DataFrame({
            "Available data": ["At least one short-term L(E)C50 from each of three trophic levels (fish, invertebrates, "
                               "algae)", "One long-term EC10/NOEC (fish or Daphnia)",
                               "Two long-term EC10/NOEC from two trophic levels",
                               "Long-term EC10/NOEC from at least three species of three trophic levels",
                               "Species sensitivity distribution", "Field or mesocosm data"],
            "Factor": ["1000", "100", "50", "10", "5–1 (on HC5)", "case by case"]}))
        st.caption("Factors are applied to the lowest relevant value. Marine waters: × 10 (Table R.10-5).")


# ---------------------------------------------------------------- monitoring data shared by RQ and EQS

def monitoring(df, key):
    """Date/site columns, substance columns and unit. Returns values in µg/L with censoring flags."""
    cols = list(df.columns)
    date_guess = w.detect_date_column(df)
    text = [c for c in cols if not pd.api.types.is_numeric_dtype(df[c]) and c != date_guess
            and 1 < df[c].nunique() <= 50 and df[c].astype(str).str.match(r"^\s*[<>]").mean() < 0.2]
    c1, c2, c3 = st.columns(3)
    date_col = c1.selectbox("Date column (optional)", ["(none)"] + cols,
                            index=1 + cols.index(date_guess) if date_guess else 0, key=f"{key}_date")
    site_guess = next((c for c in text if any(k in c.lower() for k in ("site", "location", "station", "point"))), None)
    site_col = c2.selectbox("Site column (optional)", ["(none)"] + text,
                            index=1 + text.index(site_guess) if site_guess else 0, key=f"{key}_site")
    cand = [c for c in cols if c not in (date_col, site_col) and c not in text
            and (pd.api.types.is_numeric_dtype(df[c]) or w.parse_censored(df[c])[0].notna().mean() > 0.3)]
    unit_guess = next((u for u in ("ng/L", "µg/L", "mg/L") if any(u in c or u.replace("µ", "u") in c for c in cand)), "µg/L")
    unit = c3.selectbox("Unit of the concentrations", list(e.UNITS_TO_UG), index=list(e.UNITS_TO_UG).index(unit_guess),
                        key=f"{key}_unit")
    subs = st.multiselect("Substance columns", cand, default=cand, key=f"{key}_subs",
                          help="Values such as '<0.05' or 'n.d.' are read as below the LOQ.")
    if not subs:
        return None
    f = e.UNITS_TO_UG[unit]
    vals, cens = {}, {}
    for c in subs:
        v, lc, _ = w.parse_censored(df[c])
        vals[c], cens[c] = v.to_numpy() * f, lc
    dates = w.parse_dates(df[date_col]) if date_col != "(none)" else pd.Series(pd.NaT, index=df.index)
    site = df[site_col].astype(str) if site_col != "(none)" else pd.Series("All samples", index=df.index)
    return {"values": pd.DataFrame(vals, index=df.index), "censored": pd.DataFrame(cens, index=df.index),
            "dates": dates, "site": site, "subs": subs, "unit": unit}


def _names(m):
    """Column header without the unit, e.g. 'Diuron (ng/L)' -> 'Diuron'."""
    return {c: str(c).split(" (")[0].split(" [")[0].strip() for c in m["subs"]}


# ---------------------------------------------------------------- 5. risk quotients

def rq_page(df):
    m = monitoring(df, "rq")
    if m is None:
        return
    eqs = e.eqs_table().set_index("Substance")
    names = _names(m)
    thr = pd.DataFrame([{"Column": c, "PNEC (µg/L)": None,
                         "AA-EQS (µg/L)": eqs.loc[s, "AA-EQS (µg/L)"] if (s := e.match_substance(c, eqs.index)) else None,
                         "MAC-EQS (µg/L)": eqs.loc[s, "MAC-EQS (µg/L)"] if s else None,
                         "EC50 algae (µg/L)": None, "EC50 invertebrates (µg/L)": None, "EC50 fish (µg/L)": None}
                        for c in m["subs"]])
    st.caption("Threshold values per substance in **µg/L**. EQS values are filled in from the EU list where the name "
               "matches; add PNECs (e.g. from the *PNEC* or *SSD* functions, or the NORMAN database) and, optionally, "
               "EC50 values for toxic units.")
    thr = st.data_editor(thr, hide_index=True, disabled=["Column"], key="rq_thr",
                         column_config={c: st.column_config.NumberColumn(format="%.4g") for c in thr.columns[1:]})
    c1, c2, c3 = st.columns(3)
    basis = c1.selectbox("Threshold for RQ", ["PNEC, else AA-EQS", "AA-EQS", "MAC-EQS", "PNEC"], key="rq_basis")
    nd = c2.selectbox("Results below the LOQ", ["Not counted (0)", "LOQ/2", "LOQ"], key="rq_nd",
                      help="Counting non-detects at LOQ/2 can create risk out of nothing when the LOQ is above the "
                           "threshold; 0 is usual for mixture sums.")
    level = c3.selectbox("Exposure", ["Each sample", "Mean per site", "P95 per site", "Maximum per site"], key="rq_level",
                         help="Mean ≈ realistic (chronic), P95/maximum ≈ worst case.")
    t = thr.set_index("Column")
    pnec = pd.to_numeric(t["PNEC (µg/L)"], errors="coerce")
    aa = pd.to_numeric(t["AA-EQS (µg/L)"], errors="coerce")
    mac = pd.to_numeric(t["MAC-EQS (µg/L)"], errors="coerce")
    threshold = {"PNEC, else AA-EQS": pnec.fillna(aa), "AA-EQS": aa, "MAC-EQS": mac, "PNEC": pnec}[basis]
    if ((threshold <= 0) | (threshold.notna() & ~np.isfinite(threshold))).any():
        st.error("Every supplied risk threshold must be positive and finite.")
        return
    if threshold.isna().all():
        st.info("Enter at least one threshold value in the table above.")
        return
    v, c = m["values"], m["censored"]
    used = v.where(~c, {"Not counted (0)": 0.0 * v, "LOQ/2": v / 2, "LOQ": v}[nd])
    label = m["site"] + (" " + m["dates"].dt.strftime("%Y-%m-%d") if m["dates"].notna().any() else
                         " #" + pd.Series(np.arange(1, len(v) + 1), index=v.index).astype(str))
    if level == "Each sample":
        expo = used.set_index(label)
    else:
        fn = {"Mean per site": "mean", "P95 per site": lambda s: s.quantile(0.95), "Maximum per site": "max"}[level]
        expo = used.groupby(m["site"]).agg(fn)
    rq = expo.div(threshold, axis=1)[[s for s in m["subs"] if np.isfinite(threshold[s])]]
    rq.columns = [names[s] for s in rq.columns]
    mix = e.mixture_summary(rq, planned=len(m["subs"]))

    st.subheader("Per substance")
    rows = []
    rq_s = used.div(threshold, axis=1)
    for s in m["subs"]:
        th = threshold[s]
        loq = v[s][c[s]].max() if c[s].any() else np.nan
        r = rq_s[s].dropna()
        rows.append({"Substance": names[s], "Threshold (µg/L)": th, "Samples": int(v[s].notna().sum()),
                     "Detected (%)": 100 * (~c[s] & v[s].notna()).sum() / max(v[s].notna().sum(), 1),
                     "Median RQ": r.median() if len(r) else np.nan, "Max RQ": r.max() if len(r) else np.nan,
                     "RQ ≥ 1 (% of samples)": 100 * (r >= 1).mean() if len(r) else np.nan,
                     "Risk class (max)": e.rq_class(r.max())[()] if len(r) else "",
                     "LOQ above threshold": bool(np.isfinite(loq) and np.isfinite(th) and loq > th)})
    per = pd.DataFrame(rows).sort_values("Max RQ", ascending=False)
    st.dataframe(per.style.format(precision=3).map(
        lambda x: {"High": "background-color: #fde2e1", "Medium": "background-color: #fff4d6",
                   "Low": "background-color: #e3f4e8"}.get(x, ""), subset=["Risk class (max)"]), hide_index=True)
    download_df(per, "risk_quotients_per_substance")
    st.caption("RQ = measured concentration / threshold. Classes (Hernando et al. 2006): < 0.1 low, 0.1–1 medium, "
               "≥ 1 high. 'LOQ above threshold' means a non-detect cannot show the absence of risk.")

    long = rq.reset_index(names="Sample").melt(id_vars="Sample", var_name="Substance", value_name="RQ").dropna()
    long = long[long["RQ"] > 0]
    if len(long):
        fig = px.strip(long, x="Substance", y="RQ", color="Substance", hover_data=["Sample"], log_y=True,
                       title=f"Risk quotients ({level.lower()}, threshold: {basis})")
        fig.add_hline(y=1, line_dash="dash", line_color="#d1495b", annotation_text="RQ = 1")
        fig.add_hline(y=0.1, line_dash="dot", line_color="#e8a33d", annotation_text="RQ = 0.1")
        fig.update_layout(showlegend=False, height=460)
        show_fig(fig)

    st.subheader("Mixture risk")
    res = pd.concat([mix, rq.add_prefix("RQ ")], axis=1).reset_index(names="Sample")
    st.dataframe(res.style.format(precision=3), hide_index=True)
    download_df(res, "mixture_risk")
    st.caption("Sum of RQs assumes concentration addition (Backhaus & Faust 2012), a protective default. MCR = sum RQ / "
               "max RQ: how many substances effectively contribute (Price & Han 2011). WHO/IPCS groups: I — one "
               "substance alone is a concern; II — low concern; IIIA/IIIB — the mixture is a concern although no single "
               "substance is, driven by one (MCR < 2) or by several substances.")
    if len(rq) <= 60 and rq.notna().any().any():
        bar = rq.reset_index(names="Sample").melt(id_vars="Sample", var_name="Substance", value_name="RQ").fillna(0)
        fig = px.bar(bar, x="Sample", y="RQ", color="Substance", title="Contribution of each substance to the sum of RQs")
        fig.add_hline(y=1, line_dash="dash", line_color="#d1495b")
        fig.update_layout(height=460, xaxis_tickangle=-45)
        show_fig(fig)

    ec = {lvl: pd.to_numeric(t[f"EC50 {lvl} (µg/L)"], errors="coerce") for lvl in ("algae", "invertebrates", "fish")}
    if any(s.notna().any() for s in ec.values()):
        st.subheader("Toxic units")
        af = st.number_input("Assessment factor for RQ_STU", 1.0, 10000.0, 1000.0, key="rq_stu_af")
        tu = pd.DataFrame({f"ΣTU {lvl}": expo[[s for s in m["subs"] if np.isfinite(ec[lvl][s])]]
                          .div(ec[lvl].dropna(), axis=1).sum(axis=1, min_count=1) for lvl in ec if ec[lvl].notna().any()})
        tu["Most sensitive group"] = tu.idxmax(axis=1).str.replace("ΣTU ", "")
        tu["RQ_STU"] = tu.drop(columns="Most sensitive group").max(axis=1) * af
        tu["Risk class"] = e.rq_class(tu["RQ_STU"])
        st.dataframe(tu.reset_index(names="Sample").style.format(precision=4), hide_index=True)
        download_df(tu.reset_index(names="Sample"), "toxic_units")
        st.caption("TU = concentration / EC50; ΣTU is summed per trophic level and RQ_STU = max(ΣTU) × AF "
                   "(Backhaus & Faust 2012). Missing EC50s leave a substance out of that group's sum.")


# ---------------------------------------------------------------- 6. EQS compliance

def _limits_manager(table):
    """Save the edited list, import a CSV, or fetch a current list from an approved web address."""
    from jilfema import online
    c = st.columns(3)
    name = c[0].text_input("Save as", "My limit values", key="eq_save_name")
    if c[0].button("💾 Save this list", key="eq_save"):
        e.save_limits(table, name)
        st.success(f"Saved '{name}'.")
    up = c[1].file_uploader("Import a list (CSV: Substance, CAS, AA, MAC in µg/L, ng/L or mg/L)", type=["csv"],
                            key="eq_import")
    if up is not None and c[1].button("Import", key="eq_import_go"):
        try:
            e.save_limits(pd.read_csv(up, sep=None, engine="python"), up.name.rsplit(".", 1)[0])
            st.success("Imported — choose it in the list above.")
        except Exception as ex:  # noqa: BLE001
            st.error(str(ex))
    url = c[2].text_input("Fetch a current list (CSV address)", online.settings().get("limits_url", ""),
                          key="eq_url", disabled=not online.enabled("limits"),
                          help="An HTTPS address on an approved site (e.g. a CSV kept in a GitHub repository). "
                               "Switch on in ⚙️ Settings → Online services.")
    if url and c[2].button("🌐 Fetch", key="eq_fetch", disabled=not online.enabled("limits")):
        try:
            e.fetch_limits(url, "Fetched " + __import__("datetime").date.today().isoformat())
            online.save_settings(limits_url=url)
            st.success("Fetched and saved — choose it in the list above.")
        except Exception as ex:  # noqa: BLE001
            st.error(str(ex))


def eqs_page(df):
    m = monitoring(df, "eq")
    if m is None:
        return
    with st.expander("EQS values (editable — choose, import or update a list of limit values)"):
        lists = [e.BUILT_IN] + e.saved_limits()
        which = st.selectbox("List of limit values", lists, key="eq_list")
        st.caption(e.EQS_SOURCE if which == e.BUILT_IN else f"Your saved list '{which}' (in ~/.jilfema/limits).")
        table = st.data_editor(e.eqs_table(which), num_rows="dynamic", hide_index=True, key=f"eq_table_{which}")
        _limits_manager(table)
    table = table.dropna(subset=["Substance"]).set_index("Substance")
    names = list(table.index)
    mp = pd.DataFrame([{"Column": c, "EQS substance": e.match_substance(c, names) or ""} for c in m["subs"]])
    c1, c2 = st.columns([2, 1])
    with c1:
        mp = st.data_editor(mp, hide_index=True, disabled=["Column"], key="eq_map",
                            column_config={"EQS substance": st.column_config.SelectboxColumn(options=[""] + names)})
    hard = c2.selectbox("Water hardness (mg CaCO₃/L), for cadmium", e.CD_CLASSES, index=2, key="eq_hard")
    by_year = c2.checkbox("Assess each calendar year", m["dates"].notna().any(), key="eq_year",
                          disabled=not m["dates"].notna().any())
    mp = mp[mp["EQS substance"] != ""]
    if mp.empty:
        st.info("No column matches a substance with an EQS. Choose the substance for each column in the table.")
        return
    year = m["dates"].dt.year if by_year else pd.Series("All", index=m["values"].index)
    rows = []
    for _, r in mp.iterrows():
        col, sub = r["Column"], r["EQS substance"]
        aa, mac = table.loc[sub, "AA-EQS (µg/L)"], table.loc[sub, "MAC-EQS (µg/L)"]
        aa, mac = pd.to_numeric(aa, errors="coerce"), pd.to_numeric(mac, errors="coerce")
        if sub == "Cadmium":
            aa, mac = e.cadmium_eqs(hard)
        for (site, yr), idx in m["values"].groupby([m["site"], year]).groups.items():
            res = e.eqs_assess(m["values"].loc[idx, col], m["censored"].loc[idx, col], aa, mac)
            if res:
                rows.append({"Substance": sub, "Site": site, "Year": yr, "AA-EQS": aa, "MAC-EQS": mac, **res})
    out = pd.DataFrame(rows)
    if out.empty:
        st.info("No values to assess.")
        return
    met = out.filter(like="EQS met")
    uncertain = out.get("MAC assessment", pd.Series("", index=out.index)).eq("Indeterminate")
    out["Status"] = np.select([met.eq(False).any(axis=1), uncertain | ~met.eq(True).any(axis=1)],
                              ["Failing", "Indeterminate"], "Good")
    st.subheader("Chemical status per substance, site and year (µg/L)")
    st.dataframe(out.style.format(precision=4).map(
        lambda x: "background-color: #fde2e1" if x in ("Failing", False) else "", subset=["Status"] +
        [c for c in out.columns if c.endswith("met")]), hide_index=True)
    download_df(out, "eqs_compliance")
    st.caption("Annual mean with results below the LOQ counted as LOQ/2; a mean below the LOQ is flagged (Directive "
               "2009/90/EC Art. 5). A non-detect above the MAC bound leaves compliance indeterminate unless a detection already exceeds it. 'LOQ ≤ 30 % of EQS' is the "
               "minimum method performance (Art. 4). Lead and nickel AA-EQS refer to the bioavailable concentration — "
               "use a biotic ligand model tool for those before concluding non-compliance.")
    summ = out.groupby("Site")["Status"].apply(lambda s: "Failing" if (s == "Failing").any() else ("Indeterminate" if (s == "Indeterminate").any() else "Good"))
    st.write("**Overall per site:** " + ", ".join(f"{k}: {v}" for k, v in summ.items()))
    plot = out.dropna(subset=["AA ratio"]).copy() if "AA ratio" in out else pd.DataFrame()
    if len(plot):
        plot["Year"] = plot["Year"].astype(str)
        fig = px.bar(plot, x="Substance", y="AA ratio", color="Site", barmode="group", facet_col="Year" if by_year else None,
                     log_y=True, title="Annual mean / AA-EQS")
        fig.add_hline(y=1, line_dash="dash", line_color="#d1495b", annotation_text="EQS")
        fig.update_layout(height=480)
        show_fig(fig)


# ---------------------------------------------------------------- algae / cyanobacteria growth (OECD 201)

def growth_page(df):
    st.caption("Use ErC10/ErC50 for growth rate and EyC10/EyC50 for yield. Match start and end times.")
    with st.expander("When to use calibration and what to record"):
        st.write("Calibrate OD or fluorescence against cell counts before using a surrogate signal. "
                 "For direct counts, go to Growth. Record species, strain, units, exposure duration and matrix interference.")
    tab1, tab2 = st.tabs(["1 · Cell calibration", "2 · Growth, inhibition & validity"])
    with tab1:
        growth_calibration(df)
    with tab2:
        growth_endpoints(df)


def growth_calibration(df):
    kind = st.radio("Calibration", ["Cells vs signal (Mandel linearity test)",
                                    "Full calibration panel (blank subtraction, internal standard, weighting, levels)"],
                    horizontal=True, key="gc_kind",
                    help="The full panel is the one of the quantitation batch: standards and readings in one table, "
                         "blank (medium) subtraction for all rows or row by row, weighting, origin, standards in or out.")
    if kind.startswith("Full"):
        from jilfema import calibkit as CK
        from jilfema.modules import calib_panel
        out = calib_panel.panel("gcp", df, amount="Cells per mL", signal="Signal (OD / fluorescence)",
                                intro="Standards = counted cell densities (Known) with their reading; Blank = medium "
                                      "only. For OD and fluorescence, subtract the blank from the signal of every "
                                      "reading. The calculated cells can be added to the data or used for step 2.",
                                levels=[5e4, 1e5, 2e5, 4e5, 8e5, 1.6e6, 3.2e6])
        if out and st.button("💾 Keep this calibration for the growth data", key="gcp_keep", type="primary"):
            if out["settings"]["use_is"]:
                st.error("A curve on the ratio to an internal standard cannot convert a single reading column; "
                         "use *Reference standard only* for the growth data.")
            else:
                f = out["fit"]
                st.session_state["growth_cal"] = {
                    "cal": CK.Converter(f), "label": "signal", "model": f["Model"], "loq": f.get("LOQ", np.nan),
                    "summary": f"{f['Model']} ({f['Weighting']}), {f['Equation']}, R² {_fmt(f.get('R²'), 4)}, blank "
                               f"{f['Blank']}, range {f['Min std']:.3g}–{f['Max std']:.3g} cells/mL"}
        if st.session_state.get("growth_cal"):
            st.success(f"Calibration in use: {st.session_state['growth_cal']['summary']}. Open *2 · Growth*.")
        return
    src = st.radio("Calibration data", ["Data table (sidebar)", "Enter or paste here"], horizontal=True, key="gc_src")
    if src.startswith("Data"):
        if df is None or df.empty or len(numeric_cols(df)) < 2:
            st.info("Load a table with counted cell densities and the measured signal (example: *Cyanobacteria cell "
                    "calibration*), or enter the points here.")
            return
        num = numeric_cols(df)
        c1, c2 = st.columns(2)
        with c1:
            xc = _pick("Counted cells (cells/mL)", num, ("cell", "count", "density"), "gc_x")
        with c2:
            yc = _pick("Measured signal", [c for c in num if c != xc], ("od", "abs", "fluor", "rfu", "signal"), "gc_y")
        cells, sig, label = df[xc].astype(float), df[yc].astype(float), yc
    else:
        start = pd.DataFrame({"Cells per mL": [5e4, 1e5, 2e5, 4e5, 8e5, 1.6e6, 3.2e6], "Signal": [None] * 7})
        ed = st.data_editor(start, num_rows="dynamic", hide_index=True, key="gc_editor")
        label = st.text_input("Signal name", "Fluorescence (RFU)", key="gc_label")
        cells, sig = pd.to_numeric(ed["Cells per mL"], errors="coerce"), pd.to_numeric(ed["Signal"], errors="coerce")
        if sig.notna().sum() < 3:
            st.info("Enter at least 3 points (cell density and signal).")
            return
    c1, c2 = st.columns(2)
    model = c1.selectbox("Calibration model", gr.MODELS, key="gc_model",
                         help="Start with Linear; switch to Quadratic if the Mandel test shows curvature (common for "
                              "OD at high densities), or restrict the range.")
    try:
        cal = gr.BiomassCalibration(cells, sig, model)
    except ValueError as err:
        st.error(str(err))
        return
    F, p = gr.mandel_test(cells, sig)
    lod, loq = cal.lod_loq()
    k = st.columns(4)
    k[0].metric("R²", f"{cal.r2:.5f}")
    k[1].metric("Residual SD (signal)", _fmt(cal.s_yx, 3))
    k[2].metric("LOD (cells/mL)", _fmt(lod, 3), help="3.3 × residual SD / slope (ICH Q2)")
    k[3].metric("LOQ (cells/mL)", _fmt(loq, 3), help="10 × residual SD / slope")
    lin_ok = not (np.isfinite(p) and p < 0.05)
    (st.success if lin_ok else st.warning)(
        f"Mandel test: quadratic vs linear p = {_fmt(p, 3)} — "
        + ("no significant curvature; a straight line is adequate." if lin_ok else
           "significant curvature: use the quadratic model or a narrower range (e.g. OD saturates at high densities)."))
    xs = np.linspace(cal.x.min(), cal.x.max(), 200)
    fig = go.Figure()
    fig.add_scatter(x=cal.x, y=cal.y, mode="markers", name="Standards", marker=dict(size=9, color="#1f6f8b"))
    fig.add_scatter(x=xs, y=cal.signal(xs), mode="lines", name=model, line=dict(color="#d1495b"))
    fig.update_layout(title=f"Biomass calibration: {label} vs cell density", xaxis_title="Cells per mL",
                      yaxis_title=label, height=420)
    show_fig(fig)
    res = pd.DataFrame({"Cells per mL": cal.x, "Signal": cal.y, "Back-calculated cells": cal.to_cells(cal.y)})
    res["Recovery (%)"] = 100 * res["Back-calculated cells"] / res["Cells per mL"]
    with st.expander("Standards: back-calculation and residuals"):
        st.dataframe(res.style.format({"Cells per mL": "{:.3g}", "Signal": "{:.4g}", "Back-calculated cells": "{:.3g}",
                                       "Recovery (%)": "{:.1f}"}), hide_index=True)
        download_df(res, "biomass_calibration")
        st.caption("Back-calculated densities should recover 80–120 % (85–115 % in the middle of the range).")
    stored = st.session_state.get("growth_cal")
    if st.button("💾 Keep this calibration for the growth data", key="gc_keep", type="primary"):
        st.session_state["growth_cal"] = {"cal": cal, "label": label, "model": model, "loq": loq,
                                          "summary": f"{model}, {label}: R² {cal.r2:.4f}, LOQ {_fmt(loq, 3)} cells/mL, "
                                                     f"range {cal.x.min():.3g}–{cal.x.max():.3g} cells/mL"}
        stored = st.session_state["growth_cal"]
    if stored:
        st.success(f"Calibration in use: {stored['summary']}. Load the growth data and open *2 · Growth*.")


def growth_endpoints(df):
    if df is None or df.empty:
        st.info("Load the time-course data (one row per measurement: concentration, replicate, time, biomass), e.g. "
                "the example *Cyanobacteria growth test (OECD 201)*.")
        return
    num = numeric_cols(df)
    cols = list(df.columns)
    c1, c2, c3, c4 = st.columns(4)
    with c1:
        conc = _pick("Concentration", num, ("conc", "dose"), "gg_conc")
    with c2:
        rep = _pick("Replicate", cols, ("rep", "flask", "well"), "gg_rep")
    with c3:
        time = _pick("Time", num, ("time", "day", "hour", "_d", "_h"), "gg_time")
    with c4:
        bio = _pick("Biomass reading", [c for c in num if c not in (conc, time)],
                    ("fluor", "rfu", "od", "abs", "cell", "biomass"), "gg_bio")
    stored = st.session_state.get("growth_cal")
    c1, c2, c3 = st.columns(3)
    conv = c1.radio("Biomass reading is", ["a surrogate — convert with the calibration", "already cells/mL (or other "
                                           "biomass unit)"], key=f"gg_conv_{stored is not None}",
                    index=0 if stored else 1)
    if stored is None and conv is None:
        return
    tunit = c2.selectbox("Time unit", ["days", "hours"], key="gg_tunit")
    species = c3.radio("Species", ["Raphidocelis / Desmodesmus (CV ≤ 7 %)", "Other species, e.g. cyanobacteria "
                                   "(CV ≤ 10 %)"], key="gg_species", index=1)
    d = df.copy()
    if conv.startswith("a surrogate"):
        if not stored:
            st.warning("No calibration stored yet — fit one under *1 · Cell calibration* first.")
            return
        cal = stored["cal"]
        st.info(f"Calibration in use: {stored['summary']}")
        d["Cells per mL"] = cal.to_cells(d[bio].astype(float))
        below = d["Cells per mL"] < stored["loq"] if np.isfinite(stored["loq"]) else pd.Series(False, index=d.index)
        out_of_range = ~cal.in_range(d["Cells per mL"].to_numpy())
        biomass = "Cells per mL"
        st.caption(f"Converted with the stored {stored['model'].lower()} calibration of {stored['label']}. "
                   f"{int(out_of_range.sum())} reading(s) outside the calibrated range, {int(below.sum())} below the LOQ.")
        t0 = d[time] == d[time].min()
        if below[t0].any():
            inoc = st.number_input("Day-0 readings are below the LOQ: use the nominal inoculum density (cells/mL)",
                                   0.0, 1e9, 5e4, key="gg_inoc",
                                   help="OECD 201 allows the nominal initial density when it cannot be measured "
                                        "precisely. Set 0 to keep the measured values.")
            if inoc > 0:
                d.loc[t0, biomass] = inoc
    else:
        biomass = bio
    if not (pd.to_numeric(d[conc], errors="coerce") == 0).any():
        st.error("Include a zero-concentration control (0) before calculating growth inhibition and control validity. "
                 "The lowest exposed concentration cannot stand in for an untreated control.")
        return
    try:
        table, sections = gr.growth_table(d, conc, rep, time, biomass)
    except ValueError as exc:
        st.error(str(exc))
        return
    if table.attrs.get("excluded"):
        st.warning("Excluded replicates are listed below. Check the original readings before interpretation.")
        excluded = pd.DataFrame(table.attrs["excluded"])
        st.dataframe(excluded, hide_index=True)
        download_df(excluded, "excluded_growth_replicates")
    if table.empty:
        st.warning("No replicate with at least two positive biomass values.")
        return
    matched = gr.comparable_times(table)
    if not matched:
        st.warning("Exposure times differ. Yield and AUC inhibition are withheld. Align the time courses before fitting a dose response.")
    elif table["Schedule"].nunique() > 1:
        st.warning("Sampling schedules differ. AUC inhibition is withheld.")
    per = "day" if tunit == "days" else "hour"
    try:
        inh = gr.inhibition(table)
    except ValueError as exc:
        st.error(str(exc))
        return
    st.subheader("Validity of the test (control cultures)")
    vrows = gr.validity(table, species.startswith("Raphidocelis"), 24.0 if tunit == "days" else 1.0)
    vt = pd.DataFrame(vrows, columns=["Criterion", "Observed", "Required", "Met"])
    all_ok = bool(vt["Met"].all())
    (st.success if all_ok else st.error)("The calculated control-growth checks pass." if all_ok else
                                         "One or more calculated control-growth checks fail. Review the controls before interpreting endpoints.")
    st.caption("These checks assess the supplied growth data, not full OECD 201 compliance. Review the full protocol, "
               "including species/strain, exposure duration, replication, pH, temperature, light, test concentrations "
               "and surrogate-biomass interference. For wastewater include appropriate matrix and colour controls.")
    st.dataframe(vt, hide_index=True)
    st.subheader("Growth curves")
    fig = go.Figure()
    retained = pd.MultiIndex.from_frame(table[["Concentration", "Replicate"]])
    d = d.loc[pd.MultiIndex.from_frame(d[[conc, rep]]).isin(retained)]
    concs = sorted(d[conc].unique())
    for i, c in enumerate(concs):
        g = d[d[conc] == c].groupby(time)[biomass].agg(["mean", "std"]).reset_index()
        fig.add_scatter(x=g[time], y=g["mean"], mode="lines+markers", name=f"{c:g}",
                        error_y=dict(type="data", array=g["std"].fillna(0), visible=True),
                        line=dict(color=COLORS[i % len(COLORS)]))
    fig.update_yaxes(type="log", title=f"Biomass ({biomass}, log scale)")
    fig.update_layout(title="Growth curves by concentration (mean ± SD)", xaxis_title=f"Time ({tunit})",
                      legend_title="Concentration", height=440)
    show_fig(fig)
    st.caption("Exponential growth gives straight lines on the log scale; curvature in the controls points to "
               "lag or nutrient limitation.")
    st.subheader("Endpoints")
    st.dataframe(inh.style.format(precision=3), hide_index=True)
    download_df(inh, "growth_inhibition")
    with st.expander("Per replicate and section-by-section growth rates"):
        st.dataframe(table.style.format(precision=4), hide_index=True)
        download_df(table, "growth_per_replicate")
        if len(sections):
            fig = px.box(sections, x="Section", y="Rate", color=sections["Concentration"].astype(str),
                         title=f"Section-by-section growth rates (per {per})", labels={"color": "Concentration"})
            show_fig(fig)
    st.caption(f"Growth rate µ = (ln X_end − ln X_start)/duration, per {per} (ErCx endpoint). Yield = X_end − X_start "
               "(EyCx). Inhibition is relative to the mean of the controls.")
    if st.button("Use growth rates and yields for Dose-response (ErC10/ErC50, EyC10/EyC50)", key="gg_to_dr", disabled=not matched):
        out = table[["Concentration", "Replicate", "Growth rate µ", "Yield", "AUC"]].rename(
            columns={"Growth rate µ": "Growth_rate_per_" + per})
        if table["Schedule"].nunique() > 1:
            out = out.drop(columns="AUC")
        st.session_state["df"] = out
        st.session_state["data_name"] = "Growth rates and yields (OECD 201)"
        st.session_state["data_version"] = st.session_state.get("data_version", 0) + 1
        st.success("Loaded as the current data set: choose *📉 Dose-response* (response column: the growth rate, "
                   "3 parameters) for ErC10/ErC50.")


def render(df):
    st.header("Ecotoxicology")
    fn = function_picker("Function", FUNCTIONS, "et_function", GUIDE)
    from jilfema.reference_sites import panel as reference_panel
    reference_panel('ecotox','ecotox_reference_sites')
    if fn == FUNCTIONS[0]:
        from jilfema.modules.ecotox_workbook_page import render as workbook_page
        workbook_page(df, dose_response_page)
        return
    if fn == "🌐 Phenotype & observed effects":
        from jilfema.modules.biology_online import phenotype_page
        phenotype_page()
        return
    if fn == "🌐 Find compounds online":
        from jilfema.modules.compound_finder import render
        render()
        return
    if fn == "🛡️ PNEC from assessment factors":
        pnec_page(df)
        return
    if fn == "🦠 Algae & cyanobacteria growth (OECD 201)":
        growth_page(df)
        return
    if fn == "📏 Calibration (signal → amount)":
        from jilfema.modules import calib_panel
        calib_panel.panel("etcal", df, amount="Amount", signal="Signal",
                          intro="Any measurement read against standards: cell densities, chlorophyll a, toxin "
                                "concentrations (ELISA), exposure concentrations … The calculated column is added to "
                                "the data for the dose-response, NOEC or growth functions.")
        return
    if fn == FUNCTIONS[10]:
        from jilfema.modules import ecopredict_page
        ecopredict_page.page(df)
        return
    if fn == "⏳ Survival over time (LT50, GUTS)":
        from jilfema.modules import survival_page
        survival_page.page(df)
        return
    if fn == "🧫 96-well plate test (randomised layout)":
        from jilfema.modules import plate_page
        plate_page.page(df)
        return
    if df is None or df.empty:
        st.info("Load a data file in the sidebar or choose an ecotox example: *Algal growth inhibition (OECD 201)*, "
                "*Daphnia immobilisation (OECD 202)*, *Species sensitivity data (SSD)* or *Surface water monitoring "
                "(priority substances)*.")
        return
    st.divider()
    {"📉 Dose-response (EC10, EC50)": dose_response_page, "🧪 NOEC / LOEC": noec_page,
     "🐟 Species sensitivity (SSD, HC5)": ssd_page,
     "⚠️ Risk quotients & mixtures": rq_page, "🇪🇺 EQS compliance (WFD)": eqs_page}[fn](df)
