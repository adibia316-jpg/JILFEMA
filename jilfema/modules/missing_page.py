"""Data page → 🧩 Missing and below-LOQ values: overview, statistics for values below the limit (ROS, Kaplan-Meier),
conversion of below-limit columns into numbers, and filling in empty cells."""

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from jilfema import missing as M
from jilfema.common import download_df, numeric_cols, show_fig


def _set_df(df, note):
    st.session_state["df"] = df
    st.session_state["data_version"] = st.session_state.get("data_version", 0) + 1
    st.session_state["missing_msg"] = note


def tool(df):
    ov, complete = M.overview(df)
    n_empty = int(ov["Empty"].sum())
    n_below = int(ov["Below limit (<LOQ, n.d.)"].sum())
    msg = st.session_state.pop("missing_msg", None)
    if not n_empty and not n_below and not msg:
        return  # complete data: nothing changes
    label = f"🧩 Missing and below-LOQ values ({n_empty} empty cells, {n_below} below the limit)"
    with st.expander(label, expanded=bool(msg)):
        if msg:
            st.success(msg)
        rep = st.session_state.get("load_report")
        if rep:
            st.caption("When the file was loaded, these entries were recognised as *no measurement* and left empty: "
                       + ", ".join(f"{c} ({n})" for c, n in rep.items()) + ". Entries such as `<0.5` or `n.d.` "
                       "are kept as *below the limit*.")
        t1, t2, t3, t4, t5 = st.tabs(["Overview", "Below the limit (ROS, Kaplan-Meier)", "Convert <LOQ to numbers",
                                      "Fill in empty cells", "Multiple imputation (MICE)"])
        with t1:
            overview_tab(df, ov, complete)
        with t2:
            censored_tab(df)
        with t3:
            convert_tab(df)
        with t4:
            fill_tab(df)
        with t5:
            mice_tab(df)


def overview_tab(df, ov, complete):
    st.write(f"**{complete} of {len(df)} rows are complete** (no empty cell). Each analysis leaves out only the rows "
             "that are empty in the columns it uses, and says how many.")
    st.dataframe(ov.style.format({"% empty": "{:.1f}"}).background_gradient(subset=["% empty"], cmap="Reds",
                                                                             vmin=0, vmax=50), hide_index=True)
    download_df(ov, "missing_values_overview")
    if ov["Empty"].sum() or ov["Below limit (<LOQ, n.d.)"].sum():
        cens = M.censored_columns(df)
        z = np.zeros(df.shape)
        for j, c in enumerate(df.columns):
            z[:, j] = df[c].isna().to_numpy().astype(float)
            if c in cens:
                z[:, j] = np.maximum(z[:, j], 0.5 * M.censored_flags(df[c])[1])
        fig = go.Figure(go.Heatmap(z=z, x=[str(c) for c in df.columns], y=list(range(1, len(df) + 1)),
                                   colorscale=[[0, "#e8f4f8"], [0.5, "#e9c46a"], [1, "#d1495b"]], zmin=0, zmax=1,
                                   showscale=False, hovertemplate="row %{y}, %{x}<extra></extra>"))
        fig.update_layout(title="Where the gaps are: red = empty, yellow = below the limit", height=max(300, min(
            900, 12 * len(df))), yaxis=dict(autorange="reversed", title="Row"), xaxis=dict(side="top"))
        show_fig(fig, key="miss_map")
        rows = df.isna().sum(axis=1)
        if rows.max() > 0:
            st.caption("Rows with the most empty cells: " + ", ".join(
                f"row {i + 1} ({n})" for i, n in rows.sort_values(ascending=False).head(5).items() if n))
    st.caption("If many values are missing, and especially if they are missing for a reason (e.g. failed "
               "high-concentration samples), leaving them out can bias results: report how many were missing.")


def censored_tab(df):
    cens = M.censored_columns(df)
    if not cens:
        st.info("No column with values below the limit (`<0.5`, `n.d.`, `<LOQ`) in this data set.")
        return
    st.caption("Statistics for data with values below the detection/quantification limit, without substituting "
               "arbitrary numbers: **ROS** (robust regression on order statistics; handles several limits) and "
               "**Kaplan-Meier** (Helsel 2012). Substitution by LOQ/2 is shown for comparison only. `n.d.` without a "
               "number cannot be used (its limit is unknown): write it as `<0.05` with the limit.")
    from jilfema.modules.validation_tools import censored_panel
    censored_panel(df)
    cols = st.multiselect("Columns", list(cens), default=list(cens), key="cens_cols")
    if not cols:
        return
    tab = M.summary_table(df, cols)
    st.dataframe(tab.style.format({c: "{:.4g}" for c in tab.columns if c not in ("Column", "n", "Below limit",
                                                                                 "Note")}, na_rep="—"),
                 hide_index=True)
    download_df(tab, "below_limit_statistics")
    st.caption("ROS: log-normal regression on the detected values, used to estimate the values below the limit; "
               "reliable up to about 80 % below the limit with ≥ 3 detected values. KM mean: an upper estimate "
               "when the lowest values are below the limit. Above 80 % below the limit, report the % above the "
               "limit (and the maximum) instead of a mean.")
    c = st.selectbox("Probability plot of", cols, key="cens_plot")
    v, cflag = M.censored_flags(df[c])
    ok = np.isfinite(v)
    try:
        r = M.ros(v[ok], cflag[ok])
    except ValueError as e:
        st.info(str(e))
        return
    from scipy import stats
    pp = M._plotting_positions(v[ok], cflag[ok])
    q = stats.norm.ppf(pp)
    fig = go.Figure()
    det = ~cflag[ok]
    fig.add_scatter(x=q[det], y=v[ok][det], mode="markers", name="detected", marker=dict(color="#1f6f8b", size=8))
    fig.add_scatter(x=q[~det], y=r["values"][~det], mode="markers", name="estimated by ROS (below the limit)",
                    marker=dict(color="#e9c46a", size=8, symbol="circle-open", line=dict(width=2)))
    qs = np.linspace(q.min(), q.max(), 50)
    fig.add_scatter(x=qs, y=np.exp(r["intercept"] + r["slope"] * qs), mode="lines", name="log-normal fit",
                    line=dict(color="#d1495b"))
    fig.update_layout(title=f"ROS probability plot — {c}", xaxis_title="Normal quantile", yaxis_title=c,
                      yaxis_type="log", legend=dict(orientation="h", y=-0.2))
    show_fig(fig, key="cens_ros_fig")


def convert_tab(df):
    cens = M.censored_columns(df)
    if not cens:
        st.info("No column with values below the limit to convert.")
        return
    st.caption("The water-quality and ecotoxicology modules read `<0.5` themselves. The other modules need numbers: "
               "this adds **new columns** (the original stays unchanged), named after the method, e.g. "
               "`Diuron [ROS]`. ROS values are the most defensible; LOQ/2 is common but biased when many values are "
               "below the limit.")
    c1, c2 = st.columns([2, 1])
    cols = c1.multiselect("Columns to convert", list(cens), default=list(cens), key="conv_cols")
    method = c2.selectbox("Method", M.CONVERSIONS, index=4, key="conv_method")
    if st.button("Add the converted columns", key="conv_go", disabled=not cols):
        out, notes = df.copy(), []
        tag = {"LOQ/2": "LOQ/2", "LOQ": "LOQ", "0": "0", "Empty (missing)": "empty", "ROS values": "ROS"}[method]
        for c in cols:
            try:
                out[f"{c} [{tag}]"] = M.convert(df[c], method)
            except ValueError as e:
                notes.append(f"{c}: {e}")
        _set_df(out, f"Added {len(cols) - len(notes)} column(s) with '{method}'." +
                (" Not converted: " + "; ".join(notes) if notes else ""))
        st.rerun()


def fill_tab(df):
    num = numeric_cols(df)
    gaps = [c for c in num if df[c].isna().any()]
    if not gaps:
        st.info("No empty cells in the numeric columns.")
        return
    st.caption("Fills empty cells in numeric columns, mainly for PCA/PLS (which cannot use incomplete rows). "
               "**Iterative PCA** uses the relations between the columns and is the most accurate when the columns "
               "are correlated; nearest neighbours uses similar samples; the median ignores the other columns. "
               "Filled values are estimates: never use them as measurements, and say in a report that they were "
               "filled. New columns are added (`… [filled]`) plus a column marking the filled rows.")
    c1, c2, c3 = st.columns([2, 1.3, 1])
    cols = c1.multiselect("Columns used and filled", num, default=num, key="fill_cols")
    method = c2.selectbox("Method", M.IMPUTE_METHODS, index=2, key="fill_method")
    ncp = c3.number_input("PCA components", 1, 10, 2, key="fill_ncp", disabled=not method.startswith("Iterative"))
    if st.button("Add the filled columns", key="fill_go", disabled=len(cols) < 1):
        try:
            filled, mask = M.impute(df[cols], method, int(ncp))
        except ValueError as e:
            st.error(str(e))
            return
        out = df.copy()
        for j, c in enumerate(cols):
            if mask[:, j].any():
                out[f"{c} [filled]"] = filled[c]
        out["Filled cells in row"] = mask.sum(axis=1)
        _set_df(out, f"Filled {int(mask.sum())} empty cell(s) with '{method}' in new columns.")
        st.rerun()


def mice_tab(df):
    from jilfema import mi
    S = st.session_state
    num = numeric_cols(df)
    gaps = [c for c in num if df[c].isna().any()]
    if not gaps:
        st.info("No empty cells in the numeric columns.")
        return
    st.caption("As the R package **mice**: the missing-data patterns, a test of whether values are missing "
               "completely at random, and **multiple imputation**. The gaps are filled several times (m) by chained "
               "equations with predictive mean matching (each filled value is a real observed value of a similar "
               "row). The analysis is repeated on every completed copy and the results are pooled with Rubin's "
               "rules, so the uncertainty caused by the gaps is included in the standard errors.")
    cols = st.multiselect("Columns (numeric; include columns related to the ones with gaps)", num,
                          default=num[:15], key="mi_cols")
    if len(cols) < 2 or not any(df[c].isna().any() for c in cols):
        st.info("Choose at least two columns, one of them with empty cells.")
        return
    d = df[cols]
    st.markdown("**1. Missing-data patterns** (1 = observed, 0 = empty; as mice::md.pattern)")
    pat = mi.patterns(d)
    st.dataframe(pat.style.map(lambda v: "background-color:#f4c7c3" if v == 0 else "background-color:#d8ecf3",
                               subset=pd.IndexSlice[pat.index[:-1], list(pat.columns[:-2])]))
    st.markdown("**2. Are the values missing completely at random?** (Little's MCAR test)")
    try:
        lt = mi.little_mcar(d)
        verdict = ("**not MCAR** — the gaps depend on the observed values; analyses of complete rows only may be "
                   "biased, and multiple imputation (which assumes *missing at random*) is preferable"
                   if lt["p-value"] < 0.05 else
                   "consistent with MCAR (this does not prove it); complete-row analyses are unbiased but lose "
                   "power, multiple imputation recovers it")
        st.write(f"χ² = {lt['chi²']:.2f}, df = {lt['df']}, p = {lt['p-value']:.4g} ({lt['patterns']} patterns): "
                 + verdict + ".")
    except Exception as e:  # noqa: BLE001
        st.caption(f"Little's test could not be computed ({e}).")
    st.markdown("**3. Multiple imputation**")
    inc = int(d.isna().any(axis=1).sum())
    c1, c2, c3 = st.columns(3)
    m = c1.number_input("Imputations (m)", 2, 100, max(5, min(50, round(100 * inc / len(d)))), key="mi_m",
                        help="Rule of thumb (White et al. 2011): at least the % of incomplete rows.")
    iters = c2.number_input("Iterations per chain", 5, 50, 10, key="mi_it")
    seed = c3.number_input("Random seed", 1, 99999, 1, key="mi_seed")
    params = (tuple(cols), int(m), int(iters), int(seed), S.get("data_version", 0))
    if st.button("▶️ Run multiple imputation", type="primary", key="mi_go"):
        bar = st.progress(0.0, text="Imputing…")
        try:
            S["mi_result"] = (params, *mi.mice(d, int(m), int(iters), int(seed),
                                               progress=lambda f: bar.progress(f, text="Imputing…")))
        except Exception as e:  # noqa: BLE001
            st.error(f"Could not impute: {e}")
        bar.empty()
    res = S.get("mi_result")
    if not res or res[0] != params:
        return
    _, imps, traces = res
    gcols = [c for c in cols if d[c].isna().any()]
    tab = mi.pool_means(imps, cols)
    tab.insert(1, "Mean of complete values", [d[c].mean() for c in cols])
    st.markdown("**Pooled means** (Rubin's rules) compared with the mean of the observed values")
    st.dataframe(tab[["Column", "Mean of complete values", "Estimate", "CI low", "CI high", "FMI"]]
                 .rename(columns={"Estimate": "Pooled mean (MI)", "FMI": "Fraction of missing information"})
                 .style.format({c: "{:.4g}" for c in tab.columns if c != "Column"}), hide_index=True)
    c = st.selectbox("Diagnostics for", gcols, key="mi_diag")
    tr = traces[c]
    fig = go.Figure()
    for k in range(tr.shape[1]):
        fig.add_scatter(x=np.arange(1, tr.shape[0] + 1), y=tr[:, k], mode="lines", showlegend=False,
                        line=dict(width=1))
    fig.update_layout(title=f"Convergence: mean of the imputed values of {c} in each chain", xaxis_title="Iteration",
                      yaxis_title="Mean of imputed values", height=360)
    show_fig(fig, key="mi_trace")
    st.caption("The chains should mix and show no trend after the first iterations; if they still drift, increase "
               "the iterations.")
    hole = d[c].isna().to_numpy()
    fig = go.Figure()
    fig.add_scatter(x=np.zeros((~hole).sum()), y=d[c][~hole], mode="markers", name="observed",
                    marker=dict(color="#1f6f8b", size=6, opacity=0.6))
    for k, imp in enumerate(imps):
        fig.add_scatter(x=np.full(hole.sum(), k + 1), y=imp[c].to_numpy()[hole], mode="markers", showlegend=k == 0,
                        name="imputed", marker=dict(color="#d1495b", size=6, opacity=0.7))
    fig.update_layout(title=f"Observed (0) and imputed values (1…{len(imps)}) of {c}", xaxis_title="Imputation",
                      yaxis_title=c, height=380)
    show_fig(fig, key="mi_strip")
    st.caption("Imputed values (red) should be plausible: within the range of the observed values (blue). They may "
               "differ in level from the observed values when the gaps are not random — that is the point. "
               "Predictive mean matching only uses observed values, so if the gaps lie mostly beyond the observed "
               "range (e.g. only high values missing), estimates are pulled toward the middle.")
    st.markdown("**4. Regression pooled over the imputations**")
    c1, c2 = st.columns([1, 2])
    y = c1.selectbox("Response (Y)", cols, key="mi_y")
    xs = c2.multiselect("Predictors (X)", [x for x in cols if x != y], default=[x for x in cols if x != y][:1],
                        key="mi_x")
    if xs:
        pooled, r2 = mi.pool_regression(imps, y, xs)
        cc, n_cc = mi.complete_case_regression(df, y, xs)
        st.dataframe(pooled[["Term", "Estimate", "SE", "CI low", "CI high", "p-value", "FMI"]]
                     .style.format({k: "{:.4g}" for k in ["Estimate", "SE", "CI low", "CI high", "p-value", "FMI"]}),
                     hide_index=True)
        st.caption(f"Pooled over {len(imps)} imputations (n = {len(d)}; mean R² {r2:.3f}). For comparison, complete "
                   f"rows only (n = {n_cc}):")
        st.dataframe(cc.style.format({k: "{:.4g}" for k in cc.columns if k != "Term"}), hide_index=True)
    st.markdown("**5. Download**")
    download_df(mi.complete_long(imps), "imputed_datasets_long")
    st.caption("All imputed copies stacked (column .imp = 1…m, as mice::complete(action = 'long')), for analyses "
               "in other software. Report: the number of imputations, the method (chained equations, predictive "
               "mean matching), the variables used, and pooled results — not one single imputed copy.")


def note(df, cols, container=None):
    """Rows complete in `cols`, with a small note when some were left out. Returns the complete rows."""
    d, msg = M.rows_used(df, cols)
    if msg:
        (container or st).caption("ℹ️ " + msg)
    return d
