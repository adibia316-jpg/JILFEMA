import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import statsmodels.api as sm
import streamlit as st
from scipy import stats

from jilfema.common import (
    add_equation,
    download_df,
    equation_controls,
    equation_text,
    fmt_p,
    group_cols,
    need,
    numeric_cols,
    show_fig,
)
from jilfema.modules.missing_page import note
from jilfema.calibration_stats import diagnostics, inverse_interval

WEIGHTS = {
    "None": None,
    "1/x": lambda x, y: 1 / x,
    "1/x²": lambda x, y: 1 / x**2,
    "1/y": lambda x, y: 1 / y,
    "1/y²": lambda x, y: 1 / y**2,
}


def fit(x, y, model, weight, origin):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if (
        x.ndim != 1
        or y.shape != x.shape
        or not np.isfinite(x).all()
        or not np.isfinite(y).all()
        or (x < 0).any()
    ):
        raise ValueError("Use matching finite calibration values and nonnegative concentrations.")
    cols = [x] if model == "Linear" else [x, x**2]
    X = np.column_stack(cols)
    if not origin:
        X = sm.add_constant(X, has_constant="add")
    w = np.ones_like(x) if WEIGHTS[weight] is None else WEIGHTS[weight](x, y)
    if not np.all(np.isfinite(w)) or np.any(w <= 0):
        raise ValueError("Weighting undefined for zero values — remove blanks or choose another weighting.")
    if len(x) <= X.shape[1] or np.linalg.matrix_rank(X) < X.shape[1]:
        raise ValueError(
            "Calibration needs independent concentration levels and more observations than fitted coefficients."
        )
    if np.ptp(y) == 0:
        raise ValueError("A constant response cannot quantify unknown concentrations.")
    result = sm.WLS(y, X, weights=w).fit()
    result.weight_rule = weight
    if model == "Quadratic":
        b = result.params[0] if origin else result.params[1]
        slopes = b + 2 * result.params[-1] * np.array([0.0, x.max()])
        if slopes.min() < 0 < slopes.max():
            raise ValueError(
                "Quadratic is non-monotonic between zero and the highest standard; inverse concentration is ambiguous. Use a narrower/linear model."
            )
    return result, X


def design(xs, model, origin):
    cols = [xs] if model == "Linear" else [xs, xs**2]
    X = np.column_stack(cols)
    return X if origin else sm.add_constant(X, has_constant="add")


def inverse(y0, params, model, origin):
    c = 0.0 if origin else params[0]
    b = params[0] if origin else params[1]
    if model == "Linear":
        return (y0 - c) / b if b != 0 else np.full_like(np.asarray(y0, float), np.nan)
    a2 = params[-1]
    y0 = np.asarray(y0, float)
    if a2 == 0:
        return (y0 - c) / b if b != 0 else np.full_like(y0, np.nan)
    disc = b**2 - 4 * a2 * (c - y0)
    with np.errstate(invalid="ignore", divide="ignore"):
        # Root continuous with the linear model; rationalized to avoid cancellation.
        return 2 * (y0 - c) / (b + np.copysign(np.sqrt(disc), b))


def lack_of_fit(x, y, res, n_params):
    if "y" in getattr(res, "weight_rule", ""):
        return None
    x, y = np.asarray(x, float), np.asarray(y, float)
    weights = np.asarray(res.model.weights, float)
    levels = np.unique(x)
    df_pe, df_lof = len(y) - len(levels), len(levels) - n_params
    if df_lof <= 0 or df_pe <= 0:
        return None
    ss_pe = 0.0
    for level in levels:
        observations, w = y[x == level], weights[x == level]
        ss_pe += np.sum(w * (observations - np.average(observations, weights=w)) ** 2)
    if not np.isfinite(ss_pe) or ss_pe <= 0:
        return None
    ss_lof = max(0.0, res.ssr - ss_pe)
    f = (ss_lof / df_lof) / (ss_pe / df_pe)
    return f, stats.f.sf(f, df_lof, df_pe)


def mandel_test(x, y, weight="None", origin=False):
    """Nested weighted linear/quadratic F test, or an explicit reason to skip."""
    x = np.asarray(x, float)
    if len(np.unique(x)) < 3:
        return None, "at least three distinct concentration levels are required."
    try:
        linear = fit(x, y, "Linear", weight, origin)[0]
        quadratic = fit(x, y, "Quadratic", weight, origin)[0]
    except ValueError as exc:
        return None, str(exc)
    signal_energy = float(np.dot(quadratic.model.wendog, quadratic.model.wendog))
    negligible = 100 * len(x) * np.finfo(float).eps ** 2 * max(np.finfo(float).tiny, signal_energy)
    if quadratic.df_resid <= 0 or quadratic.ssr <= negligible:
        return None, "the quadratic residual variance is zero or numerically negligible."
    statistic = max(0.0, (linear.ssr - quadratic.ssr) / (quadratic.ssr / quadratic.df_resid))
    probability = stats.f.sf(statistic, 1, quadratic.df_resid)
    if not np.isfinite(statistic) or not np.isfinite(probability):
        return None, "a finite test statistic could not be estimated."
    return (float(statistic), float(probability)), ""


def calibration(df):
    num = numeric_cols(df)
    c1, c2 = st.columns(2)
    xcol = c1.selectbox("Concentration (x)", num)
    ycol = c2.selectbox("Response / signal (y)", num, index=min(1, len(num) - 1))
    if xcol == ycol:
        st.warning("Choose two different columns for x and y.")
        return
    c1, c2, c3 = st.columns(3)
    model = c1.radio("Model", ["Linear", "Quadratic"], horizontal=True)
    weight = c2.selectbox("Weighting", list(WEIGHTS))
    origin = c3.checkbox("Force through origin")
    note(df, [xcol, ycol])
    d = df[[xcol, ycol]].dropna()
    x, y = d[xcol].to_numpy(float), d[ycol].to_numpy(float)
    try:
        res, X = fit(x, y, model, weight, origin)
    except ValueError as e:
        st.error(str(e))
        return

    p = res.params
    k = len(p)
    slope = p[0] if origin else p[1]
    weights = np.ones_like(x) if weight == "None" else WEIGHTS[weight](x, y)
    low_slope = slope + (2 * p[-1] * x.min() if model == "Quadratic" else 0)
    diag = diagnostics(x, y, res.fittedvalues, weights, k, low_slope, origin)
    syx, r2, lod, loq = [diag[name] for name in ["Sy/x", "R²", "LOD", "LOQ"]]

    names = ["Slope"] if model == "Linear" else ["Slope (b)", "Quadratic (c)"]
    names = names if origin else ["Intercept"] + names
    params = pd.DataFrame(
        {
            "Estimate": p,
            "Std. error": res.bse,
            "95 % CI low": res.conf_int()[:, 0],
            "95 % CI high": res.conf_int()[:, 1],
            "p-value": res.pvalues,
        },
        index=names,
    )
    m = st.columns(5)
    m[0].metric("Weighted R²" if weight != "None" else "R²", f"{r2:.5f}")
    m[1].metric(
        "Pearson r" if model == "Linear" else "√R²",
        f"{stats.pearsonr(x, y).statistic if model == 'Linear' else np.sqrt(max(r2, 0)):.5f}",
    )
    m[2].metric("Sy/x", f"{syx:.4g}")
    m[3].metric("LOD (residual estimate)", f"{lod:.4g}")
    m[4].metric("LOQ (residual estimate)", f"{loq:.4g}")
    st.caption(
        f"Detection method: residual SD at lowest measured level = {diag['SD at lowest standard']:.4g}; "
        f"local slope = {low_slope:.4g}; LOD = 3.3·SD/slope, LOQ = 10·SD/slope. "
        "Shared with target quantification. Sy/x remains the unweighted residual SD. "
        "These are model-dependent screening estimates, not experimentally validated limits. "
        "Judge calibration using residuals and back-calculated errors, not R² alone."
    )
    with st.expander("Weighting diagnostic · lowest vs highest standard"):
        low = y[x == x.min()]
        high = y[x == x.max()]
        if x.min() == x.max() or min(len(low), len(high)) < 2:
            st.info(
                "At least two replicate responses at each of two distinct endpoint concentrations are needed."
            )
        else:
            low_sd, high_sd = np.std(low, ddof=1), np.std(high, ddof=1)
            probability = (
                stats.levene(low, high, center="median").pvalue if max(low_sd, high_sd) > 0 else np.nan
            )
            st.write(
                f"Lowest-level response SD: {low_sd:.4g}; highest-level response SD: {high_sd:.4g}; "
                f"median-centred Levene p: {fmt_p(probability)}."
            )
            st.caption(
                "This endpoint spread check has low power with few replicates. It does not select a weighting automatically. "
                "Use the full residual pattern, back-calculated errors and experimental method-validation requirements."
            )
    st.dataframe(params.style.format(precision=5))
    download_df(params, "calibration_parameters")

    st.caption(equation_text(p, intercept=not origin))

    lof = lack_of_fit(x, y, res, k)
    if lof is None:
        st.caption("Lack of fit needs replicated levels, residual degrees of freedom, positive pure error and fixed weights independent of response.")
    if lof:
        st.write(
            f"**Lack-of-fit test** (uses replicates): F = {lof[0]:.3f}, p = {fmt_p(lof[1])} — "
            + (
                "no significant lack of fit detected; this does not establish model adequacy."
                if lof[1] >= 0.05
                else "**significant lack of fit**, consider a quadratic model or narrower range."
            )
        )
    if model == "Linear":
        mandel, reason = mandel_test(x, y, weight, origin)
        if mandel is None:
            st.info(f"Mandel's fitting test skipped: {reason}")
        else:
            f_m, p_m = mandel
            st.write(
                f"**Mandel's fitting test** (linear vs quadratic): F = {f_m:.3f}, p = {fmt_p(p_m)} — "
                + (
                    "no significant improvement from a quadratic at α = 0.05."
                    if p_m >= 0.05
                    else "quadratic model fits significantly better."
                )
            )

    xs = np.linspace(min(0, x.min()) if weight == "None" else x.min(), x.max() * 1.05, 200)
    grid = design(xs, model, origin)
    with np.errstate(divide="ignore", invalid="ignore"):
        grid_weights = np.ones_like(xs) if weight == "None" else WEIGHTS[weight](xs, res.predict(grid))
    grid_weights = np.where(np.isfinite(grid_weights) & (grid_weights > 0), grid_weights, np.nan)
    pred = res.get_prediction(grid, weights=grid_weights).summary_frame(alpha=0.05)
    fig = go.Figure()
    fig.add_scatter(
        x=np.r_[xs, xs[::-1]],
        y=np.r_[pred.obs_ci_upper, pred.obs_ci_lower[::-1]],
        fill="toself",
        line=dict(width=0),
        fillcolor="rgba(31,111,139,0.12)",
        name="95 % prediction band",
    )
    fig.add_scatter(
        x=np.r_[xs, xs[::-1]],
        y=np.r_[pred.mean_ci_upper, pred.mean_ci_lower[::-1]],
        fill="toself",
        line=dict(width=0),
        fillcolor="rgba(31,111,139,0.3)",
        name="95 % confidence band",
    )
    fig.add_scatter(x=xs, y=pred["mean"], mode="lines", name="Fit", line=dict(color="#1f6f8b"))
    fig.add_scatter(x=x, y=y, mode="markers", name="Standards", marker=dict(size=8, color="#d1495b"))
    fig.update_layout(title="Calibration curve", xaxis_title=xcol, yaxis_title=ycol)
    places, show_eq, show_r2 = equation_controls("cal")
    add_equation(fig, equation_text(p, intercept=not origin), r2, places, show_eq, show_r2, fit_trace=2)
    show_fig(fig)

    back = inverse(y, p, model, origin)
    tab = pd.DataFrame(
        {
            xcol: x,
            ycol: y,
            "Back-calculated": back,
            "Accuracy %": 100 * back / np.where(x == 0, np.nan, x),
            "Residual": y - res.fittedvalues,
        }
    )
    c1, c2 = st.columns(2)
    with c1:
        fig = px.scatter(tab, x=xcol, y="Residual", title="Residual plot")
        fig.add_hline(y=0, line_dash="dash")
        show_fig(fig)
    with c2:
        fig = px.scatter(tab, x=xcol, y="Accuracy %", title="Back-calculated accuracy")
        for v in (85, 100, 115):
            fig.add_hline(y=v, line_dash="dot" if v != 100 else "dash")
        show_fig(fig)
    with st.expander("Back-calculated standards table"):
        st.dataframe(tab.style.format(precision=4))
        download_df(tab, "calibration_back_calculation")

    st.subheader("Quantify unknown samples")
    st.caption(
        "Enter measured responses (one per line, or several replicates separated by commas on a line)."
    )
    st.caption(
        "Approximate 95% inverse-prediction intervals include calibration-parameter and new-response "
        "variance, conditional on the chosen weighting. They can be unreliable near a quadratic turning "
        "point or outside the fitted range. They are not a full expanded measurement uncertainty."
    )
    text = st.text_area("Responses", value=f"{np.median(y):.4g}")
    rows = []
    for i, line in enumerate(l for l in text.splitlines() if l.strip()):
        try:
            reps = np.array([float(v) for v in line.replace(";", ",").split(",") if v.strip()])
        except ValueError:
            st.error(f"Could not read line: {line}")
            continue
        if not len(reps) or not np.isfinite(reps).all():
            st.error(f"Use finite response values on line {i + 1}.")
            continue
        y0 = reps.mean()
        c0 = inverse(y0, p, model, origin)
        row = {"Sample": i + 1, "Mean response": y0, "Replicates": len(reps), "Concentration": c0}
        with np.errstate(divide="ignore", invalid="ignore"):
            w0 = 1.0 if weight == "None" else float(WEIGHTS[weight](np.asarray(c0), np.asarray(y0)))
        se, lower, upper = inverse_interval(res, c0, len(reps), model, origin, w0)
        row.update(
            {
                "s(x0)": se,
                "95 % CI low": lower,
                "95 % CI high": upper,
                "95 % CI ±": (upper - lower) / 2,
                "Interval method": "Delta inverse prediction; conditional weights",
            }
        )
        row["Flag"] = (
            "< LOD" if c0 < lod else ("< LOQ" if c0 < loq else ("> top standard" if c0 > x.max() else ""))
        )
        row["Interval note"] = (
            "Approximate; conditional weights"
            if np.isfinite(lower)
            else "Unavailable: invalid weight/derivative or turning-point crossing"
        )
        if not np.isfinite(c0):
            row["Flag"] = "Not quantifiable"
        rows.append(row)
    if rows:
        out = pd.DataFrame(rows).set_index("Sample")
        st.dataframe(out.style.format(precision=4))
        download_df(out, "quantified_samples")


def standard_addition(df):
    num = numeric_cols(df)
    c1, c2 = st.columns(2)
    xcol = c1.selectbox("Added concentration", num, key="sa_x")
    ycol = c2.selectbox("Signal", num, index=min(1, len(num) - 1), key="sa_y")
    if xcol == ycol:
        st.warning("Choose two different columns for x and y.")
        return
    dil = st.number_input("Dilution factor applied to sample", value=1.0, min_value=0.0)
    note(df, [xcol, ycol])
    d = df[[xcol, ycol]].dropna()
    x, y = d[xcol].to_numpy(float), d[ycol].to_numpy(float)
    if len(x) < 3 or not np.isfinite(d.to_numpy(float)).all() or np.unique(x).size < 2 or dil <= 0:
        st.warning(
            "Standard addition needs three finite observations, distinct added concentrations, and a positive dilution factor."
        )
        return
    b, a, r, _, _ = stats.linregress(x, y)
    if b <= 0:
        st.warning("Standard addition requires a positive signal slope to estimate concentration.")
        return
    n = len(x)
    syx = np.sqrt(np.sum((y - (a + b * x)) ** 2) / (n - 2))
    c = a / b
    s_c = syx / b * np.sqrt(1 / n + y.mean() ** 2 / (b**2 * np.sum((x - x.mean()) ** 2)))
    ci = stats.t.ppf(0.975, n - 2) * s_c
    st.metric("Sample concentration", f"{c * dil:.4g} ± {ci * dil:.3g} (95 % CI)")
    st.caption(f"Slope = {b:.5g}, intercept = {a:.5g}, R² = {r**2:.5f}")
    xs = np.linspace(-c * 1.15, x.max() * 1.05, 100)
    fig = go.Figure()
    fig.add_scatter(x=x, y=y, mode="markers", name="Spiked samples", marker=dict(size=9))
    fig.add_scatter(x=xs, y=a + b * xs, mode="lines", name="Fit")
    fig.add_scatter(
        x=[-c], y=[0], mode="markers", marker=dict(symbol="x", size=12, color="red"), name="x-intercept"
    )
    fig.add_hline(y=0, line_color="gray")
    fig.update_layout(title="Standard addition", xaxis_title=xcol, yaxis_title=ycol)
    places, show_eq, show_r2 = equation_controls("sa")
    add_equation(fig, equation_text([a, b]), r**2, places, show_eq, show_r2, fit_trace=1)
    show_fig(fig)


def recovery_precision(df):
    num = numeric_cols(df)
    if not need(df, 1):
        return
    st.caption(
        "Accuracy (recovery) and precision per spiking level. "
        "Optionally add a day/analyst/run column to separate repeatability from intermediate precision."
    )
    c1, c2, c3 = st.columns(3)
    meas = c1.selectbox("Measured value", num, key="rp_m")
    nominal = c2.selectbox("Nominal / spiked value (or level)", ["(none)"] + df.columns.tolist(), key="rp_n")
    run = c3.selectbox("Run / day column (optional)", ["(none)"] + group_cols(df), key="rp_r")
    if nominal == "(none)":
        d = df.assign(_level="all")
        level = "_level"
    else:
        d, level = df, nominal
    rows = []
    for lv, g in d.groupby(level):
        if run != "(none)":
            g = g.dropna(subset=[run, meas])
        v = g[meas].dropna()
        row = {
            "Level": lv,
            "n": len(v),
            "Mean": v.mean(),
            "SD": v.std(ddof=1),
            "RSD % (repeatability)": 100 * v.std(ddof=1) / v.mean() if v.mean() > 0 else np.nan,
        }
        if nominal != "(none)" and pd.api.types.is_numeric_dtype(df[nominal]) and lv:
            row["Recovery %"] = 100 * v.mean() / lv
            row["Bias %"] = row["Recovery %"] - 100
        if run != "(none)" and g[run].nunique() > 1:
            groups = [r[meas].dropna().values for _, r in g.groupby(run)]
            k = len(groups)
            if len(v) <= k or not v.mean() > 0:
                row["RSD % (repeatability)"] = np.nan
                row["Precision note"] = "Needs within-run replication and a positive mean."
                rows.append(row)
                continue
            sizes = np.asarray([len(gr) for gr in groups], float)
            n_per = (len(v) - np.sum(sizes**2) / len(v)) / (k - 1)
            ms_w = sum(((gr - gr.mean()) ** 2).sum() for gr in groups) / (len(v) - k)
            ms_b = sum(len(gr) * (gr.mean() - v.mean()) ** 2 for gr in groups) / (k - 1)
            s_r2 = ms_w
            s_b2 = max(0.0, (ms_b - ms_w) / n_per)
            row["RSD % (repeatability)"] = 100 * np.sqrt(s_r2) / v.mean()
            row["RSD % (intermediate)"] = 100 * np.sqrt(s_r2 + s_b2) / v.mean()
        rows.append(row)
    out = pd.DataFrame(rows).set_index("Level")
    st.dataframe(out.style.format(precision=3))
    download_df(out, "recovery_precision")
    if nominal != "(none)":
        show_fig(px.box(d, x=level, y=meas, points="all", title="Results by level"))


def render(df):
    st.header("Calibration & method validation")
    from jilfema.modules.method_validation_page import render as validation_worksheet

    validation_worksheet()
    tab1, tab7, tab2, tab3, tab4, tab5, tab6 = st.tabs(
        [
            "Calibration curve / LOD / LOQ",
            "🧪 Standards → samples",
            "Standard addition",
            "Recovery & precision",
            "🎯 Measurement uncertainty",
            "🏅 Proficiency tests & interlaboratory",
            "⚖️ Method comparison",
        ]
    )
    with tab7:
        from jilfema.modules import calib_panel

        calib_panel.panel(
            "calsp",
            df,
            intro="Standards, blanks, QCs and samples in one table: choose reference "
            "standard only or the ratio to an internal standard, which standards to use and whether the "
            "blank is subtracted (all rows or row by row); the calculated amounts are added to the data.",
        )
    with tab4:
        uncertainty_tab(df)
    with tab5:
        pt_tab(df)
    with tab6:
        method_comparison_tab(df)
    if df is None or getattr(df, "empty", True):
        with tab1:
            need(df, 1)
        return
    with tab1:
        if len(numeric_cols(df)) >= 2:
            calibration(df)
        else:
            st.warning("Needs a concentration and a response column.")
    with tab2:
        if len(numeric_cols(df)) >= 2:
            standard_addition(df)
        else:
            st.warning("Needs an added-concentration and a signal column.")
    with tab3:
        recovery_precision(df)


# ---------------------------------------------------------------- measurement uncertainty
EXAMPLE_BUDGET = pd.DataFrame(
    [
        ["m", 100.28, 0.05, "Standard uncertainty u", 2.0, None],
        ["P", 0.9999, 0.000058, "Standard uncertainty u", 2.0, None],
        ["V", 100.0, 0.07, "Standard uncertainty u", 2.0, None],
    ],
    columns=["Name", "Value", "Uncertainty", "Type", "k", "DoF"],
)


def uncertainty_tab(df):
    from jilfema import uncertainty as U

    how = st.radio(
        "Approach",
        [
            "Top-down from QC and bias data (Nordtest TR 537)",
            "Bottom-up budget from a formula (GUM / Eurachem)",
        ],
        key="mu_how",
    )
    if how.startswith("Top"):
        nordtest_section(df, U)
    else:
        budget_section(U)


def nordtest_section(df, U):
    st.caption(
        "The usual approach for routine methods: **u(Rw)**, the within-laboratory reproducibility from a "
        "control sample measured over months (different days, analysts, calibrations), combined with "
        "**u(bias)** from certified reference materials, spike recoveries or proficiency tests. "
        "U = k × √(u(Rw)² + u(bias)²), k = 2 (≈ 95 %). All values in % (relative)."
    )
    st.markdown("**1. Within-laboratory reproducibility u(Rw)**")
    num = numeric_cols(df) if df is not None and not getattr(df, "empty", True) else []
    c1, c2 = st.columns(2)
    src = (
        c1.radio("From", ["A column of control-sample results", "A value I know"], key="mu_rw_src")
        if num
        else "A value I know"
    )
    if src.startswith("A column"):
        import re

        pref = [
            i
            for i, c in enumerate(num)
            if re.search(r"qc|control|result|conc|value|measured", str(c), re.I)
            and not re.search(r"run|day|date|id\b|index|batch|no\b", str(c), re.I)
        ]
        col = c2.selectbox(
            "Control-sample results", num, index=pref[0] if pref else len(num) - 1, key="mu_rw_col"
        )
        urw, n = U.u_rw(df[col])
        st.write(
            f"RSD of {n} results = **{urw:.2f} %**"
            + (" — few results; use ≥ 20 over at least several months." if n < 20 else "")
        )
    else:
        urw = c2.number_input("u(Rw) (%)", 0.0, 100.0, 3.0, key="mu_rw_val")
    st.markdown("**2. Bias u(bias)** — one row per reference material, spike level or proficiency test")
    bias_df = st.data_editor(
        pd.DataFrame(
            {
                "Reference": ["CRM 1", "PT 2024-1", "PT 2024-2"],
                "Measured": [10.4, 52.0, 7.6],
                "Reference value": [10.0, 50.0, 8.0],
                "u(reference) %": [1.5, 2.5, 2.5],
            }
        ),
        num_rows="dynamic",
        key="mu_bias_table",
        hide_index=True,
    )
    b = bias_df.dropna()
    if len(b):
        bias = 100 * (b["Measured"] - b["Reference value"]) / b["Reference value"]
        ub, rms = U.u_bias(bias, float(b["u(reference) %"].mean()))
        st.write(
            f"Biases: {', '.join(f'{v:+.1f} %' for v in bias)} · RMS bias = {rms:.2f} % · mean u(Cref) = "
            f"{b['u(reference) %'].mean():.2f} % → **u(bias) = {ub:.2f} %**"
        )
        with st.expander("u(Cref) of a proficiency-test assigned value"):
            c1, c2 = st.columns(2)
            sr = c1.number_input("Reproducibility SD of the PT (s_R, %)", 0.0, 100.0, 10.0, key="mu_pt_sr")
            nl = c2.number_input("Number of laboratories", 2, 1000, 15, key="mu_pt_n")
            st.write(f"u(Cref) = s_R / √n = **{U.u_cref_from_pt(sr, nl):.2f} %** — use this in the table.")
        k = st.number_input("Coverage factor k", 1.0, 4.0, 2.0, key="mu_k")
        res = U.nordtest(urw, ub, k)
        c = st.columns(4)
        c[0].metric("u(Rw)", f"{res['u(Rw) %']:.2f} %")
        c[1].metric("u(bias)", f"{res['u(bias) %']:.2f} %")
        c[2].metric("Combined u_c", f"{res['u_c %']:.2f} %")
        c[3].metric(f"Expanded U (k = {k:g})", f"{res['U %']:.1f} %")
        download_df(pd.DataFrame([res]), "measurement_uncertainty_nordtest")
        st.caption(
            "Report a result as e.g. 12.3 ± 0.9 mg/L (U, k = 2). Magnusson B. et al. (2017) Nordtest TR 537, "
            "Handbook for calculation of measurement uncertainty in environmental laboratories, 4th ed."
        )


def budget_section(U):
    st.caption(
        "Write the measurement model with input names, give each input's value and uncertainty, and get "
        "the combined uncertainty, each input's share and the expanded uncertainty (GUM; Eurachem-CITAC CG4). "
        "This first-order budget assumes independent inputs; covariances are not included. "
        "Review nonlinear models with Monte Carlo using justified input distributions. "
        "The example is Eurachem CG4 A1: a cadmium standard, c = 1000·m·P/V (mg/L)."
    )
    formula = st.text_input(
        "Measurement model (use ^ or ** for powers; sqrt, log, exp allowed)", "1000*m*P/V", key="mu_formula"
    )
    try:
        _, names = U.compile_model(formula)
    except (ValueError, SyntaxError) as e:
        st.error(f"Formula: {e}")
        return
    base = (
        EXAMPLE_BUDGET
        if formula.replace(" ", "") == "1000*m*P/V"
        else pd.DataFrame(
            {
                "Name": names,
                "Value": 1.0,
                "Uncertainty": 0.01,
                "Type": "Standard uncertainty u",
                "k": 2.0,
                "DoF": None,
            }
        )
    )
    inputs = st.data_editor(
        base,
        num_rows="dynamic",
        hide_index=True,
        key=f"mu_inputs_{'_'.join(names)}",
        column_config={
            "Type": st.column_config.SelectboxColumn(options=list(U.DISTRIBUTIONS), required=True),
            "k": st.column_config.NumberColumn(
                help="k for an expanded uncertainty, or n for the mean of n repeats"
            ),
            "DoF": st.column_config.NumberColumn(
                help="Degrees of freedom (empty = large, e.g. from a certificate)"
            ),
        },
    )
    try:
        res, tab = U.budget(formula, inputs.dropna(subset=["Name", "Value", "Uncertainty"]))
    except Exception as e:  # noqa: BLE001
        st.error(str(e))
        return
    c = st.columns(4)
    c[0].metric("Result y", f"{res['y']:.6g}")
    c[1].metric("Combined u_c", f"{res['u_c']:.3g}", f"{res['u_rel %']:.3g} %", delta_color="off")
    c[2].metric(
        "k",
        f"{res['k']:.2f}",
        "ν_eff " + ("∞" if not np.isfinite(res["nu_eff"]) else f"{res['nu_eff']:.0f}"),
        delta_color="off",
    )
    c[3].metric("Expanded U (≈95 %)", f"{res['U']:.3g}", f"{res['U_rel %']:.3g} %", delta_color="off")
    st.dataframe(
        tab.style.format(
            {
                "Value": "{:.6g}",
                "Standard uncertainty": "{:.3g}",
                "Relative u (%)": "{:.3g}",
                "Sensitivity coefficient": "{:.4g}",
                "Contribution u_i(y)": "{:.3g}",
                "DoF": "{:.0f}",
                "Share of variance (%)": "{:.1f}",
            }
        ),
        hide_index=True,
    )
    download_df(tab, "uncertainty_budget")
    t = tab.sort_values("Share of variance (%)")
    fig = go.Figure(
        go.Bar(x=t["Share of variance (%)"], y=t["Input"], orientation="h", marker_color="#1f6f8b")
    )
    fig.update_layout(
        title="Uncertainty budget: share of the variance", xaxis_title="%", height=120 + 40 * len(t)
    )
    show_fig(fig, key="mu_budget_fig")
    if st.checkbox("Check with Monte Carlo (GUM Supplement 1)", key="mu_mc"):
        try:
            mc, y = U.monte_carlo(formula, inputs.dropna(subset=["Name", "Value", "Uncertainty"]))
        except ValueError as exc:
            st.warning("Monte Carlo check unavailable: " + str(exc))
            return
        st.write(
            f"Monte Carlo ({mc['draws']:,} draws): mean {mc['mean']:.6g}, u = {mc['u']:.3g}, 95 % interval "
            f"[{mc['low 2.5 %']:.6g}, {mc['high 97.5 %']:.6g}]. If this differs much from the GUM result, the "
            "difference may reflect nonlinearity, input distributions or limited degrees of freedom; review the assumptions before choosing an interval."
        )
        fig = go.Figure(go.Histogram(x=y[:50000], nbinsx=80, marker_color="#2a9d8f"))
        fig.add_vline(x=mc["low 2.5 %"], line_dash="dot")
        fig.add_vline(x=mc["high 97.5 %"], line_dash="dot")
        fig.update_layout(title="Monte Carlo distribution of the result", height=320)
        show_fig(fig, key="mu_mc_fig")


# ---------------------------------------------------------------- proficiency tests / interlaboratory
def pt_tab(df):
    from jilfema import pt as P

    how = st.radio(
        "Study",
        [
            "Proficiency test: scores of the laboratories (ISO 13528)",
            "Precision experiment: repeatability and reproducibility (ISO 5725-2)",
        ],
        key="pt_how",
    )
    d = df if df is not None and not getattr(df, "empty", True) else None
    if st.button("Use the example proficiency test", key="pt_example") or (
        d is None and how.startswith("Prof")
    ):
        d = P.example_pt()
        st.caption("Example: 24 laboratories, nitrate (mg/L), with two gross errors.")
    if d is None:
        st.info("Load a table with one row per laboratory result.")
        return
    num = numeric_cols(d)
    txt = [c for c in d.columns if c not in num]
    if not num:
        st.info(
            "No numeric column with results: values such as '<0.1' are text; convert them under 🏠 Data → "
            "🧩 Missing and below-LOQ values, or use the example."
        )
        return
    if how.startswith("Prof"):
        c1, c2, c3 = st.columns(3)
        lab = c1.selectbox("Laboratory", txt or list(d.columns), key="pt_lab")
        res = c2.selectbox("Result", num, key="pt_res")
        ucol = c3.selectbox(
            "Laboratory's expanded uncertainty U (optional, for Eₙ)",
            ["(none)"] + num,
            index=1 + num.index("U (k=2)") if "U (k=2)" in num else 0,
            key="pt_u",
        )
        xs, ss, it = P.algorithm_a(d[res])
        c1, c2, c3 = st.columns(3)
        src = c1.radio(
            "Assigned value x_pt",
            ["Robust mean of the participants (Algorithm A)", "Reference value"],
            key="pt_src",
        )
        if src.startswith("Robust"):
            x_pt, u_xpt = xs, P.u_assigned(ss, d[res].notna().sum())
        else:
            x_pt = c2.number_input("Reference value", value=float(xs), key="pt_ref", format="%.6g")
            u_xpt = c3.number_input("Its standard uncertainty", 0.0, value=0.0, key="pt_uref", format="%.4g")
        sig_src = c1.radio(
            "Standard deviation for proficiency σ_pt",
            ["Robust SD s* (Algorithm A)", "Fitness-for-purpose value"],
            key="pt_sig",
        )
        sigma = (
            ss
            if sig_src.startswith("Robust")
            else c2.number_input("σ_pt", 0.0001, value=float(ss), key="pt_sigma", format="%.4g")
        )
        st.write(
            f"Algorithm A ({it} iterations): x* = **{xs:.4g}**, s* = **{ss:.4g}**; x_pt = {x_pt:.4g}, "
            f"u(x_pt) = {u_xpt:.3g}, σ_pt = {sigma:.4g}."
        )
        if not P.assigned_value_ok(u_xpt, sigma):
            st.warning(
                "u(x_pt) > 0.3·σ_pt: the assigned value's uncertainty is not negligible — judge on z′."
            )
        tab = P.scores(d[res], x_pt, sigma, u_xpt, U_lab=None if ucol == "(none)" else d[ucol])
        tab.insert(0, "Laboratory", d[lab].values)
        st.dataframe(
            tab.style.format({c: "{:.3g}" for c in ["Result", "Deviation", "z", "z′", "Eₙ"] if c in tab}).map(
                lambda v: (
                    "color:#d1495b;font-weight:bold"
                    if v == "unsatisfactory"
                    else ("color:#b7791f" if v == "questionable" else "")
                ),
                subset=[c for c in tab.columns if c.startswith("Evaluation")],
            ),
            hide_index=True,
        )
        download_df(tab, "proficiency_test_scores")
        t = tab.sort_values("z")
        fig = go.Figure(
            go.Bar(
                x=t["Laboratory"],
                y=t["z"],
                marker_color=[
                    "#d1495b" if abs(v) >= 3 else "#e9c46a" if abs(v) > 2 else "#2a9d8f" for v in t["z"]
                ],
            )
        )
        for y, dash in [(2, "dot"), (-2, "dot"), (3, "dash"), (-3, "dash")]:
            fig.add_hline(y=y, line_dash=dash, line_color="#888")
        fig.update_layout(
            title="z-scores (|z| ≤ 2 satisfactory, 2–3 questionable, ≥ 3 unsatisfactory)",
            yaxis_title="z",
            height=420,
        )
        show_fig(fig, key="pt_z")
        st.caption(
            "ISO 13528:2022. z uses σ_pt; z′ also includes u(x_pt); Eₙ uses the expanded uncertainties of "
            "the laboratory and the assigned value (|Eₙ| ≤ 1 satisfactory)."
        )
    else:
        c1, c2 = st.columns(2)
        lab = c1.selectbox("Laboratory", txt or list(d.columns), key="pt5725_lab")
        val = c2.selectbox("Result (replicates in separate rows)", num, key="pt5725_val")
        try:
            summ, tab = P.precision(d, lab, val)
        except ValueError as e:
            st.warning(str(e))
            return
        st.dataframe(pd.DataFrame([summ]).T.rename(columns={0: "Value"}).astype(str))
        st.dataframe(
            tab.style.format({"Mean": "{:.4g}", "SD": "{:.3g}", "h": "{:.2f}", "k": "{:.2f}"}),
            hide_index=True,
        )
        download_df(tab, "precision_experiment_labs")
        fig = make_hk(tab)
        show_fig(fig, key="pt_hk")
        st.caption(
            "ISO 5725-2:2019. Mandel's h compares laboratory means, k their within-laboratory spread; "
            "values beyond the 1 % line are outliers, between 5 % and 1 % stragglers. r and R: the largest "
            "expected difference between two results under repeatability / reproducibility (95 %)."
        )


def make_hk(tab):
    from plotly.subplots import make_subplots

    fig = make_subplots(
        rows=1,
        cols=2,
        subplot_titles=("Mandel's h (between laboratories)", "Mandel's k (within laboratories)"),
    )
    lab = tab.columns[0]
    fig.add_bar(x=tab[lab], y=tab["h"], marker_color="#1f6f8b", row=1, col=1, showlegend=False)
    fig.add_bar(x=tab[lab], y=tab["k"], marker_color="#2a9d8f", row=1, col=2, showlegend=False)
    fig.update_layout(height=380)
    return fig


def method_comparison_tab(df):
    """Two methods measured on the same samples: Passing–Bablok / Deming / OLS, Bland–Altman, TOST."""
    from jilfema import methodcomp as MC

    st.caption(
        "The same samples measured by two methods (new vs reference method, two instruments, JILFEMA vs vendor "
        "software): do they agree? Passing–Bablok and Deming regression allow errors in both methods (CLSI "
        "EP09; R mcr); Bland–Altman shows the bias and the limits of agreement; TOST tests equivalence within "
        "a margin you set (R TOSTER)."
    )
    if df is None or len(numeric_cols(df)) < 2:
        st.info("Load a table with one column per method (one row per sample).")
        return
    cols = numeric_cols(df)
    c = st.columns(4)
    xa = c[0].selectbox("Reference method (x)", cols, key="mc_x")
    ya = c[1].selectbox("Compared method (y)", [x for x in cols if x != xa], key="mc_y")
    reg = c[2].selectbox("Regression", ["Passing–Bablok", "Deming", "Ordinary least squares"], key="mc_reg")
    lam = c[3].number_input(
        "Deming: error variance ratio λ",
        0.01,
        100.0,
        1.0,
        key="mc_lam",
        disabled=reg != "Deming",
        help="Var(error y) / var(error x); 1 = equally precise.",
    )
    d = df[[xa, ya]].apply(pd.to_numeric, errors="coerce").dropna()
    x, y = d[xa].to_numpy(float), d[ya].to_numpy(float)
    try:
        r = (
            MC.passing_bablok(x, y)
            if reg == "Passing–Bablok"
            else MC.deming(x, y, lam)
            if reg == "Deming"
            else MC.ols(x, y)
        )
    except ValueError as e:
        st.error(str(e))
        return
    b_ok = r["slope CI"][0] <= 1 <= r["slope CI"][1]
    a_ok = r["intercept CI"][0] <= 0 <= r["intercept CI"][1]
    m = st.columns(4)
    m[0].metric(
        "Slope",
        f"{r['slope']:.4f}",
        f"95 % CI {r['slope CI'][0]:.4f}–{r['slope CI'][1]:.4f}",
        delta_color="off",
    )
    m[1].metric(
        "Intercept",
        f"{r['intercept']:.4g}",
        f"95 % CI {r['intercept CI'][0]:.3g}–{r['intercept CI'][1]:.3g}",
        delta_color="off",
    )
    m[2].metric("Proportional difference", "none" if b_ok else "yes", help="Slope CI contains 1?")
    m[3].metric("Constant difference", "none" if a_ok else "yes", help="Intercept CI contains 0?")
    if "cusum p (linearity)" in r:
        st.caption(
            f"Cusum linearity test p = {r['cusum p (linearity)']:.3f}"
            + (
                " — the relation is not linear: Passing–Bablok is not valid here."
                if r["cusum p (linearity)"] < 0.05
                else " (linear)."
            )
        )
    lo, hi = float(min(x.min(), y.min())), float(max(x.max(), y.max()))
    gx = np.linspace(lo, hi, 50)
    fig = go.Figure()
    fig.add_scatter(x=x, y=y, mode="markers", name="Samples")
    fig.add_scatter(x=gx, y=gx, mode="lines", line=dict(dash="dot", color="#888"), name="y = x")
    fig.add_scatter(x=gx, y=r["intercept"] + r["slope"] * gx, mode="lines", name=r["method"])
    fig.update_layout(
        xaxis_title=xa,
        yaxis_title=ya,
        title=f"{r['method']}: y = {r['slope']:.4f}·x "
        f"{'+' if r['intercept'] >= 0 else '−'} {abs(r['intercept']):.4g}",
        height=420,
    )
    c1, c2 = st.columns(2)
    with c1:
        show_fig(fig, key="mc_fig")
    pct = c2.toggle("Bland–Altman in % of the mean", False, key="mc_pct")
    ba = MC.bland_altman(x, y, pct)
    u = "%" if pct else ""
    f2 = go.Figure()
    f2.add_scatter(x=ba["mean"], y=ba["diff"], mode="markers", name="Samples")
    for v, nm, dash in (
        (ba["bias"], "Bias", "solid"),
        (ba["lower LoA"], "−1.96 SD", "dash"),
        (ba["upper LoA"], "+1.96 SD", "dash"),
    ):
        f2.add_hline(y=v, line_dash=dash, annotation_text=f"{nm} {v:.3g}{u}")
    f2.add_hline(y=0, line_color="#bbb")
    f2.update_layout(
        xaxis_title="Mean of the two methods",
        yaxis_title=f"{ya} − {xa}" + (" (%)" if pct else ""),
        title="Bland–Altman",
        height=420,
    )
    with c2:
        show_fig(f2, key="mc_ba")
    st.caption(
        f"Bias {ba['bias']:.3g}{u} (95 % CI {ba['bias CI'][0]:.3g} to {ba['bias CI'][1]:.3g}); limits of "
        f"agreement {ba['lower LoA']:.3g} to {ba['upper LoA']:.3g}{u}; {ba['within LoA (%)']:.0f} % of the "
        f"samples within them (n = {ba['n']})."
    )
    st.markdown("**Equivalence (TOST)**")
    c = st.columns(3)
    tp = c[0].toggle("Margin in %", True, key="mc_tpct")
    delta = c[1].number_input(
        "Equivalence margin ± Δ",
        0.0001,
        1e6,
        10.0 if tp else 1.0,
        key="mc_delta",
        help="The largest difference you would still accept (e.g. ±10 % from a guideline).",
    )
    t = MC.tost(x, y, delta, tp)
    c[2].metric("Equivalent" if t["equivalent"] else "Not shown equivalent", f"p = {t['p (TOST)']:.4f}")
    st.caption(
        f"Mean difference {t['mean difference']:.3g}{'%' if tp else ''}, 90 % CI {t['90 % CI'][0]:.3g} to "
        f"{t['90 % CI'][1]:.3g}: equivalent at α = 0.05 when this interval lies inside ±{delta:g}. A "
        "non-significant ordinary t-test does not show agreement — TOST does."
    )
    out = pd.DataFrame(
        [
            {
                "Method": r["method"],
                "Slope": r["slope"],
                "Slope CI low": r["slope CI"][0],
                "Slope CI high": r["slope CI"][1],
                "Intercept": r["intercept"],
                "Intercept CI low": r["intercept CI"][0],
                "Intercept CI high": r["intercept CI"][1],
                "Bias": ba["bias"],
                "LoA low": ba["lower LoA"],
                "LoA high": ba["upper LoA"],
                "TOST p": t["p (TOST)"],
                "n": r["n"],
            }
        ]
    )
    download_df(out, "method_comparison", key="mc_dl")
