import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st
from scipy import stats

from jilfema.common import download_df, group_cols, need, numeric_cols, show_fig


def quantile_interval(values, probability, confidence):
    """Conservative distribution-free interval from binomial order statistics.

    Infinite endpoints are honest when the sample cannot support a finite bound.
    """
    x = np.sort(np.asarray(values, float))
    n = len(x)
    if not n:
        return np.nan, np.nan
    alpha = 1 - confidence
    lower = int(stats.binom.ppf(alpha / 2, n, probability))
    upper = int(stats.binom.ppf(1 - alpha / 2, n, probability)) + 1
    return (x[lower - 1] if lower >= 1 else -np.inf, x[upper - 1] if upper <= n else np.inf)


def summarize(s, conf):
    s = s.dropna()
    n = len(s)
    mean, sd = s.mean(), s.std(ddof=1)
    sem = sd / np.sqrt(n) if n > 1 else np.nan
    half = stats.t.ppf(0.5 + conf / 2, n - 1) * sem if n > 1 else np.nan
    median_ci = quantile_interval(s, 0.5, conf)
    p95_ci = quantile_interval(s, 0.95, conf)
    positive = n > 0 and (s > 0).all() and np.isfinite(s).all()
    geometric_mean = float(np.exp(np.log(s).mean())) if positive else np.nan
    geometric_sd = float(np.exp(np.log(s).std(ddof=1))) if positive and n > 1 else np.nan
    from jilfema.pt import algorithm_a

    robust_mean, robust_sd, _ = algorithm_a(s) if n >= 3 and np.isfinite(s).all() else (np.nan, np.nan, 0)
    sw_p = stats.shapiro(s).pvalue if 3 <= n <= 5000 and s.nunique() > 1 else np.nan
    return pd.Series(
        {
            "n": n,
            "Mean": mean,
            "SD": sd,
            "RSD %": 100 * sd / mean if mean > 0 else np.nan,
            "SEM": sem,
            f"CI{int(conf * 100)} low": mean - half,
            f"CI{int(conf * 100)} high": mean + half,
            "Geometric mean": geometric_mean,
            "Geometric SD (factor)": geometric_sd,
            "Robust mean (Algorithm A)": robust_mean,
            "Robust SD (Algorithm A)": robust_sd,
            "MAD (normal-scaled)": stats.median_abs_deviation(s, scale="normal") if n else np.nan,
            "Median CI low": median_ci[0],
            "Median CI high": median_ci[1],
            "P95": s.quantile(0.95),
            "P95 CI low": p95_ci[0],
            "P95 CI high": p95_ci[1],
            "Median": s.median(),
            "Min": s.min(),
            "Max": s.max(),
            "Q1": s.quantile(0.25),
            "Q3": s.quantile(0.75),
            "Skewness": s.skew(),
            "Kurtosis": s.kurt(),
            "Shapiro-Wilk p": sw_p,
        }
    )


def render(df):
    st.header("Descriptive statistics")
    if df is not None and not df.empty and not numeric_cols(df):
        from jilfema import missing
        if missing.censored_columns(df):
            below_limit_section(df)
            return
    if not need(df):
        return
    cols = st.multiselect("Variables", numeric_cols(df), default=numeric_cols(df)[:4])
    gcols = group_cols(df)
    by = st.selectbox("Group by (optional)", ["(none)"] + gcols)
    conf = st.select_slider("Confidence level", [0.90, 0.95, 0.99], value=0.95)
    if not cols:
        return

    if by == "(none)":
        table = pd.DataFrame({c: summarize(df[c], conf) for c in cols}).T
    else:
        table = pd.concat(
            {(c, g): summarize(sub[c], conf) for g, sub in df.groupby(by) for c in cols}, axis=1
        ).T
        table.index.names = ["Variable", by]
    st.dataframe(table.style.format(precision=4))
    download_df(table, "descriptive_statistics")
    st.caption(
        "Geometric summaries require all positive values; geometric SD is a multiplicative factor. "
        "Median/P95 intervals use binomial order statistics and assume independent observations; "
        "infinite bounds mean this sample cannot support a finite distribution-free bound. "
        "Algorithm A is the existing ISO 13528 robust estimator, not an outlier deletion rule."
    )
    st.caption(
        "RSD requires a meaningful positive mean on a ratio scale. Interpret near-zero means cautiously. "
        "Shapiro-Wilk p < 0.05 suggests the data are not normally distributed."
    )
    below_limit_section(df)

    st.subheader("Distribution plots")
    var = st.selectbox("Variable to plot", cols)
    color = None if by == "(none)" else by
    c1, c2 = st.columns(2)
    with c1:
        show_fig(px.histogram(df, x=var, color=color, marginal="box", barmode="overlay", opacity=0.7))
    with c2:
        s = df[var].dropna()
        if len(s) < 2 or not np.isfinite(s).all():
            st.info("Q–Q plotting needs at least two finite observations.")
            return
        (osm, osr), (slope, intercept, _) = stats.probplot(s)
        fig = px.scatter(
            x=osm,
            y=osr,
            labels={"x": "Theoretical quantiles", "y": f"Ordered {var}"},
            title="Normal Q-Q plot",
        )
        fig.add_scatter(x=osm, y=slope * osm + intercept, mode="lines", name="Normal fit")
        show_fig(fig)


def below_limit_section(df):
    """Only if some columns contain values below the limit (<0.5, n.d.): their statistics by ROS and Kaplan-Meier."""
    from jilfema import missing

    cens = missing.censored_columns(df)
    if not cens:
        return
    st.subheader("Columns with values below the limit (<LOQ, n.d.)")
    st.caption(
        "These columns are not in the table above, because `<0.5` is not a number. Their mean, SD, median "
        "and P95 are estimated by ROS and Kaplan-Meier (Helsel 2012) instead of substituting LOQ/2. To use them "
        "in other modules, convert them under *🏠 Data → 🧩 Missing and below-LOQ values*."
    )
    tab = missing.summary_table(df, list(cens))
    st.dataframe(
        tab.style.format(
            {c: "{:.4g}" for c in tab.columns if c not in ("Column", "n", "Below limit", "Note")}, na_rep="—"
        ),
        hide_index=True,
    )
    download_df(tab, "below_limit_statistics")
