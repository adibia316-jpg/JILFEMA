import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st
from scipy import stats

from jilfema.common import download_df, group_cols, need, numeric_cols, show_fig


def summarize(s, conf):
    s = s.dropna()
    n = len(s)
    mean, sd = s.mean(), s.std(ddof=1)
    sem = sd / np.sqrt(n) if n > 1 else np.nan
    half = stats.t.ppf(0.5 + conf / 2, n - 1) * sem if n > 1 else np.nan
    sw_p = stats.shapiro(s).pvalue if 3 <= n <= 5000 and s.nunique() > 1 else np.nan
    return pd.Series({
        "n": n, "Mean": mean, "SD": sd, "RSD %": 100 * sd / mean if mean else np.nan,
        "SEM": sem, f"CI{int(conf * 100)} low": mean - half, f"CI{int(conf * 100)} high": mean + half,
        "Median": s.median(), "Min": s.min(), "Max": s.max(), "Q1": s.quantile(0.25), "Q3": s.quantile(0.75),
        "Skewness": s.skew(), "Kurtosis": s.kurt(), "Shapiro-Wilk p": sw_p,
    })


def render(df):
    st.header("Descriptive statistics")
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
        table = pd.concat({(c, g): summarize(sub[c], conf)
                           for g, sub in df.groupby(by) for c in cols}, axis=1).T
        table.index.names = ["Variable", by]
    st.dataframe(table.style.format(precision=4))
    download_df(table, "descriptive_statistics")
    st.caption("RSD % = relative standard deviation (coefficient of variation). "
               "Shapiro-Wilk p < 0.05 suggests the data are not normally distributed.")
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
        fig = px.scatter(x=osm, y=osr, labels={"x": "Theoretical quantiles", "y": f"Ordered {var}"},
                         title="Normal Q-Q plot")
        fig.add_scatter(x=osm, y=slope * osm + intercept, mode="lines", name="Normal fit")
        show_fig(fig)


def below_limit_section(df):
    """Only if some columns contain values below the limit (<0.5, n.d.): their statistics by ROS and Kaplan-Meier."""
    from jilfema import missing
    cens = missing.censored_columns(df)
    if not cens:
        return
    st.subheader("Columns with values below the limit (<LOQ, n.d.)")
    st.caption("These columns are not in the table above, because `<0.5` is not a number. Their mean, SD, median "
               "and P95 are estimated by ROS and Kaplan-Meier (Helsel 2012) instead of substituting LOQ/2. To use them "
               "in other modules, convert them under *🏠 Data → 🧩 Missing and below-LOQ values*.")
    tab = missing.summary_table(df, list(cens))
    st.dataframe(tab.style.format({c: "{:.4g}" for c in tab.columns if c not in ("Column", "n", "Below limit",
                                                                                 "Note")}, na_rep="—"),
                 hide_index=True)
    download_df(tab, "below_limit_statistics")
