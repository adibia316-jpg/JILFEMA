import numpy as np
import pandas as pd
import plotly.express as px
import statsmodels.api as sm
import statsmodels.formula.api as smf
import streamlit as st
from scipy import stats
from statsmodels.stats.multicomp import pairwise_tukeyhsd

from jilfema.common import download_df, fmt_p, group_cols, need, numeric_cols, show_fig, verdict
from jilfema.modules.missing_page import note

# Dixon Q critical values (two-sided, 95 %), n = 3..10
DIXON_Q95 = {3: 0.970, 4: 0.829, 5: 0.710, 6: 0.625, 7: 0.568, 8: 0.526, 9: 0.493, 10: 0.466}

TESTS = [
    "One-sample t-test (vs. reference / certified value)",
    "Two-sample t-test (compare two groups)",
    "Paired t-test (two methods on same samples)",
    "F-test (compare precision of two groups)",
    "One-way ANOVA + Tukey post-hoc",
    "Two-way ANOVA",
    "Non-parametric: Mann-Whitney / Kruskal-Wallis / Wilcoxon",
    "Normality & equal-variance checks",
    "Outlier tests (Grubbs, Dixon Q)",
]


NONPAR = ["Mann-Whitney U (2 groups)", "Kruskal-Wallis (≥2 groups)", "Wilcoxon signed-rank (paired)"]


def grubbs(x, alpha):
    x = np.asarray(x, float)
    n = len(x)
    if n < 3 or not np.isfinite(x).all() or np.std(x, ddof=1) == 0:
        raise ValueError("Grubbs requires at least three finite, nonconstant observations.")
    idx = int(np.argmax(np.abs(x - x.mean())))
    g = abs(x[idx] - x.mean()) / x.std(ddof=1)
    t = stats.t.ppf(1 - alpha / (2 * n), n - 2)
    g_crit = (n - 1) / np.sqrt(n) * np.sqrt(t ** 2 / (n - 2 + t ** 2))
    return idx, g, g_crit


def group_choice(grp, y):
    options = [g for g in grp if g != y]
    if not options:
        st.warning("Needs a grouping column (e.g. lab, method, sample) other than the measured variable.")
        st.stop()
    return st.selectbox("Group column", options, key="ht_by")


def two_groups(df, y, by, key):
    levels = df[by].dropna().unique().tolist()
    c1, c2 = st.columns(2)
    a = c1.selectbox("Group 1", levels, key=f"{key}a")
    b = c2.selectbox("Group 2", levels, index=min(1, len(levels) - 1), key=f"{key}b")
    if a == b:
        st.warning("Choose two different groups.")
        st.stop()
    return a, b, df.loc[df[by] == a, y].dropna(), df.loc[df[by] == b, y].dropna()


def render(df):
    st.header("Hypothesis tests")
    if not need(df):
        return
    test = st.selectbox("Test", TESTS, key="ht_test")
    alpha = st.select_slider("Significance level α", [0.01, 0.05, 0.10], value=0.05, key="ht_alpha")
    num, grp = numeric_cols(df), group_cols(df)

    if test.startswith("One-sample"):
        y = st.selectbox("Measured variable", num, key="ht_y")
        mu = st.number_input("Reference / certified value", value=float(df[y].mean()))
        x = df[y].dropna()
        res = stats.ttest_1samp(x, mu)
        st.write(f"Mean = **{x.mean():.4g}**, SD = {x.std(ddof=1):.4g}, n = {len(x)}, "
                 f"bias = {x.mean() - mu:.4g} ({100 * (x.mean() - mu) / mu if mu != 0 else np.nan:.2f} %)")
        st.write(f"t = {res.statistic:.4f}, df = {len(x) - 1}")
        verdict(res.pvalue, alpha)
        fig = px.strip(x=[y] * len(x), y=x, labels={"x": "", "y": y})
        fig.add_hline(y=mu, line_dash="dash", annotation_text="Reference value")
        show_fig(fig)

    elif test.startswith("Two-sample") or test.startswith("F-test"):
        if not grp:
            st.warning("Needs a grouping column.")
            return
        y = st.selectbox("Variable", num, key="ht_y")
        by = group_choice(grp, y)
        a, b, xa, xb = two_groups(df, y, by, "tt")
        if test.startswith("Two-sample"):
            equal = st.checkbox("Assume equal variances (Student) — otherwise Welch", value=False)
            res = stats.ttest_ind(xa, xb, equal_var=equal)
            st.write(f"{a}: mean {xa.mean():.4g} (n={len(xa)}); {b}: mean {xb.mean():.4g} (n={len(xb)})")
            st.write(f"t = {res.statistic:.4f}")
            verdict(res.pvalue, alpha)
        else:
            va, vb = xa.var(ddof=1), xb.var(ddof=1)
            f = max(va, vb) / min(va, vb)
            d1 = (len(xa) if va >= vb else len(xb)) - 1
            d2 = (len(xb) if va >= vb else len(xa)) - 1
            p = min(1.0, 2 * stats.f.sf(f, d1, d2))
            st.write(f"SD {a} = {np.sqrt(va):.4g}, SD {b} = {np.sqrt(vb):.4g}; F = {f:.4f} (df {d1}, {d2})")
            verdict(p, alpha)
        show_fig(px.box(df[df[by].isin([a, b])], x=by, y=y, points="all"))

    elif test.startswith("Paired"):
        if len(num) < 2:
            st.warning("Needs two numeric columns (one per method), measured on the same samples.")
            return
        c1, c2 = st.columns(2)
        ya = c1.selectbox("Method / condition 1", num)
        yb = c2.selectbox("Method / condition 2", [c for c in num if c != ya])
        note(df, [ya, yb])
        d = df[[ya, yb]].dropna()
        res = stats.ttest_rel(d[ya], d[yb])
        diff = d[ya] - d[yb]
        st.write(f"Mean difference = {diff.mean():.4g} ± {diff.std(ddof=1):.4g} (n = {len(d)}), "
                 f"t = {res.statistic:.4f}")
        verdict(res.pvalue, alpha)
        st.subheader("Bland-Altman plot")
        mean = (d[ya] + d[yb]) / 2
        fig = px.scatter(x=mean, y=diff, labels={"x": "Mean of methods", "y": f"{ya} − {yb}"})
        loa = 1.96 * diff.std(ddof=1)
        for v, txt in [(diff.mean(), "Mean bias"), (diff.mean() + loa, "+1.96 SD"), (diff.mean() - loa, "−1.96 SD")]:
            fig.add_hline(y=v, line_dash="dash", annotation_text=txt)
        show_fig(fig)

    elif test.startswith("One-way"):
        if not grp:
            st.warning("Needs a grouping column.")
            return
        y = st.selectbox("Variable", num, key="ht_y")
        by = group_choice(grp, y)
        note(df, [y, by])
        d = df[[y, by]].dropna()
        model = smf.ols(f"Q('{y}') ~ C(Q('{by}'))", data=d).fit()
        table = sm.stats.anova_lm(model, typ=2)
        table.index = [by, "Residual"]
        st.dataframe(table.style.format(precision=4))
        download_df(table, "anova")
        verdict(table["PR(>F)"].iloc[0], alpha)
        lev = stats.levene(*[g[y].values for _, g in d.groupby(by)])
        st.caption(f"Levene test for equal variances: p = {fmt_p(lev.pvalue)}")
        st.subheader("Tukey HSD pairwise comparisons")
        tk = pairwise_tukeyhsd(d[y], d[by].astype(str), alpha=alpha)
        tk_df = pd.DataFrame(tk.summary().data[1:], columns=tk.summary().data[0])
        st.dataframe(tk_df)
        download_df(tk_df, "tukey_hsd")
        show_fig(px.box(d, x=by, y=y, points="all"))

    elif test.startswith("Two-way"):
        if len(grp) < 2:
            st.warning("Needs two grouping columns.")
            return
        y = st.selectbox("Variable", num, key="ht_y")
        if len([g for g in grp if g != y]) < 2:
            st.warning("Needs two grouping columns other than the measured variable.")
            return
        f1 = st.selectbox("Factor A", [g for g in grp if g != y])
        f2 = st.selectbox("Factor B", [g for g in grp if g not in (f1, y)])
        inter = st.checkbox("Include interaction A×B", value=True)
        note(df, [y, f1, f2])
        d = df[[y, f1, f2]].dropna()
        op = "*" if inter else "+"
        model = smf.ols(f"Q('{y}') ~ C(Q('{f1}')) {op} C(Q('{f2}'))", data=d).fit()
        table = sm.stats.anova_lm(model, typ=2)
        table.index = [i.replace("C(Q('", "").replace("'))", "") for i in table.index]
        st.dataframe(table.style.format(precision=4))
        download_df(table, "two_way_anova")
        means = d.groupby([f1, f2])[y].agg(["mean", "std"]).reset_index()
        show_fig(px.line(means, x=f1, y="mean", color=f2, error_y="std", markers=True,
                         title="Interaction plot (mean ± SD)", labels={"mean": y}))

    elif test.startswith("Non-parametric"):
        y = st.selectbox("Variable", num, key="ht_y")
        kind = st.radio("Test", NONPAR, horizontal=True, key="ht_np")
        if kind.startswith("Wilcoxon"):
            others = [c for c in num if c != y]
            if not others:
                st.warning("Needs a second numeric column.")
                return
            yb = st.selectbox("Compare with", others)
            note(df, [y, yb])
            d = df[[y, yb]].dropna()
            res = stats.wilcoxon(d[y], d[yb])
            st.write(f"W = {res.statistic:.4f}")
            verdict(res.pvalue, alpha)
        elif not grp:
            st.warning("Needs a grouping column.")
        else:
            by = group_choice(grp, y)
            if kind.startswith("Mann"):
                a, b, xa, xb = two_groups(df, y, by, "mw")
                res = stats.mannwhitneyu(xa, xb)
                st.write(f"U = {res.statistic:.4f}; medians {xa.median():.4g} vs {xb.median():.4g}")
            else:
                res = stats.kruskal(*[g[y].dropna() for _, g in df.groupby(by)])
                st.write(f"H = {res.statistic:.4f}")
            verdict(res.pvalue, alpha)
            show_fig(px.box(df, x=by, y=y, points="all"))

    elif test.startswith("Normality"):
        cols = st.multiselect("Variables", num, default=num[:3])
        rows = []
        for c in cols:
            x = df[c].dropna()
            rows.append({"Variable": c, "n": len(x),
                         "Shapiro-Wilk p": stats.shapiro(x).pvalue if len(x) >= 3 else np.nan,
                         "D'Agostino p": stats.normaltest(x).pvalue if len(x) >= 8 else np.nan,
                         "Anderson-Darling A²": stats.anderson(x).statistic})
        st.dataframe(pd.DataFrame(rows).set_index("Variable").style.format(precision=4))
        download_df(pd.DataFrame(rows).set_index("Variable"), "normality_tests")
        st.caption("p < α suggests the data deviate from a normal distribution.")
        if grp and cols:
            by = st.selectbox("Check equal variances across groups of", grp)
            for c in cols:
                groups = [g[c].dropna() for _, g in df.groupby(by)]
                st.write(f"**{c}** — Levene p = {fmt_p(stats.levene(*groups).pvalue)}, "
                         f"Bartlett p = {fmt_p(stats.bartlett(*groups).pvalue)}")

    else:  # outliers
        y = st.selectbox("Variable", num, key="ht_y")
        x = df[y].dropna()
        try:
            idx, g, g_crit = grubbs(x.values, alpha)
        except ValueError as exc:
            st.info(str(exc))
            return
        suspect = x.iloc[idx]
        st.write(f"**Grubbs test** — most extreme value {suspect:.4g}: G = {g:.4f}, G-crit = {g_crit:.4f}")
        (st.error if g > g_crit else st.success)(
            f"{suspect:.4g} {'IS' if g > g_crit else 'is NOT'} an outlier at α = {alpha}.")
        if 3 <= len(x) <= 10:
            s = np.sort(x.values)
            rng = s[-1] - s[0]
            q_low, q_high = (s[1] - s[0]) / rng, (s[-1] - s[-2]) / rng
            q = max(q_low, q_high)
            val = s[0] if q_low >= q_high else s[-1]
            st.write(f"**Dixon Q test (95 %)** — value {val:.4g}: Q = {q:.4f}, Q-crit = {DIXON_Q95[len(s)]}")
            (st.error if q > DIXON_Q95[len(s)] else st.success)(
                f"{val:.4g} {'IS' if q > DIXON_Q95[len(s)] else 'is NOT'} an outlier by Dixon's Q.")
        else:
            st.caption("Dixon Q test is only defined here for 3–10 values.")
        fig = px.strip(x=[y] * len(x), y=x, labels={"x": "", "y": y})
        fig.add_scatter(x=[y], y=[suspect], mode="markers", marker=dict(size=14, symbol="x", color="red"),
                        name="Most extreme")
        show_fig(fig)
