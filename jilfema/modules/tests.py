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
from jilfema import inference as I
from statsmodels.stats.oneway import anova_oneway

# Dixon Q critical values (two-sided, 95 %), n = 3..10
DIXON_Q95 = {3: 0.970, 4: 0.829, 5: 0.710, 6: 0.625, 7: 0.568, 8: 0.526, 9: 0.493, 10: 0.466}

TESTS = [
    "One-sample t-test (vs. reference / certified value)",
    "Two-sample t-test (compare two groups)",
    "Paired t-test (two methods on same samples)",
    "F-test (compare precision of two groups)",
    "One-way ANOVA + pairwise comparisons",
    "Two-way ANOVA",
    "Non-parametric: Mann-Whitney / Kruskal-Wallis / Wilcoxon",
    "Normality & equal-variance checks",
    "Outlier tests (Grubbs, Dixon Q)",
]


NONPAR = [
    "Mann-Whitney U (2 groups)",
    "Kruskal-Wallis (≥2 groups)",
    "Wilcoxon signed-rank (paired)",
    "Brunner–Munzel (unequal distributions)",
]


def grubbs(x, alpha):
    x = np.asarray(x, float)
    n = len(x)
    if n < 3 or not np.isfinite(x).all() or np.std(x, ddof=1) == 0:
        raise ValueError("Grubbs requires at least three finite, nonconstant observations.")
    idx = int(np.argmax(np.abs(x - x.mean())))
    g = abs(x[idx] - x.mean()) / x.std(ddof=1)
    t = stats.t.ppf(1 - alpha / (2 * n), n - 2)
    g_crit = (n - 1) / np.sqrt(n) * np.sqrt(t**2 / (n - 2 + t**2))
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
    if st.session_state.get("ht_test") == "One-way ANOVA + Tukey post-hoc":
        st.session_state["ht_test"] = "One-way ANOVA + pairwise comparisons"
    test = st.selectbox("Test", TESTS, key="ht_test")
    alpha = st.select_slider("Significance level α", [0.01, 0.05, 0.10], value=0.05, key="ht_alpha")
    num, grp = numeric_cols(df), group_cols(df)

    if test.startswith("One-sample"):
        y = st.selectbox("Measured variable", num, key="ht_y")
        mu = st.number_input("Reference / certified value", value=None, key="ht_reference")
        st.caption(
            "Enter the certificate/reference value explicitly; it is not inferred from the sample mean."
        )
        if mu is None:
            st.info("Enter a reference/certified value before testing bias.")
            return
        x = df[y].dropna()
        if len(x) < 2 or not np.isfinite(x).all() or x.std(ddof=1) == 0:
            st.info("A one-sample t-test needs at least two finite, nonconstant measurements.")
            return
        res = stats.ttest_1samp(x, mu)
        st.write(
            f"Mean = **{x.mean():.4g}**, SD = {x.std(ddof=1):.4g}, n = {len(x)}, "
            f"bias = {x.mean() - mu:.4g} ({100 * (x.mean() - mu) / mu if mu != 0 else np.nan:.2f} %)"
        )
        st.write(f"t = {res.statistic:.4f}, df = {len(x) - 1}")
        half = stats.t.ppf(1 - alpha / 2, len(x) - 1) * x.std(ddof=1) / np.sqrt(len(x))
        st.write(f"Mean {(1 - alpha) * 100:g}% CI: [{x.mean() - half:.4g}, {x.mean() + half:.4g}]")
        verdict(res.pvalue, alpha)
        if st.checkbox("Include reference certificate uncertainty", key="ht_ref_unc"):
            u = st.number_input("Certificate uncertainty (same units)", 0.0, value=0.0, key="ht_ref_u")
            coverage = st.number_input(
                "Certificate coverage factor (1 for standard uncertainty)", 0.01, value=2.0, key="ht_ref_k"
            )
            try:
                bias = I.reference_bias(x, mu, u, coverage)
                st.dataframe(pd.DataFrame([bias]), hide_index=True)
                st.caption(
                    "ERM Application Note 1 comparison: |bias| versus 2·√(u(mean)²+u(reference)²). "
                    "This k=2 comparison is not an exact t-test p-value or a general expanded uncertainty budget."
                )
            except ValueError as exc:
                st.info(str(exc))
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
            try:
                st.dataframe(pd.DataFrame([I.difference(xa, xb, equal, alpha)]), hide_index=True)
                st.caption(
                    "Difference = group 1 minus group 2. Hedges g uses pooled SD even with Welch inference; "
                    "interpret with care when variances differ. CI is for the mean difference, not g."
                )
                equivalence_controls(xa, xb, alpha, "independent")
            except ValueError as exc:
                st.info(str(exc))
        else:
            va, vb = xa.var(ddof=1), xb.var(ddof=1)
            if len(xa) < 2 or len(xb) < 2 or not np.isfinite([va, vb]).all() or min(va, vb) <= 0:
                st.info("The F-test requires two samples with positive finite variances.")
                return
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
        st.write(
            f"Mean difference = {diff.mean():.4g} ± {diff.std(ddof=1):.4g} (n = {len(d)}), "
            f"t = {res.statistic:.4f}"
        )
        verdict(res.pvalue, alpha)
        if len(diff) > 1:
            half = stats.t.ppf(1 - alpha / 2, len(diff) - 1) * diff.std(ddof=1) / np.sqrt(len(diff))
            st.write(
                f"Mean difference {(1 - alpha) * 100:g}% CI: [{diff.mean() - half:.4g}, {diff.mean() + half:.4g}]"
            )
            equivalence_controls(d[ya], d[yb], alpha, "paired", paired=True)
        st.subheader("Bland-Altman plot")
        mean = (d[ya] + d[yb]) / 2
        fig = px.scatter(x=mean, y=diff, labels={"x": "Mean of methods", "y": f"{ya} − {yb}"})
        loa = 1.96 * diff.std(ddof=1)
        for v, txt in [
            (diff.mean(), "Mean bias"),
            (diff.mean() + loa, "+1.96 SD"),
            (diff.mean() - loa, "−1.96 SD"),
        ]:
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
        groups = {str(name): g[y].to_numpy() for name, g in d.groupby(by, observed=True)}
        if len(groups) < 2 or any(len(g) < 2 for g in groups.values()):
            st.info("Use at least two groups, with two finite measurements each.")
            return
        mode = st.radio(
            "Variance model", ["Welch + Games–Howell", "Equal variance + Tukey"], key="ht_variance"
        )
        lev = stats.levene(*groups.values(), center="median")
        st.caption(
            f"Median-centred Levene p = {fmt_p(lev.pvalue)}. Choose the model using the study design, "
            "not solely by an assumption-test p-value."
        )
        model = smf.ols(
            "response ~ C(group)",
            data=pd.DataFrame({"response": d[y].to_numpy(), "group": d[by].astype(str).to_numpy()}),
        ).fit()
        if mode.startswith("Welch"):
            result = anova_oneway(list(groups.values()), use_var="unequal", welch_correction=True)
            table = pd.DataFrame(
                [
                    {
                        "F": result.statistic,
                        "df numerator": result.df[0],
                        "df denominator": result.df[1],
                        "p": result.pvalue,
                    }
                ]
            )
            verdict(result.pvalue, alpha)
            post = I.games_howell(groups, alpha)
            st.caption(
                "Games–Howell comparisons use Welch pairwise degrees of freedom and the studentized range family correction."
            )
        else:
            table = sm.stats.anova_lm(model, typ=2)
            verdict(table["PR(>F)"].iloc[0], alpha)
            total = np.sum((d[y] - d[y].mean()) ** 2)
            ss_between = table["sum_sq"].iloc[0]
            mse = table["sum_sq"].iloc[-1] / table["df"].iloc[-1]
            st.write(
                f"η² = {ss_between / total:.4g}; ω² = {(ss_between - table['df'].iloc[0] * mse) / (total + mse):.4g}"
            )
            st.caption(
                "Classical one-way effect sizes; omega squared may be negative with sampling noise. Type II sums of squares."
            )
            if lev.pvalue < alpha:
                st.warning(
                    "Unequal-variance evidence: equal-variance Tukey comparisons may be inappropriate."
                )
            posthoc = st.radio(
                "Equal-variance comparisons",
                ["All pairs (Tukey)", "Treatments vs control (Dunnett)"],
                key="ht_control_posthoc",
            )
            if posthoc.startswith("Treatments"):
                control = st.selectbox("Control group", list(groups), key="ht_control_group")
                post = I.dunnett(groups, control, alpha)
                st.caption(
                    "Dunnett controls the treatment/control comparison family under independent normal, equal-variance assumptions; it is not the unequal-variance alternative."
                )
            else:
                tk = pairwise_tukeyhsd(d[y], d[by].astype(str), alpha=alpha)
                post = pd.DataFrame(tk.summary().data[1:], columns=tk.summary().data[0])
        st.dataframe(table)
        download_df(table, "anova")
        st.subheader("Pairwise comparisons")
        st.dataframe(post)
        download_df(post, "anova_pairwise")
        show_fig(px.box(d, x=by, y=y, points="all"))
        show_fig(
            px.scatter(
                x=model.fittedvalues,
                y=model.resid,
                labels={"x": "Fitted response", "y": "Residual"},
                title="Residual diagnostic (common group-mean fit)",
            )
        )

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
        sums = st.selectbox("Sums of squares", ["Type II", "Type III (sum contrasts)"], key="ht_ss")
        op = "*" if inter else "+"
        contrast = ", Sum" if sums.startswith("Type III") else ""
        model = smf.ols(f"Q('{y}') ~ C(Q('{f1}'){contrast}) {op} C(Q('{f2}'){contrast})", data=d).fit()
        if model.df_resid <= 0 or np.linalg.matrix_rank(model.model.exog) < model.model.exog.shape[1]:
            st.warning(
                "This factorial model is not estimable with positive residual degrees of freedom. Review empty cells/replication."
            )
            return
        table = sm.stats.anova_lm(model, typ=3 if sums.startswith("Type III") else 2)
        st.caption(
            "Interpret interactions before main effects. Type III uses sum contrasts. Simple-effects follow-ups are not automatic."
        )
        table.index = [i.replace("C(Q('", "").replace("'))", "") for i in table.index]
        st.dataframe(table.style.format(precision=4))
        download_df(table, "two_way_anova")
        means = d.groupby([f1, f2])[y].agg(["mean", "std"]).reset_index()
        show_fig(
            px.line(
                means,
                x=f1,
                y="mean",
                color=f2,
                error_y="std",
                markers=True,
                title="Interaction plot (mean ± SD)",
                labels={"mean": y},
            )
        )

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
            try:
                st.dataframe(pd.DataFrame([I.rank_effect(d[y], d[yb], paired=True)]), hide_index=True)
            except ValueError as exc:
                st.info(str(exc))
        elif not grp:
            st.warning("Needs a grouping column.")
        else:
            by = group_choice(grp, y)
            if kind.startswith("Mann") or kind.startswith("Brunner"):
                a, b, xa, xb = two_groups(df, y, by, "mw")
                if kind.startswith("Brunner"):
                    res = stats.brunnermunzel(xa, xb, alternative="two-sided", distribution="t")
                    st.caption(
                        "Brunner–Munzel tests relative stochastic effect = 0.5, allowing unequal distributions/variances. Small or degenerate samples can give unstable inference; it is not a test of equal means or medians."
                    )
                else:
                    res = stats.mannwhitneyu(xa, xb)
                st.write(f"Statistic = {res.statistic:.4f}; medians {xa.median():.4g} vs {xb.median():.4g}")
                try:
                    st.dataframe(pd.DataFrame([I.rank_effect(xa, xb)]), hide_index=True)
                except ValueError as exc:
                    st.info(str(exc))
                st.caption(
                    "Hodges–Lehmann is a pairwise shift estimate, not generally a difference of medians; a location-shift interpretation requires comparable shapes."
                )
            else:
                res = stats.kruskal(*[g[y].dropna() for _, g in df.groupby(by)])
                st.write(f"H = {res.statistic:.4f}")
                adjustment = st.selectbox("Dunn post-hoc adjustment", list(I.ADJUSTMENTS), key="ht_dunn")
                try:
                    post = I.dunn(
                        {name: g[y].dropna().to_numpy() for name, g in df.groupby(by, observed=True)},
                        adjustment,
                    )
                    st.dataframe(post)
                    download_df(post, "dunn_posthoc")
                except ValueError as exc:
                    st.info(str(exc))
            verdict(res.pvalue, alpha)
            show_fig(px.box(df, x=by, y=y, points="all"))

    elif test.startswith("Normality"):
        cols = st.multiselect("Variables", num, default=num[:3])
        rows = []
        for c in cols:
            x = df[c].dropna()
            rows.append(
                {
                    "Variable": c,
                    "n": len(x),
                    "Shapiro-Wilk p": stats.shapiro(x).pvalue
                    if len(x) >= 3 and x.nunique() > 1 and np.isfinite(x).all()
                    else np.nan,
                    "D'Agostino p": stats.normaltest(x).pvalue
                    if len(x) >= 8 and x.nunique() > 1 and np.isfinite(x).all()
                    else np.nan,
                    "Anderson-Darling A²": I.anderson_normal_statistic(x)
                    if len(x) >= 3 and x.nunique() > 1 and np.isfinite(x).all()
                    else np.nan,
                }
            )
        if not rows:
            st.info("Choose at least one variable.")
            return
        adjustment = st.selectbox("Multiple-testing adjustment", list(I.ADJUSTMENTS), key="ht_adjust")
        for field in ["Shapiro-Wilk p", "D'Agostino p"]:
            for row, pvalue in zip(rows, I.adjust([r[field] for r in rows], adjustment)):
                row[field + " adjusted"] = pvalue
        st.caption(
            "Adjustments are applied across selected variables separately for each test family; missing p-values are excluded."
        )
        st.dataframe(pd.DataFrame(rows).set_index("Variable").style.format(precision=4))
        download_df(pd.DataFrame(rows).set_index("Variable"), "normality_tests")
        st.caption("p < α suggests the data deviate from a normal distribution.")
        if grp and cols:
            by = st.selectbox("Check equal variances across groups of", grp)
            variance_rows = []
            for c in cols:
                groups = [g[c].dropna() for _, g in df.groupby(by, observed=True)]
                if len(groups) >= 2 and all(len(g) >= 2 for g in groups):
                    variance_rows.append(
                        {
                            "Variable": c,
                            "Levene p": stats.levene(*groups).pvalue,
                            "Bartlett p": stats.bartlett(*groups).pvalue,
                        }
                    )
            if variance_rows:
                vtable = pd.DataFrame(variance_rows)
                for field in ["Levene p", "Bartlett p"]:
                    vtable[field + " adjusted"] = I.adjust(vtable[field], adjustment)
                st.dataframe(vtable)
                download_df(vtable, "variance_checks")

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
            f"{suspect:.4g} {'IS' if g > g_crit else 'is NOT'} an outlier at α = {alpha}."
        )
        st.caption(
            "A flagged value needs investigation, not automatic deletion. Grubbs can miss multiple outliers (masking). "
            "Consider median/MAD or ISO 13528 Algorithm A in Proficiency tests, and retain the original data."
        )
        if alpha != 0.05:
            st.info("Dixon is not run at this α: the available verified two-sided r10 table is for 95% only.")
        elif 3 <= len(x) <= 10:
            s = np.sort(x.values)
            rng = s[-1] - s[0]
            q_low, q_high = (s[1] - s[0]) / rng, (s[-1] - s[-2]) / rng
            q = max(q_low, q_high)
            val = s[0] if q_low >= q_high else s[-1]
            st.write(f"**Dixon Q test (95 %)** — value {val:.4g}: Q = {q:.4f}, Q-crit = {DIXON_Q95[len(s)]}")
            (st.error if q > DIXON_Q95[len(s)] else st.success)(
                f"{val:.4g} {'IS' if q > DIXON_Q95[len(s)] else 'is NOT'} an outlier by Dixon's Q."
            )
        else:
            st.caption("Dixon Q test is only defined here for 3–10 values.")
        fig = px.strip(x=[y] * len(x), y=x, labels={"x": "", "y": y})
        fig.add_scatter(
            x=[y],
            y=[suspect],
            mode="markers",
            marker=dict(size=14, symbol="x", color="red"),
            name="Most extreme",
        )
        show_fig(fig)


def equivalence_controls(a, b, alpha, key, paired=False):
    if st.checkbox("Test practical equivalence (TOST)", key="ht_tost_" + key):
        margin = st.number_input(
            "Pre-specified equivalence margin ± (measurement units)",
            min_value=0.0,
            value=0.0,
            key="ht_margin_" + key,
        )
        try:
            result = I.tost(a, b, margin, paired, alpha)
            st.dataframe(pd.DataFrame([result]), hide_index=True)
            st.caption(
                f"Two one-sided tests at α={alpha}; {(1 - 2 * alpha) * 100:g}% equivalence CI. "
                "Failure to demonstrate equivalence is not proof of a difference. Choose the margin scientifically, before analysis."
            )
        except ValueError as exc:
            st.info(str(exc))
