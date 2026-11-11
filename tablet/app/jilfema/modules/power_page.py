"""📐 Power & sample size: plan how many replicates or samples are needed, or check what a design can detect."""

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from jilfema import power as P
from jilfema.common import download_df, show_fig

TASKS = ["Compare two groups (t-test)", "Compare several groups (ANOVA)", "Compare two proportions (e.g. mortality)",
         "Detect a correlation", "NOEC test: minimum detectable difference (Dunnett)",
         "EC50 precision of a planned design (simulation)"]


def render(df):
    st.header("Power & sample size")
    st.caption("Plan an experiment before doing it: how many replicates or samples are needed to detect the effect "
               "you care about, or what an existing design can detect. Reviewers and guidelines (e.g. OECD on the "
               "minimum detectable difference) increasingly ask for this.")
    task = st.selectbox("What do you want to plan?", TASKS, key="pw_task")
    c1, c2, c3 = st.columns(3)
    alpha = c1.number_input("Significance level α", 0.001, 0.2, 0.05, 0.01, key="pw_alpha")
    if task.startswith(("EC50", "NOEC")):
        _special(task, alpha, c2, c3)
        return
    find = c2.radio("Find", ["Sample size", "Power"], horizontal=True, key="pw_find")
    power = c3.number_input("Power wanted", 0.5, 0.99, 0.80, 0.05, key="pw_power", disabled=find == "Power")
    n = c3.number_input("Sample size per group", 2, 100000, 10, key="pw_n") if find == "Power" else None

    if task.startswith("Compare two groups"):
        c1, c2, c3 = st.columns(3)
        how = c1.radio("Effect given as", ["Difference and SD", "Effect size d"], key="pw_t_how")
        if how.startswith("Difference"):
            diff = c2.number_input("Smallest difference worth detecting", 0.0001, 1e9, 1.0, key="pw_t_diff")
            sd = c3.number_input("Standard deviation (from a pilot or earlier data)", 0.0001, 1e9, 1.0,
                                 key="pw_t_sd")
            d = P.cohen_d(diff, sd)
        else:
            d = c2.number_input("Cohen's d", 0.01, 5.0, 0.5, 0.05, key="pw_t_d",
                                help="0.2 small, 0.5 medium, 0.8 large (Cohen 1988)")
        paired = c3.checkbox("Paired (same samples measured twice)", key="pw_t_paired")
        fn, kw, unit = P.two_groups, dict(d=d, alpha=alpha, paired=paired), "pairs" if paired else "per group"
        st.caption(f"Effect size d = {d:.3f}.")
    elif task.startswith("Compare several"):
        c1, c2, c3 = st.columns(3)
        k = c1.number_input("Number of groups", 2, 50, 3, key="pw_a_k")
        how = c2.radio("Effect given as", ["Expected means and SD", "Effect size f"], key="pw_a_how")
        if how.startswith("Expected"):
            means = c3.text_input("Expected group means", "10, 12, 14", key="pw_a_means")
            sd = c3.number_input("Standard deviation within groups", 0.0001, 1e9, 3.0, key="pw_a_sd")
            try:
                m = [float(v) for v in means.replace(";", ",").split(",") if v.strip()]
            except ValueError:
                st.warning("Means: numbers separated by commas.")
                return
            k = len(m)
            f = P.cohen_f(m, sd)
        else:
            f = c3.number_input("Cohen's f", 0.01, 3.0, 0.25, 0.05, key="pw_a_f",
                                help="0.10 small, 0.25 medium, 0.40 large")
        fn, kw, unit = P.anova, dict(f=f, k=int(k), alpha=alpha), "per group"
        st.caption(f"{int(k)} groups, effect size f = {f:.3f}.")
    elif task.startswith("Compare two proportions"):
        c1, c2 = st.columns(2)
        p1 = c1.number_input("Proportion in group 1 (e.g. control)", 0.0, 1.0, 0.10, 0.01, key="pw_p1")
        p2 = c2.number_input("Proportion in group 2", 0.0, 1.0, 0.30, 0.01, key="pw_p2")
        if p1 == p2:
            st.warning("The proportions must differ.")
            return
        fn, kw, unit = P.proportions, dict(p1=p1, p2=p2, alpha=alpha), "per group"
    else:
        r = st.number_input("Correlation to detect (r)", 0.01, 0.99, 0.30, 0.05, key="pw_r")
        fn, kw, unit = P.correlation, dict(r=r, alpha=alpha), "pairs of values"

    if find == "Sample size":
        need = fn(power=power, **kw)
        st.success(f"**{need} {unit}** are needed for a power of {power:.0%} at α = {alpha}.")
        top = max(10, int(need * 2))
    else:
        pw = fn(n=int(n), **kw)
        (st.success if pw >= 0.8 else st.warning)(f"With {int(n)} {unit} the power is **{pw:.1%}**"
                                                   + ("" if pw >= 0.8 else " — below the usual 80 %."))
        top = max(10, int(n * 2))
    ns = np.unique(np.linspace(2 if fn is not P.correlation else 4, top, 40).astype(int))
    pw = P.curve(fn, ns, **kw)
    fig = go.Figure(go.Scatter(x=ns, y=np.array(pw) * 100, mode="lines+markers", line=dict(color="#1f6f8b")))
    fig.add_hline(y=80, line_dash="dot", annotation_text="80 %")
    fig.update_layout(title="Power against sample size", xaxis_title=f"Sample size ({unit})",
                      yaxis_title="Power (%)", yaxis_range=[0, 100], height=400)
    show_fig(fig, key="pw_curve")
    download_df(pd.DataFrame({"n": ns, "Power": pw}), "power_curve")
    st.caption("Power = the chance of a significant result if the effect is really this large. Calculations as "
               "G*Power (statsmodels); correlation by Fisher's z. Base the SD on earlier data or a pilot study.")


def _special(task, alpha, c2, c3):
    if task.startswith("NOEC"):
        st.caption("The minimum detectable difference (MDD) is the smallest effect (in % of the control) a Dunnett "
                   "test would find with this design. OECD (2006) recommends reporting it with every NOEC; a NOEC "
                   "is only meaningful when the MDD is small (e.g. < 20–30 %).")
        c1, c2_, c3_ = st.columns(3)
        k = c1.number_input("Treatments (concentrations, without control)", 1, 20, 5, key="pw_m_k")
        n = c2_.number_input("Replicates per treatment and control", 2, 50, 4, key="pw_m_n")
        cv = c3_.number_input("CV of the control (%)", 0.5, 100.0, 10.0, 0.5, key="pw_m_cv",
                              help="From earlier tests of the same type.")
        power = c2.number_input("Power", 0.5, 0.95, 0.5, 0.05, key="pw_m_power",
                                help="0.5 gives the MDD as defined by OECD (2006); 0.8 the effect detected 80 % "
                                     "of the time.")
        target = c3.number_input("Target MDD (%)", 1.0, 100.0, 20.0, 1.0, key="pw_m_target")
        m = P.mdd(int(n), int(k), cv, alpha, power)
        need = P.reps_for_mdd(target, int(k), cv, alpha, power)
        st.success(f"MDD with {int(n)} replicates: **{m:.1f} % of the control**. "
                   + (f"For an MDD ≤ {target:g} %: **{need} replicates** per treatment and control." if need else
                      f"An MDD ≤ {target:g} % needs more than 50 replicates — reduce the variability."))
        rows = [{"Replicates": r, "MDD (%)": P.mdd(r, int(k), cv, alpha, power)} for r in range(2, 13)]
        tab = pd.DataFrame(rows)
        fig = go.Figure(go.Scatter(x=tab["Replicates"], y=tab["MDD (%)"], mode="lines+markers"))
        fig.add_hline(y=target, line_dash="dot", annotation_text=f"target {target:g} %")
        fig.update_layout(title="MDD against replicates", xaxis_title="Replicates per group",
                          yaxis_title="MDD (% of control)", height=380)
        show_fig(fig, key="pw_mdd")
        download_df(tab, "mdd_by_replicates")
        return
    st.caption("Simulates the planned test many times (control = 100, response falling to 0, normal residual "
               "variation) and fits each with the dose-response model, to see how precise the EC50 will be. A "
               "ratio of the 95 % limits ≤ 2 is a precise EC50; > 4 is poor.")
    c1, c2_, c3_ = st.columns(3)
    concs = c1.text_input("Planned concentrations (without control)", "1, 2, 4, 8, 16, 32", key="pw_e_conc")
    n = c2_.number_input("Replicates per concentration", 1, 20, 3, key="pw_e_n")
    nc = c3_.number_input("Control replicates", 1, 30, 3, key="pw_e_nc")
    c1, c2_, c3_ = st.columns(3)
    ec50 = c1.number_input("Expected EC50", 0.0001, 1e9, 8.0, key="pw_e_ec50")
    slope = c2_.number_input("Expected slope (Hill)", 0.3, 10.0, 2.0, 0.1, key="pw_e_slope")
    cv = c3_.number_input("Residual SD (% of control)", 0.5, 50.0, 8.0, 0.5, key="pw_e_cv")
    nsim = st.select_slider("Simulations", [100, 200, 500, 1000], 200, key="pw_e_sim")
    try:
        cs = [float(v) for v in concs.replace(";", ",").split(",") if v.strip()]
    except ValueError:
        st.warning("Concentrations: numbers separated by commas.")
        return
    if st.button("▶️ Simulate", type="primary", key="pw_e_go"):
        bar = st.progress(0.0, text="Simulating…")
        res = P.ec50_precision(cs, int(n), ec50, slope, cv, int(nc), n_sim=int(nsim),
                               progress=lambda f: bar.progress(f, text="Simulating…"), alpha=alpha)
        bar.empty()
        st.session_state["pw_e_res"] = res
    res = st.session_state.get("pw_e_res")
    if res:
        tab = P.table_of(res)
        st.dataframe(tab.style.format({"Value": "{:.3g}"}), hide_index=True)
        download_df(tab, "ec50_precision")
        if cs and not (min(cs) < ec50 < max(cs)):
            st.warning("The expected EC50 is outside the planned range: add concentrations around it.")
