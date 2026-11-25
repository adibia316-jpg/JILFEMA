"""🧮 Mixed models & GLMs: repeated measures and grouped data (random flasks, plates, subjects, sites), and
generalised linear models for counts, proportions and skewed positive data."""

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from scipy import stats

from jilfema import models as M
from jilfema.common import download_df, numeric_cols, show_fig

KINDS = ["Mixed model (repeated measures, random groups)", "GLM (counts, proportions, skewed data)"]


def render(df):
    st.header("Mixed models & GLMs")
    kind = st.selectbox("Model", KINDS, key="mm_kind")
    if df is None or df.empty:
        st.info("Load data in the sidebar. Examples: *Algal growth, repeated measures* (mixed model) and "
                "*Invertebrate counts* (GLM).")
        return
    if kind.startswith("Mixed"):
        mixed_page(df)
    else:
        glm_page(df)


def _response_index(num):
    """Default response: the last numeric column that does not look like time, dose or a count of trials."""
    import re
    good = [i for i, c in enumerate(num) if not re.search(r"day|time|hour|week|date|conc|dose|area|total|trial|^n$",
                                                         str(c), re.I)]
    return good[-1] if good else len(num) - 1


def _fixed(df, response, key):
    cols = [c for c in df.columns if c != response]
    fixed = st.multiselect("Fixed effects (what you want to test)", cols, key=f"{key}_fixed")
    text = [c for c in fixed if not pd.api.types.is_numeric_dtype(df[c])]
    coded = st.multiselect("Numeric columns that are really categories (e.g. treatment coded 1, 2, 3)",
                           [c for c in fixed if c not in text], key=f"{key}_cat")
    cats = text + list(coded)
    if text:
        st.caption("Categorical: " + ", ".join(map(str, cats)) + " (the first level is the reference).")
    inter = st.checkbox("Include interactions between the fixed effects", key=f"{key}_inter")
    return fixed, cats, inter


def _diagnostics(fitted, resid, key):
    c1, c2 = st.columns(2)
    fig = go.Figure(go.Scatter(x=fitted, y=resid, mode="markers", marker=dict(color="#1f6f8b", opacity=0.6)))
    fig.add_hline(y=0, line_dash="dot")
    fig.update_layout(title="Residuals vs fitted", xaxis_title="Fitted", yaxis_title="Residual", height=340)
    with c1:
        show_fig(fig, key=f"{key}_rf")
    osm, osr = stats.probplot(np.asarray(resid), dist="norm")[0]
    fig = go.Figure(go.Scatter(x=osm, y=osr, mode="markers", marker=dict(color="#1f6f8b", opacity=0.6)))
    lo, hi = float(np.min(osm)), float(np.max(osm))
    sd = float(np.std(resid, ddof=1))
    fig.add_scatter(x=[lo, hi], y=[lo * sd + np.mean(resid), hi * sd + np.mean(resid)], mode="lines",
                    line=dict(color="#d1495b"), showlegend=False)
    fig.update_layout(title="Normal Q-Q plot of residuals", xaxis_title="Normal quantile", yaxis_title="Residual",
                      height=340, showlegend=False)
    with c2:
        show_fig(fig, key=f"{key}_qq")


def mixed_page(df):
    st.caption("For measurements that belong together: the same flask, plate, animal or site measured several times, "
               "or replicates in batches. A **random effect** for the group accounts for this, so the tests of the "
               "treatments account for within-group correlation. The fit uses REML; fixed-effect inference remains asymptotic.")
    num = numeric_cols(df)
    c1, c2 = st.columns(2)
    response = c1.selectbox("Response", num, index=_response_index(num), key="mm_y")
    opts = [c for c in df.columns if c != response]
    named = [c for c in opts if any(w in str(c).lower() for w in
                                    ("flask", "plate", "subject", "animal", "pig", "site", "batch", "replicate",
                                     "tank", "pot", "id", "individual", "block", "run"))]
    texts = sorted([c for c in opts if c not in num], key=lambda c: -df[c].nunique())
    default = (named or texts or opts)[0]
    group = c2.selectbox("Random group (flask, plate, subject, site, batch)", opts, index=opts.index(default),
                         key="mm_group")
    fixed, cats, inter = _fixed(df[[c for c in df.columns if c != group]], response, "mm")
    cont = [f for f in fixed if f not in cats]
    slope = st.selectbox("Random slope (optional): lets each group have its own slope for", ["(none)"] + cont,
                         key="mm_slope")
    if not fixed:
        st.info("Choose at least one fixed effect (e.g. Treatment and Day).")
        return
    try:
        res, info, fe, var = M.mixed(df, response, fixed, group, cats, inter,
                                     None if slope == "(none)" else slope)
    except Exception as e:  # noqa: BLE001
        st.error(f"Could not fit: {e}")
        return
    groups_used = len(res.model.group_labels)
    st.caption("Fixed-effect inference uses asymptotic Wald z-tests. Satterthwaite/Kenward–Roger "
               "degrees of freedom are not implemented; coefficient agreement with lme4 does not establish small-sample p-value agreement.")
    if groups_used < 6:
        st.warning(f"Only {groups_used} independent random groups: Wald p-values and confidence intervals may be optimistic. "
                   "Use a justified small-sample or cluster-bootstrap analysis before confirmatory claims.")
    st.markdown("**Fixed effects**")
    st.dataframe(fe.style.format({c: "{:.4g}" for c in fe.columns if c != "Term"}), hide_index=True)
    download_df(fe, "mixed_model_fixed_effects")
    st.markdown("**Random effects (variance components)**")
    st.dataframe(var.style.format({"Variance": "{:.4g}", "SD": "{:.4g}"}, na_rep="—"), hide_index=True)
    st.write(", ".join(f"{k}: **{v:.3g}**" if isinstance(v, float) else f"{k}: **{v}**" for k, v in info.items()
                       if k != "Note"))
    if info.get("Note"):
        st.warning(info["Note"])
    if st.checkbox("Test whether the random group is needed (likelihood-ratio test)", key="mm_lr"):
        lr, p = M.lr_test_random(df, response, fixed, group, cats, inter)
        st.write(f"LR = {lr:.2f}, p = {p:.4g} (boundary-corrected). "
                 + ("The groups differ: keep the random effect." if p < 0.05 else
                    "No clear group effect; an ordinary regression gives similar results."))
    with st.expander("Fixed-effect bootstrap test · Gaussian mixed model"):
        from jilfema.mixed_inference import design_info, fixed_term_bootstrap
        terms = [t for t in design_info(res).term_names if t != "Intercept"]
        term = st.selectbox("Fixed-effect term to test jointly", terms, key="mm_boot_term")
        repetitions = st.number_input("Bootstrap repetitions", 99, 999, 199, step=100, key="mm_boot_n")
        st.caption("Fits both models by ML, simulates under the reduced model, and preserves the random structure. "
                   "This is a parametric Gaussian-model test, not Kenward–Roger/Satterthwaite inference. "
                   "Few independent groups, model misspecification and boundary fits remain limitations. "
                   "Runs locally and may take several minutes. Failed replicates suppress the p-value.")
        import hashlib
        signature = hashlib.sha256(pd.util.hash_pandas_object(df, index=True).values.tobytes() +
                                   repr((response, fixed, group, cats, inter, slope, term, repetitions)).encode()).hexdigest()
        if st.session_state.get("mm_boot_signature") != signature:
            st.session_state.pop("mm_boot_result", None)
        if st.button("Run fixed-effect bootstrap", key="mm_boot_go"):
            try:
                with st.spinner("Fitting simulated reduced and full models…"):
                    result, draws = fixed_term_bootstrap(res, term, int(repetitions))
                from jilfema.modules.validation_tools import remember_reference
                remember_reference("parambootstrap", "statsmodels")
                st.session_state["mm_boot_result"] = (result, draws)
                st.session_state["mm_boot_signature"] = signature
            except ValueError as exc:
                st.error(str(exc))
        saved = st.session_state.get("mm_boot_result")
        if saved is not None:
            result, draws = saved
            st.dataframe(pd.DataFrame([result]), hide_index=True)
            if result["Failed repetitions"]:
                st.warning("At least one simulated fit failed; no bootstrap p-value is reported. Review the design/model.")
            download_df(pd.DataFrame([result]), "mixed_bootstrap_test")
            download_df(pd.DataFrame({"Simulated null LR": draws}), "mixed_bootstrap_distribution")
    _diagnostics(res.fittedvalues, res.resid, "mm")
    if cont:
        x = cont[0]
        d = df[[response, x, group] + cats].dropna()
        fig = px.line(d.sort_values(x), x=x, y=response, line_group=group,
                      color=cats[0] if cats else None, markers=True,
                      title=f"{response} against {x}, one line per {group}")
        fig.update_traces(opacity=0.7)
        show_fig(fig, key="mm_spaghetti")
    st.caption("ICC: share of the variation that lies between groups — the larger it is, the more it matters to "
               "model the groups. p-values of fixed effects use the normal approximation (as statsmodels); with few "
               "groups their uncertainty can be substantial.")


def glm_page(df):
    st.caption("For responses that are not normal: **counts** (organisms, colonies, cells — Poisson or negative "
               "binomial), **proportions** (dead/total, positive/tested — binomial), **positive skewed values** "
               "(concentrations, times — Gamma). Coefficients are on the link scale; exp() gives rate ratios "
               "(log link) or odds ratios (logit). Results agree with R glm.")
    num = numeric_cols(df)
    c1, c2 = st.columns(2)
    family = c1.selectbox("Distribution", list(M.FAMILIES), key="glm_family")
    response = c2.selectbox("Response" + (" (successes, or 0/1)" if family.startswith("Binomial") else ""),
                            num, index=_response_index(num), key="glm_y")
    trials = offset = None
    if family.startswith("Binomial"):
        t = st.selectbox("Number of trials (total), if the response is a count of successes",
                         ["(response is 0/1)"] + [c for c in num if c != response], key="glm_trials")
        trials = None if t.startswith("(") else t
    elif family.startswith(("Poisson", "Negative")):
        o = st.selectbox("Exposure / effort (offset: area, volume, time) — optional",
                         ["(none)"] + [c for c in num if c != response], key="glm_offset")
        offset = None if o == "(none)" else o
    excluded = {response, trials, offset}
    fixed, cats, inter = _fixed(df[[c for c in df.columns if c not in excluded]], response, "glm")
    if not fixed:
        st.info("Choose at least one fixed effect.")
        return
    try:
        res, info = M.glm(df, response, fixed, family, cats, inter, trials, offset)
    except Exception as e:  # noqa: BLE001
        st.error(f"Could not fit: {e}")
        return
    link = M.FAMILIES[family][1]
    tab = M.coef_table(res, exp=link in ("log", "logit"))
    st.dataframe(tab.style.format({c: "{:.4g}" for c in tab.columns if c != "Term"}), hide_index=True)
    download_df(tab, "glm_coefficients")
    if link in ("log", "logit"):
        st.caption("exp(Estimate): " + ("rate ratio — e.g. 0.6 means 40 % fewer per unit of effort"
                                        if link == "log" else "odds ratio") + " compared with the reference level.")
    st.write(", ".join(f"{k}: **{v:.4g}**" if isinstance(v, float) else f"{k}: **{v}**" for k, v in info.items()
                       if k != "Note"))
    if info.get("Note"):
        st.warning(info["Note"])
    _diagnostics(res.fittedvalues, res.resid_pearson, "glm")
    st.caption("Residuals shown are Pearson residuals. A dispersion (χ²/df) much above 1 for Poisson or binomial "
               "data means more variation than the model allows.")
