"""Advanced DoE tabs: multi-response desirability, design space (MODR), robustness tests and mixture designs."""

import itertools

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import statsmodels.formula.api as smf
import streamlit as st
from scipy import optimize, stats
from scipy.stats import qmc

from jilfema.common import download_df, need, numeric_cols, show_fig
from jilfema.doe_model import (ORDERS, design_matrix, dong_critical, fit, hierarchical_backward,
                                posterior_draws, predicted_r2)
from jilfema.modules.doe import default_order, factor_inputs, fit_checked, grid_frame, prepare

GOALS = ["Maximise", "Minimise", "Target", "In range", "Ignore"]


# ---------------------------------------------------------------- shared

def fit_models(d, coding, data, extra, responses, key):
    orders = ORDERS[:2] + ([ORDERS[2]] if any(coding.n_levels[f] >= 3 for f in coding.num) else [])
    probe = data.assign(y=d[responses[0]].to_numpy(float))
    c1, c2 = st.columns([2, 1])
    order = c1.radio("Model for every response", orders, index=default_order(probe, extra, coding, orders),
                     horizontal=True, key=f"{key}_o",
                     help="Defaults to the most detailed model this design can estimate.")
    auto = c2.checkbox("Automatic model reduction", value=True, key=f"{key}_a",
                       help="Hierarchical backward elimination (p > 0.10) for each response separately.")
    models, rows = {}, []
    for r in responses:
        dr = data.assign(y=d[r].to_numpy(float))
        terms = coding.terms(order)
        model = fit_checked(dr, terms, extra)
        if model is None:
            return None
        if auto and model.df_resid > 0:
            terms, _ = hierarchical_backward(dr, "y", terms, 0.10, extra)
            model = fit(dr, "y", terms, extra)
        models[r] = model
        sat = model.df_resid == 0
        rows.append({"Response": r, "Terms": ", ".join(coding.pretty(t) for t in terms),
                     "R²": model.rsquared, "Adj. R²": np.nan if sat else model.rsquared_adj,
                     "Pred. R²": np.nan if sat else predicted_r2(model),
                     "Model p": np.nan if sat else model.f_pvalue})
    st.dataframe(pd.DataFrame(rows).set_index("Response").style.format(precision=4))
    download_df(pd.DataFrame(rows).set_index("Response"), "response_models")
    return models


def block_level(data, extra):
    return sorted(data["BLK"].unique())[0] if extra else None


def candidate_points(coding, n=3000, seed=0):
    """Latin-hypercube candidates in the coded box, crossed with every categorical level combination."""
    combos = list(itertools.product(*[coding.levels[f] for f in coding.cat])) or [()]
    k = len(coding.num)
    pts = qmc.LatinHypercube(d=k, seed=seed).random(max(n // len(combos), 200)) * 2 - 1 if k else np.zeros((1, 0))
    frames = []
    for combo in combos[:50]:
        s = {f: pts[:, i] for i, f in enumerate(coding.num)}
        s.update({f: np.full(len(pts), lvl, dtype=object) for f, lvl in zip(coding.cat, combo)})
        frames.append(s)
    return frames


def desirability(y, goal, lo, tgt, hi, s):
    y = np.asarray(y, float)
    if goal == "Maximise":
        return np.clip((y - lo) / (hi - lo), 0, 1) ** s
    if goal == "Minimise":
        return np.clip((hi - y) / (hi - lo), 0, 1) ** s
    if goal == "Target":
        left = np.clip((y - lo) / (tgt - lo), 0, 1) ** s if tgt > lo else (y >= lo).astype(float)
        right = np.clip((hi - y) / (hi - tgt), 0, 1) ** s if hi > tgt else (y <= hi).astype(float)
        return np.where(y <= tgt, left, right)
    if goal == "In range":
        return ((y >= lo) & (y <= hi)).astype(float)
    return np.ones_like(y)


# ---------------------------------------------------------------- multi-response

def guess_goal(name):
    low = name.lower()
    return "Minimise" if any(w in low for w in ("time", "impurit", "cost", "tailing", "rsd", "error", "loss")) \
        else "Maximise"


def goal_inputs(d, responses):
    rows = []
    for r in responses:
        c = st.columns([1.6, 1.4, 1.2, 1.2, 1.2, 0.9, 0.9])
        c[0].markdown(f"<div style='padding-top:2rem'><b>{r}</b></div>", unsafe_allow_html=True)
        goal = c[1].selectbox("Goal", GOALS, index=GOALS.index(guess_goal(r)), key=f"g_{r}")
        lo = c[2].number_input("Lower", value=float(d[r].min()), format="%.4f", key=f"gl_{r}")
        tgt = c[3].number_input("Target", value=float(d[r].mean()), format="%.4f", key=f"gt_{r}",
                                disabled=goal != "Target")
        hi = c[4].number_input("Upper", value=float(d[r].max()), format="%.4f", key=f"gu_{r}")
        w = c[5].number_input("Weight", 0.1, 10.0, 1.0, 0.1, key=f"gw_{r}")
        imp = c[6].number_input("Importance", 1, 5, 3, key=f"gi_{r}")
        rows.append({"Response": r, "Goal": goal, "Lower": lo, "Target": tgt, "Upper": hi, "Weight": w,
                     "Importance": imp})
    return pd.DataFrame(rows)


def criteria_inputs(d, responses):
    kinds = ["No limit", "≥ lower limit", "≤ upper limit", "Between limits"]
    rows = []
    for r in responses:
        c = st.columns([1.6, 1.6, 1.4, 1.4])
        c[0].markdown(f"<div style='padding-top:2rem'><b>{r}</b></div>", unsafe_allow_html=True)
        kind = c[1].selectbox("Criterion", kinds, key=f"ck_{r}")
        lo = c[2].number_input("Lower limit", value=float(d[r].median()), format="%.4f", key=f"cl_{r}",
                               disabled=kind not in (kinds[1], kinds[3]))
        hi = c[3].number_input("Upper limit", value=float(d[r].median()), format="%.4f", key=f"cu_{r}",
                               disabled=kind not in (kinds[2], kinds[3]))
        rows.append({"Response": r, "Lower limit": lo if kind in (kinds[1], kinds[3]) else np.nan,
                     "Upper limit": hi if kind in (kinds[2], kinds[3]) else np.nan})
    return pd.DataFrame(rows)


def multi_response(df):
    st.caption("Optimise several responses at once with Derringer–Suich desirability functions: each response "
               "is scaled to 0 (unacceptable) … 1 (ideal) and combined into one overall desirability D "
               "(weighted geometric mean).")
    if not need(df, 2):
        return
    picked = factor_inputs(df, "mr", multi_response=True)
    if picked is None:
        return
    factors, responses, as_cat, block = picked
    if not responses:
        return
    d, coding, data, extra = prepare(df, factors, responses, as_cat, block)
    models = fit_models(d, coding, data, extra, responses, "mr")
    if not models:
        return
    blk = block_level(data, extra)

    st.markdown("**Goals.** For *Maximise*, results at or above *Upper* are ideal and below *Lower* "
                "unacceptable (the reverse for *Minimise*). *Weight* shapes the curve (1 = linear, > 1 = stricter); "
                "*Importance* (1–5) sets how much the response counts in D.")
    goals = goal_inputs(d, responses)
    active = goals[goals.Goal != "Ignore"]
    if active.empty:
        st.info("Set a goal for at least one response.")
        return
    bad = active[(active.Upper <= active.Lower)]
    if len(bad):
        st.error("Upper must be greater than Lower for: " + ", ".join(bad.Response))
        return

    def evaluate(settings):
        g = grid_frame(coding, settings, blk)
        preds = {r: models[r].predict(g).to_numpy() for r in responses}
        ds = {row.Response: desirability(preds[row.Response], row.Goal, row.Lower, row.Target, row.Upper, row.Weight)
              for row in active.itertuples()}
        w = np.array([row.Importance for row in active.itertuples()], float)
        stack = np.vstack([ds[r] for r in active.Response])
        with np.errstate(divide="ignore"):
            D = np.exp(np.sum(w[:, None] * np.log(stack), axis=0) / w.sum())
        return D, preds, ds

    best_D, best = -1.0, None
    for frame in candidate_points(coding):
        D, _, _ = evaluate(frame)
        i = int(np.argmax(D))
        if D[i] > best_D:
            best_D, best = D[i], {f: (v[i] if f in coding.cat else float(v[i])) for f, v in frame.items()}
    if coding.num and best_D > 0:
        fixed = {f: best[f] for f in coding.cat}

        def neg(v):
            return -evaluate({**fixed, **{f: np.array([x]) for f, x in zip(coding.num, v)}})[0][0]

        res = optimize.minimize(neg, [best[f] for f in coding.num], method="Powell", bounds=[(-1, 1)] * len(coding.num))
        if -res.fun >= best_D:
            best_D, best = -res.fun, {**fixed, **dict(zip(coding.num, res.x))}

    st.subheader("Best compromise")
    single = {f: (np.array([v]) if f in coding.num else np.array([v], dtype=object)) for f, v in best.items()}
    D, preds, ds = evaluate(single)
    m = st.columns(3)
    m[0].metric("Overall desirability D", f"{D[0]:.3f}")
    if D[0] == 0:
        st.error("No setting satisfies all goals at once (D = 0). Relax the limits of the most restrictive response.")
    setting = pd.DataFrame({"Factor": factors, "Setting": [f"{coding.to_actual(f, best[f]):.4g}" if f in coding.num
                                                          else best[f] for f in factors]})
    resp_tab = pd.DataFrame({"Response": responses, "Predicted": [preds[r][0] for r in responses],
                             "Desirability d": [ds[r][0] if r in ds else np.nan for r in responses]})
    c1, c2 = st.columns(2)
    c1.dataframe(setting, hide_index=True)
    c2.dataframe(resp_tab.style.format(precision=4), hide_index=True)
    download_df(setting, "desirability_settings")
    download_df(resp_tab, "desirability_predictions")

    num = coding.num
    if len(num) >= 2:
        st.subheader("Desirability map")
        c1, c2 = st.columns(2)
        fa = c1.selectbox("X-axis factor", num, key="mr_fa")
        fb = c2.selectbox("Y-axis factor", [f for f in num if f != fa], key="mr_fb")
        g = np.linspace(-1, 1, 60)
        ga, gb = np.meshgrid(g, g)
        settings = {f: (np.full(ga.size, best[f]) if f in coding.num else np.full(ga.size, best[f], dtype=object))
                    for f in factors}
        settings[fa], settings[fb] = ga.ravel(), gb.ravel()
        Dg, pg, _ = evaluate(settings)
        xa, xb = coding.to_actual(fa, g), coding.to_actual(fb, g)
        fig = go.Figure(go.Contour(x=xa, y=xb, z=Dg.reshape(ga.shape), colorscale="RdYlGn", zmin=0, zmax=1,
                                   contours=dict(showlabels=True), colorbar=dict(title="D")))
        for i, row in enumerate(active.itertuples()):
            z = pg[row.Response].reshape(ga.shape)
            for lim in {row.Lower, row.Upper}:
                fig.add_trace(go.Contour(x=xa, y=xb, z=z, showscale=False, contours=dict(
                    start=lim, end=lim, size=1, coloring="none", showlabels=True), line=dict(
                    width=2, dash="dash", color=px.colors.qualitative.Dark2[i % 8]), name=f"{row.Response} = {lim:.3g}",
                    showlegend=True))
        fig.add_scatter(x=[coding.to_actual(fa, best[fa])], y=[coding.to_actual(fb, best[fb])], mode="markers",
                        marker=dict(symbol="star", size=16, color="black"), name="Optimum")
        fig.update_layout(title="Overall desirability (other factors at the optimum)", xaxis_title=fa, yaxis_title=fb,
                          height=600, legend=dict(orientation="h", y=-0.18))
        show_fig(fig)
        st.caption("Green = good compromise. Dashed lines mark each response's lower/upper limits "
                   "(an overlay plot of the acceptable region).")
    st.caption("Verify the optimum experimentally before adopting it.")


# ---------------------------------------------------------------- design space

def design_space(df):
    st.caption("Analytical Quality by Design (ICH Q14): the Method Operable Design Region (MODR) is the region "
               "where the method meets its acceptance criteria with a stated probability. JILFEMA estimates "
               "this probability by Monte Carlo simulation from the fitted models, including the uncertainty "
               "of the coefficients and the experimental error (Bayesian posterior predictive).")
    if not need(df, 2):
        return
    picked = factor_inputs(df, "ds", multi_response=True)
    if picked is None:
        return
    factors, responses, as_cat, block = picked
    if not responses:
        return
    d, coding, data, extra = prepare(df, factors, responses, as_cat, block)
    if len(coding.num) < 2:
        st.info("A design-space map needs at least two numeric factors.")
        return
    models = fit_models(d, coding, data, extra, responses, "ds")
    if not models:
        return
    if any(m.df_resid < 2 for m in models.values()):
        st.error("Each model needs at least 2 residual degrees of freedom to estimate uncertainty. "
                 "Simplify the model or add runs.")
        return

    st.markdown("**Acceptance criteria** (e.g. resolution ≥ 1.5, run time ≤ 10 min):")
    crit = criteria_inputs(d, responses)
    if crit[["Lower limit", "Upper limit"]].isna().all().all():
        st.info("Enter at least one acceptance limit.")
        return

    c1, c2, c3, c4 = st.columns(4)
    fa = c1.selectbox("X-axis factor", coding.num, key="ds_fa")
    fb = c2.selectbox("Y-axis factor", [f for f in coding.num if f != fa], key="ds_fb")
    pi = c3.slider("Required probability π", 0.50, 0.99, 0.90, 0.01)
    n_sim = c4.selectbox("Simulations", [1000, 2000, 5000], index=1)
    held = {}
    others = [f for f in factors if f not in (fa, fb)]
    if others:
        cols = st.columns(min(4, len(others)))
        for i, f in enumerate(others):
            box = cols[i % len(cols)]
            held[f] = (box.selectbox(f, coding.levels[f], key=f"ds_h_{f}") if f in coding.cat
                       else box.slider(f"{f} (coded)", -1.0, 1.0, 0.0, 0.1, key=f"ds_h_{f}"))

    ng = 41
    g = np.linspace(-1, 1, ng)
    ga, gb = np.meshgrid(g, g)
    settings = {**held, fa: ga.ravel(), fb: gb.ravel()}
    frame = grid_frame(coding, settings, block_level(data, extra))
    rng = np.random.default_rng(1)
    ok = np.ones((ng * ng, n_sim), bool)
    ok_mean = np.ones(ng * ng, bool)
    for _, row in crit.iterrows():
        lo, hi = row["Lower limit"], row["Upper limit"]
        if pd.isna(lo) and pd.isna(hi):
            continue
        model = models[row["Response"]]
        Xg = design_matrix(model, frame)
        beta, sigma = posterior_draws(model, n_sim, rng)
        sims = Xg @ beta + rng.standard_normal((len(Xg), n_sim)) * sigma
        mean = Xg @ model.params.to_numpy()
        if not pd.isna(lo):
            ok &= sims >= lo
            ok_mean &= mean >= lo
        if not pd.isna(hi):
            ok &= sims <= hi
            ok_mean &= mean <= hi
    P = ok.mean(axis=1).reshape(ga.shape)
    xa, xb = coding.to_actual(fa, g), coding.to_actual(fb, g)

    fig = go.Figure(go.Contour(x=xa, y=xb, z=P, colorscale="RdYlGn", zmin=0, zmax=1,
                               contours=dict(start=0, end=1, size=0.1), colorbar=dict(title="P(success)")))
    fig.add_trace(go.Contour(x=xa, y=xb, z=P, showscale=False, contours=dict(start=pi, end=pi, size=1,
                             coloring="none"), line=dict(width=3, color="black"), name=f"MODR boundary (π = {pi})",
                             showlegend=True))
    fig.add_trace(go.Contour(x=xa, y=xb, z=ok_mean.reshape(ga.shape).astype(float), showscale=False,
                             contours=dict(start=0.5, end=0.5, size=1, coloring="none"),
                             line=dict(width=2, dash="dot", color="blue"), name="Mean-response limits",
                             showlegend=True))
    fig.add_scatter(x=d[fa], y=d[fb], mode="markers", marker=dict(color="white", line=dict(width=1)), name="Runs")

    inside = P >= pi
    if inside.any():
        # working point: highest probability, then the one deepest inside the region
        from scipy.ndimage import distance_transform_edt
        depth = distance_transform_edt(np.pad(inside, 1))[1:-1, 1:-1]
        score = P + 1e-3 * depth
        i, j = np.unravel_index(np.argmax(score), P.shape)
        h = 0
        while (i - h - 1 >= 0 and j - h - 1 >= 0 and i + h + 1 < ng and j + h + 1 < ng
               and inside[i - h - 1:i + h + 2, j - h - 1:j + h + 2].all()):
            h += 1
        fig.add_scatter(x=[xa[j]], y=[xb[i]], mode="markers", marker=dict(symbol="star", size=16, color="black"),
                        name="Working point")
        if h:
            fig.add_shape(type="rect", x0=xa[j - h], x1=xa[j + h], y0=xb[i - h], y1=xb[i + h],
                          line=dict(color="black", width=2, dash="dash"))
    fig.update_layout(title="Probability of meeting all acceptance criteria", xaxis_title=fa, yaxis_title=fb,
                      height=600, legend=dict(orientation="h", y=-0.18))
    show_fig(fig)

    if not inside.any():
        st.error(f"No region reaches P ≥ {pi}. Highest probability found: {P.max():.2f}. Relax the criteria, "
                 "reduce experimental error, or explore a different factor range.")
        return
    m = st.columns(3)
    m[0].metric("MODR area (share of studied region)", f"{100 * inside.mean():.1f} %")
    m[1].metric("Probability at working point", f"{P[i, j]:.3f}")
    m[2].metric("Highest probability", f"{P.max():.3f}")
    rows = [{"Factor": fa, "Working point": xa[j], "Robust range low": xa[j - h], "Robust range high": xa[j + h]},
            {"Factor": fb, "Working point": xb[i], "Robust range low": xb[i - h], "Robust range high": xb[i + h]}]
    for f, v in held.items():
        rows.append({"Factor": f, "Working point": v if f in coding.cat else coding.to_actual(f, v)})
    tab = pd.DataFrame(rows)
    st.dataframe(tab.style.format(precision=4, na_rep=""), hide_index=True)
    download_df(tab, "modr_working_point")
    st.caption("The dashed rectangle is the largest square around the working point that lies entirely in the "
               "MODR: a candidate set of proven acceptable ranges for these two parameters (other factors held as "
               "shown). The dotted blue line shows where the *mean* predictions meet the limits — the MODR is "
               "smaller because it accounts for uncertainty. Responses are simulated independently.")


# ---------------------------------------------------------------- robustness

def robustness(df):
    st.caption("Robustness test (ICH Q2(R2) / Q14): small deliberate changes are made to method parameters, "
               "usually in a Plackett-Burman or fractional factorial design. Effects are compared with a critical "
               "effect estimated from dummy factors or from the negligible effects (Dong's algorithm).")
    if not need(df, 1):
        return
    skip = {"Run order", "Std order", "Block"}
    cols = [c for c in df.columns if c not in skip]
    two = [c for c in cols if df[c].nunique() in (2, 3) or str(c).lower().startswith("dummy")]
    dummy_guess = [c for c in two if str(c).lower().startswith("dummy")]
    factors = st.multiselect("Method parameters (factors)", two, default=[c for c in two if c not in dummy_guess][:8])
    dummies = st.multiselect("Dummy factors (optional)", [c for c in two if c not in factors], default=dummy_guess)
    resp_opts = [c for c in numeric_cols(df) if c not in factors + dummies and c not in skip]
    responses = st.multiselect("Responses (e.g. assay %, resolution, retention time)", resp_opts,
                               default=resp_opts[-1:])
    alpha = st.select_slider("Significance level α", [0.01, 0.05, 0.10], value=0.05, key="rb_alpha")
    if not factors or not responses:
        return

    def high_mask(col):
        s = df[col]
        if pd.api.types.is_numeric_dtype(s):
            return s == s.max(), s == s.min()
        lv = sorted(s.dropna().astype(str).unique())
        return s.astype(str) == lv[-1], s.astype(str) == lv[0]

    for r in responses:
        st.subheader(r)
        y = df[r]
        allf = factors + dummies
        eff = {}
        for f in allf:
            hi, lo = high_mask(f)
            eff[f] = y[hi].mean() - y[lo].mean()
        corner = np.ones(len(df), bool)
        for f in factors:
            hi, lo = high_mask(f)
            corner &= (hi | lo).to_numpy()
        nominal = y[~corner].mean() if (~corner).sum() else y.mean()
        E = np.array([eff[f] for f in factors])
        if dummies:
            Ed = np.array([eff[f] for f in dummies])
            se = np.sqrt(np.mean(Ed ** 2))
            ecrit = stats.t.ppf(1 - alpha / 2, len(Ed)) * se
            method = f"dummy factors (n = {len(Ed)})"
        else:
            ecrit, se = dong_critical(E, alpha)
            method = "Dong's algorithm"
        tab = pd.DataFrame({"Factor": factors, "Effect": E, "Effect % of nominal": 100 * E / nominal,
                            "Significant": np.where(np.abs(E) > ecrit, "Yes", "No")})
        nsi_lo, nsi_hi = [], []
        for f, e in zip(factors, E):
            if abs(e) > ecrit and pd.api.types.is_numeric_dtype(df[f]):
                lo_v, hi_v = df[f].min(), df[f].max()
                mid, half = (lo_v + hi_v) / 2, (hi_v - lo_v) / 2 * ecrit / abs(e)
                nsi_lo.append(mid - half)
                nsi_hi.append(mid + half)
            else:
                nsi_lo.append(np.nan)
                nsi_hi.append(np.nan)
        tab["Non-significant interval low"], tab["Non-significant interval high"] = nsi_lo, nsi_hi
        st.write(f"Nominal mean = {nominal:.4g}. Critical effect = **±{ecrit:.4g}** (from {method}, α = {alpha}).")
        st.dataframe(tab.style.format(precision=4, na_rep=""), hide_index=True)
        download_df(tab, f"robustness_{r}", key=f"dl_rb_{r}")
        sig = tab[tab.Significant == "Yes"].Factor.tolist()
        if sig:
            st.warning(f"{r} is sensitive to: {', '.join(sig)}. Control these parameters within the non-significant "
                       "interval, or define system-suitability limits from worst-case conditions.")
        else:
            st.success(f"The method is robust for {r}: no parameter has a significant effect.")

        absE = np.abs(np.r_[E, [eff[f] for f in dummies]])
        labels = factors + dummies
        order = np.argsort(absE)
        q = stats.norm.ppf(0.5 + 0.5 * (np.arange(1, len(absE) + 1) - 0.5) / len(absE))
        hn = pd.DataFrame({"Half-normal quantile": q, "|Effect|": absE[order], "Factor": np.array(labels)[order]})
        hn["Type"] = ["Dummy" if f in dummies else ("Significant" if a > ecrit else "Not significant")
                      for f, a in zip(hn.Factor, hn["|Effect|"])]
        c1, c2 = st.columns(2)
        with c1:
            fig = px.scatter(hn, x="Half-normal quantile", y="|Effect|", text="Factor", color="Type",
                             color_discrete_map={"Significant": "#d1495b", "Not significant": "#1f6f8b",
                                                 "Dummy": "#8d99ae"}, title="Half-normal plot of effects")
            fig.add_hline(y=ecrit, line_dash="dash", annotation_text="critical effect")
            fig.update_traces(textposition="middle right")
            show_fig(fig, key=f"hn_{r}")
        with c2:
            fig = px.bar(tab.sort_values("Effect"), x="Effect", y="Factor", orientation="h", color="Significant",
                         color_discrete_map={"Yes": "#d1495b", "No": "#8d99ae"}, title="Effects")
            for v in (-ecrit, ecrit):
                fig.add_vline(x=v, line_dash="dash")
            show_fig(fig, key=f"bar_{r}")


# ---------------------------------------------------------------- mixtures

def simplex_lattice(q, m):
    return np.array([np.array(c) / m for c in itertools.product(range(m + 1), repeat=q) if sum(c) == m])


def simplex_centroid(q):
    pts = []
    for size in range(1, q + 1):
        for subset in itertools.combinations(range(q), size):
            x = np.zeros(q)
            x[list(subset)] = 1 / size
            pts.append(x)
    return np.array(pts)


def mixture_create():
    c1, c2, c3 = st.columns(3)
    q = c1.number_input("Number of components", 2, 6, 3)
    kind = c2.selectbox("Design", ["Simplex centroid", "Simplex lattice"])
    deg = c3.number_input("Lattice degree", 2, 4, 2, disabled=kind != "Simplex lattice")
    comp = st.data_editor(pd.DataFrame({"Component": [f"Component {chr(65 + i)}" for i in range(q)],
                                        "Lower bound (fraction)": [0.0] * q}), hide_index=True, key=f"mix_{q}")
    c1, c2, c3, c4 = st.columns(4)
    axial = c1.checkbox("Add axial check blends", value=True,
                        help="Interior points that test the model's predictions inside the simplex.")
    cen_rep = c2.number_input("Extra centroid replicates", 0, 10, 2)
    total = c3.number_input("Total amount (e.g. 100 %, 10 mL)", value=100.0, min_value=0.0)
    randomize = c4.checkbox("Randomise", value=True, key="mix_rand")
    responses = st.text_input("Response column name(s), comma-separated", "Response", key="mix_resp")

    L = comp["Lower bound (fraction)"].to_numpy(float)
    if L.sum() >= 1:
        st.error("Lower bounds must add up to less than 1.")
        return
    z = simplex_lattice(q, int(deg)) if kind == "Simplex lattice" else simplex_centroid(q)
    if axial:
        ax = np.full((q, q), 1 / (2 * q))
        np.fill_diagonal(ax, (q + 1) / (2 * q))
        z = np.vstack([z, ax])
    if cen_rep:
        z = np.vstack([z, np.full((int(cen_rep), q), 1 / q)])
    if not any(np.allclose(r, 1 / q) for r in z):
        z = np.vstack([z, np.full((1, q), 1 / q)])  # always include the overall centroid
    x = L + (1 - L.sum()) * z  # L-pseudocomponents → real proportions
    names = comp["Component"].astype(str).tolist()
    out = pd.DataFrame(x.round(4), columns=names)
    for n in names:
        out[f"{n} amount"] = (out[n] * total).round(4)
    out.insert(0, "Std order", np.arange(1, len(out) + 1))
    if randomize:
        out = out.sample(frac=1)
    out.insert(0, "Run order", np.arange(1, len(out) + 1))
    out = out.reset_index(drop=True)
    for r in [s.strip() for s in responses.split(",") if s.strip()] or ["Response"]:
        out[r] = np.nan
    st.success(f"{len(out)} blends." + (" Lower bounds applied with L-pseudocomponents." if L.sum() else ""))
    st.dataframe(out, hide_index=True)
    download_df(out, "mixture_design", "Download design (CSV)")
    if st.button("Use as current data", key="mix_use"):
        st.session_state["df"] = out
        st.session_state["data_name"] = "Mixture design"
        st.session_state["data_version"] = st.session_state.get("data_version", 0) + 1
        st.rerun()
    if q == 3:
        fig = px.scatter_ternary(out, a=names[0], b=names[1], c=names[2], title="Design blends")
        fig.update_traces(marker=dict(size=10))
        show_fig(fig)


MIX_MODELS = ["Linear", "Quadratic", "Special cubic", "Full cubic"]


def scheffe_terms(vars_, model):
    t = list(vars_)
    pairs = list(itertools.combinations(vars_, 2))
    if model != "Linear":
        t += [f"{a}:{b}" for a, b in pairs]
    if model == "Full cubic":
        t += [f"I({a}*{b}*({a}-{b}))" for a, b in pairs]
    if model in ("Special cubic", "Full cubic"):
        t += [f"{a}:{b}:{c}" for a, b, c in itertools.combinations(vars_, 3)]
    return t


def mixture_analyse(df):
    if not need(df, 3):
        return
    num = [c for c in numeric_cols(df) if c not in ("Run order", "Std order") and not c.endswith(" amount")]
    comps = st.multiselect("Mixture components (proportions)", num, default=num[:3], key="mx_c")
    resp_opts = [c for c in numeric_cols(df) if c not in comps and c not in ("Run order", "Std order")
                 and not c.endswith(" amount")]
    if len(comps) < 2 or not resp_opts:
        st.info("Choose at least two component columns and a response.")
        return
    c1, c2 = st.columns(2)
    resp = c1.selectbox("Response", resp_opts, index=len(resp_opts) - 1, key="mx_r")
    model_name = c2.radio("Scheffé model", MIX_MODELS[:2] + (MIX_MODELS[2:] if len(comps) >= 3 else []),
                          index=1, horizontal=True)
    d = df[comps + [resp]].dropna()
    X = d[comps].to_numpy(float)
    sums = X.sum(axis=1)
    if not np.allclose(sums, sums[0], rtol=0.02):
        st.warning("Component rows do not add up to the same total; they are normalised to fractions.")
    X = X / sums[:, None]
    vars_ = [f"M{i}" for i in range(len(comps))]
    data = pd.DataFrame(X, columns=vars_)
    data["y"] = d[resp].to_numpy(float)
    terms = scheffe_terms(vars_, model_name)
    if len(terms) > len(data):
        st.error(f"The {model_name} model has {len(terms)} terms but there are only {len(data)} blends.")
        return
    model = smf.ols("y ~ " + " + ".join(terms) + " - 1", data=data).fit()
    if np.linalg.matrix_rank(model.model.exog) < len(terms):
        st.error("This design cannot estimate all terms of the chosen model. Choose a simpler model.")
        return

    def pretty(t):
        for i in reversed(range(len(comps))):
            t = t.replace(f"M{i}", comps[i])
        return t.replace(":", " × ").replace("I(", "").replace("*", "·")

    y = data.y.to_numpy()
    sst = np.sum((y - y.mean()) ** 2)
    r2 = 1 - model.ssr / sst
    n, p = len(y), len(terms)
    sat = model.df_resid == 0
    m = st.columns(4)
    m[0].metric("R²", f"{r2:.4f}")
    if not sat:
        h = model.get_influence().hat_matrix_diag
        press = np.sum((model.resid / (1 - h)) ** 2)
        m[1].metric("Adjusted R²", f"{1 - (1 - r2) * (n - 1) / (n - p):.4f}")
        m[2].metric("Predicted R²", f"{1 - press / sst:.4f}")
        m[3].metric("RMSE", f"{np.sqrt(model.mse_resid):.4g}")
    tab = pd.DataFrame({"Coefficient": model.params.to_numpy()}, index=[pretty(t) for t in model.params.index])
    if not sat:
        tab["Std. error"], tab["p-value"] = model.bse.to_numpy(), model.pvalues.to_numpy()
    st.dataframe(tab.style.format(precision=4))
    download_df(tab, "mixture_coefficients")
    st.caption("Scheffé models have no intercept: linear coefficients are the predicted response of each pure "
               "component (or pseudo-component); positive binary terms = synergism, negative = antagonism. "
               "R² is computed around the mean (centred).")

    def predict(P):
        return model.predict(pd.DataFrame(P, columns=vars_)).to_numpy()

    lo_b, hi_b = X.min(axis=0), X.max(axis=0)
    if len(comps) >= 3:
        c1, c2 = st.columns(2)
        with c1:
            sel = comps[:3]
            idx = [comps.index(c) for c in sel]
            step = 0.02
            pts = np.array([(a, b, 1 - a - b) for a in np.arange(0, 1 + 1e-9, step)
                            for b in np.arange(0, 1 - a + 1e-9, step)])
            if len(comps) > 3:
                rest = X.mean(axis=0)
                others = [i for i in range(len(comps)) if i not in idx]
                share = 1 - rest[others].sum()
                P = np.zeros((len(pts), len(comps)))
                P[:, idx] = pts * share
                P[:, others] = rest[others]
                title = f"Predicted {resp} (other components at their mean)"
            else:
                P = pts
                title = f"Predicted {resp}"
            z = predict(P)
            fig = go.Figure(go.Scatterternary(a=P[:, idx[0]], b=P[:, idx[1]], c=P[:, idx[2]], mode="markers",
                                              marker=dict(color=z, colorscale="Viridis", size=7, symbol="hexagon",
                                                          colorbar=dict(title=resp)),
                                              hovertemplate="%{marker.color:.4g}<extra></extra>", showlegend=False))
            fig.add_trace(go.Scatterternary(a=X[:, idx[0]], b=X[:, idx[1]], c=X[:, idx[2]], mode="markers",
                                            marker=dict(color="white", size=8, line=dict(width=1, color="black")),
                                            name="Blends"))
            fig.update_layout(title=title, ternary=dict(aaxis_title=sel[0], baxis_title=sel[1], caxis_title=sel[2]),
                              legend=dict(orientation="h", y=-0.12), margin=dict(l=70, r=40))
            show_fig(fig)
        with c2:
            ref = X.mean(axis=0)
            fig = go.Figure()
            for i, c in enumerate(comps):
                t = np.linspace(0, 1, 60)
                P = np.empty((len(t), len(comps)))
                for k_, tv in enumerate(t):
                    rest = np.delete(ref, i)
                    P[k_] = np.insert(rest / rest.sum() * (1 - tv) if rest.sum() else rest, i, tv)
                fig.add_scatter(x=t - ref[i], y=predict(P), mode="lines", name=c)
            fig.update_layout(title="Cox trace plot", xaxis_title="Deviation from reference blend (proportion)",
                              yaxis_title=resp)
            show_fig(fig)
    else:
        t = np.linspace(0, 1, 100)
        P = np.column_stack([t, 1 - t])
        fig = px.line(x=t, y=predict(P), labels={"x": f"Fraction {comps[0]}", "y": resp}, title=f"Predicted {resp}")
        fig.add_scatter(x=X[:, 0], y=y, mode="markers", name="Blends")
        show_fig(fig)

    st.subheader("Optimal blend")
    goal = st.radio("Goal", ["Maximise", "Minimise"], horizontal=True, key="mx_goal")
    sign = -1 if goal == "Maximise" else 1
    cons = [{"type": "eq", "fun": lambda v: v.sum() - 1}]
    best = min((optimize.minimize(lambda v: sign * predict(v[None, :])[0], x0, bounds=list(zip(lo_b, hi_b)),
                                  constraints=cons, method="SLSQP") for x0 in X), key=lambda r: r.fun)
    out = pd.DataFrame({"Component": comps, "Fraction": best.x})
    st.dataframe(out.style.format(precision=4), hide_index=True)
    download_df(out, "optimal_blend")
    st.markdown(f"Predicted {resp}: **{predict(best.x[None, :])[0]:.4g}** "
                "(searched within the range of proportions used in the design).")


def mixture(df):
    st.caption("For formulations where the components are fractions that add up to a fixed total "
               "(e.g. solvent blends, mobile-phase composition, extraction mixtures).")
    t1, t2 = st.tabs(["Create mixture design", "Analyse mixture"])
    with t1:
        mixture_create()
    with t2:
        mixture_analyse(df)
