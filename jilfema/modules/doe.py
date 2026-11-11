"""Design of experiments: generate designs and analyse their results."""

import itertools
import string

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from scipy import optimize, stats
from scipy.linalg import hadamard

from jilfema.common import download_df, fmt_p, need, numeric_cols, show_fig
from jilfema.doe_model import (ORDERS, TRANSFORMS, Coding, anova, boxcox_profile, curvature_test, fit,
                                hierarchical_backward, lack_of_fit, lenth_pse, predicted_r2)
from jilfema.modules.missing_page import note

LETTERS = string.ascii_uppercase

# Standard minimum-aberration generators for 2-level fractional factorials: (k, p) -> generators
FRACTIONS = {
    (3, 1): ["AB"], (4, 1): ["ABC"], (5, 1): ["ABCD"], (5, 2): ["AB", "AC"],
    (6, 1): ["ABCDE"], (6, 2): ["ABC", "BCD"], (6, 3): ["AB", "AC", "BC"],
    (7, 1): ["ABCDEF"], (7, 2): ["ABCD", "ABDE"], (7, 3): ["ABC", "BCD", "ACD"], (7, 4): ["AB", "AC", "BC", "ABC"],
    (8, 2): ["ABCD", "ABEF"], (8, 3): ["ABC", "ABD", "BCDE"], (8, 4): ["BCD", "ACD", "ABC", "ABD"],
}
RESOLUTION = {1: "", 2: "", 3: "III", 4: "IV", 5: "V", 6: "VI", 7: "VII"}

PB_GENERATORS = {
    12: "++-+++---+-",
    20: "++--++++-+-+----++-",
    24: "+++++-+-++--++--+-+----",
}


def full_factorial(k):
    return np.array(list(itertools.product([-1, 1], repeat=k)))[:, ::-1]


def fractional(k, p):
    base = full_factorial(k - p)
    cols = [base[:, i] for i in range(k - p)]
    for gen in FRACTIONS[(k, p)]:
        cols.append(np.prod([base[:, LETTERS.index(ch)] for ch in gen], axis=0))
    return np.column_stack(cols)


def plackett_burman(k):
    runs = next(n for n in (8, 12, 16, 20, 24) if n > k)
    if runs in PB_GENERATORS:
        g = np.array([1 if c == "+" else -1 for c in PB_GENERATORS[runs]])
        rows = [np.roll(g, i) for i in range(runs - 1)] + [-np.ones(runs - 1, int)]
        m = np.array(rows)
    else:
        m = hadamard(runs)[:, 1:]
    return m[:, :k]


def ccd(k, kind, fraction_p=0):
    fact = fractional(k, fraction_p) if fraction_p else full_factorial(k)
    alpha = 1.0 if kind == "Face-centred (α = 1)" else len(fact) ** 0.25
    axial = np.zeros((2 * k, k))
    for i in range(k):
        axial[2 * i, i], axial[2 * i + 1, i] = -alpha, alpha
    return np.vstack([fact, axial]), alpha


def box_behnken(k):
    rows = []
    for i, j in itertools.combinations(range(k), 2):
        for a, b in itertools.product([-1, 1], repeat=2):
            r = np.zeros(k)
            r[i], r[j] = a, b
            rows.append(r)
    return np.array(rows)


def multilevel(levels):
    grids = [np.linspace(-1, 1, n) for n in levels]
    return np.array(list(itertools.product(*grids)))


def conference_matrix(n):
    """Paley conference matrix of order n = q + 1 (q prime); C'C = (n-1) I."""
    q = n - 1
    squares = {(i * i) % q for i in range(1, q)}
    chi = np.array([0] + [1 if i in squares else -1 for i in range(1, q)])
    Q = np.array([[chi[(j - i) % q] for j in range(q)] for i in range(q)])
    C = np.zeros((n, n), int)
    C[0, 1:] = 1
    C[1:, 0] = 1 if q % 4 == 1 else -1
    C[1:, 1:] = Q
    return C


CONFERENCE_ORDERS = [4, 6, 8, 12, 14, 18, 20, 24]


def definitive_screening(k):
    """Jones & Nachtsheim (2011) definitive screening design from a conference matrix:
    main effects orthogonal to each other and to all quadratic and two-factor interaction effects."""
    n = next(o for o in CONFERENCE_ORDERS if o >= k)
    C = conference_matrix(n)[:, :k]
    return np.vstack([C, -C, np.zeros((1, k))]).astype(float)


def doehlert(k):
    """Doehlert uniform shell design: centre plus k(k+1) points on a unit hypersphere
    (Doehlert 1970; Ferreira et al., Talanta 2004)."""
    v = [np.zeros(k)]
    for i in range(1, k + 1):
        c = np.mean(v, axis=0)
        p = c.copy()
        p[i - 1] = np.sqrt((i + 1) / (2 * i))
        v.append(p)
    pts = [np.zeros(k)] + [a - b for a, b in itertools.permutations(v, 2)]
    return np.round(np.array(pts), 6)


# ---------------------------------------------------------------- create

DESIGN_TYPES = [
    "Full factorial (2 levels)", "Fractional factorial (2 levels)", "Plackett-Burman (screening)",
    "Definitive screening (DSD, 3 levels)", "Central composite (CCD, response surface)",
    "Box-Behnken (response surface)", "Doehlert (uniform shell, response surface)", "Full factorial (multi-level)"]
TWO_LEVEL = DESIGN_TYPES[:3]


def design_quality(coded, names):
    """Correlation map between model terms of the intended model, to reveal aliasing."""
    X = pd.DataFrame(coded, columns=names)
    cols = {n: X[n] for n in names}
    for a, b in itertools.combinations(names, 2):
        cols[f"{a}×{b}"] = X[a] * X[b]
    for n in names:
        if X[n].nunique() >= 3:
            cols[f"{n}²"] = X[n] ** 2
    M = pd.DataFrame(cols)
    M = M.loc[:, M.std() > 0]
    rows = []
    for label, terms in [("Main effects", names),
                         ("+ two-factor interactions", [c for c in M if "²" not in c]),
                         ("Full quadratic", list(M.columns))]:
        terms = [t for t in terms if t in M]
        A = np.column_stack([np.ones(len(M)), M[terms].to_numpy()])
        rank = np.linalg.matrix_rank(A)
        rows.append({"Model": label, "Terms (incl. intercept)": A.shape[1],
                     "Estimable": "Yes" if rank == A.shape[1] else f"No — {A.shape[1] - rank} aliased",
                     "Residual df": max(len(M) - rank, 0)})
    return M.corr().abs(), pd.DataFrame(rows)


def create_design():
    c1, c2 = st.columns(2)
    kind = c1.selectbox("Design type", DESIGN_TYPES)
    k = c2.number_input("Number of factors", 2, 12, 3)
    help_txt = {
        "Definitive screening (DSD, 3 levels)": "Jones & Nachtsheim (2011): 2k+1 runs (more if no conference matrix "
            "of that size), screens main effects free of interactions and detects curvature.",
        "Doehlert (uniform shell, response surface)": "k²+k+1 runs, uniform coverage; factors get different numbers "
            "of levels (first factor 5, last factor 3, any others 7) — order your factors accordingly.",
        "Plackett-Burman (screening)": "Main effects only. Common for robustness tests (ICH Q2(R2)): add dummy "
            "factors to estimate experimental error.",
    }
    if kind in help_txt:
        st.caption(help_txt[kind])

    st.markdown("**Factors** — edit names and ranges (actual units). For a categorical factor (e.g. solvent, "
                "column brand) type its levels separated by commas in *Categorical levels*.")
    default = pd.DataFrame({"Factor": [f"Factor {LETTERS[i]}" for i in range(k)],
                            "Low": [0.0] * k, "High": [1.0] * k, "Levels": [3] * k,
                            "Categorical levels": [""] * k})
    if kind != "Full factorial (multi-level)":
        default = default.drop(columns="Levels")
    factors = st.data_editor(default, hide_index=True, key=f"factors_{k}_{kind}",
                             column_config={"Categorical levels": st.column_config.TextColumn(
                                 help="Leave empty for numeric factors. Example: MeOH, ACN")})
    factors["Categorical levels"] = factors["Categorical levels"].fillna("").astype(str)
    cat_levels = {i: [s.strip() for s in v.split(",") if s.strip()] for i, v in enumerate(factors["Categorical levels"])}
    cat_idx = [i for i, lv in cat_levels.items() if len(lv) >= 2]
    num_idx = [i for i in range(k) if i not in cat_idx]
    mapped = [i for i in cat_idx if kind in TWO_LEVEL and len(cat_levels[i]) == 2]
    crossed = [i for i in cat_idx if i not in mapped]
    design_idx = num_idx + mapped
    kd = len(design_idx)

    c1, c2, c3 = st.columns(3)
    centre_default = 3 if kind in ("Full factorial (2 levels)", "Fractional factorial (2 levels)") or \
        kind.startswith(("Central", "Box", "Doehlert")) else 0
    centers = c1.number_input("Centre points", 0, 20, centre_default)
    reps = c2.number_input("Replicates of the whole design", 1, 10, 1)
    randomize = c3.checkbox("Randomise run order", value=True)
    responses = st.text_input("Response column name(s), comma-separated", "Response",
                              help="e.g. Recovery, Resolution, Analysis time — one column is created for each.")

    note = ""
    blocks = None
    dummies = None
    if kd == 0:
        coded = np.zeros((1, 0))
    elif kind == "Full factorial (2 levels)":
        coded = full_factorial(kd)
        if kd >= 3 and st.checkbox("Run in 2 blocks (confounded with the highest-order interaction)"):
            blocks = np.where(np.prod(coded, axis=1) > 0, 1, 2)
    elif kind == "Fractional factorial (2 levels)":
        options = sorted(p for (kk, p) in FRACTIONS if kk == kd)
        if not options:
            st.warning("Fractions are available for 3–8 two-level factors.")
            return
        p = st.selectbox("Fraction (2^(k−p))", options, format_func=lambda p: f"2^({kd}−{p}) = {2 ** (kd - p)} runs")
        coded = fractional(kd, p)
        gens = FRACTIONS[(kd, p)]
        res = min(len(g) + 1 for g in gens)
        note = "Generators: " + ", ".join(f"{LETTERS[kd - p + i]} = {g}" for i, g in enumerate(gens)) + \
               f" · approx. resolution {RESOLUTION.get(res, res)}"
    elif kind.startswith("Plackett"):
        coded = plackett_burman(kd)
        free = len(coded) - 1 - kd
        if free and st.checkbox(f"Fill the {free} unused column(s) with dummy factors (to estimate error)",
                                value=True):
            dummies = plackett_burman(len(coded) - 1)[:, kd:]
        note = f"{len(coded)}-run Plackett-Burman — main effects only (aliased with interactions)."
    elif kind.startswith("Definitive"):
        if kd < 3:
            st.warning("Definitive screening designs need at least 3 numeric factors.")
            return
        coded = definitive_screening(kd)
        note = (f"{len(coded)}-run definitive screening design. Analyse with main effects first, then add "
                "the few interactions/squared terms that look important.")
    elif kind.startswith("Central"):
        c1, c2 = st.columns(2)
        ckind = c1.selectbox("CCD type", ["Rotatable", "Face-centred (α = 1)", "Inscribed (axial points at the limits)"])
        coded, alpha = ccd(kd, "Face-centred (α = 1)" if ckind.startswith("Face") else "Rotatable")
        if ckind.startswith("Inscribed"):
            coded = coded / alpha
            note = "Inscribed CCD: the axial points sit on your low/high limits."
        else:
            note = f"α = {alpha:.3f}. Axial points extend beyond your low/high limits by this factor." \
                if alpha != 1 else "Face-centred: all points within your limits."
        if c2.checkbox("Run in 2 blocks (factorial | axial), centre points split"):
            n_fact = 2 ** kd
            blocks = np.r_[np.ones(n_fact, int), np.full(2 * kd, 2)]
    elif kind.startswith("Box"):
        if kd < 3:
            st.warning("Box-Behnken needs at least 3 numeric factors.")
            return
        coded = box_behnken(kd)
    elif kind.startswith("Doehlert"):
        coded = doehlert(kd)
        coded = coded / np.abs(coded).max(axis=0)
        lv = [len(np.unique(np.round(coded[:, i], 4))) for i in range(kd)]
        note = "Levels per factor: " + ", ".join(f"{factors['Factor'].iloc[i]} = {n}" for i, n in zip(design_idx, lv))
        centers = max(int(centers) - 1, 0)  # the Doehlert matrix already contains one centre point
    else:
        coded = multilevel([int(factors["Levels"].iloc[i]) for i in design_idx])

    if blocks is not None and centers:
        blocks = np.r_[blocks, (np.arange(int(centers)) % 2) + 1]
    coded = np.vstack([coded, np.zeros((int(centers), kd))])
    extra = {}
    if dummies is not None:
        dummies = np.vstack([dummies, np.zeros((int(centers), dummies.shape[1]))])
        extra = {f"Dummy {j + 1}": dummies[:, j] for j in range(dummies.shape[1])}

    lo, hi = factors["Low"].to_numpy(float), factors["High"].to_numpy(float)
    names = factors["Factor"].astype(str).tolist()
    out = pd.DataFrame(index=range(len(coded)))
    for j, i in enumerate(design_idx):
        if i in mapped:
            labels = cat_levels[i]
            col = coded[:, j]
            out[names[i]] = [labels[0] if v < 0 else labels[1] if v > 0 else labels[r % 2] for r, v in enumerate(col)]
        else:
            out[names[i]] = ((lo[i] + hi[i]) / 2 + coded[:, j] * (hi[i] - lo[i]) / 2).round(6)
    for name, col in extra.items():
        out[name] = col.astype(int)
    if blocks is not None:
        out["Block"] = blocks
    for i in crossed:
        out = pd.concat([out.assign(**{names[i]: lvl}) for lvl in cat_levels[i]], ignore_index=True)
    if crossed and kind not in TWO_LEVEL:
        st.caption("Categorical factor(s) " + ", ".join(names[i] for i in crossed) +
                   " are crossed with the design: the full design is run at every level.")
    out = out[[n for n in names if n in out] + [c for c in out if c not in names]]
    if int(reps) > 1:
        out = pd.concat([out.assign(_rep=r + 1) for r in range(int(reps))], ignore_index=True)
        if st.checkbox("One block per replicate (e.g. each replicate on a different day)"):
            out["Block"] = out["_rep"] if "Block" not in out else out["Block"].astype(str) + "-" + out["_rep"].astype(str)
        out = out.drop(columns="_rep")
    out.insert(0, "Std order", np.arange(1, len(out) + 1))
    if randomize:
        # shuffle runs, keeping blocks together when the design is blocked
        out = out.sample(frac=1)
        if "Block" in out:
            out = out.sort_values("Block", kind="stable")
    out.insert(0, "Run order", np.arange(1, len(out) + 1))
    out = out.reset_index(drop=True)
    for r in [s.strip() for s in responses.split(",") if s.strip()] or ["Response"]:
        out[r] = np.nan

    st.success(f"{len(out)} runs. {note}")
    st.dataframe(out, hide_index=True)
    download_df(out, "doe_design", "Download design (CSV)")
    if st.button("Use this design as the current data"):
        st.session_state["df"] = out
        st.session_state["data_name"] = "DoE design"
        st.session_state["data_version"] = st.session_state.get("data_version", 0) + 1
        st.rerun()
    st.caption("Run the experiments in the run order, fill in the response column(s) (in Excel or the Data tab), "
               "then analyse them in the 'Analyse results' or 'Multi-response' tabs.")

    num_names = [names[i] for i in num_idx]
    if num_names:
        sub = out[num_names]
        sub = (sub - sub.min()) / (sub.max() - sub.min()).replace(0, 1) * 2 - 1
        c1, c2 = st.columns(2)
        with c1:
            if len(num_names) == 1:
                fig = px.strip(sub, x=num_names[0], title="Design points (coded)")
            elif len(num_names) == 2:
                fig = px.scatter(sub, x=num_names[0], y=num_names[1], title="Design points (coded)")
            else:
                fig = px.scatter_3d(sub, x=num_names[0], y=num_names[1], z=num_names[2],
                                    title="Design points (coded, first 3 numeric factors)")
            fig.update_traces(marker=dict(size=6))
            show_fig(fig)
        with c2:
            if len(num_names) >= 2:
                corr, quality = design_quality(sub.to_numpy(), num_names)
                fig = px.imshow(corr, color_continuous_scale="Reds", zmin=0, zmax=1, aspect="auto",
                                title="Design quality: |correlation| between model terms")
                show_fig(fig)
        if len(num_names) >= 2:
            st.markdown("**Which models can this design estimate?**")
            st.dataframe(quality, hide_index=True)
            download_df(quality, "design_quality")
            st.caption("|r| = 1 (dark red) between two terms means they are aliased (cannot be separated). "
                       "Residual df > 0 is needed to test significance; more is better.")


# ---------------------------------------------------------------- analyse

def check_transform(name, y):
    if name in ("log10", "ln", "Box-Cox (λ)", "Inverse (1/y)") and np.any(y <= 0):
        return "This transformation needs all response values > 0."
    if name == "Square root" and np.any(y < 0):
        return "Square root needs all response values ≥ 0."
    return None


def factor_inputs(df, key, multi_response=False):
    """Shared factor / response pickers. Returns (factors, responses, as_categorical, block)."""
    skip = {"Run order", "Std order", "Block"}
    num = [c for c in numeric_cols(df) if c not in skip]
    text = [c for c in df.columns if c not in num and c not in skip and 1 < df[c].nunique() <= 12]
    cand = num + text
    # design factors have few distinct levels; measured responses are (nearly) all different
    default_f = [c for c in cand if df[c].nunique() <= 7][:8]
    resp_guess = [c for c in num if c not in default_f]
    factors = st.multiselect("Factor columns", cand, default=default_f, key=f"{key}_f",
                             help="Numeric factors are coded −1…+1 from the data range. Text factors "
                                  "(e.g. solvent, column brand) are treated as categorical.")
    resp_opts = [c for c in num if c not in factors]
    if not factors or not resp_opts:
        st.info("Choose the factor columns; responses must be other numeric columns.")
        return None
    c1, c2, c3 = st.columns(3)
    if multi_response:
        responses = c1.multiselect("Responses", resp_opts, default=[c for c in resp_opts if c in resp_guess][:4] or resp_opts[-1:],
                                   key=f"{key}_r")
    else:
        responses = [c1.selectbox("Response", resp_opts, index=len(resp_opts) - 1, key=f"{key}_r")]
    as_cat = c2.multiselect("Treat numeric factors as categorical", [f for f in factors if f in num], key=f"{key}_c")
    blocks = [c for c in df.columns if c not in factors and c not in responses and 1 < df[c].nunique() <= 10
              and c not in ("Run order", "Std order")]
    block = c3.selectbox("Block column (optional)", ["(none)"] + blocks,
                         index=1 + blocks.index("Block") if "Block" in blocks else 0, key=f"{key}_b")
    return factors, responses, as_cat, None if block == "(none)" else block


def prepare(df, factors, responses, as_cat, block):
    note(df, factors + responses + ([block] if block else []))
    d = df[factors + responses + ([block] if block else [])].dropna()
    coding = Coding(d, factors, as_cat)
    data = coding.encode(d)
    extra = ""
    if block:
        data["BLK"] = d[block].astype(str)
        extra = " + C(BLK)"
    return d, coding, data, extra


def fit_checked(data, terms, extra):
    model = fit(data, "y", terms, extra)
    X = model.model.exog
    if X.shape[1] > X.shape[0]:
        st.error(f"Too many terms ({X.shape[1]}) for {X.shape[0]} runs. Remove some terms or choose a simpler model.")
        return None
    if np.linalg.matrix_rank(X) < X.shape[1]:
        st.error("Some terms are aliased (confounded) in this design and cannot be estimated together — "
                 "this is normal for fractional/screening designs. Remove interaction or squared terms.")
        return None
    return model


def default_order(data, extra, coding, orders):
    """Index of the most detailed model the design can estimate, preferring ≥ 2 residual df."""
    import warnings
    best, best_any = None, 0
    for i, o in enumerate(orders):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            X = fit(data, "y", coding.terms(o), extra).model.exog
        if X.shape[1] <= X.shape[0] and np.linalg.matrix_rank(X) == X.shape[1]:
            best_any = i
            if X.shape[0] - X.shape[1] >= 2:
                best = i
    return best if best is not None else best_any


def grid_frame(coding, settings, block_level=None):
    """Build a model-variable DataFrame from {factor: coded value array or level string}."""
    n = max(np.size(v) for v in settings.values())
    g = pd.DataFrame({coding.var[f]: (np.full(n, v) if np.isscalar(v) or isinstance(v, str) else np.asarray(v))
                      for f, v in settings.items()})
    if block_level is not None:
        g["BLK"] = block_level
    return g


def optimise(predict, coding, goal_fn, seed=0):
    """Maximise goal_fn(prediction) over numeric factors (coded box) for every combination of
    categorical levels. Returns (best value, {factor: coded value or level})."""
    rng = np.random.default_rng(seed)
    best = (-np.inf, None)
    combos = list(itertools.product(*[coding.levels[f] for f in coding.cat])) or [()]
    for combo in combos[:200]:
        fixed = dict(zip(coding.cat, combo))
        if coding.num:
            def obj(v):
                return -goal_fn(predict({**fixed, **dict(zip(coding.num, v))}))
            starts = rng.uniform(-1, 1, (15, len(coding.num)))
            res = min((optimize.minimize(lambda v: float(obj(v)), x0, bounds=[(-1, 1)] * len(coding.num),
                                         method="L-BFGS-B") for x0 in starts), key=lambda r: r.fun)
            val, x = -res.fun, {**fixed, **dict(zip(coding.num, res.x))}
        else:
            val, x = float(goal_fn(predict(fixed))), fixed
        if val > best[0]:
            best = (val, x)
    return best


def analyse_design(df):
    if not need(df, 1):
        return
    picked = factor_inputs(df, "an")
    if picked is None:
        return
    factors, (resp,), as_cat, block = picked
    d, coding, data, extra = prepare(df, factors, [resp], as_cat, block)
    if len(d) < len(factors) + 2:
        st.warning("Not enough completed runs (fill in the response column).")
        return

    c1, c2 = st.columns(2)
    tname = c1.selectbox("Response transformation", list(TRANSFORMS),
                         help="Use when residuals fan out or the Box-Cox plot (Model diagnostics) recommends it.")
    lam = c2.number_input("Box-Cox λ", value=0.5, step=0.25, disabled=tname != "Box-Cox (λ)")
    fwd, inv = TRANSFORMS[tname]
    yraw = d[resp].to_numpy(float)
    err = check_transform(tname, yraw)
    if err:
        st.error(err)
        return
    data["y"] = fwd(yraw, lam)

    orders = ORDERS[:2] + ([ORDERS[2]] if any(coding.n_levels[f] >= 3 for f in coding.num) else [])
    order = st.radio("Model", orders, index=default_order(data, extra, coding, orders), horizontal=True,
                     help="Defaults to the most detailed model this design can estimate.")
    all_terms = coding.terms(order)
    terms = st.multiselect("Model terms (remove non-significant terms to refine)", all_terms, default=all_terms,
                           format_func=coding.pretty)
    c1, c2 = st.columns([2, 1])
    auto = c1.checkbox("Automatic model reduction (hierarchical backward elimination)",
                       help="Removes the least significant term one at a time while its p-value exceeds α. "
                            "Main effects that are part of a retained interaction or squared term are kept.")
    alpha_r = c2.select_slider("α to remove", [0.05, 0.10, 0.15], value=0.10, disabled=not auto)
    if not terms:
        return
    model = fit_checked(data, terms, extra)
    if model is None:
        return
    if auto and model.df_resid > 0:
        terms, removed = hierarchical_backward(data, "y", terms, alpha_r, extra)
        model = fit(data, "y", terms, extra)
        if removed:
            st.info("Removed: " + ", ".join(f"{coding.pretty(t)} (p = {p:.3f})" for t, p in removed))
    st.caption("Numeric factors are coded −1…+1 from the data range"
               + (f"; categorical: {', '.join(coding.cat)}" if coding.cat else "")
               + (f"; block effect included ({block})" if block else "")
               + (f"; response transformed: {tname}" if tname != "None" else "") + ".")

    saturated = model.df_resid == 0
    m = st.columns(5)
    m[0].metric("R²", f"{model.rsquared:.4f}")
    if not saturated:
        m[1].metric("Adjusted R²", f"{model.rsquared_adj:.4f}")
        m[2].metric("Predicted R²", f"{predicted_r2(model):.4f}")
        m[3].metric("Model p-value", fmt_p(model.f_pvalue))
        m[4].metric("RMSE", f"{np.sqrt(model.mse_resid):.4g}")
        if model.rsquared_adj - predicted_r2(model) > 0.2:
            st.warning("Adjusted and predicted R² differ by more than 0.2 — the model may be over-fitted "
                       "or affected by outliers. Try model reduction or check the diagnostics.")

    names = [coding.pretty(t) for t in model.params.index]
    table = pd.DataFrame({"Coefficient (coded)": model.params.to_numpy(),
                          "Effect (2×coef)": 2 * model.params.to_numpy()}, index=names)
    table.loc[[n for n, t in zip(names, model.params.index) if t == "Intercept" or "C(" in t], "Effect (2×coef)"] = np.nan
    if not saturated:
        table["Std. error"], table["t"], table["p-value"] = model.bse.to_numpy(), model.tvalues.to_numpy(), model.pvalues.to_numpy()
        from statsmodels.stats.outliers_influence import variance_inflation_factor
        X = model.model.exog
        if X.shape[1] > 2:
            table["VIF"] = [np.nan] + [variance_inflation_factor(X, i) for i in range(1, X.shape[1])]
    st.dataframe(table.style.format(precision=4))
    download_df(table, "doe_coefficients")
    if "VIF" in table and table["VIF"].max() > 10:
        st.caption("VIF > 10: these terms are strongly correlated in the design, so their estimates are unreliable.")

    st.markdown("**Model checks**")
    checks = []
    if not saturated:
        an = anova(model)
        with st.expander("ANOVA table"):
            an.index = [coding.pretty(i) if i != "Residual" else i for i in an.index]
            st.dataframe(an.style.format(precision=4))
            download_df(an, "doe_anova")
        lof = lack_of_fit(model, list(coding.var.values()) + (["BLK"] if block else []))
        if lof:
            ok = lof["p"] >= 0.05
            checks.append(("Lack of fit", f"F = {lof['F']:.3f}, p = {fmt_p(lof['p'])}",
                           "Not significant — model fits adequately" if ok else
                           "Significant — the model misses systematic variation (try adding terms or a transformation)"))
    if order != ORDERS[2] and coding.num and not coding.cat:
        cv = curvature_test(data, data["y"], [coding.var[f] for f in coding.num])
        if cv:
            ok = cv["p"] >= 0.05
            checks.append(("Centre-point curvature", f"F = {cv['F']:.3f}, p = {fmt_p(cv['p'])} "
                                                       f"(centre − factorial mean = {cv['diff']:.4g})",
                           "No significant curvature — a linear/interaction model is sufficient" if ok else
                           "Significant curvature — augment to a response-surface design (e.g. add axial points → CCD)"))
    if checks:
        st.dataframe(pd.DataFrame(checks, columns=["Test", "Result", "Interpretation"]), hide_index=True)
        download_df(pd.DataFrame(checks, columns=["Test", "Result", "Interpretation"]), "doe_model_checks")
    elif saturated:
        st.caption("No residual degrees of freedom, so lack-of-fit and diagnostics are unavailable.")

    # Pareto and half-normal plot of effects
    mask = [t != "Intercept" and "BLK" not in t for t in model.params.index]
    coef = model.params[mask]
    if len(coef):
        labels = [coding.pretty(t) for t in coef.index]
        if saturated:
            effects = 2 * coef.to_numpy()
            pse = lenth_pse(effects)
            stat = np.abs(effects) / pse
            crit = stats.t.ppf(0.975, max(len(effects) / 3, 1))
            xlabel = "|Effect| / Lenth PSE"
            st.info("No residual degrees of freedom (saturated design) — significance judged with Lenth's method.")
        else:
            stat = np.abs(model.tvalues[mask].to_numpy())
            crit = stats.t.ppf(0.975, model.df_resid)
            xlabel = "|Standardised effect| (t)"
        c1, c2 = st.columns(2)
        with c1:
            par = pd.DataFrame({"Term": labels, "value": stat}).sort_values("value")
            par["Significant"] = np.where(par.value > crit, "Yes", "No")
            fig = px.bar(par, x="value", y="Term", orientation="h", color="Significant",
                         color_discrete_map={"Yes": "#d1495b", "No": "#8d99ae"}, title="Pareto chart of effects",
                         labels={"value": xlabel})
            fig.add_vline(x=crit, line_dash="dash", annotation_text=f"crit = {crit:.2f}")
            show_fig(fig)
        with c2:
            order_idx = np.argsort(stat)
            m_ = len(stat)
            q = stats.norm.ppf(0.5 + 0.5 * (np.arange(1, m_ + 1) - 0.5) / m_)
            hn = pd.DataFrame({"Half-normal quantile": q, "|Standardised effect|": stat[order_idx],
                               "Term": np.array(labels)[order_idx]})
            hn["Significant"] = np.where(hn["|Standardised effect|"] > crit, "Yes", "No")
            fig = px.scatter(hn, x="Half-normal quantile", y="|Standardised effect|", text="Term", color="Significant",
                             color_discrete_map={"Yes": "#d1495b", "No": "#8d99ae"},
                             title="Half-normal plot (Daniel)")
            small = hn[hn.Significant == "No"]
            slope = (np.sum(small.iloc[:, 0] * small.iloc[:, 1]) / np.sum(small.iloc[:, 0] ** 2)) if len(small) else 1
            fig.add_scatter(x=[0, q.max()], y=[0, slope * q.max()], mode="lines", line=dict(dash="dash", color="gray"),
                            showlegend=False)
            fig.update_traces(textposition="middle right", selector=dict(mode="markers+text"))
            show_fig(fig)
        st.caption("Significant effects stand out to the right of the dashed line (Pareto) or above the line "
                   "through the small effects (half-normal plot).")

    if not saturated:
        with st.expander("Model diagnostics (residuals, outliers, Box-Cox)"):
            infl = model.get_influence()
            rs = infl.resid_studentized_external
            cook = infl.cooks_distance[0]
            run = d["Run order"].to_numpy() if "Run order" in d else (
                df.loc[d.index, "Run order"].to_numpy() if "Run order" in df else np.arange(1, len(d) + 1))
            c1, c2 = st.columns(2)
            with c1:
                (osm, osr), (sl, ic, _) = stats.probplot(rs)
                fig = px.scatter(x=osm, y=osr, labels={"x": "Normal quantile", "y": "Studentised residual"},
                                 title="Normal probability plot of residuals")
                fig.add_scatter(x=osm, y=sl * osm + ic, mode="lines", showlegend=False)
                show_fig(fig)
            with c2:
                fig = px.scatter(x=model.fittedvalues, y=rs, labels={"x": "Predicted", "y": "Studentised residual"},
                                 title="Residuals vs predicted")
                for v in (-3, 0, 3):
                    fig.add_hline(y=v, line_dash="dash" if v else "solid", line_color="red" if v else "gray")
                show_fig(fig)
            c1, c2 = st.columns(2)
            with c1:
                fig = px.line(x=run[np.argsort(run)], y=rs[np.argsort(run)], markers=True,
                              labels={"x": "Run order", "y": "Studentised residual"}, title="Residuals vs run order")
                fig.add_hline(y=0, line_color="gray")
                show_fig(fig)
            with c2:
                fig = px.bar(x=np.arange(1, len(cook) + 1), y=cook, labels={"x": "Run (row)", "y": "Cook's distance"},
                             title="Influence (Cook's distance)")
                fig.add_hline(y=4 / len(cook), line_dash="dash", annotation_text="4/n")
                show_fig(fig)
            flagged = pd.DataFrame({"Row": d.index, "Run order": run, resp: yraw, "Studentised residual": rs,
                                    "Cook's distance": cook})
            flagged = flagged[(np.abs(rs) > 3) | (cook > 1)]
            if len(flagged):
                st.warning("Possible outliers / influential runs (|studentised residual| > 3 or Cook's distance > 1). "
                           "Check these runs for experimental errors before removing them.")
                st.dataframe(flagged, hide_index=True)
                download_df(flagged, "doe_outliers")
            else:
                st.success("No outliers or highly influential runs detected.")
            st.caption("Look for: points close to the line in the normal plot; no funnel shape vs predicted "
                       "(otherwise transform the response); no trend vs run order (otherwise drift or a time effect).")
            bc = boxcox_profile(data.assign(y=yraw), "y", terms, extra) if tname == "None" else None
            if bc:
                fig = px.line(x=bc["lams"], y=np.log(bc["sse"]), labels={"x": "λ", "y": "ln(SSE)"},
                              title=f"Box-Cox plot — best λ = {bc['best']:.2f}, 95 % CI [{bc['ci'][0]:.2f}, {bc['ci'][1]:.2f}]")
                fig.add_hline(y=np.log(bc["limit"]), line_dash="dash", annotation_text="95 % CI limit")
                fig.add_vline(x=1, line_dash="dot", annotation_text="no transform")
                show_fig(fig)
                if bc["recommend"] == "None":
                    st.success("λ = 1 lies inside the confidence interval: no transformation needed.")
                else:
                    st.info(f"Recommended transformation: **{bc['recommend']}** (λ = 1 is outside the interval). "
                            "Select it under *Response transformation* above.")

    def predict(settings, block_level=None, frame=False):
        g = grid_frame(coding, settings, block_level if block_level is not None else
                       (sorted(data["BLK"].unique())[0] if block else None))
        return g if frame else inv(model.predict(g).to_numpy(), lam)

    c1, c2 = st.columns(2)
    with c1:
        me = pd.concat([d.groupby(f)[resp].mean().reset_index().rename(columns={f: "Level"}).assign(Factor=f)
                        for f in factors])
        me["Level"] = me["Level"].astype(str) if coding.cat else me["Level"]
        fig = px.line(me, x="Level", y=resp, facet_col="Factor", markers=True, title="Main effects")
        fig.update_xaxes(matches=None)
        fig.for_each_annotation(lambda a: a.update(text=a.text.split("=")[-1]))
        show_fig(fig)
    with c2:
        fitted = inv(model.fittedvalues.to_numpy(), lam)
        fig = px.scatter(x=yraw, y=fitted, labels={"x": "Observed", "y": "Predicted"}, title="Predicted vs observed")
        lim = [yraw.min(), yraw.max()]
        fig.add_scatter(x=lim, y=lim, mode="lines", line=dict(dash="dash"), showlegend=False)
        show_fig(fig)

    if len(factors) >= 2:
        st.subheader("Interaction plot & response surface")
        c1, c2 = st.columns(2)
        fa = c1.selectbox("X-axis factor", factors, index=factors.index(coding.num[0]) if coding.num else 0, key="rs_a")
        rest = [f for f in factors if f != fa]
        fb = c2.selectbox("Second factor", rest,
                          index=rest.index(next((f for f in coding.num if f != fa), rest[0])), key="rs_b")
        im = d.groupby([fa, fb])[resp].mean().reset_index()
        im[fb] = im[fb].astype(str)
        show_fig(px.line(im, x=fa, y=resp, color=fb, markers=True, title=f"Interaction {fa} × {fb}"))

        held = {}
        others = [f for f in factors if f not in (fa, fb)]
        if others:
            st.caption("Other factors held at (numeric factors in coded units, −1 = low, +1 = high):")
            cols = st.columns(min(4, len(others)))
            for i, f in enumerate(others):
                box = cols[i % len(cols)]
                held[f] = (box.selectbox(f, coding.levels[f], key=f"hold_{f}") if f in coding.cat
                           else box.slider(f, -1.0, 1.0, 0.0, 0.1, key=f"hold_{f}"))
        if fa in coding.num and fb in coding.num:
            g = np.linspace(-1, 1, 50)
            ga, gb = np.meshgrid(g, g)
            z = predict({**held, fa: ga.ravel(), fb: gb.ravel()}).reshape(ga.shape)
            xa, xb = coding.to_actual(fa, g), coding.to_actual(fb, g)
            c1, c2 = st.columns(2)
            with c1:
                fig = go.Figure(go.Contour(x=xa, y=xb, z=z, colorscale="Viridis", contours=dict(showlabels=True),
                                           colorbar=dict(title=resp)))
                fig.add_scatter(x=d[fa], y=d[fb], mode="markers", marker=dict(color="white", line=dict(width=1)),
                                name="Runs")
                fig.update_layout(title="Contour plot", xaxis_title=fa, yaxis_title=fb)
                show_fig(fig)
            with c2:
                fig = go.Figure(go.Surface(x=xa, y=xb, z=z, colorscale="Viridis", showscale=False))
                fig.update_layout(title="Response surface", scene=dict(xaxis_title=fa, yaxis_title=fb, zaxis_title=resp))
                show_fig(fig)
        elif coding.num:
            numf = fa if fa in coding.num else fb
            catf = fb if numf == fa else fa
            if catf in coding.cat:
                g = np.linspace(-1, 1, 60)
                fig = go.Figure()
                for lvl in coding.levels[catf]:
                    fig.add_scatter(x=coding.to_actual(numf, g), y=predict({**held, numf: g, catf: lvl}),
                                    mode="lines", name=f"{catf} = {lvl}")
                fig.update_layout(title=f"Predicted {resp}", xaxis_title=numf, yaxis_title=resp)
                show_fig(fig)

    st.subheader("Optimisation")
    c1, c2 = st.columns(2)
    goal = c1.radio("Goal", ["Maximise", "Minimise", "Target value"], horizontal=True)
    target = c2.number_input("Target", value=float(np.mean(yraw))) if goal == "Target value" else None
    goal_fn = {"Maximise": lambda v: v, "Minimise": lambda v: -v,
               "Target value": lambda v: -(v - target) ** 2}[goal]
    val, best = optimise(lambda s: predict(s)[0], coding, goal_fn)
    opt = pd.DataFrame({"Factor": factors,
                        "Coded": [best[f] if f in coding.num else np.nan for f in factors],
                        "Setting": [f"{coding.to_actual(f, best[f]):.4g}" if f in coding.num else best[f] for f in factors]})
    st.dataframe(opt, hide_index=True)
    download_df(opt, "doe_optimum")
    pred_v = predict(best)[0]
    msg = f"Predicted {resp} at this setting: **{pred_v:.4g}**"
    if not saturated:
        pf = model.get_prediction(predict(best, frame=True)).summary_frame()
        lo_, hi_ = sorted(inv(np.array([pf.obs_ci_lower.iloc[0], pf.obs_ci_upper.iloc[0]]), lam))
        msg += f" (95 % prediction interval {lo_:.4g} – {hi_:.4g})"
    st.markdown(msg)
    st.caption("Search is limited to the experimental region. Confirm the optimum with verification runs: "
               "their results should fall inside the prediction interval.")


SECTIONS = ["Create design", "Analyse results", "Multi-response (desirability)", "Design space (MODR)",
            "Robustness test", "Mixture designs"]


def render(df):
    from jilfema.modules import doe_extra

    st.header("Design of experiments (DoE)")
    # a section picker (rather than tabs) so only the section in view is computed
    section = st.radio("Section", SECTIONS, horizontal=True, key="doe_section", label_visibility="collapsed")
    st.divider()
    {"Create design": create_design,
     "Analyse results": lambda: analyse_design(df),
     "Multi-response (desirability)": lambda: doe_extra.multi_response(df),
     "Design space (MODR)": lambda: doe_extra.design_space(df),
     "Robustness test": lambda: doe_extra.robustness(df),
     "Mixture designs": lambda: doe_extra.mixture(df)}[section]()
