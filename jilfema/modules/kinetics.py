import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from scipy.optimize import curve_fit

from jilfema.common import download_df, need, numeric_cols, show_fig
from jilfema.modules.missing_page import note


def zero(t, c0, k):
    return np.clip(c0 - k * t, 0, None)


def first(t, c0, k):
    return c0 * np.exp(-k * t)


def second(t, c0, k):
    return c0 / (1 + k * c0 * t)


MODELS = {
    "Zero order": (zero, lambda c0, k: c0 / (2 * k)),
    "First order (SFO)": (first, lambda c0, k: np.log(2) / k),
    "Second order": (second, lambda c0, k: 1 / (k * c0)),
}


def r2(y, f):
    return 1 - np.sum((y - f) ** 2) / np.sum((y - np.mean(y)) ** 2)


def render(df):
    st.header("Kinetics & degradation")
    if not need(df, 2):
        return
    num = numeric_cols(df)
    tcol = st.selectbox("Time column", num)
    ycols = st.multiselect("Concentration column(s)", [c for c in num if c != tcol],
                           default=[c for c in num if c != tcol][:1])
    tab1, tab2 = st.tabs(["Decay of a compound (half-life)", "Parent → transformation product"])

    with tab1:
        rows = []
        fig = go.Figure()
        for y in ycols:
            note(df, [tcol, y])
            d = df[[tcol, y]].dropna()
            t, c = d[tcol].to_numpy(float), d[y].to_numpy(float)
            fig.add_scatter(x=t, y=c, mode="markers", name=y)
            ts = np.linspace(0, t.max(), 200)
            for name, (fn, half_life) in MODELS.items():
                try:
                    p, cov = curve_fit(fn, t, c, p0=[c.max(), 0.1 / max(t.max(), 1e-9)], maxfev=20000)
                except RuntimeError:
                    continue
                f = fn(t, *p)
                rows.append({"Compound": y, "Model": name, "C0": p[0], "k": p[1],
                             "k std. error": np.sqrt(np.diag(cov))[1], "Half-life (DT50)": half_life(*p),
                             "DT90": np.log(10) / p[1] if name.startswith("First") else np.nan,
                             "R²": r2(c, f), "RMSE": np.sqrt(np.mean((c - f) ** 2))})
                fig.add_scatter(x=ts, y=fn(ts, *p), mode="lines", name=f"{y} – {name}",
                                line=dict(dash="solid" if name.startswith("First") else "dot"))
        if rows:
            out = pd.DataFrame(rows)
            st.dataframe(out.style.format(precision=4), hide_index=True)
            st.caption("Choose the model with the highest R² / lowest RMSE and a physically sensible rate constant.")
            download_df(out, "kinetic_fits")
        log = st.checkbox("Log y-axis (first-order decay appears as a straight line)")
        fig.update_layout(xaxis_title=tcol, yaxis_title="Concentration", title="Kinetic fits",
                          yaxis_type="log" if log else "linear")
        show_fig(fig)

    with tab2:
        st.caption("Consecutive first-order model: Parent →(k1) TP →(k2) further products. "
                   "Fits both curves together and links the TP's formation to the parent's loss.")
        if len(num) < 3:
            st.info("Needs time, parent and transformation-product columns.")
            return
        c1, c2 = st.columns(2)
        pcol = c1.selectbox("Parent", [c for c in num if c != tcol], key="kp")
        tpcol = c2.selectbox("Transformation product", [c for c in num if c not in (tcol, pcol)], key="ktp")
        note(df, [tcol, pcol, tpcol])
        d = df[[tcol, pcol, tpcol]].dropna()
        t, a, b = (d[c].to_numpy(float) for c in (tcol, pcol, tpcol))

        def both(tt, a0, k1, k2, f):
            n = len(tt) // 2
            tt = tt[:n]
            pa = a0 * np.exp(-k1 * tt)
            kk = k2 - k1 if abs(k2 - k1) > 1e-9 else 1e-9
            pb = f * k1 * a0 / kk * (np.exp(-k1 * tt) - np.exp(-k2 * tt))
            return np.r_[pa, pb]

        k_guess = 1 / max(t.max(), 1e-9)
        try:
            p, cov = curve_fit(both, np.r_[t, t], np.r_[a, b], p0=[a.max(), 2 * k_guess, k_guess, 0.8],
                               bounds=([0, 0, 0, 0], [np.inf, np.inf, np.inf, 1.5]), maxfev=50000)
        except RuntimeError:
            st.error("The fit did not converge for these data.")
            return
        se = np.sqrt(np.diag(cov))
        a0, k1, k2, f = p
        out = pd.DataFrame({"Estimate": p, "Std. error": se},
                           index=["Parent C0", "k1 (parent loss)", "k2 (TP loss)", "Formation fraction"])
        st.dataframe(out.style.format(precision=4))
        download_df(out, "parent_tp_fit")
        fit = both(np.r_[t, t], *p)
        m = st.columns(4)
        m[0].metric("Parent DT50", f"{np.log(2) / k1:.3g}")
        m[1].metric("TP DT50", f"{np.log(2) / k2:.3g}" if k2 > 0 else "∞")
        tmax = np.log(k2 / k1) / (k2 - k1) if k1 > 0 and k2 > 0 and k1 != k2 else np.nan
        m[2].metric("Time of TP maximum", f"{tmax:.3g}")
        m[3].metric("R² (both)", f"{r2(np.r_[a, b], fit):.4f}")
        st.caption("Formation fraction = share of the parent that converts to this TP (molar units give the "
                   "most meaningful value). A good joint fit supports the parent–TP link.")
        ts = np.linspace(0, t.max(), 300)
        ff = both(np.r_[ts, ts], *p)
        fig = go.Figure()
        fig.add_scatter(x=t, y=a, mode="markers", name=pcol, marker=dict(color="#1f6f8b"))
        fig.add_scatter(x=t, y=b, mode="markers", name=tpcol, marker=dict(color="#d1495b"))
        fig.add_scatter(x=ts, y=ff[:300], mode="lines", name=f"{pcol} fit", line=dict(color="#1f6f8b"))
        fig.add_scatter(x=ts, y=ff[300:], mode="lines", name=f"{tpcol} fit", line=dict(color="#d1495b"))
        fig.update_layout(title="Parent → transformation product", xaxis_title=tcol, yaxis_title="Concentration")
        show_fig(fig)
        corr = np.corrcoef(np.diff(a), np.diff(b))[0, 1] if len(a) > 2 else np.nan
        st.write(f"Correlation of changes between successive time points (parent vs TP): **{corr:.3f}** "
                 "(negative values mean the TP rises as the parent falls).")
