import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from jilfema.common import download_df, need, numeric_cols, show_fig
from jilfema.modules.missing_page import note


def westgard(z):
    """Return the Westgard rule violations for each point, given z-scores."""
    flags = [[] for _ in z]
    for i, v in enumerate(z):
        if abs(v) > 3:
            flags[i].append("1-3s")
        if i >= 1 and (z[i - 1] > 2 and v > 2 or z[i - 1] < -2 and v < -2):
            flags[i].append("2-2s")
        if i >= 1 and abs(z[i] - z[i - 1]) > 4 and np.sign(z[i]) != np.sign(z[i - 1]):
            flags[i].append("R-4s")
        if i >= 3 and (all(z[i - 3 : i + 1] > 1) or all(z[i - 3 : i + 1] < -1)):
            flags[i].append("4-1s")
        if i >= 9 and (all(z[i - 9 : i + 1] > 0) or all(z[i - 9 : i + 1] < 0)):
            flags[i].append("10x")
    return [", ".join(f) for f in flags]


def render(df):
    st.header("Quality control charts")
    if not need(df):
        return
    num = numeric_cols(df)
    y = st.selectbox("QC measurement", num, index=len(num) - 1)
    order = st.selectbox(
        "Run / order column",
        ["(row order)"]
        + [
            c
            for c in df.columns
            if c != y
            and (pd.api.types.is_numeric_dtype(df[c]) or pd.api.types.is_datetime64_any_dtype(df[c]))
        ],
    )
    try:
        d = ordered_qc(df, y, order)
    except ValueError as exc:
        st.error(str(exc))
        return
    if order != "(row order)" and d[order].duplicated().any():
        st.warning(
            "Duplicate run values: tied runs retain input order. Supply a unique order for sequential rules."
        )
    c1, c2, c3 = st.columns(3)
    source = c1.radio(
        "Control limits from", ["Baseline period", "Baseline moving range", "The data", "Known target & SD"]
    )
    if source == "Known target & SD":
        target = c2.number_input("Target (mean)", value=float(d[y].mean()), key="qc_target")
        sd = c3.number_input("SD", value=float(d[y].std(ddof=1)), min_value=0.0, key="qc_sd")
    else:
        target, sd = np.nan, np.nan
    note(df, [y])
    x = np.arange(1, len(d) + 1) if order == "(row order)" else d[order].to_numpy()
    v = d[y].to_numpy(float)
    if source.startswith("Baseline"):
        count = int(
            st.number_input(
                "First ordered runs used as baseline", 2, len(v), min(20, len(v)), key="qc_baseline"
            )
        )
        try:
            target, sd = control_limits(v, count, source == "Baseline moving range")
        except ValueError as exc:
            st.error(str(exc))
            return
        st.caption(
            f"Limits estimated once from the first {count} ordered runs; baseline points are not independent validation. "
            "Choose a stable, representative baseline and review later runs separately."
        )
    elif source == "The data":
        target, sd = v.mean(), v.std(ddof=1)
        st.warning(
            "Retrospective limits use the same points being judged. Drift/outliers can widen their own limits."
        )
    if not np.isfinite([target, sd]).all() or sd <= 0:
        st.error("Supply a finite target and a positive SD.")
        return

    if source != "Known target & SD":
        c2.metric("Target used", f"{target:.5g}")
        c3.metric("SD used", f"{sd:.5g}")
    z = (v - target) / sd
    flags = westgard(z)
    fig = go.Figure()
    fig.add_scatter(x=x, y=v, mode="lines+markers", name=y, line=dict(color="#1f6f8b"))
    bad = [i for i, f in enumerate(flags) if f]
    fig.add_scatter(
        x=x[bad],
        y=v[bad],
        mode="markers",
        name="Rule violation",
        marker=dict(color="red", size=12, symbol="x"),
        text=[flags[i] for i in bad],
    )
    for k, dash, col in [(0, "solid", "black"), (2, "dash", "orange"), (3, "dash", "red")]:
        for s in [1, -1] if k else [1]:
            fig.add_hline(
                y=target + s * k * sd,
                line_dash=dash,
                line_color=col,
                annotation_text="Mean" if k == 0 else f"{'+' if s > 0 else '−'}{k}s",
            )
    fig.update_layout(title="Shewhart / Levey-Jennings chart", xaxis_title=order, yaxis_title=y)
    show_fig(fig)

    mr = np.abs(np.diff(v))
    fig = go.Figure()
    fig.add_scatter(x=x[1:], y=mr, mode="lines+markers", name="Moving range")
    fig.add_hline(y=mr.mean(), annotation_text="MR mean")
    fig.add_hline(y=3.267 * mr.mean(), line_dash="dash", line_color="red", annotation_text="UCL")
    fig.update_layout(title="Moving range chart", xaxis_title=order, yaxis_title="|Δ|")
    show_fig(fig)

    lam = st.slider("EWMA smoothing λ", 0.05, 1.0, 0.2, 0.05, key="qc_ewma_lambda")
    ewma = []
    previous = target
    for measurement in v:
        previous = lam * measurement + (1 - lam) * previous
        ewma.append(previous)
    sigma = sd * np.sqrt(lam / (2 - lam) * (1 - (1 - lam) ** (2 * np.arange(1, len(v) + 1))))
    ef = go.Figure()
    ef.add_scatter(x=x, y=ewma, mode="lines+markers", name="EWMA")
    ef.add_scatter(x=x, y=target + 3 * sigma, name="Upper 3σ", line=dict(dash="dash"))
    ef.add_scatter(x=x, y=target - 3 * sigma, name="Lower 3σ", line=dict(dash="dash"))
    ef.update_layout(title="EWMA · small-drift screening (independent observations assumed)")
    show_fig(ef)
    out = pd.DataFrame(
        {
            "Run": x,
            "Source row": d.index.astype(str),
            "Target": target,
            "SD used": sd,
            "EWMA": ewma,
            y: v,
            "z-score": z,
            "Westgard rule": flags,
        }
    )
    st.write(
        f"Mean = {target:.4g}, SD = {sd:.4g}, RSD = {100 * sd / target if target else np.nan:.2f} %. "
        f"**{len(bad)}** point(s) violate a Westgard rule."
    )
    st.dataframe(out[out["Westgard rule"] != ""] if bad else out.head(0), hide_index=True)
    download_df(out, "qc_chart")


def ordered_qc(df, value, order):
    columns = [value] if order == "(row order)" else [value, order]
    d = df.dropna(subset=columns).copy()
    if order != "(row order)":
        d = d.sort_values(order, kind="stable")
    if not np.isfinite(d[value].to_numpy(float)).all() or len(d) < 2:
        raise ValueError("QC charts require at least two finite measurements with usable run order.")
    return d


def control_limits(values, baseline_count, moving_range=False):
    baseline = np.asarray(values[:baseline_count], float)
    if len(baseline) < 2:
        raise ValueError("Choose at least two baseline runs.")
    target = baseline.mean()
    sd = np.abs(np.diff(baseline)).mean() / 1.128 if moving_range else baseline.std(ddof=1)
    if not np.isfinite(sd) or sd <= 0:
        raise ValueError(
            "Baseline SD must be positive; supply a justified target/SD or a different baseline."
        )
    return target, sd
