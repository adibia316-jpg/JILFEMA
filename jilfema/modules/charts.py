"""General-purpose chart builder covering general and chemistry-specific plot types."""

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from scipy import stats
from scipy.signal import find_peaks

from jilfema import plotkit as K
from jilfema.common import download_df, group_cols, need, numeric_cols, show_fig
from jilfema.modules import charts_extra as X

CHARTS = {
    "General": ["Compare columns", "Scatter", "Line", "Bar (mean ± error)", "Box plot", "Violin plot", "Strip / dot plot",
                "Histogram", "Density / KDE", "Pie", "Bubble", "Scatter matrix", "3D scatter",
                "Heatmap (pivot)", "Parallel coordinates", "Scatter + fit statistics (cross plot, log-log)",
                "Ridgeline (ggridges)", "Raincloud plot"],
    "Statistics & R-style": ["Groups with statistics (ggbetweenstats)", "Correlation with statistics (ggscatterstats)",
                             "Annotated heat map (ComplexHeatmap)", "Network (ggraph)", "Sankey / alluvial (ggsankey)"],
    "Chemistry": ["Spectrum / chromatogram", "Mass spectrum (stick plot)", "Overlay / stacked traces",
                  "Ternary diagram", "Dose-response / titration curve",
                  "Receptor occupancy & response (operational model)"],
}


def pick(label, options, key, default=0):
    opts = ["(none)"] + list(options)
    v = st.selectbox(label, opts, index=min(default, len(opts) - 1), key=key)
    return None if v == "(none)" else v


def render(df):
    st.header("Chart builder")
    if not need(df):
        return
    c1, c2 = st.columns([1, 2])
    family = c1.radio("Category", list(CHARTS), horizontal=True, key="ch_family")
    if st.session_state.get("ch_kind") not in CHARTS[family]:
        st.session_state.pop("ch_kind", None)
    kind = c2.selectbox("Chart type", CHARTS[family], key="ch_kind")
    with st.expander(f"🧮 Columns used ({len(df.columns)} in the data)", expanded=False):
        keep = st.multiselect("Columns available to the charts — remove any you do not want (✕), add them back from "
                              "the list", list(df.columns), default=list(df.columns),
                              key=f"cb_cols_{st.session_state.get('data_version', 0)}")
        if keep:
            df = df[keep]
    num, grp, allc = numeric_cols(df), group_cols(df), df.columns.tolist()
    if not num:
        st.warning("Keep at least one numeric column.")
        return

    with st.expander("Appearance", expanded=False):
        a1, a2, a3, a4 = st.columns(4)
        title = a1.text_input("Title", "")
        xlab = a2.text_input("X-axis label", "")
        ylab = a3.text_input("Y-axis label", "")
        height = a4.slider("Height (px)", 300, 1000, 500, 50)
        b1, b2, b3, b4 = st.columns(4)
        logx = b1.checkbox("Log X")
        logy = b2.checkbox("Log Y")
        palette = X.palette_box(b3)
        font = b4.slider("Font size", 8, 24, 14)
        f1, f2 = st.columns(2)
        wrap = f1.number_input("Facets per row (facet_wrap)", 0, 8, 0, key="ch_wrap",
                               help="0 = all facets in one row.")
        free = f2.checkbox("Free scales in facets (scales = 'free')", False, key="ch_free")
        base = X.base_style_controls()
        st.caption("Plot style (theme_bw, theme_pubr, hrbrthemes, ggthemes …) is chosen in the sidebar under "
                   "*Plot settings* and applies to every chart.")
    colors = K.palette(palette, 24)
    fig = None

    if kind == "Compare columns":
        fig = compare_columns(df, num, allc, colors)

    elif kind in ("Scatter", "Line", "Bubble"):
        c = st.columns(4)
        x = c[0].selectbox("X", allc, key="cx")
        ys = c[1].multiselect("Y (one or more)", num, default=num[1:2] or num[:1])
        color = c[2].selectbox("Colour by", ["(none)"] + allc, key="cc")
        color = None if color == "(none)" else color
        facet = c[3].selectbox("Facet by", ["(none)"] + grp, key="cf")
        facet = None if facet == "(none)" else facet
        size = pick("Bubble size", num, "cs", default=1) if kind == "Bubble" else None
        symbol = pick("Shape by (pch per group)", grp, "csym") if kind != "Line" else None
        trend = st.selectbox("Trend line", ["None", "ols", "lowess"]) if kind != "Line" else "None"
        if not ys:
            return
        d = df.melt(id_vars=[c_ for c_ in df.columns if c_ not in ys], value_vars=ys, var_name="Series",
                    value_name="Value") if len(ys) > 1 else df
        y = "Value" if len(ys) > 1 else ys[0]
        col = color or ("Series" if len(ys) > 1 else None)
        if kind == "Line":
            fig = px.line(d.sort_values(x), x=x, y=y, color=col, facet_col=facet, markers=True,
                          color_discrete_sequence=colors, facet_col_wrap=wrap or None)
        else:
            fig = px.scatter(d, x=x, y=y, color=col, size=size, facet_col=facet, symbol=symbol,
                             trendline=None if trend == "None" else trend, color_discrete_sequence=colors,
                             facet_col_wrap=wrap or None)
            if not facet and len(ys) == 1:
                fig.update_layout(height=height)
                fig = X.repel_controls(fig, df, x, y, allc, logx, logy)

    elif kind == "Bar (mean ± error)":
        c = st.columns(4)
        x = c[0].selectbox("Category (X)", grp or allc)
        y = c[1].selectbox("Value (Y)", num)
        color = c[2].selectbox("Sub-group", ["(none)"] + [g for g in grp if g != x])
        err = c[3].selectbox("Error bars", ["SD", "SEM", "95 % CI", "None"])
        keys = [x] + ([] if color == "(none)" else [color])
        s = df.groupby(keys)[y].agg(["mean", "std", "count"]).reset_index()
        s["SEM"] = s["std"] / np.sqrt(s["count"])
        s["95 % CI"] = 1.96 * s["SEM"]
        e = {"SD": "std", "SEM": "SEM", "95 % CI": "95 % CI", "None": None}[err]
        fig = px.bar(s, x=x, y="mean", error_y=e, color=None if color == "(none)" else color, barmode="group",
                     labels={"mean": y}, color_discrete_sequence=colors)
        if st.checkbox("Overlay individual points"):
            fig.add_scatter(x=df[x], y=df[y], mode="markers", marker=dict(color="black", size=5), name="Points")

    elif kind in ("Box plot", "Violin plot", "Strip / dot plot", "Ridgeline (ggridges)", "Raincloud plot"):
        fig = X.group_view(df, num, grp, colors, kind)

    elif kind == "Groups with statistics (ggbetweenstats)":
        fig = X.stats_groups(df, num, grp, colors)

    elif kind == "Correlation with statistics (ggscatterstats)":
        fig = X.stats_scatter(df, num, colors)

    elif kind == "Annotated heat map (ComplexHeatmap)":
        fig = X.annotated_heatmap(df, num, grp)

    elif kind == "Network (ggraph)":
        fig = X.network(df, num, grp, palette)

    elif kind == "Sankey / alluvial (ggsankey)":
        fig = X.sankey(df, num, grp, palette)

    elif kind in ("Histogram", "Density / KDE"):
        c = st.columns(3)
        x = c[0].selectbox("Variable", num)
        color = c[1].selectbox("Colour by", ["(none)"] + grp)
        color = None if color == "(none)" else color
        if kind == "Histogram":
            bins = c[2].slider("Bins", 5, 100, 20)
            fig = px.histogram(df, x=x, color=color, nbins=bins, barmode="overlay", opacity=0.7, marginal="rug",
                               color_discrete_sequence=colors)
        else:
            from scipy.stats import gaussian_kde
            fig = go.Figure()
            groups = df.groupby(color) if color else [(x, df)]
            for i, (name, g) in enumerate(groups):
                v = g[x].dropna()
                if len(v) < 2:
                    continue
                xs = np.linspace(v.min() - v.std(), v.max() + v.std(), 300)
                fig.add_scatter(x=xs, y=gaussian_kde(v)(xs), mode="lines", fill="tozeroy", name=str(name),
                                line=dict(color=colors[i % len(colors)]))

    elif kind == "Pie":
        c = st.columns(2)
        names = c[0].selectbox("Categories", grp or allc)
        vals = c[1].selectbox("Values", ["(count)"] + num)
        if vals == "(count)":
            s = df[names].value_counts().reset_index()
            s.columns = [names, "count"]
            fig = px.pie(s, names=names, values="count", hole=0.3, color_discrete_sequence=colors)
        else:
            fig = px.pie(df, names=names, values=vals, hole=0.3, color_discrete_sequence=colors)

    elif kind == "Scatter matrix":
        dims = st.multiselect("Variables", num, default=num[:4])
        color = pick("Colour by", grp, "smc")
        fig = px.scatter_matrix(df, dimensions=dims, color=color, color_discrete_sequence=colors)
        fig.update_traces(diagonal_visible=False)

    elif kind == "3D scatter":
        c = st.columns(4)
        x = c[0].selectbox("X", num)
        y = c[1].selectbox("Y", num, index=min(1, len(num) - 1))
        z = c[2].selectbox("Z", num, index=min(2, len(num) - 1))
        color = c[3].selectbox("Colour", ["(none)"] + allc)
        fig = px.scatter_3d(df, x=x, y=y, z=z, color=None if color == "(none)" else color,
                            color_discrete_sequence=colors)

    elif kind == "Heatmap (pivot)":
        c = st.columns(4)
        r = c[0].selectbox("Rows", allc)
        col = c[1].selectbox("Columns", [a for a in allc if a != r])
        v = c[2].selectbox("Value", num)
        agg = c[3].selectbox("Aggregate", ["mean", "median", "sum", "count", "std"])
        pv = df.pivot_table(index=r, columns=col, values=v, aggfunc=agg)
        fig = px.imshow(pv, text_auto=".3g", aspect="auto",
                        color_continuous_scale=K.colourscale(palette.replace(" (continuous)", ""))
                        if palette.endswith("(continuous)") else "Viridis")

    elif kind == "Parallel coordinates":
        dims = st.multiselect("Variables", num, default=num[:6])
        color = st.selectbox("Colour by (numeric)", num)
        fig = px.parallel_coordinates(df, dimensions=dims, color=color, color_continuous_scale="Viridis")

    elif kind in ("Spectrum / chromatogram", "Overlay / stacked traces"):
        c = st.columns(3)
        x = c[0].selectbox("X (wavelength, time, m/z, …)", num)
        ys = c[1].multiselect("Signal(s)", [n for n in num if n != x], default=[n for n in num if n != x][:1])
        offset = c[2].number_input("Vertical offset between traces", value=0.0) if kind.startswith("Overlay") else 0.0
        o1, o2, o3 = st.columns(3)
        normalize = o1.checkbox("Normalise each trace to max = 1")
        smooth = o2.slider("Smoothing window (moving average, points)", 1, 51, 1, 2)
        peaks = o3.checkbox("Detect & label peaks")
        prom = st.slider("Peak prominence (fraction of max)", 0.01, 0.5, 0.05) if peaks else None
        reverse = st.checkbox("Reverse X axis (e.g. IR wavenumbers, NMR ppm)")
        fig = go.Figure()
        d = df.sort_values(x)
        rows = []
        for i, y in enumerate(ys):
            s = d[y].rolling(smooth, center=True, min_periods=1).mean() if smooth > 1 else d[y]
            if normalize:
                s = s / s.max()
            s = s + i * offset
            fig.add_scatter(x=d[x], y=s, mode="lines", name=y, line=dict(color=colors[i % len(colors)]))
            if peaks:
                pk, _ = find_peaks(s.to_numpy(), prominence=prom * (s.max() - s.min()))
                fig.add_scatter(x=d[x].iloc[pk], y=s.iloc[pk], mode="markers+text", showlegend=False,
                                text=[f"{v:.4g}" for v in d[x].iloc[pk]], textposition="top center",
                                marker=dict(color=colors[i % len(colors)], symbol="triangle-down"))
                rows += [{"Trace": y, x: d[x].iloc[p], "Height": d[y].iloc[p]} for p in pk]
        if reverse:
            fig.update_xaxes(autorange="reversed")
        if rows:
            st.dataframe(pd.DataFrame(rows), hide_index=True)
            download_df(pd.DataFrame(rows), "detected_peaks")

    elif kind in ("Mass spectrum (stick plot)", "Dose-response / titration curve") and len(num) < 2:
        st.warning("Needs at least two numeric columns.")
        return

    elif kind == "Mass spectrum (stick plot)":
        c = st.columns(3)
        x = c[0].selectbox("m/z", num)
        y = c[1].selectbox("Intensity", [n for n in num if n != x])
        mirror = c[2].selectbox("Mirror against (optional, e.g. reference/parent spectrum)", ["(none)"] + [n for n in num if n not in (x, y)])
        rel = st.checkbox("Relative intensity (%)", True)
        top = st.slider("Label the N most intense peaks", 0, 30, 10)
        d = df[[x, y] + ([mirror] if mirror != "(none)" else [])].dropna(subset=[x])
        iy = d[y] / d[y].max() * 100 if rel else d[y]
        fig = go.Figure()
        fig.add_bar(x=d[x], y=iy, width=max((d[x].max() - d[x].min()) / 400, 0.05), name=y,
                    marker_color=colors[0])
        if mirror != "(none)":
            im = d[mirror] / d[mirror].max() * 100 if rel else d[mirror]
            fig.add_bar(x=d[x], y=-im, width=max((d[x].max() - d[x].min()) / 400, 0.05), name=mirror,
                        marker_color=colors[1])
            fig.add_hline(y=0, line_color="black")
        for i in iy.nlargest(top).index:
            fig.add_annotation(x=d.loc[i, x], y=iy[i], text=f"{d.loc[i, x]:.4f}", showarrow=False, yshift=10)
        fig.update_layout(bargap=0, yaxis_title="Relative intensity (%)" if rel else y, xaxis_title="m/z")

    elif kind == "Ternary diagram":
        if len(num) < 3:
            st.warning("Needs three numeric columns (components).")
            return
        c = st.columns(4)
        a = c[0].selectbox("Component A", num)
        b = c[1].selectbox("Component B", num, index=1)
        cc = c[2].selectbox("Component C", num, index=2)
        color = c[3].selectbox("Colour", ["(none)"] + allc)
        fig = px.scatter_ternary(df, a=a, b=b, c=cc, color=None if color == "(none)" else color,
                                 color_discrete_sequence=colors)

    elif kind == "Dose-response / titration curve":
        from scipy.optimize import curve_fit
        c = st.columns(2)
        x = c[0].selectbox("Dose / volume / concentration", num)
        y = c[1].selectbox("Response / pH / signal", [n for n in num if n != x])
        d = df[[x, y]].dropna().sort_values(x)
        xv, yv = d[x].to_numpy(float), d[y].to_numpy(float)
        mode = st.radio("Analysis", ["4-parameter logistic (EC50/IC50)", "Titration endpoint (max. 1st derivative)"],
                        horizontal=True)
        fig = go.Figure()
        fig.add_scatter(x=xv, y=yv, mode="markers", name="Data")
        if mode.startswith("4"):
            def ll4(x_, bottom, top, ec50, hill):
                return bottom + (top - bottom) / (1 + (np.clip(x_, 1e-12, None) / ec50) ** (-hill))
            try:
                p, _ = curve_fit(ll4, xv, yv, p0=[yv.min(), yv.max(), np.median(xv[xv > 0]), 1], maxfev=20000)
                xs = np.geomspace(max(xv[xv > 0].min(), 1e-12), xv.max(), 300)
                fig.add_scatter(x=xs, y=ll4(xs, *p), mode="lines", name="4PL fit")
                st.write(f"EC50/IC50 = **{p[2]:.4g}**, Hill slope = {p[3]:.3g}, bottom = {p[0]:.4g}, top = {p[1]:.4g}")
                logx = True
            except (RuntimeError, ValueError):
                st.error("4PL fit did not converge.")
        else:
            dy = np.gradient(yv, xv)
            ep = xv[np.argmax(np.abs(dy))]
            fig.add_scatter(x=xv, y=dy, mode="lines", name="1st derivative", yaxis="y2")
            fig.add_vline(x=ep, line_dash="dash", annotation_text=f"Endpoint ≈ {ep:.4g}")
            fig.update_layout(yaxis2=dict(overlaying="y", side="right", title="dY/dX"))
            st.write(f"Estimated endpoint (equivalence point): **{ep:.4g}**")

    elif kind == "Scatter + fit statistics (cross plot, log-log)":
        fig = scatter_fit(df, num, allc, colors)

    elif kind == "Receptor occupancy & response (operational model)":
        receptor_model(df, num, colors, height, font)

    if fig is None:
        X.panel_composer()
        return
    if base:
        K.apply_base_style(fig, **base)
    if free:
        fig.update_yaxes(matches=None, showticklabels=True)
        fig.update_xaxes(matches=None, showticklabels=True)
    fig.update_layout(height=height, font=dict(size=font))
    if title:
        fig.update_layout(title=title)
    if xlab:
        fig.update_xaxes(title=xlab)
    if ylab:
        fig.update_yaxes(title=ylab)
    if logx:
        fig.update_xaxes(type="log")
    if logy:
        fig.update_yaxes(type="log")
    show_fig(fig)
    st.caption("Use the camera icon on the chart to save it. Format, size and resolution are set in the sidebar.")
    X.add_to_panel_button(fig)
    X.panel_composer()


# ---------------------------------------------------------------- scatter with fit statistics

STAT_POS = {"Bottom right": (0.97, 0.05, "right", "bottom"), "Top left": (0.03, 0.95, "left", "top"),
            "Top right": (0.97, 0.95, "right", "top"), "Bottom left": (0.03, 0.05, "left", "bottom")}


def scatter_fit(df, num, allc, colors):
    """X-Y scatter with a least-squares line and its statistics written on the chart. Cross-plot mode adds the
    1:1 line and the prediction error (RMSE, bias) of Y against X, e.g. predicted vs measured."""
    if len(num) < 2:
        st.info("This chart needs two numeric columns (X and Y).")
        return None
    c = st.columns(4)
    x = c[0].selectbox("X (e.g. measured / actual)", num, key="sf_x")
    y = c[1].selectbox("Y (e.g. predicted)", [n for n in num if n != x] or num, key="sf_y")
    color = c[2].selectbox("Colour by", ["(none)"] + [a for a in allc if a not in (x, y)], key="sf_c")
    transform = c[3].selectbox("Transform both axes", ["None", "log10", "ln"], key="sf_t",
                               help="Plots log(X) vs log(Y): the slope of a log-log fit is an elasticity / power-law "
                                    "exponent.")
    c = st.columns(4)
    mode = c[0].radio("Mode", ["Regression line", "Cross plot (1:1 line, RMSE)"], key="sf_mode")
    per = c[1].radio("Fit", ["One line for all", "One line per colour group", "No line"], key="sf_per")
    pos = c[2].selectbox("Statistics box", list(STAT_POS) + ["Hidden"], key="sf_pos")
    slope_name = c[3].text_input("Name for the slope", "Slope", key="sf_slope",
                                 help="e.g. 'Estimated elasticity' for a log-log demand curve.")
    leg = st.selectbox("Legend", ["Top left", "Top right", "Bottom right", "Bottom left", "Outside right"], key="sf_leg")
    show = st.multiselect("Statistics shown", ["Equation", "Slope", "R²", "RMSE", "Bias", "n"],
                          default=["R²", "RMSE"] if mode.startswith("Cross") else ["Slope", "R²"], key=f"sf_show_{mode}")
    d = df[[x, y] + ([color] if color != "(none)" else [])].dropna(subset=[x, y]).copy()
    f = {"None": lambda v: v, "log10": np.log10, "ln": np.log}[transform]
    if transform != "None":
        d = d[(d[x] > 0) & (d[y] > 0)]
    d["_x"], d["_y"] = f(d[x].astype(float)), f(d[y].astype(float))
    lab = {"None": "{}", "log10": "log10({})", "ln": "log({})"}[transform]
    fig = go.Figure()
    groups = list(d.groupby(color)) if color != "(none)" else [("Data", d)]
    for i, (g, sub) in enumerate(groups):
        fig.add_scatter(x=sub["_x"], y=sub["_y"], mode="markers", name=str(g),
                        marker=dict(color=colors[i % len(colors)], size=8, line=dict(color="white", width=0.5)))
    rows = []
    fits = [("All", d, "#222")] if per == "One line for all" else \
        [(str(g), sub, colors[i % len(colors)]) for i, (g, sub) in enumerate(groups)] if per.startswith("One line per") \
        else [("All", d, None)]
    for name, sub, col in fits:
        if len(sub) < 3:
            continue
        xv, yv = sub["_x"].to_numpy(), sub["_y"].to_numpy()
        res = stats.linregress(xv, yv)
        err = yv - xv if mode.startswith("Cross") else yv - (res.intercept + res.slope * xv)
        rows.append({"Group": name, "n": len(xv), "Slope": res.slope, "Slope SE": res.stderr,
                     "Intercept": res.intercept, "R²": res.rvalue ** 2, "p": res.pvalue,
                     "RMSE": float(np.sqrt(np.mean(err ** 2))),
                     **({"Bias (mean Y − X)": float(np.mean(yv - xv))} if mode.startswith("Cross") else {})})
        if col is not None:
            xs = np.linspace(xv.min(), xv.max(), 50) if mode.startswith("Cross") else \
                np.linspace(d["_x"].min() - 0.03 * np.ptp(d["_x"]), d["_x"].max() + 0.03 * np.ptp(d["_x"]), 50)
            fig.add_scatter(x=xs, y=res.intercept + res.slope * xs, mode="lines",
                            name="Best fit line" if name == "All" else f"Fit {name}", line=dict(color=col, width=3))
    if mode.startswith("Cross"):
        lo, hi = min(d["_x"].min(), d["_y"].min()), max(d["_x"].max(), d["_y"].max())
        fig.add_scatter(x=[lo, hi], y=[lo, hi], mode="lines", name="1:1 line", line=dict(color="#888", dash="dash"))
    if rows and pos != "Hidden":
        txt = []
        for r in rows:
            bits = []
            if "Equation" in show:
                bits.append(f"y = {r['Slope']:.3g}x {'+' if r['Intercept'] >= 0 else '−'} {abs(r['Intercept']):.3g}")
            if "Slope" in show:
                bits.append(f"<b>{slope_name} = {r['Slope']:.3g}</b>")
            if "R²" in show:
                bits.append(f"R² = {r['R²']:.3f}")
            if "RMSE" in show:
                bits.append(f"RMSE = {r['RMSE']:.3g}")
            if "Bias" in show and "Bias (mean Y − X)" in r:
                bits.append(f"Bias = {r['Bias (mean Y − X)']:.3g}")
            if "n" in show:
                bits.append(f"n = {r['n']}")
            txt.append((f"{r['Group']}: " if len(rows) > 1 else "") + "<br>".join(bits))
        px_, py_, xa, ya = STAT_POS[pos]
        fig.add_annotation(xref="paper", yref="paper", x=px_, y=py_, xanchor=xa, yanchor=ya, showarrow=False,
                           align="left", text="<br><br>".join(txt), font=dict(size=15),
                           bgcolor="rgba(255,255,255,0.8)")
    lpos = {"Top left": dict(x=0.02, y=0.98, xanchor="left", yanchor="top"),
            "Top right": dict(x=0.98, y=0.98, xanchor="right", yanchor="top"),
            "Bottom right": dict(x=0.98, y=0.02, xanchor="right", yanchor="bottom"),
            "Bottom left": dict(x=0.02, y=0.02, xanchor="left", yanchor="bottom"),
            "Outside right": dict(x=1.02, y=1, xanchor="left", yanchor="top")}[leg]
    fig.update_layout(xaxis_title=lab.format(x), yaxis_title=lab.format(y),
                      legend=dict(lpos, bgcolor="rgba(255,255,255,0.8)", bordercolor="#ccc", borderwidth=1))
    fig.update_xaxes(showline=True, mirror=True, linecolor="#222")
    fig.update_yaxes(showline=True, mirror=True, linecolor="#222")
    if rows:
        tab = pd.DataFrame(rows)
        st.dataframe(tab.style.format(precision=4), hide_index=True)
        download_df(tab, "fit_statistics")
        st.caption("Ordinary least squares of Y on X (on the transformed scale). In cross-plot mode RMSE and bias are "
                   "computed from Y − X, i.e. the prediction error against the 1:1 line.")
    return fig


# ---------------------------------------------------------------- receptor theory

def receptor_model(df, num, colors, height, font):
    """Occupancy (Hill-Langmuir) and response (Black & Leff operational model) of one or more agonists:
    response vs log concentration with EC50 and Kd, and response vs occupancy (receptor reserve)."""
    st.caption("Black & Leff (1983) operational model: occupancy = C/(C + K_d); response = E_m·τⁿCⁿ / "
               "((K_d + C)ⁿ + τⁿCⁿ). EC50 = K_d / ((1 + τⁿ)^(1/n) − 1). τ is the efficacy (transducer ratio); "
               "a large τ gives a receptor reserve (EC50 ≪ K_d).")
    start = pd.DataFrame([{"Agonist": "Full agonist", "Kd (M)": 1e-7, "tau": 100.0, "Em (%)": 100.0, "n": 1.0},
                          {"Agonist": "Partial agonist", "Kd (M)": 1e-7, "tau": 2.0, "Em (%)": 100.0, "n": 1.0}])
    tab = st.data_editor(start, num_rows="dynamic", hide_index=True, key="rm_tab",
                         column_config={"Kd (M)": st.column_config.NumberColumn(format="%.3e")})
    tab = tab.dropna(subset=["Kd (M)", "tau"])
    c = st.columns(4)
    show_occ = c[0].checkbox("Occupancy curve", True, key="rm_occ")
    marks = c[1].checkbox("Mark EC50 and Kd", True, key="rm_marks")
    rel = c[2].checkbox("Response as % of own maximum", False, key="rm_rel")
    xunit = c[3].selectbox("Concentration axis", ["log C (M)", "C (M), log scale"], key="rm_x")
    data_x = data_y = None
    if num:
        c = st.columns(3)
        dx = c[0].selectbox("Overlay measured data: concentration (M)", ["(none)"] + num, key="rm_dx")
        if dx != "(none)":
            dy = c[1].selectbox("Response (%)", [n for n in num if n != dx], key="rm_dy")
            d = df[[dx, dy]].dropna()
            d = d[d[dx] > 0]
            data_x, data_y = d[dx].to_numpy(float), d[dy].to_numpy(float)
    lc = np.linspace(-12, -3, 400)
    C = 10 ** lc
    xs = lc if xunit.startswith("log") else C
    rows = []
    fig = go.Figure()
    fig2 = go.Figure()
    for i, r in tab.reset_index(drop=True).iterrows():
        kd, tau, em, n = float(r["Kd (M)"]), float(r["tau"]), float(r["Em (%)"]), float(r["n"] or 1)
        col = colors[i % len(colors)]
        occ = 100 * C / (C + kd)
        resp = em * (tau * C) ** n / ((kd + C) ** n + (tau * C) ** n)
        emax = em * tau ** n / (1 + tau ** n)
        ec50 = kd / ((1 + tau ** n) ** (1 / n) - 1)
        y = 100 * resp / emax if rel else resp
        name = str(r["Agonist"])
        if show_occ:
            fig.add_scatter(x=xs, y=occ, mode="lines", name=f"{name}: occupancy", line=dict(color=col, dash="dash"))
        fig.add_scatter(x=xs, y=y, mode="lines", name=f"{name}: response", line=dict(color=col, width=3))
        fig2.add_scatter(x=occ, y=y, mode="lines", name=name, line=dict(color=col, width=3))
        if marks:
            half = 50 if rel else emax / 2
            for val, lab in ((ec50, "EC50"), (kd, "Kd")):
                xv = np.log10(val) if xunit.startswith("log") else val
                yv = half if lab == "EC50" else 50
                fig.add_scatter(x=[xv, xv], y=[0, yv], mode="lines", showlegend=False, hoverinfo="skip",
                                line=dict(color=col, width=1.2, dash="dot"))
                fig.add_annotation(x=xv, y=yv, text=f"log {lab}" if xunit.startswith("log") else lab,
                                   showarrow=False, xanchor="left", xshift=4, yshift=-10 if lab == "EC50" else 10,
                                   font=dict(color=col, size=12))
            if ec50 < kd and show_occ:
                xa, xb = (np.log10(kd), np.log10(ec50)) if xunit.startswith("log") else (kd, ec50)
                fig.add_annotation(x=xb, y=50, ax=xa, ay=50, xref="x", yref="y", axref="x", ayref="y", text="",
                                   showarrow=True, arrowhead=3, arrowwidth=2, arrowcolor=col)
        occ50 = float(np.interp(50, occ, y))
        rows.append({"Agonist": name, "Kd (M)": kd, "tau": tau, "EC50 (M)": ec50, "log Kd − log EC50": np.log10(kd / ec50),
                     "Emax (%)": emax, "Response at 50 % occupancy (%)": occ50,
                     "Occupancy at EC50 (%)": 100 * ec50 / (ec50 + kd)})
    if data_x is not None:
        fig.add_scatter(x=np.log10(data_x) if xunit.startswith("log") else data_x, y=data_y, mode="markers",
                        name="Measured", marker=dict(color="#222", size=8))
    fig2.add_scatter(x=[0, 100], y=[0, 100], mode="lines", name="Response = occupancy",
                     line=dict(color="#999", dash="dash"))
    yl = "Response (% of own max)" if rel else "Response or occupancy (% of max)"
    fig.update_layout(title="Occupancy and response vs concentration", yaxis_title=yl, height=height,
                      font=dict(size=font), xaxis_title="log C (M)" if xunit.startswith("log") else "C (M)")
    if not xunit.startswith("log"):
        fig.update_xaxes(type="log")
    fig2.update_layout(title="Response vs occupancy", xaxis_title="Occupancy (% of max)", yaxis_title=yl,
                       height=height, font=dict(size=font))
    fig2.update_xaxes(range=[0, 100])
    c1, c2 = st.columns(2)
    with c1:
        show_fig(fig)
    with c2:
        show_fig(fig2)
    if rows:
        t = pd.DataFrame(rows)
        st.dataframe(t.style.format({"Kd (M)": "{:.3e}", "EC50 (M)": "{:.3e}", "tau": "{:.3g}"}, precision=2),
                     hide_index=True)
        download_df(t, "operational_model")
        st.caption("Response running above the dashed 1:1 line in the right-hand chart means a receptor reserve: "
                   "less than full occupancy already gives (nearly) full response.")


# ---------------------------------------------------------------- compare selected columns

def compare_columns(df, num, allc, colors):
    """Pick a few numeric columns and compare them: overlaid, scaled to a common range, pairwise, by correlation, or
    two of them coloured by a third. Columns can be hidden and shown again without losing the selection."""
    xwords = ("time", "date", "day", "conc", "sample", "dose", "hour", "week", "month", "year")
    x_guess = next((c for c in allc if any(k in str(c).lower() for k in xwords)), None)
    c1, c2 = st.columns([3, 1])
    cols = c1.multiselect("Columns to compare (order = legend order)", num,
                          default=[c for c in num if c != x_guess][:3], key="cc_cols")
    xopt = ["(row number)"] + [c for c in allc if c not in cols]
    x = c2.selectbox("X axis / order by", xopt, key="cc_x",
                     index=xopt.index(x_guess) if x_guess in xopt else 0)
    if not cols:
        st.info("Choose two or more columns.")
        return None
    hidden = st.pills("Hide temporarily (click again to show)", cols, selection_mode="multi", key="cc_hide") or []
    shown = [c for c in cols if c not in hidden]
    if not shown:
        st.info("All selected columns are hidden.")
        return None
    view = st.radio("View", ["Overlay", "Overlay, scaled", "Pairwise scatter", "Correlation", "Two columns + a third as colour"],
                    horizontal=True, key="cc_view")
    d = df.copy()
    xv = np.arange(1, len(d) + 1) if x == "(row number)" else d[x]
    if view.startswith("Overlay"):
        scale = "none"
        if view == "Overlay, scaled":
            scale = st.radio("Scale each column", ["% of its maximum", "z-score", "0–1 (min–max)"], horizontal=True,
                             key="cc_scale")
        kind = st.radio("Draw as", ["lines + markers", "markers", "bars"], horizontal=True, key="cc_kind")
        fig = go.Figure()
        for i, c in enumerate(shown):
            y = pd.to_numeric(d[c], errors="coerce")
            if scale == "% of its maximum":
                y = 100 * y / y.abs().max()
            elif scale == "z-score":
                y = (y - y.mean()) / y.std(ddof=1)
            elif scale.startswith("0–1"):
                y = (y - y.min()) / (y.max() - y.min())
            col = colors[cols.index(c) % len(colors)]
            if kind == "bars":
                fig.add_bar(x=xv, y=y, name=c, marker_color=col)
            else:
                fig.add_scatter(x=xv, y=y, name=c, mode="lines+markers" if kind.startswith("lines") else "markers",
                                line=dict(color=col), marker=dict(color=col, size=7))
        fig.update_layout(barmode="group", xaxis_title=x, yaxis_title={"none": "Value", "% of its maximum": "% of maximum",
                                                                        "z-score": "z-score"}.get(scale, "scaled 0–1"),
                          title="Comparison of " + ", ".join(shown), legend=dict(orientation="h", y=-0.2))
        st.caption("Scaled views put columns with different units or sizes on one axis, so their patterns can be compared.")
        return fig
    if view == "Pairwise scatter":
        if len(shown) < 2:
            st.info("Show at least two columns.")
            return None
        colour = st.selectbox("Colour by (optional)", ["(none)"] + [c for c in allc if c not in shown], key="cc_pcol")
        fig = px.scatter_matrix(d, dimensions=shown, color=None if colour == "(none)" else colour,
                                color_discrete_sequence=colors, title="Pairwise relations: " + ", ".join(shown))
        fig.update_traces(diagonal_visible=False, marker=dict(size=6, opacity=0.75))
        return fig
    if view == "Correlation":
        if len(shown) < 2:
            st.info("Show at least two columns.")
            return None
        method = st.radio("Method", ["pearson", "spearman"], horizontal=True, key="cc_corr")
        corr = d[shown].apply(pd.to_numeric, errors="coerce").corr(method=method)
        pairs = []
        for i, a in enumerate(shown):
            for b in shown[i + 1:]:
                sub = d[[a, b]].apply(pd.to_numeric, errors="coerce").dropna()
                if len(sub) > 2:
                    r, p = (stats.pearsonr if method == "pearson" else stats.spearmanr)(sub[a], sub[b])
                    pairs.append({"Column 1": a, "Column 2": b, "r": float(r), "p": float(p), "n": len(sub)})
        if pairs:
            pt = pd.DataFrame(pairs)
            st.dataframe(pt.style.format({"r": "{:.3f}", "p": "{:.4g}"}), hide_index=True)
            download_df(pt, "column_correlations")
        return px.imshow(corr, text_auto=".2f", color_continuous_scale="RdBu_r", zmin=-1, zmax=1,
                         title=f"{method.title()} correlation of " + ", ".join(shown))
    # two columns + a third as colour (and optional size): how a third variable relates to the first two
    if len(shown) < 2:
        st.info("Show at least two columns.")
        return None
    c1, c2, c3, c4 = st.columns(4)
    a = c1.selectbox("X", shown, key="cc_a")
    b = c2.selectbox("Y", [c for c in shown if c != a], key="cc_b")
    rest = [c for c in num if c not in (a, b)]
    third = c3.selectbox("Colour by", rest, index=next((i for i, c in enumerate(rest) if c in shown), 0) if rest else 0,
                         key="cc_c") if rest else None
    size = c4.selectbox("Size by (optional)", ["(none)"] + [c for c in rest if c != third], key="cc_s")
    sub = d.copy()
    if size != "(none)":
        sub["_size"] = pd.to_numeric(sub[size], errors="coerce").abs()
    fig = px.scatter(sub, x=a, y=b, color=third, size="_size" if size != "(none)" else None,
                     color_continuous_scale="Viridis", hover_data=[c for c in shown if c not in (a, b)],
                     title=f"{b} vs {a}" + (f", coloured by {third}" if third else ""))
    fig.update_traces(marker=dict(line=dict(color="white", width=0.5)))
    st.caption("Shows how a third column relates to the first two: a colour gradient across the cloud means the "
               "third column changes along with them.")
    return fig
