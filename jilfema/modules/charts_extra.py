"""🎨 Chart builder: R-style chart types and options (ggpubr, ggstatsplot, ggridges, ggraph, ggsankey,
ComplexHeatmap, ggrepel, base-R cex/pch/lwd/lty, patchwork/cowplot panels). Calculations in jilfema.plotkit."""

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st

from jilfema import heatmap as H
from jilfema import plotkit as K
from jilfema.common import download_df, show_fig

S = st.session_state

GROUP_VIEWS = ["Box", "Violin", "Box + violin", "Strip / jitter", "Bar (mean ± error)", "Mean ± error (dots)",
               "Raincloud", "Ridgeline", "ECDF", "Histogram"]
DEFAULT_VIEW = {"Box plot": "Box", "Violin plot": "Violin", "Strip / dot plot": "Strip / jitter",
                "Ridgeline (ggridges)": "Ridgeline", "Raincloud plot": "Raincloud"}


# ------------------------------------------------------------------------------------------------ appearance
def palette_box(container, key="ch_palette"):
    return container.selectbox("Colour palette (paletteer / viridis / ggsci / Brewer)", K.PALETTES,
                               index=K.PALETTES.index("Plotly"), key=key)


def base_style_controls():
    """Base-R style settings: returns a dict for plotkit.apply_base_style, or None when not used."""
    on = st.checkbox("Base-R point and line settings (cex, pch, lwd, lty, alpha)", False, key="ch_base_on")
    if not on:
        return None
    c = st.columns(5)
    cex = c[0].slider("cex (point size)", 0.3, 4.0, 1.0, 0.1, key="ch_cex")
    pch_opts = ["(per chart)", "cycle by group"] + [f"{k}: {v}" for k, v in K.PCH.items()]
    pch = c[1].selectbox("pch (symbol)", pch_opts, index=pch_opts.index("16: circle"), key="ch_pch")
    lwd = c[2].slider("lwd (line width)", 0.5, 6.0, 1.5, 0.5, key="ch_lwd")
    lty = c[3].selectbox("lty (line type)", ["(per chart)", "cycle by group"] + list(K.LTY_NAMES), key="ch_lty")
    alpha = c[4].slider("alpha (opacity)", 0.1, 1.0, 1.0, 0.05, key="ch_alpha")
    return {"cex": cex, "pch": int(pch.split(":")[0]) if ":" in pch else None, "cycle_pch": pch == "cycle by group",
            "lwd": lwd, "lty": K.LTY_NAMES.get(lty), "cycle_lty": lty == "cycle by group",
            "alpha": None if alpha == 1.0 else alpha}


# ------------------------------------------------------------------------------------------------ groups
def _by_levels(df, grp):
    """Grouping columns with a useful number of groups (2–12) first, then the others."""
    n = {g: df[g].nunique() for g in grp}
    return sorted(grp, key=lambda g: (not 2 <= n[g] <= 12, n[g]))


def group_view(df, num, grp, colors, kind):
    """One set of columns, any view: switch between box, violin, raincloud, ridgeline … without re-choosing."""
    if not grp:
        st.warning("Needs a grouping column (text, or a number with few values).")
        return None
    grp = _by_levels(df, grp)
    c = st.columns(4)
    y = c[0].selectbox("Value", num, key="gv_y")
    x = c[1].selectbox("Group", [g for g in grp if g != y] or grp, key="gv_x")
    if x == y:
        st.warning("Choose a grouping column different from the value.")
        return None
    sub = c[2].selectbox("Sub-group (colour)", ["(none)"] + [g for g in grp if g != x], key="gv_sub")
    default = DEFAULT_VIEW.get(kind, "Box")
    if S.get("gv_view") not in GROUP_VIEWS:
        S["gv_view"] = default
    view = c[3].selectbox("Show as", GROUP_VIEWS, key="gv_view",
                          help="Switch the view; the columns and options stay the same.")
    d = df[[x, y] + ([] if sub == "(none)" else [sub])].dropna(subset=[x, y]).copy()
    d[x] = d[x].astype(str)
    order = list(pd.unique(d[x]))
    o = st.columns(4)
    flip = o[0].checkbox("Flip (horizontal, coord_flip)", False, key="gv_flip")
    err = o[1].selectbox("Error bars", ["SD", "SEM", "95 % CI"], key="gv_err") if "error" in view else None
    pts = o[2].checkbox("Show points", view in ("Box", "Violin", "Box + violin"), key="gv_pts") \
        if view in ("Box", "Violin", "Box + violin", "Bar (mean ± error)") else False
    colour = None if sub == "(none)" else sub
    cmap = colors if colour else colors
    args = dict(color=colour or x, color_discrete_sequence=cmap, category_orders={x: order})
    xy = dict(x=y, y=x) if flip else dict(x=x, y=y)
    if view == "Box":
        fig = px.box(d, points="all" if pts else "outliers", **xy, **args)
    elif view == "Violin":
        fig = px.violin(d, box=True, points="all" if pts else False, **xy, **args)
    elif view == "Box + violin":
        fig = px.violin(d, box=False, points="all" if pts else False, **xy, **args)
        for tr in px.box(d, **xy, **args).data:
            tr.update(width=0.15, fillcolor="white", line=dict(color="black", width=1), showlegend=False,
                      boxpoints=False)
            fig.add_trace(tr)
    elif view == "Strip / jitter":
        fig = px.strip(d, **xy, **args)
    elif view in ("Bar (mean ± error)", "Mean ± error (dots)"):
        keys = [x] + ([colour] if colour else [])
        s = d.groupby(keys, sort=False)[y].agg(["mean", "std", "count"]).reset_index()
        s["e"] = {"SD": s["std"], "SEM": s["std"] / np.sqrt(s["count"]),
                  "95 % CI": s["std"] / np.sqrt(s["count"]) * 1.96}[err]
        sxy = dict(x="mean", y=x, error_x="e", orientation="h") if flip else dict(x=x, y="mean", error_y="e")
        if view.startswith("Bar"):
            fig = px.bar(s, barmode="group", labels={"mean": y}, **sxy, **args)
        else:
            fig = px.scatter(s, labels={"mean": y}, **{k: v for k, v in sxy.items() if k != "orientation"}, **args)
            fig.update_traces(marker=dict(size=12))
        if pts:
            fig.add_scatter(**({"x": d[y], "y": d[x]} if flip else {"x": d[x], "y": d[y]}), mode="markers",
                            marker=dict(color="black", size=5, opacity=0.6), name="Points")
    elif view == "Raincloud":
        fig = K.raincloud_figure(d, y, x, colors, order=order)
    elif view == "Ridgeline":
        fig = K.ridgeline_figure(d, y, x, colors, order=order)
    elif view == "ECDF":
        fig = px.ecdf(d, x=y, color=colour or x, color_discrete_sequence=colors, category_orders={x: order})
    else:
        fig = px.histogram(d, x=y, color=colour or x, barmode="overlay", opacity=0.65, color_discrete_sequence=colors,
                           category_orders={x: order})
    if view in ("Box", "Violin", "Box + violin", "Strip / jitter", "Bar (mean ± error)", "Mean ± error (dots)"):
        _pvalues(fig, d, x, y, order, flip, colour)
    return fig


def _pvalues(fig, d, x, y, order, flip, sub):
    with st.expander("➕ Add p-values (ggpubr stat_compare_means)", expanded=False):
        c = st.columns(4)
        what = c[0].selectbox("Comparisons", ["None", "All pairs", "Each group vs a reference"], key="gv_pv")
        method = c[1].selectbox("Test", ["t.test (Welch)", "wilcox.test (Mann-Whitney)"], key="gv_pm")
        label = c[2].selectbox("Label", ["Stars (p.signif)", "p (adjusted)", "p"], key="gv_pl")
        adjust = c[3].selectbox("Adjust", ["holm", "BH", "bonferroni", "none"], key="gv_pa")
        c = st.columns(3)
        ref = c[0].selectbox("Reference group", order, key="gv_ref") if what.startswith("Each") else None
        hide = c[1].checkbox("Hide 'ns'", False, key="gv_hide")
        glob = c[2].selectbox("Global test in the title", ["None", "ANOVA", "Kruskal-Wallis"], key="gv_glob")
        if what == "None" and glob == "None":
            return
        if flip:
            st.info("Brackets are drawn on vertical charts: untick *Flip*.")
            return
        if sub:
            st.info("Brackets compare the groups on the x axis (sub-groups are pooled).")
        tab = None
        if what != "None":
            tab = K.compare_means(d, x, y, "t.test" if method.startswith("t") else "wilcox.test",
                                  "all" if what == "All pairs" else "reference", ref, adjust, order)
            if len(tab):
                vals = d[y].astype(float)
                fig.update_xaxes(categoryorder="array", categoryarray=order)
                K.add_brackets(fig, tab, vals.max(), (vals.max() - vals.min()) or 1.0,
                               {"Stars (p.signif)": "p.signif", "p (adjusted)": "p.adj", "p": "p"}[label], hide)
                st.dataframe(tab, hide_index=True)
                st.caption("Stars: **** p ≤ 0.0001, *** ≤ 0.001, ** ≤ 0.01, * ≤ 0.05, ns > 0.05 (on adjusted p).")
        if glob != "None":
            txt, _ = K.global_test(d, x, y, "anova" if glob == "ANOVA" else "kruskal", order)
            fig.add_annotation(text=txt, xref="paper", yref="paper", x=0.01, y=1.0, showarrow=False,
                               xanchor="left", yanchor="bottom")


# ------------------------------------------------------------------------------------------------ ggstatsplot
def stats_groups(df, num, grp, colors):
    if not grp:
        st.warning("Needs a grouping column.")
        return None
    grp = _by_levels(df, grp)
    c = st.columns(4)
    y = c[0].selectbox("Value", num, key="gs_y")
    x = c[1].selectbox("Group", [g for g in grp if g != y] or grp, key="gs_x")
    if x == y:
        st.warning("Choose a grouping column different from the value.")
        return None
    kind = c[2].selectbox("Type", ["parametric", "nonparametric"], key="gs_type",
                          help="Parametric: Welch ANOVA (or Welch t) with Games-Howell pairs. Nonparametric: "
                               "Kruskal-Wallis (or Mann-Whitney) with Dunn pairs, Holm-adjusted.")
    pairs = c[3].selectbox("Brackets", ["significant", "all", "none"], key="gs_pairs")
    d = df[[x, y]].dropna().assign(**{x: lambda t: t[x].astype(str)})
    try:
        fig, sub, pw = K.betweenstats_figure(d, x, y, kind, colors, show_pairs=pairs)
    except ValueError as e:
        st.warning(str(e))
        return None
    st.markdown(f"**{sub}**")
    with st.expander("Pairwise comparisons"):
        st.dataframe(pw, hide_index=True)
        download_df(pw, "pairwise_comparisons", key="gs_dl")
    return fig


def stats_scatter(df, num, colors):
    if len(num) < 2:
        st.warning("Needs two numeric columns.")
        return None
    c = st.columns(3)
    x = c[0].selectbox("X", num, key="ss_x")
    y = c[1].selectbox("Y", [n for n in num if n != x], key="ss_y")
    kind = c[2].selectbox("Type", ["parametric", "nonparametric"], key="ss_type",
                          help="Pearson's r (parametric) or Spearman's ρ (nonparametric), with 95 % CI.")
    try:
        fig, sub = K.scatterstats_figure(df, x, y, kind, colors[0])
    except ValueError as e:
        st.warning(str(e))
        return None
    st.markdown(f"**{sub}**")
    return fig


# ------------------------------------------------------------------------------------------------ labels
def repel_controls(fig, df, x, y, allc, logx=False, logy=False):
    """'Label points' option for scatter charts (ggrepel)."""
    c = st.columns(3)
    lab = c[0].selectbox("Label points (ggrepel)", ["(none)"] + allc, key="rp_col")
    if lab == "(none)":
        return fig
    which = c[1].selectbox("Which", ["Top N by Y", "Top N by |Y|", "All (≤ 60)"], key="rp_which")
    n = c[2].number_input("N", 1, 60, 10, key="rp_n")
    if not (pd.api.types.is_numeric_dtype(df[x]) and pd.api.types.is_numeric_dtype(df[y])):
        st.info("Labels are placed on charts with numeric X and Y.")
        return fig
    d = pd.DataFrame({"x": df[x], "y": df[y], "lab": df[lab]}).dropna(subset=["x", "y"])
    x, y, lab = "x", "y", "lab"
    if which == "Top N by Y":
        d = d.nlargest(int(n), y)
    elif which == "Top N by |Y|":
        d = d.loc[d[y].abs().nlargest(int(n)).index]
    else:
        d = d.head(60)
    return K.add_repel_labels(fig, d[x].astype(float), d[y].astype(float), d[lab].astype(str),
                              height=fig.layout.height or 500, xlog=logx, ylog=logy)


# ------------------------------------------------------------------------------------------------ networks, flows
def network(df, num, grp, pal):
    src = st.radio("Network from", ["Correlations between numeric columns", "Edge list (from, to, weight)"],
                   horizontal=True, key="nw_src")
    c = st.columns(4)
    if src.startswith("Corr"):
        cols = c[0].multiselect("Variables", num, default=num[:12], key="nw_cols")
        method = c[1].selectbox("Correlation", ["spearman", "pearson"], key="nw_m")
        thr = c[2].slider("|r| at least", 0.1, 0.95, 0.6, 0.05, key="nw_thr")
        pmax = c[3].select_slider("p at most", [0.001, 0.01, 0.05, 0.1, 1.0], 0.05, key="nw_p")
        if len(cols) < 3:
            st.info("Choose at least three variables.")
            return None
        edges = K.correlation_edges(df, cols, method, thr, pmax)
    else:
        allc = list(df.columns)
        a = c[0].selectbox("From", allc, key="nw_a")
        b = c[1].selectbox("To", [x for x in allc if x != a], key="nw_b")
        w = c[2].selectbox("Weight", ["(1 for every edge)"] + num, key="nw_w")
        edges = df[[a, b] + ([] if w.startswith("(") else [w])].dropna().rename(columns={a: "source", b: "target"})
        edges["weight"] = 1.0 if w.startswith("(") else edges[w].astype(float)
    if edges.empty:
        st.warning("No edges: lower the threshold or check the columns.")
        return None
    c = st.columns(3)
    layout = c[0].selectbox("Layout", ["Force-directed", "Circle", "Spectral"], key="nw_lay")
    labels = c[1].checkbox("Node labels", True, key="nw_lab")
    sized = c[2].checkbox("Node size by number of links", True, key="nw_size")
    fig, nodes = K.network_figure(edges, layout, pal.replace(" (continuous)", ""), sized, labels,
                                  title=f"Network ({len(nodes_of(edges))} nodes, {len(edges)} links)")
    st.caption("Line width: strength of the link; blue positive, red negative (correlations). Colours: groups of "
               "densely linked nodes (label propagation).")
    with st.expander("Nodes and links"):
        st.dataframe(nodes, hide_index=True)
        st.dataframe(edges, hide_index=True)
        download_df(edges, "network_edges", key="nw_dl")
    return fig


def nodes_of(edges):
    return set(edges["source"].astype(str)) | set(edges["target"].astype(str))


def sankey(df, num, grp, pal):
    cands = grp or list(df.columns)
    stages = st.multiselect("Stages (columns, in order)", cands, default=cands[:3], key="sk_stages",
                            help="Each row flows through the categories of these columns, e.g. site → season → "
                                 "class, or treatment → outcome.")
    val = st.selectbox("Width of the flows", ["(count rows)"] + num, key="sk_val")
    try:
        return K.sankey_figure(df, stages, None if val.startswith("(") else val, pal.replace(" (continuous)", ""))
    except ValueError as e:
        st.info(str(e))
        return None


def annotated_heatmap(df, num, grp):
    c = st.columns(3)
    cols = c[0].multiselect("Numeric columns (heat-map columns)", num, default=num[:20], key="ah_cols")
    rowlab = c[1].selectbox("Row labels", ["(row number)"] + list(df.columns), key="ah_lab")
    grp = _by_levels(df, grp)
    ann = c[2].multiselect("Row annotations (colour strips)", grp, default=grp[:1], key="ah_ann")
    if len(cols) < 2:
        st.info("Choose at least two numeric columns.")
        return None
    c = st.columns(4)
    tr = c[0].selectbox("Transform", ["z-score of each feature", "None", "log10(x + 1)", "log2(x + 1)"],
                        key="ah_tr")
    metric = c[1].selectbox("Distance", list(H.METRICS), key="ah_metric")
    link = c[2].selectbox("Linkage", H.LINKAGES, key="ah_link")
    scale = c[3].selectbox("Colours", list(K.SEQUENTIAL), index=list(K.SEQUENTIAL).index("Brewer RdBu (diverging)")
                           if tr.startswith("z") else 0, key="ah_scale")
    c = st.columns(3)
    rc = c[0].checkbox("Cluster rows", True, key="ah_rc")
    cc = c[1].checkbox("Cluster columns", True, key="ah_cc")
    d = df.dropna(subset=cols).reset_index(drop=True)
    if len(d) > 400:
        st.info(f"Showing the first 400 of {len(d)} rows.")
        d = d.head(400)
    X = H.transform(d[cols], tr)
    labels = None if rowlab.startswith("(") else d[rowlab].astype(str).tolist()
    pals = [K.colours(p, 12) for p in ("Brewer Dark2", "Brewer Set2", "ggsci NPG (Nature)", "Brewer Paired")]
    rev = scale.startswith("Brewer RdBu")  # blue = low, red = high
    cs = K.colourscale(scale)
    if rev:
        cs = [[1 - p, c_] for p, c_ in reversed(cs)]
    fig, _, _ = H.figure_annotated(X, d[ann] if ann else None, rc, cc, H.METRICS[metric], link, cs,
                                   f"Heat map ({tr})", 0 if tr.startswith("z") else None, labels, pals)
    return fig


# ------------------------------------------------------------------------------------------------ panels
def add_to_panel_button(fig):
    panels = S.setdefault("_panel_figs", [])
    c1, c2 = st.columns([1, 3])
    if c1.button(f"🧩 Add to panel ({len(panels)})", key="pn_add", help="Collect charts and combine them in one "
                                                                       "figure with A, B, C labels below."):
        if len(panels) >= 9:
            st.warning("A panel holds up to 9 charts.")
        else:
            panels.append(go.Figure(fig))
            st.rerun()


def panel_composer():
    panels = S.get("_panel_figs", [])
    if not panels:
        return
    with st.expander(f"🧩 Panel composer (patchwork / cowplot) — {len(panels)} chart(s)", expanded=True):
        for i, f in enumerate(panels):
            c1, c2 = st.columns([5, 1])
            c1.write(f"**{chr(65 + i)}.** {(f.layout.title.text or 'Chart').split('<br>')[0]}")
            if c2.button("✕", key=f"pn_rm_{i}"):
                panels.pop(i)
                st.rerun()
        c = st.columns(4)
        ncol = c[0].number_input("Columns", 1, 3, min(2, len(panels)), key="pn_ncol")
        labels = c[1].selectbox("Panel labels", ["A", "a", "none"], key="pn_lab")
        h = c[2].slider("Height per row (px)", 250, 800, 420, 10, key="pn_h")
        if c[3].button("Clear the panel", key="pn_clear"):
            S["_panel_figs"] = []
            st.rerun()
        try:
            fig = K.compose(panels, int(ncol), labels, height_per_row=h)
            show_fig(fig, key="pn_fig")
        except (ValueError, KeyError, IndexError) as e:
            st.error(f"These charts cannot be combined: {e}")
