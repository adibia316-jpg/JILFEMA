"""Clustered heat maps for abundance, expression or concentration tables (OTU/ASV tables, gene expression,
metabolite intensities …), with the usual transformations and hierarchical clustering of rows and columns, drawn
with dendrograms (as R pheatmap / ComplexHeatmap)."""

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots
from scipy.cluster import hierarchy
from scipy.spatial.distance import pdist

TRANSFORMS = ["None", "log10(x + 1)", "log2(x + 1)", "Relative abundance (% of each sample)",
              "z-score of each feature", "Centred log-ratio (CLR, compositional)"]
METRICS = {"Euclidean": "euclidean", "Correlation (1 − r)": "correlation", "Bray-Curtis": "braycurtis",
           "Cosine": "cosine", "Manhattan": "cityblock"}
LINKAGES = ["average", "complete", "single", "ward"]


def transform(X, method, samples_in_rows=True):
    """X: samples × features (DataFrame of numbers ≥ 0 for the log/relative/CLR options)."""
    X = X.astype(float)
    if method.startswith("log10"):
        return np.log10(X.clip(lower=0) + 1)
    if method.startswith("log2"):
        return np.log2(X.clip(lower=0) + 1)
    if method.startswith("Relative"):
        return 100 * X.div(X.sum(axis=1).replace(0, np.nan), axis=0)
    if method.startswith("z-score"):
        sd = X.std(axis=0, ddof=1).replace(0, np.nan)
        return (X - X.mean(axis=0)) / sd
    if method.startswith("Centred"):
        pos = X[X > 0]
        pseudo = (pos.min().min() / 2) if pos.notna().any().any() else 0.5
        L = np.log(X.clip(lower=0) + pseudo)
        return L.sub(L.mean(axis=1), axis=0)
    return X


def top_variable(X, n):
    """The n features (columns) with the highest variance."""
    if n >= X.shape[1]:
        return X
    return X[X.var(axis=0).sort_values(ascending=False).index[:n]]


def cluster_order(M, metric="euclidean", method="average"):
    """Leaf order and linkage of the rows of M (numpy)."""
    if len(M) < 2:
        return list(range(len(M))), None
    if method == "ward" and metric != "euclidean":
        metric = "euclidean"
    d = pdist(np.nan_to_num(M), metric=metric)
    d = np.nan_to_num(d, nan=np.nanmax(d) if np.isfinite(d).any() else 1.0)
    Z = hierarchy.linkage(d, method=method)
    return list(hierarchy.leaves_list(Z)), Z


def figure(X, row_cluster=True, col_cluster=True, metric="euclidean", method="average", colorscale="Viridis",
           title="Heat map", zmid=None, row_labels=None):
    """Plotly heat map of X (rows × columns as given) with dendrograms on the clustered axes."""
    A = X.to_numpy(float)
    r_order, Zr = cluster_order(A, metric, method) if row_cluster else (list(range(A.shape[0])), None)
    c_order, Zc = cluster_order(A.T, metric, method) if col_cluster else (list(range(A.shape[1])), None)
    A = A[np.ix_(r_order, c_order)]
    rows = [str(X.index[i]) if row_labels is None else str(row_labels[i]) for i in r_order]
    cols = [str(X.columns[j]) for j in c_order]
    fig = make_subplots(rows=2, cols=2, column_widths=[0.15, 0.85], row_heights=[0.18, 0.82],
                        horizontal_spacing=0.005, vertical_spacing=0.005, shared_xaxes="columns",
                        shared_yaxes="rows")
    fig.add_trace(go.Heatmap(z=A, x=list(range(len(cols))), y=list(range(len(rows))), colorscale=colorscale,
                             zmid=zmid, colorbar=dict(len=0.8, y=0.4),
                             customdata=np.dstack(np.meshgrid(cols, rows)),
                             hovertemplate="%{customdata[1]} · %{customdata[0]}<br>%{z:.4g}<extra></extra>"),
                  row=2, col=2)
    if Zc is not None:
        dn = hierarchy.dendrogram(Zc, no_plot=True)
        for xs, ys in zip(dn["icoord"], dn["dcoord"]):
            fig.add_trace(go.Scatter(x=(np.array(xs) - 5) / 10, y=ys, mode="lines", line=dict(color="#555", width=1),
                                     hoverinfo="skip", showlegend=False), row=1, col=2)
    if Zr is not None:
        dn = hierarchy.dendrogram(Zr, no_plot=True)
        for xs, ys in zip(dn["icoord"], dn["dcoord"]):
            fig.add_trace(go.Scatter(x=-np.array(ys), y=(np.array(xs) - 5) / 10, mode="lines",
                                     line=dict(color="#555", width=1), hoverinfo="skip", showlegend=False), row=2, col=1)
    fig.update_xaxes(tickvals=list(range(len(cols))), ticktext=cols, tickangle=-60, row=2, col=2)
    fig.update_yaxes(tickvals=list(range(len(rows))), ticktext=rows, side="right", row=2, col=2)
    for (r, c) in ((1, 1), (1, 2), (2, 1)):
        fig.update_xaxes(visible=False, row=r, col=c)
        fig.update_yaxes(visible=False, row=r, col=c)
    fig.update_xaxes(range=[-0.5, len(cols) - 0.5], row=1, col=2)
    fig.update_yaxes(range=[-0.5, len(rows) - 0.5], row=2, col=1)
    fig.update_layout(title=title, height=max(420, min(1600, 160 + 18 * len(rows))), showlegend=False,
                      plot_bgcolor="white")
    return fig, rows, cols


def figure_annotated(X, annotations=None, row_cluster=True, col_cluster=True, metric="euclidean", method="average",
                     colorscale="Viridis", title="Heat map", zmid=None, row_labels=None, palettes=None):
    """Heat map with dendrograms and coloured annotation strips for the rows (sample groups, treatments, sites …),
    with a legend for each annotation (as ComplexHeatmap's rowAnnotation / pheatmap annotation_row).
    annotations: DataFrame of categorical columns aligned with the rows of X; palettes: list of colour lists."""
    A = X.to_numpy(float)
    r_order, Zr = cluster_order(A, metric, method) if row_cluster else (list(range(A.shape[0])), None)
    c_order, Zc = cluster_order(A.T, metric, method) if col_cluster else (list(range(A.shape[1])), None)
    A = A[np.ix_(r_order, c_order)]
    rows = [str(X.index[i]) if row_labels is None else str(row_labels[i]) for i in r_order]
    cols = [str(X.columns[j]) for j in c_order]
    ann = annotations.iloc[r_order].reset_index(drop=True) if annotations is not None else None
    k = 0 if ann is None else ann.shape[1]
    widths = [0.13] + [0.03] * k + [0.84 - 0.03 * k]
    fig = make_subplots(rows=2, cols=2 + k, column_widths=widths, row_heights=[0.16, 0.84],
                        horizontal_spacing=0.004, vertical_spacing=0.005, shared_xaxes="columns",
                        shared_yaxes="rows")
    hc = 2 + k
    fig.add_trace(go.Heatmap(z=A, x=list(range(len(cols))), y=list(range(len(rows))), colorscale=colorscale,
                             zmid=zmid, colorbar=dict(len=0.55, y=0.3, title="value"),
                             customdata=np.dstack(np.meshgrid(cols, rows)),
                             hovertemplate="%{customdata[1]} · %{customdata[0]}<br>%{z:.4g}<extra></extra>"),
                  row=2, col=hc)
    legend_rank = 0
    for a in range(k):
        name = ann.columns[a]
        vals = ann[name].astype(str)
        levels = list(dict.fromkeys(vals))
        pal = (palettes[a] if palettes and a < len(palettes) else
               ["#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#666666"])
        cmap = {lv: pal[i % len(pal)] for i, lv in enumerate(levels)}
        codes = np.array([levels.index(v) for v in vals])[:, None]
        nlev = max(len(levels), 1)
        scale = []
        for i, lv in enumerate(levels):
            lo, hi = i / nlev, (i + 1) / nlev
            scale += [[lo, cmap[lv]], [hi, cmap[lv]]]
        fig.add_trace(go.Heatmap(z=codes, x=[0], y=list(range(len(rows))), colorscale=scale, zmin=-0.5,
                                 zmax=nlev - 0.5, showscale=False, customdata=vals.to_numpy()[:, None],
                                 hovertemplate=f"{name}: %{{customdata}}<extra></extra>"), row=2, col=2 + a)
        fig.update_xaxes(tickvals=[0], ticktext=[name], tickangle=-60, visible=True, showline=False, ticks="",
                         row=2, col=2 + a)
        for lv in levels:  # legend entries
            fig.add_trace(go.Scatter(x=[None], y=[None], mode="markers", marker=dict(symbol="square", size=12,
                                                                                     color=cmap[lv]),
                                     name=lv, legendgroup=name, legendgrouptitle_text=name, showlegend=True,
                                     legendrank=legend_rank), row=2, col=hc)
            legend_rank += 1
    if Zc is not None:
        dn = hierarchy.dendrogram(Zc, no_plot=True)
        for xs, ys in zip(dn["icoord"], dn["dcoord"]):
            fig.add_trace(go.Scatter(x=(np.array(xs) - 5) / 10, y=ys, mode="lines", line=dict(color="#555", width=1),
                                     hoverinfo="skip", showlegend=False), row=1, col=hc)
    if Zr is not None:
        dn = hierarchy.dendrogram(Zr, no_plot=True)
        for xs, ys in zip(dn["icoord"], dn["dcoord"]):
            fig.add_trace(go.Scatter(x=-np.array(ys), y=(np.array(xs) - 5) / 10, mode="lines",
                                     line=dict(color="#555", width=1), hoverinfo="skip", showlegend=False),
                          row=2, col=1)
    fig.update_xaxes(tickvals=list(range(len(cols))), ticktext=cols, tickangle=-60, row=2, col=hc)
    fig.update_yaxes(tickvals=list(range(len(rows))), ticktext=rows, side="right", row=2, col=hc)
    for c in range(1, hc + 1):
        fig.update_xaxes(visible=False, row=1, col=c)
        fig.update_yaxes(visible=False, row=1, col=c)
        if c < hc:
            fig.update_yaxes(visible=False, row=2, col=c)
    fig.update_xaxes(visible=False, row=2, col=1)
    fig.update_xaxes(range=[-0.5, len(cols) - 0.5], row=1, col=hc)
    fig.update_yaxes(range=[-0.5, len(rows) - 0.5], row=2, col=1)
    fig.update_layout(title=title, height=max(450, min(1600, 180 + 18 * len(rows))), showlegend=k > 0,
                      plot_bgcolor="white", legend=dict(x=1.08, y=1, groupclick="toggleitem"))
    return fig, rows, cols
