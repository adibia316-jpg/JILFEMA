"""Plot options in the spirit of the R graphics ecosystem, for Plotly figures:

- themes as in ggplot2 (theme_bw, classic, minimal, dark), ggpubr (theme_pubr), cowplot, hrbrthemes (ipsum) and
  ggthemes (economist, fivethirtyeight, tufte, few, wsj, solarized);
- palettes as in paletteer / viridis / RColorBrewer / ggsci / Okabe-Ito, and the ggplot2 default hue palette;
- base-R point and line settings: cex (size), pch (symbol 0–25), lwd (width), lty (type), alpha, col;
- ggpubr-style p-value brackets (stat_compare_means), ggstatsplot-style plots with the statistics in the subtitle
  (ggbetweenstats with Games-Howell / Dunn pairwise tests, ggscatterstats with marginal histograms);
- ggrepel-style labels that avoid each other and the points;
- networks (ggraph), Sankey / alluvial diagrams (ggsankey, ggalluvial), ridgelines (ggridges), raincloud plots;
- a panel composer that puts several charts in one figure with A, B, C labels (patchwork, cowplot::plot_grid).
"""

import itertools
import math

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import plotly.io as pio
from plotly.subplots import make_subplots
from scipy import stats

# ------------------------------------------------------------------------------------------------ palettes
QUALITATIVE = {
    "ggplot2 default (hue)": None,  # computed for n colours
    "Okabe-Ito (colour-blind safe)": ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7",
                                      "#000000"],
    "Brewer Set1": ["#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33", "#A65628", "#F781BF",
                    "#999999"],
    "Brewer Set2": ["#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3", "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3"],
    "Brewer Dark2": ["#1B9E77", "#D95F02", "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D", "#666666"],
    "Brewer Paired": ["#A6CEE3", "#1F78B4", "#B2DF8A", "#33A02C", "#FB9A99", "#E31A1C", "#FDBF6F", "#FF7F00",
                      "#CAB2D6", "#6A3D9A", "#FFFF99", "#B15928"],
    "Brewer Pastel1": ["#FBB4AE", "#B3CDE3", "#CCEBC5", "#DECBE4", "#FED9A6", "#FFFFCC", "#E5D8BD", "#FDDAEC",
                       "#F2F2F2"],
    "ggsci NPG (Nature)": ["#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2", "#DC0000",
                           "#7E6148", "#B09C85"],
    "ggsci AAAS (Science)": ["#3B4992", "#EE0000", "#008B45", "#631879", "#008280", "#BB0021", "#5F559B",
                             "#A20056", "#808180", "#1B1919"],
    "ggsci NEJM": ["#BC3C29", "#0072B5", "#E18727", "#20854E", "#7876B1", "#6F99AD", "#FFDC91", "#EE4C97"],
    "ggsci Lancet": ["#00468B", "#ED0000", "#42B540", "#0099B4", "#925E9F", "#FDAF91", "#AD002A", "#ADB6B6",
                     "#1B1919"],
    "ggsci JAMA": ["#374E55", "#DF8F44", "#00A1D5", "#B24745", "#79AF97", "#6A6599", "#80796B"],
    "ggsci JCO": ["#0073C2", "#EFC000", "#868686", "#CD534C", "#7AA6DC", "#003C67", "#8F7700", "#3B3B3B",
                  "#A73030", "#4A6990"],
    "Tableau 10": ["#4E79A7", "#F28E2B", "#E15759", "#76B7B2", "#59A14F", "#EDC948", "#B07AA1", "#FF9DA7",
                   "#9C755F", "#BAB0AC"],
    "Economist (ggthemes)": ["#6794A7", "#014D64", "#76C0C1", "#01A2D9", "#7AD2F6", "#00887D", "#ADADAD",
                             "#7BD3F6", "#7C260B", "#EE8F71"],
    "FiveThirtyEight (ggthemes)": ["#008FD5", "#FC4F30", "#E5AE38", "#6D904F", "#8B8B8B", "#810F7C"],
    "Few (ggthemes)": ["#5DA5DA", "#FAA43A", "#60BD68", "#F17CB0", "#B2912F", "#B276B2", "#DECF3F", "#F15854",
                       "#4D4D4D"],
    "Plotly": ["#636EFA", "#EF553B", "#00CC96", "#AB63FA", "#FFA15A", "#19D3F3", "#FF6692", "#B6E880", "#FF97FF",
               "#FECB52"],
    "Greys": ["#252525", "#636363", "#969696", "#BDBDBD", "#D9D9D9"],
}
SEQUENTIAL = {  # anchor colours of the continuous scales (viridisLite / matplotlib / seaborn / Brewer)
    "viridis": ["#440154", "#482878", "#3E4A89", "#31688E", "#26828E", "#1F9E89", "#35B779", "#6DCD59", "#B4DE2C",
                "#FDE725"],
    "magma": ["#000004", "#1C1044", "#4F127B", "#812581", "#B5367A", "#E55064", "#FB8761", "#FEC287", "#FCFDBF"],
    "inferno": ["#000004", "#1F0C48", "#550F6D", "#88226A", "#BA3655", "#E35933", "#F98C0A", "#F9C932", "#FCFFA4"],
    "plasma": ["#0D0887", "#47039F", "#7301A8", "#9C179E", "#BD3786", "#D8576B", "#ED7953", "#FA9E3B", "#FDC926",
               "#F0F921"],
    "cividis": ["#00204D", "#00336F", "#39486B", "#575C6D", "#707173", "#8A8779", "#A69D75", "#C4B56C", "#E4CF5B",
                "#FFEA46"],
    "mako": ["#0B0405", "#2E1E3C", "#413D7B", "#37659E", "#348FA7", "#40B7AD", "#8AD9B1", "#DEF5E5"],
    "rocket": ["#03051A", "#36193E", "#701F57", "#AE1759", "#E13342", "#F37651", "#F6B48E", "#FAEBDD"],
    "turbo": ["#30123B", "#4662D7", "#36AAF9", "#1AE4B6", "#72FE5E", "#C8EF34", "#FABA39", "#F66B19", "#CB2A04",
              "#7A0403"],
    "Brewer YlOrRd": ["#FFFFCC", "#FFEDA0", "#FED976", "#FEB24C", "#FD8D3C", "#FC4E2A", "#E31A1C", "#BD0026",
                      "#800026"],
    "Brewer Blues": ["#F7FBFF", "#DEEBF7", "#C6DBEF", "#9ECAE1", "#6BAED6", "#4292C6", "#2171B5", "#08519C",
                     "#08306B"],
    "Brewer RdBu (diverging)": ["#67001F", "#B2182B", "#D6604D", "#F4A582", "#FDDBC7", "#F7F7F7", "#D1E5F0",
                                "#92C5DE", "#4393C3", "#2166AC", "#053061"],
    "Brewer Spectral (diverging)": ["#9E0142", "#D53E4F", "#F46D43", "#FDAE61", "#FEE08B", "#FFFFBF", "#E6F598",
                                    "#ABDDA4", "#66C2A5", "#3288BD", "#5E4FA2"],
}


def _hex(rgb):
    return "#" + "".join(f"{int(round(min(max(c, 0), 1) * 255)):02X}" for c in rgb)


def _rgb(h):
    h = h.lstrip("#")
    return np.array([int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)])


def hcl(h, c=100.0, l=65.0):
    """Colour from polar CIE-Luv (R grDevices::hcl, D65 white, sRGB gamma)."""
    if l <= 0:
        return "#000000"
    u, v = c * math.cos(math.radians(h)), c * math.sin(math.radians(h))
    Y = 100 * ((l + 16) / 116) ** 3 if l > 8 else 100 * l / 903.3
    un, vn = 0.1978398, 0.4683363
    up, vp = u / (13 * l) + un, v / (13 * l) + vn
    X = Y * 9 * up / (4 * vp)
    Z = Y * (12 - 3 * up - 20 * vp) / (4 * vp)
    M = np.array([[3.240479, -1.537150, -0.498535], [-0.969256, 1.875992, 0.041556],
                  [0.055648, -0.204043, 1.057311]])
    lin = M @ (np.array([X, Y, Z]) / 100)
    rgb = np.where(lin <= 0.0031308, 12.92 * lin, 1.055 * np.sign(lin) * np.abs(lin) ** (1 / 2.4) - 0.055)
    return _hex(rgb)


def hue_pal(n, h=(15, 375), c=100, l=65):
    """ggplot2's default discrete palette (scales::hue_pal)."""
    if n <= 0:
        return []
    hs = np.linspace(h[0], h[1], n + 1)[:n] if (h[1] - h[0]) % 360 < 1 else np.linspace(h[0], h[1], n)
    return [hcl(x % 360, c, l) for x in hs]


def gradient(anchors, n):
    """n colours evenly spaced along a scale given by its anchor colours."""
    if n == 1:
        return [anchors[len(anchors) // 2]]
    A = np.array([_rgb(a) for a in anchors])
    pos = np.linspace(0, 1, len(A))
    t = np.linspace(0, 1, n)
    return [_hex([np.interp(x, pos, A[:, k]) for k in range(3)]) for x in t]


def colours(name, n):
    """n colours from any palette: qualitative ones repeat, continuous ones are sampled evenly."""
    if name == "ggplot2 default (hue)":
        return hue_pal(n)
    if name in QUALITATIVE:
        base = QUALITATIVE[name]
        return [base[i % len(base)] for i in range(n)]
    if name in SEQUENTIAL:
        return gradient(SEQUENTIAL[name], n) if n > 1 else [SEQUENTIAL[name][len(SEQUENTIAL[name]) // 2]]
    raise KeyError(name)


def colourscale(name):
    """Plotly continuous colour scale from a sequential palette."""
    a = SEQUENTIAL[name]
    return [[i / (len(a) - 1), c] for i, c in enumerate(a)]


PALETTES = list(QUALITATIVE) + [f"{k} (continuous)" for k in SEQUENTIAL]


def palette(choice, n):
    return colours(choice.replace(" (continuous)", ""), n)


# ------------------------------------------------------------------------------------------------ themes
def _axis(**kw):
    base = dict(ticks="outside", showline=True, linecolor="black", linewidth=1, mirror=False, showgrid=False,
                zeroline=False, ticklen=5, tickcolor="black", title=dict(standoff=8))
    base.update(kw)
    return base


def _theme(colorway, font=None, bg="white", paper=None, x=None, y=None, title=None, legend=None):
    lay = go.Layout(colorway=colorway, font=font or dict(family="Arial, Helvetica, sans-serif", size=14,
                                                          color="black"),
                    plot_bgcolor=bg, paper_bgcolor=paper or bg, xaxis=x or _axis(), yaxis=y or _axis(),
                    title=title or dict(x=0.02, xanchor="left"), legend=legend or {},
                    hoverlabel=dict(font_size=12))
    return go.layout.Template(layout=lay)


GG = hue_pal(8)
GRID = dict(showgrid=True, gridcolor="#EBEBEB", gridwidth=1)
THEMES = {
    "ggplot2 theme_bw": _theme(GG, x=_axis(mirror=True, linecolor="#333", ticks="outside", **GRID),
                               y=_axis(mirror=True, linecolor="#333", **GRID)),
    "ggplot2 theme_classic": _theme(GG),
    "ggplot2 theme_minimal": _theme(GG, x=_axis(showline=False, ticks="", **GRID),
                                    y=_axis(showline=False, ticks="", **GRID)),
    "ggplot2 theme_grey": _theme(GG, bg="#EBEBEB", paper="white",
                                 x=_axis(showline=False, showgrid=True, gridcolor="white", tickcolor="#333"),
                                 y=_axis(showline=False, showgrid=True, gridcolor="white", tickcolor="#333")),
    "ggplot2 theme_dark": _theme(hue_pal(8, l=75), bg="#7F7F7F", paper="white",
                                 x=_axis(showline=False, showgrid=True, gridcolor="#999"),
                                 y=_axis(showline=False, showgrid=True, gridcolor="#999")),
    "ggpubr theme_pubr": _theme(QUALITATIVE["ggsci JCO"], x=_axis(linewidth=1.2, ticklen=6),
                                y=_axis(linewidth=1.2, ticklen=6), legend=dict(orientation="h", y=1.08, x=0)),
    "cowplot theme_cowplot": _theme(QUALITATIVE["Okabe-Ito (colour-blind safe)"],
                                    font=dict(family="Arial, Helvetica, sans-serif", size=15, color="black")),
    "hrbrthemes theme_ipsum": _theme(QUALITATIVE["Tableau 10"],
                                     font=dict(family="'Arial Narrow', 'Roboto Condensed', Arial, sans-serif",
                                               size=13, color="#222"),
                                     x=_axis(showline=False, ticks="", showgrid=True, gridcolor="#CCCCCC",
                                             gridwidth=0.4),
                                     y=_axis(showline=False, ticks="", showgrid=True, gridcolor="#CCCCCC",
                                             gridwidth=0.4),
                                     title=dict(x=0.0, xanchor="left", font=dict(size=20))),
    "ggthemes economist": _theme(QUALITATIVE["Economist (ggthemes)"], bg="#D5E4EB",
                                 x=_axis(showgrid=False), y=_axis(showline=False, ticks="", showgrid=True,
                                                                  gridcolor="white", gridwidth=1.5),
                                 legend=dict(orientation="h", y=1.08, x=0)),
    "ggthemes fivethirtyeight": _theme(QUALITATIVE["FiveThirtyEight (ggthemes)"], bg="#F0F0F0",
                                       x=_axis(showline=False, ticks="", showgrid=True, gridcolor="#CBCBCB"),
                                       y=_axis(showline=False, ticks="", showgrid=True, gridcolor="#CBCBCB"),
                                       legend=dict(orientation="h", y=-0.15, x=0)),
    "ggthemes tufte": _theme(QUALITATIVE["Greys"], font=dict(family="Georgia, 'Times New Roman', serif", size=14,
                                                             color="black"),
                             x=_axis(showline=False), y=_axis(showline=False)),
    "ggthemes few": _theme(QUALITATIVE["Few (ggthemes)"], x=_axis(mirror=True, linecolor="#777", tickcolor="#777"),
                           y=_axis(mirror=True, linecolor="#777", tickcolor="#777")),
    "ggthemes wsj": _theme(["#C72E29", "#016392", "#BE9C2E", "#098154", "#FB832D", "#000000"], bg="#F8F2E4",
                           font=dict(family="Georgia, serif", size=14, color="black"),
                           x=_axis(showgrid=False), y=_axis(showline=False, ticks="", showgrid=True,
                                                            gridcolor="#BBB", griddash="dot")),
    "ggthemes solarized": _theme(["#268BD2", "#DC322F", "#859900", "#B58900", "#6C71C4", "#D33682", "#2AA198",
                                  "#CB4B16"], bg="#FDF6E3",
                                 font=dict(family="Arial, sans-serif", size=14, color="#586E75"),
                                 x=_axis(linecolor="#93A1A1", tickcolor="#93A1A1", showgrid=True,
                                         gridcolor="#EEE8D5"),
                                 y=_axis(linecolor="#93A1A1", tickcolor="#93A1A1", showgrid=True,
                                         gridcolor="#EEE8D5")),
}
for _name, _tpl in THEMES.items():
    pio.templates[_name] = _tpl


# ------------------------------------------------------------------------------------------------ base R style
PCH = {0: "square-open", 1: "circle-open", 2: "triangle-up-open", 3: "cross-thin-open", 4: "x-thin-open",
       5: "diamond-open", 6: "triangle-down-open", 7: "square-x-open", 8: "asterisk-open", 9: "diamond-cross-open",
       10: "circle-cross-open", 11: "hexagram-open", 12: "square-cross-open", 13: "circle-x-open",
       14: "square-open", 15: "square", 16: "circle", 17: "triangle-up", 18: "diamond", 19: "circle", 20: "circle",
       21: "circle", 22: "square", 23: "diamond", 24: "triangle-up", 25: "triangle-down"}
LTY = {1: "solid", 2: "dash", 3: "dot", 4: "dashdot", 5: "longdash", 6: "longdashdot"}
LTY_NAMES = {"1 solid": 1, "2 dashed": 2, "3 dotted": 3, "4 dotdash": 4, "5 longdash": 5, "6 twodash": 6}


def apply_base_style(fig, cex=None, pch=None, lwd=None, lty=None, alpha=None, cycle_pch=False, cycle_lty=False):
    """Base-R style settings on every scatter/line trace: cex × 8 px points, pch symbol (0–25; the same for all,
    or cycling 0, 1, 2 … across groups), lwd × 1.5 px lines, lty line type, alpha opacity."""
    k = 0
    for tr in fig.data:
        if tr.type not in ("scatter", "scattergl"):
            continue
        mode = tr.mode or "markers"
        if "markers" in mode:
            if cex is not None:
                tr.marker.size = 8 * cex * (2 / 3 if pch == 20 else 1)
            if pch is not None or cycle_pch:
                code = (k % 26) if cycle_pch else pch
                tr.marker.symbol = PCH[code]
                if code in (21, 22, 23, 24, 25):
                    tr.marker.line = dict(color="black", width=1)
            if alpha is not None:
                tr.marker.opacity = alpha
        if "lines" in mode:
            if lwd is not None:
                tr.line.width = 1.5 * lwd
            if lty is not None or cycle_lty:
                tr.line.dash = LTY[(k % 6) + 1] if cycle_lty else LTY[lty]
        k += 1
    return fig


def recolour(fig, cols):
    """Give each trace (group) the next palette colour (markers, lines and fills)."""
    k = 0
    for tr in fig.data:
        if tr.type in ("scatter", "scattergl", "bar", "box", "violin", "histogram"):
            c = cols[k % len(cols)]
            if tr.type in ("scatter", "scattergl") and isinstance(getattr(tr.marker, "color", None),
                                                                   (list, tuple, np.ndarray)):
                k += 1
                continue
            tr.marker.color = c
            if tr.type in ("scatter", "scattergl", "box", "violin"):
                tr.line.color = c
            k += 1
    return fig


# ------------------------------------------------------------------------------------------------ statistics
def signif(p):
    """ggpubr / R symnum stars."""
    return "****" if p <= 1e-4 else "***" if p <= 1e-3 else "**" if p <= 0.01 else "*" if p <= 0.05 else "ns"


def fmt_p(p):
    return "p < 0.0001" if p < 1e-4 else (f"p = {p:.2g}" if p < 0.001 else f"p = {p:.3f}")


def p_adjust(p, method="holm"):
    """R p.adjust: holm, bonferroni, BH (fdr) or none."""
    p = np.asarray(p, float)
    n = len(p)
    if method == "none" or n <= 1:
        return p
    if method == "bonferroni":
        return np.minimum(p * n, 1)
    o = np.argsort(p)
    if method == "holm":
        adj = np.maximum.accumulate((n - np.arange(n)) * p[o])
    else:  # BH
        adj = (n / np.arange(1, n + 1) * p[o])[::-1]
        adj = np.minimum.accumulate(adj)[::-1]
    out = np.empty(n)
    out[o] = np.minimum(adj, 1)
    return out


def _groups(df, x, y, order=None):
    d = df[[x, y]].dropna()
    levels = order or list(pd.unique(d[x]))
    return levels, [d.loc[d[x] == g, y].to_numpy(float) for g in levels]


def compare_means(df, x, y, method="t.test", comparisons="all", ref_group=None, p_adjust_method="holm",
                  order=None, paired=False):
    """Pairwise tests as ggpubr::compare_means: t.test (Welch) or wilcox.test, all pairs or each group against a
    reference. Returns group1, group2, p, p.adj, p.signif (on p.adj)."""
    levels, data = _groups(df, x, y, order)
    if comparisons == "all":
        pairs = list(itertools.combinations(range(len(levels)), 2))
    elif comparisons == "reference":
        r = levels.index(ref_group) if ref_group in levels else 0
        pairs = [(r, j) for j in range(len(levels)) if j != r]
    else:
        pairs = [(levels.index(a), levels.index(b)) for a, b in comparisons]
    rows = []
    for i, j in pairs:
        a, b = data[i], data[j]
        if len(a) < 2 or len(b) < 2:
            p = np.nan
        elif method == "t.test":
            p = (stats.ttest_rel(a, b) if paired else stats.ttest_ind(a, b, equal_var=False)).pvalue
        else:
            p = (stats.wilcoxon(a, b) if paired else stats.mannwhitneyu(a, b, alternative="two-sided")).pvalue
        rows.append({"group1": levels[i], "group2": levels[j], "p": float(p)})
    out = pd.DataFrame(rows)
    if len(out):
        out["p.adj"] = p_adjust(out["p"].fillna(1).to_numpy(), p_adjust_method)
        out["p.signif"] = [signif(p) for p in out["p.adj"]]
    return out


def global_test(df, x, y, method="anova", order=None):
    """One-way ANOVA (classic) or Kruskal-Wallis across all groups: (label, p)."""
    _, data = _groups(df, x, y, order)
    data = [g for g in data if len(g)]
    if method == "anova":
        r = stats.f_oneway(*data)
        return f"Anova, {fmt_p(r.pvalue)}", float(r.pvalue)
    r = stats.kruskal(*data)
    return f"Kruskal-Wallis, {fmt_p(r.pvalue)}", float(r.pvalue)


def add_brackets(fig, comps, ymax, yrange, label="p.signif", hide_ns=False, step=0.08, fontsize=13,
                 positions=None):
    """Draw significance brackets above categorical groups (ggpubr::stat_pvalue_manual). positions maps
    category → x coordinate (defaults to the category names on a categorical axis)."""
    k = 0
    for _, r in comps.iterrows():
        if hide_ns and r["p.signif"] == "ns":
            continue
        y = ymax + yrange * (0.06 + step * k)
        x0 = positions[r["group1"]] if positions else r["group1"]
        x1 = positions[r["group2"]] if positions else r["group2"]
        tick = yrange * 0.015
        for (a, b, c, d) in ((x0, y - tick, x0, y), (x0, y, x1, y), (x1, y, x1, y - tick)):
            fig.add_shape(type="line", x0=a, y0=b, x1=c, y1=d, line=dict(color="black", width=1), xref="x",
                          yref="y")
        txt = r["p.signif"] if label == "p.signif" else (fmt_p(r["p.adj"]) if label == "p.adj" else fmt_p(r["p"]))
        xm = (positions[r["group1"]] + positions[r["group2"]]) / 2 if positions else None
        fig.add_annotation(x=xm if positions else x0, y=y, text=txt, showarrow=False, yanchor="bottom",
                           font=dict(size=fontsize), xshift=0 if positions else None,
                           **({} if positions else {"xref": "x"}))
        if not positions:  # centre the label between two category names
            fig.layout.annotations[-1].update(x=_mid_cat(fig, r["group1"], r["group2"]))
        k += 1
    fig.update_yaxes(range=[None, ymax + yrange * (0.12 + step * max(k, 1))])
    return fig


def _mid_cat(fig, a, b):
    """Middle between two categories on a categorical x axis: Plotly accepts fractional category indices."""
    cats = fig.layout.xaxis.categoryarray
    if cats is None:
        seen = []
        for tr in fig.data:
            for v in (tr.x if tr.x is not None else []):
                if v not in seen:
                    seen.append(v)
        cats = seen
    cats = list(cats)
    if a in cats and b in cats:
        return (cats.index(a) + cats.index(b)) / 2
    return a


# ------------------------------------------------------------------------------------------------ ggstatsplot
def games_howell(data, levels):
    """Games-Howell pairwise comparisons (unequal variances): mean difference, t, df, p (studentized range)."""
    k = len(levels)
    rows = []
    for i, j in itertools.combinations(range(k), 2):
        a, b = data[i], data[j]
        va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
        t = (b.mean() - a.mean()) / math.sqrt(va + vb)
        df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
        p = float(stats.studentized_range.sf(abs(t) * math.sqrt(2), k, df))
        rows.append({"group1": levels[i], "group2": levels[j], "difference": b.mean() - a.mean(), "t": t,
                     "df": df, "p.adj": min(p, 1.0)})
    out = pd.DataFrame(rows)
    out["p.signif"] = [signif(p) for p in out["p.adj"]]
    return out


def dunn(data, levels, method="holm"):
    """Dunn's test after Kruskal-Wallis (tie-corrected), p adjusted (Holm by default, as ggstatsplot)."""
    allv = np.concatenate(data)
    N = len(allv)
    ranks = stats.rankdata(allv)
    _, counts = np.unique(allv, return_counts=True)
    tie = (counts ** 3 - counts).sum() / (12 * (N - 1))
    mean_r, start = [], 0
    for g in data:
        mean_r.append(ranks[start:start + len(g)].mean())
        start += len(g)
    rows = []
    for i, j in itertools.combinations(range(len(levels)), 2):
        se = math.sqrt((N * (N + 1) / 12 - tie) * (1 / len(data[i]) + 1 / len(data[j])))
        z = (mean_r[j] - mean_r[i]) / se
        rows.append({"group1": levels[i], "group2": levels[j], "z": z, "p": 2 * stats.norm.sf(abs(z))})
    out = pd.DataFrame(rows)
    out["p.adj"] = p_adjust(out["p"].to_numpy(), method)
    out["p.signif"] = [signif(p) for p in out["p.adj"]]
    return out


def welch_anova(data):
    """Welch's heteroscedastic one-way ANOVA (R oneway.test var.equal = FALSE): F, df1, df2, p."""
    n = np.array([len(g) for g in data], float)
    m = np.array([g.mean() for g in data])
    v = np.array([g.var(ddof=1) for g in data])
    w = n / v
    k = len(data)
    mw = (w * m).sum() / w.sum()
    A = (w * (m - mw) ** 2).sum() / (k - 1)
    lam = ((1 - w / w.sum()) ** 2 / (n - 1)).sum()
    B = 1 + 2 * (k - 2) / (k ** 2 - 1) * lam
    F = A / B
    df2 = (k ** 2 - 1) / (3 * lam)
    return float(F), k - 1, float(df2), float(stats.f.sf(F, k - 1, df2))


def between_stats(df, x, y, kind="parametric", order=None):
    """The statistics ggbetweenstats writes on its plot: (subtitle, pairwise table, details dict)."""
    levels, data = _groups(df, x, y, order)
    keep = [(lv, g) for lv, g in zip(levels, data) if len(g) >= 2]
    levels, data = [k for k, _ in keep], [g for _, g in keep]
    N = sum(len(g) for g in data)
    if len(levels) < 2:
        raise ValueError("Needs at least two groups with two or more values.")
    if kind == "parametric":
        if len(levels) == 2:
            a, b = data
            r = stats.ttest_ind(b, a, equal_var=False)
            dfw = r.df
            sp = math.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (N - 2))
            g = (b.mean() - a.mean()) / sp * (1 - 3 / (4 * (N - 2) - 1))
            se = math.sqrt(N / (len(a) * len(b)) + g ** 2 / (2 * N))
            sub = (f"t_Welch({dfw:.2f}) = {r.statistic:.2f}, {fmt_p(r.pvalue)}, Hedges' g = {g:.2f}, "
                   f"CI95% [{g - 1.96 * se:.2f}, {g + 1.96 * se:.2f}], n = {N}")
            pw = pd.DataFrame([{"group1": levels[0], "group2": levels[1], "p.adj": r.pvalue,
                                "p.signif": signif(r.pvalue)}])
            return sub, pw, {"p": r.pvalue}
        F, d1, d2, p = welch_anova(data)
        omega = max(0.0, d1 * (F - 1) / (d1 * (F - 1) + N))
        sub = f"F_Welch({d1}, {d2:.2f}) = {F:.2f}, {fmt_p(p)}, ω²p = {omega:.2f}, n = {N}"
        return sub, games_howell(data, levels), {"p": p}
    if len(levels) == 2:
        a, b = data
        r = stats.mannwhitneyu(b, a, alternative="two-sided")
        rb = 2 * r.statistic / (len(a) * len(b)) - 1
        sub = f"W_Mann-Whitney = {r.statistic:.1f}, {fmt_p(r.pvalue)}, r_rank-biserial = {rb:.2f}, n = {N}"
        pw = pd.DataFrame([{"group1": levels[0], "group2": levels[1], "p.adj": r.pvalue,
                            "p.signif": signif(r.pvalue)}])
        return sub, pw, {"p": r.pvalue}
    H, p = stats.kruskal(*data)
    eps = H * (N + 1) / (N ** 2 - 1)
    sub = f"χ²_Kruskal-Wallis({len(levels) - 1}) = {H:.2f}, {fmt_p(p)}, ε²_ordinal = {eps:.2f}, n = {N}"
    return sub, dunn(data, levels), {"p": p}


def betweenstats_figure(df, x, y, kind="parametric", cols=None, order=None, show_pairs="significant",
                        seed=1):
    """ggbetweenstats-like: violin + box + jittered points, means labelled, statistics in the subtitle and
    pairwise brackets (Games-Howell or Dunn-Holm)."""
    sub, pw, _ = between_stats(df, x, y, kind, order)
    levels, data = _groups(df, x, y, order)
    cols = cols or hue_pal(len(levels))
    rng = np.random.default_rng(seed)
    fig = go.Figure()
    for i, (lv, g) in enumerate(zip(levels, data)):
        c = cols[i % len(cols)]
        fig.add_violin(x=[i] * len(g), y=g, width=0.8, line_color="#888", fillcolor="rgba(0,0,0,0)",
                       points=False, showlegend=False, hoverinfo="skip")
        fig.add_box(x=[i] * len(g), y=g, width=0.25, marker_color="#333", fillcolor="rgba(255,255,255,0.6)",
                    line=dict(width=1), boxpoints=False, showlegend=False)
        fig.add_scatter(x=i + rng.uniform(-0.15, 0.15, len(g)), y=g, mode="markers", name=str(lv),
                        marker=dict(color=c, size=8, opacity=0.75), showlegend=False)
        fig.add_scatter(x=[i], y=[g.mean()], mode="markers+text", marker=dict(color="#C00000", size=11),
                        text=[f"μ = {g.mean():.3g}"], textposition="middle right", showlegend=False)
    allv = np.concatenate(data)
    rng_y = np.ptp(allv) or 1.0
    shown = pw if show_pairs == "all" else pw[pw["p.signif"] != "ns"]
    if show_pairs != "none" and len(shown):
        add_brackets(fig, shown.assign(p=shown["p.adj"]), allv.max(), rng_y, label="p.adj", step=0.09,
                     positions={lv: i for i, lv in enumerate(levels)})
    fig.update_xaxes(tickvals=list(range(len(levels))), ticktext=[f"{lv}<br>(n = {len(g)})"
                                                                  for lv, g in zip(levels, data)], title=x)
    test = ("Games-Howell" if kind == "parametric" else "Dunn") if len(levels) > 2 else \
        ("Welch t" if kind == "parametric" else "Mann-Whitney")
    fig.update_layout(title=dict(text=f"{y} by {x}<br><sup>{sub}</sup>"), yaxis_title=y, showlegend=False,
                      annotations=list(fig.layout.annotations) + [dict(
                          text=f"Pairwise: {test}" + (", Holm-adjusted" if kind != "parametric" and len(levels) > 2
                                                      else "") + f"; brackets: {show_pairs} comparisons",
                          xref="paper", yref="paper", x=1, y=-0.18, showarrow=False, xanchor="right",
                          font=dict(size=11, color="#555"))])
    return fig, sub, pw


def scatterstats(df, x, y, kind="parametric"):
    """ggscatterstats subtitle: Pearson (parametric) or Spearman correlation with CI (Fisher z), t / S, p, n."""
    d = df[[x, y]].dropna()
    n = len(d)
    if n < 4:
        raise ValueError("Needs at least 4 pairs.")
    if kind == "parametric":
        r, p = stats.pearsonr(d[x], d[y])
        t = r * math.sqrt((n - 2) / max(1e-12, 1 - r * r))
        lead = f"t({n - 2}) = {t:.2f}"
        name = "r_Pearson"
    else:
        r, p = stats.spearmanr(d[x], d[y])
        lead = f"S = {(n ** 3 - n) * (1 - r) / 6:.0f}"
        name = "ρ_Spearman"
    z, se = np.arctanh(np.clip(r, -0.999999, 0.999999)), 1 / math.sqrt(n - 3)
    lo, hi = np.tanh(z - 1.96 * se), np.tanh(z + 1.96 * se)
    return f"{lead}, {fmt_p(p)}, {name} = {r:.2f}, CI95% [{lo:.2f}, {hi:.2f}], n = {n}", float(r), float(p)


def scatterstats_figure(df, x, y, kind="parametric", colour="#1B9E77", bins=20):
    """ggscatterstats-like: points, linear fit with 95 % confidence band, marginal histograms and the
    correlation statistics in the subtitle."""
    sub, r, p = scatterstats(df, x, y, kind)
    d = df[[x, y]].dropna()
    fig = make_subplots(rows=2, cols=2, column_widths=[0.82, 0.18], row_heights=[0.18, 0.82],
                        shared_xaxes="columns", shared_yaxes="rows", horizontal_spacing=0.01,
                        vertical_spacing=0.01)
    fig.add_scatter(x=d[x], y=d[y], mode="markers", marker=dict(color=colour, size=8, opacity=0.8), row=2, col=1,
                    showlegend=False, name="Data")
    xs = np.linspace(d[x].min(), d[x].max(), 100)
    X = np.c_[np.ones(len(d)), d[x]]
    beta, *_ = np.linalg.lstsq(X, d[y], rcond=None)
    res = d[y] - X @ beta
    s2 = (res ** 2).sum() / (len(d) - 2)
    XtXi = np.linalg.inv(X.T @ X)
    Xs = np.c_[np.ones(len(xs)), xs]
    se = np.sqrt(np.einsum("ij,jk,ik->i", Xs, XtXi, Xs) * s2)
    tq = stats.t.ppf(0.975, len(d) - 2)
    fit = Xs @ beta
    fig.add_scatter(x=np.r_[xs, xs[::-1]], y=np.r_[fit + tq * se, (fit - tq * se)[::-1]], fill="toself",
                    fillcolor="rgba(120,120,120,0.25)", line=dict(width=0), hoverinfo="skip", showlegend=False,
                    row=2, col=1)
    fig.add_scatter(x=xs, y=fit, mode="lines", line=dict(color="#2C5AA0", width=2), showlegend=False, row=2, col=1,
                    name="Linear fit")
    fig.add_histogram(x=d[x], nbinsx=bins, marker_color="#E69F00", showlegend=False, row=1, col=1)
    fig.add_histogram(y=d[y], nbinsy=bins, marker_color="#56B4E9", showlegend=False, row=2, col=2)
    for (rr, cc) in ((1, 1), (2, 2)):
        fig.update_xaxes(showticklabels=cc == 1 and rr == 2, row=rr, col=cc)
    fig.update_xaxes(title=x, row=2, col=1)
    fig.update_yaxes(title=y, row=2, col=1)
    fig.update_xaxes(showticklabels=False, row=1, col=1)
    fig.update_yaxes(showticklabels=False, row=2, col=2)
    fig.update_layout(title=dict(text=f"{y} vs {x}<br><sup>{sub}</sup>"), bargap=0.05)
    return fig, sub


# ------------------------------------------------------------------------------------------------ repel labels
def repel(x, y, labels, xrange=None, yrange=None, width=900, height=500, font=12, iterations=300, seed=1,
          box_padding=4, point_padding=6, force=1.0, max_shift=120):
    """Label offsets (pixels, as Plotly annotation ax/ay) that keep labels off each other and off the points,
    pulled back towards their point (the idea of ggrepel's force-directed placement)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    if n == 0:
        return np.array([]), np.array([])
    xr = xrange or (np.nanmin(x), np.nanmax(x))
    yr = yrange or (np.nanmin(y), np.nanmax(y))
    sx = width / ((xr[1] - xr[0]) or 1)
    sy = height / ((yr[1] - yr[0]) or 1)
    px_, py_ = (x - xr[0]) * sx, (yr[1] - y) * sy  # pixels, y down
    w = np.array([max(1, len(str(s))) * font * 0.6 + 2 * box_padding for s in labels])
    h = np.full(n, font * 1.3 + 2 * box_padding)
    rng = np.random.default_rng(seed)
    ang = rng.uniform(0, 2 * np.pi, n)
    cx, cy = px_ + np.cos(ang) * 14, py_ - np.abs(np.sin(ang)) * 14 - h / 2
    for it in range(iterations):
        fx, fy = np.zeros(n), np.zeros(n)
        dx = cx[:, None] - cx[None, :]
        dy = cy[:, None] - cy[None, :]
        ox = (w[:, None] + w[None, :]) / 2 - np.abs(dx)
        oy = (h[:, None] + h[None, :]) / 2 - np.abs(dy)
        overlap = (ox > 0) & (oy > 0)
        np.fill_diagonal(overlap, False)
        push_x = np.where(overlap & (ox < oy), np.sign(dx + 1e-9) * ox, 0)
        push_y = np.where(overlap & (ox >= oy), np.sign(dy + 1e-9) * oy, 0)
        fx += push_x.sum(axis=1) * 0.5
        fy += push_y.sum(axis=1) * 0.5
        # labels away from all points
        qx = cx[:, None] - px_[None, :]
        qy = cy[:, None] - py_[None, :]
        inx = w[:, None] / 2 + point_padding - np.abs(qx)
        iny = h[:, None] / 2 + point_padding - np.abs(qy)
        hit = (inx > 0) & (iny > 0)
        fx += np.where(hit & (inx < iny), np.sign(qx + 1e-9) * inx, 0).sum(axis=1) * 0.5
        fy += np.where(hit & (inx >= iny), np.sign(qy + 1e-9) * iny, 0).sum(axis=1) * 0.5
        # spring back to the anchor
        fx += (px_ - cx) * 0.02 * force
        fy += (py_ - cy) * 0.02 * force
        cool = 1 - it / iterations
        cx += np.clip(fx, -10, 10) * cool
        cy += np.clip(fy, -10, 10) * cool
        cx = np.clip(cx, w / 2, width - w / 2)
        cy = np.clip(cy, h / 2, height - h / 2)
        sh = np.hypot(cx - px_, cy - py_)
        big = sh > max_shift
        cx[big] = px_[big] + (cx[big] - px_[big]) * max_shift / sh[big]
        cy[big] = py_[big] + (cy[big] - py_[big]) * max_shift / sh[big]
    return cx - px_, cy - py_


def add_repel_labels(fig, x, y, labels, font=12, width=900, height=None, colour="#222", segment="#777",
                     xlog=False, ylog=False):
    """Add labels placed by repel() as annotations with leader lines (geom_text_repel / geom_label_repel)."""
    height = height or (fig.layout.height or 500)
    plot_w, plot_h = width * 0.78, height * 0.72  # approximate plotting area
    xt = np.log10(np.asarray(x, float)) if xlog else np.asarray(x, float)
    yt = np.log10(np.asarray(y, float)) if ylog else np.asarray(y, float)
    pad_x, pad_y = 0.05 * (np.nanmax(xt) - np.nanmin(xt) or 1), 0.08 * (np.nanmax(yt) - np.nanmin(yt) or 1)
    ax, ay = repel(xt, yt, labels, (np.nanmin(xt) - pad_x, np.nanmax(xt) + pad_x),
                   (np.nanmin(yt) - pad_y, np.nanmax(yt) + pad_y), plot_w, plot_h, font)
    for xi, yi, lb, a, b in zip(x, y, labels, ax, ay):
        far = math.hypot(a, b) > 12
        fig.add_annotation(x=math.log10(xi) if xlog else xi, y=math.log10(yi) if ylog else yi, text=str(lb),
                           ax=a, ay=b, showarrow=True, arrowhead=0, arrowwidth=0.8,
                           arrowcolor=segment if far else "rgba(0,0,0,0)", font=dict(size=font, color=colour),
                           bgcolor="rgba(255,255,255,0.7)", standoff=3)
    return fig


# ------------------------------------------------------------------------------------------------ networks
def correlation_edges(df, cols, method="spearman", threshold=0.6, p_max=0.05):
    """Edges between variables whose |r| ≥ threshold and p ≤ p_max (correlation networks)."""
    rows = []
    for a, b in itertools.combinations(cols, 2):
        d = df[[a, b]].dropna()
        if len(d) < 4:
            continue
        r, p = (stats.spearmanr if method == "spearman" else stats.pearsonr)(d[a], d[b])
        if abs(r) >= threshold and p <= p_max:
            rows.append({"source": a, "target": b, "weight": float(r), "p": float(p)})
    return pd.DataFrame(rows, columns=["source", "target", "weight", "p"])


def _layout(nodes, edges, kind="Force-directed", seed=1, iterations=300):
    n = len(nodes)
    idx = {v: i for i, v in enumerate(nodes)}
    if kind == "Circle" or n < 3:
        t = np.linspace(0, 2 * np.pi, n, endpoint=False)
        return np.c_[np.cos(t), np.sin(t)]
    A = np.zeros((n, n))
    for s, t, w in edges:
        A[idx[s], idx[t]] = A[idx[t], idx[s]] = abs(w) or 1.0
    rng = np.random.default_rng(seed)
    if kind == "Spectral":
        L = np.diag(A.sum(1)) - A
        _, vec = np.linalg.eigh(L)
        return vec[:, 1:3] + rng.normal(0, 1e-6, (n, 2))
    pos = rng.uniform(-1, 1, (n, 2))
    k = math.sqrt(4.0 / n)
    t = 0.1
    for _ in range(iterations):  # Fruchterman-Reingold
        d = pos[:, None, :] - pos[None, :, :]
        dist = np.maximum(np.linalg.norm(d, axis=2), 1e-4)
        rep = (k * k / dist ** 2)[:, :, None] * d
        att = (A * dist / k)[:, :, None] * d
        disp = (rep - att).sum(axis=1)
        ln = np.maximum(np.linalg.norm(disp, axis=1), 1e-9)
        pos += disp / ln[:, None] * np.minimum(ln, t)[:, None]
        t *= 0.985
    return pos - pos.mean(0)


def communities(nodes, edges, seed=1):
    """Groups of densely linked nodes by label propagation (weighted)."""
    idx = {v: i for i, v in enumerate(nodes)}
    nb = {i: [] for i in range(len(nodes))}
    for s, t, w in edges:
        nb[idx[s]].append((idx[t], abs(w) or 1.0))
        nb[idx[t]].append((idx[s], abs(w) or 1.0))
    lab = list(range(len(nodes)))
    rng = np.random.default_rng(seed)
    for _ in range(50):
        changed = False
        for i in rng.permutation(len(nodes)):
            if not nb[i]:
                continue
            score = {}
            for j, w in nb[i]:
                score[lab[j]] = score.get(lab[j], 0) + w
            best = max(score.values())
            choice = min(k for k, v in score.items() if v == best)
            if choice != lab[i]:
                lab[i], changed = choice, True
        if not changed:
            break
    remap = {v: k for k, v in enumerate(dict.fromkeys(lab))}
    return [remap[v] for v in lab]


def network_figure(edges, layout="Force-directed", palette_name="Okabe-Ito (colour-blind safe)",
                   size_by_degree=True, label_nodes=True, title="Network", node_groups=None, seed=1):
    """ggraph-like network: edge width ∝ |weight|, blue positive / red negative weights, node size by degree,
    colour by community (or given groups)."""
    e = [(str(s), str(t), float(w)) for s, t, w in edges[["source", "target", "weight"]].itertuples(index=False)]
    nodes = list(dict.fromkeys([s for s, _, _ in e] + [t for _, t, _ in e]))
    if not nodes:
        raise ValueError("No edges to draw.")
    pos = _layout(nodes, e, layout, seed)
    idx = {v: i for i, v in enumerate(nodes)}
    deg = np.zeros(len(nodes))
    for s, t, _ in e:
        deg[idx[s]] += 1
        deg[idx[t]] += 1
    groups = [node_groups.get(v, "other") for v in nodes] if node_groups else communities(nodes, e, seed)
    glev = list(dict.fromkeys(groups))
    cols = colours(palette_name, len(glev))
    fig = go.Figure()
    wmax = max((abs(w) for *_, w in e), default=1) or 1
    signed = any(w < 0 for *_, w in e)
    for s, t, w in e:
        a, b = pos[idx[s]], pos[idx[t]]
        fig.add_scatter(x=[a[0], b[0]], y=[a[1], b[1]], mode="lines", hoverinfo="text",
                        text=f"{s} — {t}: {w:.3g}", showlegend=False,
                        line=dict(width=0.6 + 3.5 * abs(w) / wmax,
                                  color=("rgba(178,24,43,0.55)" if w < 0 else "rgba(33,102,172,0.55)") if signed
                                  else "rgba(90,90,90,0.5)"))
    for g, c in zip(glev, cols):
        m = [i for i, v in enumerate(groups) if v == g]
        fig.add_scatter(x=pos[m, 0], y=pos[m, 1], mode="markers+text" if label_nodes else "markers",
                        text=[nodes[i] for i in m], textposition="top center",
                        marker=dict(size=(10 + 4 * np.sqrt(deg[m])) if size_by_degree else 14, color=c,
                                    line=dict(color="white", width=1)),
                        name=f"Group {g + 1}" if isinstance(g, (int, np.integer)) else str(g),
                        hovertext=[f"{nodes[i]} (degree {int(deg[i])})" for i in m], hoverinfo="text")
    fig.update_xaxes(visible=False)
    fig.update_yaxes(visible=False, scaleanchor="x")
    fig.update_layout(title=title, plot_bgcolor="white", height=600)
    return fig, pd.DataFrame({"Node": nodes, "Degree": deg.astype(int), "Group": groups})


# ------------------------------------------------------------------------------------------------ Sankey
def sankey_figure(df, stages, value=None, palette_name="Tableau 10", title="Flows between categories"):
    """Sankey / alluvial diagram of how rows move between the categories of consecutive columns (ggsankey,
    ggalluvial). value: a numeric column to sum, or None to count rows."""
    if len(stages) < 2:
        raise ValueError("Choose at least two columns (stages).")
    d = df[stages + ([value] if value else [])].dropna(subset=stages).copy()
    d["_v"] = d[value] if value else 1.0
    labels, keys = [], {}
    for s in stages:
        for v in pd.unique(d[s].astype(str)):
            keys[(s, v)] = len(labels)
            labels.append(v)
    src, tgt, val, lcol = [], [], [], []
    node_cols = colours(palette_name, len(labels))
    for a, b in zip(stages[:-1], stages[1:]):
        g = d.groupby([d[a].astype(str), d[b].astype(str)])["_v"].sum()
        for (va, vb), v in g.items():
            src.append(keys[(a, va)])
            tgt.append(keys[(b, vb)])
            val.append(float(v))
            c = _rgb(node_cols[keys[(a, va)]]) * 255
            lcol.append(f"rgba({c[0]:.0f},{c[1]:.0f},{c[2]:.0f},0.4)")
    fig = go.Figure(go.Sankey(arrangement="snap",
                              node=dict(label=labels, color=node_cols, pad=14, thickness=16,
                                        line=dict(color="white", width=0.5)),
                              link=dict(source=src, target=tgt, value=val, color=lcol)))
    for i, s in enumerate(stages):
        fig.add_annotation(x=i / (len(stages) - 1), y=1.06, xref="paper", yref="paper", text=f"<b>{s}</b>",
                           showarrow=False)
    fig.update_layout(title=title, height=550, font_size=13)
    return fig


# ------------------------------------------------------------------------------------------------ distributions
def ridgeline_figure(df, x, group, cols=None, overlap=1.6, title=None, order=None):
    """ggridges::geom_density_ridges: one density curve per group, stacked and overlapping."""
    from scipy.stats import gaussian_kde
    d = df[[x, group]].dropna()
    levels = order or list(pd.unique(d[group]))
    cols = cols or hue_pal(len(levels))
    lo, hi = d[x].min(), d[x].max()
    span = hi - lo or 1
    xs = np.linspace(lo - 0.1 * span, hi + 0.1 * span, 300)
    dens = {}
    for g in levels:
        v = d.loc[d[group] == g, x].to_numpy(float)
        dens[g] = gaussian_kde(v)(xs) if len(v) > 1 and np.ptp(v) > 0 else np.zeros_like(xs)
    top = max(v.max() for v in dens.values()) or 1
    fig = go.Figure()
    for i, g in enumerate(levels):  # top row first, so lower ridges are drawn in front (as ggridges)
        base = len(levels) - 1 - i
        yv = base + overlap * dens[g] / top
        c = cols[i % len(cols)]
        fig.add_scatter(x=xs, y=np.full_like(xs, base), mode="lines", line=dict(width=0), hoverinfo="skip",
                        showlegend=False)
        fig.add_scatter(x=xs, y=yv, mode="lines", fill="tonexty", line=dict(color="black", width=0.8),
                        fillcolor=c, name=str(g), hoverinfo="name")
    fig.update_yaxes(tickvals=list(range(len(levels))), ticktext=[str(g) for g in reversed(levels)], title=group)
    fig.update_xaxes(title=x)
    fig.update_layout(title=title or f"{x} by {group}", showlegend=False, height=max(400, 70 * len(levels) + 150))
    return fig


def raincloud_figure(df, x, group, cols=None, title=None, order=None, seed=1):
    """Raincloud plot: half violin (cloud), box and jittered points (rain) per group, horizontal."""
    d = df[[x, group]].dropna()
    levels = order or list(pd.unique(d[group]))
    cols = cols or hue_pal(len(levels))
    rng = np.random.default_rng(seed)
    fig = go.Figure()
    for i, g in enumerate(levels):
        v = d.loc[d[group] == g, x].to_numpy(float)
        c = cols[i % len(cols)]
        fig.add_violin(x=v, y=[i] * len(v), orientation="h", side="positive", width=0.9, line_color=c,
                       fillcolor=c, opacity=0.6, points=False, showlegend=False, name=str(g))
        fig.add_box(x=v, y=[i - 0.12] * len(v), orientation="h", width=0.08, marker_color="black",
                    fillcolor="white", line=dict(width=1), boxpoints=False, showlegend=False, name=str(g))
        fig.add_scatter(x=v, y=i - 0.28 + rng.uniform(-0.07, 0.07, len(v)), mode="markers",
                        marker=dict(color=c, size=6, opacity=0.7), showlegend=False, name=str(g))
    fig.update_yaxes(tickvals=list(range(len(levels))), ticktext=[str(g) for g in levels], title=group)
    fig.update_xaxes(title=x)
    fig.update_layout(title=title or f"{x} by {group}", height=max(400, 110 * len(levels) + 120))
    return fig


# ------------------------------------------------------------------------------------------------ panels
def compose(figs, ncol=2, labels="A", titles=None, widths=None, heights=None, height_per_row=420,
            shared_legend=True):
    """Several charts in one figure (patchwork / cowplot::plot_grid) with panel labels A, B, C (or a, b, c).
    Charts made of several panels themselves (e.g. with marginal histograms) contribute their main panel."""
    n = len(figs)
    if n == 0:
        raise ValueError("No charts in the panel.")
    nrow = math.ceil(n / ncol)
    specs = [[{"type": "domain"} if _is_domain(figs[r * ncol + c]) else {} if r * ncol + c < n else None
              for c in range(ncol)] for r in range(nrow)]
    sub = titles or [f.layout.title.text.split("<br>")[0] if f.layout.title.text else "" for f in figs]
    out = make_subplots(rows=nrow, cols=ncol, specs=specs, subplot_titles=sub + [""] * (nrow * ncol - n),
                        column_widths=widths, row_heights=heights, horizontal_spacing=0.08,
                        vertical_spacing=0.12 if nrow > 1 else 0.05)
    seen = set()
    for k, f in enumerate(figs):
        r, c = k // ncol + 1, k % ncol + 1
        main_x = "x"
        if any(getattr(tr, "xaxis", None) not in (None, "x") for tr in f.data):  # multi-panel: keep the largest
            counts = pd.Series([getattr(tr, "xaxis", "x") or "x" for tr in f.data]).value_counts()
            main_x = counts.index[0]
        for tr in f.data:
            if getattr(tr, "xaxis", None) not in (None, main_x) and not _is_domain(f):
                continue
            t = go.Figure(tr).data[0]
            if shared_legend and t.name in seen:
                t.showlegend = False
            if t.name:
                seen.add(t.name)
            if not _is_domain(f):
                t.update(xaxis=None, yaxis=None)
            out.add_trace(t, row=r, col=c)
        if not _is_domain(f):
            ax_name = "xaxis" if main_x == "x" else "xaxis" + main_x[1:]
            src_x = f.layout[ax_name]
            src_y = f.layout["yaxis" if main_x == "x" else "yaxis" + str(int(main_x[1:]) if main_x[1:] else "")]
            out.update_xaxes(title=src_x.title.text, type=src_x.type, tickvals=src_x.tickvals,
                             ticktext=src_x.ticktext, row=r, col=c)
            out.update_yaxes(title=src_y.title.text, type=src_y.type, tickvals=src_y.tickvals,
                             ticktext=src_y.ticktext, range=src_y.range, row=r, col=c)
            if src_x.categoryarray is not None:
                out.update_xaxes(categoryorder="array", categoryarray=src_x.categoryarray, row=r, col=c)
            for shp in f.layout.shapes or []:  # brackets and reference lines
                if (shp.xref or "x") == "x" and (shp.yref or "y") == "y":
                    out.add_shape(shp.to_plotly_json(), row=r, col=c)
            for ann in f.layout.annotations or []:  # bracket labels, point labels
                if (ann.xref or "x") == "x" and (ann.yref or "y") == "y":
                    a = ann.to_plotly_json()
                    a.pop("xref", None)
                    a.pop("yref", None)
                    out.add_annotation(a, row=r, col=c)
        if labels != "none":
            tag = chr(ord(labels) + k)
            dom_x = out.layout[f"xaxis{'' if k == 0 else k + 1}"].domain if not _is_domain(f) else (
                (c - 1) / ncol, c / ncol)
            dom_y = out.layout[f"yaxis{'' if k == 0 else k + 1}"].domain if not _is_domain(f) else (
                1 - r / nrow, 1 - (r - 1) / nrow)
            out.add_annotation(text=f"<b>{tag}</b>", xref="paper", yref="paper", x=max(dom_x[0] - 0.05, 0),
                               y=dom_y[1] + 0.06 / nrow, showarrow=False, font=dict(size=20),
                               xanchor="left", yanchor="bottom")
    out.update_layout(height=height_per_row * nrow, showlegend=True, legend=dict(orientation="h", y=-0.08))
    return out


def _is_domain(f):
    return any(tr.type in ("pie", "sankey", "parcoords", "table") for tr in f.data)
