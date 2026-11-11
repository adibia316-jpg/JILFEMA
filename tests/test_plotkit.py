"""Checks of the R-style plot options: palettes equal ggplot2, p-value adjustments equal R p.adjust, pairwise tests
equal pingouin (Games-Howell), statsmodels (Welch ANOVA) and scikit-posthocs (Dunn-Holm), and the figure helpers
(brackets, repelled labels, networks, Sankey, panels) build valid charts. Run with: python tests/test_plotkit.py"""

import os
import sys

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.io as pio

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import heatmap as H  # noqa: E402
from jilfema import plotkit as K  # noqa: E402


def _data():
    rng = np.random.default_rng(3)
    return pd.DataFrame({"g": np.repeat(["a", "b", "c", "d"], [8, 12, 10, 15]),
                         "y": np.r_[rng.normal(10, 1, 8), rng.normal(11, 3, 12), rng.normal(12.5, 1.5, 10),
                                    rng.normal(10.5, 2, 15)]})


def test_ggplot2_hue_palette():
    assert K.hue_pal(2) == ["#F8766D", "#00BFC4"]
    assert K.hue_pal(3) == ["#F8766D", "#00BA38", "#619CFF"]
    assert K.hue_pal(4) == ["#F8766D", "#7CAE00", "#00BFC4", "#C77CFF"]
    assert len(K.colours("viridis", 7)) == 7 and K.colours("viridis", 2) == ["#440154", "#FDE725"]


def test_p_adjust_equals_r():
    p = [0.01, 0.02, 0.03, 0.04, 0.05]
    assert np.allclose(K.p_adjust(p, "holm"), [0.05, 0.08, 0.09, 0.09, 0.09])
    assert np.allclose(K.p_adjust(p, "BH"), [0.05] * 5)
    assert np.allclose(K.p_adjust(p, "bonferroni"), [0.05, 0.1, 0.15, 0.2, 0.25])
    assert [K.signif(v) for v in (0.00001, 0.0005, 0.005, 0.03, 0.2)] == ["****", "***", "**", "*", "ns"]


def test_pairwise_tests_equal_reference_packages():
    lv, data = K._groups(_data(), "g", "y")
    gh = K.games_howell(data, lv)  # pingouin.pairwise_gameshowell
    assert np.allclose(gh["p.adj"], [0.464031, 0.000288, 0.939039, 0.323688, 0.699711, 0.000580], atol=1e-6)
    F, d1, d2, p = K.welch_anova(data)  # statsmodels anova_oneway(use_var="unequal") = R oneway.test
    assert abs(F - 12.596063740098185) < 1e-9 and abs(d2 - 21.46139516124392) < 1e-9 and abs(p - 5.787173958964222e-05) < 1e-12
    du = K.dunn(data, lv)  # scikit_posthocs.posthoc_dunn(p_adjust="holm")
    assert np.allclose(du["p.adj"], [0.566901, 0.001274, 0.780217, 0.027496, 0.780217, 0.003600], atol=1e-6)


def test_between_and_scatter_statistics():
    sub, pw, _ = K.between_stats(_data(), "g", "y")
    assert sub.startswith("F_Welch(3, 21.46) = 12.60") and len(pw) == 6
    sub, pw, _ = K.between_stats(_data(), "g", "y", "nonparametric")
    assert "Kruskal-Wallis" in sub and "p.adj" in pw
    two = _data()[lambda d: d.g.isin(["a", "c"])]
    sub, pw, _ = K.between_stats(two, "g", "y")
    assert sub.startswith("t_Welch") and "Hedges' g" in sub
    rng = np.random.default_rng(1)
    d = pd.DataFrame({"x": rng.normal(size=50)})
    d["y"] = d.x * 0.6 + rng.normal(size=50)
    sub, r, p = K.scatterstats(d, "x", "y")
    assert abs(r - np.corrcoef(d.x, d.y)[0, 1]) < 1e-12 and "CI95%" in sub


def test_figures_build():
    d = _data()
    fig = px.box(d, x="g", y="y")
    K.add_brackets(fig, K.compare_means(d, "g", "y"), d.y.max(), np.ptp(d.y))
    assert len(fig.layout.shapes) == 18 and len(fig.layout.annotations) == 6
    f1, _, _ = K.betweenstats_figure(d, "g", "y")
    f2, _ = K.scatterstats_figure(pd.DataFrame({"a": range(10), "b": np.arange(10) ** 1.5}), "a", "b")
    f3 = K.ridgeline_figure(d, "y", "g")
    f4 = K.raincloud_figure(d, "y", "g")
    panel = K.compose([f1, f2, fig, f3], 2)
    assert len(panel.data) > 20 and any(a.text == "<b>D</b>" for a in panel.layout.annotations)
    assert any(a.text == "ns" or "p" in str(a.text) for a in panel.layout.annotations)  # bracket labels kept
    assert f4.data


def test_repel_separates_labels():
    x = np.r_[np.zeros(6), 5]
    y = np.r_[np.zeros(6), 5]
    ax, ay = K.repel(x, y, [f"label {i}" for i in range(7)], (-1, 6), (-1, 6), 600, 400)
    cx, cy = x * 600 / 7 + 600 / 7 + ax, (6 - y) * 400 / 7 + ay
    boxes_overlap = 0
    for i in range(6):
        for j in range(i + 1, 6):
            boxes_overlap += abs(cx[i] - cx[j]) < 40 and abs(cy[i] - cy[j]) < 14
    assert boxes_overlap <= 2  # six labels on the same point end up apart


def test_network_sankey_heatmap_themes():
    rng = np.random.default_rng(2)
    base = rng.normal(size=60)
    df = pd.DataFrame({"A": base, "B": base + rng.normal(0, .3, 60), "C": -base + rng.normal(0, .3, 60),
                       "D": rng.normal(size=60), "E": rng.normal(size=60)})
    e = K.correlation_edges(df, list(df.columns), threshold=0.6)
    assert {(a, b) for a, b in zip(e.source, e.target)} >= {("A", "B"), ("A", "C"), ("B", "C")}
    assert (e.set_index(["source", "target"]).loc[("A", "C"), "weight"] < 0)
    fig, nodes = K.network_figure(e)
    assert set(nodes.Node) == {"A", "B", "C"}
    sk = pd.DataFrame({"s": list("xxyy"), "t": list("pqpp"), "v": [1, 2, 3, 4]})
    f = K.sankey_figure(sk, ["s", "t"], "v")
    assert sum(f.data[0].link.value) == 10
    X = H.transform(df, "z-score of each feature")
    hm, rows, cols = H.figure_annotated(X, pd.DataFrame({"grp": ["u", "v"] * 30}))
    assert len(rows) == 60 and len(cols) == 5
    for name in K.THEMES:
        assert name in pio.templates
    sc = px.scatter(df, x="A", y="B")
    K.apply_base_style(sc, cex=2, pch=17, alpha=0.5)
    assert sc.data[0].marker.symbol == "triangle-up" and sc.data[0].marker.size == 16


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
