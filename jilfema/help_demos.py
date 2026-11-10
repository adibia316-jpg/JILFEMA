"""Demo charts for the ❓ Help page: what each module produces, drawn from the built-in example data sets.
Each demo is (title, where to find it, example data set to try it with, function returning a Plotly figure or an
SVG string)."""

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from jilfema.common import EXAMPLES

BLUE, RED, GREEN, GOLD, GREY = "#1f6f8b", "#d1495b", "#2a9d8f", "#e9c46a", "#555"


def _ex(name):
    return EXAMPLES[name]()


def _marker(fig, x, label, color, y0, y1):
    """Vertical marker drawn as a trace, so it is placed correctly on log axes too (shapes are not)."""
    fig.add_scatter(x=[x, x], y=[y0, y1], mode="lines+text", text=["", label], textposition="top right",
                    line=dict(color=color, dash="dot", width=1.5), textfont=dict(color=color), name=label)


# ---------------------------------------------------------------- descriptive / tests / regression

def descriptive_hist():
    d = _ex("Interlaboratory results (groups)")
    fig = px.histogram(d, x="Result_mg_kg", color="Lab", marginal="box", barmode="overlay", opacity=0.7)
    fig.update_layout(title="Distribution by group (histogram + box plot)")
    return fig


def tests_means():
    d = _ex("Interlaboratory results (groups)")
    g = d.groupby("Lab")["Result_mg_kg"]
    m, s, n = g.mean(), g.std(), g.size()
    from scipy import stats
    ci = stats.t.ppf(0.975, n - 1) * s / np.sqrt(n)
    fig = go.Figure()
    fig.add_box(x=d["Lab"], y=d["Result_mg_kg"], boxpoints="all", jitter=0.4, marker_color=GREY,
                line_color="#bbb", name="results")
    fig.add_scatter(x=m.index, y=m, error_y=dict(array=ci), mode="markers", marker=dict(size=11, color=RED),
                    name="mean ± 95 % CI")
    fig.update_layout(title="Compare groups (ANOVA / t-tests): results and means with 95 % CI",
                      yaxis_title="Result (mg/kg)")
    return fig


def regression_corr():
    d = _ex("Water samples (multivariate)").select_dtypes("number")
    c = d.corr()
    fig = px.imshow(c, text_auto=".2f", color_continuous_scale="RdBu_r", zmin=-1, zmax=1)
    fig.update_layout(title="Correlation matrix (Pearson r)")
    return fig


def regression_fit():
    d = _ex("Water samples (multivariate)")
    x, y = d["Ca"].to_numpy(float), d["Mg"].to_numpy(float)
    b, a = np.polyfit(x, y, 1)
    r2 = np.corrcoef(x, y)[0, 1] ** 2
    fig = make_subplots(rows=1, cols=2, subplot_titles=("Fit", "Residuals"))
    fig.add_scatter(x=x, y=y, mode="markers", marker_color=BLUE, name="samples", row=1, col=1)
    xs = np.linspace(x.min(), x.max(), 50)
    fig.add_scatter(x=xs, y=a + b * xs, mode="lines", line_color=RED, name=f"y = {a:.2f} + {b:.3f}x, R² = {r2:.3f}",
                    row=1, col=1)
    fig.add_scatter(x=x, y=y - (a + b * x), mode="markers", marker_color=GREY, showlegend=False, row=1, col=2)
    fig.add_hline(y=0, line_dash="dash", row=1, col=2)
    fig.update_layout(title="Simple regression with residual plot", legend=dict(orientation="h", y=-0.2))
    return fig


# ---------------------------------------------------------------- calibration

def calibration_curve():
    from jilfema.common import add_equation, equation_text
    d = _ex("Calibration curve (HPLC)")
    x, y = d.iloc[:, 0].to_numpy(float), d.iloc[:, 1].to_numpy(float)
    b, a = np.polyfit(x, y, 1)
    res = y - (a + b * x)
    syx = np.sqrt(np.sum(res ** 2) / (len(x) - 2))
    lod, loq = 3.3 * syx / b, 10 * syx / b
    fig = make_subplots(rows=2, cols=1, row_heights=[0.7, 0.3], shared_xaxes=True, vertical_spacing=0.06)
    fig.add_scatter(x=x, y=y, mode="markers", marker=dict(color=BLUE, size=8), name="standards", row=1, col=1)
    xs = np.linspace(0, x.max(), 50)
    fig.add_scatter(x=xs, y=a + b * xs, mode="lines", line_color=RED, name=f"y = {a:.1f} + {b:.2f}x", row=1, col=1)
    for v, lab, col in ((lod, "LOD", GOLD), (loq, "LOQ", GREEN)):
        fig.add_vline(x=v, line_dash="dot", line_color=col, annotation_text=f"{lab} {v:.2f}", row=1, col=1)
    fig.add_scatter(x=x, y=100 * res / (a + b * x), mode="markers", marker_color=GREY, name="residual %",
                    row=2, col=1)
    fig.add_hline(y=0, line_dash="dash", row=2, col=1)
    fig.update_yaxes(title_text="Peak area", row=1, col=1)
    fig.update_yaxes(title_text="Residual (%)", row=2, col=1)
    fig.update_xaxes(title_text="Concentration (µg/L)", row=2, col=1)
    fig.update_layout(title="Calibration line with LOD/LOQ and relative residuals", height=520)
    r2 = 1 - np.sum(res ** 2) / np.sum((y - y.mean()) ** 2)
    add_equation(fig, equation_text([a, b]), r2, ["On the chart", "In the legend"], fit_trace=1)
    return fig


# ---------------------------------------------------------------- DoE

def doe_pareto():
    d = _ex("2³ factorial DoE (extraction)")
    fac = ["pH", "Temperature_C", "Extraction_time_min"]
    X = d[fac].to_numpy(float)
    c = (X - X.mean(0)) / (np.ptp(X, 0) / 2)
    y = d["Recovery_pct"].to_numpy(float)
    terms = {"pH": c[:, 0], "Temperature": c[:, 1], "Time": c[:, 2], "pH×Temp": c[:, 0] * c[:, 1],
             "pH×Time": c[:, 0] * c[:, 2], "Temp×Time": c[:, 1] * c[:, 2]}
    A = np.column_stack([np.ones(len(y))] + list(terms.values()))
    coef = np.linalg.lstsq(A, y, rcond=None)[0][1:]
    eff = pd.Series(2 * coef, index=list(terms)).sort_values(key=abs)
    fig = go.Figure(go.Bar(x=eff.abs(), y=eff.index, orientation="h",
                           marker_color=[RED if v < 0 else BLUE for v in eff],
                           text=[f"{v:+.2f}" for v in eff], textposition="outside"))
    fig.update_layout(title="Pareto chart of effects (red = negative)", xaxis_title="|Effect| on recovery (%)")
    return fig


def doe_contour():
    d = _ex("HPLC method CCD (2 responses)")
    x1, x2, y = d["Acetonitrile_pct"].to_numpy(float), d["pH"].to_numpy(float), d["Resolution"].to_numpy(float)
    A = np.column_stack([np.ones_like(x1), x1, x2, x1 * x2, x1 ** 2, x2 ** 2])
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    g1, g2 = np.meshgrid(np.linspace(x1.min(), x1.max(), 60), np.linspace(x2.min(), x2.max(), 60))
    z = b[0] + b[1] * g1 + b[2] * g2 + b[3] * g1 * g2 + b[4] * g1 ** 2 + b[5] * g2 ** 2
    fig = go.Figure(go.Contour(x=g1[0], y=g2[:, 0], z=z, colorscale="Viridis", contours=dict(showlabels=True),
                               colorbar=dict(title="Resolution")))
    fig.add_scatter(x=x1, y=x2, mode="markers", marker=dict(color="white", line=dict(color="black", width=1)),
                    name="runs")
    fig.update_layout(title="Response surface (contour) from a central composite design",
                      xaxis_title="Acetonitrile (%)", yaxis_title="pH")
    return fig


def doe_surface():
    d = _ex("HPLC method CCD (2 responses)")
    x1, x2, y = d["Acetonitrile_pct"].to_numpy(float), d["pH"].to_numpy(float), d["Resolution"].to_numpy(float)
    A = np.column_stack([np.ones_like(x1), x1, x2, x1 * x2, x1 ** 2, x2 ** 2])
    b = np.linalg.lstsq(A, y, rcond=None)[0]
    g1, g2 = np.meshgrid(np.linspace(x1.min(), x1.max(), 40), np.linspace(x2.min(), x2.max(), 40))
    z = b[0] + b[1] * g1 + b[2] * g2 + b[3] * g1 * g2 + b[4] * g1 ** 2 + b[5] * g2 ** 2
    fig = go.Figure(go.Surface(x=g1, y=g2, z=z, colorscale="Viridis", showscale=False))
    fig.update_layout(title="3D response surface", scene=dict(xaxis_title="ACN (%)", yaxis_title="pH",
                                                              zaxis_title="Resolution"), height=500)
    return fig


def doe_ternary():
    d = _ex("Solvent mixture design")
    fig = px.scatter_ternary(d, a="Methanol", b="Acetonitrile", c="Water", color="Extraction_yield_pct",
                             size=[12] * len(d), color_continuous_scale="Viridis")
    fig.update_layout(title="Mixture design (ternary diagram) coloured by yield")
    return fig


# ---------------------------------------------------------------- multivariate

def _pca():
    d = _ex("Water samples (multivariate)")
    X = d.select_dtypes("number").to_numpy(float)
    Z = (X - X.mean(0)) / X.std(0, ddof=1)
    U, S, Vt = np.linalg.svd(Z, full_matrices=False)
    return d, U * S, Vt.T, S ** 2 / np.sum(S ** 2) * 100, list(d.select_dtypes("number").columns)


def pca_scores():
    d, T, P, ev, cols = _pca()
    fig = px.scatter(x=T[:, 0], y=T[:, 1], color=d["Origin"], hover_name=d["Sample"])
    fig.update_traces(marker=dict(size=10))
    fig.update_layout(title="PCA scores plot (samples)", xaxis_title=f"PC1 ({ev[0]:.1f} %)",
                      yaxis_title=f"PC2 ({ev[1]:.1f} %)")
    return fig


def pca_loadings():
    d, T, P, ev, cols = _pca()
    fig = go.Figure()
    for i, c in enumerate(cols):
        fig.add_annotation(x=P[i, 0], y=P[i, 1], ax=0, ay=0, axref="x", ayref="y", showarrow=True, arrowhead=2,
                           arrowcolor=BLUE)
        fig.add_annotation(x=P[i, 0] * 1.12, y=P[i, 1] * 1.12, text=c, showarrow=False)
    fig.add_scatter(x=P[:, 0], y=P[:, 1], mode="markers", marker=dict(size=1), showlegend=False)
    fig.update_layout(title="PCA loadings (variables)", xaxis_title="PC1 loading", yaxis_title="PC2 loading",
                      xaxis=dict(range=[-1, 1]), yaxis=dict(range=[-1, 1]))
    return fig


def hca_dendrogram():
    import plotly.figure_factory as ff
    d = _ex("Water samples (multivariate)")
    X = d.select_dtypes("number").to_numpy(float)
    Z = (X - X.mean(0)) / X.std(0, ddof=1)
    fig = ff.create_dendrogram(Z, labels=d["Sample"].astype(str).tolist())
    fig.update_layout(title="Hierarchical clustering (dendrogram)", height=420)
    return fig


# ---------------------------------------------------------------- kinetics

def kinetics_decay():
    from scipy.optimize import curve_fit
    d = _ex("Degradation kinetics (parent → TP)")
    t, c = d["Time_h"].to_numpy(float), d["Parent_ug_L"].to_numpy(float)
    (c0, k), _ = curve_fit(lambda t, c0, k: c0 * np.exp(-k * t), t, c, p0=(c[0], 0.1))
    ts = np.linspace(0, t.max(), 100)
    fig = go.Figure()
    fig.add_scatter(x=t, y=c, mode="markers", marker=dict(size=9, color=BLUE), name="parent (measured)")
    fig.add_scatter(x=ts, y=c0 * np.exp(-k * ts), mode="lines", line_color=RED,
                    name=f"first order, k = {k:.3f} /h")
    fig.add_vline(x=np.log(2) / k, line_dash="dot", annotation_text=f"DT50 = {np.log(2) / k:.1f} h")
    fig.update_layout(title="Degradation: first-order fit and half-life", xaxis_title="Time (h)",
                      yaxis_title="Concentration (µg/L)")
    return fig


def kinetics_tp():
    d = _ex("Degradation kinetics (parent → TP)")
    fig = go.Figure()
    fig.add_scatter(x=d["Time_h"], y=d["Parent_ug_L"], mode="lines+markers", name="parent", line_color=BLUE)
    fig.add_scatter(x=d["Time_h"], y=d["TP1_ug_L"], mode="lines+markers", name="transformation product",
                    line_color=GREEN)
    fig.update_layout(title="Parent → transformation product (formation and decline)", xaxis_title="Time (h)",
                      yaxis_title="Concentration (µg/L)")
    return fig


# ---------------------------------------------------------------- water

def water_trend():
    from jilfema import water
    d = _ex("Wastewater treatment plant (2 years)")
    site = d["Site"].iloc[-1]
    s = d[d["Site"] == site].sort_values("Date")
    dates = pd.to_datetime(s["Date"])
    y = pd.to_numeric(s["COD (mg/L)"], errors="coerce")
    mk = water.mann_kendall(dates, y)
    t = dates.dt.year + (dates.dt.dayofyear - 1) / 365.25
    fig = go.Figure()
    fig.add_scatter(x=dates, y=y, mode="markers+lines", line=dict(color="#bbb"), marker_color=BLUE, name="COD")
    fig.add_scatter(x=dates, y=mk["intercept"] + mk["slope_per_year"] * t, mode="lines", line_color=RED,
                    name=f"Sen slope {mk['slope_per_year']:+.2f} mg/L per year ({mk['trend']}, p = {mk['p']:.3f})")
    fig.update_layout(title=f"Trend over time — Mann-Kendall and Sen slope ({site})", yaxis_title="COD (mg/L)",
                      legend=dict(orientation="h", y=-0.2))
    return fig


def water_sites():
    d = _ex("Wastewater treatment plant (2 years)")
    fig = px.box(d, x="Site", y="COD (mg/L)", points="all", color="Site")
    fig.update_layout(title="Influent vs effluent (treatment performance)", showlegend=False)
    return fig


# ---------------------------------------------------------------- ecotox

def eco_dose_response():
    from jilfema import ecotox
    d = _ex("Daphnia immobilisation (OECD 202)")
    fit = ecotox.fit_quantal(d["Concentration_mg_L"], d["Immobile"], d["Exposed"])
    xs = np.logspace(np.log10(d.loc[d["Concentration_mg_L"] > 0, "Concentration_mg_L"].min() / 2),
                     np.log10(d["Concentration_mg_L"].max() * 1.5), 200)
    lo, hi = fit.band(xs)
    e50 = fit.ecx(50)
    e10 = fit.ecx(10)
    pos = d[d["Concentration_mg_L"] > 0]
    fig = go.Figure()
    fig.add_scatter(x=np.r_[xs, xs[::-1]], y=100 * np.r_[hi, lo[::-1]], fill="toself", line=dict(width=0),
                    fillcolor="rgba(31,111,139,0.15)", name="95 % confidence band")
    fig.add_scatter(x=xs, y=100 * fit.predict(xs), mode="lines", line_color=BLUE, name="log-logistic fit")
    fig.add_scatter(x=pos["Concentration_mg_L"], y=100 * pos["Immobile"] / pos["Exposed"], mode="markers",
                    marker=dict(color=GREY, size=8), name="observed")
    for v, lab, col in ((e50[0], "EC50", RED), (e10[0], "EC10", GOLD)):
        _marker(fig, v, f"{lab} {v:.2f} mg/L", col, 0, 100)
    fig.update_layout(title="Dose-response curve with EC10 and EC50 (Daphnia, OECD 202)", xaxis_type="log",
                      xaxis_title="Concentration (mg/L)", yaxis_title="Immobilised (%)",
                      legend=dict(orientation="h", y=-0.25))
    return fig


def eco_ssd():
    from jilfema import ecotox
    d = _ex("Boron SSD (CCME, 28 species, real data)")
    v = np.sort(d["Value_mg_L"].to_numpy(float))
    fit = ecotox.SSDFit("Log-normal", v)
    hc5 = fit.hc(0.05)
    hc5 = hc5[0] if isinstance(hc5, (tuple, list, np.ndarray)) else hc5
    xs = np.logspace(np.log10(v.min() / 3), np.log10(v.max() * 3), 200)
    pp = ecotox.plotting_positions(len(v))
    grp = d.sort_values("Value_mg_L")["Taxonomic group"]
    fig = px.scatter(x=v, y=100 * pp, color=grp.to_numpy(), hover_name=d.sort_values("Value_mg_L")["Species"])
    fig.add_scatter(x=xs, y=100 * fit.cdf(xs), mode="lines", line_color=GREY, name="log-normal SSD")
    _marker(fig, float(hc5), f"HC5 = {float(hc5):.2f} mg/L", RED, 0, 100)
    fig.update_layout(title="Species sensitivity distribution (boron, 28 species) with HC5", xaxis_type="log",
                      xaxis_title="Toxicity value (mg/L)", yaxis_title="Species affected (%)")
    return fig


def eco_growth():
    d = _ex("Cyanobacteria growth test (OECD 201, time course)")
    m = d.groupby(["Concentration_mg_L", "Time_d"])["Fluorescence_RFU"].mean().reset_index()
    fig = px.line(m, x="Time_d", y="Fluorescence_RFU", color=m["Concentration_mg_L"].astype(str), markers=True,
                  log_y=True)
    fig.update_layout(title="Growth curves per concentration (OECD 201)", xaxis_title="Time (d)",
                      yaxis_title="Biomass (fluorescence, log scale)", legend_title="mg/L")
    return fig


def eco_plate_layout():
    from jilfema import plate
    from jilfema.modules.plate_page import _map_picture
    m, lev, s0, s1 = plate.example()
    return _map_picture(m, lev, "Randomised 96-well plate layout (T1–T7, controls, blanks; edges empty)")


def eco_plate_ec():
    from jilfema import ecotox, plate
    m, lev, s0, s1 = plate.example()
    d, summ = plate.analyse(plate.long_table(m, s1, lev, 1, s0), "Mean of Blank wells", "Growth rate", 3.0)
    t = plate.dose_table(d)
    f = ecotox.fit_continuous(t["Concentration"], t["Response"], "Log-logistic", fix_c=0)
    xs = np.logspace(np.log10(0.05), np.log10(12), 200)
    fig = go.Figure()
    fig.add_scatter(x=xs, y=f.predict(xs), mode="lines", line=dict(color=BLUE, width=2.5), name="log-logistic")
    pos = t[t["Concentration"] > 0]
    fig.add_scatter(x=pos["Concentration"], y=pos["Response"], mode="markers", marker=dict(color="#999", size=6),
                    name="wells")
    s = summ[summ["Concentration"] > 0]
    fig.add_scatter(x=s["Concentration"], y=s["Mean"], error_y=dict(array=s["SD"]), mode="markers",
                    marker=dict(color=RED, size=10), name="mean ± SD")
    e50 = f.ecx(50)[0]
    _marker(fig, e50, f"EC50 = {e50:.2f} mg/L", RED, 0, 1.5)
    fig.update_layout(title="96-well plate test: growth rate vs concentration with EC50", xaxis_type="log",
                      xaxis_title="Concentration (mg/L)", yaxis_title="Growth rate (per day)",
                      legend=dict(orientation="h", y=-0.2))
    return fig


def eco_calibration():
    d = _ex("Cyanobacteria cell calibration (counts vs OD/fluorescence)")
    x, y = d["Cells_per_mL"].to_numpy(float), d["Fluorescence_RFU"].to_numpy(float)
    b, a = np.polyfit(x, y, 1)
    xs = np.linspace(0, x.max(), 50)
    fig = go.Figure()
    fig.add_scatter(x=x, y=y, mode="markers", marker=dict(color=BLUE, size=8), name="counted cells")
    fig.add_scatter(x=xs, y=a + b * xs, mode="lines", line_color=RED, name=f"RFU = {a:.1f} + {b:.2e}·cells")
    fig.update_layout(title="Cell calibration: fluorescence vs counted cells", xaxis_title="Cells per mL",
                      yaxis_title="Fluorescence (RFU)")
    return fig


def eco_rq():
    d = _ex("Surface water monitoring (priority substances)")
    pnec = {"Diuron (ng/L)": 200, "Isoproturon (ng/L)": 300, "Nonylphenol (ng/L)": 300,
            "Fluoranthene (ng/L)": 6.3, "Nickel (ng/L)": 4000}
    rows = []
    for c, p in pnec.items():
        v = pd.to_numeric(d[c].astype(str).str.replace("<", ""), errors="coerce")
        rows.append({"Substance": c.split(" (")[0], "RQ (P95 / PNEC)": float(np.nanpercentile(v, 95)) / p})
    r = pd.DataFrame(rows).sort_values("RQ (P95 / PNEC)")
    col = [RED if v >= 1 else GOLD if v >= 0.1 else GREEN for v in r["RQ (P95 / PNEC)"]]
    fig = go.Figure(go.Bar(x=r["RQ (P95 / PNEC)"], y=r["Substance"], orientation="h", marker_color=col))
    _marker(fig, 1.0, "RQ = 1", RED, -0.5, len(r) - 0.5)
    fig.update_layout(title="Risk quotients (illustrative PNECs): red ≥ 1, yellow 0.1–1, green < 0.1",
                      xaxis_type="log", xaxis_title="Risk quotient")
    return fig


# ---------------------------------------------------------------- MS

def _sim_peak():
    from jilfema.ms import chem
    t = np.linspace(2, 4.4, 240)
    e = np.exp(-((t - 3.0) / 0.06) ** 2)
    pat = chem.isotope_pattern(chem.parse_formula("C8H11N4O2"), 1, 0.01)
    return t, e, pat


def ms_chromatogram():
    t, e, _ = _sim_peak()
    rng = np.random.default_rng(1)
    tic = 2e5 + 1e6 * e + 3e5 * np.exp(-((t - 3.6) / 0.08) ** 2) + rng.normal(0, 1e4, t.size)
    fig = go.Figure()
    fig.add_scatter(x=t, y=tic, mode="lines", line=dict(color=GREY, width=1), name="TIC")
    fig.add_scatter(x=t, y=1e6 * e, mode="lines", line=dict(color=RED, width=2), name="XIC 195.0877 ± 5 ppm",
                    yaxis="y2")
    fig.update_layout(title="Chromatogram with an extracted-ion chromatogram (click a peak in the Peak explorer)",
                      xaxis_title="Retention time (min)", yaxis_title="TIC",
                      yaxis2=dict(overlaying="y", side="right", title="XIC"), legend=dict(orientation="h", y=-0.2))
    return fig


def ms_mirror():
    q = {138.0662: 100, 110.0713: 30, 83.0604: 12, 69.0447: 5, 56.0495: 4, 195.0877: 18}
    r = {138.0662: 100, 110.0713: 26, 83.0604: 15, 69.0447: 6, 195.0877: 25, 42.0338: 3}
    fig = go.Figure()
    for spec, sign, col, name in ((q, 1, BLUE, "measured (fragment spectrum)"), (r, -1, RED, "library (caffeine)")):
        xs = np.repeat(list(spec), 3)
        ys = np.column_stack([np.zeros(len(spec)), sign * np.array(list(spec.values())), np.full(len(spec), np.nan)])
        fig.add_scatter(x=xs, y=ys.ravel(), mode="lines", line=dict(color=col, width=2), name=name)
        for m, i in spec.items():
            fig.add_annotation(x=m, y=sign * i, text=f"{m:.4f}", showarrow=False, yshift=10 * sign,
                               font=dict(size=9, color=col))
    fig.add_hline(y=0, line_color="black")
    from jilfema.ms import tools
    ent = tools.entropy_similarity(np.array(list(q)), np.array(list(q.values()), float), np.array(list(r)),
                                   np.array(list(r.values()), float), 0.01, "Da", max_mz=195.0877 - 1.6)
    fig.update_layout(title=f"Mirror plot: measured vs library spectrum (entropy similarity {ent:.2f})",
                      xaxis_title="m/z", yaxis_title="Relative intensity (%)", legend=dict(orientation="h", y=-0.2))
    return fig


def ms_formula_probability():
    from jilfema.ms import predict
    t, e, pat = _sim_peak()
    ms1 = (np.array([m for m, _ in pat] + [217.0696]), np.array([p * 1e4 for _, p in pat] + [1.2e5 / 1e2]))
    fr = (np.array([138.0662, 110.0713, 83.0604, 69.0447]), np.array([100, 30, 12, 5.0]))
    res, _ = predict.rank_formulas(195.0877, ["[M+H]+", "[M+Na]+", "[M+NH4]+"], 5, "ppm",
                                   {"C": (0, 40), "H": (0, 80), "N": (0, 10), "O": (0, 15), "S": (0, 3)},
                                   ms1=ms1, fragments=fr)
    top = res.head(6)
    fig = go.Figure(go.Bar(x=top["Probability (%)"], y=[f"{f} {a}" for f, a in zip(top["Formula"], top["Adduct"])],
                           orientation="h", marker_color=GREEN, text=[f"{p:.1f} %" for p in top["Probability (%)"]],
                           textposition="outside"))
    fig.update_layout(title="Formula prediction with probabilities (m/z 195.0877)", xaxis_title="Probability (%)",
                      yaxis=dict(autorange="reversed"))
    return fig


def ms_fragments():
    t, e, _ = _sim_peak()
    fig = go.Figure()
    fig.add_scatter(x=t, y=100 * e, mode="lines", line=dict(color="#222", width=3), name="precursor 195.0877")
    for i, (m, shift) in enumerate(((138.0662, 0), (110.0713, 0.004), (83.0604, -0.003), (150.0, 0.4))):
        y = 100 * np.exp(-((t - 3.0 - shift) / 0.06) ** 2)
        fig.add_scatter(x=t, y=y, mode="lines", line=dict(dash="dot", width=2,
                                                           color=[RED, GREEN, GOLD, GREY][i]),
                        name=f"{m:.4f}" + (" (does not co-elute)" if shift > 0.1 else ""))
    fig.update_layout(title="Fragments of a peak: real fragments co-elute with the precursor",
                      xaxis_title="Retention time (min)", yaxis_title="Relative intensity (%)",
                      xaxis=dict(range=[2.6, 3.8]), legend=dict(orientation="h", y=-0.2))
    return fig


def ms_kendrick():
    from jilfema.ms import chem, tools
    mz = [chem.ADDUCTS["[M-H]-"].mz(chem.monoisotopic_mass(chem.parse_formula(f"C{n}HF{2 * n - 1}O2")))
          for n in range(4, 15)]
    rng = np.random.default_rng(3)
    other = rng.uniform(150, 700, 40)
    allmz = np.r_[mz, other]
    km, kmd = tools.kendrick(allmz, "CF2")
    fig = go.Figure()
    fig.add_scatter(x=km[len(mz):], y=kmd[len(mz):], mode="markers", marker_color="#bbb", name="other ions")
    fig.add_scatter(x=km[:len(mz)], y=kmd[:len(mz)], mode="markers+lines", marker=dict(color=RED, size=9),
                    name="PFCA C4–C14 (one CF₂ series)")
    fig.update_layout(title="Kendrick mass defect (CF₂): homologous PFAS line up horizontally",
                      xaxis_title="Kendrick mass", yaxis_title="Kendrick mass defect")
    return fig


def ms_pathway():
    from jilfema.ms import compounds, transform
    if not transform.available():
        return None
    ex = compounds.example_suspects()
    pw = transform.predict(ex.set_index("Name").loc["Carbamazepine", "SMILES"], "metabolism", 2, known=ex,
                           max_per_generation=4)
    return transform.pathway_svg(transform.Pathway(pw.nodes.head(8), pw.edges))


# ---------------------------------------------------------------- QC and chart builder

def seq_tree():
    from jilfema import seq
    try:
        import Bio  # noqa: F401
    except ImportError:
        return None
    from jilfema.modules.genomics import _tree_figure
    aln = seq.center_star(seq.simulate())
    tree, _ = seq.bootstrap(aln, reps=100)
    return _tree_figure(seq.outgroup_root(tree, "G"), "Neighbour-joining tree (K2P, 100 bootstrap replicates)",
                        True, seq.EXAMPLE_NAMES)


def seq_identity():
    from jilfema import seq
    try:
        import Bio  # noqa: F401
    except ImportError:
        return None
    M = seq.identity_matrix(seq.center_star(seq.simulate()))
    fig = px.imshow(M, text_auto=".1f", color_continuous_scale="Viridis", aspect="auto")
    fig.update_layout(title="Pairwise identity (%) between 7 sequences")
    return fig


def table_heatmap():
    from jilfema import heatmap
    rng = np.random.default_rng(1)
    X = pd.DataFrame(rng.poisson(5, (12, 20)), index=[f"Sample {i + 1}" for i in range(12)],
                     columns=[f"ASV{j + 1}" for j in range(20)]).astype(float)
    X.iloc[:6, :5] += 40
    X.iloc[6:, 5:10] += 40
    fig, _, _ = heatmap.figure(heatmap.transform(X, "Centred log-ratio (CLR, compositional)"), method="ward",
                               colorscale="RdBu_r", title="Clustered heat map of an ASV table (CLR)", zmid=0)
    return fig


def diversity_pcoa():
    from jilfema import diversity as dv
    d = _ex("Microbial community (ASV counts, 3 habitats)")
    X = d.iloc[:, 2:].set_index(d["Sample"])
    D = dv.beta(X, "Bray-Curtis")
    c, prop = dv.pcoa(D)
    r = dv.permanova(D, d["Habitat"], 199)
    fig = px.scatter(c.assign(Habitat=d["Habitat"].values), x="PC1", y="PC2", color="Habitat",
                     labels={k: f"{k} ({100 * prop[k]:.1f} %)" for k in c.columns},
                     title=f"PCoA (Bray-Curtis); PERMANOVA R² = {r['R²']:.2f}, p = {r['p-value']:.3f}")
    fig.update_traces(marker=dict(size=10))
    return fig


def diversity_alpha():
    from jilfema import diversity as dv
    d = _ex("Microbial community (ASV counts, 3 habitats)")
    A = dv.alpha(d.iloc[:, 2:]).assign(Habitat=d["Habitat"].values)
    return px.box(A, x="Habitat", y="Shannon (ln)", points="all", color="Habitat",
                  title="Shannon diversity by habitat")


def diversity_rarefaction():
    from jilfema import diversity as dv
    d = _ex("Microbial community (ASV counts, 3 habitats)")
    X = d.iloc[:, 2:]
    depths = np.unique(np.linspace(1, X.sum(axis=1).max(), 40).astype(int))
    colors = dict(zip(d["Habitat"].unique(), px.colors.qualitative.Bold))
    fig = go.Figure()
    for k in range(len(X)):
        h = d["Habitat"].iloc[k]
        fig.add_scatter(x=depths, y=dv.rarefaction_curve(X.iloc[k], depths), mode="lines", name=h,
                        line=dict(color=colors[h]), legendgroup=h, showlegend=k % 6 == 0)
    fig.update_layout(title="Rarefaction curves", xaxis_title="Reads", yaxis_title="Expected taxa")
    return fig


def tree_file_groups():
    from jilfema import seq
    from jilfema.modules.genomics import _tree_figure
    t = seq.read_tree("((((A:0.02,B:0.03)99:0.04,C:0.05)87:0.03,((D:0.01,E:0.02)100:0.05,F:0.06)92:0.04):0.05,"
                      "G:0.20);")
    groups = {"A": "Lake", "B": "Lake", "C": "River", "D": "WWTP", "E": "WWTP", "F": "River"}
    return _tree_figure(t, "Tree from IQ-TREE (UFBoot support), tips coloured by origin", True, None, groups)


def power_curve():
    from jilfema import power as P
    ns = np.arange(4, 60, 2)
    fig = go.Figure()
    for d, col in [(0.5, "#1f6f8b"), (0.8, "#d1495b"), (1.2, "#2a9d8f")]:
        fig.add_scatter(x=ns, y=[100 * P.two_groups(d, n=int(n)) for n in ns], mode="lines", name=f"d = {d}",
                        line=dict(color=col))
    fig.add_hline(y=80, line_dash="dot", annotation_text="80 %")
    fig.update_layout(title="Power of a two-sample t-test against sample size", xaxis_title="n per group",
                      yaxis_title="Power (%)", yaxis_range=[0, 100])
    return fig


def mdd_curve():
    from jilfema import power as P
    reps = list(range(2, 11))
    fig = go.Figure()
    for cv, col in [(5, "#2a9d8f"), (10, "#1f6f8b"), (20, "#d1495b")]:
        fig.add_scatter(x=reps, y=[P.mdd(r, 5, cv) for r in reps], mode="lines+markers", name=f"CV {cv} %",
                        line=dict(color=col))
    fig.update_layout(title="Minimum detectable difference of a Dunnett test (5 concentrations)",
                      xaxis_title="Replicates per group", yaxis_title="MDD (% of control)")
    return fig


def mixed_spaghetti():
    d = _ex("Algal growth, repeated measures (mixed model)")
    fig = px.line(d, x="Day", y="log_OD", line_group="Flask", color="Treatment", markers=True,
                  title="Repeated measures: one line per flask (random effect), coloured by treatment")
    return fig


def glm_counts():
    d = _ex("Invertebrate counts with sampled area (GLM)")
    d = d.assign(Density=d["Count"] / d["Area_m2"])
    return px.box(d, x="Site", y="Density", color="Season", points="all",
                  title="Counts per m² by site and season (analysed with a negative binomial GLM, offset = area)")


def batch_curves():
    from jilfema import batch as B
    d = B.example_dose_response()
    _, fits = B.dose_response(d, "Compound", "Conc_ug_L", "Inhibition_pct", ecx=(50,),
                              limits="2 parameters: % effect from 0 to 100")
    fig = go.Figure()
    for (g, f), col in zip(fits.items(), ["#1f6f8b", "#d1495b", "#2a9d8f"]):
        pos = f.x[f.x > 0]
        xs = np.geomspace(pos.min() / 2, pos.max() * 2, 150)
        fig.add_scatter(x=f.x[f.x > 0], y=f.y[f.x > 0], mode="markers", name=g, marker=dict(color=col),
                        legendgroup=g)
        fig.add_scatter(x=xs, y=f.predict(xs), mode="lines", line=dict(color=col), showlegend=False, legendgroup=g)
    fig.update_layout(title="Batch dose-response: three compounds in one run", xaxis_type="log",
                      xaxis_title="Concentration (µg/L)", yaxis_title="Inhibition (%)")
    return fig


def qc_shewhart():
    d = _ex("QC control samples")
    y = d["QC_conc_ng_mL"].to_numpy(float)
    m, s = y.mean(), y.std(ddof=1)
    fig = go.Figure()
    fig.add_scatter(x=d["Run"], y=y, mode="lines+markers", marker_color=BLUE, name="QC result")
    for k, col, dash in ((0, GREEN, "solid"), (2, GOLD, "dash"), (-2, GOLD, "dash"), (3, RED, "dot"), (-3, RED, "dot")):
        fig.add_hline(y=m + k * s, line_color=col, line_dash=dash,
                      annotation_text="mean" if k == 0 else f"{k:+d} SD")
    fig.update_layout(title="Shewhart control chart (warning ±2 SD, action ±3 SD)", xaxis_title="Run",
                      yaxis_title="QC concentration (ng/mL)")
    return fig


def charts_compare():
    d = _ex("Water samples (multivariate)")
    cols = ["Na", "Ca", "Mg"]
    z = (d[cols] - d[cols].min()) / (d[cols].max() - d[cols].min())
    fig = go.Figure()
    for c, col in zip(cols, (BLUE, RED, GREEN)):
        fig.add_scatter(x=d["Sample"], y=z[c], mode="lines+markers", name=c, line_color=col)
    fig.update_layout(title="Compare columns (scaled overlay): hide one, add another", yaxis_title="Scaled (0–1)",
                      legend=dict(orientation="h", y=-0.25))
    return fig


def charts_scatter_matrix():
    d = _ex("Water samples (multivariate)")
    fig = px.scatter_matrix(d, dimensions=["Na", "Ca", "Mg", "Fe"], color="Origin")
    fig.update_layout(title="Scatter matrix (pairwise scatter)", height=560)
    return fig


def charts_spectrum():
    d = _ex("UV-Vis spectrum")
    fig = px.line(d, x="Wavelength_nm", y="Absorbance")
    fig.update_layout(title="Spectrum (UV-Vis)")
    return fig


DEMOS = {
    "📊 Descriptive statistics": [
        ("Histogram + box plot by group", "Descriptive statistics → Distribution plots",
         "Interlaboratory results (groups)", descriptive_hist)],
    "🧪 Hypothesis tests": [
        ("Groups with means and 95 % CI", "Hypothesis tests → One-way ANOVA + Tukey",
         "Interlaboratory results (groups)", tests_means)],
    "📈 Correlation & regression": [
        ("Correlation matrix", "Correlation & regression → Correlation matrix", "Water samples (multivariate)",
         regression_corr),
        ("Regression with residuals", "Correlation & regression → Simple / polynomial regression",
         "Water samples (multivariate)", regression_fit)],
    "📏 Calibration & validation": [
        ("Calibration line, LOD/LOQ, residuals", "Calibration & validation → Calibration curve / LOD / LOQ",
         "Calibration curve (HPLC)", calibration_curve)],
    "🧭 Design of experiments": [
        ("Pareto chart of effects", "Design of experiments → Analyse results", "2³ factorial DoE (extraction)",
         doe_pareto),
        ("Response-surface contour", "Design of experiments → Analyse results", "HPLC method CCD (2 responses)",
         doe_contour),
        ("3D response surface", "Design of experiments → Analyse results", "HPLC method CCD (2 responses)",
         doe_surface),
        ("Mixture (ternary) design", "Design of experiments → Mixture designs", "Solvent mixture design",
         doe_ternary)],
    "🔬 Multivariate (PCA, HCA, PLS)": [
        ("PCA scores", "Multivariate → PCA", "Water samples (multivariate)", pca_scores),
        ("PCA loadings", "Multivariate → PCA", "Water samples (multivariate)", pca_loadings),
        ("Dendrogram", "Multivariate → Hierarchical clustering", "Water samples (multivariate)", hca_dendrogram)],
    "⏱️ Kinetics & degradation": [
        ("First-order decay and DT50", "Kinetics → Decay of a compound", "Degradation kinetics (parent → TP)",
         kinetics_decay),
        ("Parent and transformation product", "Kinetics → Parent → transformation product",
         "Degradation kinetics (parent → TP)", kinetics_tp)],
    "💧 Water quality": [
        ("Trend with Sen slope", "Water quality → Trends over time", "Wastewater treatment plant (2 years)",
         water_trend),
        ("Sites compared", "Water quality → Treatment performance", "Wastewater treatment plant (2 years)",
         water_sites)],
    "🐟 Ecotoxicology": [
        ("Dose-response with EC10/EC50", "Ecotoxicology → Dose-response", "Daphnia immobilisation (OECD 202)",
         eco_dose_response),
        ("96-well plate layout (randomised)", "Ecotoxicology → 96-well plate test → tab 1", None, eco_plate_layout),
        ("96-well plate: EC50 chart", "Ecotoxicology → 96-well plate test → tab 3", None, eco_plate_ec),
        ("Species sensitivity distribution (HC5)", "Ecotoxicology → Species sensitivity",
         "Boron SSD (CCME, 28 species, real data)", eco_ssd),
        ("Growth curves (OECD 201)", "Ecotoxicology → Algae & cyanobacteria growth → tab 2",
         "Cyanobacteria growth test (OECD 201, time course)", eco_growth),
        ("Cell calibration", "Ecotoxicology → Algae & cyanobacteria growth → tab 1",
         "Cyanobacteria cell calibration (counts vs OD/fluorescence)", eco_calibration),
        ("Risk quotients", "Ecotoxicology → Risk quotients & mixtures",
         "Surface water monitoring (priority substances)", eco_rq)],
    "🧬 MS identification": [
        ("Chromatogram + XIC", "MS identification → Data viewer / Peak explorer", None, ms_chromatogram),
        ("Fragments co-eluting with a peak", "MS identification → Peak explorer → Fragments", None, ms_fragments),
        ("Formula probabilities", "MS identification → Peak explorer → Formula prediction", None,
         ms_formula_probability),
        ("Mirror plot (library match)", "MS identification → Spectral library search / Data viewer", None,
         ms_mirror),
        ("Transformation-product pathway", "MS identification → Transformation products & metabolites", None,
         ms_pathway),
        ("Kendrick mass defect (PFAS)", "MS identification → Mass defect & homologues", None, ms_kendrick)],
    "🌳 Sequences & phylogeny": [
        ("Phylogenetic tree with bootstrap", "Sequences & phylogeny → Phylogenetic tree", None, seq_tree),
        ("Identity heat map", "Sequences & phylogeny → Identity / distance heat map", None, seq_identity),
        ("Clustered heat map of a table", "Sequences & phylogeny → Heat map of a data table", None, table_heatmap),
        ("Tree file with coloured tips", "Sequences & phylogeny → Draw a tree file", None, tree_file_groups),
        ("PCoA with PERMANOVA", "Sequences & phylogeny → Diversity", "Microbial community (ASV counts, 3 habitats)",
         diversity_pcoa),
        ("Alpha diversity by group", "Sequences & phylogeny → Diversity",
         "Microbial community (ASV counts, 3 habitats)", diversity_alpha),
        ("Rarefaction curves", "Sequences & phylogeny → Diversity", "Microbial community (ASV counts, 3 habitats)",
         diversity_rarefaction)],
    "✅ QC control charts": [
        ("Shewhart chart", "QC control charts", "QC control samples", qc_shewhart)],
    "🧮 Mixed models & GLMs": [
        ("Repeated measures per flask", "Mixed models & GLMs → Mixed model",
         "Algal growth, repeated measures (mixed model)", mixed_spaghetti),
        ("Counts by site and season", "Mixed models & GLMs → GLM", "Invertebrate counts with sampled area (GLM)",
         glm_counts)],
    "📐 Power & sample size": [
        ("Power curves", "Power & sample size → Compare two groups", None, power_curve),
        ("Minimum detectable difference", "Power & sample size → NOEC test", None, mdd_curve)],
    "🧰 Templates & batch": [
        ("Batch dose-response", "Templates & batch → Batch: dose-response",
         "Dose-response of several compounds (batch)", batch_curves)],
    "🎨 Chart builder": [
        ("Compare columns (scaled overlay)", "Chart builder → Compare columns", "Water samples (multivariate)",
         charts_compare),
        ("Scatter matrix", "Chart builder → Scatter matrix", "Water samples (multivariate)", charts_scatter_matrix),
        ("Spectrum", "Chart builder → Spectrum / chromatogram", "UV-Vis spectrum", charts_spectrum),
        ("Ternary diagram", "Chart builder → Ternary diagram", "Solvent mixture design", doe_ternary)],
}
