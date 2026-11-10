"""🗺️ Spatial analysis: maps of sampling sites, hot and cold spots (Getis-Ord Gi*), clusters (Moran's I, LISA) and
interpolated surfaces (IDW). Everything is drawn offline; a street-map background is optional and online."""

import json
import re

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from jilfema import spatial as G
from jilfema.common import download_df, numeric_cols, show_fig

S = st.session_state


def _idx(opts, pattern, default=0):
    return next((i for i, o in enumerate(opts) if re.search(pattern, str(o), re.I)), default)


def render(df):
    st.title("🗺️ Spatial analysis (maps, hot spots, interpolation)")
    st.caption("One row per sampling site with its coordinates (longitude/latitude in degrees, or projected x/y) "
               "and the measured values. Shows where values are high or low together (Moran's I), which sites "
               "form significant **hot or cold spots** (Getis-Ord Gi*), which sites are spatial outliers "
               "(local Moran), and an interpolated surface between the sites (IDW). Results equal PySAL "
               "(esda/libpysal).")
    c1, c2 = st.columns([3, 1])
    if c2.button("Use the example (soil lead)", key="sp_example"):
        S["sp_example_df"] = G.example()
    d = S.get("sp_example_df") if S.get("sp_example_df") is not None else df
    if S.get("sp_example_df") is not None:
        c1.info("Example: topsoil lead (mg/kg) at 80 sites around a former smelter.")
        if c2.button("Use my data instead", key="sp_mine"):
            S.pop("sp_example_df", None)
            st.rerun()
    if d is None or getattr(d, "empty", True):
        st.info("Load a table with coordinates in the sidebar, or use the example.")
        return
    num = numeric_cols(d)
    if len(num) < 3:
        st.warning("Needs two coordinate columns and at least one numeric value column.")
        return
    c = st.columns(4)
    xcol = c[0].selectbox("Longitude / x", num, index=_idx(num, r"lon|lng|^x$|east"), key="sp_x")
    ycol = c[1].selectbox("Latitude / y", [n for n in num if n != xcol],
                          index=_idx([n for n in num if n != xcol], r"lat|^y$|north"), key="sp_y")
    vals = [n for n in num if n not in (xcol, ycol)]
    vcol = c[2].selectbox("Value", vals, key="sp_v")
    labels = ["(row number)"] + [x for x in d.columns if x not in (xcol, ycol, vcol)]
    lcol = c[3].selectbox("Site name", labels, index=_idx(labels, r"site|station|name|id", 0), key="sp_lab")
    dd = d.dropna(subset=[xcol, ycol, vcol]).reset_index(drop=True)
    if len(dd) < 5:
        st.warning("At least 5 sites with coordinates and a value are needed.")
        return
    geo_guess = G.looks_geographic(dd[xcol], dd[ycol])
    c = st.columns(3)
    geo = c[0].radio("Coordinates", ["Longitude / latitude (degrees)", "Projected (metres)", "Projected (km)"],
                     index=0 if geo_guess else 1, key="sp_crs", horizontal=False)
    px_, py_ = G.to_km(dd[xcol], dd[ycol], geo.startswith("Longitude"), "km" if "km" in geo else "m")
    D = G.distances(px_, py_)
    if (D[~np.eye(len(D), dtype=bool)] == 0).any():
        st.warning("Some sites have identical coordinates; they count as neighbours at distance 0.")
    kind = c[1].selectbox("Neighbours", ["Distance band", "k nearest", "Inverse distance"], key="sp_wkind",
                          help="Distance band: sites within the distance are neighbours (equal weight). k nearest: "
                               "each site's k closest sites. Inverse distance: closer sites weigh more.")
    mb = G.min_band(D)
    if kind == "k nearest":
        k = c[2].number_input("k", 1, max(1, len(dd) - 1), min(6, len(dd) - 1), key="sp_k")
        W = G.weights(D, kind, k=int(k))
        wdesc = f"{int(k)} nearest neighbours"
    else:
        key = f"sp_band_{geo[:4]}"  # the scale changes with the coordinate type
        top = float(D.max())
        if key in S and not (0 < S[key] <= top):
            S.pop(key)
        band = c[2].number_input("Distance band (km)", 0.0, top, None if key in S else min(top, mb * 1.5),
                                 key=key, format="%.3f",
                                 help=f"The smallest band that gives every site a neighbour is {mb:.3f} km.")
        W = G.weights(D, kind, band=band)
        wdesc = f"{kind.lower()} within {band:.3g} km"
    nb = (W > 0).sum(axis=1)
    st.caption(f"Neighbours per site: median {np.median(nb):.0f} (range {nb.min()}–{nb.max()}); {wdesc}."
               + (" ⚠️ Some sites have no neighbours: raise the band." if (nb == 0).any() else ""))
    y = dd[vcol].to_numpy(float)
    if np.ptp(y) == 0:
        st.warning(f"All values of {vcol} are equal: there is no spatial pattern to analyse. Choose another value.")
        return
    names = dd.index.astype(str) if lcol == "(row number)" else dd[lcol].astype(str)
    ctx = {"d": dd, "x": dd[xcol].to_numpy(float), "y": dd[ycol].to_numpy(float), "v": y, "vcol": vcol,
           "names": names.to_numpy(), "geo": geo.startswith("Longitude"), "px": px_, "py": py_, "W": W,
           "wdesc": wdesc}
    tabs = st.tabs(["🗺️ Map", "🔥 Hot spots (Gi*)", "🧩 Clusters (Moran's I)", "🌈 Interpolation (IDW)"])
    with tabs[0]:
        map_tab(ctx)
    with tabs[1]:
        hotspot_tab(ctx)
    with tabs[2]:
        cluster_tab(ctx)
    with tabs[3]:
        idw_tab(ctx)


# ------------------------------------------------------------------------------------------------ drawing
def _outlines():
    up = st.file_uploader("Boundaries / rivers (GeoJSON, optional, drawn offline)", type=["geojson", "json"],
                          key="sp_geojson")
    if up is None:
        return []
    try:
        return G.geojson_lines(json.loads(up.getvalue().decode("utf-8")))
    except (ValueError, UnicodeDecodeError) as e:
        st.error(f"Could not read the GeoJSON file: {e}")
        return []


def _base(ctx, title):
    fig = go.Figure()
    for lx, ly in S.get("_sp_lines", []):
        fig.add_scatter(x=lx, y=ly, mode="lines", line=dict(color="#666", width=1), hoverinfo="skip",
                        showlegend=False)
    fig.update_layout(title=title, height=600, xaxis_title="Longitude" if ctx["geo"] else "x",
                      yaxis_title="Latitude" if ctx["geo"] else "y", legend=dict(orientation="h", y=-0.12))
    ratio = 1 / np.cos(np.deg2rad(np.mean(ctx["y"]))) if ctx["geo"] else 1.0
    fig.update_yaxes(scaleanchor="x", scaleratio=ratio)  # true shape: 1 km looks the same both ways
    return fig


def _scale_bar(fig, ctx):
    """A scale bar in the lower left (km), so the map reads without a basemap."""
    span = np.ptp(ctx["px"])
    km = float(10 ** np.floor(np.log10(span / 4))) if span > 0 else 1.0
    km *= 5 if span / 4 / km >= 5 else (2 if span / 4 / km >= 2 else 1)
    x0, y0 = ctx["x"].min(), ctx["y"].min() - 0.04 * np.ptp(ctx["y"])
    dx = km / (G.R_EARTH * np.cos(np.deg2rad(np.mean(ctx["y"]))) * np.pi / 180) if ctx["geo"] else \
        km * (np.ptp(ctx["x"]) / span if span else 1)
    fig.add_scatter(x=[x0, x0 + dx], y=[y0, y0], mode="lines+text", text=["", f"{km:g} km"],
                    textposition="top left", line=dict(color="black", width=4), hoverinfo="skip", showlegend=False)


def _points(fig, ctx, colour, name, colourscale=None, discrete=None, size=None):
    hover = [f"{n}<br>{ctx['vcol']}: {v:.4g}" for n, v in zip(ctx["names"], ctx["v"])]
    if discrete is not None:
        for cat, col in discrete.items():
            m = np.asarray(colour) == cat
            if m.any():
                fig.add_scatter(x=ctx["x"][m], y=ctx["y"][m], mode="markers", name=f"{cat} ({m.sum()})",
                                marker=dict(color=col, size=12, line=dict(color="black", width=0.6)),
                                text=np.asarray(hover)[m], hoverinfo="text")
        return fig
    fig.add_scatter(x=ctx["x"], y=ctx["y"], mode="markers", name=name, text=hover, hoverinfo="text",
                    marker=dict(color=colour, colorscale=colourscale or "Viridis", size=size if size is not None
                                else 12, showscale=True, colorbar=dict(title=name),
                                line=dict(color="black", width=0.6)))
    return fig


# ------------------------------------------------------------------------------------------------ backgrounds
BASEMAPS = ["None (offline)", "Street map (OpenStreetMap)", "Light street map (CARTO)",
            "Satellite (Esri World Imagery)", "Terrain (OpenTopoMap)"]
TILES = {
    BASEMAPS[3]: ("https://server.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}",
                  "Imagery © Esri, Maxar, Earthstar Geographics and the GIS User Community (Esri terms of use)."),
    BASEMAPS[4]: ("https://tile.opentopomap.org/{z}/{x}/{y}.png",
                  "Map © OpenStreetMap contributors, SRTM; style © OpenTopoMap (CC-BY-SA)."),
}


def basemap(name):
    """(map style, raster layers, attribution) for a background choice."""
    if name == BASEMAPS[1]:
        return "open-street-map", [], "Map data © OpenStreetMap contributors."
    if name == BASEMAPS[2]:
        return "carto-positron", [], "Map data © OpenStreetMap contributors, © CARTO."
    url, credit = TILES[name]
    return "white-bg", [dict(sourcetype="raster", source=[url], below="traces", sourceattribution=credit)], credit


# ------------------------------------------------------------------------------------------------ tabs
def map_tab(ctx):
    S["_sp_lines"] = _outlines()
    c1, c2, c3 = st.columns(3)
    scale = c1.selectbox("Colours", ["Viridis", "Cividis", "Plasma", "Inferno", "Turbo", "YlOrRd", "RdBu_r"],
                         key="sp_cscale")
    sized = c2.checkbox("Point size by value", False, key="sp_size")
    bg = BASEMAPS[0]
    from jilfema import online
    if ctx["geo"] and not online.enabled("maps"):
        c3.caption("Map backgrounds: switch on in ⚙️ Settings → Online services.")
    elif ctx["geo"]:
        bg = c3.selectbox("Map background", BASEMAPS, key="sp_basemap",
                          help="Street, satellite and terrain backgrounds are map pictures (tiles) loaded by the "
                               "browser from the map provider: this sends the map area, never your values. "
                               "'None' stays fully offline.")
    v = ctx["v"]
    size = 8 + 22 * (v - v.min()) / (np.ptp(v) or 1) if sized else None
    if bg != BASEMAPS[0]:
        fig = go.Figure(go.Scattermap(lat=ctx["y"], lon=ctx["x"], mode="markers",
                                      text=[f"{n}<br>{ctx['vcol']}: {x:.4g}" for n, x in zip(ctx["names"], v)],
                                      hoverinfo="text", marker=dict(color=v, colorscale=scale, showscale=True,
                                                                    size=size if size is not None else 12,
                                                                    colorbar=dict(title=ctx["vcol"]))))
        style, layers, credit = basemap(bg)
        fig.update_layout(map=dict(style=style, layers=layers, center=dict(lat=float(np.mean(ctx["y"])),
                                                                           lon=float(np.mean(ctx["x"]))),
                                   zoom=_zoom(ctx)), height=600, margin=dict(l=0, r=0, t=40, b=0),
                          title=f"{ctx['vcol']} at the sampling sites")
        st.caption(credit)
    else:
        fig = _points(_base(ctx, f"{ctx['vcol']} at the sampling sites"), ctx, v, ctx["vcol"], scale, size=size)
        _scale_bar(fig, ctx)
    show_fig(fig, key="sp_map")
    st.dataframe(pd.DataFrame({"Sites": [len(v)], "Mean": [v.mean()], "Median": [np.median(v)],
                               "Min": [v.min()], "Max": [v.max()],
                               "Area spanned (km)": [f"{np.ptp(ctx['px']):.2f} × {np.ptp(ctx['py']):.2f}"]}),
                 hide_index=True)


def _zoom(ctx):
    span = max(np.ptp(ctx["px"]), np.ptp(ctx["py"]), 0.1)
    return float(np.clip(np.log2(40000 / span) - 1.3, 1, 17))


def hotspot_tab(ctx):
    st.caption("Getis-Ord Gi*: compares the sum of each site and its neighbours with what would be expected if "
               "values were spread at random. z > 0 with p small: a **hot spot** (high values together); z < 0: a "
               "**cold spot**. Classes as in ArcGIS Hot Spot Analysis (90, 95, 99 % confidence).")
    fdr = st.checkbox("Correct for multiple testing (false discovery rate)", True, key="sp_fdr",
                      help="Many sites are tested at once; without a correction about 1 in 20 sites would be "
                           "'significant' at 95 % by chance.")
    z = G.getis_ord_star(ctx["v"], ctx["W"])
    cls, p = G.hotspot_classes(z, fdr)
    fig = _points(_base(ctx, f"Hot and cold spots of {ctx['vcol']} (Gi*, {ctx['wdesc']})"), ctx, cls, "",
                  discrete=G.HOTSPOT_COLOURS)
    _scale_bar(fig, ctx)
    show_fig(fig, key="sp_hot_fig")
    tab = pd.DataFrame({"Site": ctx["names"], ctx["vcol"]: ctx["v"], "Gi* z": z,
                        "p (FDR)" if fdr else "p": p, "Class": cls})
    counts = tab["Class"].value_counts()
    st.write(" · ".join(f"**{k}**: {counts[k]}" for k in G.HOTSPOT_COLOURS if k in counts))
    st.dataframe(tab.sort_values("Gi* z", ascending=False), hide_index=True)
    download_df(tab, "hotspots_gi_star", key="sp_hot_dl")


def cluster_tab(ctx):
    perms = st.select_slider("Permutations", [99, 499, 999, 4999], 999, key="sp_perm")
    g = G.moran(ctx["v"], ctx["W"], permutations=perms)
    I_, pp = g["Moran's I"], g["p (permutation)"]
    verdict = ("values are **clustered** (similar values near each other)" if I_ > g["Expected I"] and pp < 0.05
               else "values are **dispersed** (neighbours differ more than by chance)" if pp < 0.05
               else "no significant spatial pattern (values look randomly placed)")
    st.markdown(f"**Global Moran's I = {I_:.3f}** (expected {g['Expected I']:.3f} without pattern), "
                f"permutation p = {pp:.4g}: {verdict}.")
    st.dataframe(pd.DataFrame([g]).T.rename(columns={0: "Value"}), )
    L = G.local_moran(ctx["v"], ctx["W"], permutations=perms)
    fdr = st.checkbox("False discovery rate correction for the local tests", False, key="sp_lfdr")
    p = G.bh(L["p (permutation)"].to_numpy()) if fdr else L["p (permutation)"].to_numpy()
    cat = np.where(p <= 0.05, L["Quadrant"], "Not significant")
    fig = _points(_base(ctx, f"Local clusters and outliers of {ctx['vcol']} (LISA, p ≤ 0.05)"), ctx, cat, "",
                  discrete=G.LISA_COLOURS)
    _scale_bar(fig, ctx)
    show_fig(fig, key="sp_lisa_fig")
    st.caption("High-High / Low-Low: clusters of high or low values. High-Low / Low-High: spatial outliers (a high "
               "value among low neighbours, or the reverse) — check these sites for local sources or errors.")
    zl = L["z"].to_numpy()
    lag = L["Spatial lag"].to_numpy()
    sc = go.Figure()
    for q, col in G.LISA_COLOURS.items():
        m = cat == q
        if m.any():
            sc.add_scatter(x=zl[m], y=lag[m], mode="markers", name=q, marker=dict(color=col, size=9,
                                                                                    line=dict(width=0.5)),
                           text=ctx["names"][m], hoverinfo="text+x+y")
    b = np.polyfit(zl, lag, 1)
    xs = np.array([zl.min(), zl.max()])
    sc.add_scatter(x=xs, y=np.polyval(b, xs), mode="lines", name=f"slope = {b[0]:.3f}", line=dict(color="black"))
    sc.add_hline(y=0, line_dash="dot")
    sc.add_vline(x=0, line_dash="dot")
    sc.update_layout(title="Moran scatter plot", xaxis_title=f"{ctx['vcol']} (standardised)",
                     yaxis_title="Mean of the neighbours (spatial lag)", height=480)
    show_fig(sc, key="sp_moran_sc")
    tab = pd.DataFrame({"Site": ctx["names"], ctx["vcol"]: ctx["v"], "Local I": L["Local I"],
                        "Quadrant": L["Quadrant"], "p": p, "Class (p ≤ 0.05)": cat})
    st.dataframe(tab, hide_index=True)
    download_df(tab, "local_moran", key="sp_lisa_dl")


def idw_tab(ctx):
    st.caption("Inverse distance weighting: the value between sites is a weighted mean of the sites, closer sites "
               "weighing more (weight = 1/distanceᵖ). The power p is chosen by leave-one-out cross-validation: "
               "each site is predicted from the others and the error is compared.")
    cv = G.idw_cv(ctx["px"], ctx["py"], ctx["v"])
    best = float(cv.loc[cv["RMSE"].idxmin(), "Power"])
    c1, c2, c3 = st.columns(3)
    power = c1.select_slider("Power p", [1.0, 1.5, 2.0, 2.5, 3.0, 4.0], best, key="sp_pow")
    nbr = c2.number_input("Nearest sites used (0 = all)", 0, len(ctx["v"]), 0, key="sp_nbr")
    res = c3.select_slider("Grid", [40, 80, 120, 160], 80, key="sp_res")
    gx, gy, Z = G.idw_grid(ctx["px"], ctx["py"], ctx["v"], n=int(res), power=power, neighbours=int(nbr) or None)
    # back to the original coordinates for drawing
    fx = np.polyfit(ctx["px"], ctx["x"], 1) if np.ptp(ctx["px"]) else (1, 0)
    fy = np.polyfit(ctx["py"], ctx["y"], 1) if np.ptp(ctx["py"]) else (1, 0)
    fig = _base(ctx, f"Interpolated {ctx['vcol']} (IDW, p = {power:g})")
    fig.add_trace(go.Contour(x=np.polyval(fx, gx), y=np.polyval(fy, gy), z=Z, colorscale="Viridis",
                             contours=dict(showlines=False), colorbar=dict(title=ctx["vcol"]), opacity=0.85,
                             name="IDW"))
    fig.data = fig.data[-1:] + fig.data[:-1]  # surface below the outlines
    fig.add_scatter(x=ctx["x"], y=ctx["y"], mode="markers", name="Sites", marker=dict(color="white", size=6,
                                                                                       line=dict(color="black",
                                                                                                 width=1)),
                    text=[f"{n}: {v:.4g}" for n, v in zip(ctx["names"], ctx["v"])], hoverinfo="text")
    _scale_bar(fig, ctx)
    show_fig(fig, key="sp_idw_fig")
    st.markdown(f"Cross-validation (best power **{best:g}**, lowest RMSE):")
    st.dataframe(cv, hide_index=True)
    st.caption("IDW never predicts beyond the measured range and gives no uncertainty; it is a picture of the "
               "pattern, not a model. Far from the sites the surface only repeats the nearest values.")
    grid = pd.DataFrame({"x": np.repeat(np.polyval(fx, gx)[None, :], len(gy), 0).ravel(),
                         "y": np.repeat(np.polyval(fy, gy)[:, None], len(gx), 1).ravel(), ctx["vcol"]: Z.ravel()})
    download_df(grid, "idw_grid", "Download the grid (CSV)", key="sp_idw_dl")
