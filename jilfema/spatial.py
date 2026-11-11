"""Spatial statistics for sampling sites (soil, sediment, water, air): where values cluster, where the hot and cold
spots are, and an interpolated surface between the sites.

- Coordinates: longitude/latitude (degrees, converted to km on a local projection) or projected x/y (m or km).
- Spatial weights: distance band, k nearest neighbours or inverse distance (as libpysal DistanceBand / KNN).
- Global Moran's I (Moran 1950; Cliff & Ord 1981) with the normality and randomisation variances and a
  permutation p-value, as esda.Moran.
- Local Moran's I (LISA; Anselin 1995) with conditional permutation and the HH / LL / HL / LH quadrants, as
  esda.Moran_Local.
- Getis-Ord Gi* hot and cold spots (Getis & Ord 1992; Ord & Getis 1995) with 90 / 95 / 99 % confidence classes
  and an optional false-discovery-rate correction, as esda.G_Local(star=True) and ArcGIS Hot Spot Analysis.
- Inverse-distance-weighted (IDW) interpolation with leave-one-out cross-validation to choose the power.
"""

import numpy as np
import pandas as pd
from scipy import stats

R_EARTH = 6371.0088  # km, mean radius


# ------------------------------------------------------------------------------------------------ coordinates
def looks_geographic(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    return bool(np.all(np.abs(x) <= 180) and np.all(np.abs(y) <= 90))


def to_km(x, y, geographic=None, unit="m"):
    """Planar coordinates in km. Longitude/latitude use an equirectangular projection around the mean latitude
    (error < 0.5 % over a few hundred km); projected coordinates are divided by 1000 if given in metres."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    if geographic is None:
        geographic = looks_geographic(x, y)
    if geographic:
        lat0 = np.deg2rad(np.nanmean(y))
        return R_EARTH * np.deg2rad(x) * np.cos(lat0), R_EARTH * np.deg2rad(y)
    f = 1000.0 if unit == "m" else 1.0
    return x / f, y / f


def distances(px, py):
    return np.hypot(px[:, None] - px[None, :], py[:, None] - py[None, :])


def haversine(lon1, lat1, lon2, lat2):
    """Great-circle distance in km."""
    lon1, lat1, lon2, lat2 = map(np.deg2rad, (lon1, lat1, lon2, lat2))
    a = np.sin((lat2 - lat1) / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    return 2 * R_EARTH * np.arcsin(np.sqrt(a))


# ------------------------------------------------------------------------------------------------ weights
def weights(D, kind="Distance band", band=None, k=6, power=1.0):
    """Spatial weights matrix (zero diagonal, not standardised).
    kind: 'Distance band' (1 within `band` km), 'k nearest' (1 for the k nearest) or 'Inverse distance'
    (1/d^power within `band`, all pairs if band is None)."""
    n = len(D)
    off = ~np.eye(n, dtype=bool)
    if kind == "k nearest":
        W = np.zeros((n, n))
        order = np.argsort(np.where(off, D, np.inf), axis=1)[:, :k]
        W[np.repeat(np.arange(n), k), order.ravel()] = 1.0
        return W
    if band is None:
        band = min_band(D) if kind == "Distance band" else np.inf
    inside = (D <= band) & off
    if kind == "Inverse distance":
        with np.errstate(divide="ignore"):
            return np.where(inside & (D > 0), 1.0 / np.maximum(D, 1e-12) ** power, 0.0)
    return inside.astype(float)


def min_band(D):
    """Smallest distance band that gives every site at least one neighbour (libpysal min_threshold_distance)."""
    d = np.where(np.eye(len(D), dtype=bool), np.inf, D)
    return float(d.min(axis=1).max())


def row_standardise(W):
    s = W.sum(axis=1, keepdims=True)
    return np.divide(W, s, out=np.zeros_like(W), where=s > 0)


# ------------------------------------------------------------------------------------------------ Moran's I
def moran(y, W, permutations=999, seed=1, standardise=True):
    """Global Moran's I. Returns dict with I, E[I], z and p under normality and randomisation, and the
    permutation (pseudo) p-value."""
    y = np.asarray(y, float)
    n = len(y)
    w = row_standardise(W) if standardise else W
    z = y - y.mean()
    S0 = w.sum()
    I_ = n / S0 * (z @ w @ z) / (z @ z)
    EI = -1.0 / (n - 1)
    S1 = 0.5 * ((w + w.T) ** 2).sum()
    S2 = ((w.sum(axis=1) + w.sum(axis=0)) ** 2).sum()
    VI_norm = (n * n * S1 - n * S2 + 3 * S0 * S0) / ((n - 1) * (n + 1) * S0 * S0) - EI ** 2
    k = (np.sum(z ** 4) / n) / (np.sum(z ** 2) / n) ** 2
    A = n * ((n * n - 3 * n + 3) * S1 - n * S2 + 3 * S0 * S0)
    B = k * ((n * n - n) * S1 - 2 * n * S2 + 6 * S0 * S0)
    VI_rand = (A - B) / ((n - 1) * (n - 2) * (n - 3) * S0 * S0) - EI ** 2
    out = {"Moran's I": float(I_), "Expected I": EI,
           "z (normality)": float((I_ - EI) / np.sqrt(VI_norm)),
           "p (normality)": float(2 * stats.norm.sf(abs((I_ - EI) / np.sqrt(VI_norm)))),
           "z (randomisation)": float((I_ - EI) / np.sqrt(VI_rand)),
           "p (randomisation)": float(2 * stats.norm.sf(abs((I_ - EI) / np.sqrt(VI_rand))))}
    if permutations:
        rng = np.random.default_rng(seed)
        sims = np.empty(permutations)
        for b in range(permutations):
            zp = rng.permutation(z)
            sims[b] = n / S0 * (zp @ w @ zp) / (z @ z)
        larger = int((sims >= I_).sum())
        larger = min(larger, permutations - larger)
        out["p (permutation)"] = (larger + 1) / (permutations + 1)
        out["permutations"] = permutations
    return out


def local_moran(y, W, permutations=999, seed=1):
    """Local Moran's I_i = (n−1) z_i Σ_j w_ij z_j / Σ z² (row-standardised weights, z standardised), quadrants
    and conditional-permutation pseudo p-values. Returns a DataFrame (one row per site)."""
    y = np.asarray(y, float)
    n = len(y)
    w = row_standardise(W)
    z = (y - y.mean()) / y.std()
    lag = w @ z
    Is = (n - 1) * z * lag / (z @ z)
    quad = np.where(z > 0, np.where(lag > 0, "High-High", "High-Low"), np.where(lag > 0, "Low-High", "Low-Low"))
    p = np.full(n, np.nan)
    if permutations:
        rng = np.random.default_rng(seed)
        for i in range(n):
            nb = np.flatnonzero(w[i])
            if not len(nb):
                continue
            others = np.delete(z, i)
            sims = np.array([rng.choice(others, len(nb), replace=False) @ w[i, nb] for _ in range(permutations)])
            sims = (n - 1) * z[i] * sims / (z @ z)
            larger = int((sims >= Is[i]).sum())
            larger = min(larger, permutations - larger)
            p[i] = (larger + 1) / (permutations + 1)
    return pd.DataFrame({"Local I": Is, "z": z, "Spatial lag": lag, "Quadrant": quad, "p (permutation)": p})


# ------------------------------------------------------------------------------------------------ Gi*
def getis_ord_star(y, W):
    """Gi* z-scores (Ord & Getis 1995) with the site itself included (w_ii = 1 for binary weights, the largest
    weight in the row otherwise). Positive z: value and neighbours high (hot spot); negative: cold spot."""
    y = np.asarray(y, float)
    n = len(y)
    w = W.copy()
    diag = np.where(w.max(axis=1) > 0, w.max(axis=1), 1.0)
    np.fill_diagonal(w, diag)
    xbar = y.mean()
    s = np.sqrt((y ** 2).mean() - xbar ** 2)
    Wi = w.sum(axis=1)
    S1i = (w ** 2).sum(axis=1)
    num = w @ y - xbar * Wi
    den = s * np.sqrt((n * S1i - Wi ** 2) / (n - 1))
    return num / den


def hotspot_classes(z, fdr=False):
    """ArcGIS-style classes from Gi* z: Hot/Cold spot with 99 %, 95 % or 90 % confidence, else 'Not significant'.
    With fdr=True the confidence levels are applied to Benjamini-Hochberg adjusted p-values."""
    z = np.asarray(z, float)
    p = 2 * stats.norm.sf(np.abs(z))
    if fdr:
        p = bh(p)
    out = []
    for zi, pi in zip(z, p):
        lvl = "99 %" if pi <= 0.01 else ("95 %" if pi <= 0.05 else ("90 %" if pi <= 0.10 else None))
        out.append("Not significant" if lvl is None else f"{'Hot' if zi > 0 else 'Cold'} spot {lvl}")
    return out, p


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.minimum(q, 1)
    return out


HOTSPOT_COLOURS = {"Hot spot 99 %": "#b2182b", "Hot spot 95 %": "#ef8a62", "Hot spot 90 %": "#fddbc7",
                   "Not significant": "#d9d9d9", "Cold spot 90 %": "#d1e5f0", "Cold spot 95 %": "#67a9cf",
                   "Cold spot 99 %": "#2166ac"}
LISA_COLOURS = {"High-High": "#d7191c", "Low-Low": "#2c7bb6", "High-Low": "#fdae61", "Low-High": "#abd9e9",
                "Not significant": "#d9d9d9"}


# ------------------------------------------------------------------------------------------------ IDW
def idw(px, py, v, gx, gy, power=2.0, neighbours=None):
    """Inverse-distance-weighted values at the points (gx, gy). Exact at the sites."""
    gx, gy = np.asarray(gx, float).ravel(), np.asarray(gy, float).ravel()
    d = np.hypot(gx[:, None] - px[None, :], gy[:, None] - py[None, :])
    out = np.empty(len(gx))
    for i in range(len(gx)):
        di = d[i]
        if (di < 1e-12).any():
            out[i] = v[np.argmin(di)]
            continue
        idx = np.argsort(di)[:neighbours] if neighbours else slice(None)
        w = 1.0 / di[idx] ** power
        out[i] = (w * v[idx]).sum() / w.sum()
    return out


def idw_grid(px, py, v, n=80, power=2.0, neighbours=None, pad=0.05):
    """Interpolated surface on an n × n grid covering the sites (with a small margin)."""
    xr, yr = np.ptp(px) or 1.0, np.ptp(py) or 1.0
    gx = np.linspace(px.min() - pad * xr, px.max() + pad * xr, n)
    gy = np.linspace(py.min() - pad * yr, py.max() + pad * yr, n)
    XX, YY = np.meshgrid(gx, gy)
    return gx, gy, idw(px, py, v, XX, YY, power, neighbours).reshape(XX.shape)


def idw_cv(px, py, v, powers=(1, 1.5, 2, 2.5, 3, 4), neighbours=None):
    """Leave-one-out cross-validation: RMSE and mean error of IDW for each power."""
    rows = []
    n = len(v)
    for p in powers:
        pred = np.array([idw(np.delete(px, i), np.delete(py, i), np.delete(v, i), [px[i]], [py[i]], p,
                             neighbours)[0] for i in range(n)])
        err = pred - v
        rows.append({"Power": p, "RMSE": float(np.sqrt(np.mean(err ** 2))), "Mean error": float(err.mean()),
                     "R² (observed vs predicted)": float(np.corrcoef(v, pred)[0, 1] ** 2)})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ GeoJSON
def geojson_lines(gj):
    """Outlines (lists of lon/lat arrays) from GeoJSON Polygon / MultiPolygon / LineString features, to draw
    boundaries offline (rivers, catchments, districts)."""
    feats = gj.get("features", [gj]) if isinstance(gj, dict) else []
    out = []
    for f in feats:
        g = f.get("geometry", f) if isinstance(f, dict) else None
        if not g:
            continue
        t, c = g.get("type"), g.get("coordinates", [])
        rings = {"Polygon": c, "MultiPolygon": [r for poly in c for r in poly], "LineString": [c],
                 "MultiLineString": c}.get(t, [])
        for r in rings:
            a = np.asarray(r, float)
            if a.ndim == 2 and len(a) > 1:
                out.append((a[:, 0], a[:, 1]))
    return out


# ------------------------------------------------------------------------------------------------ example
def example(seed=3):
    """Topsoil lead around a former smelter: 80 sampling sites in a 12 × 10 km area (WGS84 longitude/latitude)
    with a contamination plume downwind of the source and a clean upland area."""
    rng = np.random.default_rng(seed)
    lon0, lat0 = 7.20, 51.45
    n = 80
    dx, dy = rng.uniform(-6, 6, n), rng.uniform(-5, 5, n)  # km
    src = np.array([-2.0, 1.0])
    r = np.hypot(dx - src[0], dy - src[1])
    downwind = np.exp(-((dx - src[0] - 2.5) ** 2 + (dy - src[1] + 0.8) ** 2) / 8)
    pb = 35 + 420 * np.exp(-r / 1.4) + 160 * downwind - 12 * (dy < -3) + rng.lognormal(0, 0.25, n) * 12
    lon = lon0 + dx / (R_EARTH * np.cos(np.deg2rad(lat0))) * 180 / np.pi
    lat = lat0 + dy / R_EARTH * 180 / np.pi
    return pd.DataFrame({"Site": [f"S{i + 1:02d}" for i in range(n)], "Longitude": lon.round(5),
                         "Latitude": lat.round(5), "Pb_mg_kg": pb.round(1),
                         "Land_use": rng.choice(["Arable", "Grassland", "Forest", "Garden"], n)})
