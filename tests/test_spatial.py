"""Checks of the spatial statistics against PySAL (esda 2.10 / libpysal 4.15, reference values computed with them
on the example data) and against known properties. Run with: python tests/test_spatial.py"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import spatial as G  # noqa: E402

D0 = G.example()
PX, PY = G.to_km(D0["Longitude"], D0["Latitude"])
Y = D0["Pb_mg_kg"].to_numpy()
DIST = G.distances(PX, PY)
W_BAND = G.weights(DIST, "Distance band", G.min_band(DIST) * 1.5)


def test_projection_matches_great_circle_distances():
    i, j = 0, 1
    gc = G.haversine(D0["Longitude"][i], D0["Latitude"][i], D0["Longitude"][j], D0["Latitude"][j])
    assert abs(DIST[i, j] - gc) / gc < 0.005


def test_global_moran_equals_esda():
    r = G.moran(Y, W_BAND, permutations=999)
    assert abs(r["Moran's I"] - 0.7051898379339218) < 1e-12
    assert abs(r["z (normality)"] - 11.623595336195793) < 1e-9
    assert abs(r["z (randomisation)"] - 11.779718351066359) < 1e-9
    assert r["p (permutation)"] == 0.001
    knn = G.moran(Y, G.weights(DIST, "k nearest", k=6), permutations=0)
    assert abs(knn["Moran's I"] - 0.7177964568044936) < 1e-12 and abs(knn["z (randomisation)"] - 12.734809052708856) < 1e-9
    inv = G.moran(Y, G.weights(DIST, "Inverse distance", band=3.0), permutations=0)
    assert abs(inv["Moran's I"] - 0.6460496039047281) < 1e-12 and abs(inv["z (randomisation)"] - 12.325049973567078) < 1e-9


def test_no_pattern_in_random_values():
    rng = np.random.default_rng(5)
    ps = [G.moran(rng.normal(size=len(Y)), W_BAND, permutations=199, seed=k)["p (permutation)"] for k in range(40)]
    assert 0.0 < np.mean(np.array(ps) < 0.05) < 0.2  # about 5 % false positives


def test_local_moran_and_gi_star_equal_esda():
    L = G.local_moran(Y, W_BAND, permutations=0)
    assert np.allclose(L["Local I"][:5], [0.7251041036, 0.0591503315, 0.0338293352, -0.0360481157, 0.5820812758])
    n = len(Y)
    assert abs(L["Local I"].sum() / n - G.moran(Y, W_BAND, 0)["Moran's I"] * (n - 1) / n) < 1e-9  # LISA sums to I
    z = G.getis_ord_star(Y, W_BAND)
    assert np.allclose(z[:5], [-1.784722064, -0.8773291947, -0.476461016, 0.5355154613, -1.0944601174])


def test_hotspots_find_the_source():
    cls, _ = G.hotspot_classes(G.getis_ord_star(Y, W_BAND), fdr=True)
    hot = np.array([c.startswith("Hot") for c in cls])
    assert hot.sum() >= 5 and Y[hot].mean() > 2.5 * Y[~hot].mean()


def test_idw_exact_at_sites_and_within_range():
    v = G.idw(PX, PY, Y, PX[:5], PY[:5])
    assert np.allclose(v, Y[:5])
    _, _, Z = G.idw_grid(PX, PY, Y, n=30)
    assert Z.min() >= Y.min() - 1e-9 and Z.max() <= Y.max() + 1e-9
    cv = G.idw_cv(PX, PY, Y, powers=(1, 2, 3))
    assert cv["RMSE"].is_monotonic_decreasing  # the smooth plume prefers local weights


def test_geojson_outlines():
    gj = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "geometry": {"type": "Polygon", "coordinates": [[[0, 0], [1, 0], [1, 1], [0, 0]]]}},
        {"type": "Feature", "geometry": {"type": "LineString", "coordinates": [[0, 0], [2, 2]]}}]}
    lines = G.geojson_lines(gj)
    assert len(lines) == 2 and list(lines[0][0]) == [0, 1, 1, 0]


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
