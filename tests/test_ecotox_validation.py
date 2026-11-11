"""Validation of JILFEMA's ecotoxicology statistics against published R results.

Reference values come from the R packages drc (Ritz et al. 2015), ssdtools (snapshot tests, CCME boron data),
statistical tables (Williams 1971; Dunnett 1955) and statsmodels. Run with:  python -m pytest tests   (or: python tests/test_ecotox_validation.py)
"""

import os
import sys

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import ecotox as e  # noqa: E402


def close(actual, expected, abs=0.0, rel=0.0):
    np.testing.assert_allclose(np.asarray(actual, float), np.asarray(expected, float), atol=abs, rtol=rel)

# drc::ryegrass (root length vs ferulic acid, mM)
RYEGRASS_CONC = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.94, 0.94, 0.94, 1.88, 1.88, 1.88, 3.75, 3.75, 3.75, 7.5, 7.5, 7.5, 15.0, 15.0, 15.0, 30.0, 30.0, 30.0]
RYEGRASS_ROOTL = [7.58, 8.0, 8.328571, 7.25, 7.375, 7.9625, 8.355556, 6.914286, 7.75, 6.871429, 6.45, 5.922222, 1.925, 2.885714, 4.233333, 1.1875, 0.857143, 1.057143, 0.6875, 0.525, 0.825, 0.25, 0.22, 0.44]
# drc::finney71 (quantal)
FINNEY = pd.DataFrame({"dose": [10.2, 7.7, 5.1, 3.8, 2.6, 0.0], "total": [50, 49, 46, 48, 50, 49],
                       "affected": [44, 42, 24, 16, 6, 0]})
# PMCMRplus::trout (OECD 54 annex), trout weight (mg) by concentration
TROUT_CONC = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 10.0, 25.0, 25.0, 25.0, 25.0, 25.0, 25.0, 25.0, 25.0, 25.0, 60.0, 60.0, 60.0, 60.0, 60.0, 60.0, 60.0, 60.0, 60.0, 60.0, 150.0, 150.0, 150.0, 150.0, 150.0, 150.0, 150.0, 150.0, 150.0, 150.0, 1000.0, 1000.0, 1000.0, 1000.0, 1000.0, 1000.0, 1000.0, 1000.0]
TROUT_Y = [39.5419, 42.1589, 45.131, 45.7584, 46.3502, 48.4031, 49.175, 51.2812, 51.8452, 52.9215, 54.8646, 55.5785, 56.4552, 56.9496, 60.4886, 62.029, 64.3035, 72.5645, 43.257, 45.3761, 50.7812, 53.8215, 53.8444, 54.4215, 54.4328, 54.8774, 56.6354, 59.5528, 33.7865, 36.9014, 42.258, 44.5783, 45.8729, 47.206, 49.0197, 49.0803, 58.0969, 41.425, 41.4392, 42.7406, 43.4315, 44.1543, 45.7393, 49.1442, 51.0632, 51.6004, 60.2623, 32.6964, 39.6888, 41.6733, 42.0448, 42.4995, 47.3381, 47.8829, 48.1557, 52.626, 53.3945, 31.2249, 40.1562, 43.2021, 44.2384, 44.9417, 52.773, 56.0988, 60.1649]


def test_drc_ryegrass_ll4():
    """drc: drm(rootl ~ conc, data = ryegrass, fct = LL.4()) -> b 2.98222 (0.46506), c 0.48141 (0.21219),
    d 7.79296 (0.18857), e 3.05795 (0.18573)."""
    f = e.fit_continuous(RYEGRASS_CONC, RYEGRASS_ROOTL, "Log-logistic")
    b, c, d, ee = f.theta[0], f.theta[2], f.theta[3], np.exp(f.theta[1])
    close((b, c, d, ee), (2.98222, 0.48141, 7.79296, 3.05795), abs=2e-4)
    se = f.param_table()["SE"].to_numpy()
    close(se, [0.46506, 0.18573, 0.21219, 0.18857], abs=2e-4)
    est, lo, hi, s = f.ecx(50, scale="linear")
    close(s, 0.18573, abs=2e-4)


def test_drc_finney71_quantal_matches_glm():
    """LL.2 / LN.2 binomial fits equal a logit / probit GLM on log(dose); drc reports e = 4.83 for LL.2."""
    import statsmodels.api as sm
    m = FINNEY[FINNEY.dose > 0]
    X = sm.add_constant(np.log(m.dose))
    for link, model in ((sm.families.links.Logit(), "Log-logistic"), (sm.families.links.Probit(), "Log-normal (probit)")):
        g = sm.GLM(np.c_[m.affected, m.total - m.affected], X, family=sm.families.Binomial(link)).fit(method="newton")
        b, le = g.params.iloc[1], -g.params.iloc[0] / g.params.iloc[1]
        f = e.fit_quantal(FINNEY.dose, FINNEY.affected, FINNEY.total, model)
        close(f.theta[0], b, rel=1e-4)
        close(np.exp(f.theta[1]), np.exp(le), rel=1e-4)
    close(np.exp(e.fit_quantal(FINNEY.dose, FINNEY.affected, FINNEY.total).theta[1]), 4.829, abs=1e-3)


def test_williams_critical_values_table():
    """Williams (1971) Table 1, infinite df, equal n: 1.645, 1.716, 1.739, 1.750."""
    n = np.full(5, 1000.0)
    rng = np.random.default_rng(0)
    sim = rng.normal(0, 1, (200000, 5)) / np.sqrt(n)
    tb = e._williams_tbar(sim, n, np.ones(200000), 1000.0)
    close(np.quantile(tb, 0.95, axis=0), [1.645, 1.716, 1.739, 1.750], abs=0.012)


def test_dunnett_critical_value_table():
    """Dunnett (1955) one-sided table: 4 treatments, df 20, alpha 0.05 -> 2.30."""
    close(e.dunnett_critical(5, [5] * 4, 20), 2.30, abs=0.01)


def test_trout_noec_oecd54():
    for method in ("Dunnett", "Williams (step-down)", "Jonckheere-Terpstra (step-down)"):
        _, info = e.noec_continuous(TROUT_CONC, TROUT_Y, "decrease", method)
        assert (info["NOEC"], info["LOEC"]) == (10.0, 25.0)


BORON = e.example_boron()["Value_mg_L"].to_numpy()
# ssdtools snapshot tests (hc.csv, glance/fit.csv, boron_pred): HC5 and AICc weights per distribution
SSDTOOLS_HC5 = {"Gamma": (1.07428, 0.356574), "Log-Gumbel": (1.76939, 0.0134466), "Log-logistic": (1.56226, 0.0656452),
                "Log-normal": (1.68117, 0.177236), "Log-normal mixture": (1.54147, 0.0296268),
                "Weibull": (1.08673, 0.357472)}


def test_ssdtools_boron():
    fits = [e.SSDFit(m, BORON) for m in e.SSD_MODELS]
    w = e.ssd_weights(fits)
    for f, wi in zip(fits, w):
        hc, wt = SSDTOOLS_HC5[f.model]
        close(f.hc(0.05), hc, rel=2e-4)
        close(wi, wt, abs=2e-4)
    close(e.ssd_average(fits, 0.05, n_boot=50)["est"], 1.256778, rel=1e-4)


def test_aldenberg_jaworska_large_n():
    """With many species the tolerance factor tends to z(0.95) = 1.645."""
    vals = np.exp(stats.norm.ppf((np.arange(1, 2001) - 0.5) / 2000))
    med, low, k = e.aldenberg_jaworska(vals)
    close(k[0.5], 1.645, abs=0.01)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
