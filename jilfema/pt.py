"""Proficiency testing and interlaboratory studies.

- ISO 13528:2022: robust mean and standard deviation by Algorithm A, standard uncertainty of the assigned value
  (1.25·s*/√p), and performance scores z, z′, ζ (zeta) and Eₙ with their usual limits.
- ISO 5725-2:2019: repeatability and reproducibility from a precision experiment (laboratories × replicates):
  s_r, s_L, s_R, limits r = 2.8·s_r and R = 2.8·s_R, Mandel's h and k with their 1 % / 5 % critical values, and
  Cochran's test.
"""

import numpy as np
import pandas as pd
from scipy import stats


# ------------------------------------------------------------------------------------------------ ISO 13528
def algorithm_a(x, tol=1e-6, max_iter=200):
    """Robust mean x* and standard deviation s* (ISO 13528 Annex C, Algorithm A). Returns (x*, s*, iterations)."""
    x = np.asarray(pd.to_numeric(pd.Series(x), errors="coerce").dropna(), float)
    if len(x) < 3:
        raise ValueError("Algorithm A needs at least 3 results.")
    xs = float(np.median(x))
    ss = 1.483 * float(np.median(np.abs(x - xs)))
    if ss == 0:
        ss = float(np.std(x, ddof=1)) or 1e-12
    for it in range(1, max_iter + 1):
        d = 1.5 * ss
        w = np.clip(x, xs - d, xs + d)
        new_x, new_s = float(w.mean()), 1.134 * float(w.std(ddof=1))
        done = abs(new_x - xs) <= tol * max(abs(xs), 1e-12) and abs(new_s - ss) <= tol * max(ss, 1e-12)
        xs, ss = new_x, new_s
        if done:
            return xs, ss, it
    return xs, ss, max_iter


def u_assigned(s_star, p):
    """Standard uncertainty of a consensus assigned value: 1.25·s*/√p (ISO 13528, 7.7.3)."""
    return 1.25 * s_star / np.sqrt(p)


def scores(results, x_pt, sigma_pt, u_xpt=0.0, u_lab=None, U_lab=None, U_xpt=None):
    """z, z′ (includes u(x_pt)), ζ (lab and assigned-value standard uncertainties) and Eₙ (expanded uncertainties)
    for each laboratory result. Returns a DataFrame with the scores and their evaluation."""
    x = np.asarray(results, float)
    out = pd.DataFrame({"Result": x, "Deviation": x - x_pt})
    out["z"] = (x - x_pt) / sigma_pt
    out["z′"] = (x - x_pt) / np.sqrt(sigma_pt ** 2 + u_xpt ** 2)
    if u_lab is not None:
        out["ζ"] = (x - x_pt) / np.sqrt(np.asarray(u_lab, float) ** 2 + u_xpt ** 2)
    if U_lab is not None:
        Ux = U_xpt if U_xpt is not None else 2 * u_xpt
        out["Eₙ"] = (x - x_pt) / np.sqrt(np.asarray(U_lab, float) ** 2 + Ux ** 2)

    def judge(v):
        a = abs(v)
        return "satisfactory" if a <= 2 else ("questionable" if a < 3 else "unsatisfactory")
    out["Evaluation (z)"] = [judge(v) for v in out["z"]]
    if "Eₙ" in out:
        out["Evaluation (Eₙ)"] = ["satisfactory" if abs(v) <= 1 else "unsatisfactory" for v in out["Eₙ"]]
    return out


def assigned_value_ok(u_xpt, sigma_pt):
    """ISO 13528: u(x_pt) ≤ 0.3·σ_pt → the uncertainty of the assigned value is negligible (use z); else z′."""
    return u_xpt <= 0.3 * sigma_pt


# ------------------------------------------------------------------------------------------------ ISO 5725-2
def precision(df, lab, value):
    """Repeatability and reproducibility from a balanced or unbalanced precision experiment (one level).
    Returns (summary dict, per-laboratory table with Mandel's h and k)."""
    d = df[[lab, value]].dropna()
    g = d.groupby(lab)[value]
    n_i = g.size()
    m_i = g.mean()
    s_i = g.std(ddof=1)
    p = len(n_i)
    if p < 3 or (n_i < 2).all():
        raise ValueError("Needs at least 3 laboratories with replicate results.")
    N = n_i.sum()
    sr2 = float(((n_i - 1) * s_i ** 2).sum() / (n_i - 1).sum())
    m = float((n_i * m_i).sum() / N)
    sd2 = float((n_i * (m_i - m) ** 2).sum() / (p - 1))
    n_bar = float((N - (n_i ** 2).sum() / N) / (p - 1))
    sL2 = max((sd2 - sr2) / n_bar, 0.0)
    sr, sL = np.sqrt(sr2), np.sqrt(sL2)
    sR = np.sqrt(sr2 + sL2)
    h = (m_i - m_i.mean()) / m_i.std(ddof=1)
    k = s_i / np.sqrt((s_i ** 2).mean())
    n = int(round(n_i.mean()))
    summary = {"Laboratories p": p, "Results": int(N), "General mean m": m, "s_r (repeatability SD)": float(sr),
               "s_L (between-lab SD)": float(sL), "s_R (reproducibility SD)": float(sR),
               "RSD_r %": 100 * sr / m if m else np.nan, "RSD_R %": 100 * sR / m if m else np.nan,
               "r = 2.8·s_r": 2.8 * float(sr), "R = 2.8·s_R": 2.8 * float(sR)}
    hc5, hc1 = mandel_h_crit(p, 0.05), mandel_h_crit(p, 0.01)
    kc5, kc1 = mandel_k_crit(p, n, 0.05), mandel_k_crit(p, n, 0.01)
    tab = pd.DataFrame({"n": n_i, "Mean": m_i, "SD": s_i, "h": h, "k": k})

    def flag(v, c5, c1, two_sided=True):
        a = abs(v) if two_sided else v
        return "straggler (5 %)" if c5 < a <= c1 else ("outlier (1 %)" if a > c1 else "")
    tab["h check"] = [flag(v, hc5, hc1) for v in tab["h"]]
    tab["k check"] = [flag(v, kc5, kc1, two_sided=False) for v in tab["k"]]
    c, c_crit5, c_crit1 = cochran(s_i, n)
    summary.update({"Mandel h critical 5 % / 1 %": f"{hc5:.2f} / {hc1:.2f}",
                    "Mandel k critical 5 % / 1 %": f"{kc5:.2f} / {kc1:.2f}",
                    "Cochran C (largest variance)": c,
                    "Cochran critical 5 % / 1 %": f"{c_crit5:.3f} / {c_crit1:.3f}"})
    return summary, tab.reset_index()


def mandel_h_crit(p, alpha):
    """Critical value of Mandel's h (ISO 5725-2, Table 6 formula): (p−1)t / √(p(t² + p − 2)), t two-sided."""
    t = stats.t.ppf(1 - alpha / 2, p - 2)
    return float((p - 1) * t / np.sqrt(p * (t ** 2 + p - 2)))


def mandel_k_crit(p, n, alpha):
    """Critical value of Mandel's k: √(p / (1 + (p − 1)/F)), F upper quantile with n−1 and (p−1)(n−1) DoF."""
    F = stats.f.ppf(1 - alpha, n - 1, (p - 1) * (n - 1))
    return float(np.sqrt(p / (1 + (p - 1) / F)))


def cochran(sds, n):
    """Cochran's C = s²_max / Σs² and its 5 % / 1 % critical values (F-based approximation)."""
    v = np.asarray(sds, float) ** 2
    p = len(v)
    c = float(v.max() / v.sum())

    def crit(alpha):
        F = stats.f.ppf(1 - alpha / p, n - 1, (p - 1) * (n - 1))
        return float(1 / (1 + (p - 1) / F))
    return c, crit(0.05), crit(0.01)


def example_pt(seed=4):
    """A proficiency-test round: 24 laboratories reporting nitrate (mg/L) with their expanded uncertainty;
    two laboratories have gross errors."""
    rng = np.random.default_rng(seed)
    x = rng.normal(25.0, 1.1, 24)
    x[5], x[17] = 31.5, 19.2
    return pd.DataFrame({"Laboratory": [f"Lab {i + 1:02d}" for i in range(24)], "Result": x.round(2),
                         "U (k=2)": rng.uniform(1.0, 3.5, 24).round(2)})
