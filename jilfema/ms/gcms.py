"""GC-MS helpers (ideas of SIMAT, Ranjbar et al. 2015, BMC Bioinformatics 16:259): retention indices from an
n-alkane series, and the choice of SIM ions for target compounds.

- Retention index: temperature-programmed (linear) index of van den Dool & Kratz (1963),
  RI = 100·[n + (t − tₙ)/(tₙ₊₁ − tₙ)], or the isothermal Kováts index with log retention times; outside the
  alkane range the nearest pair is extrapolated (marked).
- SIM ions: for each target, the most intense fragments of its library spectrum that are not shared (above
  `max_shared` % relative intensity) by any other target eluting within ± rt_window; with the share of the
  spectrum they cover.
"""

import numpy as np
import pandas as pd

METHODS = ["Linear (van den Dool & Kratz, temperature programme)", "Logarithmic (Kováts, isothermal)"]


def retention_index(rt, alkanes, method=METHODS[0]):
    """rt: retention times; alkanes: DataFrame with columns Carbon (number) and RT. Returns (RI array, extrapolated
    flags)."""
    a = alkanes.dropna().sort_values("RT")
    n = a["Carbon"].to_numpy(float)
    t = a["RT"].to_numpy(float)
    if len(a) < 2:
        raise ValueError("Needs the retention times of at least two n-alkanes.")
    if np.any(np.diff(t) <= 0) or np.any(np.diff(n) <= 0):
        raise ValueError("Alkane retention times must increase with the carbon number.")
    rt = np.asarray(rt, float)
    tt = np.log(t) if method == METHODS[1] else t
    x = np.log(rt) if method == METHODS[1] else rt
    k = np.clip(np.searchsorted(tt, x) - 1, 0, len(tt) - 2)
    ri = 100 * (n[k] + (n[k + 1] - n[k]) * (x - tt[k]) / (tt[k + 1] - tt[k]))
    extra = (rt < t[0]) | (rt > t[-1])
    return ri, extra


def example_alkanes():
    """C8–C30 alkanes on a typical 5 % phenyl column, 10 °C/min (illustrative)."""
    c = np.arange(8, 31)
    return pd.DataFrame({"Carbon": c, "RT": np.round(2.1 + 0.95 * (c - 8) + 0.004 * (c - 8) ** 2, 3)})


def sim_ions(targets, n_ions=3, rt_window=0.2, max_shared=10.0, min_mz=50.0):
    """targets: list of dicts Name, RT, Spectrum [(m/z, intensity)…] (nominal masses are fine). Returns a DataFrame:
    Name, RT, quantifier and qualifier ions with their relative intensities, ions dropped as shared, coverage (%)."""
    rows = []
    specs = []
    for t in targets:
        sp = np.asarray(t.get("Spectrum") or [], float).reshape(-1, 2)
        sp = sp[sp[:, 0] >= min_mz] if len(sp) else sp
        rel = sp[:, 1] / sp[:, 1].max() * 100 if len(sp) else sp[:, 1]
        specs.append({np.round(m): r for m, r in zip(sp[:, 0], rel)})
    for k, t in enumerate(targets):
        near = [j for j, u in enumerate(targets) if j != k and abs(float(u["RT"]) - float(t["RT"])) <= rt_window]
        own = sorted(specs[k].items(), key=lambda kv: -kv[1])
        chosen, dropped = [], []
        for m, r in own:
            if any(specs[j].get(m, 0) > max_shared for j in near):
                dropped.append(int(m))
                continue
            chosen.append((int(m), r))
            if len(chosen) >= n_ions:
                break
        total = sum(specs[k].values()) or 1
        rows.append({"Name": t["Name"], "RT": float(t["RT"]),
                     "Quantifier": chosen[0][0] if chosen else None,
                     "Qualifiers": ", ".join(f"{m} ({r:.0f} %)" for m, r in chosen[1:]),
                     "Shared ions dropped": ", ".join(map(str, dropped[:8])),
                     "Co-eluting targets": ", ".join(targets[j]["Name"] for j in near),
                     "Coverage (%)": sum(r for _, r in chosen) / total * 100})
    return pd.DataFrame(rows)
