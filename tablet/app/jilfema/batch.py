"""Batch analyses: the same analysis run on many groups (compounds, species, analytes, plates, files) in one go,
with the same calculations as the single-analysis pages.

- dose_response: EC10/EC50… per group, best model by AIC (as Ecotoxicology → Dose-response);
- calibration: one calibration line per analyte with LOD/LOQ, and the unknowns quantified with their confidence
  interval (as Calibration & validation)."""

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

from jilfema import ecotox as E


def stack_files(frames):
    """[(file name, DataFrame)] → one long table with a 'Source' column (one group per file)."""
    out = [d.assign(Source=name) for name, d in frames]
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


LIMITS = {"3 parameters: response falls to 0": (0.0, None), "4 parameters: estimate both levels": (None, None),
          "2 parameters: % effect from 0 to 100": (100.0, 0.0)}


def dose_response(df, group, conc, response=None, affected=None, total=None, models=None, ecx=(10, 50),
                  scale="log", limits="4 parameters: estimate both levels", progress=None):
    """One row per group: best model (lowest AIC), its ECx with 95 % CI, goodness of fit. Returns (table, fits).
    limits: as Ecotoxicology → Dose-response (continuous data): which response levels are fixed."""
    fix_c, fix_d = LIMITS[limits]
    models = list(models or E.MODELS)
    rows, fits = [], {}
    groups = list(df.groupby(group, sort=False)) if group else [("All data", df)]
    for gi, (g, d) in enumerate(groups):
        row = {"Group": g, "n": len(d)}
        cand = []
        for m in models:
            try:
                if response:
                    f = E.fit_continuous(d[conc], d[response], m, fix_c=fix_c, fix_d=fix_d)
                else:
                    f = E.fit_quantal(d[conc], d[affected], d[total], m)
                if np.isfinite(f.aic):
                    cand.append(f)
            except (ValueError, np.linalg.LinAlgError, FloatingPointError):
                continue
        if not cand:
            row["Note"] = "no model could be fitted"
            rows.append(row)
            continue
        best = min(cand, key=lambda f: f.aic)
        fits[g] = best
        row.update({"Best model": best.model, "AIC": best.aic,
                    "Fit p" if response else "Goodness-of-fit p": best.lof_p if response else best.gof_p})
        for x in ecx:
            est, lo, hi, _ = best.ecx(x, scale=scale)
            row[f"EC{x:g}"], row[f"EC{x:g} low"], row[f"EC{x:g} high"] = est, lo, hi
        xmax = float(np.nanmax(np.asarray(d[conc], float)))
        if any(row.get(f"EC{x:g}", 0) > xmax for x in ecx):
            row["Note"] = "an ECx lies above the highest concentration (extrapolated)"
        rows.append(row)
        if progress:
            progress((gi + 1) / len(groups))
    return pd.DataFrame(rows), fits


def calibration(df, analyte, conc, response, sample=None, weight="None", alpha=0.05):
    """Per analyte: linear least-squares calibration from the rows with a concentration (standards), LOD/LOQ
    (3.3 and 10 × Sy/x / slope), and the concentration of the rows without one (unknowns) with its confidence
    interval (unweighted: ISO 8466-1 / Miller & Miller formula). Returns (calibration table, unknowns table)."""
    cal_rows, unk_rows = [], []
    groups = list(df.groupby(analyte, sort=False)) if analyte else [("All data", df)]
    for a, d in groups:
        x_all = pd.to_numeric(d[conc], errors="coerce")
        y_all = pd.to_numeric(d[response], errors="coerce")
        std = x_all.notna() & y_all.notna()
        x, y = x_all[std].to_numpy(float), y_all[std].to_numpy(float)
        if len(x) < 3 or np.ptp(x) == 0:
            cal_rows.append({"Analyte": a, "n standards": len(x), "Note": "fewer than 3 standards"})
            continue
        w = {"None": np.ones_like(x), "1/x": 1 / np.where(x > 0, x, np.nan),
             "1/x²": 1 / np.where(x > 0, x, np.nan) ** 2}[weight]
        ok = np.isfinite(w)
        X = sm.add_constant(x[ok])
        res = sm.WLS(y[ok], X, weights=w[ok]).fit()
        b0, b1 = res.params
        n = int(ok.sum())
        syx = float(np.sqrt(np.sum((y[ok] - (b0 + b1 * x[ok])) ** 2) / (n - 2)))
        r2 = float(np.corrcoef(x[ok], y[ok])[0, 1] ** 2)
        cal_rows.append({"Analyte": a, "n standards": n, "Slope": b1, "Intercept": b0, "R²": r2, "Sy/x": syx,
                         "LOD": 3.3 * syx / b1, "LOQ": 10 * syx / b1, "Weighting": weight,
                         "Range": f"{x.min():g}–{x.max():g}"})
        t = stats.t.ppf(1 - alpha / 2, n - 2)
        sxx = float(np.sum((x[ok] - x[ok].mean()) ** 2))
        unk = d[x_all.isna() & y_all.notna()]
        for _, r in unk.iterrows():
            y0 = float(r[response])
            x0 = (y0 - b0) / b1
            s_x0 = syx / abs(b1) * np.sqrt(1 + 1 / n + (y0 - y[ok].mean()) ** 2 / (b1 ** 2 * sxx))
            row = {"Analyte": a, "Sample": r[sample] if sample else r.name, "Response": y0, "Concentration": x0,
                   "CI low": x0 - t * s_x0 if weight == "None" else np.nan,
                   "CI high": x0 + t * s_x0 if weight == "None" else np.nan}
            notes = []
            if x0 < 3.3 * syx / b1:
                notes.append("< LOD")
            elif x0 < 10 * syx / b1:
                notes.append("< LOQ")
            if x0 > x.max():
                notes.append("above the calibration range")
            row["Note"] = ", ".join(notes)
            unk_rows.append(row)
    return pd.DataFrame(cal_rows), pd.DataFrame(unk_rows)


def example_calibration(seed=4):
    """Three analytes, 6 standards in duplicate and 4 samples each (concentration empty)."""
    rng = np.random.default_rng(seed)
    rows = []
    for a, slope, icpt in [("Atrazine", 1520.0, 80.0), ("Diuron", 980.0, 40.0), ("Carbamazepine", 2410.0, 120.0)]:
        for c in [0.5, 1, 2, 5, 10, 20]:
            for _ in range(2):
                rows.append({"Analyte": a, "Sample": f"Std {c:g}", "Conc_ug_L": c,
                             "Area": icpt + slope * c * (1 + rng.normal(0, 0.02)) + rng.normal(0, 30)})
        for s, c in zip(["River A", "River B", "WWTP in", "WWTP out"], rng.uniform(0.3, 15, 4)):
            rows.append({"Analyte": a, "Sample": s, "Conc_ug_L": np.nan,
                         "Area": icpt + slope * c * (1 + rng.normal(0, 0.02))})
    return pd.DataFrame(rows)


def example_dose_response(seed=8):
    """Algal growth inhibition (%) for three compounds, 6 concentrations × 3 replicates + controls."""
    rng = np.random.default_rng(seed)
    rows = []
    for comp, ec50, slope in [("Diuron", 12.0, 1.8), ("Copper", 45.0, 2.5), ("Triclosan", 3.0, 1.2)]:
        for c in [0, ec50 / 8, ec50 / 4, ec50 / 2, ec50, ec50 * 2, ec50 * 4]:
            for _ in range(3):
                inh = 0 if c == 0 else 100 / (1 + (ec50 / c) ** slope)
                rows.append({"Compound": comp, "Conc_ug_L": round(c, 3), "Inhibition_pct": inh + rng.normal(0, 4)})
    return pd.DataFrame(rows)
