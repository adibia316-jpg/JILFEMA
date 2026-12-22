"""Algal and cyanobacterial growth inhibition tests (OECD 201): biomass calibration and growth endpoints.

Biomass calibration: in OECD 201 biomass may be measured with a surrogate (optical density at 680/750 nm, in vivo
chlorophyll fluorescence, particle/cell counter) if its relation to cell density is established. Here the surrogate
signal y is calibrated against counted cell densities x (classical calibration, y = f(x)) and inverted to give cells
from a measured signal, with linearity (Mandel), LOD/LOQ and working range.

Growth endpoints and validity criteria follow OECD Test Guideline 201 (2011):
- average specific growth rate mu = (ln X_end - ln X_0) / (t_end - t_0), per replicate (ErCx endpoint)
- section-by-section (daily) growth rates; yield = X_end - X_0 (EyCx endpoint); area under the growth curve
- control validity: biomass increase >= 16-fold within 72 h; mean CV of section-by-section rates <= 35 %;
  CV of the average growth rate in replicate controls <= 7 % (Raphidocelis/Pseudokirchneriella subcapitata,
  Desmodesmus subspicatus) or <= 10 % (other, less frequently tested species, e.g. cyanobacteria)
"""

import numpy as np
import pandas as pd
from scipy import stats

MODELS = ["Linear", "Linear through origin", "Quadratic", "Log-log (power)"]
STANDARD_SPECIES_CV = 7.0
OTHER_SPECIES_CV = 10.0


class BiomassCalibration:
    """Signal = f(cells) fitted by least squares; to_cells() inverts it."""

    def __init__(self, cells, signal, model="Linear"):
        x, y = np.asarray(cells, float), np.asarray(signal, float)
        ok = np.isfinite(x) & np.isfinite(y)
        if model == "Log-log (power)":
            ok &= (x > 0) & (y > 0)
        self.x, self.y, self.model = x[ok], y[ok], model
        if len(self.x) < 3:
            raise ValueError("At least 3 calibration points are needed.")
        X = self._design(self.x)
        yy = np.log10(self.y) if model == "Log-log (power)" else self.y
        self.coef, *_ = np.linalg.lstsq(X, yy, rcond=None)
        fitted = X @ self.coef
        self.resid = yy - fitted
        self.df = len(yy) - X.shape[1]
        self.s_yx = float(np.sqrt(np.sum(self.resid ** 2) / self.df)) if self.df > 0 else np.nan
        ss_tot = np.sum((yy - yy.mean()) ** 2) if model != "Linear through origin" else np.sum(yy ** 2)
        self.r2 = float(1 - np.sum(self.resid ** 2) / ss_tot) if ss_tot > 0 else np.nan

    def _design(self, x):
        x = np.asarray(x, float)
        if self.model == "Linear":
            return np.column_stack([np.ones_like(x), x])
        if self.model == "Linear through origin":
            return x[:, None]
        if self.model == "Quadratic":
            return np.column_stack([np.ones_like(x), x, x ** 2])
        return np.column_stack([np.ones_like(x), np.log10(x)])

    def signal(self, cells):
        v = self._design(cells) @ self.coef
        return 10 ** v if self.model == "Log-log (power)" else v

    @property
    def slope(self):
        """Sensitivity (signal per cell) at the low end, used for LOD/LOQ."""
        if self.model == "Linear":
            return self.coef[1]
        if self.model == "Linear through origin":
            return self.coef[0]
        if self.model == "Quadratic":
            return self.coef[1]
        return np.nan

    def to_cells(self, signal):
        y = np.asarray(signal, float)
        c = self.coef
        if self.model == "Linear":
            return (y - c[0]) / c[1]
        if self.model == "Linear through origin":
            return y / c[0]
        if self.model == "Log-log (power)":
            with np.errstate(divide="ignore", invalid="ignore"):
                return 10 ** ((np.log10(y) - c[0]) / c[1])
        # quadratic: root of c2 x^2 + c1 x + (c0 - y) = 0 inside the calibrated range
        out = np.full(y.shape, np.nan)
        for i, v in np.ndenumerate(y):
            roots = np.roots([c[2], c[1], c[0] - v]) if c[2] != 0 else np.array([(v - c[0]) / c[1]])
            real = roots[np.isreal(roots)].real
            if len(real):
                mid = (self.x.min() + self.x.max()) / 2
                out[i] = real[np.argmin(np.abs(real - mid))]
        return out

    def lod_loq(self):
        """LOD = 3.3 s_y/x / slope and LOQ = 10 s_y/x / slope (ICH Q2), in cells; linear models only."""
        if not np.isfinite(self.slope) or self.slope == 0:
            return np.nan, np.nan
        return 3.3 * self.s_yx / abs(self.slope), 10 * self.s_yx / abs(self.slope)

    def in_range(self, cells):
        c = np.asarray(cells, float)
        return (c >= self.x.min()) & (c <= self.x.max())


def mandel_test(cells, signal):
    """Mandel's fitting test: does a quadratic fit significantly better than a straight line? Returns (F, p)."""
    lin = BiomassCalibration(cells, signal, "Linear")
    quad = BiomassCalibration(cells, signal, "Quadratic")
    n = len(lin.x)
    if n < 4:
        return np.nan, np.nan
    ds2 = (n - 2) * lin.s_yx ** 2 - (n - 3) * quad.s_yx ** 2
    F = ds2 / quad.s_yx ** 2 if quad.s_yx > 0 else np.nan
    return float(F), float(stats.f.sf(F, 1, n - 3)) if np.isfinite(F) else np.nan


# ---------------------------------------------------------------- growth endpoints


def growth_table(df, conc, rep, time, biomass):
    """Per replicate: initial and final biomass, average specific growth rate, section-by-section rates, yield and
    area under the growth curve. Time in the unit given (rates per that unit)."""
    d = df[[conc, rep, time, biomass]].copy()
    d.columns = ["conc", "rep", "t", "x"]
    missing = d[["conc", "rep"]].isna().any(axis=1)
    if missing.any():
        raise ValueError(f"{int(missing.sum())} readings lack a concentration or replicate identifier.")
    d = d.sort_values(["conc", "rep", "t"])
    values=d[["conc","t","x"]].to_numpy(float)
    if np.isinf(values).any():
        raise ValueError("Growth data must contain finite concentrations, times and biomass readings.")
    if d.duplicated(["conc","rep","t"]).any():
        raise ValueError("Duplicate times within a concentration/replicate: combine technical readings explicitly before calculating growth rates.")
    rows, sections, excluded = [], [], []
    for (c, r), g in d.groupby(["conc", "rep"]):
        t, x = g["t"].to_numpy(float), g["x"].to_numpy(float)
        if len(t) < 2 or (x <= 0).any() or np.isnan(t).any() or np.isnan(x).any():
            reason = ("Fewer than two readings" if len(t) < 2 else
                      "Nonpositive biomass" if (x <= 0).any() else "Missing time or biomass")
            excluded.append({"Concentration": c, "Replicate": r, "Reason": reason})
            continue
        with np.errstate(divide="ignore", invalid="ignore"):
            mu = (np.log(x[-1]) - np.log(x[0])) / (t[-1] - t[0])
            sec = np.diff(np.log(x)) / np.diff(t)
        auc = float(np.sum((x[1:] + x[:-1] - 2 * x[0]) / 2 * np.diff(t)))  # area above the initial biomass
        rows.append({"Concentration": c, "Replicate": r, "Biomass start": x[0], "Biomass end": x[-1],
                     "Fold increase": x[-1] / x[0], "Growth rate µ": mu, "Yield": x[-1] - x[0], "AUC": auc,
                     "Start time": t[0], "End time": t[-1], "Readings": len(t),
                     "Schedule": ", ".join(map(str, t)),
                     "Duration": t[-1] - t[0], "CV section rates (%)": 100 * np.std(sec, ddof=1) / np.mean(sec)
                     if len(sec) > 1 and np.mean(sec) != 0 else np.nan})
        for k, s in enumerate(sec):
            sections.append({"Concentration": c, "Replicate": r, "Section": f"{t[k]:g}–{t[k + 1]:g}", "Rate": s})
    table = pd.DataFrame(rows)
    table.attrs["excluded"] = excluded
    return table, pd.DataFrame(sections)


def comparable_times(table):
    return all(table[k].nunique(dropna=False) == 1
               for k in ("Start time", "End time", "Duration") if k in table)


def _controls(table):
    if table.empty or "Concentration" not in table:
        raise ValueError("No usable growth endpoints.")
    ctrl=table[table["Concentration"]==0]
    if ctrl.empty:
        raise ValueError("No usable zero-concentration control. The lowest exposed concentration cannot replace the untreated control.")
    return ctrl


def inhibition(table):
    """% inhibition of growth rate (Ir), yield (Iy) and AUC relative to the mean of the zero-concentration controls, per concentration."""
    ctrl = _controls(table)
    if ctrl["Growth rate µ"].mean()<=0 or ctrl["Yield"].mean()<=0:
        raise ValueError("Control growth rate and yield must be positive before inhibition can be calculated.")
    m = table.groupby("Concentration").agg(**{"n": ("Growth rate µ", "size"),
                                              "Growth rate µ (mean)": ("Growth rate µ", "mean"),
                                              "Growth rate µ (SD)": ("Growth rate µ", "std"),
                                              "Yield (mean)": ("Yield", "mean"), "AUC (mean)": ("AUC", "mean")})
    m["Inhibition of growth rate Ir (%)"] = 100 * (ctrl["Growth rate µ"].mean() - m["Growth rate µ (mean)"]) / \
        ctrl["Growth rate µ"].mean()
    m["Inhibition of yield Iy (%)"] = 100 * (ctrl["Yield"].mean() - m["Yield (mean)"]) / ctrl["Yield"].mean()
    m["Inhibition of AUC (%)"] = 100 * (ctrl["AUC"].mean() - m["AUC (mean)"]) / ctrl["AUC"].mean()
    if not comparable_times(table):
        m[["Inhibition of yield Iy (%)", "Inhibition of AUC (%)"]] = np.nan
    elif "Schedule" in table and table["Schedule"].nunique() > 1:
        m["Inhibition of AUC (%)"] = np.nan
    return m.reset_index()


def validity(table, standard_species=True, hours_per_unit=24.0):
    """OECD 201 validity criteria on the control cultures. Returns a list of (criterion, value, limit, met)."""
    ctrl = _controls(table)
    out = []
    dur_h = float(ctrl["Duration"].median()) * hours_per_unit
    fold = float(ctrl["Fold increase"].mean())
    # Do not lower the standard biomass threshold for a shortened/missing time course.
    out.append(("Biomass increase in the controls", f"{fold:.1f}-fold in {dur_h:g} h",
                "≥ 16-fold", fold>=16))
    durations=ctrl["Duration"].to_numpy(float)*hours_per_unit
    if not np.all(np.isclose(durations,72.,rtol=0,atol=.01)):
        out.append(("Exposure-duration protocol review",f"{durations.min():g}–{durations.max():g} h",
                    "72 h standard; review any protocol variation",False))
    if any(row["Concentration"] == 0 for row in table.attrs.get("excluded", [])):
        out.append(("Control replicates", "Excluded control", "Review missing or invalid readings", False))
    complete = ctrl["CV section rates (%)"].notna().all()
    if "Schedule" in ctrl:
        complete = complete and ctrl["Schedule"].nunique() == 1 and ctrl["Readings"].min() >= 4
    cv_sec = float(ctrl["CV section rates (%)"].mean()) if complete else np.nan
    out.append(("Mean CV of section-by-section growth rates (controls)", f"{cv_sec:.1f} %" if complete else "Incomplete sections", "≤ 35 %",
                bool(np.isfinite(cv_sec) and cv_sec <= 35)))
    mu = ctrl["Growth rate µ"]
    cv_mu = float(100 * mu.std(ddof=1) / mu.mean()) if len(mu) > 1 else np.nan
    lim = STANDARD_SPECIES_CV if standard_species else OTHER_SPECIES_CV
    out.append(("CV of the average growth rate in replicate controls", f"{cv_mu:.1f} %", f"≤ {lim:g} %",
                bool(np.isfinite(cv_mu) and cv_mu <= lim)))
    return out


# ---------------------------------------------------------------- examples (simulated)

def example_calibration(seed=4):
    """Microcystis aeruginosa: counted cells (Bürker chamber) vs OD750 and chlorophyll fluorescence (simulated)."""
    r = np.random.default_rng(seed)
    cells = np.repeat([0.5, 1, 2, 4, 8, 16, 32, 64], 2) * 1e5
    od = 0.002 + 1.1e-8 * cells * (1 - cells / 2.5e7) + r.normal(0, 0.0015, cells.size)
    fl = 15 + 4.2e-4 * cells * (1 + r.normal(0, 0.015, cells.size)) + r.normal(0, 1.5, cells.size)
    return pd.DataFrame({"Cells_per_mL": cells, "OD750": od.round(4), "Fluorescence_RFU": fl.round(1)})


def example_growth(seed=8):
    """72 h growth inhibition test with a cyanobacterium (Synechococcus leopoliensis), simulated as in vivo
    chlorophyll fluorescence readings (RFU) on days 0-3; inoculum 5×10⁴ cells/mL."""
    r = np.random.default_rng(seed)
    rows = []
    for c in [0, 0.1, 0.32, 1.0, 3.2, 10]:
        effect = 1 / (1 + np.exp(-2.0 * (np.log(c) - np.log(1.2)))) if c > 0 else 0.0
        mu = 1.05 * (1 - effect)
        for rep in range(1, (7 if c == 0 else 4)):
            m = mu * (1 + r.normal(0, 0.025))
            for day in (0, 1, 2, 3):
                cells = 5e4 * np.exp(m * day) * (1 + r.normal(0, 0.03 if day else 0.01))
                fl = 15 + 4.2e-4 * cells * (1 + r.normal(0, 0.015)) + r.normal(0, 1.5)
                rows.append({"Concentration_mg_L": c, "Replicate": rep, "Time_d": day, "Fluorescence_RFU": round(fl, 1)})
    return pd.DataFrame(rows)
