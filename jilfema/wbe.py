"""Wastewater-based epidemiology (WBE) and metabolite / parent ratios in influent — after Meyer, Stravs & Hollender
(2024, Environ. Sci. Technol. 58, 9828: "How Wastewater Reflects Human Metabolism").

- Daily load (g/day) = concentration (ng/L) × flow (m³/day) × 10⁻⁶.
- Population-normalised load (mg/day/1000 inhabitants) = load × 10⁶ / population.
- Back-calculated consumption of the parent drug from a measured compound (the parent itself or a metabolite):
  consumption (g/day) = load / excretion fraction × MW(parent) / MW(measured compound); per year × 365 / 1000 kg.
  (The paper's torasemide example: parent and its carboxylic-acid metabolite gave 1215 ± 330 and 1135 ± 115 kg/yr,
  against 925 kg/yr sold.)
- Metabolite / parent concentration ratio: Σ metabolites / parent (molar or mass), as log10, compared with the ratio
  expected from the excretion fractions: Σ fe(metabolite) · MW(metabolite) / (fe(parent) · MW(parent)) for mass
  concentrations. Measured ratios below the expectation point to metabolite losses (sewer transformation, method
  limits); above, to parent transformation or other sources.
Assumptions (stability in the sewer, excretion fractions, flows) dominate the uncertainty: report them.
"""

import numpy as np
import pandas as pd

COLUMNS = ["Site", "Compound", "Parent", "Concentration (ng/L)", "Flow (m³/day)", "Population",
           "Excretion fraction", "MW compound", "MW parent"]


def loads(df):
    """Adds Load (g/day), Normalised load (mg/day/1000 inh), Consumption (g/day), Consumption (kg/yr),
    Consumption (mg/day/1000 inh) to a table with the COLUMNS (Parent empty = the compound is the parent)."""
    d = df.copy()
    c = pd.to_numeric(d["Concentration (ng/L)"], errors="coerce")
    q = pd.to_numeric(d["Flow (m³/day)"], errors="coerce")
    pop = pd.to_numeric(d["Population"], errors="coerce")
    fe = pd.to_numeric(d["Excretion fraction"], errors="coerce")
    mwc = pd.to_numeric(d["MW compound"], errors="coerce")
    mwp = pd.to_numeric(d["MW parent"], errors="coerce").fillna(mwc)
    d["Load (g/day)"] = c * q * 1e-6
    d["Normalised load (mg/day/1000 inh)"] = d["Load (g/day)"] * 1e6 / pop
    ratio = (mwp / mwc).where(mwc > 0, 1.0)
    d["Consumption (g/day)"] = (d["Load (g/day)"] / fe.where(fe > 0)) * ratio
    d["Consumption (kg/yr)"] = d["Consumption (g/day)"] * 365 / 1000
    d["Consumption (mg/day/1000 inh)"] = d["Consumption (g/day)"] * 1e6 / pop
    return d


def ratios(df, molar=False):
    """Measured Σ metabolites / parent per site and parent: log10 ratio (mass, or molar), and the ratio expected from
    the excretion fractions. Rows: Site, Parent, n metabolites, measured ratio, log10 measured, expected ratio,
    log10 expected, difference (log units)."""
    d = df.copy()
    d["Parent"] = d["Parent"].fillna("").astype(str).str.strip()
    is_parent = d["Parent"] == ""
    d["_parent"] = np.where(is_parent, d["Compound"].astype(str), d["Parent"])
    c = pd.to_numeric(d["Concentration (ng/L)"], errors="coerce")
    mw = pd.to_numeric(d["MW compound"], errors="coerce")
    d["_amount"] = c / mw if molar else c
    fe = pd.to_numeric(d["Excretion fraction"], errors="coerce")
    d["_exp"] = fe * (1 if molar else mw)
    rows = []
    for (site, par), g in d.groupby(["Site", "_parent"], sort=False):
        pr = g[g["Parent"] == ""]
        mt = g[g["Parent"] != ""]
        if pr.empty or mt.empty:
            continue
        p_amt = pr["_amount"].sum()
        m_amt = mt["_amount"].sum()
        meas = m_amt / p_amt if p_amt > 0 else np.nan
        exp = mt["_exp"].sum() / pr["_exp"].sum() if pr["_exp"].sum() > 0 else np.nan
        rows.append({"Site": site, "Parent": par, "n metabolites": len(mt), "Measured ratio": meas,
                     "log10 measured": np.log10(meas) if meas > 0 else np.nan, "Expected ratio": exp,
                     "log10 expected": np.log10(exp) if exp and exp > 0 else np.nan})
    out = pd.DataFrame(rows)
    if len(out):
        out["Difference (log units)"] = out["log10 measured"] - out["log10 expected"]
    return out


def example():
    """Synthetic influent data (two sites; a parent with one metabolite, a parent with two)."""
    rows = []
    for site, q, pop in (("WWTP A", 25000.0, 83000), ("WWTP B", 160000.0, 670000)):
        rows += [
            [site, "Torasemide", "", 250.0 if site == "WWTP A" else 230.0, q, pop, 0.25, 348.42, 348.42],
            [site, "Torasemide carboxylic acid", "Torasemide", 600.0 if site == "WWTP A" else 520.0, q, pop, 0.60,
             378.40, 348.42],
            [site, "Irbesartan", "", 900.0, q, pop, 0.20, 428.53, 428.53],
            [site, "Irbesartan M5", "Irbesartan", 300.0, q, pop, 0.10, 444.53, 428.53],
            [site, "Irbesartan M3", "Irbesartan", 250.0, q, pop, 0.10, 458.51, 428.53],
        ]
    return pd.DataFrame(rows, columns=COLUMNS)
