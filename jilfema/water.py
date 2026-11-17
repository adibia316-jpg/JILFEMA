"""Water and wastewater quality: parameter recognition, values below LOQ, unit conversion,
consistency checks, ion balance, trend statistics, compliance, removal efficiency and loads.

References
- Mann (1945), Kendall (1975): Mann-Kendall trend test; Sen (1968): slope estimator, with the
  confidence interval of Gilbert (1987), Statistical Methods for Environmental Pollution Monitoring.
- Hirsch, Slack & Smith (1982), Water Resources Research 18:107: seasonal Kendall test.
- Pettitt (1979), Applied Statistics 28:126: change-point test.
- Standard Methods (APHA) 1030 E: cation–anion balance acceptance criteria.
- Council Directive 91/271/EEC (Urban Waste Water Treatment), Annex I tables 1 and 2.
"""

import re

import numpy as np
import pandas as pd
from scipy import stats

# ---------------------------------------------------------------- parameters

# key: (display name, aliases regex, default unit)
PARAMETERS = {
    "COD": ("COD", r"^(t?cod|chemical oxygen demand|csb|dco)", "mg O2/L"),
    "BOD5": ("BOD₅", r"^(bod|biochemical oxygen demand)", "mg O2/L"),
    "TOC": ("TOC", r"^(toc|doc|total organic carbon)", "mg C/L"),
    "TSS": ("TSS", r"^(tss|ss|suspended solids|total suspended)", "mg/L"),
    "NH4": ("Ammonium", r"^(nh4|nh₄|ammoni|nh3)", "mg/L"),
    "NO3": ("Nitrate", r"^(no3|no₃|nitrate)", "mg/L"),
    "NO2": ("Nitrite", r"^(no2|no₂|nitrite)", "mg/L"),
    "TKN": ("TKN", r"^(tkn|kjeldahl)", "mg N/L"),
    "TN": ("Total N", r"^(tn|total ?n(itrogen)?\b|ntot|n[-_ ]?tot)", "mg N/L"),
    "PO4": ("Phosphate", r"^(po4|po₄|ortho|phosphate|srp)", "mg/L"),
    "TP": ("Total P", r"^(tp|total ?p(hosphorus)?\b|ptot|p[-_ ]?tot)", "mg P/L"),
    "Cl": ("Chloride", r"^(cl|chloride)\b", "mg/L"),
    "SO4": ("Sulfate", r"^(so4|so₄|sulfate|sulphate)", "mg/L"),
    "F": ("Fluoride", r"^(f|fluoride)\b", "mg/L"),
    "Br": ("Bromide", r"^(br|bromide)\b", "mg/L"),
    "HCO3": ("Bicarbonate", r"^(hco3|bicarbonate|alkalinity)", "mg/L"),
    "Na": ("Sodium", r"^(na|sodium)\b", "mg/L"),
    "K": ("Potassium", r"^(k|potassium)\b", "mg/L"),
    "Ca": ("Calcium", r"^(ca|calcium)\b", "mg/L"),
    "Mg": ("Magnesium", r"^(mg|magnesium)\b(?!/)", "mg/L"),
    "pH": ("pH", r"^ph\b", ""),
    "EC": ("Conductivity", r"^(ec|conductivity|cond)", "µS/cm"),
    "Temp": ("Temperature", r"^(t|temp|temperature)\b", "°C"),
    "Flow": ("Flow", r"^(q|flow|discharge|debiet)", "m³/d"),
}

# ion → element conversion (mass of element / mass of ion)
M = {"N": 14.0067, "P": 30.973762, "H": 1.00794, "O": 15.9994}
AS_ELEMENT = {"NH4": M["N"] / (M["N"] + 4 * M["H"]), "NO3": M["N"] / (M["N"] + 3 * M["O"]),
              "NO2": M["N"] / (M["N"] + 2 * M["O"]), "PO4": M["P"] / (M["P"] + 4 * M["O"])}
ELEMENT_OF = {"NH4": "N", "NO3": "N", "NO2": "N", "PO4": "P"}

# (molar mass of the ion, |charge|) for the ion balance; NH4 and NO3/NO2 as the ions
IONS = {"Na": (22.98977, 1), "K": (39.0983, 1), "Ca": (40.078, 2), "Mg": (24.305, 2), "NH4": (18.0385, 1),
        "Cl": (35.453, 1), "SO4": (96.0626, 2), "NO3": (62.0049, 1), "NO2": (46.0055, 1), "F": (18.9984, 1),
        "Br": (79.904, 1), "HCO3": (61.0168, 1)}
CATIONS = ["Na", "K", "Ca", "Mg", "NH4"]
ANIONS = ["Cl", "SO4", "NO3", "NO2", "F", "Br", "HCO3"]


def normalise(name):
    return re.sub(r"\s+", " ", str(name).strip().lower().replace("_", " "))


def detect_parameter(column):
    """(key, basis) for a column name, e.g. 'NH4-N (mg/L)' → ('NH4', 'N'); basis is 'N'/'P' when the
    name says the value is expressed as nitrogen/phosphorus, otherwise ''. None if not recognised."""
    n = normalise(column)
    for key, (_, pattern, _) in PARAMETERS.items():
        if re.search(pattern, n):
            basis = ""
            if key in AS_ELEMENT and re.search(r"[-_ ]n\b|as n\b|-n|n/l|\(n\)", n.replace(key.lower(), "", 1)):
                basis = "N"
            if key in AS_ELEMENT and re.search(r"[-_ ]p\b|as p\b|-p|p/l|\(p\)", n.replace(key.lower(), "", 1)):
                basis = "P"
            return key, basis
    return None


def detect_dilution_column(df):
    for c in df.columns:
        if re.search(r"^(dil|dilution|verdunning|df\b|d\.f\.)", normalise(c)):
            return c
    return None


def apply_dilution(values, factor):
    """Concentration in the original sample = measured value × dilution factor (blank/invalid factor → 1).
    Applies equally to '<LOQ' entries, whose stored value is the LOQ of the diluted measurement."""
    f = pd.to_numeric(pd.Series(factor), errors="coerce").to_numpy(float) if np.ndim(factor) else float(factor)
    f = np.where(np.isfinite(f) & (np.asarray(f) > 0), f, 1.0)
    return np.asarray(values, float) * f


ANION_KEYS = ["Cl", "NO2", "Br", "NO3", "PO4", "SO4", "F"]


def detect_columns(df):
    """{column: (key, basis)} for recognised parameter columns, skipping date/site-like columns."""
    out = {}
    for c in df.columns:
        if pd.api.types.is_datetime64_any_dtype(df[c]):
            continue
        hit = detect_parameter(c)
        if hit and hit[0] not in [v[0] for v in out.values()]:
            out[c] = hit
    return out


DATE_FORMATS = [  # tried in order; on a tie the earlier wins, so day-first beats month-first
    ("%Y-%m-%d", "year-month-day"), ("%Y-%m-%d %H:%M", "year-month-day"), ("%Y-%m-%d %H:%M:%S", "year-month-day"),
    ("%Y-%m-%dT%H:%M:%S", "year-month-day"), ("%Y/%m/%d", "year/month/day"),
    ("%d/%m/%Y", "day/month/year"), ("%d/%m/%Y %H:%M", "day/month/year"), ("%d/%m/%Y %H:%M:%S", "day/month/year"),
    ("%d-%m-%Y", "day-month-year"), ("%d-%m-%Y %H:%M", "day-month-year"), ("%d.%m.%Y", "day.month.year"),
    ("%d.%m.%Y %H:%M", "day.month.year"), ("%d/%m/%y", "day/month/year"),
    ("%m/%d/%Y", "month/day/year"), ("%m/%d/%Y %H:%M", "month/day/year"), ("%m-%d-%Y", "month-day-year"),
]


def parse_dates(series, return_format=False):
    """Parse a whole date column with ONE format (never cell by cell, which would mix up 03/01 and 28/02).
    The format that reads the most rows wins; ambiguous columns are read day-first (European)."""
    if pd.api.types.is_datetime64_any_dtype(series):
        return (series, "date") if return_format else series
    s = series.astype(str).str.strip()
    best, best_n, best_name = None, -1, ""
    for fmt, name in DATE_FORMATS:
        parsed = pd.to_datetime(s, format=fmt, errors="coerce")
        n = int(parsed.notna().sum())
        if n > best_n:
            best, best_n, best_name = parsed, n, name
    if best_n < 0.5 * len(s):  # unusual layout: let pandas infer a single format, day-first
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            best = pd.to_datetime(s, errors="coerce", dayfirst=True)
        best_name = "inferred"
    return (best, best_name) if return_format else best


def detect_date_column(df):
    for c in df.columns:
        if pd.api.types.is_datetime64_any_dtype(df[c]):
            return c
    for c in df.columns:
        if re.search(r"date|time|datum|day|sampl", normalise(c)):
            parsed = parse_dates(df[c])
            if parsed.notna().mean() > 0.8:
                return c
    return None


# ---------------------------------------------------------------- values below the limit of quantification

def parse_censored(series):
    """Split '<0.5', 'n.d.', '>1000' style entries. Returns (value, left-censored flag, right-censored flag);
    for '<0.5' the value is the limit (0.5); 'n.d.'/'<LOQ' without a number give NaN, flagged."""
    s = series.astype(str).str.strip().str.replace(",", ".", regex=False)
    left = s.str.match(r"^(<|≤|&lt;)") | s.str.lower().isin(["nd", "n.d.", "n.d", "<loq", "<lod", "bdl", "<dl"])
    right = s.str.match(r"^(>|≥|&gt;)")
    num = pd.to_numeric(s.str.replace(r"^[<>≤≥]|&lt;|&gt;", "", regex=True).str.strip(), errors="coerce")
    num[s.str.lower().isin(["", "nan", "none", "-", "na", "n/a"])] = np.nan
    return num.astype(float), left.fillna(False).to_numpy(), right.fillna(False).to_numpy()


SUBSTITUTIONS = ["LOQ/2", "LOQ", "0", "Exclude"]


def substitute(values, censored, method="LOQ/2"):
    """Replace left-censored values (whose stored value is the LOQ) by LOQ/2, LOQ, 0 or NaN."""
    v = np.asarray(values, float).copy()
    c = np.asarray(censored, bool)
    if method == "LOQ/2":
        v[c] = v[c] / 2
    elif method == "0":
        v[c] = 0.0
    elif method == "Exclude":
        v[c] = np.nan
    return v


def to_element(values, key, basis):
    """Express NH4/NO3/NO2/PO4 as N or P (mg N/L, mg P/L). Values already on that basis are unchanged."""
    if key not in AS_ELEMENT or basis:
        return np.asarray(values, float)
    return np.asarray(values, float) * AS_ELEMENT[key]


def to_ion(values, key, basis):
    if key not in AS_ELEMENT or not basis:
        return np.asarray(values, float)
    return np.asarray(values, float) / AS_ELEMENT[key]


# ---------------------------------------------------------------- consistency checks

def consistency_checks(d, tol=0.10):
    """Rows breaking common-sense relations, with N and P species on an element basis.
    `d` maps parameter keys to arrays (as N / as P where relevant). `tol` allows analytical error."""
    n = len(next(iter(d.values()))) if d else 0
    rules = []

    def add(name, bad):
        rules.append((name, np.asarray(bad, bool)))

    g = d.get
    if g("COD") is not None and g("BOD5") is not None:
        add("BOD₅ > COD", g("BOD5") > g("COD") * (1 + tol))
    if g("TOC") is not None and g("COD") is not None:
        add("COD/TOC outside 1–4.5", (g("COD") / g("TOC") < 1) | (g("COD") / g("TOC") > 4.5))
    inorg = [g(k) for k in ("NH4", "NO3", "NO2") if g(k) is not None]
    if g("TN") is not None and inorg:
        add("NH₄-N + NO₃-N + NO₂-N > TN", np.nansum(inorg, axis=0) > g("TN") * (1 + tol))
    if g("TKN") is not None and g("NH4") is not None:
        add("NH₄-N > TKN", g("NH4") > g("TKN") * (1 + tol))
    if g("TN") is not None and g("TKN") is not None:
        add("TKN > TN", g("TKN") > g("TN") * (1 + tol))
    if g("TP") is not None and g("PO4") is not None:
        add("PO₄-P > TP", g("PO4") > g("TP") * (1 + tol))
    if g("pH") is not None:
        add("pH outside 0–14", (g("pH") < 0) | (g("pH") > 14))
    for k, arr in d.items():
        if k not in ("Temp",):
            add(f"negative {k}", np.asarray(arr, float) < 0)
    return {name: bad & ~np.isnan(bad.astype(float)) for name, bad in rules if n}


def ion_balance(d_mg):
    """Cation/anion sums (meq/L) and balance error (%) per row; NH4/NO3/NO2 must be given as the ion.
    Acceptance after APHA 1030 E: anion sum 0–3 meq/L → ±0.2 meq/L, 3–10 → ±2 %, 10–800 → ±5 %."""
    cat = sum(np.nan_to_num(np.asarray(d_mg[k], float)) * IONS[k][1] / IONS[k][0] for k in CATIONS if k in d_mg)
    an = sum(np.nan_to_num(np.asarray(d_mg[k], float)) * IONS[k][1] / IONS[k][0] for k in ANIONS if k in d_mg)
    cat, an = np.asarray(cat, float), np.asarray(an, float)
    err = 100 * (cat - an) / (cat + an)
    ok = np.where(an <= 3, np.abs(cat - an) <= 0.2, np.where(an <= 10, np.abs(err) <= 2, np.abs(err) <= 5))
    return pd.DataFrame({"Cations (meq/L)": cat, "Anions (meq/L)": an, "Balance error (%)": err,
                         "Acceptable (APHA 1030 E)": ok})


def flag_outliers(values, censored=None, window=11, k=5.0, log=True):
    """Outlier flags for a monitoring series: residuals from a rolling median, compared with the robust
    scatter of the whole series (MAD; mean absolute deviation if most residuals are zero, and at least
    ~5 % on the log scale). Concentrations are judged on a log scale, as they are roughly log-normal."""
    x = np.asarray(values, float).copy()
    cens = np.zeros(len(x), bool) if censored is None else np.asarray(censored, bool)
    if log:
        x = np.log10(np.where(x > 0, x, np.nan))
    s = pd.Series(np.where(cens, np.nan, x))
    res = (s - s.rolling(window, center=True, min_periods=3).median()).to_numpy()
    r = res[np.isfinite(res)]
    if len(r) < 8:
        return np.zeros(len(x), bool)
    scale = 1.4826 * np.median(np.abs(r - np.median(r)))
    if scale == 0:
        scale = 1.2533 * np.mean(np.abs(r - np.median(r)))
    scale = max(scale, 0.02 if log else 1e-12)
    return np.nan_to_num(np.abs(res) > k * scale, nan=0).astype(bool) & ~cens


# ---------------------------------------------------------------- trends

def _decimal_years(dates):
    d = pd.to_datetime(pd.Series(dates), errors="coerce")
    return (d.dt.year + (d.dt.dayofyear - 1) / np.where(d.dt.is_leap_year, 366, 365)).to_numpy(float)


def _mk_s_var(x):
    """Mann-Kendall S and its variance with the tie correction."""
    x = np.asarray(x, float)
    n = len(x)
    diff = np.sign(x[None, :] - x[:, None])
    s = np.triu(diff, 1).sum()
    _, counts = np.unique(x, return_counts=True)
    var = (n * (n - 1) * (2 * n + 5) - np.sum(counts * (counts - 1) * (2 * counts + 5))) / 18
    return s, var


def _z(s, var):
    if var <= 0:
        return 0.0
    return (s - np.sign(s)) / np.sqrt(var)


def sen_slope(t, x, alpha=0.05):
    """Sen's slope (units per unit of t) with Gilbert's (1987) confidence interval."""
    t, x = np.asarray(t, float), np.asarray(x, float)
    i, j = np.triu_indices(len(x), 1)
    dt = t[j] - t[i]
    keep = dt != 0
    slopes = np.sort((x[j] - x[i])[keep] / dt[keep])
    if not len(slopes):
        return np.nan, np.nan, np.nan, np.nan
    slope = float(np.median(slopes))
    _, var = _mk_s_var(x)
    c = stats.norm.ppf(1 - alpha / 2) * np.sqrt(var)
    lo_k, hi_k = int(np.floor((len(slopes) - c) / 2)), int(np.ceil((len(slopes) + c) / 2))
    lo = slopes[max(lo_k - 1, 0)] if 0 < lo_k <= len(slopes) else np.nan
    hi = slopes[min(hi_k, len(slopes)) - 1] if 0 < hi_k else np.nan
    intercept = float(np.median(x - slope * t))
    return slope, lo, hi, intercept


def mann_kendall(dates, values, alpha=0.05, correction="Original"):
    # Hamed & Rao (1998), rank autocorrelation after Sen detrending.
    """Mann-Kendall test with Sen's slope per year. Returns a dict."""
    t = _decimal_years(dates)
    x = np.asarray(values, float)
    ok = np.isfinite(x) & np.isfinite(t)
    t, x = t[ok], x[ok]
    order = np.argsort(t, kind="stable")
    t, x = t[order], x[order]
    if len(np.unique(t)) != len(t):
        raise ValueError("Combine measurements at the same timestamp explicitly before testing a trend.")
    n = len(x)
    if n < 4:
        return {"n": n, "trend": "too few data"}
    s, var = _mk_s_var(x)
    if correction not in ("Original", "Hamed–Rao"):
        raise ValueError("Choose Original or Hamed–Rao trend inference.")
    lag1 = float(np.corrcoef(x[:-1], x[1:])[0, 1]) if np.ptp(x[:-1]) > 0 and np.ptp(x[1:]) > 0 else np.nan
    factor = 1.
    if correction == "Hamed–Rao":
        trend_slope = stats.theilslopes(x, np.arange(1, n+1)).slope
        ranks = stats.rankdata(x - np.arange(1, n+1)*trend_slope)
        centred = ranks-ranks.mean(); denominator = np.dot(centred, centred)
        threshold = stats.norm.ppf(1-alpha/2)/np.sqrt(n)
        total = 0.
        if denominator > 0:
            for lag in range(1, n):
                acf = np.dot(centred[:-lag], centred[lag:])/denominator
                if abs(acf) > threshold:
                    total += (n-lag)*(n-lag-1)*(n-lag-2)*acf
        factor = 1 + 2*total/(n*(n-1)*(n-2))
        var *= factor
    z = _z(s, var) if var > 0 else 0. if np.ptp(x) == 0 else np.nan
    p = 2 * stats.norm.sf(abs(z))
    slope, lo, hi, icpt = sen_slope(t, x, alpha)
    tau = s / (0.5 * n * (n - 1))
    trend = "not estimable" if not np.isfinite(p) else "increasing" if p < alpha and z > 0 else "decreasing" if p < alpha and z < 0 else "no trend"
    return {"n": n, "Method": correction, "Lag-1 correlation": lag1, "Variance factor": factor,
            "Slope CI method": "Unadjusted Sen/Gilbert", "S": s, "Z": z, "p": p, "tau": tau, "trend": trend, "slope_per_year": slope,
            "slope_ci": (lo, hi), "intercept": icpt, "median": float(np.median(x))}


def seasonal_kendall(dates, values, season="month", alpha=0.05):
    """Seasonal Kendall test (Hirsch et al. 1982) and the seasonal Sen slope per year."""
    d = pd.to_datetime(pd.Series(list(dates)), errors="coerce")  # positional index, aligned with the values
    x = pd.Series(np.asarray(values, float))
    ok = pd.Series(np.isfinite(x.to_numpy())) & d.notna()
    d, x = d[ok], x[ok]
    order = np.argsort(d.to_numpy(), kind="stable")
    d, x = d.iloc[order], x.iloc[order]
    seas = d.dt.month if season == "month" else d.dt.quarter
    s_tot, var_tot, slopes, n = 0.0, 0.0, [], 0
    for _, idx in seas.groupby(seas).groups.items():
        xs = x.loc[idx].to_numpy()
        ts = _decimal_years(d.loc[idx])
        if len(xs) < 2:
            continue
        s, var = _mk_s_var(xs)
        s_tot += s
        var_tot += var
        n += len(xs)
        i, j = np.triu_indices(len(xs), 1)
        dt = ts[j] - ts[i]
        keep = dt != 0
        slopes.extend(((xs[j] - xs[i])[keep] / dt[keep]).tolist())
    if n < 4 or var_tot == 0:
        return {"n": n, "trend": "too few data"}
    z = _z(s_tot, var_tot)
    p = 2 * stats.norm.sf(abs(z))
    trend = "increasing" if p < alpha and z > 0 else "decreasing" if p < alpha and z < 0 else "no trend"
    return {"n": n, "S": s_tot, "Z": z, "p": p, "trend": trend,
            "slope_per_year": float(np.median(slopes)) if slopes else np.nan}


def pettitt(values):
    """Pettitt change-point test: (index of the change, K statistic, approximate p-value)."""
    x = np.asarray(values, float)
    x = x[~np.isnan(x)]
    n = len(x)
    if n < 6:
        return None, np.nan, np.nan
    sgn = np.sign(x[None, :] - x[:, None])
    u = np.array([sgn[:k + 1, k + 1:].sum() for k in range(n - 1)])
    k = int(np.argmax(np.abs(u)))
    K = abs(u[k])
    p = min(1.0, 2 * np.exp(-6 * K ** 2 / (n ** 3 + n ** 2)))
    return k + 1, K, p   # first index of the second segment


# ---------------------------------------------------------------- compliance, removal, loads

# Council Directive 91/271/EEC, Annex I: Table 1 (all plants) and Table 2 (sensitive areas).
# Values: (maximum concentration mg/L, minimum % reduction). Either may be met.
LIMIT_SETS = {
    "EU UWWTD 91/271/EEC — secondary treatment": {"BOD5": (25, 70), "COD": (125, 75), "TSS": (35, 90)},
    "EU UWWTD 91/271/EEC — sensitive area, 10 000–100 000 p.e.": {"BOD5": (25, 70), "COD": (125, 75), "TSS": (35, 90),
                                                                  "TP": (2, 80), "TN": (15, 70)},
    "EU UWWTD 91/271/EEC — sensitive area, > 100 000 p.e.": {"BOD5": (25, 70), "COD": (125, 75), "TSS": (35, 90),
                                                             "TP": (1, 80), "TN": (10, 70)},
    "Custom (enter your permit limits)": {},
}


def pair_streams(df, date_col, site_col, inflow, outflow, tolerance_days=0):
    """Influent and effluent rows matched by sampling date (± tolerance). Returns a DataFrame with
    the date and, per parameter column, '<col> in' and '<col> out'."""
    a = df[df[site_col] == inflow].copy()
    b = df[df[site_col] == outflow].copy()
    a["_d"] = pd.to_datetime(a[date_col]).dt.normalize()
    b["_d"] = pd.to_datetime(b[date_col]).dt.normalize()
    a, b = a.sort_values("_d"), b.sort_values("_d")
    m = pd.merge_asof(a, b, on="_d", suffixes=(" in", " out"), direction="nearest",
                      tolerance=pd.Timedelta(days=tolerance_days))
    return m.rename(columns={"_d": "Date"})


def removal(cin, cout):
    cin, cout = np.asarray(cin, float), np.asarray(cout, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(cin > 0, 100 * (cin - cout) / cin, np.nan)


def load_kg_per_day(conc_mg_l, flow_m3_d):
    """mg/L × m³/d = g/d; /1000 → kg/d."""
    return np.asarray(conc_mg_l, float) * np.asarray(flow_m3_d, float) / 1000


# ---------------------------------------------------------------- example data

def example_wwtp(seed=7):
    """Two years of weekly 24-h composite samples at a nutrient-removal plant: influent and effluent.
    Effluent ammonium rises in winter (slower nitrification at low temperature), effluent TP falls after
    chemical P removal is optimised mid-way, and some effluent values are below the LOQ."""
    rng = np.random.default_rng(seed)
    dates = pd.date_range("2024-01-03", periods=104, freq="7D")
    doy = dates.dayofyear.to_numpy()
    temp = 15 + 6 * np.sin(2 * np.pi * (doy - 120) / 365) + rng.normal(0, 0.7, len(dates))
    flow = 21000 * (1 + 0.15 * np.sin(2 * np.pi * (doy - 20) / 365)) * rng.lognormal(0, 0.12, len(dates))
    rows = []
    for i, d in enumerate(dates):
        dil = 21000 / flow[i]
        inf = {"COD": 520 * dil * rng.lognormal(0, 0.15), "TSS": 260 * dil * rng.lognormal(0, 0.2),
               "TN": 52 * dil * rng.lognormal(0, 0.1), "TP": 7.5 * dil * rng.lognormal(0, 0.12)}
        inf["BOD5"] = inf["COD"] * rng.uniform(0.42, 0.52)
        inf["NH4-N"] = inf["TN"] * rng.uniform(0.62, 0.72)
        inf["NO3-N"] = rng.uniform(0.2, 1.2)
        inf["PO4-P"] = inf["TP"] * rng.uniform(0.5, 0.65)
        cold = max(0, 12 - temp[i])
        tp_eff = (1.1 if i < 52 else 0.55) * rng.lognormal(0, 0.25)
        eff = {"COD": 38 * rng.lognormal(0, 0.15), "TSS": 8 * rng.lognormal(0, 0.35),
               "NH4-N": (0.6 + 0.9 * cold) * rng.lognormal(0, 0.25), "NO3-N": 6.5 * rng.lognormal(0, 0.15),
               "TP": tp_eff}
        eff["BOD5"] = eff["COD"] * rng.uniform(0.08, 0.15)
        eff["NO2-N"] = (0.05 + 0.04 * cold) * rng.lognormal(0, 0.3)
        eff["TN"] = (eff["NH4-N"] + eff["NO3-N"] + eff["NO2-N"]) * rng.uniform(1.12, 1.25)
        eff["PO4-P"] = tp_eff * rng.uniform(0.55, 0.75)
        for site, vals in (("Influent", inf), ("Effluent", eff)):
            row = {"Date": d.date().isoformat(), "Site": site, "Flow (m3/d)": round(flow[i]),
                   "Temperature (°C)": round(temp[i], 1)}
            for k, v in vals.items():
                row[f"{k} (mg/L)"] = round(float(v), 2)
            if site == "Effluent":
                row["Cl (mg/L)"] = round(95 * rng.lognormal(0, 0.1), 1)
                row["SO4 (mg/L)"] = round(62 * rng.lognormal(0, 0.1), 1)
                row["F (mg/L)"] = round(0.18 * rng.lognormal(0, 0.2), 2)
            rows.append(row)
    df = pd.DataFrame(rows)
    eff = df["Site"] == "Effluent"
    # below LOQ reports (BOD 3 mg/L, NO2-N 0.05 mg/L, PO4-P 0.1 mg/L)
    for col, loq in (("BOD5 (mg/L)", 3.0), ("NO2-N (mg/L)", 0.05), ("PO4-P (mg/L)", 0.1)):
        low = eff & (df[col] < loq)
        df[col] = df[col].astype(object)
        df.loc[low, col] = f"<{loq:g}"
    # two lab errors to be caught: a transcription error and an impossible PO4 > TP
    df.loc[df.index[eff][30], "COD (mg/L)"] = 380.0
    k = df.index[eff][70]
    df.loc[k, "PO4-P (mg/L)"] = round(float(df.loc[k, "TP (mg/L)"]) * 1.6, 2)
    return df
