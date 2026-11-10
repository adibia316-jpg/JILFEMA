"""Retention-time prediction for candidate structures (QSRR) and projection of retention times between systems.

QSRR (quantitative structure–retention relationship): molecular descriptors of your own standards (RDKit: logP,
TPSA, molar refractivity, H-bond donors/acceptors, rotatable bonds, aromatic rings, fraction sp3, heteroatom
counts …) are related to their measured retention times on your column and gradient. Models:
- "logP only (linear)": RT = a + b·logP — robust with few standards (≥ 5) on reversed phase;
- "Ridge regression on descriptors": standardised descriptors, the penalty chosen by cross-validation (≥ 10);
- "Random forest on descriptors": non-linear (≥ 20 standards; not saved to file);
- "log D at the eluent pH (linear)": RT = a + b·log D(pH), log D from log Kow and the estimated pKa (as Meyer,
  Stravs & Hollender 2024: pH 2.7 for ESI+ with formic acid, 4.8 for ESI− with ammonium formate) — accounts for
  ionisation, which logP alone does not; suspects outside the 95 % window are implausible.
The error is estimated by cross-validation (leave-one-out below 30 standards, otherwise 10-fold); the 95 %
prediction window is ±1.96·RMSE(CV). Candidates whose descriptors lie outside the range of the training standards
are flagged (outside the applicability domain), as their predictions are less reliable.

Projection (Malm & Kruve 2025; Stanstrup et al. 2015, PredRet): when another system (a public database, a second
lab, an old method) and yours share compounds, a smooth monotone curve (LOWESS) maps that system's retention times
onto yours, so its whole list of retention times becomes usable on your column.

Without RDKit, descriptors come from the formula only (element counts, double-bond equivalents, mass) — weaker.
"""

import json

import numpy as np
import pandas as pd

MODELS = ["logP only (linear)", "Ridge regression on descriptors", "Random forest on descriptors",
          "log D at the eluent pH (linear)"]
MIN_N = {MODELS[0]: 5, MODELS[1]: 10, MODELS[2]: 20, MODELS[3]: 5}
ELUENT_PH = {"ESI+ (0.1 % formic acid, pH 2.7)": 2.7, "ESI− (5 mM ammonium formate, pH 4.8)": 4.8}
RDKIT_DESC = ["MolLogP", "TPSA", "MolMR", "MolWt", "NumHDonors", "NumHAcceptors", "NumRotatableBonds",
              "NumAromaticRings", "FractionCSP3", "HeavyAtomCount", "RingCount", "NHOHCount", "NOCount"]
ELEMENTS = ["C", "H", "N", "O", "S", "P", "F", "Cl", "Br", "I"]


def rdkit_ok():
    try:
        import rdkit  # noqa: F401
        return True
    except ImportError:
        return False


def descriptors(smiles=None, formula=None):
    """Descriptor dict for one compound (SMILES preferred; formula as a fallback). Raises ValueError."""
    if isinstance(smiles, str) and smiles.strip() and rdkit_ok():
        from rdkit import Chem, RDLogger
        from rdkit.Chem import Descriptors
        RDLogger.DisableLog("rdApp.*")
        m = Chem.MolFromSmiles(smiles.strip())
        if m is None:
            raise ValueError(f"Cannot read SMILES: {smiles}")
        out = {d: float(getattr(Descriptors, d)(m)) for d in RDKIT_DESC}
        out["Charge"] = float(sum(a.GetFormalCharge() for a in m.GetAtoms()))
        out["Halogens"] = float(sum(a.GetSymbol() in ("F", "Cl", "Br", "I") for a in m.GetAtoms()))
        return out
    if isinstance(formula, str) and formula.strip():
        from jilfema.ms import chem
        comp = chem.parse_formula(formula)
        out = {f"n{e}": float(comp.get(e, 0)) for e in ELEMENTS}
        c, h, n = comp.get("C", 0), comp.get("H", 0) + sum(comp.get(x, 0) for x in ("F", "Cl", "Br", "I")), \
            comp.get("N", 0) + comp.get("P", 0)
        out["DBE"] = c - h / 2 + n / 2 + 1
        out["Mass"] = chem.monoisotopic_mass(comp)
        out["O/C"] = comp.get("O", 0) / c if c else 0.0
        return out
    raise ValueError("Needs a SMILES (or at least a formula).")


def descriptor_table(df, smiles_col="SMILES", formula_col="Formula", ph=None):
    """Descriptors for every row (plus LogD at pH `ph`); rows that cannot be read get NaN (and are reported in
    'Problem')."""
    rows, problems = [], []
    for _, r in df.iterrows():
        try:
            row = descriptors(r.get(smiles_col), r.get(formula_col))
            if ph is not None:
                from jilfema.ms.props import log_d
                row["LogD"] = log_d(r.get(smiles_col), ph)
            rows.append(row)
            problems.append("")
        except Exception as e:  # noqa: BLE001
            rows.append({})
            problems.append(str(e))
    X = pd.DataFrame(rows, index=df.index)
    X["Problem"] = problems
    return X


def _find(df, names):
    low = {str(c).lower().strip(): c for c in df.columns}
    for n in names:
        if n in low:
            return low[n]
    return None


def training_columns(df):
    """(name, smiles, formula, rt) column names guessed from a table."""
    return (_find(df, ["name", "compound", "compound name"]), _find(df, ["smiles", "canonical smiles",
                                                                         "isomeric smiles"]),
            _find(df, ["formula", "molecular formula"]),
            _find(df, ["rt", "rt (min)", "retention time", "retention time (min)", "retention_time", "tr"]))


def _cv_predict(make, X, y):
    from sklearn.model_selection import KFold, LeaveOneOut
    cv = LeaveOneOut() if len(y) < 30 else KFold(10, shuffle=True, random_state=0)
    pred = np.full(len(y), np.nan)
    for tr, te in cv.split(X):
        m = make()
        m.fit(X[tr], y[tr])
        pred[te] = m.predict(X[te])
    return pred


def fit(df, model=MODELS[1], smiles_col=None, formula_col=None, rt_col=None, name_col=None, ph=2.7):
    """Train a retention-time model on standards (table with SMILES or Formula and RT). Returns a dict with the
    fitted estimator, the cross-validated predictions and errors, and what is needed to predict and to save it."""
    from sklearn.ensemble import RandomForestRegressor
    from sklearn.linear_model import LinearRegression, RidgeCV
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    n0, s0, f0, r0 = training_columns(df)
    name_col, smiles_col, formula_col, rt_col = name_col or n0, smiles_col or s0, formula_col or f0, rt_col or r0
    if rt_col is None or (smiles_col is None and formula_col is None):
        raise ValueError("The table needs an RT column and a SMILES (or Formula) column.")
    d = df.copy()
    d["_rt"] = pd.to_numeric(d[rt_col], errors="coerce")
    X = descriptor_table(d, smiles_col or "_none", formula_col or "_none", ph if model == MODELS[3] else None)
    ok = d["_rt"].notna() & (X["Problem"] == "")
    X, d = X.loc[ok].drop(columns="Problem"), d.loc[ok]
    X = X.dropna(axis=1, how="any")
    if model == MODELS[0]:
        if "MolLogP" not in X:
            raise ValueError("'logP only' needs SMILES and RDKit.")
        X = X[["MolLogP"]]
    if model == MODELS[3]:
        if "LogD" not in X:
            raise ValueError("'log D' needs SMILES and RDKit.")
        X = X[["LogD"]]
    X = X.loc[:, X.std() > 0]
    y = d["_rt"].to_numpy(float)
    if len(y) < MIN_N[model]:
        raise ValueError(f"'{model}' needs at least {MIN_N[model]} standards with a structure and an RT "
                         f"({len(y)} usable).")
    if model in (MODELS[0], MODELS[3]):
        def make():
            return LinearRegression()
    elif model == MODELS[1]:
        def make():
            return make_pipeline(StandardScaler(), RidgeCV(alphas=np.logspace(-3, 3, 25)))
    else:
        def make():
            return RandomForestRegressor(n_estimators=300, min_samples_leaf=2, random_state=0)
    A = X.to_numpy(float)
    est = make().fit(A, y)
    cv = _cv_predict(make, A, y)
    resid = y - cv
    rmse = float(np.sqrt(np.mean(resid ** 2)))
    ss = np.sum((y - y.mean()) ** 2)
    out = {"model": model, "estimator": est, "columns": list(X.columns), "n": len(y),
           "x_min": X.min().to_dict(), "x_max": X.max().to_dict(), "rt_range": (float(y.min()), float(y.max())),
           "rmse_cv": rmse, "mae_cv": float(np.mean(np.abs(resid))), "r2_cv": float(1 - np.sum(resid ** 2) / ss),
           "window": 1.96 * rmse, "uses_smiles": "MolLogP" in X.columns or model != MODELS[0] and smiles_col
           is not None and rdkit_ok(),
           "training": pd.DataFrame({"Name": d[name_col].astype(str).values if name_col else d.index.astype(str),
                                     "RT": y, "RT predicted (CV)": cv, "Error (min)": cv - y})}
    if model == MODELS[0]:
        out["coef"] = {"Intercept": float(est.intercept_), "logP": float(est.coef_[0])}
    elif model == MODELS[3]:
        out["coef"] = {"Intercept": float(est.intercept_), "logD": float(est.coef_[0])}
        out["ph"] = float(ph)
    elif model == MODELS[1]:
        r = est[-1]
        out["coef"] = {"Intercept": float(r.intercept_), **{c: float(v) for c, v in zip(X.columns, r.coef_)}}
        out["alpha"] = float(r.alpha_)
    else:
        out["coef"] = dict(sorted(zip(X.columns, map(float, est.feature_importances_)), key=lambda kv: -kv[1]))
    return out


def predict(m, df=None, smiles=None, formula=None):
    """Predicted RT for the rows of df (SMILES / Formula columns) or one structure. Returns DataFrame with
    'RT predicted', 'RT low', 'RT high' and 'In domain' (descriptors within the training range ± 10 %)."""
    if df is None:
        df = pd.DataFrame({"SMILES": [smiles], "Formula": [formula]})
    _, sc, fc, _ = training_columns(df)
    X = descriptor_table(df, sc or "_none", fc or "_none", m.get("ph") if m["model"] == MODELS[3] else None)
    res = pd.DataFrame(index=df.index, columns=["RT predicted", "RT low", "RT high", "In domain"], dtype=object)
    good = (X["Problem"] == "") & X.reindex(columns=m["columns"]).notna().all(axis=1)
    if good.any():
        A = X.loc[good].reindex(columns=m["columns"]).to_numpy(float)
        p = _estimate(m, A)
        res.loc[good, "RT predicted"] = p
        res.loc[good, "RT low"] = p - m["window"]
        res.loc[good, "RT high"] = p + m["window"]
        lo = np.array([m["x_min"][c] for c in m["columns"]])
        hi = np.array([m["x_max"][c] for c in m["columns"]])
        pad = 0.1 * (hi - lo)
        res.loc[good, "In domain"] = list(((A >= lo - pad) & (A <= hi + pad)).all(axis=1))
    res["Problem"] = X["Problem"]
    for c in ("RT predicted", "RT low", "RT high"):
        res[c] = pd.to_numeric(res[c], errors="coerce")
    return res


def _estimate(m, A):
    if m.get("estimator") is not None:
        return m["estimator"].predict(A)
    coef = m["coef"]
    if m["model"] == MODELS[0]:
        return coef["Intercept"] + coef["logP"] * A[:, 0]
    if m["model"] == MODELS[3]:
        return coef["Intercept"] + coef["logD"] * A[:, 0]
    mu, sd = np.array(m["scaler_mean"]), np.array(m["scaler_scale"])
    b = np.array([coef[c] for c in m["columns"]])
    return coef["Intercept"] + ((A - mu) / sd) @ b


def to_json(m):
    """A saved model (logP and ridge only; random forests are kept in the session)."""
    if m["model"] == MODELS[2]:
        raise ValueError("Random-forest models are not saved to file; use ridge or logP to keep a model.")
    keep = {k: m[k] for k in ("model", "columns", "n", "x_min", "x_max", "rt_range", "rmse_cv", "mae_cv", "r2_cv",
                              "window", "coef")}
    if "ph" in m:
        keep["ph"] = m["ph"]
    if m["model"] == MODELS[1]:
        sc = m["estimator"][0]
        keep["scaler_mean"], keep["scaler_scale"] = sc.mean_.tolist(), sc.scale_.tolist()
    keep["name"] = m.get("name", "")
    return json.dumps(keep, indent=1)


def from_json(text):
    m = json.loads(text)
    if m.get("model") not in (MODELS[0], MODELS[1], MODELS[3]):
        raise ValueError("Not a JILFEMA retention-time model.")
    m["estimator"] = None
    m["rt_range"] = tuple(m["rt_range"])
    return m


# ------------------------------------------------------------------------------------------------ projection
def projection(other_rt, my_rt, frac=0.6):
    """Smooth monotone mapping from another system's retention times to yours, from compounds measured on both.
    Returns dict(x, y grid, rmse_cv, n) for project()."""
    from statsmodels.nonparametric.smoothers_lowess import lowess
    a, b = np.asarray(other_rt, float), np.asarray(my_rt, float)
    ok = np.isfinite(a) & np.isfinite(b)
    a, b = a[ok], b[ok]
    if len(a) < 5:
        raise ValueError(f"Projection needs at least 5 compounds measured on both systems ({len(a)} given).")

    def curve(xa, xb):
        f = lowess(xb, xa, frac=min(1.0, max(frac, 4 / len(xa))), it=2, return_sorted=True)
        gx, gy = f[:, 0], np.maximum.accumulate(f[:, 1])  # monotone
        gx, idx = np.unique(gx, return_index=True)
        return gx, gy[idx]
    gx, gy = curve(a, b)
    loo = []
    if len(a) >= 6:
        for k in range(len(a)):
            keep = np.arange(len(a)) != k
            cx, cy = curve(a[keep], b[keep])
            loo.append(_interp(a[k], cx, cy) - b[k])
    return {"x": gx.tolist(), "y": gy.tolist(), "n": int(len(a)),
            "rmse_cv": float(np.sqrt(np.mean(np.square(loo)))) if loo else np.nan}


def _interp(x, gx, gy):
    """Linear interpolation, with linear extrapolation from the end segments."""
    x = np.asarray(x, float)
    y = np.interp(x, gx, gy)
    if len(gx) >= 2:
        lo, hi = x < gx[0], x > gx[-1]
        s0 = (gy[1] - gy[0]) / (gx[1] - gx[0]) if gx[1] != gx[0] else 0
        s1 = (gy[-1] - gy[-2]) / (gx[-1] - gx[-2]) if gx[-1] != gx[-2] else 0
        y = np.where(lo, gy[0] + (x - gx[0]) * s0, y)
        y = np.where(hi, gy[-1] + (x - gx[-1]) * s1, y)
    return y


def project(p, other_rt):
    return _interp(other_rt, np.asarray(p["x"]), np.asarray(p["y"]))


def example_standards():
    """30 common water micropollutants with SMILES and a typical reversed-phase (C18, water/methanol + 0.1 % formic
    acid, 15 min gradient) retention time, simulated from logP for the demo (not measured values)."""
    data = [
        ("Metformin", "CN(C)C(=N)N=C(N)N"), ("Caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
        ("Paracetamol", "CC(=O)Nc1ccc(O)cc1"), ("Sulfamethoxazole", "Cc1cc(NS(=O)(=O)c2ccc(N)cc2)no1"),
        ("Trimethoprim", "COc1cc(Cc2cnc(N)nc2N)cc(OC)c1OC"), ("Carbamazepine", "NC(=O)N1c2ccccc2C=Cc2ccccc21"),
        ("Atrazine", "CCNc1nc(Cl)nc(NC(C)C)n1"), ("Simazine", "CCNc1nc(Cl)nc(NCC)n1"),
        ("Diuron", "CN(C)C(=O)Nc1ccc(Cl)c(Cl)c1"), ("Isoproturon", "CC(C)c1ccc(NC(=O)N(C)C)cc1"),
        ("Metolachlor", "CCc1cccc(C)c1N(C(C)COC)C(=O)CCl"), ("Diclofenac", "OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl"),
        ("Ibuprofen", "CC(C)Cc1ccc(C(C)C(=O)O)cc1"), ("Naproxen", "COc1ccc2cc(C(C)C(=O)O)ccc2c1"),
        ("Bezafibrate", "CC(C)(Oc1ccc(CCNC(=O)c2ccc(Cl)cc2)cc1)C(=O)O"), ("Metoprolol", "COCCc1ccc(OCC(O)CNC(C)C)cc1"),
        ("Propranolol", "CC(C)NCC(O)COc1cccc2ccccc12"), ("Venlafaxine", "COc1ccc(C(CN(C)C)C2(O)CCCCC2)cc1"),
        ("Tramadol", "COc1cccc(C2(O)CCCCC2CN(C)C)c1"), ("Benzotriazole", "c1ccc2[nH]nnc2c1"),
        ("Terbutryn", "CCNc1nc(NC(C)(C)C)nc(SC)n1"), ("Irbesartan", "CCCCC1=NC2(CCCC2)C(=O)N1Cc1ccc(-c2ccccc2-c2nn[nH]n2)cc1"),
        ("Clarithromycin", "CCC1OC(=O)C(C)C(OC2CC(C)(OC)C(O)C(C)O2)C(C)C(OC2OC(C)CC(N(C)C)C2O)C(C)(OC)CC(C)C(=O)C(C)C(O)C1(C)O"),
        ("Gemfibrozil", "Cc1ccc(C)c(OCCCC(C)(C)C(=O)O)c1"), ("Triclosan", "Oc1cc(Cl)ccc1Oc1ccc(Cl)cc1Cl"),
        ("Fluconazole", "OC(Cn1cncn1)(Cn1cncn1)c1ccc(F)cc1F"), ("Lidocaine", "CCN(CC)CC(=O)Nc1c(C)cccc1C"),
        ("Acesulfame", "CC1=CC(=O)NS(=O)(=O)O1"), ("Chlorotoluron", "Cc1ccc(NC(=O)N(C)C)cc1Cl"),
        ("Linuron", "CON(C)C(=O)Nc1ccc(Cl)c(Cl)c1"),
    ]
    rng = np.random.default_rng(4)
    rows = []
    for name, smi in data:
        try:
            lp = descriptors(smi)["MolLogP"] if rdkit_ok() else 2.0
        except ValueError:
            lp = 2.0
        rt = float(np.clip(2.0 + 1.55 * lp + rng.normal(0, 0.35), 0.8, 14.5))
        rows.append({"Name": name, "SMILES": smi, "RT": round(rt, 2)})
    return pd.DataFrame(rows)
