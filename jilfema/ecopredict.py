"""Screening-level predictions of environmental fate and aquatic toxicity from the structure (in the spirit of the US
EPA EPI Suite / ECOSAR, with published open equations). Every value is an estimate for screening and prioritisation,
not a replacement for measured data; measured values typed in replace the estimates and everything follows.

Methods
- log Kow: Wildman–Crippen (1999) atom contributions (or a measured value); log D and speciation from pKa (see
  jilfema.ms.props).
- Water solubility: ESOL (Delaney 2004) and the Kow-based WSKOWWIN-type regression without melting point
  (Meylan, Howard & Boethling 1996, Environ. Toxicol. Chem. 15, 100: log S [mol/L] = 0.796 − 0.854 log Kow
  − 0.00728 MW).
- Soil / sediment sorption: log Koc = 0.81 log Kow + 0.10 (Sabljic et al. 1995, Chemosphere 31, 4489; hydrophobic,
  non-ionised chemicals).
- Bioconcentration in fish: Meylan et al. 1999 (Environ. Toxicol. Chem. 18, 664; BCFWIN, non-ionic):
  log Kow < 1: log BCF = 0.50; 1–7: log BCF = 0.6598 log Kow − 0.333; > 7: log BCF = −0.49 log Kow + 7.554.
  Ionised chemicals: log D is used instead of log Kow (flagged).
- Acute aquatic toxicity, narcosis QSARs: class 1 (non-polar narcosis, baseline; EU Technical Guidance Document
  2003, Part II) — fish 96 h LC50: log (mol/L) = −0.85 log Kow − 1.39; Daphnia 48 h EC50: −0.95 log Kow − 1.32;
  algae 72–96 h EC50: −1.00 log Kow − 1.23. Class 2 (polar narcosis: phenols, anilines; Verhaar et al. 1992):
  fish LC50 from Veith & Broderius 1990 (Environ. Health Perspect. 87, 207): log (mol/L) = −0.65 log Kow − 2.29;
  Daphnia and algae keep the baseline equations (may underestimate their toxicity — flagged).
  Narcosis gives the *minimum* (baseline) toxicity; reactive and specifically acting chemicals (hormones such as EE2,
  pharmaceuticals, pesticides) can be orders of magnitude more toxic — flagged.
- Biodegradation: structural rules of thumb (Boethling et al. 1994, Environ. Sci. Technol. 28, 459): features that
  make biodegradation easier (esters, amides, hydroxyl, carboxylic acid, aldehyde, linear chains) or slower (halogens,
  especially several or on aromatics, nitro, azo, quaternary carbon, tertiary amines, fused rings, perfluorination).
- Screening classes: GHS acute aquatic hazard from the lowest L(E)C50 (≤ 1 mg/L Acute 1, ≤ 10 Acute 2, ≤ 100
  Acute 3); PBT / vPvB screening (B: log Kow ≥ 4.5 or BCF ≥ 2000 (vB ≥ 5000); T screening: lowest acute L(E)C50
  < 0.1 mg/L; P from the biodegradation rules); PNEC (screening) = lowest acute L(E)C50 / 1000.
"""

import math

import numpy as np
import pandas as pd

# (slope, intercept) of log L(E)C50 [mol/L] against log Kow
NARCOSIS = {"Fish 96 h LC50": (-0.85, -1.39), "Daphnia 48 h EC50": (-0.95, -1.32), "Algae 72 h EC50": (-1.00, -1.23)}
POLAR = {"Fish 96 h LC50": (-0.65, -2.29)}  # Veith & Broderius 1990; Daphnia and algae: baseline
ENDPOINTS = list(NARCOSIS)
CAP = 1000.0  # mg/L warning threshold retained for compatibility; predictions are not clipped.

COLUMNS = ["Compound", "Log Kow", "Log D (pH)", "Water solubility (mg/L)", "Log Koc", "Log BCF", "BCF (L/kg)",
           "Toxicity class (Verhaar)", "Fish 96 h LC50 (mg/L)", "Daphnia 48 h EC50 (mg/L)", "Algae 72 h EC50 (mg/L)",
           "Lowest L(E)C50 (mg/L)", "GHS acute aquatic", "PNEC screening (µg/L)", "Biodegradation (rules)", "P",
           "B", "T", "PBT screening", "Flags"]
MEASURED = [f"{ep} measured (mg/L)" for ep in ENDPOINTS]
EXTRA = ["Chart label", "CAS No", "Chemical formula", "Molecular weight (g/mol)", "pKa", "Speciation (pH)", "Neutral fraction",
         "Water solubility ESOL (mol/L)", "Water solubility Kow-regression (mol/L)", "Koc (L/kg)",
         "Biodegradation features", "Sources", "SMILES", "Source", "Source URL", "Accessed (UTC)", "Reference", "Property sources", "Property evidence"]

_FASTER = [("ester", "[CX3](=O)[OX2][#6]"), ("amide", "[CX3](=O)[NX3]"), ("hydroxyl", "[OX2H][CX4]"),
           ("carboxylic acid", "[CX3](=O)[OX2H1]"), ("aldehyde", "[CX3H1](=O)[#6]"),
           ("linear alkyl chain (≥ 4 C)", "[CH3][CH2][CH2][CH2]")]
_SLOWER = [("halogen", "[Cl,Br,I]"), ("aromatic halogen", "c[Cl,Br,I,F]"), ("nitro", "[N+](=O)[O-]"),
           ("azo", "N=N"), ("quaternary carbon", "[CX4]([#6])([#6])([#6])[#6]"),
           ("tertiary amine", "[NX3H0;!$(N-C=O);!$(N-a)]([#6])([#6])[#6]"), ("fused aromatic rings", "[R2;a]"),
           ("perfluorinated carbon", "C(F)(F)(F)")]


def _mol(smiles):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    return Chem.MolFromSmiles(str(smiles))


def verhaar_class(smiles):
    """1 = non-polar narcosis, 2 = polar narcosis (phenols, anilines), 3/4 = reactive or specifically acting
    (simple alerts: α,β-unsaturated carbonyl, epoxide, aldehyde, isothiocyanate, organophosphate, carbamate)."""
    from rdkit import Chem
    m = _mol(smiles)
    reactive = ["C=CC=O", "C1OC1", "[CX3H1](=O)", "N=C=S", "P(=S)", "P(=O)(O)(O)", "OC(=O)N", "C#CC=O"]
    if any(m.HasSubstructMatch(Chem.MolFromSmarts(s)) for s in reactive):
        return 3
    if m.HasSubstructMatch(Chem.MolFromSmarts("[OX2H1]c")) or m.HasSubstructMatch(Chem.MolFromSmarts("[NX3H2,NX3H1]c")):
        return 2
    return 1


def biodegradation(smiles):
    """(verdict, features): structural rules of thumb."""
    from rdkit import Chem
    m = _mol(smiles)
    fast = [n for n, s in _FASTER if m.HasSubstructMatch(Chem.MolFromSmarts(s))]
    slow = [n for n, s in _SLOWER if m.HasSubstructMatch(Chem.MolFromSmarts(s))]
    n_hal = sum(1 for a in m.GetAtoms() if a.GetSymbol() in ("Cl", "Br", "I"))
    n_f = sum(1 for a in m.GetAtoms() if a.GetSymbol() == "F")
    score = len(fast) - len(slow) - (1 if n_hal >= 3 else 0) - (2 if n_f >= 6 else 0) \
        - (1 if m.GetNumHeavyAtoms() > 40 else 0)
    verdict = "faster (probably degradable)" if score >= 1 else \
        "slow (potentially persistent)" if score <= -1 else "uncertain"
    feats = ", ".join([f"+ {x}" for x in fast] + [f"− {x}" for x in slow])
    return verdict, feats


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return np.nan


def bcf_meylan(log_kow):
    if not np.isfinite(log_kow):
        return np.nan
    if log_kow < 1:
        return 0.50
    if log_kow <= 7:
        return 0.6598 * log_kow - 0.333
    return -0.49 * log_kow + 7.554


def ghs_acute(lc50_mg_l):
    if not np.isfinite(lc50_mg_l):
        return ""
    return "Acute 1" if lc50_mg_l <= 1 else "Acute 2" if lc50_mg_l <= 10 else "Acute 3" if lc50_mg_l <= 100 else \
        "not classified (> 100 mg/L)"


def predict(row, use_logd=True):
    """Fate and toxicity estimates for one row of the property table (jilfema.ms.props.properties output, possibly
    with measured values typed in). Returns a dict."""
    mw = float(row["Molecular weight (g/mol)"])
    lk = float(row["Log Kow"])
    ld = float(row.get("Log D (pH)", np.nan))
    neutral = float(row.get("Neutral fraction", 1.0))
    ionised = np.isfinite(neutral) and neutral < 0.5
    lx = ld if (use_logd and ionised and np.isfinite(ld)) else lk
    flags = []
    if ionised:
        flags.append(f"mostly ionised ({100 * (1 - neutral):.0f} %): " + ("log D used" if use_logd else
                                                                       "log Kow overestimates sorption and BCF"))
    s_esol = float(row.get("Water solubility (mol/L)", np.nan))
    s_kow = 10 ** (0.796 - 0.854 * lk - 0.00728 * mw)
    log_koc = 0.81 * lx + 0.10
    log_bcf = bcf_meylan(lx)
    cls = verhaar_class(row["SMILES"])
    eq = {**NARCOSIS, **POLAR} if cls == 2 else NARCOSIS
    if cls == 2:
        flags.append("polar narcotic: fish from the polar-narcosis QSAR; Daphnia / algae baseline (may be "
                     "underestimated)")
    tox = {}
    lt = max(lx, -1.0)  # the narcosis QSARs are not defined below log Kow ≈ −1
    for ep, (a, b) in eq.items():
        mol = 10 ** (a * lt + b)
        tox[ep] = mol * mw * 1000  # mg/L
    if max(tox.values()) >= CAP:
        flags.append(f"baseline estimate ≥ {CAP:g} mg/L (uncapped); not evidence of safety or an ECOSAR prediction")
    measured = []
    for ep in ENDPOINTS:  # measured values typed in replace the predictions
        mv = _num(row.get(f"{ep} measured (mg/L)"))
        if np.isfinite(mv) and mv > 0:
            tox[ep] = mv
            measured.append(ep.split()[0].lower())
    if measured:
        flags.append("measured: " + ", ".join(measured))
    sol_mg = s_esol * mw * 1000 if np.isfinite(s_esol) else np.nan
    lowest = min(tox.values())
    if np.isfinite(sol_mg) and lowest > sol_mg:
        flags.append("predicted L(E)C50 above water solubility: review applicability; this does not establish absence of effects")
    if cls >= 3:
        flags.append("reactive / specific mode of action possible: narcosis gives only the minimum toxicity")
    use = str(row.get("Category/Use", "")).lower()
    if any(w in use for w in ("estrogen", "hormone", "antibiotic", "insecticide", "pesticide", "herbicide",
                              "fungicide", "antidepressant", "ssri", "snri", "nsaid", "opioid", "anti")):
        flags.append("pharmaceutical / pesticide / hormone: specific toxicity can be far below the narcosis estimate "
                     "— use measured data")
    if not (-1 <= lx <= 6):
        flags.append("log Kow outside the narcosis QSAR range (about −1 to 6)")
    if mw > 1000:
        flags.append("MW > 1000: low bioavailability")
    bio, feats = biodegradation(row["SMILES"])
    bcf = 10 ** log_bcf if np.isfinite(log_bcf) else np.nan
    p = "P?" if bio.startswith("slow") else "not P" if bio.startswith("faster") else "?"
    b = "vB" if (bcf >= 5000 or lk >= 5.0) else "B" if (bcf >= 2000 or lk >= 4.5) else "not B"
    t = "T" if lowest < 0.1 else "not T"
    pbt = "PBT/vPvB candidate" if p == "P?" and b != "not B" and t == "T" else \
        "vPvB candidate" if p == "P?" and b == "vB" else "screen: further data" if (p == "P?" and b != "not B") \
        else "not PBT (screening)"
    return {"Log Koc": round(log_koc, 2), "Koc (L/kg)": float(f"{10 ** log_koc:.3g}"),
            "Log BCF": round(log_bcf, 2), "BCF (L/kg)": float(f"{bcf:.3g}"),
            "Water solubility (mg/L)": float(f"{sol_mg:.3g}") if np.isfinite(sol_mg) else np.nan,
            "Water solubility ESOL (mol/L)": s_esol, "Water solubility Kow-regression (mol/L)": float(f"{s_kow:.3g}"),
            "Toxicity class (Verhaar)": {1: "1 · non-polar narcosis", 2: "2 · polar narcosis",
                                         3: "3/4 · reactive or specific"}[cls],
            "Fish 96 h LC50 (mg/L)": float(f"{tox['Fish 96 h LC50']:.3g}"),
            "Daphnia 48 h EC50 (mg/L)": float(f"{tox['Daphnia 48 h EC50']:.3g}"),
            "Algae 72 h EC50 (mg/L)": float(f"{tox['Algae 72 h EC50']:.3g}"),
            "Lowest L(E)C50 (mg/L)": float(f"{lowest:.3g}"), "GHS acute aquatic": ghs_acute(lowest),
            "PNEC screening (µg/L)": float(f"{lowest / 1000 * 1000:.3g}"),
            "Biodegradation (rules)": bio, "Biodegradation features": feats, "P": p, "B": b, "T": t,
            "PBT screening": pbt, "Flags": "; ".join(flags),
            "Sources": "Koc: Sabljic 1995; BCF: Meylan 1999; toxicity: EU TGD narcosis QSARs; biodegradation: "
                       "Boethling 1994 rules; log Kow / solubility / pKa as in the property table"}


def table(prop_table, use_logd=True):
    """Predictions for every row of a property table (adds the columns of COLUMNS / EXTRA)."""
    rows = []
    for _, r in prop_table.iterrows():
        out = dict(r)
        try:
            out.update(predict(r, use_logd))
            if r.get("Sources"):
                out["Sources"] = str(r["Sources"]) + "; " + out.get("Sources", "")
        except Exception as e:  # noqa: BLE001
            out["Flags"] = f"not predicted: {e}"
        rows.append(out)
    return pd.DataFrame(rows)


__all__ = ["predict", "table", "COLUMNS", "EXTRA", "verhaar_class", "biodegradation", "bcf_meylan", "ghs_acute",
           "math"]
