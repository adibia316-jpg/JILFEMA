"""Formula prediction with probabilities from one LC-MS peak, its co-eluting ions and quantifier/qualifier choice.

Each candidate formula (from the exact mass, within the element ranges and the Seven Golden Rules) is scored with
log-likelihoods that add up, in the spirit of SIRIUS (Böcker & Dührkop 2016) and MSBuddy (Xing et al. 2023):

- mass error: Gaussian, the tolerance taken as 2 standard deviations
- isotope pattern: observed M+1, M+2, M+3 abundances (% of M) against the theoretical pattern, Gaussian with
  sd = 12 % of the expected abundance + 0.8 % (intensity noise of TOF/Orbitrap isotope ratios)
- MS/MS fragments: each fragment peak explained by a sub-formula of the candidate ion gains log(1 / p_chance), where
  p_chance is the chance that a random m/z is explained (density of sub-formula masses near the peak × 2 × tolerance);
  an unexplained peak costs log(0.1). Larger formulas explain more peaks by chance and so gain less per peak.
- adducts: other adducts of the same neutral mass seen in the MS1 spectrum (CAMERA / RAMClustR idea) support the
  hypothesis; [M+H]+ and [M-H]- are a priori more likely than the other adducts
- parsimony: each element besides C, H, N, O costs a little unless the isotope pattern supports it

The probabilities are the softmax of the total scores: they are relative to the candidates considered (the true
formula may be outside the element ranges) and should be read as a ranking with confidence, not as a certainty.
"""

import numpy as np
import pandas as pd

from jilfema.ms import chem

C13 = 1.003355
ISO_SD_REL, ISO_SD_ABS = 0.12, 0.8
P_UNEXPLAINED = 0.1
PRIMARY = {"[M+H]+", "[M-H]-"}


# ---------------------------------------------------------------- spectrum helpers

def peaks_near(mz, intensity, centre, half_width):
    lo, hi = np.searchsorted(mz, [centre - half_width, centre + half_width])
    return mz[lo:hi], intensity[lo:hi]


def intensity_at(mz, intensity, centre, half_width):
    return float(peaks_near(mz, intensity, centre, half_width)[1].sum())


def isotope_observed(mz, intensity, mono_mz, charge=1, tol_da=0.005, n=3):
    """Observed relative abundances (% of M) of M+1..M+n near the nominal isotope positions."""
    z = abs(charge)
    i0 = intensity_at(mz, intensity, mono_mz, tol_da)
    if i0 <= 0:
        return None
    w = max(3 * tol_da, 0.012)
    return [100 * intensity_at(mz, intensity, mono_mz + k * C13 / z, w) / i0 for k in range(1, n + 1)]


def isotope_loglik(theo, obs_rel):
    """theo: [(m/z, %)] nominal clusters; obs_rel: observed % for M+1.. (None = no MS1)."""
    if obs_rel is None:
        return 0.0, np.nan
    ll, dev = 0.0, []
    for k, o in enumerate(obs_rel, start=1):
        t = theo[k][1] if k < len(theo) else 0.0
        if t < 0.3 and o < 2.0:
            continue
        sd = ISO_SD_REL * t + ISO_SD_ABS
        ll += -0.5 * ((o - t) / sd) ** 2
        dev.append(abs(o - t))
    return ll, (float(np.mean(dev)) if dev else np.nan)


def adduct_partners(mz, intensity, neutral_mass, adduct, polarity, tol_da, min_rel=1.0):
    """Other adducts of the same neutral molecule found in the MS1 spectrum (names)."""
    if mz is None or not len(mz):
        return []
    found = []
    top = intensity.max()
    for name, a in chem.ADDUCTS.items():
        if name == adduct or np.sign(a.charge) != polarity:
            continue
        m = a.mz(neutral_mass)
        if intensity_at(mz, intensity, m, tol_da) >= top * min_rel / 100:
            found.append(name)
    return found


# ---------------------------------------------------------------- fragment explanation

_VAL = {e: v for e, v in chem.VALENCE.items()}


class SubformulaIndex:
    """All sub-formula masses of an ion formula (RDBE ≥ -0.5), sorted, for fast fragment explanation."""

    MAX_SIZE = 2_000_000

    def __init__(self, comp):
        self.els = [e for e in comp if comp[e] > 0]
        size = int(np.prod([comp[e] + 1 for e in self.els]))
        if size > self.MAX_SIZE:
            raise ValueError("formula too large for sub-formula enumeration")
        grids = np.meshgrid(*[np.arange(comp[e] + 1) for e in self.els], indexing="ij")
        counts = np.stack([g.ravel() for g in grids], axis=1)
        rd = 1 + counts @ np.array([(_VAL[e] - 2) / 2 for e in self.els])
        keep = (rd >= -0.5) & (counts.sum(axis=1) > 0)
        counts = counts[keep]
        masses = counts @ np.array([chem.mono(e) for e in self.els])
        o = np.argsort(masses)
        self.masses, self.counts = masses[o], counts[o]

    def explain(self, ion_mz, charge, tol_da):
        """(formula dict, error mDa, p_chance) of the closest sub-formula, or None."""
        target = ion_mz * abs(charge) + charge * chem.ELECTRON
        lo, hi = np.searchsorted(self.masses, [target - tol_da, target + tol_da])
        if hi <= lo:
            return None
        k = lo + int(np.argmin(np.abs(self.masses[lo:hi] - target)))
        a, b = np.searchsorted(self.masses, [target - 0.3, target + 0.3])
        p = float(np.clip((b - a) * 2 * tol_da / 0.6, 0.02, 1.0))
        f = {e: int(n) for e, n in zip(self.els, self.counts[k]) if n}
        return f, (target - self.masses[k]) * 1000 / abs(charge), p


def fragment_loglik(index, frag_mz, frag_int, charge, tol_da_fn, precursor_mz):
    """Sum of weighted log-likelihoods and the explained fraction of (sqrt-)intensity."""
    if frag_mz is None or not len(frag_mz):
        return 0.0, np.nan, []
    w = np.sqrt(frag_int / frag_int.max())
    ll, expl_w, ann = 0.0, 0.0, []
    for m, wi in zip(frag_mz, w):
        if m > precursor_mz - 0.5:
            continue
        hit = index.explain(m, charge, tol_da_fn(m))
        if hit is None:
            ll += wi * np.log(P_UNEXPLAINED)
            ann.append((m, None, np.nan))
        else:
            f, err, p = hit
            ll += wi * np.log(1 / p)
            expl_w += wi
            ann.append((m, f, err))
    tot = sum(wi for m, wi in zip(frag_mz, w) if m <= precursor_mz - 0.5)
    return ll, (100 * expl_w / tot if tot else np.nan), ann


def top_fragments(mz, intensity, precursor_mz, n=20, min_rel=1.0):
    """The n most intense peaks below the precursor (≥ min_rel % of the base peak), isotopes of others removed."""
    if mz is None or not len(mz):
        return np.array([]), np.array([])
    m = (mz < precursor_mz - 0.5) & (intensity >= intensity.max() * min_rel / 100)
    idx = np.argsort(intensity[m])[::-1]
    mm, ii = mz[m][idx], intensity[m][idx]
    keep_m, keep_i = [], []
    for a, b in zip(mm, ii):
        if any(abs(a - k - C13) < 0.01 for k in keep_m):  # 13C isotope of a kept fragment
            continue
        keep_m.append(a)
        keep_i.append(b)
        if len(keep_m) >= n:
            break
    o = np.argsort(keep_m)
    return np.array(keep_m)[o], np.array(keep_i)[o]


# ---------------------------------------------------------------- formula ranking

def rank_formulas(precursor_mz, adducts, tol=5.0, unit="ppm", limits=None, rules=True, relax=(),
                  ms1=None, fragments=None, frag_tol=10.0, frag_unit="ppm", max_candidates=400, max_fragment_scored=60):
    """Ranked candidate formulas with probabilities. ms1 = (mz, intensity) around the peak apex (isotopes and
    adducts); fragments = (mz, intensity) of the MS/MS spectrum. Returns (DataFrame, annotations dict)."""
    tol_da = chem.tol_da(precursor_mz, tol, unit)
    ms1_mz, ms1_int = (np.asarray(ms1[0], float), np.asarray(ms1[1], float)) if ms1 is not None else (None, None)
    if ms1_mz is not None and len(ms1_mz):
        o = np.argsort(ms1_mz)
        ms1_mz, ms1_int = ms1_mz[o], ms1_int[o]
    fmz, fint = (top_fragments(np.asarray(fragments[0], float), np.asarray(fragments[1], float), precursor_mz)
                 if fragments is not None else (None, None))
    rows = []
    for an in adducts:
        a = chem.ADDUCTS[an]
        neutral = a.neutral(precursor_mz)
        if neutral <= 0:
            continue
        pol = int(np.sign(a.charge))
        partners = adduct_partners(ms1_mz, ms1_int, neutral, an, pol, tol_da)
        obs = isotope_observed(ms1_mz, ms1_int, precursor_mz, a.charge, tol_da) if ms1_mz is not None else None
        for comp, mm, _ in chem.generate_formulas(neutral, limits=limits, tol_abs=tol_da / a.n_mol * abs(a.charge),
                                                  max_results=max_candidates):
            fails = chem.golden_rules(comp, mm, relax)
            if rules and fails:
                continue
            ion = a.ion_formula(comp)
            if min(ion.values(), default=0) < 0:
                continue
            theo_mz = a.mz(mm)
            err = precursor_mz - theo_mz
            ll_mass = -0.5 * (err / (tol_da / 2)) ** 2
            theo = chem.isotope_pattern(ion, a.charge, 0.05)
            ll_iso, iso_dev = isotope_loglik(theo, obs)
            ll_add = (0.0 if an in PRIMARY else -1.0) + 1.5 * min(len(partners), 2)
            extra = [e for e in comp if e not in ("C", "H", "N", "O")]
            ll_prior = -0.7 * len(extra) - 2.0 * len(fails)
            rows.append({"Formula": chem.format_formula(comp), "Adduct": an, "Ion formula": chem.format_formula(ion),
                         "Theoretical m/z": theo_mz, "ppm error": chem.ppm(precursor_mz, theo_mz),
                         "Error (mDa)": err * 1000, "RDBE": chem.rdbe(comp),
                         "Isotope deviation (%)": iso_dev, "Adduct partners": ", ".join(partners),
                         "Golden rules": "pass" if not fails else "; ".join(fails),
                         "LL mass": ll_mass, "LL isotopes": ll_iso, "LL adduct": ll_add, "LL prior": ll_prior,
                         "_ion": ion, "_charge": a.charge, "_neutral": comp})
    if not rows:
        return pd.DataFrame(), {}
    res = pd.DataFrame(rows)
    res["LL fragments"] = 0.0
    res["Fragments explained (%)"] = np.nan
    ann = {}
    if fmz is not None and len(fmz):
        pre = res["LL mass"] + res["LL isotopes"] + res["LL adduct"] + res["LL prior"]
        for i in pre.sort_values(ascending=False).index[:max_fragment_scored]:
            try:
                idx = SubformulaIndex(res.at[i, "_ion"])
            except ValueError:
                continue
            ll, frac, a_ = fragment_loglik(idx, fmz, fint, res.at[i, "_charge"],
                                           lambda m: chem.tol_da(m, frag_tol, frag_unit) + 0.001, precursor_mz)
            res.at[i, "LL fragments"] = ll
            res.at[i, "Fragments explained (%)"] = frac
            ann[(res.at[i, "Formula"], res.at[i, "Adduct"])] = a_
        unscored = res["Fragments explained (%)"].isna()
        res.loc[unscored, "LL fragments"] = res.loc[~unscored, "LL fragments"].min() - 5 if (~unscored).any() else 0
    res["Score"] = res[["LL mass", "LL isotopes", "LL adduct", "LL prior", "LL fragments"]].sum(axis=1)
    s = res["Score"] - res["Score"].max()
    res["Probability (%)"] = 100 * np.exp(s) / np.exp(s).sum()
    res = res.sort_values("Score", ascending=False).reset_index(drop=True)
    res.index += 1
    return res, ann


def public(res):
    return res[[c for c in res.columns if not c.startswith("_")]]


# ---------------------------------------------------------------- quantifier and qualifiers

ION_RATIO_RULES = {
    "SANTE/11312/2021 (pesticides): ±30 % relative": lambda r: 30.0,
    "EU 2021/808 (residues in food of animal origin): ±40 % relative": lambda r: 40.0,
    "2002/657/EC (former, tiered)": lambda r: 20.0 if r > 50 else 25.0 if r > 20 else 30.0 if r > 10 else 50.0,
}


def suggest_ions(fragments, precursor_mz, n_qualifiers=3, rule=None, sir=False):
    """fragments: DataFrame with 'Fragment m/z', 'Relative intensity (%)', 'Correlation with precursor',
    'Co-elutes' (and optionally 'Source', 'CE'). Picks a quantifier (most intense co-eluting fragment, preferring
    specific m/z > 25 % of the precursor) and qualifiers, with ion ratios and their tolerance windows.
    sir=True: MS1 ions (SIR / full scan) — the precursor is the quantifier and the other ions are qualifiers."""
    if fragments is None or not len(fragments):
        return pd.DataFrame()
    d = fragments.copy()
    d = d[d["Co-elutes"]] if d["Co-elutes"].any() else d
    d = d.sort_values("Relative intensity (%)", ascending=False)
    d["_mzr"] = d["Fragment m/z"].round(2)
    d = d.drop_duplicates("_mzr")
    # specificity: low-mass ions (< 25 % of the precursor m/z, or < 70) are common to many compounds
    d["Specific"] = (d["Fragment m/z"] >= max(70.0, 0.25 * precursor_mz))
    d["_rank"] = d["Relative intensity (%)"] * np.where(d["Specific"], 1.0, 0.25) * \
        np.clip(d["Correlation with precursor"].fillna(0.8), 0.5, 1)
    if sir:
        d["_rank"] = np.where((d["Fragment m/z"] - precursor_mz).abs() < 0.01, np.inf, d["_rank"])
    d = d.sort_values("_rank", ascending=False).head(n_qualifiers + 1).reset_index(drop=True)
    rule = rule or next(iter(ION_RATIO_RULES))
    q = d.iloc[0]["Relative intensity (%)"]
    d["Role"] = ["quantifier"] + ["qualifier"] * (len(d) - 1)
    d["Ion ratio (% of quantifier)"] = 100 * d["Relative intensity (%)"] / q
    tol = d["Ion ratio (% of quantifier)"].map(ION_RATIO_RULES[rule])
    d["Accepted ratio range (%)"] = [("—" if i == 0 else f"{r * (1 - t / 100):.1f}–{r * (1 + t / 100):.1f}")
                                     for i, (r, t) in enumerate(zip(d["Ion ratio (% of quantifier)"], tol))]
    d["Transition"] = [f"SIR {m:.4f}" if sir else f"{precursor_mz:.4f} > {m:.4f}" for m in d["Fragment m/z"]]
    return d.drop(columns=[c for c in d.columns if c.startswith("_")])
