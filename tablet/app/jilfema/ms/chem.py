"""Exact masses, ion adducts, isotope patterns and elemental-formula generation.

Isotope masses and abundances come from the NIST table shipped with pyteomics. Formula
filtering follows the Seven Golden Rules (Kind & Fiehn, BMC Bioinformatics 2007, 8:105).
"""

import re
from dataclasses import dataclass

import numpy as np
from pyteomics.mass import nist_mass

ELECTRON = 0.00054857990943
PROTON = nist_mass["H"][0][0] - ELECTRON

# Hill order for printing: C, H, then alphabetical
ELEMENTS = ["C", "H", "N", "O", "S", "P", "F", "Cl", "Br", "I", "Si", "Na", "K"]
VALENCE = {"C": 4, "Si": 4, "H": 1, "F": 1, "Cl": 1, "Br": 1, "I": 1, "Na": 1, "K": 1, "N": 3, "P": 3, "O": 2, "S": 2}


def mono(el):
    return nist_mass[el][0][0]


def isotopes(el):
    """[(mass, abundance)] of naturally occurring isotopes."""
    return [(m, a) for k, (m, a) in nist_mass[el].items() if k != 0 and a > 0]


# ---------------------------------------------------------------- formulas

_TOKEN = re.compile(r"([A-Z][a-z]?)(\d*)|(\()|(\))(\d*)")


def parse_formula(text):
    """'C8H10N4O2', 'CH3COO', 'C2H3(OH)2' → {'C': 8, ...}. Raises ValueError on unknown elements."""
    # Clipboard formulas often use typographic atom counts. Do not normalize superscript
    # isotope labels or charge notation into a different molecular composition.
    text = re.sub(r"\s+", "", str(text).translate(str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")))
    stack = [{}]
    pos = 0
    for m in _TOKEN.finditer(text):
        if m.start() != pos:
            raise ValueError(f"Cannot read formula '{text}' near '{text[pos:]}'")
        pos = m.end()
        el, n, open_, close, mult = m.groups()
        if el:
            if el not in nist_mass:
                raise ValueError(f"Unknown element '{el}' in '{text}'")
            stack[-1][el] = stack[-1].get(el, 0) + int(n or 1)
        elif open_:
            stack.append({})
        elif close:
            if len(stack) == 1:
                raise ValueError(f"Unbalanced brackets in '{text}'")
            group = stack.pop()
            for k, v in group.items():
                stack[-1][k] = stack[-1].get(k, 0) + v * int(mult or 1)
    if pos != len(text) or len(stack) != 1 or not text:
        raise ValueError(f"Cannot read formula '{text}'")
    return {k: v for k, v in stack[0].items() if v}


def format_formula(comp):
    keys = [k for k in ("C", "H") if comp.get(k)] if comp.get("C") else []
    keys += sorted(k for k in comp if k not in keys and comp[k])
    return "".join(f"{k}{comp[k] if comp[k] != 1 else ''}" for k in keys)


def monoisotopic_mass(comp):
    return sum(mono(el) * n for el, n in comp.items())


def rdbe(comp):
    """Ring and double-bond equivalents of a neutral formula: 1 + Σ n·(valence − 2)/2."""
    return 1 + sum(n * (VALENCE.get(el, 2) - 2) for el, n in comp.items()) / 2


def add(a, b, sign=1):
    out = dict(a)
    for k, v in b.items():
        out[k] = out.get(k, 0) + sign * v
    return {k: v for k, v in out.items() if v}


# ---------------------------------------------------------------- adducts

@dataclass(frozen=True)
class Adduct:
    name: str
    n_mol: int          # molecules of M in the ion (2 for [2M+H]+)
    gain: str           # formula added
    loss: str           # formula removed
    charge: int         # signed charge

    def delta(self):
        g = monoisotopic_mass(parse_formula(self.gain)) if self.gain else 0.0
        lo = monoisotopic_mass(parse_formula(self.loss)) if self.loss else 0.0
        return g - lo - self.charge * ELECTRON

    def mz(self, neutral_mass):
        return (self.n_mol * neutral_mass + self.delta()) / abs(self.charge)

    def neutral(self, mz):
        return (mz * abs(self.charge) - self.delta()) / self.n_mol

    def ion_formula(self, comp):
        f = {k: v * self.n_mol for k, v in comp.items()}
        if self.gain:
            f = add(f, parse_formula(self.gain))
        if self.loss:
            f = add(f, parse_formula(self.loss), -1)
        return f


ADDUCTS = {a.name: a for a in [
    Adduct("[M+H]+", 1, "H", "", 1),
    Adduct("[M+Na]+", 1, "Na", "", 1),
    Adduct("[M+NH4]+", 1, "NH4", "", 1),
    Adduct("[M+K]+", 1, "K", "", 1),
    Adduct("[M+H-H2O]+", 1, "H", "H2O", 1),
    Adduct("[M]+", 1, "", "", 1),
    Adduct("[M+2H]2+", 1, "H2", "", 2),
    Adduct("[M+H+Na]2+", 1, "HNa", "", 2),
    Adduct("[2M+H]+", 2, "H", "", 1),
    Adduct("[2M+Na]+", 2, "Na", "", 1),
    Adduct("[M-H]-", 1, "", "H", -1),
    Adduct("[M+Cl]-", 1, "Cl", "", -1),
    Adduct("[M+HCOO]-", 1, "HCOO", "", -1),
    Adduct("[M+CH3COO]-", 1, "CH3COO", "", -1),
    Adduct("[M-H-H2O]-", 1, "", "H3O", -1),
    Adduct("[M]-", 1, "", "", -1),
    Adduct("[M-2H]2-", 1, "", "H2", -2),
    Adduct("[2M-H]-", 2, "", "H", -1),
]}
POSITIVE = [k for k, a in ADDUCTS.items() if a.charge > 0]
NEGATIVE = [k for k, a in ADDUCTS.items() if a.charge < 0]


def ppm(observed, theoretical):
    return (observed - theoretical) / theoretical * 1e6


TOL_UNITS = ["ppm", "mDa", "Da"]


def tol_da(mz, value, unit="ppm"):
    """A mass tolerance in Da: `value` ppm of `mz`, or `value` mDa / Da (constant over the mass range)."""
    if unit == "ppm":
        return mz * value * 1e-6
    return value / 1000.0 if unit == "mDa" else float(value)


# ---------------------------------------------------------------- isotope patterns

def isotope_pattern(comp, charge=1, min_rel=0.01, resolution=None):
    """Isotope pattern of an ion formula as [(m/z, relative intensity %)], peaks ≥ min_rel %.

    Fine structure is computed by convolving the element distributions (pruning terms below
    1e-6 of the largest). Peaks are then merged into nominal-mass clusters (resolution=None) or
    at the given resolving power m/Δm (FWHM), as an instrument of that resolution would see them.
    """
    dist = {0.0: 1.0}
    for el, n in comp.items():
        iso = isotopes(el)
        for _ in range(n):
            new = {}
            for m0, p0 in dist.items():
                for m1, p1 in iso:
                    m = round(m0 + m1, 6)
                    new[m] = new.get(m, 0.0) + p0 * p1
            top = max(new.values())
            dist = {m: p for m, p in new.items() if p >= top * 1e-6}
    z = abs(charge)
    peaks = sorted(((m - charge * ELECTRON) / z, p) for m, p in dist.items())
    masses = np.array([m for m, _ in peaks])
    probs = np.array([p for _, p in peaks])
    if resolution is None:
        groups = np.round((masses - masses[0]) * z).astype(int)
    else:
        groups = np.zeros(len(masses), int)
        for i in range(1, len(masses)):
            groups[i] = groups[i - 1] + (masses[i] - masses[i - 1] > masses[i] / resolution)
    out = []
    for g in np.unique(groups):
        sel = groups == g
        p = probs[sel].sum()
        out.append((float(np.sum(masses[sel] * probs[sel]) / p), float(p)))
    top = max(p for _, p in out)
    return [(m, 100 * p / top) for m, p in out if 100 * p / top >= min_rel]


def isotope_score(theo, observed, ppm_tol=10.0):
    """Similarity (0–1) between a theoretical pattern and observed [(m/z, intensity)] peaks,
    using the M+1 and M+2 relative abundances and their mass accuracy."""
    if not observed:
        return np.nan
    obs = sorted(observed)
    base = max(i for _, i in obs)
    obs = [(m, 100 * i / base) for m, i in obs]
    errs = []
    for k, (tm, ti) in enumerate(theo[:3]):
        if k == 0:
            continue
        match = [(m, i) for m, i in obs if abs(ppm(m, tm)) <= max(ppm_tol, 3e6 * 0.005 / tm)]
        oi = max((i for _, i in match), default=0.0)
        errs.append(abs(oi - ti) / max(ti, 1.0))
    return float(np.clip(1 - np.mean(errs), 0, 1)) if errs else np.nan


# ---------------------------------------------------------------- formula generation

# Seven Golden Rules, rule 1: element-count limits for 99.7 % of known formulas, by mass (Da)
RULE1 = [(500, {"C": 39, "H": 72, "N": 20, "O": 20, "P": 9, "S": 10, "F": 16, "Cl": 10, "Br": 5, "Si": 8}),
         (1000, {"C": 78, "H": 126, "N": 25, "O": 27, "P": 9, "S": 14, "F": 34, "Cl": 12, "Br": 8, "Si": 14}),
         (2000, {"C": 156, "H": 236, "N": 32, "O": 63, "P": 9, "S": 14, "F": 48, "Cl": 12, "Br": 10, "Si": 15})]
# rule 5: element / carbon ratios ("common range", covering 99.7 % of formulas)
RATIOS = {"H": (0.2, 3.1), "F": (0, 1.5), "Cl": (0, 0.8), "Br": (0, 0.8), "N": (0, 1.3), "O": (0, 1.2),
          "P": (0, 0.3), "S": (0, 0.8), "Si": (0, 0.5)}


HALOGENATED = ("H", "F", "Cl", "Br")


def golden_rules(comp, mass, relax=()):
    """List of failed rules (empty = passes). Rules 1, 2 (valence/RDBE) and 4–6 are checked here;
    rule 3 (isotopes) is scored separately. `relax` lists elements whose ratio-to-carbon limits are
    skipped: the rules were derived from typical organic molecules, so per- and polyfluorinated
    compounds (e.g. PFOS, F/C = 2.1, H/C = 0.1) and organochlorines (e.g. mirex, no H) would fail."""
    fails = []
    limits = next((lim for m, lim in RULE1 if mass <= m), RULE1[-1][1])
    for el, n in comp.items():
        if el in limits and n > limits[el] and el not in relax:
            fails.append(f"1: too many {el}")
    r = rdbe(comp)
    if r < 0 or r != int(r):
        fails.append("2: valence (RDBE)")
    c = comp.get("C", 0)
    if c:  # rules 4 and 5 are defined relative to carbon
        for el, (lo, hi) in RATIOS.items():
            if el in relax:
                continue
            ratio = comp.get(el, 0) / c
            if not lo <= ratio <= hi:
                fails.append(f"4/5: {el}/C = {ratio:.2f}")
    n_, o_, p_, s_ = (comp.get(e, 0) for e in "NOPS")
    checks = [((n_, o_, p_, s_), 1, (10, 20, 4, 3)), ((n_, o_, p_, None), 3, (11, 22, 6, None)),
              ((None, o_, p_, s_), 1, (None, 14, 3, 3)), ((n_, None, p_, s_), 1, (4, None, 3, 3)),
              ((n_, o_, None, s_), 6, (19, 14, None, 8))]
    for counts, gt, lims in checks:
        present = [x for x in counts if x is not None]
        if all(x > gt for x in present) and any(x is not None and lim is not None and x >= lim
                                                for x, lim in zip(counts, lims)):
            fails.append("6: HNOPS probability")
            break
    return fails


DEFAULT_LIMITS = {"C": (0, 60), "H": (0, 120), "N": (0, 10), "O": (0, 15), "S": (0, 3), "P": (0, 2),
                  "F": (0, 0), "Cl": (0, 0), "Br": (0, 0), "I": (0, 0), "Si": (0, 0)}


def generate_formulas(neutral_mass, tol_ppm=5.0, limits=None, max_results=5000, tol_abs=None):
    """All neutral formulas within tol_ppm (or tol_abs Da) of neutral_mass and the element ranges in `limits`.

    Heteroatom combinations are enumerated with mass pruning; for each, the carbon count is
    scanned and the hydrogen count solved directly, so the search stays fast for m/z < 1500.
    """
    limits = {**DEFAULT_LIMITS, **(limits or {})}
    tol = tol_abs if tol_abs is not None else neutral_mass * tol_ppm * 1e-6
    het = [el for el in limits if el not in ("C", "H") and limits[el][1] > 0]
    # enumerate heteroatom combinations, pruning on mass
    combos = np.zeros((1, len(het)), int)
    masses = np.zeros(1)
    for j, el in enumerate(het):
        lo, hi = limits[el]
        n = np.arange(lo, hi + 1)
        new_m = (masses[:, None] + n[None, :] * mono(el)).ravel()
        new_c = np.repeat(combos, len(n), axis=0)
        new_c[:, j] = np.tile(n, len(combos))
        keep = new_m <= neutral_mass + tol
        combos, masses = new_c[keep], new_m[keep]
    mc, mh = mono("C"), mono("H")
    c_lo, c_hi = limits["C"]
    h_lo, h_hi = limits["H"]
    out = []
    cs = np.arange(c_lo, c_hi + 1)
    for combo, m in zip(combos, masses):
        rest = neutral_mass - m - cs * mc
        h = np.round(rest / mh).astype(int)
        ok = (h >= h_lo) & (h <= h_hi) & (np.abs(rest - h * mh) <= tol)
        for c, hh in zip(cs[ok], h[ok]):
            comp = {"C": int(c), "H": int(hh), **{el: int(k) for el, k in zip(het, combo) if k}}
            comp = {k: v for k, v in comp.items() if v}
            out.append(comp)
    res = []
    for comp in out:
        mm = monoisotopic_mass(comp)
        res.append((comp, mm, ppm(neutral_mass, mm)))
    res.sort(key=lambda t: abs(t[2]))
    return res[:max_results]


def neutral_losses():
    """Common neutral losses in ESI MS/MS (formula → description)."""
    return {"H2O": "water", "NH3": "ammonia", "CO": "carbon monoxide", "CO2": "carbon dioxide",
            "CH2O2": "formic acid", "C2H4O2": "acetic acid", "HCl": "hydrogen chloride", "HF": "hydrogen fluoride",
            "HBr": "hydrogen bromide", "CH3": "methyl radical", "CH4O": "methanol", "C2H2O": "ketene",
            "SO2": "sulfur dioxide", "SO3": "sulfur trioxide", "HCN": "hydrogen cyanide", "CH5N": "methylamine",
            "C2H7N": "dimethylamine", "H3PO4": "phosphoric acid", "C6H10O5": "hexose (glycoside)",
            "C6H8O6": "glucuronic acid", "NO": "nitric oxide", "NO2": "nitrogen dioxide", "N2": "nitrogen"}


# Common (bio)transformations as (formula gained, formula lost); used to explain mass differences
# between a parent compound and a transformation product or metabolite.
TRANSFORMATIONS = {
    "Hydroxylation / N-, S-oxidation (+O)": ("O", ""),
    "Dihydroxylation (+2O)": ("O2", ""),
    "Demethylation (−CH2)": ("", "CH2"),
    "Deethylation (−C2H4)": ("", "C2H4"),
    "Methylation (+CH2)": ("CH2", ""),
    "Dehydrogenation (−2H)": ("", "H2"),
    "Hydrogenation (+2H)": ("H2", ""),
    "Hydration (+H2O)": ("H2O", ""),
    "Dehydration (−H2O)": ("", "H2O"),
    "Methyl → carboxylic acid (+O2 −2H)": ("O2", "H2"),
    "Decarboxylation (−CO2)": ("", "CO2"),
    "Nitro reduction (NO2 → NH2)": ("H2", "O2"),
    "Reductive dechlorination (Cl → H)": ("H", "Cl"),
    "Hydrolytic dechlorination (Cl → OH)": ("OH", "Cl"),
    "Reductive debromination (Br → H)": ("H", "Br"),
    "Defluorination (F → H)": ("H", "F"),
    "Deamination (NH2 → OH)": ("O", "NH"),
    "Acetylation (+C2H2O)": ("C2H2O", ""),
    "Glucuronidation (+C6H8O6)": ("C6H8O6", ""),
    "Sulfation (+SO3)": ("SO3", ""),
    "Glutathione conjugation (+C10H15N3O6S)": ("C10H15N3O6S", ""),
    "Cysteine conjugation (+C3H5NO2S)": ("C3H5NO2S", ""),
    "N-acetylcysteine conjugation (+C5H7NO3S)": ("C5H7NO3S", ""),
    "Glycine conjugation (+C2H3NO)": ("C2H3NO", ""),
    "Taurine conjugation (+C2H5NO2S)": ("C2H5NO2S", ""),
    "Hexose conjugation (+C6H10O5)": ("C6H10O5", ""),
}


def transformation_delta(name):
    gain, loss = TRANSFORMATIONS[name]
    return (monoisotopic_mass(parse_formula(gain)) if gain else 0.0) - (
        monoisotopic_mass(parse_formula(loss)) if loss else 0.0)


def subformulas(comp, mass, tol, charge=1, min_rdbe=-0.5, max_results=20):
    """Fragment formulas that are sub-formulas of the precursor ion `comp` and match an observed fragment m/z
    within `tol` Da (ion of the given charge; positive: electron removed). Sorted by mass error. Fragments may
    be radical or even-electron, so RDBE ≥ -0.5 (half-integers allowed), as in SIRIUS-style subformula annotation."""
    els = [e for e in comp if comp[e] > 0]
    target = mass * abs(charge) + charge * ELECTRON  # neutral-equivalent mass of the fragment ion
    grids = np.meshgrid(*[np.arange(comp[e] + 1) for e in els], indexing="ij")
    counts = np.stack([g.ravel() for g in grids], axis=1)
    masses = counts @ np.array([mono(e) for e in els])
    ok = np.abs(masses - target) <= tol
    out = []
    for row, m in zip(counts[ok], masses[ok]):
        f = {e: int(n) for e, n in zip(els, row) if n}
        if not f:
            continue
        if rdbe(f) < min_rdbe:
            continue
        out.append((f, (m - charge * ELECTRON) / abs(charge), (target - m) * 1000 / abs(charge)))
    out.sort(key=lambda r: abs(r[2]))
    return out[:max_results]
