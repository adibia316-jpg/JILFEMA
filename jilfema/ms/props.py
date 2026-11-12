"""Compound property table (as in the 'target compounds' tables of LC-MS papers) for a list of compound names.

Computed offline from the structure; each value says where it comes from:
- formula, molecular weight (average, IUPAC atomic weights), monoisotopic mass, adduct m/z ([M+H]+, [M-H]-,
  [M+Na]+, [M+NH4]+, [M+HCOO]-), M+1 / M+2 isotope abundance, RDBE, H-bond donors/acceptors, TPSA, rotatable bonds;
- log Kow: Wildman–Crippen estimate (Wildman & Crippen 1999, J. Chem. Inf. Comput. Sci. 39, 868);
- water solubility: ESOL estimate, log S = 0.16 − 0.63 clogP − 0.0062 MW + 0.066 RB − 0.74 AP (Delaney 2004, J. Chem.
  Inf. Comput. Sci. 44, 1000), in mol/L;
- pKa: functional-group estimates (carboxylic acids, tetrazoles, sulfonamides, phenols, aliphatic amines, anilines,
  pyridines, imidazoles, amidines, guanidines) — approximate (± 1–2 units); type measured or literature values
  over them and the speciation and log D follow;
- speciation at a chosen pH (default 6.5): fractions of neutral, anionic, cationic and zwitterionic forms from the
  pKa values (sites treated as independent); log D = log Kow + log10(neutral fraction);
- ESI mode: suggested from the ionisable groups (bases → ESI+, acids → ESI−);
- quantifier / qualifier ions: from an installed spectral library when it has a spectrum of the compound,
  otherwise predicted by in-silico bond cleavage (mark them as predicted until confirmed with a standard);
- CAS number and category / use: built in for the primary compounds, from the uploaded list, or (optional,
  online) from PubChem; CompTox values replace the estimates when online look-ups and a CompTox key are set.
"""

import difflib
import math
import re

import numpy as np
import pandas as pd

from jilfema.ms import chem

PH_DEFAULT = 6.5

# CAS numbers (check digits verified) and uses of the built-in primary compounds
INFO = {
    "17α-Ethinylestradiol (EE2)": ("57-63-6", "Synthetic estrogen (oral contraceptive)"),
    "17β-Estradiol (E2)": ("50-28-2", "Natural estrogen hormone"),
    "Azithromycin": ("83905-01-5", "Macrolide antibiotic"),
    "Amoxicillin": ("26787-78-0", "β-Lactam (penicillin) antibiotic"),
    "Carbamazepine": ("298-46-4", "Anticonvulsant / antiepileptic"),
    "Celecoxib": ("169590-42-5", "NSAID (COX-2 inhibitor)"),
    "Citalopram": ("59729-33-8", "Antidepressant (SSRI)"),
    "Clarithromycin": ("81103-11-9", "Macrolide antibiotic"),
    "Diclofenac": ("15307-86-5", "NSAID (analgesic, anti-inflammatory)"),
    "Erythromycin": ("114-07-8", "Macrolide antibiotic"),
    "Flecainide": ("54143-55-4", "Antiarrhythmic (class Ic)"),
    "Fluoxetine": ("54910-89-3", "Antidepressant (SSRI)"),
    "Furosemide": ("54-31-9", "Loop diuretic"),
    "Ibuprofen": ("15687-27-1", "NSAID (analgesic, anti-inflammatory)"),
    "Naproxen": ("22204-53-1", "NSAID (analgesic, anti-inflammatory)"),
    "Oxycodone": ("76-42-6", "Opioid analgesic"),
    "Permethrin": ("52645-53-1", "Pyrethroid insecticide"),
    "Primidone": ("125-33-7", "Anticonvulsant"),
    "Sertraline": ("79617-96-2", "Antidepressant (SSRI)"),
    "Sitagliptin": ("486460-32-6", "Antidiabetic (DPP-4 inhibitor)"),
    "Spironolactone": ("52-01-7", "Diuretic (aldosterone antagonist)"),
    "Sulfamethoxazole": ("723-46-6", "Sulfonamide antibiotic"),
    "Temazepam": ("846-50-4", "Benzodiazepine (hypnotic)"),
    "Oxazepam": ("604-75-1", "Benzodiazepine (anxiolytic)"),
    "Venlafaxine": ("93413-69-5", "Antidepressant (SNRI)"),
    "Irbesartan": ("138402-11-6", "Antihypertensive (angiotensin II receptor blocker)"),
}

LIST_INFO = {}  # CAS / use of compounds from imported lists (filled by resolve)

COLUMNS = ["ESI", "Compound", "Category/Use", "CAS No", "Chemical formula", "Molecular weight (g/mol)",
           "Monoisotopic mass", "Exact mass [M+H]+", "Exact mass [M-H]-", "Water solubility (mol/L)", "pKa",
           "Speciation (pH)", "Log Kow", "Log D (pH)", "Quantifier ion (m/z)", "Qualifier ion (m/z)"]
EXTRA = ["Fragment source", "pKa (acid)", "pKa (base)", "Neutral fraction", "[M+Na]+", "[M+NH4]+", "[M+HCOO]-",
         "M+1 (%)", "M+2 (%)", "Cl/Br", "RDBE", "H-bond donors", "H-bond acceptors", "TPSA (Å²)", "Rotatable bonds",
         "SMILES", "InChIKey", "Matched as", "Sources", "Source", "Source URL", "Accessed (UTC)", "Reference"]
DEFAULT_SHOW = COLUMNS + ["Reference"]


# ------------------------------------------------------------------------------------------------ name resolution
def cas_ok(cas):
    """True when a CAS number has a valid check digit."""
    d = str(cas).strip().replace("-", "")
    if not re.fullmatch(r"\d{5,10}", d):
        return False
    return sum(int(x) * (i + 1) for i, x in enumerate(reversed(d[:-1]))) % 10 == int(d[-1])


def _key(name):
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


def resolve(names, extra_lists=True):
    """Match names (or SMILES, or CAS numbers) to structures in the compound lists: exact name, an abbreviation in
    brackets (EE2), the CAS number, then a close spelling (amoxicilen → Amoxicillin). Returns a DataFrame Query, Name,
    SMILES, Formula, Matched as ('' = not found)."""
    from jilfema.ms import compounds as mc
    tables = [mc.load(db) for db in ((mc.installed() if extra_lists else []) + mc.builtin_lists())]
    provenance = {}
    meta = ('Source', 'Source URL', 'Accessed (UTC)', 'Reference')
    for t in tables:
        if any(col in t for col in meta):
            for record in t.reindex(columns=['Name', 'SMILES', *meta]).to_dict('records'):
                provenance.setdefault((record['Name'], record['SMILES']), {col: record[col] for col in meta})
    allc = pd.concat([t.reindex(columns=["Name", "SMILES", "Formula", "CAS", "Category"]) for t in tables],
                     ignore_index=True)
    allc = allc[allc["SMILES"].astype(str).str.len() > 0]
    LIST_INFO.clear()  # Rebuild from current lists; imported metadata takes priority over bundled examples.
    for n, cas, cat in allc[["Name", "CAS", "Category"]].itertuples(index=False):  # CAS / use from imported lists
        if n in INFO:
            continue
        old = LIST_INFO.get(n, ("", ""))
        cas = cas.strip() if isinstance(cas, str) and cas_ok(cas.strip()) else ""
        cat = cat.strip() if isinstance(cat, str) else ""
        LIST_INFO[n] = (old[0] or cas, old[1] or cat)
    allc = allc.drop_duplicates("Name")
    keys = {}
    for n, s, f, cas, cat in allc.itertuples(index=False):
        keys.setdefault(_key(n), (n, s, f))
        for ab in re.findall(r"\(([^)]+)\)", str(n)):  # abbreviations: "17α-Ethinylestradiol (EE2)"
            keys.setdefault(_key(ab), (n, s, f))
        keys.setdefault(_key(re.sub(r"\s*\([^)]*\)", "", str(n))), (n, s, f))
    for n, (cas, _) in LIST_INFO.items():  # find compounds of imported lists by CAS number too
        if cas and _key(n) in keys:
            keys.setdefault(_key(cas), keys[_key(n)])
    by_cas = {c: n for n, (c, _) in INFO.items()}
    rows = []
    for q in names:
        q = str(q).strip()
        if not q:
            continue
        hit, how = None, ""
        k = _key(q)
        if k in keys:
            hit, how = keys[k], "name"
        elif cas_ok(q) and q in by_cas and _key(by_cas[q]) in keys:
            hit, how = keys[_key(by_cas[q])], "CAS"
        else:
            smi = _as_smiles(q)
            if smi:
                hit, how = (q, smi, None), "SMILES"
            else:
                close = [c for c in difflib.get_close_matches(k, list(keys), n=3, cutoff=0.7)
                         if c[:1] == k[:1] and abs(len(c) - len(k)) <= 3]  # a typo, not another compound
                if close:
                    hit, how = keys[close[0]], f"closest spelling: {keys[close[0]][0]}"
        if hit:
            rows.append({"Query": q, "Name": hit[0] if how != "SMILES" else q, "SMILES": hit[1], "Formula": hit[2],
                         "Matched as": how})
        else:
            rows.append({"Query": q, "Name": q, "SMILES": "", "Formula": None, "Matched as": ""})
    result = pd.DataFrame(rows, columns=["Query", "Name", "SMILES", "Formula", "Matched as"])
    for col in ('Source', 'Source URL', 'Accessed (UTC)', 'Reference'):
        result[col] = [provenance.get((r['Name'], r['SMILES']), {}).get(col, '') for r in rows]
    return result


def _as_smiles(text):
    if not re.search(r"[=#()\[\]]|^[BCNOSPFIclbrnos0-9@+\-\\/]+$", text) or " " in text:
        return None
    try:
        from rdkit import Chem, RDLogger
        RDLogger.DisableLog("rdApp.*")
        m = Chem.MolFromSmiles(text)
        return Chem.MolToSmiles(m) if m is not None and m.GetNumAtoms() > 2 else None
    except ImportError:
        return None


# ------------------------------------------------------------------------------------------------ pKa estimates
# (SMARTS, kind, pKa, label); first matching rule wins per atom
_PKA_RULES = [
    ("[CX3](=O)[OX2H1]", "acid", None, "carboxylic acid"),
    ("c1nn[nH]n1", "acid", 4.9, "tetrazole"),
    ("[#16X4](=O)(=O)[NX3H1]-[c,n;r5,r6]", "acid", None, "sulfonamide N–H (N-aryl)"),
    ("[#16X4](=O)(=O)[NX3H2]", "acid", 10.1, "primary sulfonamide"),
    ("[OX2H1]-c", "acid", 10.0, "phenol"),
    ("[NX3H1](C(=O))C(=O)", "acid", 9.5, "imide"),
    ("[NX3;H2,H1,H0;+0;!$(N-[C,S,P]=[O,S,N]);!$(N-a);!$(N-[N,O]);!$(N-C=[C,N]);!$(N#*)][CX4]", "base", None,
     "aliphatic amine"),
    ("[NX3;H2,H1;+0;!$(N-[C,S,P]=[O,S]);!$(N(-a)-a)]-a", "base", 4.6, "aniline"),
    ("[nX2;r6;$(n(:c):c)]", "base", 5.2, "pyridine-type N"),
    ("[nX2;r5;$(n1:c:[nH]:c:c1),$(n1:c:n(C):c:c1),$(n1:c:n:c:c1)]", "base", 7.0, "imidazole"),
    ("[CX3;!$(C-N-C=O)](=[NX2;!$(N-C=O);!$(N-a)])[NX3;!$(N-C=O)]", "base", 11.0, "amidine"),
    ("[NX3][CX3](=[NX2])[NX3]", "base", 12.5, "guanidine"),
    ("[N+;!$(N-[O-]);!$(N=O)]", "cation", None, "permanent cation"),
]


def _mol(smiles):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(str(smiles))
    if m is None:
        raise ValueError(f"Unreadable structure: {smiles}")
    return m


def pka_sites(smiles):
    """Estimated pKa of the ionisable groups: list of (kind 'acid'/'base', pKa, group)."""
    from rdkit import Chem
    m = _mol(smiles)
    used, out = set(), []
    for sma, kind, pka, label in _PKA_RULES:
        patt = Chem.MolFromSmarts(sma)
        for match in m.GetSubstructMatches(patt):
            key_atom = match[1] if label in ("carboxylic acid", "primary sulfonamide", "sulfonamide N–H (N-aryl)") \
                else match[0]
            if key_atom in used:
                continue
            used.update(match if label in ("carboxylic acid", "tetrazole") else (key_atom,))
            p = pka
            a = m.GetAtomWithIdx(match[0])
            if label == "carboxylic acid":
                c = m.GetAtomWithIdx(match[0])
                nb = [x for x in c.GetNeighbors() if x.GetIdx() not in match]
                p = 4.0 if nb and nb[0].GetIsAromatic() else 4.4
                if nb and any(y.GetSymbol() == "N" for y in nb[0].GetNeighbors()):
                    p = 2.5  # α-amino / β-lactam acids are stronger
            elif label == "sulfonamide N–H (N-aryl)":
                ring = m.GetAtomWithIdx(match[-1])
                hetero = (ring.GetSymbol() != "C") or any(x.GetSymbol() in ("N", "O", "S") and x.GetIsAromatic()
                                                          for x in ring.GetNeighbors())
                p = 6.0 if hetero else 8.0  # N-heteroaryl sulfonamides (sulfa drugs) are much more acidic
            elif label == "aliphatic amine":
                h = a.GetTotalNumHs()
                p = {2: 10.0, 1: 10.3, 0: 9.5}.get(h, 9.8)
                near = [x for x in a.GetNeighbors()]
                if any(any(z.GetIsAromatic() for z in x.GetNeighbors()) for x in near):
                    p -= 0.7  # benzylic
                if any(any(z.GetSymbol() in ("O", "F") for z in x.GetNeighbors() if z.GetIdx() != a.GetIdx())
                       for x in near):
                    p -= 1.0  # β-oxygen / fluorine
            elif label == "imidazole" and _near_carbonyl(m, match[0]):
                continue  # xanthines (caffeine), imides: the ring N is practically not basic (pKa < 1)
            elif label == "permanent cation":
                out.append(("cation", np.nan, label))
                continue
            out.append((kind, round(float(p), 1), label))
    return out


def _near_carbonyl(m, idx, depth=3):
    """True when a C=O carbon lies within `depth` bonds of atom idx."""
    seen, frontier = {idx}, [idx]
    for _ in range(depth):
        nxt = []
        for i in frontier:
            for nb in m.GetAtomWithIdx(i).GetNeighbors():
                j = nb.GetIdx()
                if j in seen:
                    continue
                seen.add(j)
                nxt.append(j)
                if nb.GetSymbol() == "C" and any(b.GetBondTypeAsDouble() == 2 and b.GetOtherAtom(nb).GetSymbol() == "O"
                                                 for b in nb.GetBonds()):
                    return True
        frontier = nxt
    return False


def speciation(acids, bases, ph=PH_DEFAULT):
    """Fractions {neutral, anion, cation, zwitterion} from acid and base pKa values (independent sites)."""
    acids = [a for a in acids if a is not None and np.isfinite(a)]
    bases = [b for b in bases if b is not None and np.isfinite(b)]
    pa = [1 / (1 + 10 ** (a - ph)) for a in acids]  # probability each acid is deprotonated
    pb = [1 / (1 + 10 ** (ph - b)) for b in bases]  # probability each base is protonated
    fr = {"neutral": 0.0, "anion": 0.0, "cation": 0.0, "zwitterion": 0.0}
    na, nb = len(pa), len(pb)
    for amask in range(2 ** na):
        p_a = math.prod(pa[i] if amask >> i & 1 else 1 - pa[i] for i in range(na))
        q_neg = bin(amask).count("1")
        for bmask in range(2 ** nb):
            p = p_a * math.prod(pb[i] if bmask >> i & 1 else 1 - pb[i] for i in range(nb))
            q_pos = bin(bmask).count("1")
            k = "neutral" if q_neg == q_pos == 0 else "zwitterion" if q_neg and q_pos and q_neg == q_pos else \
                "anion" if q_neg > q_pos else "cation"
            fr[k] += p
    return fr


def speciation_text(fr):
    parts = [(v, k) for k, v in fr.items() if v >= 0.005]
    parts.sort(reverse=True)
    return ", ".join(f"{k} {100 * v:.0f} %" if v < 0.995 else f"{k} > 99 %" for v, k in parts)


def log_d(smiles, ph):
    """log D at a pH: Wildman–Crippen log Kow + log10 of the neutral fraction from the estimated pKa values."""
    from rdkit.Chem import Crippen
    m = _mol(smiles)
    sites = pka_sites(smiles)
    fr = speciation([p for k, p, _ in sites if k == "acid"],
                    [p for k, p, _ in sites if k == "base"] + ([99.0] if any(k == "cation" for k, _, _ in sites)
                                                               else []), ph)
    return float(Crippen.MolLogP(m) + math.log10(max(fr["neutral"], 1e-12)))


def esi_mode(sites):
    """Suggested ESI polarity: bases → +, acids (incl. phenols, sulfonamides) → −; strong acid + weak base → −."""
    acids = [p for k, p, _ in sites if k == "acid" and p < 11]
    bases = [p for k, p, _ in sites if k in ("base", "cation") and (not np.isfinite(p) or p > 3)]
    if acids and bases:
        return "−" if min(acids) < 5 and max(b if np.isfinite(b) else 99 for b in bases) < 6 else "+/−"
    if bases:
        return "+"
    if acids:
        return "−"
    return "+ (adducts)"


# ------------------------------------------------------------------------------------------------ fragments
# Typical LC-MS/MS transitions of the primary compounds in published methods (nominal m/z: polarity, precursor,
# quantifier, qualifier). Confirm on your instrument with a standard — collision energies and the most intense
# product ion differ between instruments.
LIT_MRM = {
    "17α-Ethinylestradiol (EE2)": ("−", 295.2, 145.1, 159.1), "17β-Estradiol (E2)": ("−", 271.2, 145.1, 183.1),
    "Azithromycin": ("+", 749.5, 591.4, 158.1), "Amoxicillin": ("+", 366.1, 349.1, 114.0),
    "Carbamazepine": ("+", 237.1, 194.1, 179.1), "Celecoxib": ("−", 380.1, 316.1, 276.1),
    "Citalopram": ("+", 325.2, 109.0, 262.1), "Clarithromycin": ("+", 748.5, 158.1, 590.4),
    "Diclofenac": ("+", 296.0, 250.0, 214.0), "Erythromycin": ("+", 734.5, 158.1, 576.4),
    "Flecainide": ("+", 415.1, 301.0, 398.1), "Fluoxetine": ("+", 310.1, 44.1, 148.1),
    "Furosemide": ("−", 329.0, 285.0, 205.0), "Ibuprofen": ("−", 205.1, 161.1, np.nan),
    "Naproxen": ("−", 229.1, 185.1, 170.1), "Oxycodone": ("+", 316.2, 298.1, 241.1),
    "Permethrin": ("+", 408.1, 183.1, 355.1), "Primidone": ("+", 219.1, 162.1, 91.1),
    "Sertraline": ("+", 306.1, 275.0, 159.0), "Sitagliptin": ("+", 408.1, 235.1, 174.1),
    "Spironolactone": ("+", 341.2, 107.1, 187.1), "Sulfamethoxazole": ("+", 254.1, 156.0, 108.0),
    "Temazepam": ("+", 301.1, 255.1, 283.1), "Oxazepam": ("+", 287.1, 241.0, 269.0),
    "Venlafaxine": ("+", 278.2, 58.1, 121.1), "Irbesartan": ("+", 429.2, 207.1, 195.1),
}
LIT_NOTES = {"Permethrin": "precursor [M+NH4]+", "Spironolactone": "precursor [M+H−CH3COSH]+ (in-source)"}

# neutral losses typical of ESI-MS/MS of even-electron ions, with the group that makes them possible
_LOSSES = [("H2O", "[OX2H1][CX4,c]"), ("NH3", "[NX3H2][CX4]"), ("CO2", "[CX3](=O)[OX2H1]"),
           ("HNCO", "[NX3H2]C(=O)N"), ("CH3OH", "[OX2]([CH3])[#6]"), ("HCl", "Cl"), ("HF", "F"),
           ("C2H7N", "[NX3]([CH3])([CH3])[CX4]"), ("CH5N", "[NX3H1]([CH3])[CX4]"), ("CO", "[#6]C(=O)[#6,#7,#8]"),
           ("C2H4O2", "[CX3](=O)[OX2H1]"), ("SO2", "S(=O)(=O)")]
def fragments_for(name, smiles, precursor_mz, polarity=1, libraries=None):
    """(quantifier m/z, qualifier m/z, source): the two most intense fragments of a library spectrum of the
    compound (precursor within 10 ppm and the same name or structure), else the two largest predicted fragments."""
    from jilfema.ms import library as L
    names = libraries if libraries is not None else list(L.installed())
    want = _key(re.sub(r"\s*\([^)]*\)", "", name))
    for lib in names:
        try:
            li = L.Library(lib)
        except Exception:  # noqa: BLE001 - a damaged library should not stop the table
            continue
        for i in li.candidates(precursor_mz, precursor_mz * 10e-6, polarity):
            meta = li.meta[i] if i < len(li.meta) else {}
            nm = _key(meta.get("name", meta.get("NAME", "")))
            if want and want not in nm and nm not in want:
                continue
            mz, it = li.peaks(i)
            keep = mz < precursor_mz - 0.5
            if keep.sum() < 2:
                continue
            o = np.argsort(it[keep])[::-1]
            top = mz[keep][o][:2]
            return round(float(top[0]), 4), round(float(top[1]), 4), f"library: {lib}"
    if name in LIT_MRM:
        pol, prec, q, ql = LIT_MRM[name]
        note = LIT_NOTES.get(name, "")
        return q, ql, f"literature MRM {prec:g} → {q:g}" + (f"/{ql:g}" if np.isfinite(ql) else "") + \
            f" (ESI{pol}{', ' + note if note else ''}; nominal, confirm with a standard)"
    q, ql, how = predicted_fragments(smiles, polarity)
    return q, ql, f"predicted ({how}; confirm with a standard)"


def predicted_fragments(smiles, polarity=1):
    """Two candidate product ions: the precursor minus typical neutral losses of the groups present (H2O, NH3, CO2,
    HNCO, CH3OH, HCl, HF, amines, CO …), lightest loss first. Returns (m/z, m/z, description)."""
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors
    m = _mol(smiles)
    comp = chem.parse_formula(rdMolDescriptors.CalcMolFormula(m).replace("+", "").replace("-", ""))
    ion = chem.ADDUCTS["[M+H]+" if polarity > 0 else "[M-H]-"]
    prec = ion.mz(chem.monoisotopic_mass(comp))
    cands = []
    for loss, sma in _LOSSES:
        if not m.HasSubstructMatch(Chem.MolFromSmarts(sma)):
            continue
        if polarity < 0 and loss in ("NH3", "C2H7N", "CH5N", "HNCO"):
            continue
        if polarity > 0 and loss in ("C2H4O2",):
            continue
        lm = chem.monoisotopic_mass(chem.parse_formula(loss))
        cands.append((lm, round(prec - lm, 4), loss))
    cands.sort()
    if not cands:
        return np.nan, np.nan, "no typical neutral loss"
    q = cands[0]
    ql = cands[1] if len(cands) > 1 else (np.nan, np.nan, "")
    return q[1], ql[1], f"−{q[2]}" + (f", −{ql[2]}" if ql[2] else "")


# ------------------------------------------------------------------------------------------------ the table
def properties(name, smiles, ph=PH_DEFAULT, libraries=None, info=None):
    """One row of the property table."""
    from rdkit.Chem import Crippen, Descriptors, Lipinski, rdMolDescriptors
    m = _mol(smiles)
    comp = chem.parse_formula(rdMolDescriptors.CalcMolFormula(m).replace("+", "").replace("-", ""))
    mono = chem.monoisotopic_mass(comp)
    mw = Descriptors.MolWt(m)
    logp = Crippen.MolLogP(m)
    rb = Lipinski.NumRotatableBonds(m)
    heavy = m.GetNumHeavyAtoms()
    arom = sum(1 for a in m.GetAtoms() if a.GetIsAromatic()) / heavy if heavy else 0.0
    log_s = 0.16 - 0.63 * logp - 0.0062 * mw + 0.066 * rb - 0.74 * arom
    sites = pka_sites(smiles)
    acids = [p for k, p, _ in sites if k == "acid"]
    bases = [p for k, p, _ in sites if k == "base"]
    pos = chem.ADDUCTS
    mh, mmh = pos["[M+H]+"].mz(mono), pos["[M-H]-"].mz(mono)
    mode = LIT_MRM[name][0] if name in LIT_MRM else esi_mode(sites)
    pol = -1 if mode == "−" else 1
    q1, q2, src = fragments_for(name, smiles, mh if pol > 0 else mmh, pol, libraries)
    iso = chem.isotope_pattern(pos["[M+H]+"].ion_formula(comp), 1, 0.01)
    rel = {round(mz - iso[0][0]): r for mz, r in iso}
    cas, use = (info or INFO).get(name) or LIST_INFO.get(name, ("", ""))
    row = {"ESI": mode, "Compound": name, "Category/Use": use, "CAS No": cas,
           "Chemical formula": chem.format_formula(comp), "Molecular weight (g/mol)": round(mw, 2),
           "Monoisotopic mass": round(mono, 4), "Exact mass [M+H]+": round(mh, 4), "Exact mass [M-H]-": round(mmh, 4),
           "Water solubility (mol/L)": float(f"{10 ** log_s:.3g}"), "pKa (acid)": min(acids) if acids else np.nan,
           "pKa (base)": max(bases) if bases else np.nan, "Log Kow": round(logp, 2),
           "Quantifier ion (m/z)": q1, "Qualifier ion (m/z)": q2, "Fragment source": src,
           "[M+Na]+": round(pos["[M+Na]+"].mz(mono), 4), "[M+NH4]+": round(pos["[M+NH4]+"].mz(mono), 4),
           "[M+HCOO]-": round(pos["[M+HCOO]-"].mz(mono), 4), "M+1 (%)": round(rel.get(1, 0.0), 1),
           "M+2 (%)": round(rel.get(2, 0.0), 1),
           "Cl/Br": " ".join(f"{e}{comp[e]}" for e in ("Cl", "Br") if comp.get(e)),
           "RDBE": chem.rdbe(comp), "H-bond donors": Lipinski.NumHDonors(m), "H-bond acceptors": Lipinski.NumHAcceptors(m),
           "TPSA (Å²)": round(rdMolDescriptors.CalcTPSA(m), 1), "Rotatable bonds": rb, "SMILES": smiles,
           "InChIKey": _inchikey(m), "_sites": sites,
           "Sources": "masses: exact; log Kow: Wildman–Crippen; solubility: ESOL; pKa: group estimate"}
    return finish(row, ph)


def _inchikey(m):
    try:
        from rdkit import Chem
        return Chem.MolToInchiKey(m)
    except Exception:  # noqa: BLE001
        return ""


def finish(row, ph=PH_DEFAULT):
    """pKa text, speciation, neutral fraction and log D from the (possibly edited) pKa and log Kow."""
    acids = [row.get("pKa (acid)")]
    bases = [row.get("pKa (base)")]
    sites = row.get("_sites") or []
    # all estimated sites unless the user typed a value for the strongest one
    est_a = sorted(p for k, p, _ in sites if k == "acid")
    est_b = sorted((p for k, p, _ in sites if k == "base"), reverse=True)
    if est_a and np.isfinite(_f(row.get("pKa (acid)"))) and _f(row["pKa (acid)"]) != est_a[0]:
        est_a = [_f(row["pKa (acid)"])] + est_a[1:]
    if est_b and np.isfinite(_f(row.get("pKa (base)"))) and _f(row["pKa (base)"]) != est_b[0]:
        est_b = [_f(row["pKa (base)"])] + est_b[1:]
    if not est_a and np.isfinite(_f(acids[0])):
        est_a = [_f(acids[0])]
    if not est_b and np.isfinite(_f(bases[0])):
        est_b = [_f(bases[0])]
    perm = any(k == "cation" for k, _, _ in sites)
    fr = speciation(est_a, est_b + ([99.0] if perm else []), ph)
    row["pKa"] = "; ".join([f"{p:.1f} (acid)" for p in est_a] + [f"{p:.1f} (base)" for p in est_b]) or "none"
    row["Speciation (pH)"] = speciation_text(fr)
    row["Neutral fraction"] = round(fr["neutral"], 4)
    lk = _f(row.get("Log Kow"))
    row["Log D (pH)"] = round(lk + math.log10(fr["neutral"]), 2) if fr["neutral"] > 0 and np.isfinite(lk) else np.nan
    return row


def _f(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return np.nan


def table(names_or_frame, ph=PH_DEFAULT, libraries=None, progress=None):
    """Property table for a list of names (or a resolve() frame). Returns (table, not found)."""
    res = names_or_frame if isinstance(names_or_frame, pd.DataFrame) else resolve(names_or_frame)
    rows, missing = [], []
    for k, r in enumerate(res.itertuples(index=False)):
        if progress:
            progress((k + 1) / max(len(res), 1), r.Name)
        if not r.SMILES:
            missing.append(r.Query)
            continue
        try:
            row = properties(r.Name, r.SMILES, ph, libraries)
        except Exception as e:  # noqa: BLE001 - one bad structure should not stop the table
            missing.append(f"{r.Query} ({e})")
            continue
        row["Matched as"] = r._4 if r._4 not in ("name",) else ""
        if str(r._4).startswith("PubChem CID "):
            row["Sources"] = str(row.get("Sources", "")) + "; structure identity: " + str(r._4)
        for col in ('Source', 'Source URL', 'Accessed (UTC)', 'Reference'):
            if col in res:
                row[col] = res.iloc[k].get(col, '')
        for col, target in [('Category', 'Category/Use'), ('CAS', 'CAS No')]:
            value = res.iloc[k].get(col, '')
            if pd.notna(value) and str(value).strip():
                row[target] = str(value)
        if row.get('Reference') and pd.notna(row['Reference']):
            row['Sources'] = str(row.get('Sources', '')) + '; structure identity: ' + str(row['Reference'])
        rows.append(row)
    return pd.DataFrame(rows), missing


def enrich_online(t, ph=PH_DEFAULT, fragments=True, opener=None, progress=None):
    """Complete a property table from the internet for any compound (as R's webchem): CAS, category / use, measured
    pKa, log Kow and water solubility from PubChem, and quantifier / qualifier ions from MassBank MS2 spectra where
    only predicted ions were available. Measured values replace the estimates (the Sources column says where each
    came from). Returns (table, messages). Needs online look-ups switched on; only names, InChIKeys and formulas are
    sent."""
    from jilfema import online
    t = t.copy()
    msgs = []
    for k, (i, r) in enumerate(t.iterrows()):
        name = str(r["Compound"]).split(" (")[0]
        if progress:
            progress((k + 1) / max(len(t), 1), name)
        try:
            d = online.pubchem_details(name=name, mw=r.get("Molecular weight (g/mol)"), opener=opener)
            if not d and r.get("InChIKey"):
                d = online.pubchem_details(inchikey=r["InChIKey"], mw=r.get("Molecular weight (g/mol)"), opener=opener)
        except Exception as e:  # noqa: BLE001 - one failure does not stop the others
            msgs.append(f"{name}: PubChem — {e}")
            d = {}
        src = [str(r.get("Sources", ""))]
        if d:
            from datetime import datetime, timezone
            accessed = datetime.now(timezone.utc).isoformat(timespec='seconds')
            link = d.get('Link') or f"https://pubchem.ncbi.nlm.nih.gov/compound/{d['CID']}"
            reference = f"PubChem, CID {d['CID']}. {link}. Accessed {accessed}."
            src.append('Property data: ' + reference)
            for col, value in {'Source': 'PubChem', 'Source URL': link,
                               'Accessed (UTC)': accessed, 'Reference': reference}.items():
                if col not in t:
                    t[col] = ''
                old = t.at[i, col]
                if pd.isna(old) or not str(old).strip():
                    t.at[i, col] = value
            src.append(f"PubChem CID {d['CID']}")
            if d.get("CAS") and not str(r.get("CAS No") or "").strip():
                t.at[i, "CAS No"] = d["CAS"]
            if d.get("Category/Use") and not str(r.get("Category/Use") or "").strip():
                t.at[i, "Category/Use"] = d["Category/Use"]
            pk = d.get("pKa values") or []
            if pk:
                sites = r.get("_sites") or []
                has_a = any(s[0] == "acid" for s in sites)
                has_b = any(s[0] == "base" for s in sites)
                if has_a or not has_b:
                    t.at[i, "pKa (acid)"] = min(pk)
                if has_b and (len(pk) > 1 or not has_a):
                    t.at[i, "pKa (base)"] = max(pk)
                src.append("pKa: PubChem (measured)")
            if d.get("Log Kow") is not None:
                t.at[i, "Log Kow"] = d["Log Kow"]
                src.append("log Kow: PubChem (measured)")
            if d.get("Water solubility (mol/L)") is not None:
                t.at[i, "Water solubility (mol/L)"] = float(f"{d['Water solubility (mol/L)']:.3g}")
                src.append("solubility: PubChem (measured)")
        if fragments and str(r.get("Fragment source", "")).startswith("predicted"):
            mode = str(r.get("ESI", "+"))
            neg = mode.startswith("−")
            prec = r["Exact mass [M-H]-"] if neg else r["Exact mass [M+H]+"]
            try:
                fr = online.massbank_fragments(r["Chemical formula"], prec, "NEGATIVE" if neg else "POSITIVE",
                                               name=name, opener=opener)
            except Exception as e:  # noqa: BLE001
                msgs.append(f"{name}: MassBank — {e}")
                fr = None
            if fr:
                t.at[i, "Quantifier ion (m/z)"], t.at[i, "Qualifier ion (m/z)"] = fr[0], fr[1]
                t.at[i, "Fragment source"] = f"MassBank {fr[2]} (two most intense fragments)"
        text = "; ".join(x for x in src if x)
        for est, meas in (("log Kow: Wildman–Crippen", "log Kow: PubChem (measured)"),
                          ("solubility: ESOL", "solubility: PubChem (measured)"),
                          ("pKa: group estimate", "pKa: PubChem (measured)")):
            if meas in text:  # the estimate was replaced: name only the source actually used
                text = text.replace(est + "; ", "").replace("; " + meas, "").replace(est, meas)
                text = text if meas in text else text + "; " + meas
        t.at[i, "Sources"] = text
    rows = [finish(dict(r), ph) for _, r in t.iterrows()]
    return pd.DataFrame(rows, columns=t.columns), msgs
