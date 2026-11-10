"""In-silico fragmentation of candidate structures (MetFrag-style, Wolf et al. 2010; Ruttkies et al. 2016).

A candidate structure (SMILES) is cut at one or two bonds (ring bonds need two cuts); every connected piece is a
possible fragment. Its m/z is the piece's mass with its own hydrogens, plus a proton (positive) or minus a proton
(negative), allowing hydrogen shifts of up to ±1 H per broken bond, as MetFrag does. Observed MS/MS peaks matched by a
fragment explain the structure; the score is the explained share of the square-root intensity, with a small penalty
for fragments that need two cuts. Needs RDKit (free, BSD licence); without it this step is skipped.
"""

from itertools import combinations

import numpy as np

from jilfema.ms import chem

H = chem.mono("H")


def available():
    try:
        import rdkit  # noqa: F401
        return True
    except ImportError:
        return False


def _mol(smiles):
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ValueError(f"Cannot read SMILES: {smiles}")
    return m


def formula_of(smiles):
    """Neutral molecular formula (dict) of a SMILES, charges ignored."""
    m = _mol(smiles)
    comp = {}
    for a in m.GetAtoms():
        comp[a.GetSymbol()] = comp.get(a.GetSymbol(), 0) + 1
        if a.GetTotalNumHs():
            comp["H"] = comp.get("H", 0) + a.GetTotalNumHs()
    return comp


def fragments(smiles, max_breaks=2, max_bonds=90):
    """Fragments of a structure: list of (atom indices, neutral mass, formula dict, bonds broken)."""
    m = _mol(smiles)
    n = m.GetNumAtoms()
    amass = np.array([chem.mono(a.GetSymbol()) + a.GetTotalNumHs() * H for a in m.GetAtoms()])
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    nh = [a.GetTotalNumHs() for a in m.GetAtoms()]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]
    if len(bonds) > max_bonds:
        max_breaks = 1
    found = {}

    def components(skip):
        parent = list(range(n))

        def root(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i
        for k, (i, j) in enumerate(bonds):
            if k in skip:
                continue
            ri, rj = root(i), root(j)
            if ri != rj:
                parent[ri] = rj
        groups = {}
        for i in range(n):
            groups.setdefault(root(i), []).append(i)
        return list(groups.values())

    for nb in range(1, max_breaks + 1):
        for skip in combinations(range(len(bonds)), nb):
            comps = components(set(skip))
            if len(comps) < 2:
                continue
            for c in comps:
                key = frozenset(c)
                if key not in found or found[key] > nb:
                    found[key] = nb
    out = [(tuple(range(n)), float(amass.sum()), None, 0)]
    for atoms, nb in found.items():
        comp = {}
        for i in atoms:
            comp[sym[i]] = comp.get(sym[i], 0) + 1
            if nh[i]:
                comp["H"] = comp.get("H", 0) + nh[i]
        out.append((tuple(sorted(atoms)), float(amass[list(atoms)].sum()), comp, nb))
    return out


def score(smiles, frag_mz, frag_int, precursor_mz, polarity=1, tol=10.0, unit="ppm", max_breaks=2):
    """Explained share (0–1) of the MS/MS peaks and per-peak annotations [(m/z, fragment formula, fragment SMILES,
    bonds broken, H shift, error mDa)]."""
    from rdkit import Chem
    frs = fragments(smiles, max_breaks)
    mol = _mol(smiles)
    ion = chem.PROTON if polarity > 0 else -chem.PROTON
    masses, info = [], []
    for k, (atoms, mass, comp, nb) in enumerate(frs):
        for j in range(-max(nb, 0), max(nb, 0) + 1):
            masses.append(mass + j * H + ion)
            info.append((k, j))
    masses = np.array(masses)
    o = np.argsort(masses)
    masses = masses[o]
    info = [info[i] for i in o]
    frag_mz, frag_int = np.asarray(frag_mz, float), np.asarray(frag_int, float)
    if not len(frag_mz):
        return np.nan, []
    w = np.sqrt(frag_int / frag_int.max())
    got, tot, ann = 0.0, 0.0, []
    for mz, wi in zip(frag_mz, w):
        if mz > precursor_mz - 0.5:
            continue
        tot += wi
        t = chem.tol_da(mz, tol, unit) + 0.001
        lo, hi = np.searchsorted(masses, [mz - t, mz + t])
        if hi <= lo:
            continue
        best = min(range(lo, hi), key=lambda q: (frs[info[q][0]][3], abs(info[q][1]), abs(masses[q] - mz)))
        k, j = info[best]
        atoms, _, comp, nb = frs[k]
        got += wi * (1.0 if nb <= 1 else 0.8)
        try:
            fsmi = Chem.MolFragmentToSmiles(mol, atomsToUse=list(atoms))
        except Exception:  # noqa: BLE001 - drawing only
            fsmi = ""
        ann.append((float(mz), chem.format_formula(comp) if comp else "M", fsmi, nb, j, (mz - masses[best]) * 1000))
    return (got / tot if tot else np.nan), ann


def svg(smiles, width=320, height=220, highlight=None):
    """SVG drawing of a structure (optionally highlighting atoms)."""
    from rdkit.Chem.Draw import rdMolDraw2D
    m = _mol(smiles)
    d = rdMolDraw2D.MolDraw2DSVG(width, height)
    d.DrawMolecule(m, highlightAtoms=list(highlight or []))
    d.FinishDrawing()
    return d.GetDrawingText()
