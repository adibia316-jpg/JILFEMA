"""Prediction of transformation products (TPs) and metabolites of a parent compound from its structure.

JILFEMA's own rule set: reaction rules written as RDKit reaction SMARTS, applied generation after generation to build
a pathway tree. The reactions are the well-established ones used by rule-based predictors:
- SyGMa (Ridder & Wagener 2008, ChemMedChem 3:821): phase I and phase II metabolism rules with empirical scores
- enviPath / EAWAG-BBD Pathway Prediction System (Wicker et al. 2016, Nucleic Acids Res 44:D502; Ellis et al.
  2006): microbial biodegradation rules with relative likelihoods
- BioTransformer (Djoumbou-Feunang et al. 2019, J Cheminform 11:2): human, gut and environmental metabolism
- hydrolysis and dehalogenation of pesticides and pharmaceuticals (Escher & Fenner 2011, Environ Sci Technol 45:3835)

Each rule has a prior likelihood (0–1: how often the reaction is reported when the group is present, judged from
the literature above). The likelihood of a TP is the product of the priors along its path; within a generation the
TPs are ranked by it. These are expert priors, not fitted probabilities: use them to prioritise suspects, and confirm
TPs by MS/MS and reference standards.
Without a structure, formula mode applies the mass changes of the same reactions (chem.TRANSFORMATIONS).
"""

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from jilfema.ms import chem

SCENARIOS = {
    "Metabolism (human / animal, phase I + II)": "metabolism",
    "Environmental biodegradation (microbial, e.g. activated sludge, soil)": "biodegradation",
    "Abiotic hydrolysis and reductive dehalogenation": "hydrolysis",
}
M, B, H = "metabolism", "biodegradation", "hydrolysis"


@dataclass
class Rule:
    name: str
    smarts: str
    prior: float
    scenarios: tuple
    phase: str = "I"
    _rxn: object = field(default=None, repr=False)

    @property
    def rxn(self):
        if self._rxn is None:
            from rdkit.Chem import AllChem
            self._rxn = AllChem.ReactionFromSmarts(self.smarts)
        return self._rxn


RULES = [
    # oxidations (phase I, CYP450 / microbial monooxygenases)
    Rule("Aromatic hydroxylation", "[c;H1:1]>>[c:1][OH]", 0.45, (M, B)),
    Rule("Benzylic hydroxylation", "[CX4;H1,H2,H3;$(C-c);!$(C-[!#6;!#1]):1]>>[C:1][OH]", 0.45, (M, B)),
    Rule("Aliphatic hydroxylation", "[CX4;H2,H3;!$(C-[!#6;!#1]);!$(C-c);!$(C-C=O):1]>>[C:1][OH]", 0.3, (M, B)),
    Rule("N-demethylation", "[N,n;!$([N,n]-C=O)$([N,n]-[CH3]):1]-[CH3]>>[*:1]", 0.7, (M, B)),
    Rule("N-demethylation (amide / urea / imide N)", "[N,n;$([N,n]-C=O):1]-[CH3]>>[*:1]", 0.55, (M, B)),
    Rule("N-deethylation", "[N,n:1]-[CH2]-[CH3]>>[*:1]", 0.6, (M, B)),
    Rule("N-deisopropylation", "[N,n:1]-[CH1](-[CH3])-[CH3]>>[*:1]", 0.55, (M, B)),
    Rule("O-demethylation", "[c,C:1]-[OX2]-[CH3]>>[*:1][OH]", 0.65, (M, B)),
    Rule("N-oxidation (tertiary amine)", "[NX3;H0;+0;!$(N-[a]);!$(N-C=[O,N,S]);!$(N-[!#6]):1]>>[N+:1][O-]", 0.4, (M,)),
    Rule("S-oxidation (sulfide → sulfoxide)", "[SX2;$(S([#6])[#6]):1]>>[S:1]=O", 0.6, (M, B)),
    Rule("S-oxidation (sulfoxide → sulfone)", "[SX3;$(S(=O)([#6])[#6]):1]=[O:2]>>[S:1](=[O:2])=O", 0.4, (M, B)),
    Rule("Epoxidation (C=C)", "[C;!$(C=O):1]=[C;!$(C=O):2]>>[C:1]1O[C:2]1", 0.5, (M,)),
    Rule("Epoxide hydrolysis → diol", "[C:1]1O[C:2]1>>[C:1]([OH])[C:2][OH]", 0.6, (M, B, H)),
    Rule("Primary alcohol → aldehyde", "[CX4;H2:1]-[OH:2]>>[C:1]=[O:2]", 0.3, (M, B)),
    Rule("Aldehyde → carboxylic acid", "[CX3;H1:1](=[O:2])[#6:3]>>[C:1](=[O:2])([OH])[#6:3]", 0.7, (M, B)),
    Rule("Secondary alcohol → ketone", "[CX4;H1:1]([#6:3])([#6:4])-[OH:2]>>[C:1]([#6:3])([#6:4])=[O:2]", 0.4, (M, B)),
    Rule("Methyl (aryl) → carboxylic acid", "[c:1]-[CH3]>>[c:1]C(=O)[OH]", 0.25, (B,)),
    # hydrolyses (enzymatic and abiotic)
    Rule("Ester hydrolysis", "[#6:1][CX3:2](=[O:3])[OX2:4][#6:5]>>[#6:1][C:2](=[O:3])[OH].[OH:4][#6:5]", 0.8, (M, B, H)),
    Rule("Amide hydrolysis", "[#6:1][CX3:2](=[O:3])[NX3;!$(N(C=O)C=O):4]>>[#6:1][C:2](=[O:3])[OH].[N:4]", 0.4, (M, B, H)),
    Rule("Carbamate / urea hydrolysis", "[NX3:1][CX3](=O)[O,N:2]>>[N:1].[*:2]", 0.3, (M, B, H)),
    Rule("Sulfonamide S–N cleavage", "[c:1][SX4:2](=[O:3])(=[O:4])[NX3:5]>>[c:1][S:2](=[O:3])(=[O:4])[OH].[N:5]", 0.25, (M, B, H)),
    # dehalogenation, reductions, others
    Rule("Hydrolytic dechlorination (s-triazine / azine C–Cl → C–OH)", "[c;$(c(:n):n):1]-[Cl]>>[c:1][OH]", 0.6, (M, B, H)),
    Rule("Hydrolytic dehalogenation (aliphatic C–X → C–OH)", "[CX4:1]-[Cl,Br,I]>>[C:1][OH]", 0.4, (M, B, H)),
    Rule("Reductive dehalogenation (aliphatic)", "[CX4:1]-[Cl,Br,I]>>[C:1]", 0.3, (B, H)),
    Rule("Reductive dehalogenation (aromatic)", "[c:1]-[Cl,Br,I]>>[c:1]", 0.2, (B, H)),
    Rule("Nitro reduction → amine", "[c,C:1]-[N+](=O)[O-]>>[*:1]N", 0.5, (M, B)),
    Rule("Nitro-imine reduction (neonicotinoids: =N–NO2 → =N–H)", "[N:1]-[N+](=O)[O-]>>[N:1]", 0.4, (M, B)),
    Rule("Decarboxylation", "[#6:1]-C(=O)[OH]>>[#6:1]", 0.2, (B,)),
    # phase II conjugations
    Rule("O-glucuronidation", "[#6:1]-[OX2H1:2]>>[#6:1][O:2]C1OC(C(=O)O)C(O)C(O)C1O", 0.5, (M,), "II"),
    Rule("O-sulfation (phenol)", "[c:1]-[OX2H1:2]>>[c:1][O:2]S(=O)(=O)O", 0.4, (M,), "II"),
    Rule("N-acetylation (aromatic amine)", "[c:1]-[NX3H2:2]>>[c:1][N:2]C(C)=O", 0.5, (M, B), "II"),
    Rule("Glycine conjugation (carboxylic acid)", "[c:1]-C(=O)[OH]>>[c:1]C(=O)NCC(=O)O", 0.25, (M,), "II"),
]


def available():
    try:
        import rdkit  # noqa: F401
        return True
    except ImportError:
        return False


def _mol(smiles):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    if not isinstance(smiles, str):
        raise ValueError("Supply a SMILES text string for the TP parent.")
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise ValueError(f"Cannot read the structure (SMILES): {smiles}")
    return m


def canonical(smiles):
    from rdkit import Chem
    return Chem.MolToSmiles(_mol(smiles))


def _neutral_structure(smiles):
    from rdkit import Chem
    initial = _mol(smiles)
    if len(Chem.GetMolFrags(initial)) != 1:
        raise ValueError("TP structure prediction requires one connected molecule. Remove counterions/solvates explicitly and verify the parent identity.")
    if any(atom.GetIsotope() for atom in initial.GetAtoms()):
        raise ValueError("Isotope-labelled TP parents require isotope-aware mass mapping, which this rule workflow does not provide. Use an unlabelled parent only for exploratory prediction.")
    if any(atom.GetNumRadicalElectrons() for atom in initial.GetAtoms()):
        raise ValueError("This TP workflow requires a closed-shell parent, not a radical intermediate.")
    if Chem.GetFormalCharge(initial) != 0:
        raise ValueError("This TP/adduct workflow assumes a neutral parent structure. Charged structures require charge-aware ion handling; use a neutral form only when chemically valid. Permanent ions are not supported here.")
    return initial


def _formula(mol):
    comp = {}
    for a in mol.GetAtoms():
        comp[a.GetSymbol()] = comp.get(a.GetSymbol(), 0) + 1
        if a.GetTotalNumHs():
            comp["H"] = comp.get("H", 0) + a.GetTotalNumHs()
    return comp


def apply_rule(rule, smiles, min_heavy=4):
    """Canonical SMILES of the products of one rule on one structure (all sites, deduplicated)."""
    from rdkit import Chem
    mol = _mol(smiles)
    out = set()
    for prods in rule.rxn.RunReactants((mol,), maxProducts=200):
        for p in prods:
            try:
                p = Chem.RWMol(p)
                for a in p.GetAtoms():  # aromatic N that lost a substituent (e.g. N-demethylated xanthines) takes an H
                    if a.GetIsAromatic() and a.GetSymbol() == "N" and a.GetDegree() == 2 and a.HasProp("old_mapno") \
                            and a.GetFormalCharge() == 0:
                        ref = mol.GetAtomWithIdx(a.GetIntProp("react_atom_idx"))
                        if ref.GetDegree() == 3:
                            a.SetNumExplicitHs(1)
                Chem.SanitizeMol(p)
                if Chem.GetFormalCharge(p) != 0 or any(atom.GetNumRadicalElectrons() for atom in p.GetAtoms()):
                    continue  # this neutral, closed-shell adduct workflow cannot represent these ions/intermediates
                smi = Chem.MolToSmiles(p)
                if Chem.MolFromSmiles(smi) is None:
                    continue
                if p.GetNumHeavyAtoms() >= min_heavy and smi != Chem.MolToSmiles(mol):
                    out.add(smi)
            except Exception:  # noqa: BLE001 - impossible product (valence), skip
                continue
    return sorted(out)


@dataclass
class Pathway:
    nodes: pd.DataFrame
    edges: pd.DataFrame


def predict(smiles, scenario="metabolism", generations=2, max_per_generation=30, min_likelihood=0.01,
            known=None, adducts=("[M+H]+", "[M-H]-"), collapse_isomers=True):
    """Pathway tree of TPs. known: DataFrame with Name and SMILES to name known TPs. collapse_isomers: when one
    reaction gives several positional isomers (e.g. hydroxylation at different ring positions), keep one
    representative (plus any known TP) and count the others. Returns Pathway."""
    from rdkit import Chem
    _neutral_structure(smiles)
    if scenario not in (M, B, H):
        raise ValueError("Choose a supported transformation scenario.")
    if not isinstance(generations, (int, np.integer)) or not 0 <= generations <= 5:
        raise ValueError("Use an integer generation count between 0 and 5.")
    if not isinstance(max_per_generation, (int, np.integer)) or max_per_generation < 1 or not 0 <= min_likelihood <= 1:
        raise ValueError("Use a positive candidate limit and a rule-score threshold between 0 and 1.")
    if any(a not in chem.ADDUCTS for a in adducts):
        raise ValueError("Choose a supported adduct.")
    root = canonical(smiles)
    rules = [r for r in RULES if scenario in r.scenarios]
    names = {}
    if known is not None and len(known):
        for n, s in zip(known["Name"], known["SMILES"]):
            if isinstance(s, str) and s:
                try:
                    names.setdefault(canonical(s), n)
                except ValueError:
                    pass
    nodes = {root: {"generation": 0, "likelihood": 1.0, "isomers": 1}}
    iso_count = {}
    terminal = set()  # conjugates (phase II products) are excreted: not transformed further
    edges = []
    frontier = [root]
    for g in range(1, generations + 1):
        new = {}
        for parent in frontier:
            pl = nodes[parent]["likelihood"]
            for rule in rules:
                products = apply_rule(rule, parent)
                if collapse_isomers and len(products) > 1:
                    groups = {}
                    for c in products:
                        groups.setdefault(chem.format_formula(_formula(Chem.MolFromSmiles(c))), []).append(c)
                    products = []
                    for grp in groups.values():
                        named = [c for c in grp if c in names]
                        keep_c = named or grp[:1]
                        products += keep_c
                        if len(grp) > len(keep_c):
                            for c in keep_c:
                                iso_count[c] = max(iso_count.get(c, 1), len(grp) - len(named) if not named else 1)
                            if not named:
                                iso_count[keep_c[0]] = len(grp)
                for child in products:
                    lk = pl * rule.prior
                    if lk < min_likelihood:
                        continue
                    edges.append((parent, child, rule.name, rule.prior, rule.phase))
                    if rule.phase == "II":
                        terminal.add(child)
                    if child in nodes:
                        nodes[child]["likelihood"] = max(nodes[child]["likelihood"], lk)
                    else:
                        new[child] = max(new.get(child, 0), lk)
        keep = sorted(new, key=new.get, reverse=True)[:max_per_generation]
        for c in keep:
            nodes[c] = {"generation": g, "likelihood": new[c], "isomers": iso_count.get(c, 1)}
        frontier = [c for c in keep if c not in terminal]
    edges = [e for e in edges if e[0] in nodes and e[1] in nodes
             and nodes[e[1]]["generation"] > nodes[e[0]]["generation"]]
    rows = []
    for smi, d in nodes.items():
        mol = Chem.MolFromSmiles(smi)
        comp = _formula(mol)
        mass = chem.monoisotopic_mass(comp)
        rows.append({"SMILES": smi, "Generation": d["generation"], "Likelihood": d["likelihood"],
                     "Formula": chem.format_formula(comp), "Monoisotopic mass": mass,
                     **{f"{a} m/z": chem.ADDUCTS[a].mz(mass) for a in adducts},
                     "Known as": names.get(smi, ""), "Positional isomers": d.get("isomers", 1)})
    nd = pd.DataFrame(rows).sort_values(["Generation", "Likelihood"], ascending=[True, False]).reset_index(drop=True)
    ids, used = [], {}
    for g, m in zip(nd["Generation"], nd["Monoisotopic mass"]):
        base = "Parent" if g == 0 else f"TP{int(round(m))}"
        used[base] = used.get(base, 0) + 1
        ids.append(base)
    counts = pd.Series(ids).value_counts()
    seen = {}
    for i, b in enumerate(ids):
        if counts[b] > 1 and b != "Parent":
            seen[b] = seen.get(b, 0) + 1
            ids[i] = f"{b}{chr(96 + seen[b]) if seen[b] <= 26 else seen[b]}"
    nd.insert(0, "ID", ids)
    nd["Evidence type"] = "Predicted structural candidate; not a confirmed sample identification"
    nd["Score interpretation"] = "Heuristic rule weight, not a calibrated occurrence probability"
    sid = dict(zip(nd["SMILES"], nd["ID"]))
    nd["Δ mass vs parent"] = nd["Monoisotopic mass"] - nd.loc[0, "Monoisotopic mass"]
    nd["Formed by"] = ""
    ed = pd.DataFrame([{"From": sid[a], "To": sid[b], "Reaction": r, "Rule prior": p, "Phase": ph}
                       for a, b, r, p, ph in edges]).drop_duplicates(["From", "To", "Reaction"]) if edges else \
        pd.DataFrame(columns=["From", "To", "Reaction", "Rule prior", "Phase"])
    for i, row in nd.iterrows():
        e = ed[ed["To"] == row["ID"]]
        nd.at[i, "Formed by"] = "; ".join(f"{r} of {f}" for f, r in zip(e["From"], e["Reaction"]))
    return Pathway(nd, ed)


def name_known(nodes, table):
    """Fill 'Known as' from a (large) compound list: only entries with the formula of a TP are compared."""
    cand = table[table["Formula"].isin(set(nodes["Formula"])) & (table["SMILES"].astype(str).str.len() > 0)]
    lookup = {}
    for n, s in zip(cand["Name"], cand["SMILES"]):
        try:
            lookup.setdefault(canonical(s), n)
        except ValueError:
            continue
    nodes = nodes.copy()
    nodes["Known as"] = [k or lookup.get(s, "") for k, s in zip(nodes["Known as"], nodes["SMILES"])]
    return nodes


def predict_formula(formula, adducts=("[M+H]+", "[M-H]-"), generations=1):
    """Formula mode: mass changes of common transformations (no structure needed)."""
    if not isinstance(generations, (int, np.integer)) or not 0 <= generations <= 3:
        raise ValueError("Formula-only predictions support 0–3 integer generations.")
    if any(a not in chem.ADDUCTS for a in adducts):
        raise ValueError("Choose a supported adduct.")
    parent = chem.parse_formula(formula)
    if not parent or any(n <= 0 for n in parent.values()):
        raise ValueError("Use a nonempty neutral parent formula with positive atom counts.")
    rows = [{"ID": "Parent", "Generation": 0, "Formula": chem.format_formula(parent), "Formed by": ""}]
    frontier = [(chem.format_formula(parent), parent, "")]
    seen = {chem.format_formula(parent)}
    for g in range(1, generations + 1):
        nxt = []
        for fname, comp, path in frontier:
            for name, (gain, loss) in chem.TRANSFORMATIONS.items():
                c = dict(comp)
                if gain:
                    c = chem.add(c, chem.parse_formula(gain))
                if loss:
                    c = chem.add(c, chem.parse_formula(loss), -1)
                if min(c.values(), default=0) < 0:
                    continue
                c = {k: v for k, v in c.items() if v}
                if not c:
                    continue
                f = chem.format_formula(c)
                if f in seen:
                    continue
                seen.add(f)
                p = f"{path} → {name}" if path else name
                rows.append({"ID": "", "Generation": g, "Formula": f, "Formed by": p})
                nxt.append((f, c, p))
        frontier = nxt
    d = pd.DataFrame(rows)
    d["Monoisotopic mass"] = [chem.monoisotopic_mass(chem.parse_formula(f)) for f in d["Formula"]]
    for a in adducts:
        d[f"{a} m/z"] = [chem.ADDUCTS[a].mz(m) for m in d["Monoisotopic mass"]]
    d["Δ mass vs parent"] = d["Monoisotopic mass"] - d.loc[0, "Monoisotopic mass"]
    d.loc[d["Generation"] > 0, "ID"] = [f"TP{int(round(m))}" for m in d.loc[d["Generation"] > 0, "Monoisotopic mass"]]
    duplicate = d["ID"].duplicated(keep=False) & d["Generation"].gt(0)
    for name, group in d[duplicate].groupby("ID", sort=False):
        for sequence, index in enumerate(group.index, 1):
            d.at[index, "ID"] = f"{name}_{sequence}"
    d["Evidence type"] = "Formula-only mass-shift hypothesis; structure and charge not established"
    return d


# ---------------------------------------------------------------- pathway drawing

def pathway_svg(pw, box_w=230, box_h=170, gap_x=150, gap_y=34, max_nodes=80, max_rows=None, scale=1.0):
    """SVG of the pathway: structures in columns by generation, arrows labelled with the reaction. max_rows wraps a
    long generation into several columns (to fit a page); scale enlarges or shrinks the structures."""
    box_w, box_h, gap_x, gap_y = (int(round(v * scale)) for v in (box_w, box_h, gap_x, gap_y))
    from rdkit.Chem.Draw import rdMolDraw2D
    nd = pw.nodes.head(max_nodes)
    ids = set(nd["ID"])
    ed = pw.edges[pw.edges["From"].isin(ids) & pw.edges["To"].isin(ids)]
    label_h = int(round(46 * scale))
    cols = {}
    for _, r in nd.iterrows():
        cols.setdefault(int(r["Generation"]), []).append(r)
    # order each column by the position of the first parent, to limit crossing arrows
    pos = {}
    for g in sorted(cols):
        if g > 0:
            def parent_y(r):
                ps = ed[ed["To"] == r["ID"]]["From"]
                ys = [pos[p][1] for p in ps if p in pos]
                return min(ys) if ys else 0
            cols[g].sort(key=parent_y)
    rows = max(1, int(max_rows)) if max_rows else max(len(c) for c in cols.values())
    sub_gap = max(40, gap_x // 3)
    x_of, x = {}, 0
    for g in sorted(cols):
        x_of[g] = x
        n_sub = -(-len(cols[g]) // rows)
        x += n_sub * box_w + (n_sub - 1) * sub_gap + gap_x
    row_h = box_h + label_h + gap_y
    for g in sorted(cols):
        for k, r in enumerate(cols[g]):
            pos[r["ID"]] = (x_of[g] + (k // rows) * (box_w + sub_gap), (k % rows) * row_h)
    height = min(rows, max(len(c) for c in cols.values())) * row_h
    # centre shorter columns
    for g, c in cols.items():
        off = (height - min(len(c), rows) * row_h) / 2
        for r in c:
            x0, y = pos[r["ID"]]
            pos[r["ID"]] = (x0, y + off)
    width = x - gap_x + 20
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height + 10}" '
             f'viewBox="-10 -5 {width} {height + 10}" font-family="Arial, sans-serif">',
             '<defs><marker id="arr" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" '
             'orient="auto-start-reverse"><path d="M 0 0 L 10 5 L 0 10 z" fill="#555"/></marker></defs>',
             '<rect x="-10" y="-5" width="100%" height="100%" fill="white"/>']
    labels = []
    for _, e in ed.iterrows():
        x1, y1 = pos[e["From"]]
        x2, y2 = pos[e["To"]]
        ax, ay = x1 + box_w, y1 + box_h / 2
        bx, by = x2, y2 + box_h / 2
        colour = "#2a9d8f" if e["Phase"] == "II" else "#555"
        mx = (ax + bx) / 2
        parts.append(f'<path d="M {ax} {ay} C {mx} {ay}, {mx} {by}, {bx - 2} {by}" fill="none" stroke="{colour}" '
                     f'stroke-width="1.4" marker-end="url(#arr)"/>')
        lab = e["Reaction"].split(" (")[0]
        lab = lab if len(lab) <= 26 else lab[:25] + "…"
        lx, ly = mx, (ay + by) / 2  # middle of the curve: labels of arrows into the same structure do not overlap
        tw = (5.4 * len(lab) + 6) * scale
        labels.append(f'<rect x="{lx - tw / 2:.1f}" y="{ly - 9 * scale:.1f}" width="{tw:.1f}" height="{13 * scale:.1f}" '
                      f'rx="3" fill="white" fill-opacity="0.85"/><text x="{lx}" y="{ly + scale:.1f}" '
                      f'font-size="{10 * scale:.1f}" text-anchor="middle" fill="{colour}">{_esc(lab)}</text>')
    parts += labels  # under the structure boxes: never covers a structure when columns are wrapped
    for _, r in nd.iterrows():
        x, y = pos[r["ID"]]
        try:
            d = rdMolDraw2D.MolDraw2DSVG(box_w, box_h)
            d.drawOptions().clearBackground = False
            d.DrawMolecule(_mol(r["SMILES"]))
            d.FinishDrawing()
            inner = d.GetDrawingText()
            inner = inner[inner.find("<svg"):]
            inner = inner.replace("<svg", f'<svg x="{x}" y="{y}"', 1)
        except Exception:  # noqa: BLE001 - a structure that cannot be drawn is shown as its SMILES
            smi = r["SMILES"] if len(r["SMILES"]) <= 40 else r["SMILES"][:39] + "…"
            inner = (f'<text x="{x + box_w / 2}" y="{y + box_h / 2}" font-size="10" text-anchor="middle">'
                     f'{_esc(smi)}</text>')
        stroke = "#d1495b" if r["Generation"] == 0 else "#bbb"
        parts.append(f'<rect x="{x}" y="{y}" width="{box_w}" height="{box_h + label_h}" rx="8" fill="#fff" '
                     f'stroke="{stroke}" stroke-width="{2 if r["Generation"] == 0 else 1}"/>')
        parts.append(inner)
        title = r["ID"] + (f" — {r['Known as']}" if r.get("Known as") else "")
        title = title if len(title) <= 34 else title[:33] + "…"
        parts.append(f'<text x="{x + box_w / 2}" y="{y + box_h + 16 * scale:.1f}" font-size="{12 * scale:.1f}" font-weight="bold" '
                     f'text-anchor="middle">{_esc(title)}</text>')
        sub = f"{r['Formula']}  ·  {r['Monoisotopic mass']:.4f}"
        if r.get("Positional isomers", 1) > 1:
            sub += f"  ·  ×{r['Positional isomers']} isomers"
        if r["Generation"] > 0:
            sub += f"  ·  score = {r['Likelihood']:.2f}"
        parts.append(f'<text x="{x + box_w / 2}" y="{y + box_h + 33 * scale:.1f}" font-size="{10.5 * scale:.1f}" text-anchor="middle" '
                     f'fill="#444">{_esc(sub)}</text>')
    parts.append("</svg>")
    return "\n".join(parts)


def _esc(t):
    return str(t).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


# ---------------------------------------------------------------- suspect screening of predicted TPs in MS data

def _check_structures(table):
    if "SMILES" in table:
        for smiles in table["SMILES"].dropna().astype(str).unique():
            if smiles.strip():
                _neutral_structure(smiles)


def annotation_suspects(table):
    """Prediction table → suspect candidates; no claim of measured detection or identification."""
    _check_structures(table)
    out = table.copy()
    names = out.get("Name", out.get("Known as", pd.Series("", index=out.index)))
    identifiers = out.get("ID", pd.Series([f"Candidate {i+1}" for i in range(len(out))], index=out.index))
    out["Name"] = [str(n).strip() if pd.notna(n) and str(n).strip() else str(i)
                   for n, i in zip(names, identifiers)]
    out["Mass"] = pd.to_numeric(out.get("Monoisotopic mass", out.get("Mass")), errors="coerce")
    if "Parent" not in out:
        parents = out.loc[out.get("Generation", pd.Series(0, index=out.index)).eq(0), "Name"]
        out["Parent"] = parents.iloc[0] if len(parents) else "Unspecified parent"
    out["Candidate origin"] = "Predicted TP / parent"
    out["Reference standard verified"] = False
    out["Formula verified"] = False
    return out


def screen(runs, table, adducts, tol=5.0, unit="ppm", min_sn=10.0, rt_range=None, function=None, polarity=None):
    """Look for the predicted TPs in the loaded runs: XIC of each TP ion in the survey scans, apex, height, S/N.
    Returns a DataFrame (one row per run × TP × adduct with a peak above min_sn)."""
    from jilfema.ms import acquisition as acq
    _check_structures(table)
    rows = []
    for rname, run in runs.items():
        ms1 = [s for s in run.spectra if s.ms_level == 1 and np.isfinite(s.rt)
               and (polarity is None or s.polarity == polarity)]
        if not ms1:
            continue
        from collections import Counter
        from jilfema.ms.io import survey_function
        channels = {pol: Counter(s.function for s in ms1 if s.polarity == pol)
                    for pol in ("positive", "negative")}
        for _, tp in table.iterrows():
            for a in adducts:
                ion_pol = "positive" if chem.ADDUCTS[a].charge > 0 else "negative"
                if polarity is not None and polarity != ion_pol:
                    continue
                funcs = channels[ion_pol]
                if not funcs:
                    continue
                func = function if function is not None else survey_function(funcs)
                col = f"{a} m/z"
                if col not in tp or not np.isfinite(tp[col]):
                    continue
                mz = float(tp[col])
                t, y = run.xic(mz, tol_abs=chem.tol_da(mz, tol, unit), ms_level=1, function=func, polarity=ion_pol, exact=True, rt_range=rt_range)
                if rt_range:
                    m = (t >= rt_range[0]) & (t <= rt_range[1])
                    t, y = t[m], y[m]
                if len(t) < 5 or y.max() <= 0:
                    continue
                lo, hi = acq.auto_window(t, y, 0.15)
                r = acq.integrate(t, y, lo, hi)
                if not np.isfinite(r["Height"]) or r["Height"] <= 0 or r["Area (×min)"] <= 0:
                    continue
                if not np.isfinite(r["S/N"]):  # no noise outside the peak (flat baseline)
                    r["S/N"] = np.nan
                if np.isfinite(r["S/N"]) and r["S/N"] < min_sn:
                    continue
                rows.append({"File": rname, "ID": tp["ID"], "Known as": tp.get("Known as", ""),
                             "Formula": tp["Formula"], "Adduct": a, "m/z": mz, "Apex RT": r["Apex RT"],
                             "Height": r["Height"], "Area (×min)": r["Area (×min)"], "S/N": r["S/N"],
                             "Likelihood": tp.get("Likelihood", np.nan), "Function": func, "Survey scans": funcs[func], "Polarity": ion_pol,
                             "Evidence": "Mass-window peak only; TP identity unconfirmed",
                             "Review": "S/N unavailable" if not np.isfinite(r["S/N"]) else "Confirm with MS/MS",
                             "Candidate origin": "Predicted TP / parent",
                             "Score interpretation": "Heuristic rule weight; not a calibrated occurrence probability",
                             "Evidence type": tp.get("Evidence type", "Predicted candidate; identity unconfirmed")})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ sizes for printing
PAPER_MM = {"A5 portrait": (148, 210), "A5 landscape": (210, 148), "A4 portrait": (210, 297),
            "A4 landscape": (297, 210), "A3 portrait": (297, 420), "A3 landscape": (420, 297),
            "Letter portrait": (215.9, 279.4), "Letter landscape": (279.4, 215.9)}
PX_PER_MM = 96 / 25.4  # CSS / SVG pixels


def svg_size(svg):
    """(width, height) of an SVG drawing in its own pixels."""
    import re
    head = svg[svg.find("<svg"):svg.find(">", svg.find("<svg"))]
    vb = re.search(r'viewBox="([^"]+)"', head)
    if vb:
        _, _, w, h = (float(v) for v in vb.group(1).replace(",", " ").split())
        return w, h
    w = re.search(r'\swidth="([\d.]+)', head)
    h = re.search(r'\sheight="([\d.]+)', head)
    return float(w.group(1)), float(h.group(1))


def best_rows(pw, width_mm, height_mm, margin_mm=10.0, scale=1.0, max_nodes=80):
    """The number of rows per column that makes the structures largest on a sheet of width × height mm."""
    n = int(pw.nodes.head(max_nodes)["Generation"].value_counts().max())
    best, best_k = n, -1.0
    for r in range(1, n + 1):
        if r < n and -(-n // r) == -(-n // (r + 1)):
            continue  # same number of columns as r + 1: the taller choice is never better
        k = fit_svg(pathway_svg(pw, max_nodes=max_nodes, max_rows=r, scale=scale), width_mm, height_mm,
                    margin_mm)[1]
        if k > best_k:
            best, best_k = r, k
    return best


def fit_svg(svg, width_mm, height_mm, margin_mm=10.0):
    """The drawing on a sheet of width × height mm (white page, margin all round), scaled to fit without distortion.
    Returns (SVG with width/height in mm, scale of the drawing relative to its natural size)."""
    import re
    w_px, h_px = svg_size(svg)
    inner_w, inner_h = max(width_mm - 2 * margin_mm, 1), max(height_mm - 2 * margin_mm, 1)
    scale = min(inner_w / (w_px / PX_PER_MM), inner_h / (h_px / PX_PER_MM))
    start = svg.find("<svg")
    end = svg.find(">", start)
    head = svg[start:end]
    head = re.sub(r'\s(width|height|x|y|preserveAspectRatio)="[^"]*"', "", head)
    dw, dh = w_px / PX_PER_MM * scale, h_px / PX_PER_MM * scale
    x0, y0 = (width_mm - dw) / 2, (height_mm - dh) / 2
    inner = (head + f' x="{x0:.2f}" y="{y0:.2f}" width="{dw:.2f}" height="{dh:.2f}" '
             f'preserveAspectRatio="xMidYMid meet"' + svg[end:])
    out = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{width_mm:g}mm" height="{height_mm:g}mm" '
           f'viewBox="0 0 {width_mm:g} {height_mm:g}"><rect width="{width_mm:g}" height="{height_mm:g}" '
           f'fill="white"/>{inner}</svg>')
    return out, scale


# ------------------------------------------------------------------------------------------------ suspect lists
def suspect_list(parents, scenario, generations=2, per_generation=15, known=None, adducts=("[M+H]+", "[M-H]-"),
                 collapse_isomers=True, progress=None):
    """Predicted metabolites / TPs of many parents in one suspect list (as the wastewater suspect list of Meyer,
    Stravs & Hollender 2024: parents with their phase I, phase II and phase I + II metabolites).
    parents: DataFrame with Name and SMILES. Returns (list, problems): one row per parent and product with Parent,
    Name, Type (parent / phase I / phase II / phase I + II), Generation, Likelihood, Formula, mass, m/z, SMILES."""
    rows, problems = [], []
    for k, (_, p) in enumerate(parents.iterrows()):
        name, smi = str(p["Name"]), str(p["SMILES"])
        if progress:
            progress((k + 1) / max(len(parents), 1), name)
        try:
            pw = predict(smi, scenario, generations, per_generation, known=known, adducts=tuple(adducts),
                         collapse_isomers=collapse_isomers)
        except Exception as e:  # noqa: BLE001 - one bad structure does not stop the list
            problems.append(f"{name}: {e}")
            continue
        phase = {}
        ed = pw.edges
        for _, n in pw.nodes.sort_values("Generation").iterrows():
            if n["Generation"] == 0:
                phase[n["ID"]] = set()
                continue
            inc = ed[ed["To"] == n["ID"]]
            ph = set()
            for _, e in inc.iterrows():
                ph |= phase.get(e["From"], set()) | {str(e.get("Phase", "I"))}
            phase[n["ID"]] = ph
        for _, n in pw.nodes.iterrows():
            ph = phase.get(n["ID"], set())
            kind = "parent" if n["Generation"] == 0 else "phase I + II" if ph >= {"I", "II"} else \
                "phase II" if ph == {"II"} else "phase I"
            label = n["Known as"] or (name if n["Generation"] == 0 else f"{name} {n['ID']}")
            rows.append({"Parent": name, "Name": label, "Type": kind, "Generation": int(n["Generation"]),
                         "Likelihood": n["Likelihood"], "Formula": n["Formula"],
                         "Evidence type": n.get("Evidence type", "Predicted candidate"),
                         "Score interpretation": "Heuristic rule weight, not an occurrence probability",
                         "Monoisotopic mass": n["Monoisotopic mass"],
                         **{f"{a} m/z": n.get(f"{a} m/z") for a in adducts},
                         "Formed by": n.get("Formed by", ""), "SMILES": n["SMILES"]})
    out = pd.DataFrame(rows)
    if len(out):
        out = out.drop_duplicates(["Parent", "SMILES"]).reset_index(drop=True)
    return out, problems
