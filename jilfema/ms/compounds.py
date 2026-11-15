"""Compound databases for candidate structures and the ranking of candidate compounds with probabilities.

Free compound lists that work offline once imported (CSV/TSV/Excel):
- PubChemLite for Exposomics (Schymanski et al. 2021, J Cheminform 13:19; CC BY 4.0): ~370 000 compounds from PubChem
  with formula, SMILES, InChIKey and literature/patent counts, made for MetFrag
- NORMAN SusDat, the merged NORMAN suspect list (> 100 000 environmental contaminants; CC BY 4.0)
- US EPA CompTox Chemicals Dashboard lists (public domain)
- any in-house suspect list with at least a name and a formula or SMILES

Candidate compounds are those whose formula is among the predicted formulas. Each is scored by
  log P(formula) + 6 × in-silico fragment score + 8 × library match + 0.5 × log(1 + references)
(weights in the spirit of MetFrag's combined score: fragments, spectral similarity and a reference-count prior), and
the scores are turned into probabilities by softmax. These are relative to the candidates in the chosen databases.
"""

import os

import numpy as np
import pandas as pd

from jilfema.ms import chem

DB_DIR = os.path.join(os.path.expanduser("~"), ".jilfema", "compounds")

SOURCES = [
    ("PubChemLite for Exposomics (CC BY 4.0, ~370 000 compounds, MetFrag-ready CSV)",
     "https://zenodo.org/records/13589676/latest"),
    ("NORMAN SusDat, merged suspect list (CC BY 4.0, > 100 000 environmental contaminants)",
     "https://www.norman-network.com/nds/SLE/"),
    ("US EPA CompTox Chemicals Dashboard lists (public domain)", "https://comptox.epa.gov/dashboard/chemical-lists"),
]

COLUMNS = {
    "Name": ("name", "compoundname", "compound", "synonym", "preferredname", "name_compound", "title",
             "preferred_name", "chemical_name"),
    "Formula": ("formula", "molecularformula", "molecular_formula", "molform", "mol_formula"),
    "SMILES": ("smiles", "isomericsmiles", "canonicalsmiles", "smiles_iupac", "qsar_ready_smiles", "msready_smiles"),
    "InChIKey": ("inchikey", "standardinchikey", "std_inchikey", "inchikey_ms"),
    "Identifier": ("identifier", "cid", "pubchem_cid", "dtxsid", "norman_susdat_id", "norman_id", "id", "cas",
                   "cas_rn", "casrn"),
    "PubMed": ("pubmed_count", "pubmedcount", "literaturecount", "literature_count", "refs", "references"),
    "Patents": ("patent_count", "patentcount"),
    "RT": ("rt", "rtmin", "rt_min", "retentiontime", "retention_time", "retentiontimemin"),
    "CAS": ("cas_rn", "casrn", "cas", "cas_no", "casno", "cas_number", "casnumber", "cas_rn_dashboard"),
    "Category": ("use_groups", "usegroups", "use_group", "category", "category_use", "categoryuse", "use",
                 "use_category", "usecategory", "chemical_class", "class", "compound_class", "function"),
}

COLUMNS.update({
    'NORMAN ID': ('norman_susdat_id','norman_id'),
    'DTXSID': ('dtxsid',), 'PubChem CID': ('pubchem_cid',),
    'Contributor lists': ('source','source_lists','suspect_lists'),
    'Predicted RTI positive': ('pred_rti_positive_esi',),
    'Predicted RTI negative': ('pred_rti_negative_esi',),
    'Reported log Kow (EPI Suite)': ('logkow_episuite',),
    'Reported P-PNEC (QSAR)': ('lowest_p-pnec_qsar_ug_l','lowest_ppnec_qsar_ug_l'),
    'NORMAN validation level': ('validation_level',),
})


def _std(c):
    return "".join(ch for ch in str(c).lower() if ch.isalnum())


def map_columns(df):
    found = {}
    std = {_std(c): c for c in df.columns}
    for target, names in COLUMNS.items():
        for n in names:
            if _std(n) in std:
                found[target] = std[_std(n)]
                break
    return found


def _canon(formula):
    try:
        return chem.format_formula(chem.parse_formula(str(formula).replace(" ", "")))
    except (ValueError, KeyError):
        return None


def standardise(df, name_hint=""):
    """Standard table: Name, Formula (canonical), Mass, SMILES, InChIKey, Identifier, References."""
    cols = map_columns(df)
    if "Formula" not in cols and "SMILES" not in cols:
        raise ValueError("The list needs a formula or a SMILES column.")
    out = pd.DataFrame({k: df[v] for k, v in cols.items() if k in ("Name", "Formula", "SMILES", "InChIKey",
                                                                    "Identifier")})
    if "Name" not in out:
        out["Name"] = out.get("Identifier", pd.Series(range(len(df)))).astype(str)
    refs = np.zeros(len(df))
    for k in ("PubMed", "Patents"):
        if k in cols:
            refs += pd.to_numeric(df[cols[k]], errors="coerce").fillna(0).to_numpy()
    out["References"] = refs
    if "Formula" not in out or out["Formula"].isna().all():
        from jilfema.ms import insilico
        if not insilico.available():
            raise ValueError("No formula column, and RDKit is not installed to compute formulas from SMILES.")
        out["Formula"] = [chem.format_formula(insilico.formula_of(s)) if isinstance(s, str) else None
                          for s in out["SMILES"]]
    out["Formula"] = out["Formula"].map(_canon)
    if "SMILES" in out and out["Formula"].isna().any():
        from jilfema.ms import insilico
        if insilico.available():
            for index in out.index[out["Formula"].isna()]:
                structure=out.at[index,"SMILES"]
                if isinstance(structure,str) and structure.strip():
                    try:out.at[index,"Formula"]=_canon(chem.format_formula(insilico.formula_of(structure)))
                    except (ValueError,TypeError):pass
    out = out.dropna(subset=["Formula"])
    out["Mass"] = [chem.monoisotopic_mass(chem.parse_formula(f)) for f in out["Formula"]]
    for c in ("SMILES", "InChIKey", "Identifier"):
        if c not in out:
            out[c] = ""
    cols_out = ["Name", "Formula", "Mass", "SMILES", "InChIKey", "Identifier", "References"]
    for extra in ("CAS", "Category"):  # e.g. NORMAN SusDat: CAS_RN and Use_groups → the property tables
        if extra in cols:
            out[extra] = df.loc[out.index, cols[extra]].astype(str).replace({"nan": "", "None": ""})
            cols_out.append(extra)
    for field in ('NORMAN ID','DTXSID','PubChem CID','Contributor lists','Predicted RTI positive',
                  'Predicted RTI negative','Reported log Kow (EPI Suite)','Reported P-PNEC (QSAR)','NORMAN validation level'):
        if field in cols:
            out[field] = df.loc[out.index, cols[field]].fillna('')
            cols_out.append(field)
    if "RT" in cols:  # retention times of your own standards: used as evidence in annotation
        out["RT"] = pd.to_numeric(df.loc[out.index, cols["RT"]], errors="coerce")
        cols_out.append("RT")
    for extra in ("Reference standard verified", "Formula verified", "Candidate origin",
                  "Parent", "Generation", "Formed by", "Likelihood", "Source", "Source URL", "Accessed (UTC)",
                  "Reference", "Record type", "Property evidence", "Property sources", "Source version", "Source licence",
                  "Source file URL", "Source checksum (SHA-256)"):
        if extra in df:
            out[extra] = df.loc[out.index, extra]
            cols_out.append(extra)
    return out[cols_out].reset_index(drop=True)


def read_table(path):
    low = path.lower()
    if low.endswith((".xlsx", ".xls")):
        return pd.read_excel(path)
    sep = "\t" if low.endswith((".tsv", ".tsv.gz", ".txt")) else ","
    return pd.read_csv(path, sep=sep, low_memory=False, encoding_errors="replace")


def import_db(path_or_df, name, provenance=None):
    """Standardise a compound list and store it under ~/.jilfema/compounds/<name>.csv.gz. Returns the row count."""
    df = read_table(path_or_df) if isinstance(path_or_df, str) else path_or_df
    std = standardise(df, name)
    for key, value in (provenance or {}).items():
        if key == 'Source' and 'Source' in std:
            std['Contributor lists'] = std['Source']
        std[key] = value
    os.makedirs(DB_DIR, exist_ok=True)
    std.to_csv(os.path.join(DB_DIR, f"{name}.csv.gz"), index=False)
    return len(std)


def installed():
    if not os.path.isdir(DB_DIR):
        return []
    return sorted(f[:-7] for f in os.listdir(DB_DIR) if f.endswith(".csv.gz"))


def remove(name):
    p = os.path.join(DB_DIR, f"{name}.csv.gz")
    if os.path.exists(p):
        os.remove(p)


def load(name):
    if name == EXTENDED_NAME:
        return extended_compounds()
    if name == EXAMPLE_NAME:
        return example_suspects()
    if name == PRIMARY_NAME:
        return primary_compounds()
    d = pd.read_csv(os.path.join(DB_DIR, f"{name}.csv.gz"), keep_default_na=False,
                    dtype={"SMILES": str, "InChIKey": str, "Identifier": str})
    d["References"] = pd.to_numeric(d["References"], errors="coerce").fillna(0)
    return d


MY_LIST = "My compounds"


def search_all(query="", with_smiles=True, limit=500):
    """Search the names in every compound list (built-in examples and every imported list) at once. Returns Name,
    Formula, SMILES, List — exact names first, then names starting with the query, then containing it."""
    frames = []
    for db in builtin_lists() + installed():
        try:
            t = load(db)
        except Exception:  # noqa: BLE001 — a damaged list should not hide the others
            continue
        t = t[["Name", "Formula", "SMILES"]].assign(List=db)
        if with_smiles:
            t = t[t["SMILES"].astype(str).str.strip().str.len() > 0]
        if query:
            t = t[t["Name"].astype(str).str.contains(str(query).strip(), case=False, regex=False)]
        frames.append(t.head(limit * 4))
    if not frames:
        return pd.DataFrame(columns=["Name", "Formula", "SMILES", "List"])
    d = pd.concat(frames, ignore_index=True)
    if query:
        low, q = d["Name"].astype(str).str.lower(), str(query).strip().lower()
        d["_r"] = np.where(low == q, 0, np.where(low.str.startswith(q), 1, 2))
        d = d.sort_values(["_r", "Name"], kind="stable").drop(columns="_r")
    return d.drop_duplicates(["Name", "SMILES"]).head(limit).reset_index(drop=True)


def add_compounds(rows, list_name=MY_LIST):
    """Add compounds (a DataFrame or list of dicts with Name and SMILES and/or Formula) to a local list, replacing
    entries with the same name. Returns the number of compounds in the list."""
    new = standardise(pd.DataFrame(rows), list_name)
    old = load(list_name) if list_name in installed() else new.iloc[0:0]
    keep = old[~old["Name"].astype(str).str.lower().isin(new["Name"].astype(str).str.lower())]
    both = pd.concat([keep, new], ignore_index=True)
    os.makedirs(DB_DIR, exist_ok=True)
    both.to_csv(os.path.join(DB_DIR, f"{list_name}.csv.gz"), index=False)
    return len(both)


# ---------------------------------------------------------------- example suspect list (structures checked with RDKit)

EXAMPLE_NAME = "Example suspects (built in)"
_EXAMPLES = [
    ("Caffeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("Theophylline", "Cn1c2nc[nH]c2c(=O)n(C)c1=O"),
    ("Theobromine", "Cn1cnc2c1c(=O)[nH]c(=O)n2C"),
    ("Paraxanthine", "Cn1cnc2c1c(=O)n(C)c(=O)[nH]2"),
    ("Carbamazepine", "NC(=O)N1c2ccccc2C=Cc2ccccc21"),
    ("Carbamazepine-10,11-epoxide", "NC(=O)N1c2ccccc2C2OC2c2ccccc21"),
    ("Oxcarbazepine", "NC(=O)N1c2ccccc2CC(=O)c2ccccc21"),
    ("10-Hydroxy-10,11-dihydrocarbamazepine", "NC(=O)N1c2ccccc2CC(O)c2ccccc21"),
    ("Diclofenac", "OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl"),
    ("Sulfamethoxazole", "Cc1cc(NS(=O)(=O)c2ccc(N)cc2)no1"),
    ("Trimethoprim", "COc1cc(Cc2cnc(N)nc2N)cc(OC)c1OC"),
    ("Atrazine", "CCNc1nc(Cl)nc(NC(C)C)n1"),
    ("Metformin", "CN(C)C(=N)N=C(N)N"),
    ("Ibuprofen", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"),
    ("Paracetamol", "CC(=O)Nc1ccc(O)cc1"),
    ("Bisphenol A", "CC(C)(c1ccc(O)cc1)c1ccc(O)cc1"),
    ("Triclosan", "Oc1cc(Cl)ccc1Oc1ccc(Cl)cc1Cl"),
    ("Imidacloprid", "[O-][N+](=O)N=C1NCCN1Cc1ccc(Cl)nc1"),
    ("Metoprolol", "COCCc1ccc(OCC(O)CNC(C)C)cc1"),
    ("Venlafaxine", "COc1ccc(cc1)C(CN(C)C)C1(O)CCCCC1"),
    ("O-Desmethylvenlafaxine", "Oc1ccc(cc1)C(CN(C)C)C1(O)CCCCC1"),
    ("Tramadol", "COc1cccc(c1)C1(O)CCCCC1CN(C)C"),
    ("Gabapentin", "NCC1(CC(=O)O)CCCCC1"),
    ("Hydrochlorothiazide", "NS(=O)(=O)c1cc2c(cc1Cl)NCNS2(=O)=O"),
    ("1H-Benzotriazole", "c1ccc2[nH]nnc2c1"),
    ("DEET", "CCN(CC)C(=O)c1cccc(C)c1"),
    ("Diuron", "CN(C)C(=O)Nc1ccc(Cl)c(Cl)c1"),
    ("Isoproturon", "CC(C)c1ccc(NC(=O)N(C)C)cc1"),
    ("Chlorotoluron", "Cc1ccc(NC(=O)N(C)C)cc1Cl"),
    ("Metolachlor", "CCc1cccc(C)c1N(C(C)COC)C(=O)CCl"),
    ("Nicotine", "CN1CCCC1c1cccnc1"),
    ("Cotinine", "CN1C(CCC1=O)c1cccnc1"),
    ("Lamotrigine", "Nc1nnc(c(N)n1)-c1cccc(Cl)c1Cl"),
    ("Citalopram", "CN(C)CCCC1(OCc2cc(ccc12)C#N)c1ccc(F)cc1"),
    ("PFOA", "OC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
    ("PFOS", "OS(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
]
# formulas written out so the list also works without RDKit (tests check them against the SMILES)
_FORMULAS = ["C8H10N4O2", "C7H8N4O2", "C7H8N4O2", "C7H8N4O2", "C15H12N2O", "C15H12N2O2", "C15H12N2O2",
             "C15H14N2O2", "C14H11Cl2NO2", "C10H11N3O3S", "C14H18N4O3", "C8H14ClN5", "C4H11N5", "C13H18O2",
             "C8H9NO2", "C15H16O2", "C12H7Cl3O2", "C9H10ClN5O2", "C15H25NO3", "C17H27NO2", "C16H25NO2",
             "C16H25NO2", "C9H17NO2", "C7H8ClN3O4S2", "C6H5N3", "C12H17NO", "C9H10Cl2N2O", "C12H18N2O",
             "C10H13ClN2O", "C15H22ClNO2", "C10H14N2", "C10H12N2O", "C9H7Cl2N5", "C20H21FN2O", "C8HF15O2",
             "C8HF17O3S"]


PRIMARY_NAME = "Primary compounds (built in)"
# name, SMILES, formula, InChIKey — every structure checked: RDKit formula and InChIKey equal to the published ones
_PRIMARY_NEW = [
    ("17α-Ethinylestradiol (EE2)", "C#C[C@]1(O)CC[C@H]2[C@@H]3CCc4cc(O)ccc4[C@H]3CC[C@@]21C", "C20H24O2",
     "BFPYWIDHMRZLRN-SLHNCBLASA-N"),
    ("17β-Estradiol (E2)", "C[C@]12CC[C@H]3[C@@H](CCc4cc(O)ccc34)[C@@H]1CC[C@@H]2O", "C18H24O2",
     "VOXZDWNPVJITMN-ZBRFXRBCSA-N"),
    ("Azithromycin", "CC[C@@H]1[C@@]([C@@H]([C@H](N(C[C@@H](C[C@@]([C@@H]([C@H]([C@@H]([C@H](C(=O)O1)C)O[C@H]2C"
     "[C@@]([C@H]([C@@H](O2)C)O)(C)OC)C)O[C@H]3[C@@H]([C@H](C[C@H](O3)C)N(C)C)O)(C)O)C)C)C)O)(C)O", "C38H72N2O12",
     "MQTOSJVFKKJCRP-BICOPXKESA-N"),
    ("Amoxicillin", "CC1(C)S[C@@H]2[C@H](NC(=O)[C@H](N)c3ccc(O)cc3)C(=O)N2[C@H]1C(=O)O", "C16H19N3O5S",
     "LSQZJLSUYDQPKJ-NJBDSQKTSA-N"),
    ("Celecoxib", "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1", "C17H14F3N3O2S",
     "RZEKVGVHFLEQIL-UHFFFAOYSA-N"),
    ("Clarithromycin", "CC[C@@H]1[C@@]([C@@H]([C@H](C(=O)[C@@H](C[C@@]([C@@H]([C@H]([C@@H]([C@H](C(=O)O1)C)O"
     "[C@H]2C[C@@]([C@H]([C@@H](O2)C)O)(C)OC)C)O[C@H]3[C@@H]([C@H](C[C@H](O3)C)N(C)C)O)(C)OC)C)C)O)(C)O",
     "C38H69NO13", "AGOYDEPGAOXOCK-KCBOHYOISA-N"),
    ("Erythromycin", "CC[C@@H]1[C@@]([C@@H]([C@H](C(=O)[C@@H](C[C@@]([C@@H]([C@H]([C@@H]([C@H](C(=O)O1)C)O"
     "[C@H]2C[C@@]([C@H]([C@@H](O2)C)O)(C)OC)C)O[C@H]3[C@@H]([C@H](C[C@H](O3)C)N(C)C)O)(C)O)C)C)O)(C)O",
     "C37H67NO13", "ULGZDMOVFRHVEP-RWJQBGPGSA-N"),
    ("Flecainide", "O=C(NCC1CCCCN1)c1cc(OCC(F)(F)F)ccc1OCC(F)(F)F", "C17H20F6N2O3", "DJBNUMBKLMJRSA-UHFFFAOYSA-N"),
    ("Fluoxetine", "CNCCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1", "C17H18F3NO", "RTHCYVBBDHJXIQ-UHFFFAOYSA-N"),
    ("Furosemide", "NS(=O)(=O)c1cc(C(=O)O)c(NCc2ccco2)cc1Cl", "C12H11ClN2O5S", "ZZUFCTLCJUWOSV-UHFFFAOYSA-N"),
    ("Naproxen", "COc1ccc2cc([C@H](C)C(=O)O)ccc2c1", "C14H14O3", "CMWTZPSULFXXJA-VIFPVBQESA-N"),
    ("Oxycodone", "COc1ccc2C[C@H]3N(C)CC[C@@]45[C@@H](Oc1c24)C(=O)CC[C@@]35O", "C18H21NO4",
     "BRUQQQPBMZOVGD-XFKAJCMBSA-N"),
    ("Permethrin", "CC1(C)C(C=C(Cl)Cl)C1C(=O)OCc1cccc(Oc2ccccc2)c1", "C21H20Cl2O3", "RLLPVAHGXHCWKJ-UHFFFAOYSA-N"),
    ("Primidone", "CCC1(c2ccccc2)C(=O)NCNC1=O", "C12H14N2O2", "DQMZLTXERSFNPB-UHFFFAOYSA-N"),
    ("Sertraline", "CN[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc21", "C17H17Cl2N", "VGKDLMBJGBXTGI-SJCJKPOMSA-N"),
    ("Sitagliptin", "N[C@@H](CC(=O)N1CCn2c(nnc2C(F)(F)F)C1)Cc1cc(F)c(F)cc1F", "C16H15F6N5O",
     "MFFMDFFZMYYVKS-SECBINFHSA-N"),
    ("Spironolactone", "CC(=O)S[C@@H]1CC2=CC(=O)CC[C@]2(C)[C@H]2CC[C@@]3(C)[C@@H](CC[C@@]34CCC(=O)O4)[C@H]12",
     "C24H32O4S", "LXMSZDCAJNLERA-ZHYRCANASA-N"),
    ("Temazepam", "CN1C(=O)C(O)N=C(c2ccccc2)c2cc(Cl)ccc21", "C16H13ClN2O2", "SEQDDYPDSLOBDC-UHFFFAOYSA-N"),
    ("Oxazepam", "O=C1Nc2ccc(Cl)cc2C(c2ccccc2)=NC1O", "C15H11ClN2O2", "ADIMAYPTOBDMTL-UHFFFAOYSA-N"),
    ("Irbesartan", "CCCCC1=NC2(CCCC2)C(=O)N1Cc1ccc(-c2ccccc2-c2nn[nH]n2)cc1", "C25H28N6O",
     "YOSHYTLCDANDAN-UHFFFAOYSA-N"),
]
_PRIMARY_FROM_EXAMPLES = ["Carbamazepine", "Citalopram", "Diclofenac", "Ibuprofen", "Sulfamethoxazole",
                          "Venlafaxine"]
_PRIMARY_ORDER = ["17α-Ethinylestradiol (EE2)", "17β-Estradiol (E2)", "Azithromycin", "Amoxicillin", "Carbamazepine",
                  "Celecoxib", "Citalopram", "Clarithromycin", "Diclofenac", "Erythromycin", "Flecainide",
                  "Fluoxetine", "Furosemide", "Ibuprofen", "Naproxen", "Oxycodone", "Permethrin", "Primidone",
                  "Sertraline", "Sitagliptin", "Spironolactone", "Sulfamethoxazole", "Temazepam", "Oxazepam",
                  "Venlafaxine", "Irbesartan"]


def primary_compounds():
    """The lab's primary compounds (pharmaceuticals, hormones, macrolides, a pyrethroid): always available offline."""
    new = pd.DataFrame(_PRIMARY_NEW, columns=["Name", "SMILES", "Formula", "InChIKey"])
    new["Formula"] = new["Formula"].map(_canon)
    ex = example_suspects()
    ex = ex[ex["Name"].isin(_PRIMARY_FROM_EXAMPLES)][["Name", "SMILES", "Formula", "InChIKey"]]
    d = pd.concat([new, ex], ignore_index=True)
    d["Mass"] = [chem.monoisotopic_mass(chem.parse_formula(f)) for f in d["Formula"]]
    d["Identifier"], d["References"] = "", 0.0
    d["_o"] = d["Name"].map({n: k for k, n in enumerate(_PRIMARY_ORDER)})
    return d.sort_values("_o").drop(columns="_o")[["Name", "Formula", "Mass", "SMILES", "InChIKey", "Identifier",
                                                    "References"]].reset_index(drop=True)


EXTENDED_NAME = "Extended compounds (built in)"


def extended_compounds():
    """Source-referenced structures from PubChem, bundled for offline use."""
    path = os.path.join(os.path.dirname(os.path.dirname(__file__)), 'assets', 'offline_compounds.csv')
    return standardise(pd.read_csv(path, keep_default_na=False), EXTENDED_NAME)


def builtin_lists():
    """The compound lists that ship with JILFEMA (always offline)."""
    return [PRIMARY_NAME, EXAMPLE_NAME, EXTENDED_NAME]


def example_suspects():
    d = pd.DataFrame(_EXAMPLES, columns=["Name", "SMILES"])
    d["Formula"] = [_canon(f) for f in _FORMULAS]
    d["Mass"] = [chem.monoisotopic_mass(chem.parse_formula(f)) for f in d["Formula"]]
    d["InChIKey"], d["Identifier"], d["References"] = "", "", 0.0
    return d[["Name", "Formula", "Mass", "SMILES", "InChIKey", "Identifier", "References"]]


# ---------------------------------------------------------------- candidate ranking

W_INSILICO, W_LIBRARY, W_REFS, W_RT = 6.0, 8.0, 0.5, 4.0


def rank_compounds(formulas, dbs, fragments=None, precursor_mz=None, polarity=1, tol=10.0, unit="ppm",
                   library_hits=None, use_insilico=True, min_formula_prob=0.1, max_per_formula=50, rt=None,
                   rt_model=None):
    """formulas: output of predict.rank_formulas; dbs: list of standard tables; fragments: (mz, intensity);
    library_hits: DataFrame from library.search; rt and rt_model (jilfema.ms.rtpredict): observed retention time
    and a model of your system, adding an RT score exp(−½ (ΔRT / RMSE)²) for candidates with a structure.
    Returns (DataFrame, annotations {row index: [...]})."""
    from jilfema.ms import insilico
    can_frag = use_insilico and fragments is not None and len(fragments[0]) and insilico.available()
    keep = formulas[formulas["Probability (%)"] >= min_formula_prob]
    db = pd.concat(dbs, ignore_index=True) if dbs else pd.DataFrame(columns=["Formula"])
    lib = library_hits if library_hits is not None and len(library_hits) else None
    rows, ann = [], {}
    seen = set()
    for _, f in keep.iterrows():
        cands = db[db["Formula"] == f["Formula"]].copy()
        if len(cands):
            cands = cands.sort_values("References", ascending=False)
            cands["_key"] = cands["InChIKey"].astype(str).str[:14].where(cands["InChIKey"].astype(str).str.len() >= 14,
                                                                          cands["Name"].astype(str).str.lower())
            cands = cands.drop_duplicates("_key").head(max_per_formula)
        for _, c in cands.iterrows():
            key = (c["_key"], f["Adduct"])
            if key in seen:
                continue
            seen.add(key)
            rows.append({"Name": c["Name"], "Formula": f["Formula"], "Adduct": f["Adduct"], "SMILES": c["SMILES"],
                         "InChIKey": c["InChIKey"], "Identifier": c["Identifier"], "References": c["References"],
                         "Formula probability (%)": f["Probability (%)"], "In-silico score": np.nan,
                         "Library score": np.nan, "Library match": "",
                         **{col: c.get(col, "") for col in ("Source", "Source URL", "Accessed (UTC)", "Reference")}})
    if lib is not None:  # library hits whose formula is a candidate (or that have no formula)
        for _, h in lib.iterrows():
            hf = _canon(h.get("Formula", "")) if h.get("Formula") else None
            frow = keep[keep["Formula"] == hf] if hf else keep.head(0)
            ik = str(h.get("InChIKey", ""))[:14]
            match = [r for r in rows if (ik and str(r["InChIKey"])[:14] == ik) or
                     str(r["Name"]).lower() == str(h["Name"]).lower()]
            for r in match:
                if np.isnan(r["Library score"]) or h["Score"] > r["Library score"]:
                    r["Library score"], r["Library match"] = float(h["Score"]), f"{h['Name']} ({h['Library']})"
            if not match:
                rows.append({"Name": h["Name"], "Formula": hf or str(h.get("Formula", "")),
                             "Adduct": frow.iloc[0]["Adduct"] if len(frow) else str(h.get("Adduct", "")),
                             "SMILES": "", "InChIKey": h.get("InChIKey", ""), "Identifier": h.get("ID", ""),
                             "References": 0.0,
                             "Formula probability (%)": frow.iloc[0]["Probability (%)"] if len(frow) else 0.01,
                             "In-silico score": np.nan, "Library score": float(h["Score"]),
                             "Library match": f"{h['Name']} ({h['Library']})"})
    if not rows:
        return pd.DataFrame(), {}
    for i, r in enumerate(rows):
        if can_frag and isinstance(r["SMILES"], str) and r["SMILES"]:
            try:
                s, a = insilico.score(r["SMILES"], fragments[0], fragments[1], precursor_mz, polarity, tol, unit)
                r["In-silico score"], ann[i] = s, a
            except Exception:  # noqa: BLE001 - an unreadable SMILES only loses its fragment score
                pass
    res = pd.DataFrame(rows)
    res["_i"] = range(len(res))
    res["RT predicted"], res["RT score"] = np.nan, np.nan
    if rt_model is not None and rt is not None and np.isfinite(rt):
        from jilfema.ms import rtpredict
        has = res["SMILES"].astype(str).str.len() > 0
        if has.any():
            pr = rtpredict.predict(rt_model, res.loc[has, ["SMILES"]])
            res.loc[has, "RT predicted"] = pr["RT predicted"].values
            sd = max(float(rt_model["rmse_cv"]), 0.05)
            res["RT score"] = np.exp(-0.5 * ((rt - res["RT predicted"]) / sd) ** 2)
    res["Score"] = (np.log(np.clip(res["Formula probability (%)"] / 100, 1e-6, 1))
                    + W_INSILICO * res["In-silico score"].fillna(0)
                    + W_RT * res["RT score"].fillna(0)
                    + W_LIBRARY * res["Library score"].fillna(0)
                    + W_REFS * np.log1p(res["References"].astype(float)))
    s = res["Score"] - res["Score"].max()
    res["Probability (%)"] = 100 * np.exp(s) / np.exp(s).sum()
    res = res.sort_values("Score", ascending=False).reset_index(drop=True)
    ann = {k + 1: ann[int(i)] for k, i in enumerate(res["_i"]) if int(i) in ann}
    res = res.drop(columns="_i")
    res.index += 1
    return res, ann
