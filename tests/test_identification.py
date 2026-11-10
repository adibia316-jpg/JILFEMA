"""Checks of formula/compound prediction, quantifier/qualifier choice and transformation-product prediction.
Run with:  python tests/test_identification.py"""

import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema.ms import chem, compounds, insilico, predict, transform  # noqa: E402

CAFFEINE_FRAGMENTS = (np.array([138.0662, 110.0713, 83.0604, 69.0447, 56.0495]), np.array([100, 30, 12, 5, 4.0]))


def _ms1_caffeine():
    ion = chem.parse_formula("C8H11N4O2")
    pat = chem.isotope_pattern(ion, 1, 0.01)
    na = chem.ADDUCTS["[M+Na]+"].mz(chem.monoisotopic_mass(chem.parse_formula("C8H10N4O2")))
    mz = np.array([m for m, _ in pat] + [na])
    it = np.array([1e6 * p / 100 for _, p in pat] + [1.2e5])
    return mz, it


def test_formula_probability_caffeine():
    """With isotopes, fragments and the [M+Na]+ partner, C8H10N4O2 [M+H]+ is the most probable formula."""
    res, _ = predict.rank_formulas(195.0877, ["[M+H]+", "[M+Na]+", "[M+NH4]+"], 5, "ppm",
                                   {"C": (0, 40), "H": (0, 80), "N": (0, 10), "O": (0, 15), "S": (0, 3), "P": (0, 2),
                                    "Cl": (0, 2)}, ms1=_ms1_caffeine(), fragments=CAFFEINE_FRAGMENTS)
    top = res.iloc[0]
    assert (top["Formula"], top["Adduct"]) == ("C8H10N4O2", "[M+H]+") and top["Probability (%)"] > 80
    assert top["Adduct partners"] == "[M+Na]+" and top["Fragments explained (%)"] == 100
    np.testing.assert_allclose(res["Probability (%)"].sum(), 100, atol=1e-9)


def test_isotopes_separate_chlorine():
    """M+2 of 32 % (one Cl) must favour the chlorinated formula of atrazine over Cl-free formulas."""
    ion = chem.ADDUCTS["[M+H]+"].ion_formula(chem.parse_formula("C8H14ClN5"))
    pat = chem.isotope_pattern(ion, 1, 0.01)
    ms1 = (np.array([m for m, _ in pat]), np.array([p * 1e4 for _, p in pat]))
    res, _ = predict.rank_formulas(pat[0][0], ["[M+H]+"], 3, "ppm", {"C": (0, 30), "H": (0, 60), "N": (0, 8),
                                                                      "O": (0, 8), "S": (0, 2), "Cl": (0, 3)},
                                   ms1=ms1)
    assert res.iloc[0]["Formula"] == "C8H14ClN5"


def test_qualifier_choice_and_ion_ratio_window():
    import pandas as pd
    frag = pd.DataFrame({"Fragment m/z": [138.0662, 110.0713, 83.0604, 42.0338],
                         "Relative intensity (%)": [100, 30, 12, 80],
                         "Correlation with precursor": [0.99, 0.98, 0.95, 0.97], "Co-elutes": [True] * 4})
    s = predict.suggest_ions(frag, 195.0877, 2, "SANTE/11312/2021 (pesticides): ±30 % relative")
    assert s["Fragment m/z"].tolist()[:2] == [138.0662, 110.0713]  # the small ion 42 is not specific
    assert s.iloc[1]["Accepted ratio range (%)"] == "21.0–39.0"


def test_example_structures_match_formulas():
    if not insilico.available():
        print("skipped (RDKit not installed)")
        return
    for (name, smi), f in zip(compounds._EXAMPLES, compounds._FORMULAS):
        assert chem.format_formula(insilico.formula_of(smi)) == compounds._canon(f), name


def test_compound_ranking_and_insilico():
    if not insilico.available():
        print("skipped (RDKit not installed)")
        return
    res, _ = predict.rank_formulas(195.0877, ["[M+H]+"], 5, "ppm", fragments=CAFFEINE_FRAGMENTS)
    cand, ann = compounds.rank_compounds(res, [compounds.example_suspects()], CAFFEINE_FRAGMENTS, 195.0877, 1)
    assert cand.iloc[0]["Name"] == "Caffeine" and cand.iloc[0]["In-silico score"] > 0.5
    assert {a[1] for a in ann[1]} >= {"C6H7N3O", "C5H7N3"}  # 138 and 110 explained by ring cleavages


def test_transformation_products():
    if not transform.available():
        print("skipped (RDKit not installed)")
        return
    ex = compounds.example_suspects().set_index("Name")
    pw = transform.predict(ex.loc["Caffeine", "SMILES"], "metabolism", 1, known=ex.reset_index())
    assert {"Paraxanthine", "Theophylline", "Theobromine"} <= set(pw.nodes["Known as"])
    pw = transform.predict(ex.loc["Carbamazepine", "SMILES"], "metabolism", 2, known=ex.reset_index())
    epox = pw.nodes[pw.nodes["Known as"] == "Carbamazepine-10,11-epoxide"]
    assert len(epox) == 1 and epox.iloc[0]["Generation"] == 1
    assert "C15H14N2O3" in set(pw.nodes["Formula"])  # 10,11-dihydroxy-carbamazepine (diol) in generation 2
    pw = transform.predict(ex.loc["Atrazine", "SMILES"], "hydrolysis", 1)
    assert "C8H15N5O" in set(pw.nodes["Formula"])  # hydroxyatrazine
    svg = transform.pathway_svg(pw)
    assert svg.startswith("<svg") and svg.count("marker-end") == len(pw.edges)


def test_primary_compounds_offline_with_pathways():
    from rdkit import Chem
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    from jilfema.ms import compounds as mc
    from jilfema.ms import transform as tp
    d = mc.primary_compounds()
    assert len(d) == 26 and mc.PRIMARY_NAME in mc.builtin_lists()
    for _, r in d.iterrows():
        m = Chem.MolFromSmiles(r["SMILES"])
        assert m is not None and CalcMolFormula(m) == r["Formula"], r["Name"]
        if r["InChIKey"]:  # the published InChIKey (stereochemistry included)
            assert Chem.MolToInchiKey(m) == r["InChIKey"], r["Name"]
    assert mc.search_all("EE2")["Name"].iloc[0].startswith("17α-Ethinylestradiol")
    known = pd.concat([d, mc.example_suspects()], ignore_index=True)
    scen = tp.SCENARIOS["Metabolism (human / animal, phase I + II)"]
    for _, r in d.iterrows():  # every primary compound gets a pathway diagram
        pw = tp.predict(r["SMILES"], scen, 2, 15, known=known, adducts=("[M+H]+",), collapse_isomers=True)
        assert len(pw.nodes) > 5 and tp.pathway_svg(pw).startswith("<svg"), r["Name"]
    pw = tp.predict(d.set_index("Name").at["Temazepam", "SMILES"], scen, 1, 15, known=known, adducts=("[M+H]+",))
    assert "Oxazepam" in set(pw.nodes["Known as"])  # N-demethylation product named from the list


def test_pathway_sizes_for_printing():
    from jilfema.ms import compounds as mc
    from jilfema.ms import transform as tp
    smi = mc.primary_compounds().set_index("Name").at["Sertraline", "SMILES"]
    pw = tp.predict(smi, tp.SCENARIOS["Metabolism (human / animal, phase I + II)"], 2, 15)
    tall = tp.pathway_svg(pw)
    w0, h0 = tp.svg_size(tall)
    wrapped = tp.pathway_svg(pw, max_rows=4)
    w1, h1 = tp.svg_size(wrapped)
    assert w1 > w0 and h1 < h0  # long columns wrapped side by side
    big = tp.svg_size(tp.pathway_svg(pw, scale=1.5))
    assert abs(big[0] / w0 - 1.5) < 0.05
    a4, k = tp.fit_svg(tall, 210, 297)
    assert 'width="210mm" height="297mm"' in a4 and 0 < k < 1
    r = tp.best_rows(pw, 297, 210)
    k_best = tp.fit_svg(tp.pathway_svg(pw, max_rows=r), 297, 210)[1]
    assert k_best >= tp.fit_svg(tall, 297, 210)[1] * 1.3  # wrapping makes the structures larger on A4 landscape
    assert abs(min((210 - 20) / (w0 / tp.PX_PER_MM), (297 - 20) / (h0 / tp.PX_PER_MM)) - k) < 1e-9


def test_compound_property_table_values_and_exports():
    import io
    import zipfile
    from jilfema.ms import props as P
    from jilfema.ms import props_export as X
    r = P.resolve(["EE2", "amoxicilen", "irbastan", "298-46-4", "CC(=O)Oc1ccccc1C(=O)O", "no such thing"])
    assert list(r["Name"][:4]) == ["17α-Ethinylestradiol (EE2)", "Amoxicillin", "Irbesartan", "Carbamazepine"]
    assert r["Matched as"].iloc[1].startswith("closest") and r["Matched as"].iloc[3] == "CAS"
    assert r["Matched as"].iloc[4] == "SMILES" and r["SMILES"].iloc[5] == ""
    t, missing = P.table(r)
    assert missing == ["no such thing"] and len(t) == 5
    row = t.set_index("Compound").loc["Carbamazepine"]
    assert row["Chemical formula"] == "C15H12N2O" and abs(row["Monoisotopic mass"] - 236.0950) < 1e-3
    assert abs(row["Exact mass [M+H]+"] - 237.1022) < 1e-3 and abs(row["Molecular weight (g/mol)"] - 236.27) < 0.02
    assert row["CAS No"] == "298-46-4" and row["Quantifier ion (m/z)"] == 194.1 and row["pKa"] == "none"
    assert all(P.cas_ok(c) for c, _ in P.INFO.values())
    # speciation: a carboxylic acid (pKa 4) is ~99.7 % anionic at pH 6.5; log D follows
    fr = P.speciation([4.0], [], 6.5)
    assert abs(fr["anion"] - 1 / (1 + 10 ** (4.0 - 6.5))) < 1e-12
    dic = P.properties("Diclofenac", "OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl")
    assert dic["ESI"] == "+" and abs(dic["Log D (pH)"] - (dic["Log Kow"] + np.log10(dic["Neutral fraction"]))) < 0.01
    dic["pKa (acid)"] = 4.15  # a literature value typed in: speciation and log D follow
    dic = P.finish(dic, 6.5)
    assert dic["pKa"].startswith("4.2 (acid)") or dic["pKa"].startswith("4.1")
    caf = P.table(["caffeine"])[0].iloc[0]
    assert caf["pKa"] == "none"  # xanthine N is not basic
    # ESOL: aspirin (log S exp. −1.7) within 1 log unit
    asp = P.properties("aspirin", "CC(=O)Oc1ccccc1C(=O)O")
    assert abs(np.log10(asp["Water solubility (mol/L)"]) + 1.7) < 1.0
    cols = ["ESI", "Compound", X.STRUCT, "CAS No", "Exact mass [M+H]+", "Log D (pH)", "Quantifier ion (m/z)"]
    f = X.frame_for_export(t, cols)
    xl = X.to_excel(f, cols, notes=X.notes_text(6.5))
    assert any(n.startswith("xl/media/") for n in zipfile.ZipFile(io.BytesIO(xl)).namelist())  # structures inside
    no = X.to_excel(f, [c for c in cols if c != X.STRUCT])
    assert not any(n.startswith("xl/media/") for n in zipfile.ZipFile(io.BytesIO(no)).namelist())
    dx = X.to_docx(f, cols)
    assert any(n.startswith("word/media/") for n in zipfile.ZipFile(io.BytesIO(dx)).namelist())
    pdf = X.to_pdf(f, cols, page="A3")
    assert pdf[:4] == b"%PDF" and len(pdf) > len(X.to_pdf(f, [c for c in cols if c != X.STRUCT]))
    png = X.to_png(f, cols)
    assert png[:4] == b"\x89PNG"
    assert "237.1022" in X._cell(t.set_index("Compound").loc["Carbamazepine"], "Exact mass [M+H]+")


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
