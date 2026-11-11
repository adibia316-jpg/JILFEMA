"""Checks of the fate and toxicity predictions (EPI Suite-style): the published equations reproduced exactly, measured
values replacing the estimates, screening classes, and the Ecotoxicology page. Run with: python tests/test_ecopredict.py
"""

import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import ecopredict as E  # noqa: E402
from jilfema.ms import props as P  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _row(smiles, name="x", **kw):
    r = P.properties(name, smiles, 7.0, libraries=[])
    r.update(kw)
    return P.finish(r, 7.0)


def test_equations_as_published():
    benzene = _row("c1ccccc1", **{"Log Kow": 2.13})  # measured log Kow
    out = E.predict(benzene)
    mw = benzene["Molecular weight (g/mol)"]
    assert abs(out["Log Koc"] - (0.81 * 2.13 + 0.10)) < 0.006
    assert abs(out["Log BCF"] - (0.6598 * 2.13 - 0.333)) < 0.006
    fish = 10 ** (-0.85 * 2.13 - 1.39) * mw * 1000
    assert abs(out["Fish 96 h LC50 (mg/L)"] / fish - 1) < 0.01
    assert 10 < out["Fish 96 h LC50 (mg/L)"] < 100  # measured benzene fish LC50 ≈ 15–30 mg/L: same order
    assert out["Toxicity class (Verhaar)"].startswith("1")
    assert E.bcf_meylan(0.5) == 0.5 and abs(E.bcf_meylan(8) - (-0.49 * 8 + 7.554)) < 1e-12
    phenol = E.predict(_row("Oc1ccccc1", **{"Log Kow": 1.46}))
    assert phenol["Toxicity class (Verhaar)"].startswith("2")
    assert abs(phenol["Fish 96 h LC50 (mg/L)"] / (10 ** (-0.65 * 1.46 - 2.29) * 94.11 * 1000) - 1) < 0.01


def test_measured_values_and_classes():
    perm = P.properties("Permethrin", P.resolve(["permethrin"])["SMILES"][0], 7.0, libraries=[])
    out = E.predict(perm)
    assert out["B"] in ("B", "vB") and out["GHS acute aquatic"] == "Acute 1"
    perm["Daphnia 48 h EC50 measured (mg/L)"] = 0.0006
    out = E.predict(perm)
    assert out["Daphnia 48 h EC50 (mg/L)"] == 0.0006 and out["T"] == "T" and "measured" in out["Flags"]
    assert abs(out["PNEC screening (µg/L)"] - 0.0006) < 1e-9  # lowest / 1000, in µg/L
    assert E.ghs_acute(0.5) == "Acute 1" and E.ghs_acute(50) == "Acute 3"
    azi = E.predict(P.properties("Azithromycin", P.resolve(["azithromycin"])["SMILES"][0], 7.0, libraries=[]))
    assert azi["Fish 96 h LC50 (mg/L)"] == E.CAP and "not toxic by narcosis" in azi["Flags"]
    ee2 = P.table(["EE2"], 7.0, [])[0].iloc[0]
    assert "specific toxicity" in E.predict(ee2)["Flags"]
    v, feats = E.biodegradation("ClC(Cl)(Cl)C(c1ccc(Cl)cc1)c1ccc(Cl)cc1")  # DDT
    assert v.startswith("slow") and "halogen" in feats
    assert E.biodegradation("CCCCCCCCCCCC(=O)OCC")[0].startswith("faster")  # an ester with a linear chain


def test_page_in_the_app():
    home = tempfile.mkdtemp()
    from jilfema import online, security
    security.HOME, security.LOG = home, os.path.join(home, "log.txt")
    online.SETTINGS, online.CACHE = os.path.join(home, "online.json"), os.path.join(home, "cache")
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    at.selectbox(key="nav_workflow").select("Chemical & biological analysis").run(); at.radio(key="nav_page").set_value("🐟 Ecotoxicology").run()
    at.selectbox(key="et_function").set_value("🔮 Fate & toxicity prediction (EPI Suite-style)").run()
    at.text_area(key="pp_text").input("EE2\ndiclofenac\npermethrin\nc1ccccc1").run()
    at.button(key="ep_go").click().run()
    assert not at.exception, at.exception
    res = at.session_state["ep_result"]
    assert len(res) == 4 and res["GHS acute aquatic"].str.len().gt(0).all()
    at.number_input(key="ep_ph").set_value(8.0).run()
    assert not at.exception, at.exception
    gal = at.session_state["_gallery"]
    assert any("acute aquatic toxicity" in v["title"] for v in gal.values())
    at.button(key="ep_to_df").click().run()
    assert at.session_state["data_name"] == "Fate and toxicity predictions"


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
