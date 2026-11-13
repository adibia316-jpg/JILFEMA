"""Features after Meyer, Stravs & Hollender 2024 (ES&T 58, 9828) and the online completion of compound tables:
WBE loads / back-calculation / metabolite-parent ratios, internal-standard choice by relative recovery, the
metabolite suspect-list builder, RT from log D, imported-list CAS / use columns, PubChem / MassBank completion
(answered by a stand-in, offline). Run with: python tests/test_paper_features.py"""

import io
import json
import os
import sys
import tempfile
import urllib.error

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _home():
    from jilfema import online, security
    from jilfema.ms import compounds as MC
    tmp = tempfile.mkdtemp()
    security.HOME, security.LOG = tmp, os.path.join(tmp, "log.txt")
    online.SETTINGS, online.CACHE = os.path.join(tmp, "online.json"), os.path.join(tmp, "cache")
    MC.DB_DIR = os.path.join(tmp, "compounds")
    return tmp


class _Resp(io.BytesIO):
    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


class FakeWeb:
    """Answers like PubChem PUG REST / PUG-View and MassBank, for metoprolol."""

    def __init__(self):
        self.urls = []

    def open(self, req, timeout=None):
        u = req.full_url
        self.urls.append(u)
        val = lambda s: {"Record": {"Section": [{"Information": [{"Value": {"StringWithMarkup": [  # noqa: E731
            {"String": x} for x in s]}}]}]}}
        if "/cids/JSON" in u:
            js = {"IdentifierList": {"CID": [4171]}}
        elif "/synonyms/JSON" in u:
            js = {"InformationList": {"Information": [{"Synonym": ["Metoprolol", "51384-51-1"]}]}}
        elif "Dissociation" in u:
            js = val(["pKa = 9.68"])
        elif "LogP" in u:
            js = val(["log Kow = 1.88"])
        elif "Solubility" in u:
            js = val(["In water, 16.9 g/L at 25 °C"])
        elif "MeSH" in u:
            js = val(["Adrenergic beta-1 Receptor Antagonists"])
        elif "records/search" in u:
            js = {"data": [{"record": {"accession": "MSBNK-TEST-1", "compound": {"names": ["Metoprolol"]}}}]}
        elif "/records/" in u:
            js = {"peak": {"values": [{"mz": 116.107, "intensity": 999}, {"mz": 191.1067, "intensity": 400},
                                      {"mz": 268.19, "intensity": 900}]}}
        else:
            raise urllib.error.HTTPError(u, 404, "not found", {}, None)
        return _Resp(json.dumps(js).encode())


def test_wbe_loads_consumption_ratios():
    from jilfema import wbe
    d = wbe.example()
    r = wbe.loads(d).set_index(["Site", "Compound"])
    a = r.loc[("WWTP A", "Torasemide")]
    assert abs(a["Load (g/day)"] - 250e-9 * 25000e3) < 1e-9  # 250 ng/L × 25 000 m³/day
    assert abs(a["Normalised load (mg/day/1000 inh)"] - a["Load (g/day)"] * 1e6 / 83000) < 1e-9
    assert abs(a["Consumption (kg/yr)"] - a["Load (g/day)"] / 0.25 * 365 / 1000) < 1e-9
    m = r.loc[("WWTP A", "Torasemide carboxylic acid")]
    assert abs(m["Consumption (g/day)"] - m["Load (g/day)"] / 0.60 * 348.42 / 378.40) < 1e-9
    rt = wbe.ratios(d).set_index(["Site", "Parent"])
    assert abs(rt.loc[("WWTP A", "Torasemide"), "Measured ratio"] - 600 / 250) < 1e-12
    assert abs(rt.loc[("WWTP A", "Torasemide"), "Expected ratio"] - 0.6 * 378.40 / (0.25 * 348.42)) < 1e-9
    assert rt.loc[("WWTP B", "Irbesartan"), "n metabolites"] == 2


def test_internal_standard_by_relative_recovery():
    from jilfema.ms import quant as Q
    runs, samples, method, truth = Q.simulate_batch(n_samples=6, n_compounds=6)
    meth = Q.prepare_method(method)
    x, _ = Q.extract_many(runs, meth)
    pk = Q.peaks(x, meth, samples)
    m = 0.6  # matrix suppression of analytes and internal standards in the sample
    iss = set(meth.loc[meth["Is internal standard"], "Compound"])
    u = pk[pk["File"] == "Sample_001"].set_index("Compound")
    std = pk[pk["File"] == "Std_L5_10ugL"].set_index("Compound")
    rows = []
    for f, spike in (("Unspiked_1", False), ("Spiked_1", True)):
        for c in u.index:
            r = u.loc[c].copy()
            if c in iss:
                r["Area"] = m * std.loc[c, "Area"]
            else:
                r["Area"] = (m * u.loc[c, "Area"] if u.loc[c, "Found"] else 0.0) + (m * std.loc[c, "Area"] if spike
                                                                                    else 0.0)
            r["Found"] = True
            rows.append(r.rename(c).to_frame().T.reset_index(names="Compound").assign(File=f))
    pk2 = pd.concat([pk] + [r[pk.columns] for r in rows], ignore_index=True)
    s2 = pd.concat([samples, pd.DataFrame({"File": ["Unspiked_1", "Spiked_1"], "Type": "Sample", "Level": "",
                                           "Sample name": ["Unspiked_1", "Spiked_1"], "Dilution factor": 1.0})],
                   ignore_index=True)
    long, best = Q.recovery_by_is(pk2, s2, meth, ["Spiked_1"], ["Unspiked_1"], 10.0)
    none = long[long["Internal standard"] == "(none)"]["Recovery %"]
    assert np.allclose(none, 100 * m, atol=8)  # without correction the suppression stays
    assert (best["Internal standard"] != "(none)").all()
    assert (best["Deviation from 100 %"] < 15).all()


def test_metabolite_suspect_list_and_rt_from_logd():
    from jilfema.ms import compounds as mc
    from jilfema.ms import props as P
    from jilfema.ms import rtpredict as R
    from jilfema.ms import transform as tp
    par = mc.primary_compounds()
    par = par[par["Name"].isin(["Carbamazepine", "Venlafaxine", "Temazepam"])][["Name", "SMILES"]]
    known = pd.concat([mc.primary_compounds(), mc.example_suspects()], ignore_index=True)
    sl, prob = tp.suspect_list(par, tp.SCENARIOS["Metabolism (human / animal, phase I + II)"], 2, 10, known=known)
    assert not prob and sl["Parent"].nunique() == 3 and (sl["Type"] == "parent").sum() == 3
    assert {"phase I", "phase II"} <= set(sl["Type"])
    assert "Oxazepam" in set(sl["Name"]) and "O-Desmethylvenlafaxine" in set(sl["Name"])
    assert sl["[M+H]+ m/z"].notna().all()
    # log D: an acid is far less lipophilic at pH 7 than at pH 2.7; a base the other way round
    ibu = "CC(C)Cc1ccc(C(C)C(=O)O)cc1"
    assert P.log_d(ibu, 7.0) < P.log_d(ibu, 2.7) - 2
    ex = R.example_standards()
    f = R.fit(ex, R.MODELS[3], ph=2.7)
    assert f["ph"] == 2.7 and "logD" in f["coef"]
    back = R.from_json(R.to_json(f))
    p1 = R.predict(f, ex.head(3))["RT predicted"].to_numpy()
    p2 = R.predict(back, ex.head(3))["RT predicted"].to_numpy()
    assert np.allclose(p1, p2)


def test_imported_list_columns_and_online_completion():
    _home()
    from jilfema import online
    from jilfema.ms import compounds as MC
    from jilfema.ms import props as P
    MC.import_db(pd.DataFrame({"Name": ["Propranolol"], "SMILES": ["CC(C)NCC(O)COc1cccc2ccccc12"],
                               "CAS_RN": ["525-66-6"], "Use_groups": ["Pharmaceuticals; beta-blocker"]}), "SusDat")
    t, _ = P.table(["525-66-6"])
    assert t.iloc[0]["Compound"] == "Propranolol" and t.iloc[0]["Category/Use"].startswith("Pharmaceuticals")
    online.save_settings(lookups=True)
    t, _ = P.table(["metoprolol"])
    web = FakeWeb()
    t2, msgs = P.enrich_online(t, 7.0, opener=web)
    r = t2.iloc[0]
    assert not msgs and r["CAS No"] == "51384-51-1" and "beta-1" in r["Category/Use"]
    assert r["Log Kow"] == 1.88 and r["pKa"].startswith("9.7") and abs(r["Water solubility (mol/L)"] - 16.9 / 267.37) \
        < 1e-3
    assert r["Quantifier ion (m/z)"] == 116.107 and r["Fragment source"].startswith("MassBank")
    assert "Wildman" not in r["Sources"] and "Log Kow = 1.88 dimensionless: PubChem" in r["Sources"]
    assert "Property evidence" in r and "Reported (review)" in r["Property evidence"]
    assert all("pubchem.ncbi.nlm.nih.gov" in u or "massbank.eu" in u for u in web.urls)
    assert not any("51384" in u for u in web.urls[:1])  # only the name was sent first


def test_pages_in_the_app():
    _home()
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    at.selectbox(key="nav_workflow").select("Chemical & biological analysis").run(); at.radio(key="nav_page").set_value("💧 Water quality").run()
    at.selectbox(key="wq_function").set_value(
        "💊 Wastewater-based epidemiology (loads, consumption, metabolite/parent)").run()
    assert not at.exception, at.exception
    assert any("acute" not in m.value for m in at.caption)
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    at.radio(key="ms_step").set_value("3 · Identify unknowns & suspects").run()
    at.selectbox(key="ms_function").set_value("🧬 Transformation products & metabolites").run()
    at.radio(key="tp_how").set_value("Many parents → one suspect list").run()
    at.text_area(key="tp_many").input("carbamazepine\nvenlafaxine").run()
    at.button(key="tp_many_go").click().run()
    assert not at.exception, at.exception
    assert at.session_state["tp_many_res"][0]["Parent"].nunique() == 2


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
