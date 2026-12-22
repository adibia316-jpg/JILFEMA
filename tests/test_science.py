"""Mass accuracy, peak quality, retention-time prediction, online look-ups (mocked), updates, limit lists."""

import hashlib
import io
import json
import os
import sys
import tempfile
import zipfile

import numpy as np
import pandas as pd
import contextlib
import pathlib

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from jilfema.ms import chromqc as C  # noqa: E402
from jilfema.ms import massacc as MA  # noqa: E402
from jilfema.ms import quant as Q  # noqa: E402
from jilfema.ms import rtpredict as R  # noqa: E402


def home():
    """A fresh temporary home for settings, caches and logs (runs without pytest, as in CI)."""
    from jilfema import online, security
    tmp = pathlib.Path(tempfile.mkdtemp())
    security.HOME, security.LOG = str(tmp), str(tmp / "online_log.txt")
    online.SETTINGS, online.CACHE = str(tmp / "online.json"), str(tmp / "cache")
    return tmp


@contextlib.contextmanager
def raises(exc):
    try:
        yield
    except exc:
        return
    raise AssertionError(f"{exc.__name__} not raised")


def has_rdkit():
    try:
        import rdkit  # noqa: F401
        return True
    except ImportError:
        return False


# ------------------------------------------------------------------------------------------------ peak quality
def test_gaussian_peak_metrics_match_theory():
    t = np.arange(3, 7, 0.002)
    s = 0.03
    g = 1e5 * np.exp(-0.5 * ((t - 5) / s) ** 2)
    p = Q.integrate(t, g, 5, 0.3, smooth=1)
    assert abs(p["FWHM (min)"] / (2 * np.sqrt(2 * np.log(2)) * s) - 1) < 0.005
    assert abs(p["Width 5% (min)"] / (2 * np.sqrt(2 * np.log(20)) * s) - 1) < 0.02  # baseline at the bounds
    assert abs(p["Tailing (USP)"] - 1) < 0.01 and abs(p["Asymmetry (10%)"] - 1) < 0.01
    assert abs(p["Plates"] / (5.54 * (5 / (2.3548 * s)) ** 2) - 1) < 0.01


def test_tailing_peak_and_resolution():
    t = np.arange(3, 7, 0.002)
    e = Q.emg(t, 1e4, 5, 0.02, 0.03)
    p = Q.integrate(t, e, 5.03, 0.3, smooth=1)
    assert p["Tailing (USP)"] > 1.2 and p["Asymmetry (10%)"] > p["Tailing (USP)"]
    s = 0.03
    g = lambda mu, h: h * np.exp(-0.5 * ((t - mu) / s) ** 2)  # noqa: E731
    for dt in (0.15, 0.25):
        p = Q.integrate(t, g(5, 1e5) + g(5 + dt, 6e4), 5, 0.4, smooth=1)
        assert abs(p["Resolution"] / (1.18 * dt / (2 * 2.3548 * s)) - 1) < 0.05
    rows = C.peak_table(t, g(4, 1e5) + g(5, 5e4) + np.random.default_rng(1).normal(0, 50, len(t)), smooth=5)
    assert len(rows) == 2 and abs(rows[0]["RT"] - 4) < 0.01


def test_purity_and_suitability():
    t = np.linspace(4.8, 5.2, 80)
    a = np.exp(-0.5 * ((t - 5) / 0.03) ** 2)
    assert C.purity_r(t, a, t, 0.3 * a, 4.9, 5.1) > 0.999
    b = np.exp(-0.5 * ((t - 5.04) / 0.03) ** 2)  # co-eluting interference on the qualifier
    assert C.purity_r(t, a, t, b, 4.9, 5.1) < 0.9
    assert C.system_suitability({"Tailing (USP)": 2.5, "Plates": 1000, "Resolution": 3}) == ["tailing 2.50",
                                                                                               "plates 1000"]


# ------------------------------------------------------------------------------------------------ mass accuracy
def test_peak_mass_is_weighted_over_the_peak():
    t = np.linspace(4.8, 5.2, 41)
    y = 1e5 * np.exp(-0.5 * ((t - 5) / 0.03) ** 2)
    theo = 300.0
    rng = np.random.default_rng(2)
    mzs = theo * (1 + (2.0 + rng.normal(0, 3, len(t))) * 1e-6)  # +2 ppm bias, 3 ppm scan noise
    r = MA.peak_mass(t, y, mzs, 4.9, 5.1, theo)
    assert abs(r["Mass error (ppm)"] - 2.0) < 1.5 and r["m/z spread (ppm)"] > 1
    assert r["Scans with m/z"] > 10 and np.isfinite(r["m/z trend (ppm)"])


def test_quant_batch_reports_mass_error_and_shape():
    runs, samples, method, truth = Q.simulate_batch(n_samples=3, n_compounds=8)
    x, _ = Q.extract_many(runs, method)
    assert any(k[1] == "mz" for k in next(iter(x.values())))
    pk = Q.peaks(x, method, samples)
    d = pk[pk["Found"]]
    assert d["Mass error (ppm)"].abs().median() < 2 and d["FWHM (min)"].notna().all()
    cal, res, fits = Q.quantify(pk, samples, method)
    assert {"Mass error (ppm)", "Tailing (USP)", "Plates"} <= set(res.columns)
    o = MA.overall(res[res["Found"]])
    assert o["Within ±5 ppm (%)"] > 95
    assert not MA.summary(res[res["Found"]], "File").empty
    # saving and reopening keeps the m/z traces
    S = {"qb_xics": x, "qb_samples": samples}
    back = Q.batch_from_bytes(Q.batch_to_bytes(S))
    f = next(iter(x))
    k = next(k for k in x[f] if k[1] == "mz")
    assert np.allclose(back["qb_xics"][f][k][1], x[f][k][1], equal_nan=True, rtol=1e-6)


def test_recalibration_recovers_a_known_error():
    rng = np.random.default_rng(3)
    theo = rng.uniform(100, 900, 25)
    rt = rng.uniform(1, 12, 25)
    err = 3.0 - 4.0 * theo / 1000 + 0.2 * rt / 10  # ppm, depends on m/z and RT
    meas = theo * (1 + (err + rng.normal(0, 0.2, 25)) * 1e-6)
    meas[0] = theo[0] * (1 + 40e-6)  # a wrong reference
    fit = MA.fit_recalibration(meas, theo, rt, MA.MODELS[2])
    assert fit["dropped"] >= 1 and fit["rmse_after"] < 0.4 < fit["rmse_before"]
    assert fit["loo_rmse"] < 0.5
    new = rng.uniform(100, 900, 5)
    nrt = rng.uniform(1, 12, 5)
    m2 = new * (1 + (3.0 - 4.0 * new / 1000 + 0.2 * nrt / 10) * 1e-6)
    assert np.abs(MA.ppm(MA.apply(fit, m2, nrt), new)).max() < 0.5
    with raises(ValueError):
        MA.fit_recalibration(meas[:2], theo[:2], model=MA.MODELS[1])
    d = MA.drift(pd.DataFrame({"Mass error (ppm)": err, "m/z": theo, "RT": rt, "Height": 10 ** rng.uniform(3, 6, 25)}))
    assert d["r2"] > 0.99


def test_references_from_features_and_table_recalibration():
    from jilfema.ms import chem
    cmp_ = pd.DataFrame({"Name": ["Atrazine", "Caffeine", "Carbamazepine"],
                         "Formula": ["C8H14ClN5", "C8H10N4O2", "C15H12N2O"]})
    theo = [chem.ADDUCTS["[M+H]+"].mz(chem.monoisotopic_mass(chem.parse_formula(f))) for f in cmp_["Formula"]]
    table = pd.DataFrame({"mz": [m * (1 + 6e-6) for m in theo] + [250.1], "rt": [6, 2, 5, 3]})
    refs = MA.references_from_features(table, cmp_)
    assert len(refs) == 3 and np.allclose(refs["Error (ppm)"], 6, atol=0.01)
    fit = MA.fit_recalibration(refs["Measured m/z"], refs["Theoretical m/z"], model=MA.MODELS[0])
    t2 = MA.recalibrate_table(table, fit)
    assert np.allclose(MA.ppm(t2["mz"][:3], theo), 0, atol=0.05) and "mz (measured)" in t2


# ------------------------------------------------------------------------------------------------ RT prediction
def test_rt_models_cross_validation_and_saving():
    if not has_rdkit():
        return
    d = R.example_standards()
    f = R.fit(d, R.MODELS[0])
    assert f["rmse_cv"] < 0.7 and f["r2_cv"] > 0.9
    g = R.fit(d, R.MODELS[1])
    back = R.from_json(R.to_json(g))
    a, b = R.predict(g, d)["RT predicted"], R.predict(back, d)["RT predicted"]
    assert np.allclose(a, b)
    p = R.predict(g, smiles="CCCCCCCCCCCCCCCCCCCC(=O)O")  # far more lipophilic than the standards
    assert p["In domain"].iloc[0] is False or p["In domain"].iloc[0] == False  # noqa: E712
    with raises(ValueError):
        R.fit(d.head(3), R.MODELS[1])
    with raises(ValueError):
        R.to_json(R.fit(d, R.MODELS[2]))


def test_rt_projection_between_systems():
    rng = np.random.default_rng(5)
    other = np.sort(rng.uniform(1, 20, 25))
    mine = 0.5 + 0.6 * other + 0.01 * other ** 2 + rng.normal(0, 0.05, 25)
    p = R.projection(other, mine)
    assert p["rmse_cv"] < 0.2
    assert abs(R.project(p, [10.0])[0] - (0.5 + 6 + 1)) < 0.2


def test_rt_evidence_in_compound_ranking_and_annotation():
    if not has_rdkit():
        return
    from jilfema.ms import annotate as A
    from jilfema.ms import compounds as CMP
    m = R.fit(R.example_standards(), R.MODELS[0])
    # isomers C9H10ClN5O2-like test: two candidates with the same formula, different logP
    formulas = pd.DataFrame({"Formula": ["C8H14ClN5"], "Adduct": ["[M+H]+"], "Probability (%)": [100.0]})
    db = pd.DataFrame({"Name": ["Atrazine", "Isomer (polar)"], "Formula": ["C8H14ClN5", "C8H14ClN5"],
                       "SMILES": ["CCNc1nc(Cl)nc(NC(C)C)n1", "NCCCCNc1nc(Cl)nc(N)n1C"]})
    db = CMP.standardise(db)
    rt_atz = float(R.predict(m, smiles="CCNc1nc(Cl)nc(NC(C)C)n1")["RT predicted"].iloc[0])
    res, _ = CMP.rank_compounds(formulas, [db], rt=rt_atz, rt_model=m, use_insilico=False)
    assert res.iloc[0]["Name"] == "Atrazine" and res.iloc[0]["RT score"] > 0.9
    table = pd.DataFrame({"mz": [216.1010], "rt": [rt_atz], "S1": [1e5]}, index=["F1"])
    ann = A.annotate(table, ["S1"], dbs=[db], rt_model=m, use_insilico=False)
    top = A.best(ann).iloc[0]
    assert top["Name"] == "Atrazine" and top["RT source"] == "predicted"
    assert not str(top["Level"]).startswith("1")


# ------------------------------------------------------------------------------------------------ online
class _Resp(io.BytesIO):
    def __init__(self, data, url):
        super().__init__(data)
        self._url = url

    def geturl(self):
        return self._url

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


class _Opener:
    def __init__(self, answers):
        self.answers, self.urls = answers, []

    def open(self, req, timeout=None):
        url = req.full_url
        self.urls.append((url, req.data, dict(req.headers)))
        for k, v in self.answers.items():
            if k in url:
                return _Resp(json.dumps(v).encode(), url)
        raise AssertionError(url)


def test_online_is_off_by_default_and_refuses_other_sites():
    home()
    from jilfema import online, security
    with raises(online.OnlineOff):
        online.pubchem_formula("C8H14ClN5", opener=_Opener({}))
    online.save_settings(lookups=True)
    with raises(security.DownloadRefused):
        online.fetch("https://example.com/x.json")
    with raises(security.DownloadRefused):
        online.fetch("http://pubchem.ncbi.nlm.nih.gov/x")


def test_pubchem_lookups_send_only_the_formula_or_mass():
    h = home()
    from jilfema import online
    online.save_settings(lookups=True)
    prop = {"PropertyTable": {"Properties": [{"CID": 2256, "Title": "Atrazine", "MolecularFormula": "C8H14ClN5",
                                              "MonoisotopicMass": "215.0937", "SMILES": "CCNc1nc(Cl)nc(NC(C)C)n1",
                                              "InChIKey": "MXWJVTOOROXGIU-UHFFFAOYSA-N", "XLogP": 2.6}]}}
    op = _Opener({"fastformula/C8H14ClN5": prop, "esearch.fcgi": {"esearchresult": {"idlist": ["2256"]}},
                  "compound/cid/2256": prop})
    rows = online.pubchem_formula("C8H14ClN5", opener=op)
    assert rows[0]["Name"] == "Atrazine" and rows[0]["SMILES"]
    rows = online.pubchem_mass(215.0937, 5, opener=op)
    assert rows[0]["Identifier"] == "PubChem CID 2256"
    assert all(u.startswith("https://") for u, _, _ in op.urls)
    log = open(h / "online_log.txt", encoding="utf-8").read()
    assert "lookup" in log and "pubchem" in log
    n = len(op.urls)
    online.pubchem_formula("C8H14ClN5", opener=op)  # cached: not sent again
    assert len(op.urls) == n
    from jilfema.ms import compounds as CMP
    assert CMP.standardise(pd.DataFrame(rows), "online").iloc[0]["Formula"] == "C8H14ClN5"


def test_comptox_needs_a_key_and_hides_it_in_the_log():
    h = home()
    from jilfema import online
    online.save_settings(lookups=True)
    rows, err = online.candidates(formula="C8H14ClN5", services=("CompTox",), opener=_Opener({}))
    assert not rows and "API key" in err["CompTox"]
    online.save_settings(comptox_key="SECRET123")
    op = _Opener({"by-formula": ["DTXSID9020112"], "by-dtxsid": [
        {"preferredName": "Atrazine", "molFormula": "C8H14ClN5", "monoisotopicMass": 215.09, "smiles": "C",
         "dtxsid": "DTXSID9020112"}]})
    rows, err = online.candidates(formula="C8H14ClN5", services=("CompTox",), opener=op)
    assert rows[0]["Identifier"] == "DTXSID9020112" and not err
    assert any(h.get("X-api-key") == "SECRET123" for _, _, h in op.urls)
    assert "SECRET123" not in open(h / "online_log.txt", encoding="utf-8").read()


def test_gnps_peaklist_text():
    from jilfema import online
    txt = online.gnps_peaklist([100.5, 200.25], [10, 100], 300.1)
    assert txt.startswith("Precursor m/z: 300.1000") and "200.2500 100.0" in txt


# ------------------------------------------------------------------------------------------------ updates
def _release_zip(path, extra=None):
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("JILFEMA/jilfema/__init__.py", '__version__ = "9.9.9"\n')
        z.writestr("JILFEMA/NEW.txt", "new file")
        for n, d in (extra or {}).items():
            z.writestr(n, d)
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def test_update_check_and_install():
    tmp_path = home()
    from jilfema import online, updater
    assert updater.newer("v1.2.0", "1.1.9") and not updater.newer("1.0.0", "1.0.0")
    online.save_settings(updates=True)
    sha = "a" * 64
    rel = {"tag_name": "v9.9.9", "body": f"Notes\nSHA256: {sha}", "html_url": "https://github.com/x/y/releases/1",
           "assets": [{"name": "JILFEMA.zip", "browser_download_url": "https://github.com/x/y/JILFEMA.zip"},
                      {"name": "JILFEMA-desktop.zip", "browser_download_url": "https://github.com/x/d.zip"}]}
    info = updater.check("https://api.github.com/repos/x/y/releases/latest", opener=_Opener({"releases": rel}))
    assert info["newer"] and info["sha256"] == sha and info["zip_url"].endswith("/JILFEMA.zip")
    root = tmp_path / "app"
    (root / "jilfema").mkdir(parents=True)
    (root / "jilfema" / "__init__.py").write_text('__version__ = "1.0.0"\n')
    z = str(tmp_path / "rel.zip")
    good = _release_zip(z)
    with raises(Exception):
        updater.install(z, "0" * 64, root=str(root))
    assert "1.0.0" in (root / "jilfema" / "__init__.py").read_text()  # nothing changed
    monkey_backup = tmp_path / "backup"
    updater.BACKUP = str(monkey_backup)
    b = updater.install(z, good, root=str(root), version="1.0.0")
    assert "9.9.9" in (root / "jilfema" / "__init__.py").read_text() and (root / "NEW.txt").exists()
    assert "1.0.0" in open(os.path.join(b, "jilfema", "__init__.py")).read()
    updater.restore("1.0.0", root=str(root))
    assert "1.0.0" in (root / "jilfema" / "__init__.py").read_text()
    bad = str(tmp_path / "bad.zip")
    sha_bad = _release_zip(bad, {"../evil.py": "x"})
    with raises(Exception):
        updater.install(bad, sha_bad, root=str(root))
    assert not (tmp_path / "evil.py").exists()


# ------------------------------------------------------------------------------------------------ limits, maps
def test_limit_lists_import_and_units():
    tmp_path = home()
    from jilfema import ecotox as E
    E.LIMITS_DIR = str(tmp_path / "limits")
    df = pd.DataFrame({"Name": ["PFOA", "Diclofenac"], "CAS no": ["335-67-1", "15307-86-5"],
                       "AA-EQS (ng/L)": [4.4, 40], "MAC (µg/L)": [None, 0.1]})
    E.save_limits(df, "EU 2025 draft")
    assert E.saved_limits() == ["EU 2025 draft"]
    t = E.eqs_table("EU 2025 draft")
    assert list(t.columns) == E.EQS_COLUMNS
    assert np.isclose(t.loc[t["Substance"] == "Diclofenac", "AA-EQS (µg/L)"].iloc[0], 0.04)
    assert len(E.eqs_table()) == len(E.EQS)
    with raises(ValueError):
        E.standardise_limits(pd.DataFrame({"x": [1]}))
    from jilfema import online
    with raises(online.OnlineOff):
        E.fetch_limits("https://raw.githubusercontent.com/x/y/main/eqs.csv", "x")


def test_basemaps():
    from jilfema.modules import spatial_page as SP
    for b in SP.BASEMAPS[1:]:
        style, layers, credit = SP.basemap(b)
        assert style and credit
    assert SP.basemap(SP.BASEMAPS[3])[1][0]["source"][0].startswith("https://server.arcgisonline.com/")


def test_ms_tools_grouped_in_steps():
    from jilfema.modules import ms_ident as M
    tools = sum(M.STEPS.values(), [])
    assert sorted(tools) == sorted(M.FUNCTIONS) and len(tools) == len(set(tools))
    assert set(M.TOOL_HELP) == set(M.FUNCTIONS)


def test_pages_run():
    home()
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=240)
    at.run()
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    assert not at.exception, at.exception
    at.radio(key="ms_step").set_value("3 · Identify unknowns & suspects").run()
    assert not at.exception and at.selectbox(key="ms_function").value == "🧪 Non-target screening (many samples)"
    at.selectbox(key="ms_function").set_value("⏱️ Retention-time prediction").run()
    assert not at.exception, at.exception
    at.radio(key="rt_src").set_value("Example (30 micropollutants, simulated RTs)").run()
    at.button(key="rt_go").click().run()
    assert not at.exception, at.exception
    at.button(key="rt_use").click().run()
    assert not at.exception and "rt_model" in at.session_state
    # quantitation batch: mass accuracy and peak quality views
    at.radio(key="ms_step").set_value("2 · Quantify target compounds").run()
    assert at.selectbox(key="ms_function").value.startswith("📊")
    src = at.radio(key="qb_src")
    src.set_value(next(o for o in src.options if "imulated" in o and "MRM" not in o)).run()
    at.button(key="qb_example").click().run()
    assert not at.exception, at.exception
    at.button(key="qb_go").click().run()
    assert not at.exception, at.exception
    at.radio(key="qb_view").set_value("🎯 Mass accuracy").run()
    assert not at.exception, at.exception
    assert any("Mean (ppm)" in str(m.label) for m in at.metric)
    at.radio(key="qb_view").set_value("📐 Peak quality").run()
    assert not at.exception, at.exception
    assert any("Median per compound" in str(m.value) for m in at.markdown)


# ------------------------------------------------------------------------------------------------ ion identity, network
def _study_table():
    from jilfema.ms import features as F
    runs, info, truth = F.simulate_study()
    per = {n: F.detect(r) for n, r in runs.items()}
    table, _, _ = F.align(per)
    return runs, table, truth


def test_ion_identity_finds_adducts_and_isotopes():
    from jilfema.ms import network as N
    runs, table, truth = _study_table()
    t, E = N.ion_identity(table, list(runs), runs=runs)
    na = t[t["Ion"] == "[M+Na]+"]
    assert len(na) >= int(truth["na"].sum()) - 1
    for f in na.index:  # the [M+H]+ partner in the same group has the same neutral mass
        g = t[(t["IIN group"] == t.at[f, "IIN group"]) & (t["Ion"] == "[M+H]+")]
        assert len(g) and abs(g["Neutral mass"].iloc[0] - t.at[f, "Neutral mass"]) < 0.002
    assert (t["Isotope of"] != "").sum() >= 0.9 * len(truth)
    assert (t.loc[t["Ion"] != "", "Shape r"] > 0.9).all()
    assert N.neutral(N.ion_mz(300.0, "[2M+Na]+"), "[2M+Na]+") == 300.0 or \
        abs(N.neutral(N.ion_mz(300.0, "[2M+Na]+"), "[2M+Na]+") - 300.0) < 1e-9


def test_modified_cosine_and_molecular_network():
    from jilfema.ms import network as N
    frag = np.array([77.039, 91.054, 105.070, 119.086, 133.101, 150.091])
    it = np.array([30, 100, 60, 40, 20, 80.0])
    parent = (frag, it, 200.100)
    # hydroxylated product: fragments that keep the OH are shifted by +15.995, the others are the same
    tp = (np.array([77.039, 91.054, 105.070, 135.081, 149.096, 166.086]), it, 216.095)
    other = (np.array([60.04, 72.08, 88.07, 102.09, 130.12, 141.10]), it, 210.20)
    a = (*N._clean(*parent), parent[2])
    assert abs(N.modified_cosine(a, a)[0] - 1) < 1e-9
    E = N.molecular_network({"P": parent, "TP": tp, "X": other}, min_score=0.7, min_peaks=4)
    assert len(E) == 1 and set(E.iloc[0][["source", "target"]]) == {"P", "TP"}
    assert abs(abs(E.iloc[0]["delta m/z"]) - 15.995) < 0.01 and E.iloc[0]["matched"] == 6
    many = {f"F{k}": (frag, it * (1 + 0.01 * k), 200.1) for k in range(30)}
    E = N.molecular_network(many, top_k=5, max_cluster=10)
    assert max(len(c) for c in N.components(E)) <= 10
    assert all(((E["source"] == n) | (E["target"] == n)).sum() <= 5 for n in many)


def test_compare_with_other_software():
    from jilfema.ms import network as N
    rng = np.random.default_rng(8)
    mine = pd.DataFrame({"mz": rng.uniform(100, 800, 50), "rt": rng.uniform(1, 14, 50),
                         "S1": 10 ** rng.uniform(3, 6, 50)}, index=[f"F{k}" for k in range(50)])
    keep = mine.iloc[:40]
    mz = pd.DataFrame({"row ID": range(40), "row m/z": keep["mz"] * (1 + 2e-6), "row retention time": keep["rt"] + 0.02,
                       "S1.mzML Peak area": keep["S1"].values * 2.0 * rng.lognormal(0, 0.05, 40)})
    extra = pd.DataFrame({"row ID": [99], "row m/z": [999.9], "row retention time": [3.0], "S1.mzML Peak area": [1e4]})
    other = N.read_external(pd.concat([mz, extra], ignore_index=True))
    assert list(other.columns) == ["mz", "rt", "S1"]
    summary, m, per = N.compare_features(mine, other, ["S1"])
    assert summary["Found by both"] == 40 and summary["Only JILFEMA"] == 10 and summary["Only other"] == 1
    assert abs(per.iloc[0]["Median ratio"] - 2) < 0.1 and per.iloc[0]["r (log)"] > 0.99
    xc = N.read_external(pd.DataFrame({"mzmed": [200.1], "rtmed": [300.0], "S1": [5.0]}))
    assert abs(xc["rt"].iloc[0] - 5.0) < 1e-9  # XCMS seconds → minutes
    res = pd.DataFrame({"Compound": ["A", "A", "A", "B", "B", "B"], "Sample name": ["s1", "s2", "s3"] * 2,
                        "Concentration": [1, 2, 4, 10, 20, 40.0]})
    vendor = pd.DataFrame({"Name": ["A", "A", "A", "B", "B", "B"], "Sample": ["s1.raw", "s2.raw", "s3.raw"] * 2,
                           "Calc. Conc.": [1.1, 2.1, 4.2, 9, 19, 37.0]})
    j, per = N.compare_results(res, vendor)
    assert len(j) == 6 and abs(per.set_index("Compound").at["A", "Median ratio"] - 1.05) < 0.01


def test_nontarget_new_tabs_run():
    home()
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    at.radio(key="ms_step").set_value("3 · Identify unknowns & suspects").run()
    at.button(key="nt_example").click().run()
    at.button(key="nt_go").click().run()
    assert not at.exception, at.exception
    at.selectbox(key="nt_focus").select("Ion identity").run()
    at.button(key="nt_iin_go").click().run()
    assert not at.exception, at.exception
    assert any(m.label == "Compound groups" and int(m.value) > 5 for m in at.metric)
    at.selectbox(key="nt_focus").select("Molecular network").run()
    at.button(key="nt_mn_go").click().run()
    assert not at.exception, at.exception
    at.button(key="nt_auto").click().run()
    assert not at.exception, at.exception
    assert "mass deviation" in " ".join(c.value for c in at.caption)
    at.button(key="nt_go").click().run()
    at.selectbox(key="nt_focus").select("Quality").run()
    at.button(key="nt_drift_go").click().run()
    assert not at.exception, at.exception
    assert any("drift-corrected" in x.value for x in at.success)
    at.selectbox(key="nt_focus").select("Volcano").run()
    at.radio(key="nt_test").set_value("Moderated t-test (limma, empirical Bayes)").run()
    assert not at.exception, at.exception
    at.selectbox(key="nt_impute").set_value("Mixed: below detection → half minimum, random → random forest (MAI)").run()
    assert not at.exception, at.exception
    at.selectbox(key="nt_focus").select("PLS-DA / OPLS-DA").run()
    at.number_input(key="nt_pls_perm").set_value(20).run()
    at.button(key="nt_pls_go").click().run()
    assert not at.exception, at.exception
    assert any(m.label == "Q²" for m in at.metric)


# ------------------------------------------------------------------------------------------------ Bioconductor methods
def test_qc_drift_and_batch_correction():
    from jilfema.ms import qcstats as QS
    rng = np.random.default_rng(3)
    n = 30
    order = np.arange(n)
    typ = ["QC" if k % 5 == 0 else "Sample" for k in order]
    batch = ["1" if k < 15 else "2" for k in order]
    true = 10 ** rng.uniform(4, 6, 50)
    drift = np.exp(-0.5 * order / n) * np.where(np.array(batch) == "2", 0.7, 1.0)
    A = true[:, None] * drift[None, :] * rng.lognormal(0, 0.04, (50, n))
    names = [f"S{k}" for k in order]
    table = pd.DataFrame(A, columns=names)
    table["mz"], table["rt"] = 200.0, 5.0
    info = pd.DataFrame({"Sample": names, "Type": typ, "Order": order, "Batch": batch})
    c, rep = QS.drift_correct(table, info, names)
    assert rep["QC RSD before %"].median() > 25 and rep["QC RSD after %"].median() < 4
    smp = [x for x, t in zip(names, typ) if t == "Sample"]
    assert (c[smp].std(axis=1) / c[smp].mean(axis=1)).median() < 0.07
    with raises(ValueError):
        QS.drift_correct(table, info.assign(Type="Sample"), names)


def test_moderated_t_prior_and_power():
    from scipy import stats as SS
    from jilfema.ms import qcstats as QS
    rng = np.random.default_rng(1)
    s0, d0, df, n = 0.5, 6.0, 4, 20000
    sig2 = s0 ** 2 * d0 / rng.chisquare(d0, n)
    s2 = sig2 * rng.chisquare(df, n) / df
    a, b, _ = QS.squeeze_var(s2, df)
    assert abs(a / s0 ** 2 - 1) < 0.05 and abs(b / d0 - 1) < 0.15
    La, Lb = rng.normal(0, 1, (2000, 3)), rng.normal(0, 1, (2000, 3))
    Lb[:100] += 2
    t, p, _ = QS.moderated_t(La, Lb)
    _, p2 = SS.ttest_ind(Lb, La, axis=1)
    assert (p[:100] < 0.01).mean() > 2 * (p2[:100] < 0.01).mean()  # more power with 3 replicates
    assert (p[100:] < 0.01).mean() < 0.02  # false positives near 1 %
    assert np.all(np.sign(t[:100]) > 0) or (np.sign(t[:100]) > 0).mean() > 0.95


def test_opls_equals_pls_fit_and_permutation():
    from jilfema.ms import qcstats as QS
    rng = np.random.default_rng(1)
    X = rng.normal(size=(20, 30))
    y = np.r_[np.zeros(10), np.ones(10)]
    X[y == 1, :5] += 1.5
    o = QS.plsda(X, y, "OPLS-DA", permutations=30)
    p = QS.plsda(X, y, "PLS-DA", n_comp=2, permutations=30)
    assert abs(o["R2Y"] - p["R2Y"]) < 1e-9  # OPLS 1+1 predicts as PLS with 2 components
    assert o["Q2"] > 0.3 and o["p Q2"] < 0.1
    assert set(np.argsort(o["vip"])[::-1][:4]) <= set(range(7))
    n = QS.plsda(rng.normal(size=(20, 30)), y, "OPLS-DA", permutations=30)
    assert n["Q2"] < 0.2 and n["p Q2"] > 0.1


def test_precursor_purity():
    from jilfema.ms import qcstats as QS
    from jilfema.ms.io import Run, Spectrum
    ms1 = Spectrum(mz=np.array([299.5, 300.1000, 301.1034, 300.3]), intensity=np.array([0, 1000.0, 200, 300]),
                   ms_level=1, rt=1.0)
    ms2 = Spectrum(mz=np.array([100.0]), intensity=np.array([10.0]), ms_level=2, rt=1.01, precursor_mz=300.1)
    ms2.meta = {"isolation": (299.6, 301.6)}
    p, others = QS.precursor_purity(Run("x", [ms1, ms2], "test"), 1)
    assert abs(p - 1200 / 1500) < 1e-9 and others == 1


def test_estimate_settings_and_run_metrics():
    from jilfema.ms import features as F
    from jilfema.ms import qcstats as QS
    runs, info, _ = F.simulate_study()
    est = QS.estimate_parameters(runs["QC_1"])
    assert 1.0 < est["Mass deviation (ppm, SD)"] < 3.5  # simulated 2 ppm
    assert 0.06 < est["Peak width FWHM (min)"] < 0.12  # simulated σ 0.025–0.05 min
    types = dict(zip(info["Sample"], info["Type"]))
    assert (QS.run_metrics(runs, types=types)["Outlier"] == "").all()
    runs["Cont_1"].spectra = runs["Cont_1"].spectra[:700]
    d = QS.run_metrics(runs, types=types)
    assert "MS1 scans (low)" in d.set_index("Injection").at["Cont_1", "Outlier"]
    assert (d.set_index("Injection").drop("Cont_1")["Outlier"] == "").all()


def test_imputation_methods_fit_their_kind_of_missing_value():
    from jilfema.ms import qcstats as QS
    rng = np.random.default_rng(0)
    Fm, Sm = rng.normal(size=(120, 3)), rng.normal(size=(3, 20))
    L = 16 + rng.normal(0, 1.5, (120, 1)) + Fm @ Sm * 0.6 + rng.normal(0, 0.3, (120, 20))

    def err(M, m):
        out = QS.impute(pd.DataFrame(np.where(M, 0, 2 ** L)), m).to_numpy()
        assert not np.isnan(out).any()
        return np.sqrt(np.mean((out[M] - L[M]) ** 2)) / np.std(L[M])
    mcar = rng.random(L.shape) < 0.08
    mnar = L < np.quantile(L, 0.10)
    assert err(mcar, QS.IMPUTE[2]) < err(mcar, QS.IMPUTE[1]) < err(mcar, QS.IMPUTE[0])  # RF < kNN < half-min
    assert err(mnar, QS.IMPUTE[0]) < err(mnar, QS.IMPUTE[1])  # below detection: half-minimum beats kNN
    both = mcar | mnar
    assert err(both, QS.IMPUTE[4]) < err(both, QS.IMPUTE[0]) and err(both, QS.IMPUTE[4]) < err(both, QS.IMPUTE[3])
    q = QS.impute(pd.DataFrame(np.where(mnar, 0, 2 ** L)), QS.IMPUTE[3]).to_numpy()
    obs_min = np.nanmin(np.where(mnar, np.nan, L), axis=0)
    assert (q[mnar] <= np.repeat(obs_min[None, :], L.shape[0], 0)[mnar] + 0.5).mean() > 0.9  # QRILC: left tail


def test_wavelet_peak_picking():
    from jilfema.ms import features as F
    runs, info, truth = F.simulate_study()
    per = {n: F.detect(r, method=F.PEAK_METHODS[1]) for n, r in runs.items()}
    tab, _, _ = F.align(per)
    hit = sum(len(tab[(abs(tab["mz"] - c["mz"]) / c["mz"] * 1e6 < 10) & (abs(tab["rt"] - c["rt"]) < 0.4)]) > 0
              for _, c in truth.iterrows())
    assert hit == len(truth)
    rng = np.random.default_rng(4)
    n = 400
    rt, idx = np.arange(n) * 0.01, np.arange(n)
    false = {m: 0 for m in F.PEAK_METHODS}
    for _ in range(20):
        y = 3000 * np.exp(-0.5 * ((rt - 2) / 0.05) ** 2) + rng.exponential(600, n) + rng.normal(0, 300, n).clip(0)
        for m in F.PEAK_METHODS:
            pk = F.peaks_in_trace(rt, idx, np.full(n, 200.0), y, 500, 5, 3, method=m)
            false[m] += sum(abs(p["rt"] - 2) >= 0.05 for p in pk)
    assert false[F.PEAK_METHODS[1]] < 0.6 * false[F.PEAK_METHODS[0]]  # fewer false peaks in noise


# ------------------------------------------------------------------------------------------------ Bioconductor list 1–8
def _drift_data(seed=3):
    rng = np.random.default_rng(seed)
    n = 30
    order = np.arange(n)
    typ = ["QC" if k % 5 == 0 else "Sample" for k in order]
    true = 10 ** rng.uniform(4, 6, 50)
    bio = rng.lognormal(0, 0.5, (50, n))  # biological variation of the samples
    bio[:, [k for k in order if typ[k] == "QC"]] = 1.0
    A = true[:, None] * bio * np.exp(-0.5 * order / n)[None, :] * rng.lognormal(0, 0.04, (50, n))
    names = [f"S{k}" for k in order]
    table = pd.DataFrame(A, columns=names, index=[f"F{k}" for k in range(50)])
    table["mz"], table["rt"] = 200.0, 5.0
    info = pd.DataFrame({"Sample": names, "Type": typ, "Order": order, "Batch": "1"})
    return table, info, names


def test_notame_quality_flags_and_spline_drift():
    from jilfema.ms import qcstats as QS
    table, info, names = _drift_data()
    c, rep = QS.drift_correct(table, info, names, method=QS.DRIFT_METHODS[1])
    assert rep["QC RSD before %"].median() > 10 and rep["QC RSD after %"].median() < 5
    q = QS.qc_quality(c, info, names)
    qc = [x for x, t in zip(names, info["Type"]) if t == "QC"]
    smp = [x for x, t in zip(names, info["Type"]) if t == "Sample"]
    f = q.index[0]
    v = c.loc[f, qc].astype(float)
    assert abs(q.at[f, "RSD (%)"] - 100 * v.std(ddof=1) / v.mean()) < 1e-9
    assert abs(q.at[f, "D-ratio (%)"] - 100 * v.std(ddof=1) / c.loc[f, smp].astype(float).std(ddof=1)) < 1e-9
    assert (q["D-ratio* (%)"] < 40).mean() > 0.9  # QCs vary much less than the samples
    bad = c.copy()
    bad.loc["F0", qc] = bad.loc["F0", qc].to_numpy() * np.array([0.3, 1, 2.5, 0.5, 1.8, 1])
    flags = QS.qc_flags(QS.qc_quality(bad, info, names))
    assert "RSD" in flags["F0"] and (flags.drop("F0") == "").mean() > 0.9
    d = QS.cohens_d(np.array([[0, 1, 2.0]]), np.array([[2, 3, 4.0]]))
    assert abs(d[0] - 2.0) < 1e-9


def test_massql_search():
    from jilfema.ms import massql as MQ
    from jilfema.ms.io import Run, Spectrum
    sp = []
    sp.append(Spectrum(mz=np.array([300.1, 302.097, 350.0]), intensity=np.array([1000.0, 330, 50]), ms_level=1,
                       rt=1.0, polarity="negative"))
    sp.append(Spectrum(mz=np.array([68.9952, 118.992, 200.0]), intensity=np.array([50.0, 10, 100]), ms_level=2,
                       rt=1.01, precursor_mz=412.966, polarity="negative"))
    sp.append(Spectrum(mz=np.array([137.0, 200.0]), intensity=np.array([100.0, 30]), ms_level=2, rt=2.0,
                       precursor_mz=313.0321, polarity="negative"))  # loses 176.0321 → 137.0
    sp.append(Spectrum(mz=np.array([300.1, 302.097]), intensity=np.array([1000.0, 40]), ms_level=1, rt=3.0,
                       polarity="negative"))
    runs = {"r": Run("r", sp, "t")}
    h = MQ.search(runs, MQ.EXAMPLES["PFAS: CF₃⁻ or C₂F₅⁻ fragment (negative)"])
    assert list(h["Scan"]) == [1]
    assert list(MQ.search(runs, MQ.EXAMPLES["Glucuronides: neutral loss of 176.0321"])["Scan"]) == [2]
    assert list(MQ.search(runs, MQ.EXAMPLES["One chlorine: MS1 ion with an M+2 at 32 %"])["Scan"]) == [0]
    assert MQ.search(runs, "QUERY scaninfo(MS2DATA) WHERE MS2PROD=68.9952:INTENSITYPERCENT=80").empty
    assert list(MQ.search(runs, "QUERY scaninfo(MS2DATA) WHERE RTMIN=1.5")["Scan"]) == [2]
    with raises(ValueError):
        MQ.parse("SELECT * FROM x")


def test_combine_two_feature_tables():
    from jilfema.ms import combine as CB
    rng = np.random.default_rng(2)
    n = 300
    x = pd.DataFrame({"mz": rng.uniform(100, 900, n), "rt": rng.uniform(1, 15, n)}, index=[f"X{k}" for k in range(n)])
    x["A1"] = 10 ** rng.uniform(3, 7, n)
    keep = rng.random(n) < 0.85
    y = pd.DataFrame({"mz": x["mz"][keep] * (1 + 3e-6), "rt": 0.5 + 0.8 * x["rt"][keep] + 0.02 * x["rt"][keep] ** 2})
    y["B1"] = x["A1"][keep].to_numpy() * 1.7 * rng.lognormal(0, 0.2, keep.sum())
    y.index = [f"Y{k}" for k in range(len(y))]
    extra = pd.DataFrame({"mz": rng.uniform(100, 900, 20), "rt": rng.uniform(1, 15, 20), "B1": 1e4},
                         index=[f"Yx{k}" for k in range(20)])
    y = pd.concat([y, extra])
    out, rep = CB.combine(x, y, ["A1"], ["B1"], ppm=10, rt_tol=0.2)
    truth = dict(zip(x.index[keep], y.index[:keep.sum()]))
    right = sum(truth.get(a) == b for a, b in zip(out["Feature X"], out["Feature Y"]))
    assert right / keep.sum() > 0.95 and len(out) - right < 0.03 * len(out)
    assert rep["RT map error (min, LOO)"] < 0.1


def test_pqn_glog_outliers_and_feature_selection():
    from jilfema.ms import qcstats as QS
    rng = np.random.default_rng(5)
    base = 10 ** rng.uniform(3, 6, 200)
    dil = np.array([1, 0.5, 2, 1.3, 0.8, 1, 0.6, 1.7])
    A = pd.DataFrame(base[:, None] * dil[None, :] * rng.lognormal(0, 0.05, (200, 8)))
    A.iloc[:10, 3] *= 20  # a few large real changes in one sample
    _, f = QS.pqn(A)
    assert np.allclose(f / f.iloc[0], dil / dil[0], rtol=0.06)
    x = np.array([1e6, 1e4, 0.0])
    g = QS.glog(x, lam=100.0)
    assert abs(g[0] - np.log2(1e6)) < 1e-3 and np.isfinite(g[2]) and g[0] > g[1] > g[2]
    L = rng.normal(size=(30, 40))
    L[7] += 6  # one odd sample
    ol = QS.sample_outliers(L)
    assert ol.at[7, "Outlier"] and (ol.drop(7)["Outlier"] == "").mean() > 0.85
    X = rng.normal(size=(40, 60))
    y = np.r_[["A"] * 20, ["B"] * 20]
    X[y == "B", :3] += 2
    for m in ("Elastic net (logistic)", "Random forest"):
        r = QS.feature_selection(X, y, m)
        assert r["accuracy"] > 0.8 and set(np.argsort(r["importance"])[::-1][:3]) == {0, 1, 2}
    r = QS.feature_selection(rng.normal(size=(40, 60)), y, "Random forest")
    assert r["accuracy"] < 0.75


def test_structure_similarity_and_clusters():
    if not has_rdkit():
        return
    from jilfema.ms import structsim as SS
    atz, sim, dcf = "CCNc1nc(Cl)nc(NC(C)C)n1", "CCNc1nc(Cl)nc(NCC)n1", "OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl"
    assert SS.tanimoto(atz, atz) == 1.0 and SS.tanimoto(atz, sim) > SS.tanimoto(atz, dcf)
    t = pd.DataFrame({"Name": ["Atrazine", "Simazine", "Diclofenac", "bad"], "SMILES": [atz, sim, dcf, "xx"]})
    hits = SS.similar(sim, t, 0.3)
    assert list(hits["Name"])[:2] == ["Simazine", "Atrazine"] and "bad" not in set(hits["Name"])
    lab, centre = SS.butina(t["SMILES"].tolist(), 0.4)
    assert lab[0] == lab[1] != lab[2] and lab[3] == 0 and centre.sum() == 2


def test_gc_retention_index_and_sim_ions():
    from jilfema.ms import gcms as G
    alk = pd.DataFrame({"Carbon": [10, 11, 12], "RT": [5.0, 6.0, 7.5]})
    ri, ex = G.retention_index([5.0, 5.5, 6.75, 8.0], alk)
    assert np.allclose(ri[:3], [1000, 1050, 1150]) and ex.tolist() == [False, False, False, True]
    ri, _ = G.retention_index([np.sqrt(5.0 * 6.0)], alk, G.METHODS[1])
    assert abs(ri[0] - 1050) < 1e-9  # Kováts: geometric mean is halfway
    targets = [{"Name": "A", "RT": 10.0, "Spectrum": [(200, 100), (173, 80), (58, 50)]},
               {"Name": "B", "RT": 10.1, "Spectrum": [(201, 100), (173, 60), (68, 30)]},
               {"Name": "C", "RT": 15.0, "Spectrum": [(214, 100), (173, 40)]}]
    out = G.sim_ions(targets, 2).set_index("Name")
    assert out.at["A", "Quantifier"] == 200 and "173" in out.at["A", "Shared ions dropped"]
    assert out.at["C", "Qualifiers"].startswith("173")  # not co-eluting: 173 allowed


def test_consensus_spectrum():
    from jilfema.ms import tools as T
    a = ([100.0, 150.001, 200.0], [100.0, 50, 10])
    b = ([100.002, 150.0, 233.0], [90.0, 60, 5])
    c = ([100.0, 150.0, 201.0], [100.0, 40, 8])
    m, i = T.consensus_spectrum([a, b, c], tol=0.01, min_frac=0.5)
    assert len(m) == 2 and abs(m[0] - 100.0007) < 1e-3 and abs(i[1] - (50 + 60 / 0.9 + 40) / 3) < 1e-6


def test_massbank_records_library():
    from jilfema.ms import library as L
    rec = (
        "ACCESSION: MSBNK-T-1\nRECORD_TITLE: Atrazine; [M+H]+\nCH$NAME: Atrazine\nCH$NAME: other name\n"
        "CH$FORMULA: C8H14ClN5\nCH$SMILES: CCNc1nc(Cl)nc(NC(C)C)n1\nCH$LINK: INCHIKEY MXWJVTOOROXGIU-UHFFFAOYSA-N\n"
        "AC$MASS_SPECTROMETRY: ION_MODE POSITIVE\nAC$CHROMATOGRAPHY: RETENTION_TIME 6.1 min\n"
        "MS$FOCUSED_ION: PRECURSOR_M/Z 216.1010\nMS$FOCUSED_ION: PRECURSOR_TYPE [M+H]+\nPK$NUM_PEAK: 2\n"
        "PK$PEAK: m/z int. rel.int.\n  174.0541 9990 999\n  216.1010 3000 300\n//\n")
    d = home()
    L.LIB_DIR = str(d / "lib")
    folder = d / "mb"
    folder.mkdir()
    (folder / "a.txt").write_text(rec)
    (folder / "b.txt").write_text(rec.replace("MSBNK-T-1", "MSBNK-T-2").replace("216.1010 3000", "216.1010 3500"))
    assert L.is_massbank(str(folder / "a.txt")) and L.is_massbank(str(folder))
    meta, peaks = next(L.iter_massbank(str(folder / "a.txt")))
    assert meta["name"] == "Atrazine" and meta["precursormz"] == "216.1010" and meta["retentiontime"] == "6.1"
    assert peaks == [(174.0541, 9990.0), (216.101, 3000.0)]
    with zipfile.ZipFile(d / "mb.zip", "w") as z:
        z.write(folder / "a.txt", "a.txt")
        z.write(folder / "b.txt", "b.txt")
    n = L.build_index(str(d / "mb.zip"))
    assert L.installed()[n] == 2
    hits = L.search([L.Library(n)], np.array([174.0541, 216.101]), np.array([999.0, 300]), 216.101)
    assert hits.iloc[0]["Name"] == "Atrazine" and hits.iloc[0]["Score"] > 0.95


def test_new_tools_run_in_the_app():
    home()
    from streamlit.testing.v1 import AppTest
    from jilfema.ms import features as F
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    runs, _, _ = F.simulate_study()
    at.session_state["ms_runs"] = {k: runs[k] for k in list(runs)[:2]}
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    at.radio(key="ms_step").set_value("3 · Identify unknowns & suspects").run()
    for tool in ("🔍 Fragment & neutral-loss search (MassQL)", "🧬 Structure similarity & clustering",
                 "📏 GC-MS retention index & SIM ions"):
        at.selectbox(key="ms_function").set_value(tool).run()
        assert not at.exception, (tool, at.exception)
    at.selectbox(key="ms_function").set_value("🔍 Fragment & neutral-loss search (MassQL)").run()
    at.button(key="mq_go").click().run()
    assert not at.exception, at.exception
    at.selectbox(key="ms_function").set_value("🧪 Non-target screening (many samples)").run()
    at.button(key="nt_example").click().run()
    at.button(key="nt_go").click().run()
    at.checkbox(key="nt_notame").check().run()
    at.selectbox(key="nt_focus").select("PCA").run()
    at.selectbox(key="nt_norm").set_value("PQN (probabilistic quotient)").run()
    at.selectbox(key="nt_trans").set_value("glog (generalised log)").run()
    assert not at.exception, at.exception
    at.selectbox(key="nt_focus").select("Feature selection (ML)").run()
    at.button(key="nt_fs_go").click().run()
    assert not at.exception, at.exception
    assert any(m.label == "Cross-validated accuracy" for m in at.metric)


# ------------------------------------------------------------------------------------------------ data review, method comparison
def test_data_review_view_and_integration():
    home()
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    at.radio(key="ms_step").set_value("2 · Quantify target compounds").run()
    src = at.radio(key="qb_src")
    src.set_value(next(o for o in src.options if "imulated" in o and "MRM" not in o)).run()
    at.button(key="qb_example").click().run()
    at.button(key="qb_go").click().run()
    assert at.radio(key="qb_view").value.startswith("📋") and not at.exception, at.exception
    at.button(key="qb_dr_two").click().run()
    assert [(w["name"],w["width"]) for w in at.session_state["qb_dr_wins"] if w["state"]=="open"] == [
        ("Quan peak",2),("Calibration curve",2)]
    at.button(key="qb_dr_four").click().run()
    assert len([w for w in at.session_state["qb_dr_wins"] if w["state"]=="open"]) == 4
    assert all(w["width"]==1 for w in at.session_state["qb_dr_wins"] if w["state"]=="open")
    assert not at.exception, at.exception
    S = at.session_state
    c = S["qb_meth_used"]["Compound"].iloc[0]
    f = next(x for x, t in zip(S["qb_samples"]["File"], S["qb_samples"]["Type"]) if t == "Standard")
    S["qb_dr_file"], S["qb_dr_ver"] = f, 7
    at.run()
    r = next(x for x in at.radio if x.key and x.key.startswith(f"qb_dr_mode_{c}_{f}"))
    r.set_value("Manual").run()
    at.button(key=f"qb_dr_go_{c}_{f}").click().run()
    assert (f, c) in S["qb_override"] and not at.exception, at.exception
    assert any("manual" in x.value for x in at.caption)
    at.button(key=f"qb_dr_all_{c}").click().run()
    n = sum(1 for k in S["qb_override"] if k[1] == c)
    assert n == len(S["qb_samples"])
    at.button(key=f"qb_dr_autoall_{c}").click().run()
    assert not any(k[1] == c for k in S["qb_override"])
    S["qb_excl"] = {(f, c)}
    at.selectbox(key="qb_dr_preset").set_value("All windows").run()
    assert not at.exception, at.exception
    at.button(key="qb_dr_m_Ion overlay").click().run()  # minimise to the dock
    assert any(w["state"] == "min" for w in S["qb_dr_wins"]) and not at.exception, at.exception
    at.button(key="qb_dr_restore_Ion overlay").click().run()
    at.button(key="qb_dr_r_Quan peak").click().run()  # move right
    assert S["qb_dr_wins"][0]["name"] != "Quan peak" and not at.exception
    at.button(key="qb_dr_w_Calibration curve").click().run()
    at.toggle(key="qb_dr_is_overlay").set_value(True).run()
    at.toggle(key="qb_dr_q_overlay").set_value(True).run()
    assert not at.exception, at.exception
    sb = next(x for x in at.selectbox if x.key and x.key.startswith(f"qb_dr_cw_{c}_"))
    sb.set_value("1/x²").run()
    assert S["qb_percmp"][c][1] == "1/x²" and not at.exception, at.exception
    assert S["qb_last"][0].set_index("Compound").at[c, "Weighting"] == "1/x²"
    S["qb_dr_cmp"], S["qb_dr_ver"] = "Carbamazepine", 50
    at.run()
    assert not at.exception, at.exception
    assert any("expected" in x.value and "m/z 194.0964" in x.value for x in at.caption)
    from jilfema.modules import quant_page as QP
    assert QP._status("", False) == "No flags" and QP._status("not found", False, "Blank") == "No flags"
    assert QP._status("not found", False, "Sample") == "Problem" and QP._status("< LOQ", False) == "Review"
    assert QP._status("", True) == "Excluded"


def test_method_comparison():
    from scipy import stats as SS
    from statsmodels.stats.weightstats import ttost_paired
    from jilfema import methodcomp as MC
    rng = np.random.default_rng(2)
    x = np.linspace(1, 100, 30)
    y = 1.05 * x + 2 + rng.normal(0, 0.5, 30)
    pb = MC.passing_bablok(x, y)
    ts = SS.theilslopes(y, x)  # identical to Passing–Bablok when no pairwise slope is below −1
    assert abs(pb["slope"] - ts.slope) < 1e-12 and abs(pb["intercept"] - np.median(y - ts.slope * x)) < 1e-12
    assert pb["slope CI"][0] < 1.05 < pb["slope CI"][1] and pb["cusum p (linearity)"] > 0.05
    d = MC.deming(x, y, 1.0)
    X = np.c_[x - x.mean(), y - y.mean()]
    v = np.linalg.svd(X)[2][-1]  # total least squares (orthogonal) = Deming with λ = 1
    assert abs(d["slope"] - (-v[0] / v[1])) < 1e-9
    xx, yy = rng.uniform(1, 100, 40), None
    yy = xx + rng.normal(0, 2, 40)
    t = MC.tost(xx, yy, 2.0)
    assert abs(t["p (TOST)"] - ttost_paired(yy, xx, -2.0, 2.0)[0]) < 1e-12
    ba = MC.bland_altman(xx, yy)
    assert abs(ba["bias"] - np.mean(yy - xx)) < 1e-12 and ba["lower LoA"] < 0 < ba["upper LoA"]
    curved = MC.passing_bablok(x, 0.02 * x ** 2 + rng.normal(0, 0.3, 30))
    assert curved["cusum p (linearity)"] < 0.05


def test_qaqc_rules_limits_groups_reinjection():
    from jilfema.ms import qaqc as QA
    files = ["Std_hi", "Blank_after", "S1", "S1_dup", "S1_spike", "QC1", "Blank2"]
    types = ["Standard", "Blank", "Sample", "Sample", "Sample", "QC", "Blank"]
    samples = pd.DataFrame({"File": files, "Sample name": files, "Type": types,
                            "Spike of": ["", "", "", "", "S1", "", ""], "Spike added": [None, None, None, None, 5.0,
                                                                                         None, None]})
    rows = []
    vals = {"A": [50, 0.8, 2.0, 2.9, 6.5, 12.5, 0.0], "B": [50, 0.0, 120.0, 118.0, 124.0, 10.2, 0.05]}
    for c, v in vals.items():
        for f, t, x in zip(files, types, v):
            rows.append({"File": f, "Sample name": f, "Type": t, "Compound": c, "Found": x > 0,
                         "Response": x, "Raw response": x, "Calculated": x, "Concentration": x,
                         "Nominal": 50.0 if t == "Standard" else (10.0 if t == "QC" else np.nan),
                         "Accuracy %": 100.0 if t == "Standard" else (x * 10 if t == "QC" else np.nan),
                         "Flags": "above range" if x > 60 else ""})
    res = pd.DataFrame(rows)
    method = pd.DataFrame({"Compound": ["A", "B"], "Is internal standard": [False, False], "Group": ["G", "G"],
                           "Limit": [3.0, 100.0]})
    cal = pd.DataFrame({"Compound": ["A", "B"], "R²": [0.999, 0.98], "LOQ": [0.5, 0.5]})
    ch = QA.check(res, cal, method, samples)
    get = lambda rule, c: ch[(ch["Rule"] == rule) & (ch["Compound"] == c)]  # noqa: E731
    assert get("Calibration R²", "B")["Result"].iloc[0] == "fail" and get("Calibration R²", "A")["Result"].iloc[0] == "pass"
    co = get("Carry-over", "A")
    assert len(co) == 1 and abs(co["Value"].iloc[0] - 1.6) < 1e-9 and co["Result"].iloc[0] == "fail"
    bl = get("Blank contamination", "A")
    assert set(bl["Result"]) == {"fail", "pass"}  # 0.8 > 0.3 × LOQ; the second blank is clean
    dup = get("Duplicate RPD", "A")
    assert len(dup) == 1 and abs(dup["Value"].iloc[0] - 100 * 0.9 / 2.45) < 1e-9 and dup["Result"].iloc[0] == "fail"
    sp = get("Spike recovery", "A")
    assert abs(sp["Value"].iloc[0] - 90.0) < 1e-9 and sp["Result"].iloc[0] == "pass"
    qc = get("QC / check standard", "A")
    assert qc["Result"].iloc[0] == "fail" and get("QC / check standard", "B")["Result"].iloc[0] == "pass"
    ex = QA.exceedances(res, method)
    assert set(zip(ex["Sample name"], ex["Compound"])) == {("S1_spike", "A"), ("S1", "B"), ("S1_dup", "B"),
                                                           ("S1_spike", "B")}
    gt = QA.group_totals(res, method, cal, "0").set_index("Sample name")
    assert abs(gt.at["S1", "Σ G"] - 122.0) < 1e-9
    rl = QA.reinjection_list(res, cal, ch)
    assert any("1:5" in a for a in rl.loc[rl["Injection"] == "S1", "Action"])  # 120 / (0.5 × 50) = 4.8 → 1:5
    assert any("blank" in a for a in rl["Action"])


def test_qaqc_and_comparative_views_run():
    home()
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    at.radio(key="ms_step").set_value("2 · Quantify target compounds").run()
    src = at.radio(key="qb_src")
    src.set_value(next(o for o in src.options if "imulated" in o and "MRM" not in o)).run()
    at.button(key="qb_example").click().run()
    at.button(key="qb_go").click().run()
    at.radio(key="qb_view").set_value("✅ QA/QC, limits & groups").run()
    assert not at.exception, at.exception
    assert any("results above their limit" in e.value for e in at.error)
    at.radio(key="qb_view").set_value("📊 Comparative view").run()
    assert not at.exception, at.exception
    at.radio(key="qb_cv_mode").set_value("Stacked").run()
    assert not at.exception, at.exception


def test_mass_list_mapping_and_templates():
    from jilfema.modules import quant_page as QP
    cols = ["Analyte Name", "Precursor m/z", "Retention Time", "ISTD", "Compound Type", "Class", "MRL"]
    assert QP._guess_col(cols, QP.MAP_FIELDS["Compound"], set()) == "Analyte Name"
    assert QP._guess_col(cols, QP.MAP_FIELDS["RT (min)"], set()) == "Retention Time"
    assert QP._guess_col(cols, QP.MAP_FIELDS["Internal standard"], set()) == "ISTD"
    assert QP._guess_col(cols, QP.MAP_FIELDS["Group"], set()) == "Class"
    assert QP._guess_col(cols, QP.MAP_FIELDS["Limit"], set()) == "MRL"
    from jilfema.ms import quant as Q
    m = Q.prepare_method(pd.DataFrame({"Compound": ["A", "A-d5"], "Formula": ["C8H14ClN5", ""],
                                       "m/z": [None, 221.13], "Is internal standard": [False, True],
                                       "More qualifier m/z": ["174.05; 146.02", ""]}))
    assert Q.extra_qualifiers(m.iloc[0]) == [("qual2", 174.05), ("qual3", 146.02)] and m.at[1, "Group"] == ""


def test_focused_display_and_sample_types_in_review():
    home()
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    at.radio(key="ms_step").set_value("2 · Quantify target compounds").run()
    src = at.radio(key="qb_src")
    src.set_value(next(o for o in src.options if "imulated" in o and "MRM" not in o)).run()
    at.button(key="qb_example").click().run()
    at.button(key="qb_go").click().run()
    assert at.toggle(key="qb_focus").value and not at.exception, at.exception
    assert any("Batch setup" in e.label for e in at.expander)
    S = at.session_state
    sl = S["qb_samples"].copy()
    f = sl.loc[sl["Type"] == "Standard", "File"].iloc[-1]
    c = S["qb_meth_used"]["Compound"].iloc[0]
    n_before = S["qb_last"][0].set_index("Compound").at[c, "n"]
    sl.loc[sl["File"] == f, "Type"] = "Skip"
    S["qb_samples"], S["qb_samples_ver"] = sl, 9
    at.run()
    assert not at.exception and S["qb_last"][0].set_index("Compound").at[c, "n"] == n_before - 1
    v = S.get("qb_dr_ver", 0)
    at.run()
    assert S.get("qb_dr_ver", 0) == v  # no endless re-runs
    at.toggle(key="qb_focus").set_value(False).run()
    assert not at.exception, at.exception


def test_calibration_types_from_vendor_software():
    x = np.array([1, 1, 2, 2, 5, 5, 10, 10.0])
    y = 3 * x * np.array([1.02, .98, 1.01, .99, 1.03, .97, 1.0, 1.0])
    f = Q.fit_curve(x, y, "Average response factor")
    rf = y / x
    assert abs(f["b"] - rf.mean()) < 1e-12 and abs(f["RF RSD %"] - 100 * rf.std(ddof=1) / rf.mean()) < 1e-9
    assert abs(Q.inverse(f, [30.0])[0] - 10) < 1e-9 and f["a"] == 0
    p = Q.fit_curve(x, y ** 1.05, "Point to point")
    assert np.allclose(Q.inverse(p, Q.curve_y(p, [3.0, 7.5])), [3.0, 7.5])
    assert np.allclose(Q.curve_y(p, [1, 2, 5, 10]), [np.mean((y ** 1.05)[x == v]) for v in (1, 2, 5, 10)])
    o = Q.fit_curve(x, y + 2, "Linear", "None", "Include origin as a point")
    assert o["n"] == len(x) + 1 and 0 < o["a"] < 2  # the (0, 0) point pulls the intercept down
    w = Q.fit_curve(x, y, "Linear", "1/y²")
    assert abs(w["b"] - 3) < 0.05
    runs, samples, method, truth = Q.simulate_batch(n_samples=3, n_compounds=6)
    x2, _ = Q.extract_many(runs, method)
    pk = Q.peaks(x2, method, samples)
    for m in Q.MODELS:
        cal, res, _ = Q.quantify(pk, samples, method, model=m)
        qc = res[(res["Type"] == "QC") & res["Accuracy %"].notna()]
        assert (qc["Accuracy %"].sub(100).abs() < 25).mean() > 0.9, m


def test_folder_of_waters_raw_and_mzml():
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from test_ms_tools import _synthetic_waters
    from jilfema.ms import features as F
    from jilfema.ms import io as msio
    d = home() / "batch"
    d.mkdir()
    for k in range(3):
        _synthetic_waters(str(d / f"Inj_{k + 1:03d}.raw"))
    run = msio.read_any(str(d / "Inj_001.raw"))
    msio.write_mzml(run, str(d / "Inj_004.mzML"))
    (d / "notes.txt").write_text("not data")
    files = Q.list_files(str(d))
    assert [os.path.basename(f) for f in files] == ["Inj_001.raw", "Inj_002.raw", "Inj_003.raw", "Inj_004.mzML"]
    assert Q.list_files(str(d), vendor=False)[0].endswith("Inj_004.mzML")
    mz = float(run.spectra[5].mz[np.argmax(run.spectra[5].intensity)])
    method = Q.prepare_method(pd.DataFrame({"Compound": ["X"], "m/z": [mz], "RT (min)": [None],
                                            "Tolerance (ppm)": [20.0]}))
    x, err = Q.extract_many(files, method, workers=2 if Q.can_use_processes() else 1)
    assert not err and set(x) == {os.path.basename(f) for f in files}
    a = x["Inj_001.raw"][("X", "quant")][1]
    b = x["Inj_004.mzML"][("X", "quant")][1]
    assert len(a) and np.allclose(a, b, rtol=1e-4)  # the .raw folder and its mzML copy give the same trace
    fr = F.FolderRuns(files)
    assert set(fr) == {"Inj_001", "Inj_002", "Inj_003", "Inj_004"} and len(fr["Inj_002"].spectra) == len(run.spectra)


def test_import_folder_box():
    home()
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from test_ms_tools import _synthetic_waters
    d = home() / "batch2"
    for k in range(2):
        _synthetic_waters(str(d / f"S{k}.raw"))
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    at.text_input(key="ms_folder").input(str(d)).run()
    at.button(key="ms_folder_go").click().run()
    assert not at.exception, at.exception
    assert {"S0.raw", "S1.raw"} <= set(at.session_state["ms_runs"])


def test_internal_standard_choice_and_levels_in_review():
    home()
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    at.radio(key="ms_step").set_value("2 · Quantify target compounds").run()
    src = at.radio(key="qb_src")
    src.set_value(next(o for o in src.options if "imulated" in o and "MRM" not in o)).run()
    at.button(key="qb_example").click().run()
    at.button(key="qb_go").click().run()
    S = at.session_state
    S["qb_dr_cmp"] = "Simazine"
    at.run()
    sel = next(x for x in at.selectbox if x.key and x.key.startswith("qb_dr_isel_Simazine_"))
    assert sel.value == "Atrazine-d5"
    sel.set_value("Carbamazepine-d10").run()
    assert not at.exception, at.exception
    cal = S["qb_last"][0].set_index("Compound")
    assert cal.at["Simazine", "Internal standard"] == "Carbamazepine-d10"
    mode = next(x for x in at.radio if x.key and x.key.startswith("qb_dr_cmode_Simazine_"))
    mode.set_value("Reference standard only").run()  # = no internal standard
    assert S["qb_last"][0].set_index("Compound").at["Simazine", "Internal standard"] == "(none)"
    # the analyte / internal standard switch in the quan peak window
    S["qb_dr_cmp"] = "Atrazine"
    at.run()
    r = at.radio(key="qb_dr_show_Atrazine")
    r.set_value(r.options[1]).run()
    assert not at.exception, at.exception
    # calibration levels: 7 → 3 → 1 (single point)
    lv = next(x for x in at.multiselect if x.key and x.key.startswith("qb_dr_lv_Atrazine_"))
    levels = lv.value
    assert len(levels) == 7
    lv.set_value(levels[:3]).run()
    assert S["qb_last"][0].set_index("Compound").at["Atrazine", "n"] == 3 and not at.exception
    lv = next(x for x in at.multiselect if x.key and x.key.startswith("qb_dr_lv_Atrazine_"))
    lv.set_value(levels[2:3]).run()
    cal = S["qb_last"][0].set_index("Compound")
    assert cal.at["Atrazine", "n"] == 1 and "single-point" in cal.at["Atrazine", "Equation"]
    res = S["qb_last"][1]
    qc = res[(res["Compound"] == "Atrazine") & (res["Type"] == "QC")]
    assert (qc["Accuracy %"].sub(100).abs() < 25).all()
    # make a target compound an internal standard
    S["qb_dr_cmp"] = "Caffeine"
    at.run()
    role = next(x for x in at.radio if x.key and x.key.startswith("qb_dr_role_Caffeine_"))
    role.set_value("Internal standard").run()
    assert not at.exception, at.exception
    assert bool(S["qb_method"].set_index("Compound").at["Caffeine", "Is internal standard"])


# ------------------------------------------------------------------------------------------------ round: lists, reports, audit
def test_instrument_sample_lists_and_vendor_results():
    from jilfema.ms import network as N
    from jilfema.ms import seqimport as SI
    ml = (b"Index,FILE_NAME,FILE_TEXT,MS_FILE,TYPE,CONC_A,INJ_VOL\n1,Blank_1,solvent,m,Blank,,5\n"
          b"2,Std_L1,cal 0.5,m,Standard,0.5,5\n3,QC_2,QC low,m,QC,2,5\n4,S_001,river A,m,Analyte,,5\n")
    p = SI.parse_sample_list(ml, "list.csv")
    assert list(p["Type"]) == ["Blank", "Standard", "QC", "Sample"] and list(p["Level"]) == ["", "0.5", "2", ""]
    xc = (b"Bracket Type=4,\nSample Type,File Name,Sample ID,Path,Level,Dil Factor\nBlank,Blank_1,B1,C:\\x,,1\n"
          b"Cal Std,Std_L1,S1,C:\\x,Cal_0.5,1\nUnknown,S_001,river,C:\\x,,2\n")
    p2 = SI.parse_sample_list(xc, "seq.csv")
    assert list(p2["Type"]) == ["Blank", "Standard", "Sample"] and p2["Level"][1] == "0.5"
    batch = pd.DataFrame({"File": ["Blank_1.raw", "Std_L1.raw", "QC_2.raw", "S_001.raw", "Other.raw"],
                          "Sample name": ["a", "b", "c", "d", "e"], "Type": ["Sample"] * 5, "Level": [""] * 5,
                          "Dilution factor": [1.0] * 5})
    new, n, miss = SI.apply_sample_list(batch, p)
    assert n == 4 and not miss and list(new["Type"]) == ["Blank", "Standard", "QC", "Sample", "Sample"]
    assert new.at[1, "Level"] == "0.5" and new.at[3, "Sample name"] == "river A"
    new2, _, _ = SI.apply_sample_list(batch, p2)
    assert new2.at[3, "Dilution factor"] == 2
    tl = ("Compound 1:  A\n,#,Name,Type,Std. Conc,RT,Area,IS Area,Response,Conc.,%Dev\n"
          "1,1,s1,Analyte,,6.10,100,,0.001,1.1,\n2,2,s2,Analyte,,6.10,200,,0.002,2.1,\n"
          "3,3,s3,Analyte,,6.10,400,,0.004,4.3,\n"
          "Compound 2:  B\n,#,Name,Type,Std. Conc,RT,Area,IS Area,Response,Conc.,%Dev\n1,1,s1,Analyte,,5.0,50,,,0.5,\n")
    o, kind = SI.parse_vendor_results(tl.encode())
    assert kind == "TargetLynx" and len(o) == 4 and o.loc[o["Compound"] == "B", "Concentration"].iloc[0] == 0.5
    res = pd.DataFrame({"Compound": ["A", "A", "A"], "Sample name": ["s1", "s2", "s3"], "Concentration": [1, 2, 4.0],
                        "Area": [100, 200, 400.0]})
    j, per = N.compare_results(res, o, "Concentration")
    assert len(j) == 3 and abs(per.iloc[0]["Median ratio"] - 1.075) < 1e-9
    mh = "A Results,,B Results,\nName,RT,Final Conc.,RT,Final Conc.\ns1,6.1,1.1,5.0,0.5\n"
    mh = "Sample,A Results,,B Results,\nName,RT,Final Conc.,RT,Final Conc.\ns1,6.1,1.1,5.0,0.5\n"
    o2, kind2 = SI.parse_vendor_results(mh.encode(), "mh.csv")
    assert kind2 == "MassHunter" and set(o2["Compound"]) == {"A", "B"}
    assert o2.loc[o2["Compound"] == "A", "Concentration"].iloc[0] == 1.1


def test_screening_and_sample_reports():
    from jilfema.ms import qaqc as QA
    from jilfema.ms import sample_report as SR
    runs, samples, method, truth = Q.simulate_batch(n_samples=4, n_compounds=20)
    x, _ = Q.extract_many(runs, method)
    m = Q.prepare_method(method)
    pk = Q.peaks(x, m, samples)
    cal, res, _ = Q.quantify(pk, samples, m)
    scr = QA.screening(res, cal, m)
    tr = truth.set_index(["File", "Compound"])["True concentration"]
    scr["true"] = [tr.get((f, c), 0) for f, c in zip(scr["Injection"], scr["Compound"])]
    smp = scr[scr["Type"] == "Sample"]
    sn = res.set_index(["File", "Compound"])["S/N"]
    available = pd.Series([np.isfinite(sn.at[(f, c)]) for f, c in zip(smp["Injection"], smp["Compound"])], index=smp.index)
    assert ((smp["true"] > 0.3) & available & ~smp["Identified"]).sum() == 0
    assert ((smp["true"] == 0) & smp["Identified"]).sum() == 0
    unknown = smp[~available & (smp["true"] > 0.3)]
    assert len(unknown) and not unknown["Identified"].any() and unknown["Result"].eq("review required").all()
    cbz = scr[(scr["Compound"] == "Carbamazepine") & (scr["Type"] == "Standard")]
    assert (cbz.loc[cbz["Detected (S/N)"] == "✓", "Result"] == "confirmed").all()
    assert (cbz.loc[cbz["Detected (S/N)"] == "–", "Result"] == "review required").all()
    assert (cbz["Isotope ratio (M+1)"] == "✓").all()
    mx = QA.screening_matrix(scr)
    assert mx.shape[0] == len(samples[samples["Type"].isin(["Sample", "QC"])])
    pdf = SR.pdf(res, x, samples, ["QC_2"], "Lab", "M")
    assert pdf[:5] == b"%PDF-" and pdf.count(b"/Type /Page") >= 3


def test_expected_rt_update_and_reprocess_rule():
    from jilfema.modules import quant_page as QP
    a = Q.prepare_method(pd.DataFrame({"Compound": ["X"], "m/z": [200.0], "RT (min)": [5.0]}))
    assert not QP._needs_reprocess(a, a.assign(**{"RT (min)": [5.3]}))
    assert QP._needs_reprocess(a, a.assign(**{"RT (min)": [6.0]}))
    assert QP._needs_reprocess(a, a.assign(**{"m/z": [201.0]}))


def test_integration_audit_and_optional_logging():
    home()
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    at.radio(key="ms_step").set_value("2 · Quantify target compounds").run()
    src = at.radio(key="qb_src")
    src.set_value(next(o for o in src.options if "imulated" in o and "MRM" not in o)).run()
    at.button(key="qb_example").click().run()
    at.button(key="qb_go").click().run()
    S = at.session_state
    c = S["qb_meth_used"]["Compound"].iloc[0]
    f = next(x for x, t in zip(S["qb_samples"]["File"], S["qb_samples"]["Type"]) if t == "Standard")
    S["qb_dr_file"], S["qb_dr_ver"] = f, 77
    at.run()
    next(x for x in at.radio if x.key and x.key.startswith(f"qb_dr_mode_{c}_{f}")).set_value("Manual").run()
    at.selectbox(key=f"qb_int_reason_{c}_{f}").set_value("Peak split / shoulder").run()
    at.button(key=f"qb_dr_go_{c}_{f}").click().run()
    au = S["qb_int_audit"]
    assert au[-1]["Compound"] == c and au[-1]["Reason"] == "Peak split / shoulder" and au[-1]["Start"] is not None
    assert any(e["Action"] == "Manual integration" for e in S["activity_log"])
    saved = Q.batch_from_bytes(Q.batch_to_bytes(S))
    assert saved["qb_int_audit"][-1]["Reason"] == "Peak split / shoulder"
    # switched off: no audit, no activity log
    S["qb_audit_on"], S["activity_on"] = False, False
    n_au, n_log = len(S["qb_int_audit"]), len(S["activity_log"])
    at.run()
    next(x for x in at.radio if x.key and x.key.startswith(f"qb_dr_mode_{c}_{f}")).set_value("Auto").run()
    assert len(S["qb_int_audit"]) == n_au and len(S["activity_log"]) == n_log
    # spectrum window and the expected-RT button
    S["activity_on"] = True
    at.selectbox(key="qb_dr_preset").set_value("All windows").run()
    assert not at.exception, at.exception
    rtb = next((b for b in at.button if b.key and b.key.startswith(f"qb_dr_rtref_{c}_")), None)
    if rtb is not None:
        rtb.click().run()
        assert not at.exception, at.exception
        assert not any("process it again" in x.value for x in at.caption)
    at.radio(key="qb_view").set_value("🔎 Screening (identify / confirm)").run()
    assert not at.exception, at.exception
    assert any(m.label == "Confirmed" for m in at.metric)


def test_blank_subtraction_and_calibrate_with_in_the_app():
    home()
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    at.radio(key="ms_step").set_value("2 · Quantify target compounds").run()
    src = at.radio(key="qb_src")
    src.set_value(next(o for o in src.options if "imulated" in o and "MRM" not in o)).run()
    at.button(key="qb_example").click().run()
    at.button(key="qb_go").click().run()
    S = at.session_state
    assert "Subtract blank" in S["qb_samples"].columns
    at.toggle(key="qb_blank_on").set_value(True).run()
    assert not at.exception, at.exception
    res = S["qb_last"][1]
    assert "Blank subtracted" in res and res.loc[res["Type"] == "Sample", "Blank subtracted"].notna().any()
    assert res.loc[res["Type"].isin(["QC", "Standard"]), "Blank subtracted"].isna().all()
    at.checkbox(key="qb_blank_qc").check().run()
    assert S["qb_last"][1].loc[lambda d: d["Type"] == "QC", "Blank subtracted"].notna().any()
    # per compound in the data review: switch a target to "reference standard only"
    meth = S["qb_meth_used"]
    c = next(x for x, i, u in zip(meth["Compound"], meth["Is internal standard"], meth["Internal standard"])
             if not i and u)
    S["qb_dr_cmp"], S["qb_dr_ver"] = c, 91
    at.run()
    next(x for x in at.radio if x.key and x.key.startswith(f"qb_dr_cmode_{c}_")).set_value("Reference standard only").run()
    assert not at.exception, at.exception
    m = S["qb_method"].set_index(S["qb_method"]["Compound"].astype(str).str.strip())
    assert not str(m.at[c, "Internal standard"] or "").strip()
    next(x for x in at.checkbox if x.key == f"qb_dr_bl_{c}").uncheck().run()
    assert c not in S["qb_blank_cmps"] and not at.exception, at.exception
    r = S["qb_last"][1]
    assert r.loc[r["Compound"] == c, "Blank subtracted"].isna().all()


def test_calibration_kit_and_panels():
    from jilfema import calibkit as CK
    from jilfema import growth as G
    # same straight line as the growth calibration, and the ratio to an internal standard removes its drift
    cal = G.example_calibration()
    t = CK.from_columns(cal, "Cells_per_mL", "Fluorescence_RFU")
    fit, res = CK.calibrate(t, "Linear")
    ref = G.BiomassCalibration(cal["Cells_per_mL"], cal["Fluorescence_RFU"], "Linear")
    assert np.isclose(fit["b"], ref.coef[1]) and np.isclose(fit["a"], ref.coef[0])
    assert np.allclose(CK.Converter(fit).to_cells([500.0]), ref.to_cells(np.array([500.0])))
    x = np.array([1, 2, 5, 10, 20.0])
    is_sig = np.array([1000, 1100, 950, 1050, 1000.0])
    rows = [{"Type": "Standard", "Known": v, "Signal": (50 * v + 30) * i / 1000, "IS signal": i}
            for v, i in zip(x, is_sig)]
    rows += [{"Type": "Blank", "Signal": 50.0, "IS signal": 1000.0},
             {"Name": "u", "Type": "Sample", "Signal": (50 * 7 + 30) * 1.2, "IS signal": 1200.0},
             {"Name": "keep", "Type": "Sample", "Signal": 180 * 0.9, "IS signal": 900.0, "Subtract blank": False},
             {"Name": "d", "Type": "Sample", "Signal": (50 * 7 + 30) * 1.2, "IS signal": 1200.0,
              "Dilution factor": 10.0}]
    tab = pd.DataFrame(rows)
    fit, res = CK.calibrate(tab, use_is=True)
    assert np.isclose(fit["R²"], 1) and np.isclose(res.set_index("Name").at["u", "Calculated"], 7)
    raw = CK.calibrate(tab, use_is=False)[1].set_index("Name")
    assert abs(raw.at["u", "Calculated"] - 7) > 1  # without the IS the 20 % drift stays
    r = CK.calibrate(tab, use_is=True, blank_on=True)[1].set_index("Name")
    assert np.isclose(r.at["u", "Calculated"], 6.6) and np.isclose(r.at["keep", "Calculated"], 3)
    assert np.isclose(r.at["d", "Result"], 66)
    one = CK.calibrate(tab[tab["Known"].isin([5.0]) | tab["Known"].isna()], use_is=True)[0]
    assert one["Model"].startswith("Single point")
    excl = tab.assign(Use=~tab["Known"].isin([20.0]))
    assert CK.calibrate(excl, use_is=True)[0]["n"] == 4
    # the panels in the app: ecotox growth (full panel), ecotox calibration, water, calibration section
    home()
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    # Explicit medium blank: correction must not silently proceed without a blank.
    ui_cal = cal.assign(Type="Standard")
    ui_cal = pd.concat([ui_cal, pd.DataFrame([{"Cells_per_mL": np.nan, "OD750": 0.002,
                                             "Fluorescence_RFU": 15.0, "Type": "Blank"}])], ignore_index=True)
    at.session_state["df"] = ui_cal
    at.selectbox(key="nav_workflow").select("Chemical & biological analysis").run(); at.radio(key="nav_page").set_value("🐟 Ecotoxicology").run()
    at.selectbox(key="et_function").set_value("🦠 Algae & cyanobacteria growth (OECD 201)").run()
    at.radio(key="gc_kind").set_value(at.radio(key="gc_kind").options[1]).run()
    assert not at.exception, at.exception
    assert any(m.label == "R²" for m in at.metric)
    at.toggle(key="gcp_bl_on").set_value(True).run()
    at.button(key="gcp_keep").click().run()
    assert at.session_state["growth_cal"]["cal"].to_cells([500.0])[0] > 0 and not at.exception, at.exception
    at.button(key="gcp_add").click().run()
    assert any(c.startswith("Calculated Cells per mL") for c in at.session_state["df"].columns)
    at.selectbox(key="et_function").set_value("📏 Calibration (signal → amount)").run()
    at.radio(key="etcal_src").set_value("Enter or paste here").run()
    assert not at.exception, at.exception
    at.selectbox(key="nav_workflow").select("Chemical & biological analysis").run(); at.radio(key="nav_page").set_value("💧 Water quality").run()
    at.selectbox(key="wq_function").set_value("📏 Calibration (instrument signal → concentration)").run()
    assert not at.exception, at.exception
    at.selectbox(key="nav_workflow").select("Method development & QC").run(); at.radio(key="nav_page").set_value("📏 Calibration & validation").run()
    assert not at.exception, at.exception


def test_tp_parent_from_any_list_pubchem_or_own_compounds():
    from jilfema import online
    from jilfema.ms import compounds as MC
    tmp = home()
    MC.DB_DIR = str(tmp / "compounds")
    assert MC.search_all("carbamazepine")["List"].iloc[0] == MC.PRIMARY_NAME
    assert MC.EXTENDED_NAME in set(MC.search_all("atenolol")["List"])
    n = MC.add_compounds([{"Name": "Atenolol", "SMILES": "CC(C)NCC(O)COc1ccc(CC(N)=O)cc1"}])
    assert n == 1 and MC.search_all("atenol").iloc[0]["Formula"] == "C14H22N2O3"
    assert MC.add_compounds([{"Name": "atenolol", "SMILES": "CC(C)NCC(O)COc1ccc(CC(N)=O)cc1"}]) == 1
    MC.import_db(pd.DataFrame({"compound": ["Propranolol"], "smiles": ["CC(C)NCC(O)COc1cccc2ccccc12"]}), "Mine")
    assert set(MC.search_all("")["List"]) >= {MC.PRIMARY_NAME, MC.EXAMPLE_NAME, MC.MY_LIST, "Mine"}
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    at.radio(key="ms_step").set_value("3 · Identify unknowns & suspects").run()
    at.selectbox(key="ms_function").set_value("🧬 Transformation products & metabolites").run()
    at.text_input(key="tp_q").input("Propranolol").run()
    assert not at.exception, at.exception
    assert any("predicted TP" in x.value for x in at.success)
    # chart size: a sheet, a custom size, structure size and wrapping
    at.selectbox(key="tp_size").set_value("A4 landscape").run()
    assert not at.exception, at.exception
    assert any("A4 landscape: the structures are printed at" in x.value for x in list(at.caption) + list(at.warning))
    at.slider(key="tp_scale").set_value(150).run()
    at.selectbox(key="tp_size").set_value("Custom size (mm)").run()
    at.number_input(key="tp_w_mm").set_value(120.0).run()
    assert any("120 × 180 mm" in x.value for x in list(at.caption) + list(at.warning)) and not at.exception, at.exception
    at.selectbox(key="tp_size").set_value("Natural size").run()
    at.select_slider(key="tp_view").set_value("50 %").run()
    assert not at.exception, at.exception
    # not in any list, online off: a hint, no request
    at.text_input(key="tp_q").input("Secnidazole").run()
    assert any("Online look-ups" in x.value for x in at.caption) and not at.exception
    # online on: PubChem gives the structure (stubbed here; only the name would be sent)
    real = online.pubchem_name
    online.pubchem_name = lambda q, opener=None: [{"Name": "Secnidazole", "Formula": "C7H11N3O3",
                                                   "SMILES": "Cc1ncc([N+](=O)[O-])n1CC(C)O"}]
    try:
        at.toggle(key="os_lookups").set_value(True).run()
        at.button(key="tp_web_go").click().run()
        assert not at.exception, at.exception
        assert any("predicted TP" in x.value for x in at.success)
        at.button(key="tp_keep_web").click().run()
        assert "Secnidazole" in set(MC.search_all("secnid")["Name"])
    finally:
        online.pubchem_name = real


def test_chart_gallery_collects_opens_downloads_merges():
    home()
    import zipfile
    from jilfema import gallery as GAL
    from jilfema.common import EXAMPLES
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    d = EXAMPLES["Cyanobacteria cell calibration (counts vs OD/fluorescence)"]
    at.session_state["df"] = d() if callable(d) else d
    at.selectbox(key="nav_workflow").select("Statistics & modelling").run(); at.radio(key="nav_page").set_value("📊 Descriptive statistics").run()
    at.selectbox(key="nav_workflow").select("Method development & QC").run(); at.radio(key="nav_page").set_value("📏 Calibration & validation").run()
    at.selectbox(key="nav_workflow").select("Charts & reporting").run(); at.radio(key="nav_page").set_value("🖼️ Chart gallery").run()
    assert not at.exception, at.exception
    gal = at.session_state["_gallery"]
    pages = {v["page"] for v in gal.values()}
    assert {"Descriptive statistics", "Calibration & validation"} <= pages and len(gal) >= 4
    items = list(gal.values())
    html = GAL.tabs_component(items[:3])
    assert html.count("openChart(") >= 4 and "Plotly" in html and "</script" not in GAL._js(["</script>"])
    data, ext = GAL.export(items[0]["fig"], "Interactive HTML", 8.5, 6.0)
    assert ext == "html" and b'"width":321' in data.replace(b" ", b"")  # 8.5 cm at 96 px/inch
    GAL.size_of(items[0]["id"]).update(fmt="Interactive HTML", w_cm=8.5)
    GAL.size_of(items[1]["id"]).update(fmt="Interactive HTML", w_cm=17.5)
    z, errors = GAL.zip_all(items[:2])
    names = zipfile.ZipFile(io.BytesIO(z)).namelist()
    assert len(names) == 2 and all(n.endswith(".html") for n in names) and not errors
    at.multiselect(key="gal_merge").set_value([items[0]["id"], items[1]["id"]]).run()
    assert not at.exception, at.exception
    at.selectbox(key="gal_m_fmt").set_value("Interactive HTML").run()
    at.button(key="gal_m_keep").click().run()
    assert any(v["title"] == "Merged figure" for v in at.session_state["_gallery"].values())


def test_compound_property_table_page():
    home()
    from streamlit.testing.v1 import AppTest
    at = AppTest.from_file(os.path.join(ROOT, "app.py"), default_timeout=600)
    at.run()
    at.selectbox(key="nav_workflow").select("MS · targets & screening").run()
    at.radio(key="ms_step").set_value("3 · Identify unknowns & suspects").run()
    at.selectbox(key="ms_function").set_value("📋 Compound property table").run()
    at.text_area(key="pp_text").input("EE2\nE2\namoxicilen\nvenlafaxine\nnot a compound").run()
    at.button(key="pp_go").click().run()
    assert not at.exception, at.exception
    t = at.session_state["pp_table"]
    assert len(t) == 4 and "not a compound" in at.session_state["pp_missing"]
    assert any("closest spelling" in x.value for x in at.info)
    at.multiselect(key="pp_cols").set_value(["Compound", "2D structure", "CAS No", "Log D (pH)"]).run()
    assert not at.exception, at.exception
    at.number_input(key="pp_ph").set_value(7.4).run()
    assert not at.exception, at.exception
    assert at.session_state["pp_ph_used"] == 7.4
    assert len(at.get("download_button")) >= 5


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("ok", name)
