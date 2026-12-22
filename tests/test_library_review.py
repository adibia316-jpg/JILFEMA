"""Independent scoring and library-review regressions. All spectra are synthetic."""

from pathlib import Path
import sys
import tempfile
from unittest.mock import patch

import numpy as np
import pandas as pd
from streamlit.testing.v1 import AppTest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from jilfema.ms import annotate as A, chem, library as L, library_review as R
from jilfema.ms.io import Run, Spectrum


def fixture(folder):
    path = Path(folder) / "reference.msp"
    path.write_text("""Name: Synthetic A
PrecursorMZ: 200
Precursor_type: [M+H]+
Ion_mode: positive
Source: Synthetic test
Source_url: https://example.invalid/synthetic
Publication: Synthetic fixture, no experimental citation
License: Test only
Num Peaks: 4
50 1
75 100
100 1
199 1000

Name: Synthetic alternative
PrecursorMZ: 200
Ion_mode: positive
Num Peaks: 3
50 2
75 90
100 8

Name: Opposite polarity
PrecursorMZ: 200
Ion_mode: negative
Num Peaks: 3
50 100
75 1
100 1
""")
    L.build_index(path, "Synthetic")
    return L.Library("Synthetic")


def query(precursor=200, scan="one", function=2):
    return Spectrum(
        np.array([50.0, 75.0, 100.0, 199.0]),
        np.array([100.0, 1.0, 1.0, 1000.0]),
        ms_level=2,
        precursor_mz=precursor,
        polarity="positive",
        rt=2.0,
        scan_id=scan,
        function=function,
    )


def test_unweighted_score_matches_independent_js_divergence():
    with tempfile.TemporaryDirectory() as folder, patch.object(L, "LIB_DIR", folder):
        lib = fixture(folder)
        q = query()
        settings = dict(polarity=1, min_score=0, min_matched=1, noise=0, top=20)
        unweighted = L.search([lib], q.mz, q.intensity, 200.0, method="Entropy (unweighted)", **settings)
        score = unweighted.loc[unweighted.Name.eq("Synthetic A"), "Score"].iloc[0]
        a, b = np.array([100.0, 1.0, 1.0]) / 102, np.array([1.0, 100.0, 1.0]) / 102
        H = lambda x: -np.sum(x * np.log2(x))
        expected = 1 - (H((a + b) / 2) - (H(a) + H(b)) / 2)
        assert np.isclose(score, expected, atol=1e-12)
        weighted = L.search([lib], q.mz, q.intensity, 200.0, method="Entropy (weighted)", **settings)
        ws = weighted.loc[weighted.Name.eq("Synthetic A"), "Score"].iloc[0]
        assert not np.isclose(ws, score)
        assert "Opposite polarity" not in set(unweighted.Name)
        hit = unweighted.loc[unweighted.Name.eq("Synthetic A")].iloc[0]
        assert hit.Licence == "Test only" and hit["Source URL"].endswith("/synthetic")
        assert hit["Matched peaks"] == 3 and np.isclose(hit["Query coverage (%)"], 100)
        assert hit["Score method"] == "Entropy (unweighted)"


def test_preparation_and_limits_are_explicit():
    q = query()
    mz, _ = L.prepared(q.mz, q.intensity, 200, precursor_exclusion=0, noise=0)
    assert 199 in mz
    mz, _ = L.prepared(q.mz, q.intensity, 200, noise=0)
    assert 199 not in mz and len(mz) == 3
    for kw in [
        dict(min_score=np.nan),
        dict(method="unknown"),
        dict(min_matched=0),
        dict(top=0),
        dict(tol=-1),
        dict(precursor_exclusion=-1),
    ]:
        try:
            L.search([], q.mz, q.intensity, q.precursor_mz, **kw)
        except ValueError:
            pass
        else:
            raise AssertionError(f"Unsupported settings accepted: {kw}")


def test_batch_keeps_unmatched_duplicate_names_and_alternatives():
    with tempfile.TemporaryDirectory() as folder, patch.object(L, "LIB_DIR", folder):
        lib = fixture(folder)
        order = list(enumerate([query(), query(scan="one", function=3), query(350, scan="missing")]))
        summary, candidates = R.batch([lib], order, dict(min_score=0.0, min_matched=1), top=2)
        assert len(summary) == 3
        assert summary["Search outcome"].tolist() == [
            "Candidate match",
            "Candidate match",
            "No match above thresholds",
        ]
        assert candidates.groupby("Spectrum index").size().tolist() == [2, 2]
        assert candidates["Rank"].tolist() == [1, 2, 1, 2]
        assert set(candidates.Function) == {2, 3}
        empty = query()
        empty.intensity[:] = 0
        invalid, hits = R.batch([lib], [(0, empty)], dict(min_score=0.0))
        assert invalid["Search outcome"].tolist() == ["Invalid spectrum"] and hits.empty
        before = R.signature("file", order, ["Synthetic"], {}, "any", 2)
        order[0][1].intensity[0] += 1
        assert before != R.signature("file", order, ["Synthetic"], {}, "any", 2)
        before = R.signature("file", order, ["Synthetic"], {}, "any", 2)
        Path(folder, "Synthetic.json").touch()
        assert before != R.signature("file", order, ["Synthetic"], {}, "any", 2)


def test_candidate_identity_requires_nonempty_name_and_compatible_adduct():
    assert "2a" not in A.level({"Library score": 0.99, "Library matched peaks": 1})
    db = pd.DataFrame({"Name": [""], "Formula": ["C8H10N4O2"], "Adduct": ["[M+H]+"]})
    mz = chem.ADDUCTS["[M+H]+"].mz(chem.monoisotopic_mass(chem.parse_formula("C8H10N4O2")))
    table = pd.DataFrame({"mz": [mz], "rt": [2.0], "sample": [100.0]})
    sp = query(mz)
    hit = pd.DataFrame(
        [
            {
                "Name": "",
                "InChIKey": "",
                "Adduct": "[M+H]+",
                "Score": 0.99,
                "Library": "Test",
                "Matched peaks": 5,
            }
        ]
    )
    with patch.object(L, "search", return_value=hit):
        out = A.annotate(
            table,
            ["sample"],
            dbs=[db],
            libraries=[object()],
            runs={"sample": Run("x", [sp], "test")},
            use_insilico=False,
        )
    assert len(out) and out["Library score"].isna().all()
    db["Name"] = "Candidate"
    hit["Name"] = "Candidate"
    hit["Adduct"] = "[M+Na]+"
    with patch.object(L, "search", return_value=hit):
        out = A.annotate(
            table,
            ["sample"],
            dbs=[db],
            libraries=[object()],
            runs={"sample": Run("x", [sp], "test")},
            use_insilico=False,
        )
    assert out["Library score"].isna().all()
    db["InChIKey"] = "AAAAAAAAAAAAAA-BBBBBBBBBB-C"
    hit["InChIKey"] = "ZZZZZZZZZZZZZZ-BBBBBBBBBB-C"
    hit["Adduct"] = "[M+H]+"
    with patch.object(L, "search", return_value=hit):
        out = A.annotate(
            table,
            ["sample"],
            dbs=[db],
            libraries=[object()],
            runs={"sample": Run("x", [sp], "test")},
            use_insilico=False,
        )
    assert out["Library score"].isna().all()


def test_annotation_ms2_selection_obeys_feature_tolerances():
    mz = 195.087652
    table = pd.DataFrame({"mz": [mz], "rt": [2.0], "sample": [100.0]})
    db = pd.DataFrame({"Name": ["Caffeine"], "Formula": ["C8H10N4O2"]})
    valid = query(mz)
    valid.rt = 2.15
    wrong = query(mz + 0.015)
    wrong.intensity *= 100
    with patch.object(L, "search", return_value=pd.DataFrame()) as search:
        A.annotate(
            table,
            ["sample"],
            dbs=[db],
            libraries=[object()],
            runs={"sample": Run("x", [valid, wrong], "test")},
            ppm=5.0,
            rt_tol=0.2,
            use_insilico=False,
        )
    assert search.call_count == 1
    np.testing.assert_array_equal(search.call_args.args[2], valid.intensity)


def test_single_spectrum_ui_handles_missing_precursor_and_shows_processed_mirror():
    with tempfile.TemporaryDirectory() as folder, patch.object(L, "LIB_DIR", folder):
        fixture(folder)
        code = """
import streamlit as st
from jilfema.modules import ms_ident as P
st.session_state.setdefault('lib_query',None)
P.library_search_one({'Synthetic': 3})
"""
        app = AppTest.from_string(code, default_timeout=60).run()
        app.radio(key="lib_src").set_value("Type or paste peaks").run()
        app.text_area(key="lib_q_peaks").set_value("50 1\n75 100\n100 1").run()
        app.number_input(key="lib_q_pmz").set_value(200.0).run()
        assert not app.exception, app.exception
        assert app.radio(key="lib_plot_peaks").value == "Scored peaks"
        app.number_input(key="lib_q_pmz").set_value(0.0).run()
        assert not app.exception and any("precursor" in x.value for x in app.error)


def test_batch_ui_invalidates_changed_inputs():
    with tempfile.TemporaryDirectory() as folder, patch.object(L, "LIB_DIR", folder):
        fixture(folder)
        code = """
import streamlit as st
import numpy as np
from jilfema.ms.io import Run,Spectrum
from jilfema.modules import ms_ident as P
s=Spectrum(np.array([50.,75.,100.]),np.array([1.,100.,1.]),ms_level=2,precursor_mz=200.,polarity='positive',rt=1.,function=2,scan_id='one')
st.session_state.setdefault('ms_runs', {'Example':Run('Example',[s], 'synthetic')})
P.library_search_batch({'Synthetic':3})
"""
        app = AppTest.from_string(code, default_timeout=60).run()
        app.button(key="lib_b_go").click().run()
        assert not app.exception, app.exception
        assert len(app.session_state["lib_batch_review"][1]) == 1
        assert len(app.dataframe) == 2
        app.number_input(key="libb_exclude").set_value(0.0).run()
        assert not app.exception and not len(app.dataframe)
        assert any("changed" in x.value for x in app.info)


def test_feature_identifier_change_invalidates_annotation():
    with tempfile.TemporaryDirectory() as folder, patch.object(L, "LIB_DIR", folder):
        code = """
import streamlit as st
import pandas as pd
from unittest.mock import patch
from jilfema.modules import nontarget_page as N
from jilfema.ms import compounds as C
identifier=st.text_input('Feature ID','F1',key='test_feature_id')
table=pd.DataFrame({'mz':[195.087652],'rt':[2.], 'sample':[100.]},index=[identifier])
db=pd.DataFrame({'Name':['Caffeine'],'Formula':['C8H10N4O2']})
with patch.object(C,'builtin_lists',return_value=['Synthetic']), patch.object(C,'installed',return_value=[]), patch.object(C,'load',return_value=db):
 N.annotation_tab(table,pd.Series(True,index=table.index),['sample'],None,'positive')
"""
        app = AppTest.from_string(code, default_timeout=60).run()
        app.button(key="nt_ann_go").click().run()
        assert not app.exception and len(app.dataframe)
        app.text_input(key="test_feature_id").set_value("F2").run()
        assert not app.exception and not len(app.dataframe)
        assert any("changed" in value.value for value in app.info)


if __name__ == "__main__":
    for name, run in list(globals().items()):
        if name.startswith("test_"):
            run()
            print("passed", name, flush=True)
