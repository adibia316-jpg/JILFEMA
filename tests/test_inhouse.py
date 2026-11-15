"""Checks of the in-house library built from standards: DDA spectra taken as measured, MSᴱ high-energy spectra
cleaned of co-eluting ions, retention times kept, and the installed library and compound list giving level 1 in
annotation after explicit verification. Run with: python tests/test_inhouse.py"""

import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema.ms import annotate as A  # noqa: E402
from jilfema.ms import compounds as C  # noqa: E402
from jilfema.ms import features as F  # noqa: E402
from jilfema.ms import inhouse as IH  # noqa: E402
from jilfema.ms import io as msio  # noqa: E402
from jilfema.ms import library as L  # noqa: E402
from jilfema.ms import quant as Q  # noqa: E402


def _batch():
    runs, samples, method, truth = Q.simulate_batch(n_samples=1, n_compounds=4)
    meth = Q.prepare_method(method)
    top = runs["Std_L7_50ugL"]
    a, b = meth.iloc[0], meth.iloc[1]  # Atrazine (DDA), Simazine (MSE)
    sp = []
    for s in top.spectra:
        s.function = 1
        sp.append(s)
        ga = np.exp(-0.5 * ((s.rt - a["RT (min)"]) / 0.03) ** 2)
        gb = np.exp(-0.5 * ((s.rt - b["RT (min)"]) / 0.03) ** 2)
        if ga > 0.3:  # DDA MS/MS of atrazine's precursor
            sp.append(msio.Spectrum(np.array([79.0, 104.0, 174.06]), np.array([2e3, 5e3, 1e4]) * ga, 2,
                                    s.rt + 0.001, precursor_mz=a["m/z"], polarity="positive"))
        # MSE high energy: two simazine fragments follow its peak, one ion is constant (another compound)
        sp.append(msio.Spectrum(np.array([96.06, 124.09, 132.03]), np.array([8e3 * gb + 5, 2e4 * gb + 5, 9e3]), 1,
                                s.rt + 0.002, function=2))
    runs["Std_L7_50ugL"] = msio.Run("Std_L7_50ugL", sp, "test")
    x, _ = Q.extract_many(runs, meth)
    cal, res, _ = Q.quantify(Q.peaks(x, meth, samples), samples, meth)
    return runs, meth, res, x


def test_spectra_and_retention_times_from_standards():
    runs, meth, res, x = _batch()
    e = IH.collect(runs, meth, res, x).set_index("Name")
    atz = dict(e.at["Atrazine", "Spectrum"])
    assert set(atz) == {79.0, 104.0, 174.06} and "MS/MS" in e.at["Atrazine", "Note"]
    sim = dict(e.at["Simazine", "Spectrum"])
    assert set(sim) == {96.06, 124.09}  # the constant ion was not a co-eluting fragment
    assert abs(e.at["Atrazine", "RT"] - meth.set_index("Compound").at["Atrazine", "RT (min)"]) < 0.03
    assert e.at["Diuron", "Spectrum"] is None and np.isfinite(e.at["Diuron", "RT"])  # RT only
    msp = IH.to_msp(e.reset_index())
    assert msp.count("Name:") == 2 and "RetentionTime:" in msp


def test_installed_library_requires_reference_verification():
    runs, meth, res, x = _batch()
    tmp = tempfile.mkdtemp()
    L.LIB_DIR, C.DB_DIR = os.path.join(tmp, "lib"), os.path.join(tmp, "db")
    entries = IH.collect(runs, meth, res, x)
    n_spec, n_cmp = IH.install(entries, "In-house test")
    assert n_spec == 2 and n_cmp == len(meth) - 2  # the two labelled internal standards have no formula here
    db = C.load("In-house test")
    assert "RT" in db and db["RT"].notna().all()
    run = runs["Std_L7_50ugL"]
    feats = F.detect(run, 5, 1000, 5)
    t = feats.assign(s=feats["area"])
    t.index = [f"F{i}" for i in range(len(t))]
    ann = A.annotate(t, ["s"], "positive", [db], [L.Library("In-house test")], {"s": run}, ppm=5)
    best = A.best(ann).set_index("Name")
    assert best.at["Atrazine", "Library score"] > 0.9 and best.at["Atrazine", "RT score"] > 0.9
    assert best.at["Atrazine", "Level"].startswith("2a")
    verified = db.copy()
    verified["Reference standard verified"] = verified["Name"].eq("Atrazine")
    confirmed = A.best(A.annotate(t, ["s"], "positive", [verified], [L.Library("In-house test")],
                                  {"s": run}, ppm=5)).set_index("Name")
    assert confirmed.at["Atrazine", "Level"].startswith("1")


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
