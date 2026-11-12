"""Checks of non-target LC-HRMS (feature detection, alignment, gap filling, filters, annotation, statistics) on
simulated studies with known compounds, areas, fold changes and retention-time drift. Run with:
python tests/test_features.py"""

import os
import sys
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema.ms import features as F  # noqa: E402

warnings.filterwarnings("ignore")


def _match(table, c, rt=0.6):
    return table[(abs(table["mz"] - c["mz"]) / c["mz"] * 1e6 < 10) & (abs(table["rt"] - c["rt"]) < rt)]


def _study(seed, drift):
    runs, info, truth = F.simulate_study(seed=seed, drift=drift)
    per = {s: F.detect(r) for s, r in runs.items()}
    return runs, info, truth, per


def test_every_compound_found_once_and_areas_right():
    runs, info, truth, per = _study(11, 0.12)
    table, _, model = F.align(per)
    samples = list(runs)
    assert all(len(_match(table, c)) == 1 for _, c in truth.iterrows())
    filled, mask = F.gap_fill(table, runs, samples, model)
    assert not filled[samples].isna().any().any() and mask.values.sum() > 0
    ctl = [s for s in samples if s.startswith("Cont")]
    ratio = [_match(filled, c)[ctl].iloc[0].mean() / c["area"] for _, c in truth[~truth["blank"]].iterrows()]
    assert 0.9 < np.median(ratio) < 1.05  # areas (× min) as simulated, slightly less (peak tails)
    qcs = [s for s in samples if s.startswith("QC")]
    rsd = [100 * _match(filled, c)[qcs].iloc[0].std() / _match(filled, c)[qcs].iloc[0].mean()
           for _, c in truth[~truth["blank"]].iterrows()]
    assert np.median(rsd) < 12  # simulated variation about 8 %


def test_retention_time_drift_is_corrected():
    runs, info, truth, per = _study(11, 0.45)
    raw, _, _ = F.align(per, correct_rt=False)
    corrected, _, model = F.align(per, correct_rt=True)
    split_raw = sum(len(_match(raw, c)) > 1 for _, c in truth.iterrows())
    split_corr = sum(len(_match(corrected, c)) > 1 for _, c in truth.iterrows())
    assert split_raw > 10 and split_corr == 0 and len(model) == len(runs)


def test_filters_annotation_and_statistics():
    runs, info, truth, per = _study(5, 0.12)
    samples = list(runs)
    table, _, model = F.align(per)
    table, _ = F.gap_fill(table, runs, samples, model)
    flags = F.filters(table, info)
    for _, c in truth[truth["blank"]].iterrows():  # blank contaminants are flagged
        assert flags.loc[_match(table, c).index, "Blank"].all()
    ann = F.annotate(table, samples)
    assert (ann["Isotope"] != "").sum() >= 25 and (ann["Adduct"] != "").sum() >= 3
    v = F.volcano(table[flags["keep"]], info, "Control", "Treated")
    tp = fp = n_true = 0
    for _, c in truth[~truth["blank"]].iterrows():
        m = _match(v, c)
        changed = abs(np.log2(c["fold"])) > 1
        n_true += changed
        if len(m):
            sig = m["FDR (BH)"].iloc[0] < 0.05
            assert abs(m["log2 fold change"].iloc[0] - np.log2(c["fold"])) < 0.8
            tp += sig and changed
            fp += sig and not changed
    assert tp >= n_true - 1 and fp <= 1
    sc, ev = F.pca_scores(table[flags["keep"]], [s for s in samples if s[:4] in ("Cont", "Trea")])
    assert sc.loc[[s for s in sc.index if s.startswith("Cont")], "PC1"].mean() * \
        sc.loc[[s for s in sc.index if s.startswith("Trea")], "PC1"].mean() < 0  # groups on opposite sides


def test_benjamini_hochberg():
    p = np.array([0.01, 0.04, 0.03, 0.005])
    assert np.allclose(F.bh(p), [0.02, 0.04, 0.04, 0.02])



def test_main_function_of_multi_function_files():
    from jilfema.ms.io import Run, Spectrum
    sp = []
    for t in np.arange(0, 3, 0.02):
        g = np.exp(-0.5 * ((t - 1.5) / 0.04) ** 2)
        sp.append(Spectrum(np.array([250.1]), np.array([1e5 * g + 10]), 1, t, function=1))   # low energy
        sp.append(Spectrum(np.array([120.0]), np.array([5e4 * g + 10]), 1, t + 0.005, function=2))  # high energy
    sp += [Spectrum(np.array([556.28]), np.array([1e4]), 1, t, function=3) for t in np.arange(0, 3, 0.5)]  # lock mass
    run = Run("mse", sp, "test")
    assert F.main_function(run) == 1
    feats = F.detect(run, 5, 1000, 5)
    assert len(feats) == 1 and abs(feats["mz"].iloc[0] - 250.1) < 0.001  # not mixed with the high-energy scans


def test_annotation_scores_and_levels():
    from jilfema.ms import annotate as A
    from jilfema.ms import compounds as C
    from jilfema.ms import quant as Q
    runs, samples, method, truth = Q.simulate_batch(n_samples=1, n_compounds=12)
    names = ["Std_L5_10ugL", "Std_L6_20ugL", "Std_L7_50ugL"]
    per = {n: F.detect(runs[n], 5, 1000, 5) for n in names}
    table, _, _ = F.align(per, 10, 0.15, False)
    ann = A.annotate(table, names, "positive", [C.example_suspects()], None, None, ppm=5)
    best = A.best(ann).set_index("Name")
    for name in ("Atrazine", "Diuron", "Carbamazepine", "Caffeine"):
        assert name in best.index, name
        assert abs(best.at[name, "Error (ppm)"]) < 3 and best.at[name, "Level"].startswith(("4", "5"))
    cbz = best.loc["Carbamazepine"]  # its 13C peak is in the data: the isotope ratio supports the formula
    assert abs(cbz["M+1/M observed"] - cbz["M+1/M theoretical"]) < 0.03 and cbz["Isotope score"] > 0.8
    assert best["Combined score"].between(0, 1).all()
    with_rt = C.example_suspects().assign(RT=np.nan)
    with_rt.loc[with_rt["Name"] == "Atrazine", "RT"] = 6.10
    ann2 = A.annotate(table, names, "positive", [with_rt], None, None, ppm=5)
    a2 = A.best(ann2).set_index("Name").loc["Atrazine"]
    assert a2["RT score"] > 0.9
    assert A.level({"Library score": 0.9, "RT score": 0.9}).startswith("2a")
    assert A.level({"Library score": 0.9, "RT score": 0.9,
                    "Reference standard verified": True}).startswith("1")
    assert A.level({"Library score": 0.9}).startswith("2a") and A.level({"In-silico score": 0.6}).startswith("3")


def test_folder_runs_in_parallel_equal_sequential():
    import tempfile
    from jilfema.ms import io as msio
    from jilfema.ms import quant as Q
    runs, *_ = Q.simulate_batch(n_samples=2, n_compounds=6)
    folder = tempfile.mkdtemp()
    for n in list(runs)[:4]:
        msio.write_mzml(runs[n], os.path.join(folder, n + ".mzML"))
    fr = F.FolderRuns(Q.list_files(folder))
    assert len(fr) == 4 and set(fr) == set(list(runs)[:4])
    a, e1 = F.detect_many(fr, list(fr), workers=2, ppm=5, min_height=1000, min_scans=5)
    b, e2 = F.detect_many(fr, list(fr), workers=1, ppm=5, min_height=1000, min_scans=5)
    assert not e1 and not e2
    for n in fr:
        assert np.allclose(a[n]["mz"], b[n]["mz"]) and np.allclose(a[n]["area"], b[n]["area"])
    assert len(fr._cache) <= 2  # only the last files stay in memory


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
