"""Checks of the quantitation batch: weighted calibration equal to statsmodels WLS, quadratic inverse, peak areas of
exact Gaussians, a simulated batch of 50 compounds against the true concentrations, internal-standard correction,
compound-specific scan selection (MS level, function, precursor), and reading from mzML files in parallel.
Run with: python tests/test_quant.py"""

import os
import sys
import tempfile

import numpy as np
import pandas as pd
import statsmodels.api as sm

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema.ms import io as msio  # noqa: E402
from jilfema.ms import quant as Q  # noqa: E402


def test_calibration_equals_weighted_least_squares():
    x = np.array([0.5, 1, 2, 5, 10, 20, 50.0])
    y = 1000 * x + 50 + np.array([3, -8, 12, -30, 45, -60, 150.0])
    for weight, w in (("None", np.ones(7)), ("1/x", 1 / x), ("1/x²", 1 / x ** 2)):
        f = Q.fit_curve(x, y, "Linear", weight)
        ref = sm.WLS(y, sm.add_constant(x), weights=w).fit()
        assert np.allclose([f["a"], f["b"]], ref.params, rtol=1e-9)
        assert abs(f["R²"] - ref.rsquared) < 1e-9
    f0 = Q.fit_curve(x, y, "Linear", "None", "Force through zero")
    assert f0["a"] == 0 and abs(f0["b"] - sm.OLS(y, x).fit().params[0]) < 1e-9
    fq = Q.fit_curve(x, 3 + 2 * x + 0.05 * x ** 2, "Quadratic", "None")
    assert np.allclose([fq["a"], fq["b"], fq["c"]], [3, 2, 0.05])
    assert np.allclose(Q.inverse(fq, 3 + 2 * 7.5 + 0.05 * 7.5 ** 2), 7.5)
    one = Q.fit_curve([1, 1, 1], [1, 2, 3])  # one level: single-point calibration through the origin
    assert one["Model"].startswith("Single point") and abs(one["b"] - 2.0) < 1e-12 and one["a"] == 0
    assert Q.fit_curve([], []) is None


def test_peak_area_of_a_gaussian():
    t = np.arange(4, 6, 0.005)
    y = 1e5 * np.exp(-0.5 * ((t - 5) / 0.03) ** 2)
    p = Q.integrate(t, y, 5.0, 0.3)
    assert p["Found"] and abs(p["RT"] - 5) < 0.005
    assert abs(p["Area"] / (1e5 * 0.03 * np.sqrt(2 * np.pi) * 60) - 1) < 0.015  # intensity × s (edges at 0.5 % of the height)
    assert Q.integrate(t, y, 5.0, 0.3, start=4.95, end=5.05)["Area"] < p["Area"]  # manual boundaries


def test_simulated_batch_recovers_true_concentrations():
    runs, samples, method, truth = Q.simulate_batch(n_samples=10)
    x, err = Q.extract_many(runs, method)
    assert not err and len(x) == len(runs)
    pk = Q.peaks(x, method, samples)
    cal, res, fits = Q.quantify(pk, samples, method)
    assert cal.dropna(subset=["R²"])["R²"].min() > 0.99
    m = res.merge(truth, on=["File", "Compound"])
    s = m[(m["Type"] == "Sample") & (m["True concentration"] > 0.5) & m["Calculated"].notna()]
    err = (s["Calculated"] / s["True concentration"] - 1).abs()
    assert err.median() < 0.08 and len(s) > 250
    qc = m[m["Type"] == "QC"]["Accuracy %"]
    assert abs(qc.mean() - 100) < 5
    zero = m[(m["Type"] == "Sample") & (m["True concentration"] == 0)]
    assert zero["Found"].mean() < 0.05  # few false positives
    ia = res[res["Compound"] == "Atrazine"]
    assert ia["IS response"].notna().all()  # internal-standard ratio used
    assert set(Q.matrix(res).columns) >= {"Atrazine", "Diuron"}


def test_scan_selection_by_level_function_and_precursor():
    S = msio.Spectrum
    t = np.arange(0, 4, 0.02)
    spectra = []
    for rt in t:
        g = np.exp(-0.5 * ((rt - 2) / 0.05) ** 2)
        spectra.append(S(np.array([200.1, 300.2]), np.array([1e4 * g + 1, 5e3 * g + 1]), 1, rt, function=1))
        spectra.append(S(np.array([150.05, 200.1]), np.array([8e3 * g + 1, 9e2 * g + 1]), 1, rt + 0.001,
                         function=2))  # MSE high energy
        spectra.append(S(np.array([120.0, 180.0]), np.array([3e3 * g + 1, 4e3 * g + 1]), 2, rt + 0.002,
                         precursor_mz=300.2))  # product ions of 300.2
    run = msio.Run("multi", spectra, "test")
    method = Q.prepare_method(pd.DataFrame([
        {"Compound": "MS1", "m/z": 200.1, "RT (min)": 2, "Function": 1},
        {"Compound": "Fragment HE", "m/z": 150.05, "RT (min)": 2, "Function": 2},
        {"Compound": "Product", "m/z": 180.0, "RT (min)": 2, "MS level": 2, "Precursor m/z": 300.2}]))
    x = Q.extract(run, method)
    for c, h in (("MS1", 1e4), ("Fragment HE", 8e3), ("Product", 4e3)):
        rt, y = x[(c, "quant")]
        assert abs(y.max() - h - 1) < 1, c  # each from its own scans only
    assert len(x[("MS1", "quant")][0]) == len(x[("Product", "quant")][0])


def test_reading_mzml_files_in_parallel():
    runs, samples, method, truth = Q.simulate_batch(n_samples=3, n_compounds=8)
    folder = tempfile.mkdtemp()
    for n, r in runs.items():
        msio.write_mzml(r, os.path.join(folder, n + ".mzML"))
    files = Q.list_files(folder)
    a, err = Q.extract_many(files, method, workers=2)
    b, _ = Q.extract_many({os.path.basename(f): runs[os.path.basename(f)[:-5]] for f in files}, method)
    assert not err and set(a) == set(b)
    f = os.path.basename(files[0])
    for k in a[f]:
        assert np.allclose(a[f][k][1], b[f][k][1], rtol=1e-4, atol=1e-3, equal_nan=True)  # same XICs from the file



def test_internal_standard_per_sample_and_comparison():
    runs, samples, method, truth = Q.simulate_batch(n_samples=6, n_compounds=10)
    x, _ = Q.extract_many(runs, method)
    pk = Q.peaks(x, method, samples)
    cal, res, _ = Q.quantify(pk, samples, method)
    atz = res[res["Compound"] == "Atrazine"]
    assert (atz["IS used"] == "Atrazine-d5").all()
    s1 = samples["File"][samples["Type"] == "Sample"].iloc[0]
    # sample list: this injection without internal standard; override table: one compound with the other IS
    samp = samples.assign(**{"Internal standard": ["(none)" if f == s1 else "" for f in samples["File"]]})
    cal2, res2, fits = Q.quantify(pk, samp, method, is_overrides={(s1, "Carbamazepine"): "Atrazine-d5"})
    r = res2.set_index(["File", "Compound"])
    assert r.at[(s1, "Atrazine"), "IS used"] == "" and r.at[(s1, "Carbamazepine"), "IS used"] == "Atrazine-d5"
    assert ("Carbamazepine", "") in fits or ("Atrazine", "") in fits  # calibration made for the other choice
    assert (cal2["Role"] == "Analyte (other internal standard)").any()
    m = res2.merge(truth, on=["File", "Compound"])
    one = m[(m["File"] == s1) & (m["Compound"] == "Atrazine")].iloc[0]
    if one["True concentration"] > 0.5:  # without IS: still right, only less precise
        assert abs(one["Calculated"] / one["True concentration"] - 1) < 0.25
    table, summ = Q.compare_is(pk, samples, method, "Atrazine")
    assert list(summ["Internal standard"]) == ["no internal standard", "Atrazine-d5", "Carbamazepine-d10"]
    assert summ["R²"].min() > 0.98 and set(table.columns) >= {"no internal standard", "Atrazine-d5"}
    st = Q.is_stability(res, method)
    assert set(st["Compound"]) == {"Atrazine-d5", "Carbamazepine-d10"} and st["% of standards"].between(70, 130).all()
    try:
        Q.quantify(pk, samples, method, is_overrides={(s1, "Atrazine"): "Nonexistent"})
        raise AssertionError("unknown internal standard accepted")
    except ValueError:
        pass



def test_acquisition_events_become_functions():
    S = msio.Spectrum

    def scans(filters=None, ces=None, pols=None):
        out = []
        for i in range(12):
            sp = S(np.array([100.0]), np.array([1.0]), 1, i * 0.1)
            if filters:
                sp.meta["filter"] = filters[i % len(filters)]
            if ces:
                sp.collision_energy = ces[i % len(ces)]
            if pols:
                sp.polarity = pols[i % len(pols)]
            out.append(sp)
        return out
    thermo = scans(filters=["FTMS + p ESI Full ms [100.00-1500.00]", "FTMS + p ESI Full ms [150.00-1500.00]",
                            "FTMS + p ESI sid=35.00 Full ms [50.00-1000.00]"])
    assert msio.assign_functions(thermo) == 2  # the mass range does not split an event; in-source CID does
    assert [x.function for x in thermo[:3]] == [1, 1, 2]
    agilent = scans(ces=[0.0, 20.0, 40.0])  # All Ions at three collision energies
    assert msio.assign_functions(agilent) == 3 and [x.function for x in agilent[:3]] == [1, 2, 3]
    switching = scans(pols=["positive", "negative"])
    assert msio.assign_functions(switching) == 2
    single = scans(filters=["FTMS + p ESI Full ms [100.00-1500.00]"])
    assert msio.assign_functions(single) == 1 and all(x.function == 0 for x in single)  # unchanged
    waters = scans()
    for i, x in enumerate(waters):
        x.function = 1 + i % 2
    msio.assign_functions(waters)
    assert [x.function for x in waters[:2]] == [1, 2]  # Waters numbers are kept



def test_mrm_batch_from_stored_transitions():
    runs, samples, method, truth = Q.simulate_mrm_batch(n_samples=8, n_compounds=10)
    meth = Q.prepare_method(method)
    x, err = Q.extract_many(runs, meth)
    assert not err and all(len(x[f][(c, "quant")][0]) for f in x for c in meth["Compound"])
    cal, res, _ = Q.quantify(Q.peaks(x, meth, samples), samples, meth)
    assert cal.dropna(subset=["R²"])["R²"].min() > 0.99
    m = res.merge(truth, on=["File", "Compound"])
    s = m[(m["Type"] == "Sample") & (m["True concentration"] > 0.5) & m["Calculated"].notna()]
    assert ((s["Calculated"] / s["True concentration"] - 1).abs()).median() < 0.08
    real = m[(m["True concentration"] > 1) & m["Found"]]
    assert not real["Flags"].str.contains("ion ratio").any()  # qualifier/quantifier ratio holds for real peaks
    # SIR: a Q1 alone uses a SIM channel
    from jilfema.ms.io import Chromatogram, Run
    t = np.arange(0, 5, 0.01)
    sim = Chromatogram("SIM SIC 300.1", "selected ion monitoring chromatogram", t,
                       1e4 * np.exp(-0.5 * ((t - 2.5) / 0.03) ** 2) + 5, 300.1, np.nan)
    r = Run("sir", [], "test", chromatograms=[sim])
    xm = Q.extract(r, Q.prepare_method(pd.DataFrame([{"Compound": "X", "Q1 (MRM/SIR)": 300.1, "RT (min)": 2.5}])))
    assert xm[("X", "quant")][1].max() > 9000


def test_integration_options():
    t = np.arange(4, 7, 0.005)
    tail = Q.emg(t, 2e5, 5.0, 0.03, 0.06)
    from scipy.integrate import trapezoid
    assert abs(trapezoid(Q.emg(np.arange(3, 9, 0.0005), 1.0, 5.0, 0.03, 0.06), dx=0.0005) - 1) < 1e-6
    p = Q.integrate(t, tail, 5.05, 0.3, model="Tailing peak fit (EMG)")
    assert abs(p["Area"] / (2e5 * 60) - 1) < 0.03 and p["Fit R²"] > 0.99
    g = Q.gaussian(t, 1e5, 5.0, 0.03)
    p = Q.integrate(t, g, 5.0, 0.3, model="Gaussian fit")
    assert abs(p["Area"] / (1e5 * 0.03 * np.sqrt(2 * np.pi) * 60) - 1) < 0.005
    two = g + Q.gaussian(t, 6e4, 5.25, 0.03)
    big = Q.integrate(t, two, 5.22, 0.3)
    near = Q.integrate(t, two, 5.22, 0.3, pick="Closest to the expected RT")
    assert abs(big["RT"] - 5.0) < 0.01 and abs(near["RT"] - 5.25) < 0.01 and big["Peaks in window"] == 2
    off = g + 1000  # constant offset: linear/horizontal baselines remove it, none keeps it
    a_lin = Q.integrate(t, off, 5.0, 0.3)["Area"]
    a_none = Q.integrate(t, off, 5.0, 0.3, baseline="None (drop lines to zero)")["Area"]
    assert a_none > a_lin * 1.05



def test_processed_batch_is_saved_in_the_project():
    from jilfema import project
    runs, samples, method, truth = Q.simulate_batch(n_samples=4, n_compounds=8)
    meth = Q.prepare_method(method)
    x, _ = Q.extract_many(runs, meth)
    f0 = samples["File"].iloc[5]
    S = {"qb_xics": x, "qb_samples": samples.assign(**{"Internal standard": ""}), "qb_method": method,
         "qb_meth_used": meth, "qb_override": {(f0, "Atrazine"): (6.0, 6.2)}, "qb_excl": {(f0, "Diuron")},
         "qb_percmp": {"Diuron": ("Quadratic", "1/x²", "Include intercept")},
         "qb_is_ov": pd.DataFrame({"File": [f0], "Compound": ["Simazine"], "Internal standard": ["(none)"]}),
         "qb_blank_on": True, "qb_blank_cmps": ["Atrazine"]}
    data = project.build(S, "batch")
    T = {}
    project.apply(T, project.read(data))
    assert T["qb_restored"] and set(T["qb_xics"]) == set(x)
    k = ("Atrazine", "quant")
    assert np.allclose(T["qb_xics"][f0][k][0], x[f0][k][0]) and np.allclose(T["qb_xics"][f0][k][1], x[f0][k][1],
                                                                              rtol=1e-6)
    assert T["qb_override"] == S["qb_override"] and T["qb_excl"] == S["qb_excl"]
    assert T["qb_percmp"]["Diuron"] == ("Quadratic", "1/x²", "Include intercept")
    assert T["qb_blank_on"] and T["qb_blank_cmps"] == ["Atrazine"]
    ov = {(r.File, r.Compound): r._3 for r in T["qb_is_ov"].itertuples()}
    a = Q.quantify(Q.peaks(x, meth, samples, S["qb_override"]), samples, meth, excluded=S["qb_excl"],
                   per_compound=S["qb_percmp"])[1]
    b = Q.quantify(Q.peaks(T["qb_xics"], T["qb_meth_used"], T["qb_samples"], T["qb_override"]), T["qb_samples"],
                   T["qb_meth_used"], excluded=T["qb_excl"], per_compound=T["qb_percmp"], is_overrides=ov)[1]
    same = a.merge(b, on=["File", "Compound"], suffixes=("", "_r"))
    keep = same["Compound"] != "Simazine"  # its internal standard was switched off in the saved table
    assert np.allclose(same.loc[keep, "Concentration"].fillna(-1), same.loc[keep, "Concentration_r"].fillna(-1),
                       rtol=1e-5)


def test_blank_subtraction_per_compound_and_sample():
    runs, samples, method, truth = Q.simulate_batch(n_samples=4, n_compounds=6)
    meth = Q.prepare_method(method)
    x, _ = Q.extract_many(runs, meth)
    blanks = set(samples.loc[samples["Type"] == "Blank", "File"])
    assert blanks
    smp1 = samples.loc[samples["Type"] == "Sample", "File"].iloc[0]
    # Add contamination to the synthetic traces, then detect/integrate it normally.
    # Editing Area/Found alone would leave zero signal scans: an unusable blank.
    for file in blanks:
        for (compound, kind), (times, values) in x[smp1].items():
            if compound not in ("Atrazine", "Terbutylazine"):
                continue
            rt, background = x[file].get((compound, kind), (times, np.zeros_like(values)))
            sampled = np.interp(rt, times, values)
            x[file][(compound, kind)] = (rt, sampled if kind == "mz" else background + 0.3 * sampled)
    pk = Q.peaks(x, meth, samples)
    contaminated = pk[pk["File"].isin(blanks) & pk["Compound"].isin(["Atrazine", "Terbutylazine"])]
    assert contaminated["Found"].all() and contaminated["Signal scans"].ge(3).all()
    base = Q.quantify(pk, samples, meth)[1].set_index(["File", "Compound"])
    skip = samples.loc[samples["Type"] == "Sample", "File"].iloc[1]
    res = Q.quantify(pk, samples, meth, blank={"on": True, "compounds": {"Atrazine"}, "skip_files": {skip},
                                                "types": ("Sample",)})[1].set_index(["File", "Compound"])
    r = res.loc[(smp1, "Atrazine")]
    assert r["Blank subtracted"] > 0 and abs(r["Calculated"] - (r["Before blank"] - r["Blank subtracted"])) < 1e-9
    assert res.loc[(smp1, "Atrazine"), "Concentration"] < base.loc[(smp1, "Atrazine"), "Concentration"]
    assert np.isclose(res.loc[(smp1, "Terbutylazine"), "Concentration"],
                      base.loc[(smp1, "Terbutylazine"), "Concentration"])
    assert np.isclose(res.loc[(skip, "Atrazine"), "Concentration"], base.loc[(skip, "Atrazine"), "Concentration"],
                      equal_nan=True)
    qc = [f for f in samples.loc[samples["Type"] == "QC", "File"]]
    for f in qc:  # QCs are left alone unless asked
        assert np.isclose(res.loc[(f, "Atrazine"), "Concentration"], base.loc[(f, "Atrazine"), "Concentration"],
                          equal_nan=True)


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
