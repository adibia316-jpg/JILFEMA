"""Checks of the MS tools against references. Run with:  python tests/test_ms_tools.py"""

import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema.ms import chem, tools  # noqa: E402


def close(actual, expected, abs=0.0, rel=0.0):
    np.testing.assert_allclose(np.asarray(actual, float), np.asarray(expected, float), atol=abs, rtol=rel)


A = np.array([[69.0, 8.0], [86.0, 100.0], [99.0, 12.0], [155.0, 30.0], [173.0, 55.0], [201.1, 9.0]], np.float32)
B = np.array([[69.01, 10.0], [86.0, 80.0], [127.0, 15.0], [155.0, 35.0], [173.0, 60.0], [210.0, 5.0]], np.float32)


def test_entropy_similarity_matches_ms_entropy():
    """Reference values from the ms_entropy package 1.5.3 (Li et al. 2021) for the spectra A and B."""
    a = (A[:, 0].astype(float), A[:, 1].astype(float))
    b = (B[:, 0].astype(float), B[:, 1].astype(float))
    close(tools.entropy_similarity(*a, *b, 0.02, "Da"), 0.8272585868835449, abs=1e-6)
    close(tools.entropy_similarity(*a, *b, 0.02, "Da", weighted=False), 0.8971890807151794, abs=1e-6)
    close(tools.entropy_similarity(*a, *b, 10, "ppm"), 0.7470695972442627, abs=1e-6)
    close(tools.entropy_similarity(*a, *a), 1.0, abs=1e-9)


def test_kendrick_pfca_series():
    """[M-H]- of C4-C10 perfluorocarboxylic acids share one CF2 Kendrick mass defect and form one series."""
    mz = [chem.ADDUCTS["[M-H]-"].mz(chem.monoisotopic_mass(chem.parse_formula(f"C{n}HF{2 * n - 1}O2")))
          for n in range(4, 11)]
    close(mz[4], 412.9664, abs=1e-4)  # PFOA [M-H]-
    km, kmd = tools.kendrick(mz, "CF2")
    assert np.ptp(kmd) < 1e-6
    ids = tools.homologue_series(np.r_[mz, 195.0877, 237.1022], "CF2")
    assert len(set(ids[:7])) == 1 and ids[0] >= 0 and (ids[7:] == -1).all()


def test_mass_defect_filter():
    keep = tools.mass_defect_filter([253.0972, 223.0866, 413.0, 238.05], 237.1022)
    assert keep.tolist() == [True, True, False, False]


def test_tolerance_units():
    close(chem.tol_da(200, 5, "ppm"), 0.001)
    close(chem.tol_da(200, 5, "mDa"), 0.005)
    close(chem.tol_da(200, 0.01, "Da"), 0.01)


def test_isotope_pattern_caffeine():
    """M+1 of [C8H10N4O2+H]+ from IUPAC abundances: 13C 8x1.0816 %, 15N 4x0.3653 %, 2H 11x0.0115 %, 17O 2x0.0381 %."""
    pat = chem.isotope_pattern(chem.parse_formula("C8H11N4O2"), 1, 0.001)
    expected = 8 * 1.0816 + 4 * 0.3653 + 11 * 0.0115 + 2 * 0.0381
    close(pat[1][1], expected, abs=0.05)


def test_fragment_subformulas_caffeine():
    """Known caffeine [M+H]+ fragments: C6H8N3O+ 138.0662, C5H8N3+ 110.0713, C4H7N2+ 83.0604."""
    prec = chem.parse_formula("C8H11N4O2")
    for mz, expected in ((138.0662, "C6H8N3O"), (110.0713, "C5H8N3"), (83.0604, "C4H7N2")):
        best = chem.subformulas(prec, mz, 0.003)[0][0]
        assert chem.format_formula(best) == expected


def _gauss(t, c, w=0.06):
    return np.exp(-((t - c) / w) ** 2)


def test_integration_gaussian_area():
    """Area of h*exp(-(t/w)^2) is h*w*sqrt(pi)."""
    from jilfema.ms import acquisition as acq
    t = np.linspace(0, 6, 3001)
    r = acq.integrate(t, 1e5 * _gauss(t, 3.0, 0.05), 2.7, 3.3, baseline="none")
    close(r["Area (×min)"], 1e5 * 0.05 * np.sqrt(np.pi), rel=1e-4)
    close(r["Apex RT"], 3.0, abs=0.002)


def test_fragment_check_mse_and_modes():
    """Simulated MSE run: co-eluting fragments are found (r > 0.99) and the modes are recognised."""
    from jilfema.ms import acquisition as acq
    from jilfema.ms import io as msio
    rng = np.random.default_rng(2)
    sp = []
    for i in range(240):
        rt = 2.0 + i * 0.01
        for func in (1, 2):
            if func == 1:
                mz = np.r_[195.0877, rng.uniform(100, 500, 20)]
                it = np.r_[1e5 * _gauss(rt, 3.0) + 50, rng.uniform(10, 300, 20)]
            else:
                mz = np.r_[138.0662, 110.0713, 83.0604, rng.uniform(60, 190, 20)]
                it = np.r_[6e4 * _gauss(rt, 3.0), 3e4 * _gauss(rt, 3.0), 1.5e4 * _gauss(rt, 3.0),
                           rng.uniform(10, 200, 20)] + 20
            o = np.argsort(mz)
            sp.append(msio.Spectrum(mz=mz[o], intensity=it[o], ms_level=1, rt=rt, function=func,
                                    scan_id=f"function={func} scan={i}"))
    run = msio.Run("sim", sp, "mzML")
    modes = acq.describe(run)["Mode"].tolist()
    assert "low energy" in modes[0] and "high energy" in modes[1]
    res = acq.fragment_check(run, 195.0877, 3.0, 0.5, 10, "ppm", n_fragments=3)
    close(sorted(res["table"]["Fragment m/z"]), [83.0604, 110.0713, 138.0662], abs=1e-3)
    assert (res["table"]["Correlation with precursor"] > 0.99).all() and res["table"]["Co-elutes"].all()


def _synthetic_waters(folder, corrupt=False, msms=None, extra=()):
    """A small Waters-style .raw folder: MS functions with 12-byte records, 30-byte index, stored TIC.
    msms: {function: (set mass, collision energy)} — those functions are TOF MSMS functions (targeted MS/MS);
    extra: further function numbers written as data without MS parameters (lock-mass / detector channels)."""
    import struct
    os.makedirs(folder, exist_ok=True)
    msms = msms or {}
    funcs = sorted(msms) if msms else [1, 2]
    with open(os.path.join(folder, "_HEADER.TXT"), "w") as fh:
        fh.write("$$ Acquired Name: synthetic\n")
    with open(os.path.join(folder, "_extern.inf"), "w") as fh:
        for f in funcs:
            if f in msms:
                fh.write(f"Function Parameters - Function {f} - TOF MSMS FUNCTION\nData Format\t\tContinuum\n"
                         f"Set Mass\t\t\t{msms[f][0]}\nCollision Energy\t\t{msms[f][1]}\n")
            else:
                fh.write(f"Function Parameters - Function {f} - TOF PARENT FUNCTION\nData Format\t\tContinuum\n")
    rng = np.random.default_rng(1)
    for func in list(funcs) + list(extra):
        idx, dat = bytearray(), bytearray()
        for i in range(40):
            mz = np.sort(rng.uniform(100, 1500, 150))
            inten = rng.uniform(10, 500, 150)
            words, total = [], 0.0
            for m, v in zip(mz, inten):
                e = int(np.floor(np.log2(v))) + 1
                mant = int(v / 2 ** (e - 21))
                E = int(np.floor(np.log2(m))) + 1
                words.append(struct.pack("<III", (e << 22) | mant, (E << 27) | int(m / 2 ** (E - 27)), 0))
                total += mant * 2.0 ** (e - 21)
            rec = bytearray(30)
            struct.pack_into("<I", rec, 4, 150)
            struct.pack_into("<f", rec, 8, total * (1.5 if corrupt else 1.0))
            struct.pack_into("<f", rec, 12, 1.0 + i * 0.01)
            struct.pack_into("<Q", rec, 0x16, len(dat))
            idx += rec
            dat += b"".join(words)
        with open(os.path.join(folder, f"_FUNC{func:03d}.IDX"), "wb") as fh:
            fh.write(idx)
        with open(os.path.join(folder, f"_FUNC{func:03d}.DAT"), "wb") as fh:
            fh.write(dat)


def test_waters_direct_reading_and_tic_check():
    import tempfile
    from jilfema.ms import waters_run
    tmp = tempfile.mkdtemp()
    good, bad = os.path.join(tmp, "good.raw"), os.path.join(tmp, "bad.raw")
    _synthetic_waters(good)
    _synthetic_waters(bad, corrupt=True)
    run = waters_run.open_waters(good, use_cache=False)
    assert len(run.spectra) == 80
    s = run.spectra[3]
    close(s.tic, run.table.loc[3, "tic"], rel=1e-9)
    try:
        waters_run.open_waters(bad, use_cache=False)
        raise AssertionError("a run whose intensities do not match the stored TIC must be refused")
    except waters_run.WatersDecodeError:
        pass



def test_waters_tof_msms_functions_are_read():
    """A targeted MS/MS run (only TOF MSMS functions, as on a Xevo G3: no survey MS function) opens directly: every
    function becomes MS/MS scans of its set mass and collision energy; the TIC check still applies."""
    import tempfile
    from jilfema.ms import waters_run
    tmp = tempfile.mkdtemp()
    prec = {f: (150.0 + 20 * f, 15 + f) for f in range(1, 17)}
    raw = os.path.join(tmp, "msms.raw")
    _synthetic_waters(raw, msms=prec, extra=(17,))
    funcs = {n: (k, ok, why) for n, k, ok, why in waters_run.ms_functions(raw)}
    assert funcs[1][1] and "MS/MS of m/z 170.0000" in funcs[1][2] and "CE 16" in funcs[1][2]
    assert not funcs[17][1]  # lock-mass / detector channel without MS parameters: left out
    run = waters_run.open_waters(raw, use_cache=False)
    assert len(run.spectra) == 16 * 40 and set(run.table["ms_level"]) == {2}
    sp = run.spectra[int(np.nonzero(run.table["function"].to_numpy() == 5)[0][0])]
    assert sp.ms_level == 2 and sp.precursor_mz == 250.0 and sp.collision_energy == 20
    assert abs(sp.tic - run.table.loc[run.table["function"] == 5, "tic"].iloc[0]) < 1e-6 * sp.tic
    bad = os.path.join(tmp, "bad.raw")
    _synthetic_waters(bad, corrupt=True, msms=prec)
    try:
        waters_run.open_waters(bad, use_cache=False)
        raise AssertionError("MS/MS functions whose intensities do not match the stored TIC must be refused")
    except waters_run.WatersDecodeError:
        pass


def test_library_import_and_search():
    """MSP (NIST style, ';'-separated peaks) and MGF libraries are indexed and searched; the right compound wins."""
    import tempfile
    from jilfema.ms import library as L
    tmp = tempfile.mkdtemp()
    L.LIB_DIR = os.path.join(tmp, "libs")
    msp = ("Name: Caffeine\nPrecursor_type: [M+H]+\nPrecursorMZ: 195.0877\nFormula: C8H10N4O2\nIon_mode: P\n"
           "Num Peaks: 3\n138.0662 1000; 110.0713 450\n83.0604 200\n\n"
           "Name: Decoy\nPrecursorMZ: 195.0880\nIon_mode: P\nNum Peaks: 3\n150.0 1000\n120.0 500\n95.0 100\n")
    mgf = ("BEGIN IONS\nTITLE=Carbamazepine\nPEPMASS=237.1022\nIONMODE=Positive\n194.0964 1000\n192.0808 300\n"
           "179.0730 150\nEND IONS\n")
    for name, text in (("a.msp", msp), ("b.mgf", mgf)):
        with open(os.path.join(tmp, name), "w") as fh:
            fh.write(text)
        L.build_index(os.path.join(tmp, name))
    assert L.installed() == {"a": 2, "b": 1}
    libs = [L.Library("a"), L.Library("b")]
    hits = L.search(libs, [83.0605, 110.0712, 138.0663], [180, 470, 1000], 195.0877, polarity=1, min_score=0.3,
                    min_matched=2)
    assert hits.iloc[0]["Name"] == "Caffeine" and hits.iloc[0]["Score"] > 0.95 and len(hits) == 1
    hits = L.search(libs, [179.073, 192.081, 194.096], [100, 280, 1000], 237.1023, min_score=0.3)
    assert hits.iloc[0]["Name"] == "Carbamazepine"


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
