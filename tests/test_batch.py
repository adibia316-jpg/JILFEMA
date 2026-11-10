"""Checks of batch analyses and templates. Run with:  python tests/test_batch.py"""

import os
import sys
import tempfile
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import batch as B  # noqa: E402
from jilfema import ecotox as E  # noqa: E402
from jilfema import templates as T  # noqa: E402

warnings.filterwarnings("ignore")


def test_batch_dose_response_equals_single_fits_and_recovers_truth():
    d = B.example_dose_response()
    tab, fits = B.dose_response(d, "Compound", "Conc_ug_L", "Inhibition_pct", ecx=(50,),
                                limits="2 parameters: % effect from 0 to 100")
    truth = {"Diuron": 12.0, "Copper": 45.0, "Triclosan": 3.0}
    for _, r in tab.iterrows():
        assert r["EC50 low"] < truth[r["Group"]] < r["EC50 high"], r["Group"]
        sub = d[d.Compound == r["Group"]]
        single = E.fit_continuous(sub.Conc_ug_L, sub.Inhibition_pct, r["Best model"], fix_c=100.0, fix_d=0.0)
        assert np.isclose(single.ecx(50)[0], r["EC50"])


def test_batch_calibration_matches_hand_calculation():
    d = B.example_calibration()
    cal, unk = B.calibration(d, "Analyte", "Conc_ug_L", "Area", "Sample")
    for a, g in d.groupby("Analyte"):
        std = g.dropna(subset=["Conc_ug_L"])
        b1, b0 = np.polyfit(std.Conc_ug_L, std.Area, 1)
        row = cal.set_index("Analyte").loc[a]
        assert np.isclose(row["Slope"], b1) and np.isclose(row["Intercept"], b0)
        res = std.Area - (b0 + b1 * std.Conc_ug_L)
        syx = np.sqrt((res ** 2).sum() / (len(std) - 2))
        assert np.isclose(row["LOD"], 3.3 * syx / b1)
        u = unk[unk.Analyte == a]
        assert np.allclose(u["Concentration"], (u["Response"] - b0) / b1)
    assert (unk["CI low"] < unk["Concentration"]).all() and (unk["Concentration"] < unk["CI high"]).all()


def test_templates_save_and_apply():
    S = {T.STORE: {"dr_ecx": "10, 50", "dr_models": ["Log-logistic"], "wq_tr_alpha": 0.05},
         T.PAGE_OF: {"dr_ecx": "Ecotoxicology", "dr_models": "Ecotoxicology", "wq_tr_alpha": "Water quality"}}
    tpl = T.make(S, "Ecotoxicology", "Daphnia 48 h")
    assert set(tpl["settings"]) == {"dr_ecx", "dr_models"}
    folder = tempfile.mkdtemp()
    T.save(tpl, folder)
    back = T.load_all(folder)[0]
    S2 = {}
    n = T.apply(S2, back, ["🐟 Ecotoxicology", "💧 Water quality"])
    assert n == 2 and S2["dr_ecx"] == "10, 50" and S2["nav_page"] == "🐟 Ecotoxicology"
    for bad in ["[]", '{"name": "x"}', "not json"]:
        try:
            T.parse(bad)
        except ValueError:
            continue
        raise AssertionError("bad template accepted")


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
