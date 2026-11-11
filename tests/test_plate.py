"""Checks of the 96-well plate analysis. Run with:  python tests/test_plate.py"""

import io
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import ecotox as e  # noqa: E402
from jilfema import plate as P  # noqa: E402


def test_reading_plate_reader_text():
    """Tab-separated block with A–H, 1–12 headers and decimal commas is read exactly."""
    g = pd.DataFrame(np.arange(96).reshape(8, 12) / 10, index=P.ROWS, columns=[str(c) for c in P.COLS])
    txt = "\t" + "\t".join(map(str, P.COLS)) + "\n" + "\n".join(
        r + "\t" + "\t".join(f"{v:.1f}".replace(".", ",") for v in g.loc[r]) for r in P.ROWS)
    assert np.allclose(P.parse_grid(txt).to_numpy(), g.to_numpy())


def test_well_lists_and_conflicts():
    assert P.parse_wells("A1, A2, C5, D9") == ["A1", "A2", "C5", "D9"]
    assert P.parse_wells("B2-B4") == ["B2", "B3", "B4"] and P.parse_wells("B2:D2") == ["B2", "C2", "D2"]
    assert len(P.parse_wells("B2:D4")) == 9 and len(P.parse_wells("row C")) == 12
    table = pd.DataFrame([{"Group": "", "Type": "Control", "Concentration": 0, "Wells": "A1, A2"},
                          {"Group": "X", "Type": P.TYPES[0], "Concentration": 1, "Wells": "A2"}])
    try:
        P.map_from_assignments(table)
        raise AssertionError("a well given to two groups must be refused")
    except ValueError as ex:
        assert "A2" in str(ex)


def test_randomised_layout_counts():
    m = P.layout_random(7, 6, 6, 4, skip_edges=True, seed=1)
    labs = pd.Series([v for v in m.to_numpy().ravel() if v]).value_counts()
    assert labs["Ctrl"] == 6 and labs["Blank"] == 4 and all(labs[f"T{i}"] == 6 for i in range(1, 8))
    assert all(not m.loc[w[0], w[1:]] for w in P.EDGE)


def test_ec50_recovered_from_simulated_plate():
    """Simulated randomised algal plate with true EC50 = 1.0 mg/L (growth rate, log-logistic slope 2.2)."""
    m, lev, s0, s1 = P.example()
    d, summ = P.analyse(P.long_table(m, s1, lev, 1, s0), "Mean of Blank wells", "Growth rate", 3.0)
    t = P.dose_table(d)
    f = e.fit_continuous(t["Concentration"], t["Response"], "Log-logistic", fix_c=0)
    est, lo, hi, _ = f.ecx(50)
    assert lo < 1.0 < hi and abs(est - 1.0) < 0.05
    assert abs(f.ecx(10)[0] - (1 / 9) ** (1 / 2.2)) < 0.03


def test_blank_correction_per_level():
    """A coloured substance: per-level blanks remove its own signal exactly."""
    m = P.empty_grid()
    for w in ("B2", "B3", "B4"):
        m.loc[w[0], w[1:]] = "Ctrl"
    for w in ("C2", "C3", "C4"):
        m.loc[w[0], w[1:]] = "T1"
    for w in ("D2", "D3"):
        m.loc[w[0], w[1:]] = "B1"
    m.loc["E", "2"] = "Blank"
    g = P.empty_grid(0.0).astype(float) + 10.0
    for w in ("B2", "B3", "B4"):
        g.loc[w[0], w[1:]] = 110.0
    for w in ("C2", "C3", "C4"):
        g.loc[w[0], w[1:]] = 80.0          # 50 from organisms + 30 colour
    for w in ("D2", "D3"):
        g.loc[w[0], w[1:]] = 30.0          # colour only
    lev = pd.DataFrame({"Label": ["T1"], "Concentration": [5.0]})
    d, summ = P.analyse(P.long_table(m, g, lev), "Per level (B1, B2… wells)", "% of control")
    assert np.isclose(summ.set_index("Label").loc["T1", "Mean"], 50.0)


def test_results_workbook_has_charts():
    from openpyxl import load_workbook
    m, lev, s0, s1 = P.example()
    d, summ = P.analyse(P.long_table(m, s1, lev, 1, s0), "Mean of Blank wells", "Growth rate", 3.0)
    t = P.dose_table(d)
    f = e.fit_continuous(t["Concentration"], t["Response"], "Log-logistic", fix_c=0)
    ect = pd.DataFrame([{"Endpoint": "EC50", "Estimate": f.ecx(50)[0]}])
    x = P.results_workbook(m, lev, {1: {"start": s0, "end": s1}}, d, summ, ect, f, "mg/L", "Growth rate", P.qc(d),
                           "Log-logistic")
    wb = load_workbook(io.BytesIO(x))
    assert {"Results", "Wells", "Layout", "Organised data"} <= set(wb.sheetnames)
    assert len(wb["Results"]._charts) == 1 and len(wb["Wells"]._charts) == 1


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
