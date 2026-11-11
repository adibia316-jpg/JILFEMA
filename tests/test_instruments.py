"""Checks of the instrument-export readers (plate readers, ICP-MS and GC-MS reports) on files laid out as the
instruments write them. Run with: python tests/test_instruments.py"""

import io
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema import instruments as I  # noqa: E402

RNG = np.random.default_rng(0)
WELLS = [f"{r}{c:02d}" for r in "ABCDEFGH" for c in range(1, 13)]


def tecan_xlsx():
    rows = [["Application: Tecan i-control"], ["Date: 2025-01-01"], [], ["Label1"], ["<>"] + list(range(1, 13))]
    a = RNG.uniform(0.05, 1.2, (8, 12)).round(4)
    rows += [[r] + list(a[k]) for k, r in enumerate("ABCDEFGH")]
    rows += [[], ["Label2 (Fluorescence)"], ["<>"] + list(range(1, 13))]
    rows += [[r] + list(RNG.integers(100, 9000, 12)) for r in "ABCDEFGH"]
    buf = io.BytesIO()
    with pd.ExcelWriter(buf) as xw:
        pd.DataFrame(rows).to_excel(xw, header=False, index=False, sheet_name="Sheet2")
    return buf.getvalue(), a


def test_tecan_blocks_with_labels():
    data, a = tecan_xlsx()
    plates = I.all_plates(data, "tecan.xlsx")
    assert [lb for lb, _ in plates] == ["Label1", "Label2 (Fluorescence)"]
    assert np.allclose(plates[0][1].to_numpy(), a)
    assert plates[0][1].shape == (8, 12) and list(plates[0][1].index) == list("ABCDEFGH")


def test_bmg_well_list_with_padded_wells():
    vals = RNG.integers(1000, 5000, 96)
    csv = "User: x\nTest name: algae\n\nWell,Content,Raw Data (485/520)\n" + "\n".join(
        f"{w},Sample X{i},{v}" for i, (w, v) in enumerate(zip(WELLS, vals)))
    plates = I.all_plates(csv.encode(), "bmg.csv")
    assert len(plates) == 1 and plates[0][0] == "Raw Data (485/520)"
    assert np.allclose(plates[0][1].to_numpy().ravel(), vals)


def test_softmax_block_without_row_letters():
    a = RNG.uniform(0, 1, (8, 12)).round(3)
    txt = "Plate:\tPlate1\t1.3\tPlateFormat\n\tTemperature(C)\t" + "\t".join(map(str, range(1, 13))) + "\n" + \
        "\n".join(("\t23.1\t" if k == 0 else "\t\t") + "\t".join(f"{v:.3f}" for v in a[k]) for k in range(8))
    plates = I.all_plates(txt.encode(), "softmax.txt")
    assert len(plates) == 1 and np.allclose(plates[0][1].to_numpy(), a)


def test_kinetic_wells_as_columns():
    df = pd.DataFrame({"Time [s]": [0, 60, 120], **{w.replace("0", "", 1) if w[1] == "0" else w: [1, 2, 3]
                                                     for w in WELLS[:24]}})
    t, wells = I.kinetic_wells(df)
    assert list(t) == [0, 60, 120] and len(wells) == 24 and "A1" in wells


def test_icpms_two_header_rows_and_below_lod():
    icp = ("Sample,,7  Li  [ No Gas ],,,75  As  [ He ],,\n"
           "Data File,Sample Name,Conc. [ ppb ],CPS,Conc. RSD,Conc. [ ppb ],CPS,Conc. RSD\n"
           "001CALB.d,Blank,0.000,120,,<0.000,30,\n002CAL1.d,Std 1,1.000,5230,1.2,1.000,890,2.1\n"
           "003SMPL.d,River A,0.523,2711,1.8,0.212,190,3.3\n")
    t, _, notes = I.report_table(icp.encode(), "icpms.csv", below="empty")
    assert t["75 As [ He ] Conc. [ ppb ]"].dtype == float
    kept, _, _ = I.report_table(icp.encode(), "icpms.csv")
    assert kept["75 As [ He ] Conc. [ ppb ]"].tolist() == ["<0.000", 1.0, 0.212]
    assert "7 Li [ No Gas ] Conc. [ ppb ]" in t.columns and "75 As [ He ] CPS" in t.columns
    assert t["75 As [ He ] Conc. [ ppb ]"].dtype == float and np.isnan(t["75 As [ He ] Conc. [ ppb ]"][0])
    assert t["7 Li [ No Gas ] Conc. [ ppb ]"].tolist() == [0.0, 1.0, 0.523]
    assert any("Sample Name" in n for n in notes) and any("Below the limit" in n for n in notes)


def test_gcms_quant_report_with_title_lines():
    gc = ("Quantitation Report\nBatch: 2025-03\n\nName,Type,Atrazine,,Simazine,\n,,Resp.,Final Conc.,Resp.,"
          "Final Conc.\nCal 1,Cal,12000,0.5,9000,0.5\nCal 2,Cal,24500,1.0,18200,1.0\nSample 1,Sample,15000,0.62,n.d.,"
          "n.d.\n")
    t, _, notes = I.report_table(gc.encode(), "gcms.csv", below="empty")
    assert list(t.columns) == ["Name", "Type", "Atrazine Resp.", "Atrazine Final Conc.", "Simazine Resp.",
                               "Simazine Final Conc."]
    assert t["Atrazine Final Conc."].tolist() == [0.5, 1.0, 0.62] and np.isnan(t["Simazine Resp."][2])
    assert any("Sample types" in n for n in notes)


def test_decimal_comma_semicolon_csv():
    txt = "Probe;Cd [µg/L];Pb [µg/L]\nA;0,12;1,5\nB;0,30;2,25\n"
    t, _, _ = I.report_table(txt.encode(), "x.csv")
    assert t["Cd [µg/L]"].tolist() == [0.12, 0.30] and t["Pb [µg/L]"].tolist() == [1.5, 2.25]


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print("passed:", name)
