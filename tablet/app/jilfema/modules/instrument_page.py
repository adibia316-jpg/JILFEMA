"""Data page: read a plate-reader export or an ICP-MS / GC-MS report directly (no reformatting in Excel)."""

import pandas as pd
import streamlit as st

from jilfema import activity
from jilfema import instruments as I


def _use_table(t, name):
    S = st.session_state
    S["df"] = t.reset_index(drop=True)
    S["data_name"] = name
    S["data_version"] = S.get("data_version", 0) + 1
    activity.log("Instrument file read", f"{name} ({t.shape[0]}×{t.shape[1]})")


def _send_plates(plates, chosen, name):
    S = st.session_state
    reads = S.setdefault("plate_reads", {})
    full = [p for p, r in reads.items() if "end" in r]
    nxt = max(full, default=0) + 1
    for label, grid in plates:
        if label in chosen and nxt <= 10:
            reads[nxt] = {"end": grid.astype(float)}  # an end-of-test reading of the next plate
            nxt += 1
    S["plate_n"] = S["pl_nplates"] = max(S.get("plate_n", 1), nxt - 1)
    S["_inst_msg"] = (f"{len(chosen)} plate(s) sent to Ecotoxicology → 96-well plate test (tab 2, Readings), "
                      f"as plates {nxt - len(chosen)}–{nxt - 1}. Make or load the plate layout there first.")
    activity.log("Plates sent to the 96-well test", f"{name}: {', '.join(chosen)}")


def tool():
    S = st.session_state
    with st.expander("🔌 Instrument file (plate reader, ICP-MS, GC-MS / LC-MS report)", expanded=False):
        st.caption("Reads exports as the instrument software writes them: Tecan, BMG, BioTek Gen5 and SoftMax "
                   "plate layouts (A–H × 1–12 blocks, well lists, kinetic well columns), and ICP-MS or "
                   "quantitation reports with two or three header rows.")
        up = st.file_uploader("Instrument export", type=["csv", "txt", "tsv", "xlsx", "xls", "xlsm"],
                              key="inst_up")
        msg = S.pop("_inst_msg", None)
        if msg:
            st.success(msg)
        if up is None:
            return
        data, name = up.getvalue(), up.name
        kind = st.radio("What is in the file?", ["Plate reader", "Report table (ICP-MS, GC-MS, LC-MS …)"],
                        horizontal=True, key="inst_kind")
        try:
            if kind == "Plate reader":
                _plates(data, name)
            else:
                _report(data, name)
        except Exception as e:  # noqa: BLE001 - instrument files vary; show the reason
            st.error(f"Could not read {name}: {e}")


def _plates(data, name):
    plates = I.all_plates(data, name)
    if not plates:
        table = None
        for raw in I.read_sheets(data, name).values():
            table = I.headed_table(raw)
            if table is not None and I.kinetic_wells(table):
                break
            table = None
        if table is not None:
            t, wells = I.kinetic_wells(table)
            long = pd.DataFrame([{"Time": tt, "Well": w, "Value": v} for w, s in wells.items()
                                 for tt, v in zip(t, s)])
            st.success(f"Kinetic export: {len(wells)} wells × {len(t)} time points.")
            st.dataframe(long.head(20), hide_index=True)
            st.button("Use as data set (Time, Well, Value)", key="inst_use_kin",
                      on_click=_use_table, args=(long, name))
            return
        st.warning("No 8 × 12 plate, well list or kinetic well columns were found. If this is a report table, "
                   "choose 'Report table' above.")
        return
    labels = [lb or f"Plate {k + 1}" for k, (lb, _) in enumerate(plates)]
    plates = [(lb, g) for lb, (_, g) in zip(labels, plates)]
    st.success(f"Found {len(plates)} plate(s): {', '.join(labels)}")
    show = st.selectbox("Show", labels, key="inst_show")
    st.dataframe(dict(plates)[show])
    long = pd.concat([g.stack().rename_axis(["Row", "Column"]).rename("Value").reset_index().assign(Read=lb)
                      for lb, g in plates], ignore_index=True)
    long["Well"] = long["Row"] + long["Column"].astype(str)
    long = long[["Read", "Well", "Row", "Column", "Value"]]
    c1, c2 = st.columns(2)
    c1.button("Use all plates as data set (one row per well)", key="inst_use_pl", on_click=_use_table,
              args=(long, name))
    chosen = c2.multiselect("Send to the 96-well plate test", labels, default=labels[-1:], key="inst_send")
    c2.button("➡️ Send plates", key="inst_send_btn", on_click=_send_plates, args=(plates, chosen, name),
              disabled=not chosen)


def _report(data, name):
    sheets = list(I.read_sheets(data, name))
    sheet = st.selectbox("Sheet", ["(largest table)"] + sheets, key="inst_sheet") if len(sheets) > 1 else None
    below = st.radio("Values such as '<0.1' or 'n.d.'", ["Keep as written (for ROS / Kaplan-Meier)", "Leave empty"],
                     horizontal=True, key="inst_below",
                     help="Kept as written, the 🧩 Missing and below-LOQ tool on this page can use them without "
                          "substituting numbers; left empty, the columns are plain numbers.")
    t, sh, notes = I.report_table(data, name, None if sheet in (None, "(largest table)") else sheet,
                                  "empty" if below.startswith("Leave") else "keep")
    st.success(f"Table from '{sh}': {t.shape[0]} rows × {t.shape[1]} columns.")
    for n in notes:
        st.caption("• " + n)
    st.dataframe(t.head(30), hide_index=True)
    st.button("Use as data set", key="inst_use_rep", on_click=_use_table, args=(t, name))
