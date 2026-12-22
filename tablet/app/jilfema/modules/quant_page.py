# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""🧬 MS identification → 📊 Quantitation batch: many compounds in many LC-MS files (standards, QCs, blanks,
samples), with views to switch between — compound view (calibration curve, peak and every injection), sample
view, results matrix, calibration summary and peak review. Calculations in jilfema.ms.quant."""

from jilfema.streamlit_compat import responsive

import io
import os

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st
from plotly.subplots import make_subplots

from jilfema.common import XLSX, download_df, show_fig
from jilfema.ms import quant as Q, batch_evidence as evidence
from jilfema.platform import IS_BROWSER

S = st.session_state
VIEWS = ["📋 Data review (compound · samples · peaks · curve)", "🪟 Workspace (several windows)", "🧪 Compound view", "🧾 Sample view", "▦ Results matrix",
         "📈 Calibration summary", "⚖️ Internal standards", "🔍 Peak review", "🎯 Mass accuracy",
         "📐 Peak quality", "✅ QA/QC, limits & groups", "📊 Comparative view", "🔎 Screening (identify / confirm)", "📏 Result uncertainty"]
PANELS = ["Sample list", "Analyte peak", "Internal standard peak", "Calibration curve", "Result details",
          "Compounds in this injection", "Qualifier ion", "Internal standard stability", "Spectrum at peak"]
TYPE_COLOURS = {"Standard": "#1f6f8b", "QC": "#e9a03b", "Blank": "#888888", "Sample": "#d1495b"}


# ------------------------------------------------------------------------------------------------ sources
def _load_example(mrm=False):
    runs, samples, method, truth = Q.simulate_mrm_batch(n_samples=15) if mrm else Q.simulate_batch(n_samples=20)
    method["Concentration units"] = "µg/L"  # Units of the built-in exercises only.
    S["qb_sources"] = runs
    S["qb_samples"] = samples
    S["qb_method"] = method.reindex(columns=Q.METHOD_COLUMNS)
    S["qb_truth"] = truth
    _reset_results()


def _reset_results():
    for k in ("qb_xics", "qb_last", "qb_revision", "qb_result_revision", "qb_rt_reviews", "qb_errors", "qb_pk", "qb_pk_key", "qb_override", "qb_excl", "qb_percmp", "qb_is_ov"):
        S.pop(k, None)


def _sources_box():
    st.markdown("**1. Files**")
    opts = ["Files loaded in JILFEMA", "Simulated example batch (32 injections × 51 compounds)",
            "Simulated triple-quad MRM batch (27 injections × 20 compounds)"]
    if not IS_BROWSER:
        opts.insert(1, "A folder on this computer (hundreds of files)")
        from jilfema.modules.sequence_import import QUANT_SOURCE
        opts.insert(2,QUANT_SOURCE)
    src = st.radio("Source", opts, horizontal=True, key="qb_src")
    if src.startswith("Files loaded"):
        runs = S.get("ms_runs", {})
        if not runs:
            st.info("Load files under *📂 Import & convert files*, choose a folder, or use the example.")
            return None
        S["qb_sources"] = runs
    elif src.startswith("A sample list"):
        from jilfema.modules.sequence_import import tool
        if tool(for_quant=True) is None:
            return None
    elif src.startswith("A folder"):
        c1, c2 = st.columns([3, 1])
        folder = c1.text_input("Folder with the injections (mzML / mzXML, Waters .raw folders, Thermo .raw, "
                               "Agilent .d …)", key="qb_folder",
                               placeholder=r"C:\Data\Batch_2025_03  or  /Users/me/data/batch")
        if not folder:
            st.caption("Give the folder that holds the injections — e.g. a Waters MassLynx project's *Data* folder "
                       "with its .raw folders (Xevo G2/G3 QTof full scan and MSᴱ are read directly), or a folder of "
                       "mzML files. Thermo .raw and Agilent .d are converted once in the background (ProteoWizard "
                       "or ThermoRawFileParser) and cached. Files are read several at a time and only the traces are "
                       "kept, so batches of hundreds of injections fit in memory.")
            return None
        if not os.path.isdir(folder):
            st.error("Folder not found.")
            return None
        files = Q.list_files(folder)
        c2.metric("Injections", len(files))
        if not files:
            st.warning("No mzML, mzXML or vendor raw data (.raw, .d, .wiff) in this folder.")
            return None
        S["qb_sources"] = files
    else:
        mrm = src.startswith("Simulated triple")
        if S.get("qb_truth") is None or S.get("qb_example_mrm") != mrm:
            if st.button("Create the example batch", key="qb_example", type="primary"):
                _load_example(mrm)
                S["qb_example_mrm"] = mrm
                st.rerun()
            return None
        st.caption("7 calibration standards (0.5–50 µg/L), 2 blanks, 3 QCs and samples; pesticides and "
                   "pharmaceuticals with internal standards. The MRM example has a quantifier and a qualifier "
                   "transition per compound (Q1, Q3, qualifier Q3 in the compound list).")
    srcs = S.get("qb_sources")
    if srcs is None:
        return None
    names=[str(n).casefold() for n in _names(srcs)]
    if len(names)!=len(set(names)):
        st.error('Duplicate injection filenames are ambiguous. Use unique filenames or process the folders separately.')
        return None
    return srcs


def _names(srcs):
    return list(srcs) if isinstance(srcs, dict) else [os.path.basename(p) for p in srcs]


def _is_names():
    m = S.get("qb_method")
    if m is None or "Is internal standard" not in m:
        return []
    try:flags=Q.checkbox_values(m["Is internal standard"],"Is internal standard")
    except ValueError:return []  # The method editor reports the invalid value before processing.
    return [str(c) for c, f in zip(m["Compound"], flags) if f and pd.notna(c)]


def _sample_box(names):
    st.markdown("**2. Sample list** — what each file is: calibration **Standard** (with its level), **QC**, "
                "**Blank**, **Sample** (or **Skip**), the dilution factor and, if needed, a different internal "
                "standard for that injection")
    cur = S.get("qb_samples")
    if cur is None or set(cur["File"]) != set(names):
        rows = []
        for n in names:
            t, lv = Q.guess_type(n)
            old = cur.set_index("File").loc[n].to_dict() if cur is not None and n in set(cur["File"]) else {}
            rows.append({"File": n, "Sample name": old.get("Sample name", os.path.splitext(n)[0]),
                         "Type": old.get("Type", t), "Level": old.get("Level", lv),
                         "Dilution factor": old.get("Dilution factor", 1.0),
                         "Internal standard": old.get("Internal standard", ""),
                         "Subtract blank": old.get("Subtract blank", True)})
        cur = pd.DataFrame(rows)
    if "Subtract blank" not in cur:
        cur["Subtract blank"] = True
    with st.expander("Set many rows at once / load or save the sample list"):
        if "Internal standard" not in cur:
            cur["Internal standard"] = ""
        c = st.columns([2, 1, 1, 1, 1])
        pat = c[0].text_input("File name contains", key="qb_bulk_pat", placeholder="e.g. Std, QC, blank, river")
        typ = c[1].selectbox("Type", ["(keep)"] + Q.TYPES, key="qb_bulk_type")
        dil = c[2].number_input("Dilution factor", 0.0, 1e6, 0.0, key="qb_bulk_dil", help="0 = keep")
        isn = c[3].selectbox("Internal standard", ["(keep)", "(compound list)", Q.NO_IS] + _is_names(),
                             key="qb_bulk_is")
        if c[4].button("Apply", key="qb_bulk_go") and pat:
            m = cur["File"].str.contains(pat, case=False, regex=False)
            if typ != "(keep)":
                cur.loc[m, "Type"] = typ
            if dil > 0:
                cur.loc[m, "Dilution factor"] = dil
            if isn != "(keep)":
                cur.loc[m, "Internal standard"] = "" if isn == "(compound list)" else isn
            S["qb_samples"] = cur
            st.rerun()
        inst = st.file_uploader("📥 Instrument sample list — MassLynx (exported as text/CSV), Xcalibur / TraceFinder "
                                "sequence (CSV) or MassHunter worklist: fills Type, Level, sample name and dilution "
                                "for every file", type=["csv", "txt", "tsv", "xlsx"], key="qb_inst_up")
        if inst is not None:
            from jilfema.ms import seqimport as SI
            try:
                parsed = SI.parse_sample_list(inst.getvalue(), inst.name)
                new, n, miss = SI.apply_sample_list(cur, parsed)
                st.markdown("**Instrument sequence preview — review before applying**")
                st.caption(f"Matched {n} of {len(cur)} batch files. Raw-data paths are matched by file stem, "
                           "independently of the exporting computer's path style.")
                st.dataframe(new, hide_index=True, height=220)
                if miss:
                    st.warning("Sequence entries absent from this batch: " + ", ".join(miss[:12]))
                if n < len(cur):
                    st.warning(f"{len(cur)-n} batch file(s) have no sequence entry; their existing settings will remain.")
                if st.button("Use this instrument sample list", key="qb_inst_use", disabled=n == 0):
                    S["qb_samples"], S["qb_samples_ver"] = new, S.get("qb_samples_ver", 0) + 1
                    S["qb_inst_msg"] = f"Matched {n} of {len(cur)} files." + (
                        f" Not in this batch: {', '.join(miss[:8])}{' …' if len(miss) > 8 else ''}." if miss else "")
                    st.rerun()
            except (ValueError, KeyError) as e:
                st.error(str(e))
        if S.get("qb_inst_msg"):
            st.caption(S["qb_inst_msg"])
        up = st.file_uploader("Load a sample list (CSV/Excel with File, Type, Level, Dilution factor and, "
                              "optionally, Internal standard)",
                              type=["csv", "xlsx"], key="qb_samples_up")
        if up is not None and st.button("Use this sample list", key="qb_samples_use"):
            t = pd.read_excel(up) if up.name.lower().endswith("xlsx") else pd.read_csv(up)
            t = t.set_index("File")
            for col in ("Sample name", "Type", "Level", "Dilution factor", "Internal standard"):
                if col in t:
                    cur[col] = [t.at[f, col] if f in t.index else v for f, v in zip(cur["File"], cur[col])]
            S["qb_samples"] = cur
            st.rerun()
        st.download_button("⬇️ Sample list (CSV)", cur.to_csv(index=False).encode(), "sample_list.csv", "text/csv",
                           key="qb_samples_dl")
    cur=cur.copy()
    cur["Level"]=cur["Level"].fillna("").astype(str)
    cur["Internal standard"]=cur["Internal standard"].fillna("").astype(str)
    try:cur["Subtract blank"]=Q.checkbox_values(cur["Subtract blank"],"Subtract blank",default=True)
    except ValueError as exc:
        st.error(str(exc));st.stop()
    cur = st.data_editor(cur, hide_index=True, key=f"qb_samples_ed_{len(names)}_{S.get('qb_samples_ver', 0)}",
                         disabled=["File"], height=260,
                         column_config={"Type": st.column_config.SelectboxColumn(options=Q.TYPES, required=True),
                                        "Level": st.column_config.TextColumn(
                                            help="Standards and QCs: the concentration (same for all compounds) or "
                                                 "a level name used in the level table below."),
                                        "Dilution factor": st.column_config.NumberColumn(min_value=0.0),
                                        "Subtract blank": st.column_config.CheckboxColumn(
                                            help="Subtract the blank from this injection (when blank subtraction "
                                                 "is switched on in section 4)"),
                                        "Internal standard": st.column_config.SelectboxColumn(
                                            options=["", Q.NO_IS] + _is_names(),
                                            help="Empty: the internal standard of each compound in the compound "
                                                 "list. Another name: used for every analyte of this injection. "
                                                 f"{Q.NO_IS}: no correction.")})
    cur["Level"] = cur["Level"].fillna("").astype(str)
    cur["Internal standard"] = cur["Internal standard"].fillna("").astype(str).replace("nan", "")
    S["qb_samples"] = cur
    counts = cur["Type"].value_counts()
    st.caption(" · ".join(f"{k}: {counts.get(k, 0)}" for k in Q.TYPES if counts.get(k, 0)))
    st.caption("Standard/QC Level values are concentrations unless a level table maps them. "
               "If 1, 2, … are level IDs, supply their actual concentrations in the level table.")
    return cur


def _method_box():
    st.caption("Need a compound outside your list? MS identification → Find compounds online can search PubChem "
               "and save identities with source references. Enter the verified formula/adduct and your method RT here.")
    st.markdown("**3. Compounds** — name, formula (or m/z), adduct, retention time and window, tolerance; optional "
                "qualifier ion, internal standard, and the scans to use (MS level, function, precursor)")
    m = S.get("qb_method")
    if m is None:
        m = pd.DataFrame(columns=Q.METHOD_COLUMNS)
    try:m=Q.method_editor_table(m)
    except ValueError as exc:
        st.error(str(exc));return None
    st.caption("Minimum input: Compound and m/z. Formula, RT and internal standard are optional. "
               "Missing RT searches the full trace; defaults are MS1, 5 ppm and no internal-standard correction. "
               "Add optional columns to adjust Da/ppm tolerance, polarity, acquisition function or other settings. "
               "Peak areas and responses need no calibration; concentrations require standards with levels.")
    optional=st.multiselect('Optional compound columns',[c for c in Q.METHOD_COLUMNS if c not in ('Compound','m/z')],
                            default=[],key='qb_method_visible_optional',help='Hiding a column keeps its stored settings. Compound and m/z always remain visible. A formula can supply m/z when the mass is blank.')
    with st.expander("Load or save the compound list · method templates"):
        up = st.file_uploader("Compound or mass list (CSV/TXT/Excel — any column names: you map them below)",
                              type=["csv", "xlsx", "txt", "tsv"], key="qb_method_up")
        if up is not None:
            _mapping_import(up)
        st.download_button("⬇️ Compound list (CSV)", m.to_csv(index=False).encode(), "compound_list.csv",
                           "text/csv", key="qb_method_dl0")
        _template_box(m)
        st.caption("Triple quad: give **Q1 (MRM/SIR)** and **Q3 (MRM)** (and a qualifier Q3) to use the stored MRM "
                   "chromatograms; Q1 alone uses a SIR/SIM channel (matched within ±0.5 Da). "
                   "MS level 2 with a precursor m/z quantifies a product ion of that precursor (DDA, PRM, "
                   "ToF-MRM); a function number restricts the compound to one acquisition function (e.g. MSᴱ "
                   "function 2 = high energy, or a second full-scan function). Empty = MS1 of any function.")
    m = st.data_editor(m, hide_index=True, num_rows="dynamic", key=f"qb_method_ed_{S.get('qb_method_ver', 0)}",
                       height=260,column_order=['Compound','m/z']+optional,
                       column_config={"Is internal standard": st.column_config.CheckboxColumn(),
                                      "Full-run RT fallback":st.column_config.CheckboxColumn(),
                                      "Polarity": st.column_config.SelectboxColumn(options=Q.POLARITIES),
                                      "Adduct": st.column_config.SelectboxColumn(
                                          options=["[M+H]+", "[M+Na]+", "[M+NH4]+", "[M+K]+", "[M]+", "[M-H]-",
                                                   "[M+Cl]-", "[M+HCOO]-", "[M]-"])})
    m["Is internal standard"]=Q.checkbox_values(m["Is internal standard"],"Is internal standard")
    S["qb_method"] = m
    st.caption("Concentration units is an optional compound column. Standards, QCs, limits and reported concentrations must use the same units per compound. This label does not convert values.")
    try:
        meth = Q.prepare_method(m)
    except (ValueError, KeyError) as e:
        st.error(str(e))
        return None
    st.caption(f"{len(meth)} compounds ({int(meth['Is internal standard'].sum())} internal standards).")
    st.caption("Formulas accept ordinary or subscript digits (C15H12N2O or C₁₅H₁₂N₂O). Leave m/z blank to "
               "calculate the exact ion mass from formula and adduct. Numeric fields accept a decimal dot or comma; "
               "avoid thousands separators.")
    mass_checks = []
    for _, row in meth.iterrows():
        if row["MS level"] != 1 or pd.notna(row["Q1 (MRM/SIR)"]):
            continue
        if not isinstance(row.get("Formula"), str) or not row["Formula"].strip():
            continue
        try:
            expected = Q.target_mz(dict(row, **{"m/z": np.nan}))
        except ValueError:
            continue  # Formula-derived m/z validation already reports errors when it is required.
        delta = (row["m/z"] - expected) / expected * 1e6
        if abs(delta) > 5:
            mass_checks.append(f"{row['Compound']}: {row['m/z']:.6f} entered; {expected:.6f} from formula/adduct ({delta:+.2f} ppm)")
    if mass_checks:
        st.warning("Formula/adduct cross-check differs by more than 5 ppm: " + "; ".join(mass_checks[:5]) +
                   ". Check the ion assignment or leave m/z blank to calculate it. Your entered mass is retained.")
    missing_rt = meth.loc[meth["RT (min)"].isna(), "Compound"].tolist()
    if missing_rt:
        st.warning("Expected RT is blank for " + ", ".join(missing_rt[:5]) +
                   ". Automatic peak selection searches the entire extracted trace; enter the method RT to restrict it.")
    st.caption("Polarity is selected per compound. From adduct keeps positive and negative channels separate, using "
               "unknown-polarity scans only when the expected channel is absent. Without an adduct it selects a "
               "dominant documented channel. Positive/Negative require matching metadata; Any includes all channels.")
    st.caption("Mass windows are ± half-widths. Fill Tolerance (Da) to override ppm; leave it blank to use ppm. "
               "If your vendor setting is a total width, divide it by two first. Reprocess after changing it.")
    with st.expander("Active mass windows · Da ↔ ppm"):
        widths = [Q.mass_half_width(mz, ppm, da) for mz, ppm, da in
                  zip(meth["m/z"], meth["Tolerance (ppm)"], meth["Tolerance (Da)"])]
        preview = pd.DataFrame({"Compound": meth["Compound"], "m/z": meth["m/z"],
                                "± Da": widths, "± ppm": meth["Tolerance (ppm)"],
                                "Lower m/z": meth["m/z"] - widths, "Upper m/z": meth["m/z"] + widths})
        st.dataframe(preview, hide_index=True, width="stretch")
        st.caption("The same Da half-width applies to each confirming ion; its ppm equivalent depends on its m/z. "
                   "An extraction window is not a claim of instrument mass accuracy. Stored MRM/SIR "
                   "chromatograms retain their acquisition windows; this setting cannot re-extract them.")
    with st.expander("Level table (map level IDs to concentrations, or set concentrations per compound)"):
        lv = S.get("qb_levels")
        up = st.file_uploader("Level table (rows = compounds, columns = level names)", type=["csv", "xlsx"],
                              key="qb_levels_up")
        if up is not None and st.button("Use this level table", key="qb_levels_use"):
            t = pd.read_excel(up, index_col=0) if up.name.lower().endswith("xlsx") else pd.read_csv(up, index_col=0)
            S["qb_levels"] = t
            st.rerun()
        if lv is not None:
            st.dataframe(lv)
            if st.button("Remove the level table", key="qb_levels_rm"):
                S.pop("qb_levels", None)
                st.rerun()
    return meth


# fields of the compound list that a mass list can be mapped to, with words that usually name them
MAP_FIELDS = {"Compound": ["compound", "compound name", "analyte", "name", "peak label", "target"],
              "Formula": ["formula"], "Adduct": ["adduct", "ion type", "precursor type"],
              "m/z": ["m/z", "mz", "mass", "precursor m/z", "exact mass"], "RT (min)": ["rt", "retention", "time"],
              "RT window (min)": ["window"], "Tolerance (ppm)": ["ppm"],
              "Tolerance (Da)": ["tolerance (da)", "tolerance da", "da tolerance"],
              "Qualifier m/z": ["qualifier", "confirming", "qual"], "More qualifier m/z": ["more qual"],
              "Internal standard": ["internal standard", "istd", "is name"],
              "Polarity": ["polarity", "ion mode", "ionization mode"],
              "MS level": ["ms level", "mslevel"], "Function": ["function", "function number"],
              "Is internal standard": ["is internal", "type"], "Q1 (MRM/SIR)": ["q1", "precursor (q1)", "parent"],
              "Q3 (MRM)": ["q3", "product", "daughter"], "Qualifier Q3 (MRM)": ["qualifier q3", "q3 qual"],
              "Group": ["group", "class", "category"], "Limit": ["limit", "eqs", "mrl", "threshold"]}
SETTING_KEYS = ["qb_resp", "qb_model", "qb_weight", "qb_origin", "qb_sn", "qb_smooth", "qb_base", "qb_pmodel",
                "qb_pick", "qb_rttol", "qb_irtol", "qb_ismin", "qb_rt_fallback"]


def _guess_col(cols, words, used):
    """The column best named like one of the words: an exact name first, then a name starting with the word,
    then one containing it (so 'Analyte Name' wins over 'Compound Type' for the compound)."""
    low = {c: str(c).lower().strip() for c in cols if c not in used}
    for test in (lambda n, w: n == w, lambda n, w: n.startswith(w) and not n.endswith(("type", "class", "id")),
                 lambda n, w: w in n and not n.endswith(("type", "class", "id"))):
        for w in words:
            for c, n in low.items():
                if test(n, w):
                    return c
    return None


def _mapping_import(up):
    """Mass-list import with column mapping: any table, its columns assigned to the compound-list fields."""
    import io as _io
    data = up.getvalue()
    c = st.columns(3)
    skip = int(c[0].number_input("Data starts on row", 1, 50, 1, key="qb_map_row")) - 1
    try:
        t = pd.read_excel(_io.BytesIO(data), skiprows=skip) if up.name.lower().endswith("xlsx") else \
            pd.read_csv(_io.BytesIO(data), sep=None, engine="python", skiprows=skip)
    except Exception as e:  # noqa: BLE001
        st.error(f"Could not read the file: {e}")
        return
    st.caption("Preview")
    st.dataframe(t.head(5), hide_index=True)
    st.markdown("**Map the columns** (guessed from their names — change where needed)")
    cols = list(t.columns)
    used, mapping = set(), {}
    grid = st.columns(4)
    for k, (field, words) in enumerate(MAP_FIELDS.items()):
        g = _guess_col(cols, words, used)
        opts = ["(not in the file)"] + cols
        ch = grid[k % 4].selectbox(field, opts, index=opts.index(g) if g in opts else 0, key=f"qb_map_{field}")
        if ch != "(not in the file)":
            mapping[field] = ch
            used.add(ch)
    if "Compound" not in mapping:
        st.warning("Map at least the compound name.")
        return
    rt_unit = st.radio("Imported retention-time units", ["Minutes", "Seconds"], horizontal=True, key="qb_map_rt_unit")
    if st.button("✅ Use this list", type="primary", key="qb_map_use"):
        out = pd.DataFrame({f: t[col] for f, col in mapping.items()}).reindex(columns=Q.METHOD_COLUMNS)
        out = out.dropna(subset=["Compound"])
        if rt_unit == "Seconds":
            for col in ("RT (min)", "RT window (min)"):
                out[col] = pd.to_numeric(out[col], errors="coerce") / 60
        try:
            out["Is internal standard"]=Q.checkbox_values(out["Is internal standard"],"Is internal standard")
            Q.prepare_method(out)
        except (ValueError, KeyError) as exc:
            st.error(f"Compound list not imported: {exc}")
            return
        S["qb_method"] = out
        S["qb_method_ver"] = S.get("qb_method_ver", 0) + 1
        st.rerun()


def _template_box(m):
    """Method templates: the compound list and the processing settings saved together and reused."""
    import json
    st.markdown("**Method template** (compound list + processing and calibration settings)")
    c = st.columns(2)
    tpl = {"jilfema_quant_template": 1, "compounds": json.loads(m.to_json(orient="records")),
           "settings": {k: S[k] for k in SETTING_KEYS if k in S}}
    c[0].download_button("💾 Save as template (.json)", json.dumps(tpl, indent=1, default=str).encode(),
                         "quant_method_template.json", "application/json", key="qb_tpl_dl")
    up = c[1].file_uploader("📂 Open a template", type=["json"], key="qb_tpl_up")
    if up is not None and c[1].button("Use this template", key="qb_tpl_use"):
        try:
            d = json.loads(up.getvalue().decode())
            if not d.get("jilfema_quant_template"):
                raise ValueError("not a JILFEMA quantitation template")
            S["qb_method"] = pd.DataFrame(d["compounds"]).reindex(columns=Q.METHOD_COLUMNS)
            S["qb_method_ver"] = S.get("qb_method_ver", 0) + 1
            for k, v in d.get("settings", {}).items():
                if k in SETTING_KEYS:
                    S[k] = v
            st.rerun()
        except Exception as e:  # noqa: BLE001
            st.error(f"Could not open the template: {e}")


def _needs_reprocess(used, meth):
    from jilfema.ms.quant_review import method_changes
    return not method_changes(used, meth).empty


def _blank_settings(meth, use):
    """Blank subtraction: on/off for the whole batch, which compounds, QCs too, and per injection (sample list)."""
    analytes = [c for c in meth["Compound"] if c not in set(meth.loc[meth["Is internal standard"], "Compound"])]
    S.setdefault("qb_blank_cmps", analytes)
    with st.expander("➖ Blank subtraction"):
        c = st.columns([2, 1])
        c[0].toggle("Subtract the blanks from the samples", False, key="qb_blank_on",
                    help="The mean calculated amount of usable blank injections (acquired non-detections = 0) is subtracted from each "
                         "sample before the dilution factor; results at or below the blank are flagged '≤ blank'.")
        c[1].checkbox("QCs too", False, key="qb_blank_qc")
        cur = [x for x in S["qb_blank_cmps"] if x in analytes]
        pick = st.multiselect("Compounds to subtract", analytes, default=cur,
                              key=f"qb_blank_cmps_w{S.get('qb_blank_ver', 0)}",
                              help="Leave out compounds whose blank should not be subtracted.")
        if pick != cur:
            S["qb_blank_cmps"] = pick
        st.caption("Single injections: untick *Subtract blank* in the sample list (section 2).")
    if not S.get("qb_blank_on"):
        return None
    st.caption(f"➖ Blank subtraction is on for {len(S.get('qb_blank_cmps') or [])} of {len(analytes)} compounds"
               + (" (samples and QCs)." if S.get("qb_blank_qc") else " (samples)."))
    if S.get("qb_blank_cmps") and not use["Type"].eq("Blank").any():
        st.warning("Blank subtraction is requested but no blank injections are selected. Corrected concentrations will be unavailable; add usable blanks or turn subtraction off.")
    skip = set(use.loc[~Q.checkbox_values(use["Subtract blank"], "Subtract blank", default=True), "File"]) if "Subtract blank" in use else set()
    return {"on": True, "compounds": set(S.get("qb_blank_cmps") or []), "skip_files": skip,
            "expected_blank_files": set(use.loc[use["Type"].eq("Blank"), "File"]),
            "types": ("Sample", "QC") if S.get("qb_blank_qc") else ("Sample",)}


def _steps():
    """Where the user is in the workflow: files → samples → compounds → process → review → report."""
    step = "3 · Review" if S.get("qb_xics") else "1 · Files"
    st.caption(f"Target analysis   /   {step}     ·     Files   /   Method   /   Review   /   Export")


# ------------------------------------------------------------------------------------------------ processing
def _process(srcs, meth, workers):
    bar = st.progress(0.0, text="Reading files…")
    n = len(srcs)

    def prog(f, name):
        bar.progress(f, text=f"Read {int(round(f * n))} of {n} files ({name})")
    from jilfema.ms.source_identity import content_signatures
    verify = bool(S.get('qb_verify_content', False)) and (not isinstance(srcs, dict) or all(isinstance(v, (str, os.PathLike)) for v in srcs.values()))
    if verify:
        bar.progress(0.0, text='Verifying raw contents before extraction…')
    before = content_signatures(srcs) if verify else {}
    x, err = Q.extract_many(srcs, meth, workers=workers, progress=prog)
    if verify:
        bar.progress(1.0, text='Verifying raw contents after extraction…')
    after = content_signatures(srcs) if verify else {}
    if verify and before != after:
        S.pop('qb_xics', None)
        raise ValueError("Raw contents changed during extraction. Process the stable source again.")
    S['qb_source_content'] = after
    S.pop('qb_content_check', None)
    S.pop('qb_content_check_time', None)
    bar.empty()
    from jilfema.ms.quant_review import source_signatures
    S["qb_source_signatures"]=source_signatures(srcs)
    from uuid import uuid4
    S["qb_revision"] = uuid4().hex
    S.pop("qb_rt_reviews", None)
    S.pop("qb_result_revision", None)
    S["qb_xics"] = x
    S["qb_errors"] = err
    S.pop("qb_restored", None)
    S["qb_meth_used"] = meth.copy(deep=True)
    S.pop("qb_pk_key", None)
    from jilfema import activity
    activity.log("Quantitation batch processed", f"{len(x)} files, {len(meth)} compounds" +
                 (f"; {len(err)} file(s) could not be read" if err else ""))


def _peak_table(meth, samples, smooth, min_sn, baseline=Q.BASELINES[0], model=Q.PEAK_MODELS[0],
                pick=Q.PEAK_PICKS[0]):
    ov = S.setdefault("qb_override", {})
    key = (id(S.get("qb_xics")), smooth, min_sn, tuple(sorted(ov.items())), meth.to_json(orient="split", date_format="iso"),
           tuple(samples["File"]), baseline, model, pick)
    if S.get("qb_pk_key") != key:
        active=set(samples["File"])
        traces={name:x for name,x in S["qb_xics"].items() if name in active}
        S["qb_pk"] = Q.peaks(traces, meth, samples, ov, smooth, min_sn, baseline, model, pick)
        S["qb_pk_key"] = key
    return S["qb_pk"]


# ------------------------------------------------------------------------------------------------ page
def render():
    # No downstream view may reuse the previous result if this render exits early.
    S.pop("qb_last", None)
    S.pop("qb_result_revision", None)
    processed = bool(S.get("qb_xics"))
    _steps()
    focus = processed and st.toggle("🎯 Focused display — hide the setup, show only the review", True,
                                    key="qb_focus", help="Like the focused display of vendor software: the batch "
                                                         "setup folds away once the batch is processed.")
    setup = st.expander("⚙️ Batch setup — 1 files · 2 samples · 3 compounds · 4 settings", expanded=False) \
        if focus else st.container()
    with setup:
        restored = bool(S.get("qb_restored") and S.get("qb_xics") and S.get("qb_samples") is not None)
        if restored:
            c1, c2 = st.columns([4, 1])
            c1.info(f"📂 Batch reopened from the project: {len(S['qb_xics'])} injections with their peaks — review, "
                    "re-integrate, change calibrations or internal standards without the raw files. To extract again "
                    "(new compounds or windows), choose the files and process the batch.")
            if c2.button("Choose files again", key="qb_unrestore"):
                S.pop("qb_restored", None)
                st.rerun()
            srcs = None
        else:
            srcs = _sources_box()
            if srcs is None:
                return
        names = list(S["qb_samples"]["File"]) if restored else _names(srcs)
        samples = _sample_box(names)
        meth = _method_box()
        if meth is None:
            return  # The method editor has already shown its specific validation error.
        if meth.empty:
            st.info("Add at least one compound.")
            return
        st.markdown("**4. Settings and processing**")
        fallback=st.checkbox('Search full run if no peak is found near the expected RT',False,key='qb_rt_fallback',
                            help='Quantification: keep a full-run XIC, try the expected RT first, then search the full trace if there is no detected peak or it is below minimum S/N. Reprocess after changing this option. Out-of-window candidates are flagged for identity review. MS level, function, polarity and mass windows still apply.')
        meth['Full-run RT fallback']=meth['Full-run RT fallback'] | fallback
        if fallback:st.caption('Full-run fallback is enabled. Reprocess the batch to retain the full trace; outside-RT results are candidates requiring review. Leave RT blank for an unconditional full-run m/z search.')
        c = st.columns(5)
        response = c[0].selectbox("Response", ["Area", "Height"], key="qb_resp")
        model = c[1].selectbox("Calibration model", Q.MODELS, key="qb_model")
        weight = c[2].selectbox("Weighting", Q.WEIGHTS, index=1, key="qb_weight",
                                help="1/x is usual for wide ranges: low standards count as much as high ones.")
        origin = c[3].selectbox("Origin", Q.ORIGINS, key="qb_origin")
        min_sn = c[4].number_input("Minimum S/N", 0.0, 100.0, 3.0, key="qb_sn")
        c = st.columns(5)
        smooth = c[0].number_input("Smoothing (points)", 1, 15, 5, key="qb_smooth")
        with st.expander("Peak integration (baseline, peak shape, which peak)"):
            ci = st.columns(3)
            baseline = ci[0].selectbox("Baseline", Q.BASELINES, key="qb_base",
                                       help="Linear: a straight line between the peak boundaries (valley to valley). "
                                            "Horizontal: at the lower boundary. None: drop lines to zero.")
            pmodel = ci[1].selectbox("Area from", Q.PEAK_MODELS, key="qb_pmodel",
                                     help="Fitted shapes help with noisy or partly co-eluting peaks; a fit with R² < 0.8 "
                                          "falls back to the summed points. EMG = Gaussian with an exponential tail.")
            pick = ci[2].selectbox("Which peak", Q.PEAK_PICKS, key="qb_pick",
                                   help="With several peaks in the RT window (isomers, interferences): the largest, or "
                                        "the one closest to the expected retention time. Results with several peaks are "
                                        "flagged.")
        rt_tol = c[1].number_input("RT shift flag (min)", 0.01, 2.0, 0.1, key="qb_rttol")
        ir_tol = c[2].number_input("Ion ratio tolerance (%)", 5.0, 100.0, 30.0, key="qb_irtol",
                                   help="SANTE/11312/2021: ±30 % relative to the standards.")
        is_min = st.number_input("Minimum internal-standard response (% of retained standards)", 0.0, 100.0, 50.0,
                                 key="qb_ismin", help="Method-specific QC threshold. Low IS signals flag affected analytes. A blank with a missing or below-threshold IS cannot be used for correction; raw before-blank values remain available.")
        local_sources = srcs is not None and (not isinstance(srcs, dict) or all(isinstance(v, (str, os.PathLike)) for v in srcs.values()))
        st.checkbox("Verify raw file contents when processing", False, key="qb_verify_content", disabled=restored or not local_sources,
                    help="Reads every raw byte before and after extraction. Slower for large batches; stores a content reference for later verification. Metadata checks remain automatic.")
        workers = 1
        if not isinstance(srcs, dict) and Q.can_use_processes():
            workers = c[3].number_input("Files read in parallel", 1, 32, Q.default_workers(), key="qb_workers",
                                        help="Separate processes, one file each. More is faster but uses more memory.")
        go_btn = c[4].button("▶️ Process the batch", type="primary", key="qb_go", disabled=restored)
        use = samples[samples["Type"] != "Skip"]
        if use.empty:
            S.pop('qb_last',None)
            st.info('No active injections. Change at least one sample type from Skip before processing or reviewing results.')
            return
        if go_btn:
            sel = {k: v for k, v in srcs.items() if k in set(use["File"])} if isinstance(srcs, dict) else \
                [p for p in srcs if os.path.basename(p) in set(use["File"])]
            try:
                _process(sel, meth, int(workers))
            except (OSError, ValueError) as exc:
                S.pop('qb_xics', None)
                S.pop('qb_last', None)
                st.error(f"Processing stopped: {exc}")
                return
            st.rerun()
    if not S.get("qb_xics"):
        if S.get("qb_errors"):
            from jilfema.ms.quant_review import batch_overview
            st.error("No files could be processed. Review the file errors before retrying.")
            responsive(st.dataframe, batch_overview(use, meth, pd.DataFrame(), {}, S["qb_errors"]),
                         hide_index=True, stretch=True)
        return
    if S.get("qb_errors"):
        st.warning("Not read: " + "; ".join(f"{k}: {v}" for k, v in S["qb_errors"].items()))
    if not restored:
        from jilfema.ms.quant_review import source_signatures,changed_sources
        chosen={k:v for k,v in srcs.items() if k in set(use['File'])} if isinstance(srcs,dict) else [p for p in srcs if os.path.basename(p) in set(use['File'])]
        current=source_signatures(chosen)
        previous=S.get('qb_source_signatures')
        changes=changed_sources(previous or {},current,S['qb_xics'])
        if changes:
            S.pop('qb_last',None)
            st.warning('The raw data source changed or its cached identity cannot be verified: '+', '.join(changes[:12])+'. Open Batch setup and process again. Previous peak areas are hidden.')
            return
    with st.expander("Source verification · metadata and content"):
        reference = S.get('qb_source_content', {})
        st.caption("Automatic check: file path, size and timestamp. " +
                   ("A content reference was recorded during processing." if reference else "No raw-content reference is stored for this batch."))
        if st.button("Verify raw contents now", key="qb_check_content", disabled=restored or not local_sources or not reference):
            from jilfema.ms.source_identity import content_signatures
            try:
                with st.spinner("Reading raw bytes for content verification…"):
                    current_content = content_signatures(chosen)
                matches = all(reference.get(name) == value for name, value in current_content.items())
                from datetime import datetime, timezone
                S['qb_content_check_time'] = datetime.now(timezone.utc).isoformat()
                S['qb_content_check'] = "Matches processing reference" if matches else "Mismatch: reprocess required"
            except (OSError, ValueError) as exc:
                S['qb_content_check'] = "Verification failed: " + str(exc)
        checked = S.get('qb_content_check', '')
        if checked:
            st.write("Last explicit check: " + checked)
            st.caption(S.get("qb_content_check_time", ""))
        if restored:
            st.caption("Restored traces are available. Choose the raw files and process again for a new content reference.")
        elif not reference:
            st.caption("To establish a processing reference, enable Verify raw file contents when processing and process again.")
    if S.get('qb_content_check', '').startswith(('Mismatch', 'Verification failed')):
        S.pop('qb_last', None)
        st.warning("Raw-content identity is not verified. Process the stable source again before using these results.")
        return
    planned_use, requested_method = use.copy(), meth.copy()
    used = S.get("qb_meth_used")
    stale = used is not None and _needs_reprocess(used, meth)
    if stale:
        st.warning("Extraction settings changed. Process the batch again before reviewing or exporting results.")
        from jilfema.ms.quant_review import method_changes
        responsive(st.dataframe, method_changes(used, meth), hide_index=True, stretch=True)
        return
    unprocessed = set(use["File"]) - set(S["qb_xics"]) - set(S.get("qb_errors", {}))
    if unprocessed:
        st.warning("The active injection list changed. Process the batch to include the new files.")
        return
    use = use[use["File"].isin(S["qb_xics"])]
    if use.empty:
        st.warning("None of the selected files has a processed trace.")
        return
    pk = _peak_table(meth, use, int(smooth), float(min_sn), baseline, pmodel, pick)
    is_ov = _is_override_box(use, meth)
    blank = _blank_settings(meth, planned_use)
    candidates = evidence.rt_candidates(pk, use, meth, S.get("qb_revision"))
    decisions = S.setdefault("qb_rt_reviews", {})
    if candidates:
        _review_rt_candidates(candidates, decisions)
    kw = dict(rt_accepted=evidence.accepted_keys(candidates, decisions), levels=S.get("qb_levels"), model=model, weight=weight, origin=origin, response=response,
              excluded=S.setdefault("qb_excl", set()), per_compound=S.setdefault("qb_percmp", {}), rt_tol=rt_tol,
              ion_ratio_tol=ir_tol, is_min=float(is_min), blank=blank)
    try:
        cal, res, fits = Q.quantify(pk, use, meth, is_overrides=is_ov, **kw)
    except ValueError as e:
        st.error(str(e))
        return
    st.markdown("**Batch review**")
    with st.expander("Batch overview · every planned injection and compound"):
        from jilfema.ms.quant_review import batch_overview
        overview = batch_overview(planned_use, requested_method, res, S["qb_xics"], S.get("qb_errors"), stale)
        st.caption("Missing files and traces remain missing measurements. If extraction settings changed, "
                   "this overview hides previous numeric results until the batch is processed again.")
        responsive(st.dataframe, overview.groupby("Review status").size().rename("Results"), stretch=True)
        exceptions = st.checkbox("Show exceptions only", True, key="qb_batch_exceptions")
        shown = overview[overview["Review status"].ne("Detected")] if exceptions else overview
        responsive(st.dataframe, shown, hide_index=True, stretch=True)
        st.download_button("Download batch completeness CSV", overview.to_csv(index=False),
                           "batch_completeness.csv", "text/csv", key="qb_completeness_csv")
    from jilfema.modules.review_queue import panel as review_queue
    from jilfema.review import annotate_reviews
    reviewed, snapshots = annotate_reviews(overview, meth, S.get('qb_source_signatures'), S.get('batch_review_records', []))
    review_queue(overview, meth, S, VIEWS[1], stale=stale, annotated=(reviewed, snapshots))
    decisions = {(r['File'], r['Compound']): r['Review decision'] for _, r in reviewed.iterrows()}
    res['Review decision'] = [decisions.get((r['File'], r['Compound']), 'Unreviewed') for _, r in res.iterrows()]
    S['qb_last'] = (cal, res)
    from jilfema.ms import qaqc as QA
    rules = {name: S.get(key, QA.DEFAULT_RULES[name]) for name, key in QA_CONTROLS.items()}
    checks = QA.check(res, cal, meth, planned_use, rules)
    S["qb_result_revision"] = evidence.result_revision(S, meth, planned_use, res, rules, SETTING_KEYS)
    missing = int(checks["Result"].eq("unavailable").sum())
    failed = int(checks["Result"].eq("fail").sum())
    if missing or failed:
        st.warning(f"Provisional results · {failed} failed checks · {missing} unavailable. Open QA/QC to inspect the reasons.")
    c1, c2 = st.columns([3, 2])
    with c1.expander("Change view · " + S.get("qb_view", VIEWS[0])):
        view = st.radio("View", VIEWS, horizontal=True, key="qb_view")
    with c2.popover("👁️ Show on the charts"):
        st.checkbox("Equation", True, key="qb_show_eq")
        st.checkbox("R²", True, key="qb_show_r2")
        st.checkbox("Samples on the calibration curve", True, key="qb_show_samples")
        st.checkbox("LOD and LOQ lines", False, key="qb_show_lod")
        st.checkbox("Excluded standards", True, key="qb_show_excl")
        st.checkbox("Log axes for the curve", False, key="qb_logcal")
    analytes = [c for c in meth["Compound"] if c not in set(meth.loc[meth["Is internal standard"], "Compound"])]
    if view == VIEWS[0]:
        data_review(meth, cal, res, fits, analytes)
    elif view == VIEWS[1]:
        workspace(meth, cal, res, fits, analytes)
    elif view == VIEWS[2]:
        compound_view(meth, cal, res, fits, analytes)
    elif view == VIEWS[3]:
        sample_view(meth, res, use)
    elif view == VIEWS[4]:
        matrix_view(res, cal)
    elif view == VIEWS[5]:
        calibration_summary(cal, res, fits, analytes)
    elif view == VIEWS[6]:
        is_view(pk, use, meth, res, analytes, kw, is_ov)
    elif view == VIEWS[8]:
        mass_view(meth, res)
    elif view == VIEWS[9]:
        quality_view(res, analytes)
    elif view == VIEWS[10]:
        qaqc_view(cal, res, meth, planned_use, checks)
    elif view == VIEWS[11]:
        comparative_view(meth, res, analytes)
    elif view == VIEWS[12]:
        screening_view(cal, res, meth)
    elif view == VIEWS[13]:
        from jilfema.modules.ms_uncertainty_page import render as uncertainty_render
        uncertainty_render(res, fits, analytes)
    else:
        peak_review(meth, res, analytes)
    _print_box(meth, res)
    _library_box(res)
    _compare_box(res)
    _report_box(res, meth)
    _downloads(cal, res, pk, checks, planned_use, meth, rules)


def _review_rt_candidates(candidates, decisions):
    from datetime import datetime, timezone
    count = len(candidates) - len(evidence.accepted_keys(candidates, decisions))
    with st.expander(f"Standards outside expected RT · {count} awaiting evidence", expanded=bool(count)):
        st.caption("These peaks are excluded by default. Inspect identity and integration first. A manual exclusion still takes precedence.")
        if S.get("rt_candidate_id") not in candidates:
            S.pop("rt_candidate_id", None)
        key = st.selectbox("Standard to inspect", list(candidates), key="rt_candidate_id",
                           format_func=lambda k: f"{candidates[k]['File']} · {candidates[k]['Compound']} · {candidates[k]['RT']:.3f} min")
        prior = decisions.get(key, {})
        reason = st.text_input("Evidence supporting this standard", value=prior.get("reason", ""), key="rt_reason_" + key)
        accepted = prior.get("accepted", False)
        if st.button("Revoke RT exception" if accepted else "Accept standard for calibration",
                     disabled=not accepted and not reason.strip(), key="rt_change_" + key):
            row = candidates[key]
            decisions[key] = {"accepted": not accepted, "reason": reason.strip() or prior.get("reason"),
                              "file": row["File"], "compound": row["Compound"],
                              "utc": datetime.now(timezone.utc).isoformat()}
            st.rerun()


def _report_box(res, method=None):
    """PDF sample reports (details, results table and chromatograms of every compound) for chosen injections."""
    with st.expander("🧾 Sample reports (PDF)"):
        sl = S.get("qb_samples")
        if sl is None:
            return
        files = list(sl.loc[sl["File"].isin(res["File"]), "File"])
        default = [f for f, t in zip(sl["File"], sl["Type"]) if t in ("Sample", "QC") and f in set(files)][:20]
        if 'qb_rep_files' in S:
            filtered=[f for f in S['qb_rep_files'] if f in files]
            if filtered!=S['qb_rep_files']:S['qb_rep_files']=filtered
        pick = st.multiselect("Injections", files, default, key="qb_rep_files")
        c = st.columns(2)
        lab = c[0].text_input("Laboratory / title", "", key="qb_rep_lab")
        meth_name = c[1].text_input("Method", "", key="qb_rep_meth")
        from jilfema.review import report_snapshot
        signature=report_snapshot(res[res["File"].isin(pick)],sl[sl["File"].isin(pick)],method,S.get('qb_xics',{}),pick,[lab,meth_name],S.get('qb_int_audit',[]))
        if st.button("Make the PDF", key="qb_rep_go", disabled=not pick):
            from jilfema.ms import sample_report
            with st.spinner(f"Drawing {len(pick)} sample report(s)…"):
                S["qb_rep_pdf"] = sample_report.pdf(res, S["qb_xics"], sl, pick, lab, meth_name)
                S["qb_rep_signature"]=signature
        if S.get("qb_rep_pdf") and S.get("qb_rep_signature")==signature:
            from jilfema.ms.sample_report import preview_first_page
            preview=preview_first_page(S['qb_rep_pdf'])
            if preview:st.image(preview,caption='Review sample report · first page',width=760)
            else:st.info('Inline PDF preview unavailable; open the generated PDF to inspect it.')
            st.download_button("⬇️ Sample reports (PDF)", S["qb_rep_pdf"], "sample_reports.pdf", "application/pdf",
                               key="qb_rep_dl")
        elif S.get('qb_rep_pdf'):
            st.info('Sample report is from older results, settings or traces. Build it again before downloading.')


def _compare_box(res):
    """Results compared with a quantitation report from TargetLynx, TraceFinder, MassHunter or Skyline."""
    with st.expander("⚖️ Compare with vendor software (TargetLynx, TraceFinder, MassHunter, Skyline …)"):
        from jilfema.ms import network as N
        st.caption("TargetLynx: export the *Complete Summary* as text; MassHunter Quant: export the results table; "
                   "TraceFinder / others: a CSV or Excel with a compound column, a sample (or file) column and the "
                   "concentration or area. Matching rows are compared per compound.")
        up = st.file_uploader("Vendor results", type=["csv", "xlsx", "txt"], key="qb_cmp_up")
        if up is None:
            return
        what = st.radio("Compare", ["Concentration", "Area"], horizontal=True, key="qb_cmp_what")
        try:
            from jilfema.ms import seqimport as SI
            other, kind = SI.parse_vendor_results(up.getvalue(), up.name)
            if kind != "table":
                st.caption(f"Read as a {kind} export: {other['Compound'].nunique()} compounds, "
                           f"{other['Sample'].nunique()} injections.")
            joined, per = N.compare_results(res, other, what)
        except Exception as e:  # noqa: BLE001
            st.error(str(e))
            return
        if joined.empty:
            st.warning("No compound and sample in common: check that the names match.")
            return
        st.write(f"{len(joined)} results in common, {joined['Compound'].nunique()} compounds.")
        st.dataframe(per.round(3), hide_index=True, width="stretch")
        import plotly.express as px
        f = px.scatter(joined, x="JILFEMA", y="Other", color="Compound" if joined["Compound"].nunique() <= 20
                       else None, hover_data=["Sample"], log_x=True, log_y=True, template="plotly_white",
                       title=f"{what}: JILFEMA vs vendor software")
        lo, hi = joined[["JILFEMA", "Other"]].where(lambda d: d > 0).min().min(), joined[["JILFEMA", "Other"]].max().max()
        if np.isfinite(lo) and np.isfinite(hi):
            f.add_scatter(x=[lo, hi], y=[lo, hi], mode="lines", line=dict(dash="dot", color="#555"), name="1:1")
        show_fig(f, key="qb_cmp_fig")
        download_df(joined, "comparison_with_vendor", key="qb_cmp_dl")


# ------------------------------------------------------------------------------------------------ m/z and peak quality
def mass_view(meth, res):
    """Mass accuracy of every peak (weighted over the whole peak), reports, drift model and recalibration."""
    from jilfema.ms import massacc as MA
    d = res[res["Found"]].merge(meth[["Compound", "m/z", "Tolerance (ppm)"]], on="Compound", how="left")
    if "Mass error (ppm)" not in d or d["Mass error (ppm)"].isna().all():
        st.info("No accurate masses: MRM / SIR traces and unit-resolution data have no measured m/z per peak.")
        return
    tol = float(np.nanmedian(d["Tolerance (ppm)"])) if d["Tolerance (ppm)"].notna().any() else 5.0
    o = MA.overall(d, tol=tol)
    c = st.columns(len(o))
    for k, (name, v) in enumerate(o.items()):
        c[k].metric(name, f"{v:.2f}" if isinstance(v, float) else v)
    st.caption("Measured m/z = intensity-weighted mean over all scans of the peak (more precise than one scan). "
               "Spread = scan-to-scan SD across the peak; trend = back half minus front half (an interference or a "
               "saturated apex shows as a large spread or trend).")
    figs = MA.figures(d, tol=tol)
    cols = st.columns(2)
    for k, (name, f) in enumerate(figs.items()):
        with cols[k % 2]:
            show_fig(f, key=f"qb_ma_{k}")
    t1, t2, t3 = st.tabs(["Per compound", "Per injection", "Drift model and recalibration"])
    with t1:
        st.dataframe(MA.summary(d, "Compound", tol=tol).round(3), hide_index=True, width="stretch")
    with t2:
        st.dataframe(MA.summary(d, "File", tol=tol).round(3), hide_index=True, width="stretch")
    with t3:
        dr = MA.drift(d)
        if dr:
            st.markdown(f"Error ~ m/z + RT + log₁₀ intensity (n = {dr['n']}, R² = {dr['r2']:.2f}). A significant "
                        "term (p < 0.05) shows a mass-dependent calibration error, drift with time or an intensity "
                        "effect.")
            st.dataframe(dr["table"].round(4), hide_index=True, width="stretch")
        model = st.selectbox("Recalibration model", MA.MODELS, index=1, key="qb_recal_model")
        refs = st.multiselect("Reference compounds (known, e.g. internal standards)",
                              sorted(d["Compound"].unique()), sorted(meth.loc[meth["Is internal standard"],
                                                                              "Compound"]), key="qb_recal_refs")
        per_file = st.checkbox("One model per injection", True, key="qb_recal_pf")
        if refs:
            out = []
            groups = d.groupby("File") if per_file else [("All injections", d)]
            for f, g in groups:
                r = g[g["Compound"].isin(refs)]
                try:
                    fit = MA.fit_recalibration(r["Measured m/z"], r["m/z"], r["RT"], model)
                except ValueError as e:
                    out.append({"File": f, "Note": str(e)})
                    continue
                corr = MA.ppm(MA.apply(fit, g["Measured m/z"], g["RT"]), g["m/z"])
                out.append({"File": f, "References": fit["n"], "Dropped": fit["dropped"],
                            "RMS before (ppm)": float(np.sqrt(np.nanmean(g["Mass error (ppm)"] ** 2))),
                            "RMS after (ppm)": float(np.sqrt(np.nanmean(corr ** 2))),
                            "Leave-one-out RMS (ppm)": fit["loo_rmse"], "Coefficients": ", ".join(
                                f"{v:.3g}" for v in fit["coef"])})
            st.dataframe(pd.DataFrame(out).round(3), hide_index=True, width="stretch")
            st.caption("RMS after is over all compounds of the injection (not only the references), so it shows "
                       "whether the correction carries over to the other masses.")
    download_df(d[[c for c in ("File", "Compound", "RT", "m/z", "Measured m/z", "Mass error (ppm)", "m/z spread (ppm)",
                               "m/z trend (ppm)", "Height") if c in d]], "mass_accuracy", key="qb_ma_dl")


def quality_view(res, analytes):
    """Chromatographic peak quality per peak: FWHM, tailing, asymmetry, plates, resolution, purity."""
    from jilfema.ms import chromqc
    d = res[res["Found"]].copy()
    cols = [c for c in chromqc.COLUMNS + ["Purity (qualifier r)"] if c in d]
    if not cols:
        st.info("No peak-quality columns: process the batch again.")
        return
    c = st.columns(4)
    lim = {"Tailing (USP)": c[0].number_input("Max tailing", 0.5, 5.0, 2.0, 0.1, key="qb_lim_t"),
           "Plates": c[1].number_input("Min plates", 0.0, 1e6, 2000.0, 500.0, key="qb_lim_n"),
           "Resolution": c[2].number_input("Min resolution", 0.0, 10.0, 1.5, 0.1, key="qb_lim_rs"),
           "Purity (qualifier r)": c[3].number_input("Min purity r", 0.0, 1.0, 0.9, 0.05, key="qb_lim_p")}
    d["Suitability"] = [", ".join(chromqc.system_suitability(r, lim)) or "pass" for _, r in d.iterrows()]
    summ = d.groupby("Compound")[cols].median()
    summ["Peaks failing"] = d.groupby("Compound")["Suitability"].apply(lambda s: int((s != "pass").sum()))
    st.markdown("**Median per compound** (USP <621> / Ph. Eur. 2.2.46 definitions)")
    st.dataframe(summ.round(3), width="stretch")
    m = st.selectbox("Plot", cols, key="qb_q_metric")
    import plotly.express as px
    f = px.box(d, x="Compound", y=m, points="all", hover_data=["File"], template="plotly_white")
    if m in lim:
        f.add_hline(y=lim[m], line_dash="dot", line_color="#d1495b")
    f.update_layout(height=380, xaxis_tickangle=-45)
    show_fig(f, key="qb_q_fig")
    with st.expander("Every peak"):
        st.dataframe(d[["File", "Compound", "RT"] + cols + ["Suitability"]].round(4), hide_index=True,
                     width="stretch")


# ------------------------------------------------------------------------------------------------ charts
def calibration_fig(c, fit, res, small=False, is_used=None, highlight=None):
    d = res[res["Compound"] == c]
    if is_used is not None and "IS used" in d:
        d = d[d["IS used"] == is_used]
    std = d[(d["Type"] == "Standard") & d["Nominal"].notna()]
    excl = S.get("qb_excl", set())
    fig = go.Figure()
    # An empty object-typed mask is interpreted as column selection by pandas.
    excluded = std["File"].map(lambda f: (f, c) in excl).astype(bool)
    if "Standard eligible" in std:
        excluded |= ~std["Standard eligible"]
    used = std.loc[~excluded]
    off = std.loc[excluded]
    fig.add_scatter(x=used["Nominal"], y=used["Response"], mode="markers", name="Standards",
                    marker=dict(color=TYPE_COLOURS["Standard"], size=6 if small else 9),
                    text=used["Sample name"], hovertemplate="%{text}<br>x %{x:.4g}<br>y %{y:.4g}<extra></extra>")
    if S.get("qb_show_excl", True) and len(off):
        fig.add_scatter(x=off["Nominal"], y=off["Response"], mode="markers", name="Excluded",
                        marker=dict(color="white", line=dict(color=TYPE_COLOURS["Standard"], width=1.5),
                                    size=6 if small else 9, symbol="x"))
    if fit:
        xs = np.linspace(0 if not S.get("qb_logcal") else max(fit["Min std"] * 0.5, 1e-9), fit["Max std"] * 1.05,
                         200)
        fig.add_scatter(x=xs, y=Q.curve_y(fit, xs), mode="lines", name="Fit",
                        line=dict(color="black", width=1.2))
        top = d["Calculated"].max()
        if np.isfinite(top) and top > fit["Max std"] * 1.05 and S.get("qb_show_samples", True):
            xe = np.linspace(fit["Max std"], top * 1.02, 50)
            fig.add_scatter(x=xe, y=fit["a"] + fit["b"] * xe + fit["c"] * xe ** 2 if not fit.get("pts") else
                            np.interp(xe, *fit["pts"]), mode="lines",
                            name="Extrapolated", line=dict(color="black", width=1, dash="dot"))
        if S.get("qb_show_samples", True):
            for t in ("QC", "Sample"):
                s = d[(d["Type"] == t) & d["Calculated"].notna()]
                if len(s):
                    fig.add_scatter(x=s["Calculated"], y=s["Response"], mode="markers", name=t + "s",
                                    marker=dict(color=TYPE_COLOURS[t], size=5 if small else 7,
                                                symbol="diamond" if t == "QC" else "circle-open"),
                                    text=s["Sample name"],
                                    hovertemplate="%{text}<br>conc %{x:.4g}<br>response %{y:.4g}<extra></extra>")
        if S.get("qb_show_lod") and np.isfinite(fit.get("LOD", np.nan)):
            fig.add_vline(x=fit["LOD"], line_dash="dot", line_color="#d1495b", annotation_text="LOD")
            fig.add_vline(x=fit["LOQ"], line_dash="dash", line_color="#e9a03b", annotation_text="LOQ")
        txt = []
        if S.get("qb_show_eq", True):
            txt.append(fit["Equation"])
        if S.get("qb_show_r2", True):
            txt.append(f"R² = {fit['R²']:.4f}")
        if txt:
            fig.add_annotation(text="<br>".join(txt), xref="paper", yref="paper", x=0.02, y=0.98, showarrow=False,
                               xanchor="left", yanchor="top", align="left", bgcolor="rgba(255,255,255,0.8)",
                               font=dict(size=10 if small else 13))
    if not fit and used.empty:
        fig.add_annotation(text="No usable standards for calibration. Check sample roles and nominal levels.",
                           xref="paper", yref="paper", x=0.5, y=0.5, showarrow=False)
    if highlight is not None:
        h = d[d["File"] == highlight]
        if len(h) and np.isfinite(h["Response"].iloc[0]):
            hx = h["Nominal"].iloc[0] if h["Type"].iloc[0] == "Standard" else h["Calculated"].iloc[0]
            fig.add_scatter(x=[hx], y=[h["Response"].iloc[0]], mode="markers", name=h["Sample name"].iloc[0],
                            marker=dict(symbol="star", size=16, color="#ffb000", line=dict(color="black", width=1)))
    log = S.get("qb_logcal")
    fig.update_layout(title=c if small else f"Calibration — {c}" + (
        f" (IS: {is_used})" if is_used else " (no internal standard)" if is_used == "" else ""), height=230 if small else 420,
                      showlegend=not small, margin=dict(l=40, r=10, t=35, b=35) if small else None,
                      xaxis_title=None if small else "Concentration (" + (str(d["Concentration units"].iloc[0]) if len(d) and "Concentration units" in d else "Unspecified") + ")",
                      yaxis_title=None if small else "Response" + (" (ratio to IS)" if d["IS response"].notna().any()
                                                                   else ""),
                      xaxis_type="log" if log else None, yaxis_type="log" if log else None,
                      legend=dict(orientation="h", y=-0.2))
    return fig


def peak_fig(c, f, row, meth, small=False):
    x = S["qb_xics"].get(f, {})
    rt, y = x.get((c, "quant"), (np.array([]), np.array([])))
    fig = go.Figure()
    fig.add_scatter(x=rt, y=y, mode="lines", line=dict(color="#333", width=1), name="Quantifier",
                    hovertemplate="RT %{x:.3f}<br>%{y:.4g}<extra></extra>")
    from jilfema.ms.peak_display import add_integration
    profile = add_integration(fig, rt, y, row)
    if profile:
        fig.add_annotation(text=profile['label'], xref='paper', yref='paper', x=0, y=1.1,
                           showarrow=False, xanchor='left', font=dict(size=10))
    if (c, "qual") in x:
        qr, qy = x[(c, "qual")]
        fig.add_scatter(x=qr, y=qy, mode="lines", line=dict(color="#d1495b", width=1, dash="dot"), name="Qualifier")
    mr = meth.set_index("Compound").loc[c]
    if np.isfinite(mr["RT (min)"]):
        fig.add_vrect(x0=mr["RT (min)"] - mr["RT window (min)"], x1=mr["RT (min)"] + mr["RT window (min)"],
                      fillcolor="#e9a03b", opacity=0.07, line_width=0)
    name = row["Sample name"] if row is not None else f
    lab = ""
    if row is not None and row.get("Found"):
        lab = f"RT {row['RT']:.2f} · area {row['Area']:.3g}" + (
            f" · conc. {row['Concentration']:.3g}" if np.isfinite(row.get("Concentration", np.nan)) else "")
    fig.update_layout(title=(f"{name}<br><sup>{lab}</sup>" if small else f"{c} in {name}<br><sup>{lab}</sup>"),
                      height=200 if small else 420, showlegend=not small,
                      margin=dict(l=35, r=10, t=45, b=30) if small else None,
                      xaxis_title=None if small else "Retention time (min)", yaxis_title=None if small else "Intensity",
                      legend=dict(orientation="h", y=-0.2))
    return fig


# ------------------------------------------------------------------------------------------------ views
def _flag_style(df):
    def colour(v):
        v = str(v)
        if not v:
            return ""
        if "not found" in v:
            return "color: #888"
        if any(k in v for k in ("above range", "ion ratio", "RT shift", "IS <", "accuracy")):
            return "background-color: #fde2e1"
        return "background-color: #fff3cd"
    return df.style.map(colour, subset=["Flags"]) if "Flags" in df else df.style


def compound_view(meth, cal, res, fits, analytes):
    left, right = st.columns([1, 4])
    with left:
        info = cal.set_index("Compound")
        labels = []
        for c in analytes:
            r2 = info.at[c, "R²"] if c in info.index and "R²" in info else np.nan
            nflag = int((res[(res["Compound"] == c) & (res["Type"] == "Sample")]["Flags"]
                         .str.contains("above|ion ratio|RT shift")).sum())
            labels.append(f"{c}" + (f" · R² {r2:.3f}" if np.isfinite(r2) else " · no curve") +
                          (f" · ⚠️{nflag}" if nflag else ""))
        k = st.radio("Compound", range(len(analytes)), format_func=lambda i: labels[i], key="qb_cmp",
                     label_visibility="collapsed") if analytes else None
    if k is None:
        st.info("No analytes.")
        return
    c = analytes[k]
    d = res[res["Compound"] == c].reset_index(drop=True)
    with right:
        g1, g2 = st.columns(2)
        sel = S.get("qb_inj_sel")
        if sel not in set(d["File"]):
            sel = d.loc[d["Type"] == "Standard", "File"].iloc[-1] if (d["Type"] == "Standard").any() else d["File"][0]
        row = d[d["File"] == sel].iloc[0].to_dict()
        iu = row.get("IS used", "")
        with g1:
            show_fig(calibration_fig(c, fits.get((c, iu), fits.get(c)), res, is_used=iu, highlight=sel),
                     key="qb_calfig")
        with g2:
            show_fig(peak_fig(c, sel, row, meth), key="qb_peakfig")
        with st.popover("⚙️ This compound: model, excluded standards, manual integration"):
            pc = S["qb_percmp"].get(c)
            cc = st.columns(3)
            mdl = cc[0].selectbox("Model", ["(batch setting)"] + Q.MODELS, key=f"qb_pc_m_{c}")
            wt = cc[1].selectbox("Weighting", ["(batch setting)"] + Q.WEIGHTS, key=f"qb_pc_w_{c}")
            org = cc[2].selectbox("Origin", ["(batch setting)"] + Q.ORIGINS, key=f"qb_pc_o_{c}")
            if st.button("Apply to this compound", key=f"qb_pc_apply_{c}"):
                if "(batch setting)" in (mdl, wt, org) and mdl == wt == org:
                    S["qb_percmp"].pop(c, None)
                else:
                    S["qb_percmp"][c] = (mdl if mdl in Q.MODELS else S.get("qb_model", "Linear"),
                                         wt if wt in Q.WEIGHTS else S.get("qb_weight", "1/x"),
                                         org if org in Q.ORIGINS else S.get("qb_origin", Q.ORIGINS[0]))
                st.rerun()
            if pc:
                st.caption(f"Now: {pc[0]}, {pc[1]}, {pc[2]}")
            stds = list(d.loc[d["Type"] == "Standard", "File"])
            excl_now = [f for f in stds if (f, c) in S["qb_excl"]]
            ex = st.multiselect("Excluded standards", stds, default=excl_now, key=f"qb_excl_{c}")
            if set(ex) != set(excl_now):
                S["qb_excl"] = {(f, cc_) for f, cc_ in S["qb_excl"] if cc_ != c} | {(f, c) for f in ex}
                st.rerun()
            st.markdown(f"**Manual integration of {row['Sample name']}**")
            cc = st.columns(3)
            s0 = cc[0].number_input("Start (min)", value=float(row["Start"]) if np.isfinite(row["Start"]) else 0.0,
                                    format="%.3f", key=f"qb_ms_{c}_{sel}")
            e0 = cc[1].number_input("End (min)", value=float(row["End"]) if np.isfinite(row["End"]) else 0.0,
                                    format="%.3f", key=f"qb_me_{c}_{sel}")
            if cc[2].button("Integrate", key=f"qb_mi_{c}_{sel}") and e0 > s0:
                S["qb_override"][(sel, c)] = (s0, e0)
                _audit("manual (typed)", sel, c, (s0, e0))
                st.rerun()
            if (sel, c) in S["qb_override"] and st.button("↩️ Back to automatic", key=f"qb_mr_{c}_{sel}"):
                S["qb_override"].pop((sel, c))
                _audit("automatic", sel, c)
                st.rerun()
        cols = ["Sample name", "Type", "Level", "Found", "RT", "Area", "IS used", "IS response", "Response", "Nominal",
                "Before blank", "Blank subtracted", "Calculated", "Dilution factor", "Concentration", "Accuracy %",
                "S/N", "Ion ratio", "Manual", "Flags"]
        show = d[[x for x in cols if x in d]]
        st.caption("Click a row to see its peak above.")
        ev = st.dataframe(_flag_style(show).format(precision=4, na_rep=""), hide_index=True, on_select="rerun",
                          selection_mode="single-row", key=f"qb_inj_tab_{c}", height=360)
        rows = ev.selection.rows if ev and ev.selection else []
        if rows and d.loc[rows[0], "File"] != S.get("qb_inj_sel"):
            S["qb_inj_sel"] = d.loc[rows[0], "File"]
            st.rerun()
        if st.toggle("Peak gallery (all injections of this compound)", False, key="qb_gallery"):
            gallery(c, d, meth)


def gallery(c, d, meth, ncol=5, limit=60):
    pages = int(np.ceil(len(d) / limit)) or 1
    if pages > 1:  # big batches (hundreds of injections): 60 peaks per page
        pg = st.number_input(f"Page (of {pages}, {limit} injections each)", 1, pages, 1, key=f"qb_gal_page_{c}")
        d = d.iloc[(pg - 1) * limit: pg * limit]
    else:
        d = d.head(limit)
    figs = make_subplots(rows=int(np.ceil(len(d) / ncol)), cols=ncol, subplot_titles=list(d["Sample name"]),
                         vertical_spacing=0.06, horizontal_spacing=0.03)
    for i, (_, r) in enumerate(d.iterrows()):
        rt, y = S["qb_xics"].get(r["File"], {}).get((c, "quant"), (np.array([]), np.array([])))
        rr, cc = i // ncol + 1, i % ncol + 1
        figs.add_scatter(x=rt, y=y, mode="lines", line=dict(color=TYPE_COLOURS.get(r["Type"], "#333"), width=1),
                         showlegend=False, row=rr, col=cc)
        from jilfema.ms.peak_display import add_integration
        add_integration(figs, rt, y, r, subplot=(rr, cc))
    figs.update_layout(height=150 * int(np.ceil(len(d) / ncol)) + 60, title=f"{c}: all injections "
                       f"(blue standards, orange QCs, grey blanks, red samples)")
    show_fig(figs, key="qb_gallery_fig")


def sample_view(meth, res, use):
    names = list(use["Sample name"])
    order = {t: i for i, t in enumerate(["Sample", "QC", "Standard", "Blank"])}
    names = sorted(names, key=lambda n: order.get(use.set_index("Sample name").at[n, "Type"], 9)
                   if n in set(use["Sample name"]) else 9)
    s = st.selectbox("Injection", names, key="qb_sample")
    d = res[res["Sample name"] == s]
    d = d[~d["Compound"].isin(meth.loc[meth["Is internal standard"], "Compound"])]
    c1, c2 = st.columns([3, 2])
    with c1:
        cols = ["Compound", "Found", "RT", "Area", "Response", "Calculated", "Concentration", "Accuracy %", "S/N",
                "Flags"]
        st.dataframe(_flag_style(d[cols]).format(precision=4, na_rep=""), hide_index=True, height=480)
    with c2:
        dd = d[d["Concentration"].notna()].sort_values("Concentration")
        fig = go.Figure(go.Bar(x=dd["Concentration"], y=dd["Compound"], orientation="h",
                               marker_color=["#d1495b" if f else "#1f6f8b" for f in dd["Flags"]]))
        fig.update_layout(title=f"Concentrations in {s}", height=max(300, 18 * len(dd) + 80),
                          xaxis_title="Concentration (red = flagged)")
        show_fig(fig, key="qb_sample_bar")
    if st.toggle("Peaks of all compounds in this injection", False, key="qb_sample_gallery"):
        f = use.set_index("Sample name").at[s, "File"]
        comps = list(d["Compound"])[:60]
        figs = make_subplots(rows=int(np.ceil(len(comps) / 5)), cols=5, subplot_titles=comps, vertical_spacing=0.05)
        for i, c in enumerate(comps):
            rt, y = S["qb_xics"].get(f, {}).get((c, "quant"), (np.array([]), np.array([])))
            figs.add_scatter(x=rt, y=y, mode="lines", line=dict(width=1, color="#d1495b"), showlegend=False,
                             row=i // 5 + 1, col=i % 5 + 1)
        figs.update_annotations(font_size=9)
        figs.update_xaxes(showticklabels=False)
        figs.update_yaxes(showticklabels=False)
        figs.update_layout(height=150 * int(np.ceil(len(comps) / 5)) + 60, title=f"All compounds in {s}")
        show_fig(figs, key="qb_sample_gal_fig")


def matrix_view(res, cal):
    c = st.columns(3)
    value = c[0].selectbox("Show", ["Concentration", "Calculated", "Area", "Response", "RT", "Accuracy %", "S/N"],
                           key="qb_mat_val")
    types = c[1].multiselect("Injections", ["Sample", "QC", "Standard", "Blank"], ["Sample", "QC"],
                             key="qb_mat_types")
    mark = c[2].checkbox("Colour flagged cells", True, key="qb_mat_mark")
    analytes = list(cal.loc[cal["Role"] == "Analyte", "Compound"]) if "Role" in cal else None
    r = res if analytes is None else res[res["Compound"].isin(analytes)]
    m = Q.matrix(r, value, tuple(types))
    if m.empty:
        st.info("Nothing to show.")
        return
    flags = Q.matrix(r, "Flags", tuple(types)).reindex_like(m) if mark else None
    sty = m.style.format("{:.4g}", na_rep="–")
    if mark:
        sty = sty.apply(lambda col: [("background-color: #fde2e1" if any(k in str(f) for k in ("above", "ion",
                                                                                                "RT", "IS <"))
                                      else "background-color: #fff3cd" if str(f).strip() and "not found" not in
                                      str(f) else "") for f in flags[col.name]], axis=0)
    st.dataframe(sty, height=520)
    st.caption("Colour marks review flags; inspect Flags for the reason. – means unavailable or not detected, not zero. "
               "Repeated sample names are kept as separate injection files. Display uses four significant digits; exports retain numeric precision. Concentration = calculated × dilution factor.")
    download_df(m.reset_index(), f"quant_matrix_{value}".replace(" ", "_").replace("%", "pct"), key="qb_mat_dl")


def calibration_summary(cal, res, fits, analytes):
    show = cal[cal["Role"] == "Analyte"] if "Role" in cal else cal
    cols = [c for c in ["Compound", "n", "Equation", "R²", "LOD", "LOQ", "Range", "Model", "Weighting", "Origin",
                        "Internal standard", "Mean RT", "Note"] if c in show]
    st.dataframe(show[cols].style.format(precision=4, na_rep="").map(
        lambda v: "background-color: #fde2e1" if isinstance(v, float) and v < 0.99 else "", subset=["R²"])
        if "R²" in show else show[cols], hide_index=True, height=360)
    st.caption("R² below 0.99 in red.")
    count = len(analytes)
    if count == 0:
        st.info("No analyte calibration curves to display.")
        return
    if count <= 5:
        n = count
        st.caption(f"Showing all {count} analyte calibration curve(s).")
    else:
        if "qb_cal_n" in S:
            S["qb_cal_n"] = min(count, max(1, int(S["qb_cal_n"])))
        n = st.slider("Curves to draw", 1, count, min(20, count), 1, key="qb_cal_n")
    ncol = min(5, n)
    comps = analytes[:n]
    nrow = int(np.ceil(len(comps) / ncol))
    figs = make_subplots(rows=nrow, cols=ncol, subplot_titles=comps,
                         vertical_spacing=min(0.12, 0.6 / max(nrow, 1)), horizontal_spacing=0.05)
    for i, c in enumerate(comps):
        main = res.loc[res["Compound"] == c, "IS used"].mode()
        sub = calibration_fig(c, fits.get(c), res, small=True, is_used=main.iloc[0] if len(main) else None)
        for tr in sub.data:
            tr.showlegend = False
            figs.add_trace(tr, row=i // ncol + 1, col=i % ncol + 1)
        f = fits.get(c)
        if f:
            t = []
            if S.get("qb_show_r2", True):
                t.append(f"R² {f['R²']:.4f}")
            if S.get("qb_show_eq", True):
                t.append(f["Equation"].replace("y = ", ""))
            if t:
                k = i + 1
                figs.add_annotation(text="<br>".join(t), xref=f"x{k if k > 1 else ''} domain",
                                    yref=f"y{k if k > 1 else ''} domain", x=0.02, y=0.98, showarrow=False,
                                    xanchor="left", yanchor="top", font=dict(size=8), align="left")
    figs.update_annotations(selector=dict(xref="paper"), font_size=10)
    figs.update_layout(height=260 * nrow + 60, title="Calibration curves")
    show_fig(figs, key="qb_cal_grid")


def peak_review(meth, res, analytes):
    st.caption("Every peak that needs a look: flagged results, manual integrations and samples near the limits.")
    c = st.columns(3)
    what = c[0].multiselect("Show", ["above range", "RT shift", "ion ratio", "IS <", "accuracy", "< LOQ", "< LOD",
                                     "not found", "manual"], ["above range", "RT shift", "ion ratio", "IS <",
                                                              "accuracy"], key="qb_rev_what")
    types = c[1].multiselect("Injections", ["Sample", "QC", "Standard", "Blank"], ["Sample", "QC", "Standard"],
                             key="qb_rev_types")
    d = res[res["Type"].isin(types)]
    m = d["Flags"].apply(lambda f: any(w in f for w in what if w != "manual")) | \
        (d["Manual"] if "manual" in what else False)
    d = d[m]
    st.write(f"**{len(d)}** results to review.")
    st.dataframe(_flag_style(d[["Sample name", "Type", "Compound", "RT", "Area", "Concentration", "Accuracy %",
                                "Flags"]]).format(precision=4, na_rep=""), hide_index=True, height=320)
    if len(d):
        pick = st.selectbox("Look at", range(min(len(d), 300)), format_func=lambda i: f"{d.iloc[i]['Compound']} in "
                            f"{d.iloc[i]['Sample name']} — {d.iloc[i]['Flags']}", key="qb_rev_pick")
        r = d.iloc[pick]
        show_fig(peak_fig(r["Compound"], r["File"], r.to_dict(), meth), key="qb_rev_fig")
        st.caption("To change the integration or exclude a standard, open the compound in the *Compound view*.")


# ------------------------------------------------------------------------------------------------ printing EICs
def _print_box(meth, res):
    from jilfema.ms import eicprint as EP
    with st.expander("🖨️ Print EICs (several at once: one per page, a grid or an overlay)"):
        comps = list(meth["Compound"])
        names = list(dict.fromkeys(res["Sample name"]))
        c = st.columns([2, 2, 1])
        sel_c = c[0].multiselect("Compounds", comps, comps[:1], key="qb_pr_cmp")
        types = c[1].multiselect("Injections of type", ["Standard", "QC", "Blank", "Sample"], ["Sample"],
                                 key="qb_pr_types")
        pick = st.multiselect("…or these injections", names, [], key="qb_pr_inj",
                              help="Leave empty to use every injection of the chosen types.")
        c = st.columns(5)
        layout = c[0].selectbox("Layout", EP.LAYOUTS, key="qb_pr_layout")
        group = c[1].selectbox("Overlay groups", ["One chart per compound", "One chart per injection"],
                               key="qb_pr_group", disabled=layout != EP.LAYOUTS[2])
        per = c[2].selectbox("Per page (grid)", [4, 6, 8, 12, 15], index=1, key="qb_pr_per",
                             disabled=layout != EP.LAYOUTS[1])
        fmt = c[3].selectbox("Format", ["PDF (A4)", "PNG images (zip)"], key="qb_pr_fmt")
        from jilfema.image_export import dpi_control
        dpi = dpi_control("qb_pr_dpi", 300, disabled=fmt.startswith("PDF"))
        extra = c[4].multiselect("Also draw", ["Qualifier", "Internal standard"], ["Qualifier"], key="qb_pr_extra")
        d = res[res["Compound"].isin(sel_c)]
        d = d[d["Sample name"].isin(pick)] if pick else d[d["Type"].isin(types)]
        st.caption(f"{len(d)} EIC(s) selected.")
        if not len(d) or not st.button("Prepare the file", key="qb_pr_go"):
            return
        mt = meth.set_index("Compound")
        traces = []
        for _, r in d.iterrows():
            x = S["qb_xics"].get(r["File"], {})
            rt, y = x.get((r["Compound"], "quant"), (np.array([]), np.array([])))
            ex = []
            if "Qualifier" in extra and (r["Compound"], "qual") in x:
                ex.append(("qualifier", *x[(r["Compound"], "qual")]))
            if "Internal standard" in extra and r.get("IS used"):
                isx = x.get((r["IS used"], "quant"))
                if isx is not None and len(isx[1]) and len(y) and np.max(isx[1]) > 0:
                    ex.append((f"IS {r['IS used']} (scaled)", isx[0], isx[1] / np.max(isx[1]) * max(np.max(y), 1)))
            conc = r.get("Concentration", np.nan)
            traces.append({"label": f"{r['Compound']} — {r['Sample name']}", "rt": rt, "y": y,
                           "title": f"{r['Compound']} in {r['Sample name']} ({r['Type']})",
                           "note": (f"RT {r['RT']:.2f} · area {r['Area']:.3g}" if r["Found"] else "not found") +
                                   (f" · conc. {conc:.3g}" if np.isfinite(conc) else "") +
                                   (f" · {r['Flags']}" if r["Flags"] else ""),
                           "start": r["Start"] if r["Found"] else None, "end": r["End"] if r["Found"] else None,
                           "rt_expected": float(mt.at[r["Compound"], "RT (min)"]), "extra": ex, "integration": r.to_dict()})
        try:
            if layout == EP.LAYOUTS[2]:
                key = "Compound" if group.startswith("One chart per compound") else "Sample name"
                figs_traces = {}
                for tr, (_, r) in zip(traces, d.iterrows()):
                    lab = r["Sample name"] if key == "Compound" else r["Compound"]
                    figs_traces.setdefault(r[key], []).append({**tr, "label": lab})
                data = _overlay_files(EP, figs_traces, fmt, dpi=dpi)
            else:
                kw = dict(layout=layout, per_page=per, ncol=2 if per <= 8 else 3, title="EICs")
                data = EP.to_pdf(traces, **kw) if fmt.startswith("PDF") else EP.to_png_zip(traces, dpi=dpi, **kw)
        except (ValueError, RuntimeError) as exc:
            st.warning(str(exc))
            return
        ext = "pdf" if fmt.startswith("PDF") else "zip"
        st.download_button(f"⬇️ Download ({ext.upper()})", data, f"EICs.{ext}",
                           "application/pdf" if ext == "pdf" else "application/zip", key="qb_pr_dl")


def _overlay_files(EP, groups, fmt, dpi=200):
    """One overlay chart per group, all in one PDF or one zip."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    buf = io.BytesIO()
    if fmt.startswith("PDF"):
        with PdfPages(buf) as pdf:
            for name, trs in groups.items():
                for fig in EP.figures(trs, EP.LAYOUTS[2], title=str(name)):
                    pdf.savefig(fig)
                    plt.close(fig)
        return buf.getvalue()
    import zipfile
    with zipfile.ZipFile(buf, "w") as z:
        for k, (name, trs) in enumerate(groups.items()):
            for fig in EP.figures(trs, EP.LAYOUTS[2], title=str(name)):
                b = io.BytesIO()
                try:
                    from jilfema.image_export import check_pixels
                    check_pixels(*(round(v*dpi) for v in fig.get_size_inches()))
                    fig.savefig(b, format="png", dpi=dpi)
                finally:
                    plt.close(fig)
                safe = "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in str(name))[:80]
                z.writestr(f"{k + 1:03d}_{safe}.png", b.getvalue())
    return buf.getvalue()


# ------------------------------------------------------------------------------------------------ in-house library
def _library_box(res):
    from jilfema.ms import inhouse as IH
    with st.expander("📚 Build an in-house library from the standards (RT + MS/MS on your instrument)"):
        st.caption("For every compound, the standard with the largest peak gives the retention time and the MS/MS "
                   "spectrum (DDA/PRM scans of its precursor, or the MSᴱ / All-ions high-energy scan cleaned of "
                   "co-eluting ions). The library is used by *📚 Spectral library search* and by non-target "
                   "*🏷️ Annotation*; with matching RT and spectrum, identifications reach level 1.")
        srcs = S.get("qb_sources")
        if S.get("qb_restored") or srcs is None:
            st.info("Needs the raw files: choose them and process the batch (a reopened project has the peaks only).")
            return
        srcs = srcs if isinstance(srcs, dict) else {os.path.basename(p): p for p in srcs}
        c1, c2, c3 = st.columns([2, 2, 1])
        import datetime as dt
        name = c1.text_input("Library name", f"In-house {dt.date.today().isoformat()}", key="qb_lib_name")
        instr = c2.text_input("Instrument (optional)", "", key="qb_lib_instr", placeholder="e.g. Xevo G2-XS QTof")
        cons = st.checkbox("Consensus of all MS/MS scans across the peak (removes noise peaks seen in only some "
                           "scans; Spectra combineSpectra)", True, key="qb_lib_cons")
        if c3.button("Build", type="primary", key="qb_lib_go"):
            bar = st.progress(0.0, text="Collecting spectra…")
            pol = next((s.polarity for r in list(srcs.values())[:1] if not isinstance(r, str)
                        for s in r.spectra[:50] if s.polarity), "positive")
            S["qb_lib"] = IH.collect(srcs, S["qb_meth_used"], res, S.get("qb_xics"), pol or "positive",
                                     progress=lambda f: bar.progress(f, text=f"Collecting spectra… {int(100 * f)} %"),
                                     consensus=cons)
            S["qb_lib_meta"] = (name, instr)
            bar.empty()
        e = S.get("qb_lib")
        if e is None:
            return
        e2 = e.assign(**{"Fragments": e["Spectrum"].map(lambda v: len(v) if v else 0)})
        st.dataframe(e2[["Name", "Formula", "Precursor m/z", "RT", "Fragments", "Source", "Note"]]
                     .style.format(precision=4, na_rep=""), hide_index=True, height=260)
        name, instr = S.get("qb_lib_meta", (name, instr))
        c1, c2 = st.columns(2)
        c1.download_button("⬇️ MSP file", IH.to_msp(e, instr).encode(), f"{name}.msp", "text/plain", key="qb_lib_dl")
        if c2.button("Install in JILFEMA (library + compound list with RT)", key="qb_lib_install"):
            try:
                n_spec, n_cmp = IH.install(e, name, instr)
                st.success(f"Installed '{name}': {n_spec} spectra and {n_cmp} compounds with retention times.")
                from jilfema import activity
                activity.log("In-house library installed", f"{name}: {n_spec} spectra, {n_cmp} compounds")
            except ValueError as ex:
                st.error(str(ex))


# ------------------------------------------------------------------------------------------------ export
def _downloads(cal, res, pk, checks, planned, method, rules):
    with st.expander("Export the batch · preview, Excel and processing record"):
        screened = evidence.screened_results(res, checks, method)
        withheld = int(screened["Reporting status"].eq("Withheld").sum())
        st.markdown(f"**{len(screened) - withheld} of {len(screened)} sample results passed screening** · {withheld} withheld")
        st.caption("Screened concentrations require a reviewed, unflagged sample, specified units, passing calibration R² and no failed or unavailable checks for that compound. Apply laboratory criteria before reporting. The All results sheet retains the original estimates.")
        st.dataframe(screened, hide_index=True)
        st.download_button("Download screened sample CSV", screened.to_csv(index=False),
                           "screened_samples.csv", "text/csv", key="qb_screened_csv")
        redact = st.checkbox("Omit source paths and error messages in JSON", True, key="qb_redact")
        sig = (S["qb_result_revision"], redact)
        if st.button("Prepare Excel and processing record", key="qb_prepare_export"):
            buf = io.BytesIO()
            with pd.ExcelWriter(buf, engine="openpyxl") as xw:
                screened.to_excel(xw, sheet_name="Screened samples", index=False)
                checks.to_excel(xw, sheet_name="QA checks", index=False)
                Q.matrix(res, "Concentration", ("Sample", "QC")).to_excel(xw, sheet_name="Provisional concentrations")
                Q.matrix(res, "Flags", ("Sample", "QC")).to_excel(xw, sheet_name="Flags")
                cal.to_excel(xw, sheet_name="Calibration", index=False)
                res.to_excel(xw, sheet_name="All results", index=False)
                planned.to_excel(xw, sheet_name="Sample list", index=False)
                method.to_excel(xw, sheet_name="Compound list", index=False)
            record = evidence.processing_record(S, method, planned, cal, res, checks, rules, SETTING_KEYS, redact)
            S["_batch_exports"] = (sig, buf.getvalue(), record)
        saved = S.get("_batch_exports")
        if saved and saved[0] == sig:
            st.download_button("Results workbook", saved[1], "quantitation_batch.xlsx", XLSX, key="qb_xlsx")
            st.download_button("Download processing record · JSON", saved[2],
                               "processing_record.json", "application/json", key="qb_processing_record")
        elif saved:
            st.caption("Inputs or review decisions changed. Prepare new files to download this revision.")
        c1, c2 = st.columns(2)
        if c1.button("➕ Add the concentrations to the report", key="qb_rep"):
            from jilfema import report
            S["qb_reported"] = True
            report.add("table", "Screened sample results", screened)
            report.add("table", "Calibration of all compounds", cal)
            st.toast("Added to the report")
        if c2.button("Use all results as the data set", key="qb_to_df"):
            S["df"] = res.copy()
            S["data_name"] = "Quantitation batch"
            S["data_version"] = S.get("data_version", 0) + 1
            st.toast("The results are now the current data set (🏠 Data).")


# ------------------------------------------------------------------------------------------------ internal standards
def _is_override_box(use, meth):
    """Per injection and compound: which internal standard to use (table that can be edited, saved and loaded)."""
    ov = S.get("qb_is_ov")
    if ov is None:
        ov = pd.DataFrame(columns=["File", "Compound", "Internal standard"])
    analytes = [c for c in meth["Compound"] if c not in set(meth.loc[meth["Is internal standard"], "Compound"])]
    names = list(meth.loc[meth["Is internal standard"], "Compound"])
    with st.expander(f"⚖️ Internal standard per injection and compound ({len(ov)} change(s))"):
        st.caption("Order of priority: this table → the sample list's *Internal standard* column → the compound "
                   f"list. Choose {Q.NO_IS} for no correction. A calibration is made for every internal standard "
                   "in use, from the standards ratioed to it.")
        ov = st.data_editor(ov, num_rows="dynamic", hide_index=True, key=f"qb_is_ov_ed_{S.get('qb_is_ov_ver', 0)}",
                            column_config={"File": st.column_config.SelectboxColumn(options=list(use["File"])),
                                           "Compound": st.column_config.SelectboxColumn(options=analytes),
                                           "Internal standard": st.column_config.SelectboxColumn(
                                               options=[Q.NO_IS] + names)})
        c1, c2 = st.columns(2)
        c1.download_button("⬇️ This table (CSV)", ov.to_csv(index=False).encode(), "internal_standard_choices.csv",
                           "text/csv", key="qb_is_ov_dl")
        up = c2.file_uploader("Load (CSV/Excel: File, Compound, Internal standard)", type=["csv", "xlsx"],
                              key="qb_is_ov_up")
        if up is not None and c2.button("Use this table", key="qb_is_ov_use"):
            t = pd.read_excel(up) if up.name.lower().endswith("xlsx") else pd.read_csv(up)
            S["qb_is_ov"] = t.reindex(columns=["File", "Compound", "Internal standard"])
            st.rerun()
    S["qb_is_ov"] = ov
    return {(f, c): str(k) for f, c, k in ov[["File", "Compound", "Internal standard"]].itertuples(index=False)
            if pd.notna(f) and pd.notna(c) and pd.notna(k) and str(k)}


def _set_is_for_compound(c, k, files):
    ov = S.get("qb_is_ov")
    ov = ov[ov["Compound"] != c] if ov is not None and len(ov) else pd.DataFrame(
        columns=["File", "Compound", "Internal standard"])
    add = pd.DataFrame({"File": files, "Compound": c, "Internal standard": k})
    S["qb_is_ov"] = pd.concat([ov, add], ignore_index=True)
    S["qb_is_ov_ver"] = S.get("qb_is_ov_ver", 0) + 1


def is_view(pk, use, meth, res, analytes, kw, is_ov):
    names = list(meth.loc[meth["Is internal standard"], "Compound"])
    st.markdown("**Internal standard stability** — response of each internal standard in every injection, as % of "
                "its mean in the standards (50–150 % is a common acceptance range)")
    stab = Q.is_stability(res, meth)
    if len(stab):
        if stab["% of standards"].isna().any():
            st.info("Some internal-standard percentages are unavailable: check for numeric responses and a "
                    "positive mean response in Standard injections for each internal standard.")
        fig = go.Figure()
        order = {f: i for i, f in enumerate(use["File"])}
        for k, g in stab.groupby("Compound", sort=False):
            g = g.assign(o=g["File"].map(order)).sort_values("o")
            fig.add_scatter(x=g["Sample name"], y=g["% of standards"], mode="lines+markers", name=k,
                            marker=dict(color=[TYPE_COLOURS.get(t, "#333") for t in g["Type"]], size=7))
        fig.add_hrect(y0=50, y1=150, fillcolor="#2a9d8f", opacity=0.07, line_width=0)
        fig.add_hline(y=100, line_dash="dot")
        fig.update_layout(height=380, yaxis_title="% of the mean in the standards", xaxis_title="Injection",
                          legend=dict(orientation="h", y=-0.35), xaxis=dict(tickangle=-60))
        show_fig(fig, key="qb_is_stab")
        low = stab[(stab["% of standards"] < 50) | (stab["% of standards"] > 150)]
        if len(low):
            st.warning(f"{len(low)} internal-standard result(s) outside 50–150 %: " +
                       ", ".join(f"{r['Compound']} in {r['Sample name']} ({r['% of standards']:.0f} %)"
                                 for _, r in low.head(10).iterrows()))
    else:
        st.info("No internal standards in the compound list (tick *Is internal standard*).")
    st.markdown("**Compare internal standards for one compound** — the same injections quantified with each "
                "internal standard and without one")
    c1, c2 = st.columns([2, 3])
    c = c1.selectbox("Compound", analytes, key="qb_is_cmp")
    cands = c2.multiselect("Compare", [Q.NO_IS] + names, [Q.NO_IS] + names, key="qb_is_cands")
    if not c or not cands:
        return
    table, summ = Q.compare_is(pk, use, meth, c, cands, **kw)
    st.dataframe(summ.style.format(precision=4, na_rep=""), hide_index=True)
    st.caption("Best choice: R² close to 1, QC accuracy near 100 % with a small SD, and a constant response factor "
               "(small RSD) across the standards.")
    st.dataframe(table.style.format(precision=4, na_rep="–"), height=320)
    download_df(table.reset_index(), f"internal_standard_comparison_{c}".replace(" ", "_"), key="qb_is_cmp_dl")
    pick = st.selectbox("Use for every injection of this compound", ["—"] + list(summ["Internal standard"]),
                        key="qb_is_pick")
    if pick != "—" and st.button(f"Apply {pick} to {c}", key="qb_is_apply"):
        _set_is_for_compound(c, Q.NO_IS if pick == "no internal standard" else pick, list(use["File"]))
        st.rerun()
    _is_recovery_box(pk, use, meth, kw)


def _is_recovery_box(pk, use, meth, kw):
    """Suggest the internal standard of every target from spiked and unspiked samples: the one whose relative
    recovery is closest to 100 % (as Meyer, Stravs & Hollender 2024 for compounds without an identical labelled
    standard)."""
    with st.expander("🎯 Suggest internal standards by relative recovery (spiked vs unspiked samples)"):
        st.caption("For compounds without their own labelled standard: every internal standard (and none) is tried, "
                   "recovery % = (spiked − unspiked) / added × 100 from the injections you choose, and the one "
                   "closest to 100 % — within the RT distance you allow — is suggested.")
        files = list(use["File"])
        c = st.columns(2)
        unsp = c[0].multiselect("Unspiked samples", files, key="qb_rec_u")
        spk = c[1].multiselect("Spiked samples (same matrix)", [f for f in files if f not in unsp], key="qb_rec_s")
        c = st.columns(3)
        added = c[0].number_input("Added amount (calibration unit)", 0.0, 1e9, 10.0, key="qb_rec_add")
        lim = c[1].number_input("Max. RT difference (min, 0 = any)", 0.0, 60.0, 2.0, 0.5, key="qb_rec_rt")
        if not (unsp and spk):
            st.info("Choose at least one unspiked and one spiked injection.")
            return
        if responsive(c[2].button, "Calculate", key="qb_rec_go", type="primary", stretch=True):
            with st.spinner("Quantifying with every internal standard…"):
                S["qb_rec"] = Q.recovery_by_is(pk, use, meth, spk, unsp, added, max_rt_diff=lim or None,
                                               **{k: v for k, v in kw.items() if k != "blank"})
        if not S.get("qb_rec"):
            return
        long, best = S["qb_rec"]
        if best.empty:
            st.warning("No recoveries could be calculated (are the compounds found in the spiked samples?).")
            return
        st.dataframe(best.style.format(precision=1, na_rep=""), hide_index=True)
        with st.expander("All internal standards"):
            st.dataframe(long.pivot_table(index="Compound", columns="Internal standard", values="Recovery %")
                         .style.format(precision=1, na_rep=""))
            download_df(long, "relative_recovery_by_internal_standard", key="qb_rec_dl")
        if st.button("✅ Use the suggested internal standards", key="qb_rec_apply"):
            for _, r in best.dropna(subset=["Internal standard"]).iterrows():
                _set_is_for_compound(r["Compound"], Q.NO_IS if r["Internal standard"] == "(none)"
                                     else r["Internal standard"], files)
            S.pop("qb_rec", None)
            st.rerun()


# ------------------------------------------------------------------------------------------------ workspace
def _injection_row(res, c, f):
    r = res[(res["Compound"] == c) & (res["File"] == f)]
    return r.iloc[0].to_dict() if len(r) else None


# ------------------------------------------------------------------------------------------------ QA/QC
QA_CONTROLS = dict(r2_min="qa_r2", acc="qa_acc", acc_low="qa_accl", qc_tol="qa_qc",
                   blank_frac="qa_blank", carry="qa_carry", rpd_max="qa_rpd", is_min="qa_ismin",
                   is_max="qa_ismax", rec_min="qa_recmin", rec_max="qa_recmax")


def qaqc_view(cal, res, meth, use, checks=None):
    """Batch QA/QC rules, limit exceedances, compound-group totals and the re-injection list."""
    from jilfema.ms import qaqc as QA
    with st.expander("⚙️ Acceptance criteria", expanded=False):
        R = dict(QA.DEFAULT_RULES)
        c = st.columns(6)
        R["r2_min"] = c[0].number_input("Min R²", 0.9, 1.0, R["r2_min"], 0.001, format="%.3f", key="qa_r2")
        R["acc"] = c[1].number_input("Standards ± %", 1.0, 50.0, R["acc"], key="qa_acc")
        R["acc_low"] = c[2].number_input("Lowest standard ± %", 1.0, 60.0, R["acc_low"], key="qa_accl")
        R["qc_tol"] = c[3].number_input("QC ± %", 1.0, 50.0, R["qc_tol"], key="qa_qc")
        R["blank_frac"] = c[4].number_input("Blank < × LOQ", 0.0, 2.0, R["blank_frac"], 0.1, key="qa_blank")
        R["carry"] = c[5].number_input("Carry-over < %", 0.01, 20.0, R["carry"], key="qa_carry")
        c = st.columns(6)
        R["rpd_max"] = c[0].number_input("Duplicate RPD ≤ %", 1.0, 100.0, R["rpd_max"], key="qa_rpd")
        R["is_min"] = c[1].number_input("IS min %", 1.0, 100.0, R["is_min"], key="qa_ismin")
        R["is_max"] = c[2].number_input("IS max %", 100.0, 500.0, R["is_max"], key="qa_ismax")
        R["rec_min"] = c[3].number_input("Spike recovery min %", 1.0, 100.0, R["rec_min"], key="qa_recmin")
        R["rec_max"] = c[4].number_input("Spike recovery max %", 100.0, 300.0, R["rec_max"], key="qa_recmax")
        st.caption("Defaults after SANTE/11312/2021 and US EPA 8000D. Duplicates are found by name (…_dup, …_D, "
                   "… rep2); spikes need the columns *Spike of* and *Spike added* in the sample list.")
    ch = checks if checks is not None else QA.check(res, cal, meth, use, R)
    with st.expander("Batch review cover sheet · preview and PDF"):
        from jilfema.ms import batch_summary as BS
        st.caption("This cover sheet summarises evaluated checks. Missing checks are not passes. "
                   "Review failed files in Batch completeness and retain the detailed checks CSV.")
        st.dataframe(BS.summarize(ch), hide_index=True)
        batch_label = st.text_input("Batch label", key="qa_cover_label")
        method_label = st.text_input("Method / version", key="qa_cover_method")
        audit = S.get("qb_int_audit", [])
        sig = (BS.fingerprint(ch, res, use, R, cal, meth, audit), batch_label, method_label)
        if st.button("Build batch review PDF", key="qa_cover_build"):
            S["qa_cover_pdf"] = (sig, BS.pdf(ch, res, use, R, label=batch_label, method_name=method_label,
                                           calibration=cal, method=meth, audit=audit))
        saved = S.get("qa_cover_pdf")
        if saved and saved[0] == sig:
            from jilfema.modules.report_page import _pdf_pages
            pages = _pdf_pages(saved[1])
            if pages:
                st.image(pages[0], caption="Batch review PDF · first page", width=760)
            st.download_button("Download batch review PDF", saved[1], "batch_review.pdf",
                               "application/pdf", key="qa_cover_download")
        elif saved:
            st.info("The batch or cover labels changed. Rebuild the PDF to review current results.")
    sm = QA.summary(ch)
    nfail = int(sm["Failed"].sum()) if len(sm) else 0
    if ch.empty:
        st.info("No eligible QA/QC checks. No pass/fail conclusion can be made.")
    else:
        unavailable = int(sm["Unavailable"].sum())
        display = st.error if nfail else st.warning if unavailable else st.success
        display(f"{len(ch)} checks · {nfail} failed · {unavailable} unavailable")
    st.dataframe(sm, hide_index=True)
    t1, t2, t3, t4, t5 = st.tabs(["All checks", "Limit exceedances", "Group totals", "Re-injection list",
                                  "✋ Manual integrations"])
    with t5:
        au = pd.DataFrame(S.get("qb_int_audit", []))
        now = S.get("qb_override", {})
        st.caption(f"{len(now)} peak(s) integrated by hand now. " + ("Every change is recorded below (switch off in "
                   "the sidebar, 🗒️ Activity log)." if S.get("qb_audit_on", True) else
                   "Recording of manual integrations is switched off (sidebar, 🗒️ Activity log)."))
        if len(au):
            st.dataframe(au, hide_index=True, height=300)
            download_df(au, "manual_integration_audit", key="qa_au_dl")
    with t1:
        only = st.checkbox("Only failed or unavailable", nfail > 0, key="qa_only")
        show = ch[ch["Result"] != "pass"] if only else ch
        st.dataframe(show.style.map(lambda v: "background-color:#fde2e1" if v == "fail" else "", subset=["Result"])
                     .format({"Value": "{:.3g}"}), hide_index=True, height=360)
        download_df(ch, "qaqc_checks", key="qa_dl")
    with t2:
        ex = QA.exceedances(res, meth)
        if "Limit" not in meth or meth["Limit"].isna().all():
            st.info("Add a *Limit* (e.g. EQS, MRL, action level, in the units of the results) to the compounds in "
                    "the compound list (section 2) to check every sample against it.")
        elif ex.empty:
            st.info("No exceedances among available measurements. Review missing samples and reporting limits separately.")
        else:
            st.error(f"{len(ex)} results above their limit in {ex['Sample name'].nunique()} sample(s).")
            st.dataframe(ex.round(4), hide_index=True)
            download_df(ex, "limit_exceedances", key="qa_ex_dl")
    with t3:
        if "Group" not in meth or (meth["Group"].astype(str).str.strip() == "").all():
            st.info("Give compounds a *Group* in the compound list (e.g. PFAS-20, PAH-16, pesticides) to get the "
                    "summed concentration of each group per sample.")
        else:
            below = st.radio("Results below the LOQ count as", ["0", "LOQ/2", "LOQ"], horizontal=True, key="qa_below",
                             help="0 = lower bound, LOQ = upper bound (EU 2021/1317 practice for sums).")
            gt = QA.group_totals(res, meth, cal, below)
            st.dataframe(gt.round(4), hide_index=True)
            download_df(gt, "group_totals", key="qa_gt_dl")
    with t4:
        rl = QA.reinjection_list(res, cal, ch)
        if rl.empty:
            st.info("No automated re-injection suggestions. Review any missing checks separately.")
        else:
            st.dataframe(rl, hide_index=True)
            download_df(rl, "reinjection_list", key="qa_rl_dl")
            st.caption("Export this list to build the re-injection sequence in the instrument software.")


def screening_view(cal, res, meth):
    """Target screening: every compound identified / confirmed per injection, with the criteria you choose."""
    from jilfema.ms import qaqc as QA
    c = st.columns(4)
    ident = c[0].multiselect("Identified when", QA.CRITERIA[:3], QA.CRITERIA[:3], key="qb_scr_id",
                             help="All must pass (criteria that cannot be checked for a compound are skipped).")
    conf = c[1].multiselect("Confirmed when also", QA.CRITERIA[3:], QA.CRITERIA[3:], key="qb_scr_conf")
    rtt = c[2].number_input("RT tolerance (± min)", 0.01, 2.0, float(S.get("qb_rttol", 0.1)), key="qb_scr_rt")
    iso = c[3].number_input("Isotope ratio tolerance (± %)", 1.0, 100.0, 20.0, key="qb_scr_iso")
    scr = QA.screening(res, cal, meth, rtt, iso, float(S.get("qb_sn", 3.0)), ident, conf)
    smp = scr[scr["Type"].isin(["Sample", "QC"])]
    m = st.columns(4)
    m[0].metric("Confirmed", int((smp["Result"] == "confirmed").sum()))
    m[1].metric("Identified (not confirmed)", int((smp["Result"] == "identified").sum()))
    m[2].metric("Detected only", int((smp["Result"] == "detected").sum()))
    m[3].metric("Not found", int((smp["Result"] == "not found").sum()))
    st.markdown("**Samples × compounds** — ✔✔ confirmed · ✔ identified · ? detected only (criteria failed)")
    st.dataframe(QA.screening_matrix(scr), height=360)
    with st.expander("Every result with its criteria"):
        show = scr if st.checkbox("Include standards and blanks", False, key="qb_scr_all") else smp
        st.dataframe(show, hide_index=True, height=360)
    download_df(scr, "screening_results", key="qb_scr_dl")
    st.caption("Like vendor target screening: m/z (mass accuracy), retention time, confirming ions (ion ratios) and "
               "isotope pattern; library matching of MS/MS spectra is in the *Spectrum* window of the Data review "
               "and in the non-target annotation.")


def comparative_view(meth, res, analytes):
    """One compound in many injections at once: overlaid or stacked traces (comparative view)."""
    if not analytes:
        return
    c = st.columns([2, 3, 2, 1])
    cmp_ = c[0].selectbox("Compound", list(meth["Compound"]), key="qb_cv_cmp")
    d = res[res["Compound"] == cmp_]
    types = c[1].multiselect("Injections", ["Standard", "QC", "Blank", "Sample"], ["Standard", "Sample"],
                             key="qb_cv_types")
    mode = c[2].radio("Display", ["Overlay", "Normalised overlay", "Stacked"], horizontal=True, key="qb_cv_mode")
    trace = c[3].radio("Trace", ["Quan", "Qualifier"], key="qb_cv_trace")
    d = d[d["Type"].isin(types)]
    if d.empty:
        st.info("Select an injection type that has results for this compound.")
        return
    files = st.multiselect("Choose injections (empty = all, up to the number below)", list(d["File"]),
                           key="qb_cv_files")
    most = int(st.number_input("Show at most", 1, 500, min(len(d), 60), 1, key="qb_cv_max",
                               help="Hundreds of traces are possible; the legend is hidden above 25."))
    d = d[d["File"].isin(files)] if files else d.head(most)
    kind = "quant" if trace == "Quan" else "qual"
    fig = go.Figure()
    offset = 0.0
    for k, (_, r) in enumerate(d.iterrows()):
        rt, y = S["qb_xics"].get(r["File"], {}).get((cmp_, kind), (np.array([]), np.array([])))
        if not len(rt):
            continue
        y = np.asarray(y, float)
        if mode == "Normalised overlay" and y.max() > 0:
            y = y / y.max() * 100
        if mode == "Stacked":
            top = y.max() if len(y) else 0
            y = y + offset
            offset += top * 1.1 if top else 1
        fig.add_scatter(x=rt, y=y, mode="lines", name=f"{r['Sample name']} ({r['Type']})",
                        line=dict(color=TYPE_COLOURS.get(r["Type"], None), width=1),
                        hovertemplate=f"{r['Sample name']}<br>RT %{{x:.3f}}<br>%{{y:.4g}}<extra></extra>")
    if not fig.data:
        st.info(f"No {trace.lower()} traces are available for the selected injections.")
        return
    if len(fig.data) < len(d):
        st.warning(f"Only {len(fig.data)} of {len(d)} injections have a usable {trace.lower()} trace.")
    mr = meth.set_index("Compound").loc[cmp_]
    if np.isfinite(mr["RT (min)"]):
        fig.add_vline(x=mr["RT (min)"], line_dash="dot", line_color="#888")
    fig.update_layout(title=f"{cmp_} — {trace.lower()} ion in {len(fig.data)} injections", xaxis_title="RT (min)",
                      yaxis_title="Intensity" + (" (% of max)" if mode == "Normalised overlay" else ""), height=520,
                      showlegend=len(d) <= 25)
    show_fig(fig, key="qb_cv_fig")
    st.caption("Look for RT shifts, peak-shape changes, interferences and carry-over across the batch. Colours: "
               "standards blue, QCs orange, blanks grey, samples red.")


# ------------------------------------------------------------------------------------------------ data review
DR_LAYOUTS = ["4 windows: quan peak · internal standard · confirming ion · calibration",
              "2 windows: quan peak · calibration"]
SEVERE = ("not found", "above range", "ion ratio", "RT shift", "IS <", "accuracy", "mass error", "no usable calibration", "internal standard missing", "sparse peak", "nominal concentration missing", "negative concentration")


def _set_expected_rt(c, rt):
    raw = S.get("qb_method")
    if raw is None:
        return
    raw = raw.copy()
    raw.loc[raw["Compound"].astype(str).str.strip() == c, "RT (min)"] = round(rt, 3)
    S["qb_method"], S["qb_method_ver"] = raw, S.get("qb_method_ver", 0) + 1
    from jilfema import activity
    activity.log("Expected RT updated", f"{c}: {rt:.3f} min")
    st.rerun()


def _quan_tolerance_box(compound, processed, key):
    """Edit an extraction setting beside the quan peak, with explicit batch reprocessing."""
    raw=S.get('qb_method')
    if raw is None:return
    prefix=f'qb_qtol_{key}_{compound}'
    with st.expander('Mass tolerance · ppm / Da'):
        try:
            requested=Q.prepare_method(raw).set_index('Compound').loc[compound]
            mz=float(requested['m/z'])
            active_da=Q.mass_half_width(mz,requested['Tolerance (ppm)'],requested['Tolerance (Da)'])
        except (ValueError,KeyError,TypeError) as exc:
            st.error(str(exc));return
        mrm=pd.notna(requested.get('Q1 (MRM/SIR)',np.nan))
        if mrm:st.info('This is a stored MRM/SIR trace. Its acquired mass window cannot be changed by re-extracting ppm or Da.')
        columns=st.columns([1,1.5])
        version=str(S.get('qb_method_ver',0))
        unit=columns[0].selectbox('Tolerance unit',['ppm','Da'],index=1 if pd.notna(requested['Tolerance (Da)']) else 0,
                                  key=prefix+'_unit_'+version,disabled=mrm)
        initial=active_da/mz*1e6 if unit=='ppm' else active_da
        value=columns[1].number_input('± tolerance',min_value=1e-9,value=float(initial),step=1. if unit=='ppm' else .001,
                                       format='%.6g',key=prefix+'_value_'+unit+'_'+version,disabled=mrm,
                                       help='Positive ± half-width. Da uses the same Da width for quantifier and confirming ions; ppm uses the same ppm width. Applying ppm clears any Da override.')
        da=Q.mass_half_width(mz,value,np.nan) if unit=='ppm' else value
        st.caption(f"Requested: ±{da:.6g} Da = ±{da/mz*1e6:.6g} ppm at m/z {mz:.6f}.")
        old_da=Q.mass_half_width(float(processed['m/z']),processed['Tolerance (ppm)'],processed.get('Tolerance (Da)',np.nan))
        st.caption(f"Current processed peak: ±{old_da:.6g} Da. Applies to this compound across the batch; re-extract to update peak areas.")
        sources=S.get('qb_sources');samples=S.get('qb_samples')
        names=set(samples.loc[samples['Type'].ne('Skip'),'File']) if isinstance(samples,pd.DataFrame) else set()
        selected=({name:source for name,source in sources.items() if name in names} if isinstance(sources,dict) else
                  [source for source in (sources or []) if os.path.basename(str(source)) in names])
        available=bool(selected) and all(not isinstance(source,(str,os.PathLike)) or os.path.exists(source)
                                       for source in (selected.values() if isinstance(selected,dict) else selected))
        apply=st.button('Apply to method',key=prefix+'_apply',disabled=mrm)
        reprocess=st.button('Apply and reprocess batch',key=prefix+'_reprocess',disabled=mrm or not available,
                            help='Re-extracts every active injection and recalculates results with the updated compound tolerance.')
        if not available:st.caption('Load the raw data again to re-extract. Saved project traces alone cannot supply ions outside their original mass window.')
        if apply or reprocess:
            try:
                updated=Q.set_mass_tolerance(raw,compound,value,unit)
                method=Q.prepare_method(updated)
                method['Full-run RT fallback']=method['Full-run RT fallback'] | bool(S.get('qb_rt_fallback',False))
            except (ValueError,KeyError,TypeError) as exc:
                st.error(str(exc));return
            S['qb_method']=updated;S['qb_method_ver']=S.get('qb_method_ver',0)+1
            S.pop('qb_pk_key',None)
            from jilfema import activity
            activity.log('Quan peak mass tolerance updated',f'{compound}: ±{value:g} {unit}; '+('reprocess active batch' if reprocess else 'method updated; extraction required'))
            if reprocess:_process(selected,method,1 if isinstance(selected,dict) else int(S.get('qb_workers',1)))
            st.rerun()


def _role_box(c, meth):
    """For the chosen compound: target or internal standard, and which internal standard it uses."""
    mi = meth.set_index("Compound")
    raw = S.get("qb_method")
    if raw is None or c not in set(raw["Compound"].astype(str).str.strip()):
        return
    st.markdown(f"**{c}**")
    role = st.radio("Role", ["Target compound", "Internal standard"], horizontal=True,
                    index=int(bool(mi.at[c, "Is internal standard"])), key=f"qb_dr_role_{c}_{S.get('qb_method_ver', 0)}")
    is_names = [x for x in mi.index[mi["Is internal standard"]] if x != c]
    cur = str(mi.at[c, "Internal standard"] or "")
    pick = None
    if role == "Target compound":
        mode = st.radio("Calibrate with", ["Ratio to an internal standard", "Reference standard only"],
                        index=0 if cur else 1, key=f"qb_dr_cmode_{c}_{S.get('qb_method_ver', 0)}",
                        help="Ratio: response = area / internal-standard area, for the standards and the samples alike. "
                             "Reference only: the areas themselves. Single injections can differ (ISTD column of the "
                             "sample results).")
        if mode.startswith("Ratio"):
            pick = st.selectbox("Internal standard used", is_names or ["(none)"],
                                index=is_names.index(cur) if cur in is_names else 0,
                                key=f"qb_dr_isel_{c}_{S.get('qb_method_ver', 0)}",
                                help="For every injection of this compound (single injections can be changed in the "
                                     "ISTD column of the sample results)")
            if not is_names:
                st.caption("Mark a compound as *Internal standard* first.")
        else:
            pick = "(none)"
        if S.get("qb_blank_on"):
            sub = c in set(S.get("qb_blank_cmps") or [])
            if st.checkbox("Subtract the blank for this compound", sub, key=f"qb_dr_bl_{c}") != sub:
                cm = list(S.get("qb_blank_cmps") or [])
                S["qb_blank_cmps"] = [x for x in cm if x != c] if sub else cm + [c]
                S["qb_blank_ver"] = S.get("qb_blank_ver", 0) + 1
                st.rerun()
    new_is = role == "Internal standard"
    new_use = "" if new_is or pick in (None, "(none)") else pick
    if new_is != bool(mi.at[c, "Is internal standard"]) or new_use != cur:
        raw = raw.copy()
        m = raw["Compound"].astype(str).str.strip() == c
        raw.loc[m, "Is internal standard"] = new_is
        raw.loc[m, "Internal standard"] = new_use
        if not new_is:  # nothing else may keep using a compound that is no longer an internal standard
            raw.loc[raw["Internal standard"].astype(str).str.strip() == c, "Internal standard"] = ""
        S["qb_method"] = raw
        S["qb_method_ver"] = S.get("qb_method_ver", 0) + 1
        S["qb_dr_ver"] = S.get("qb_dr_ver", 0) + 1
        st.rerun()
    if st.button("Use this internal standard for all target compounds", key=f"qb_dr_isall_{c}",
                 disabled=role != "Target compound" or new_use == ""):
        raw = raw.copy()
        tgt = ~raw["Is internal standard"].fillna(False).astype(bool)
        raw.loc[tgt, "Internal standard"] = new_use
        S["qb_method"], S["qb_method_ver"] = raw, S.get("qb_method_ver", 0) + 1
        st.rerun()


def _txt(v):
    """A cell value as text, with empty / missing as ''."""
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return ""
    v = str(v).strip()
    return "" if v in ("nan", "None") else v


def _status(flags, excluded, kind=""):
    if excluded:
        return "Excluded"
    f = str(flags or "")
    if not f or (kind == "Blank" and f == "not found"):  # nothing in a blank is the expected result
        return "No flags"
    return "Problem" if any(k in f for k in SEVERE) else "Review"


def _dr_table(d, c):
    """The sample-results table of one compound (TraceFinder-like columns)."""
    excl = S.get("qb_excl", set())
    t = pd.DataFrame({"Status": [_status(fl, (f, c) in excl, k) for f, fl, k in zip(d["File"], d["Flags"], d["Type"])],
                      "Sample type": d["Type"].values, "Filename": d["File"].values,
                      "Sample name": d["Sample name"].values,
                      "Excluded": [(f, c) in excl for f in d["File"]],
                      "Area": d["Area"].values, "Response": d["Response"].values, "Actual RT": d["RT"].values,
                      "Level": [_txt(v) for v in d["Level"]] if "Level" in d else "", "Nominal": d["Nominal"].values,
                      "Calculated": d["Calculated"].values,
                      "%Diff": (d["Accuracy %"] - 100).values if "Accuracy %" in d else np.nan,
                      "Concentration": d["Concentration"].values, "S/N": d["S/N"].values if "S/N" in d else np.nan,
                      "Confirm": d["Confirm"].values if "Confirm" in d else "",
                      "Ion ratio": d.get("Ion ratio", np.nan), "Flags": d["Flags"].values})
    # %CV of the replicate injections at the same level (standards and QCs)
    lv = d["Level"].astype("string").fillna("") if "Level" in d else pd.Series("", index=d.index)
    key = d["Type"].astype("string").fillna("") + "|" + lv
    with np.errstate(all="ignore"):
        cv = d.groupby(key, dropna=False)["Response"].transform(
            lambda v: 100 * v.std(ddof=1) / v.mean() if len(v) > 1 and v.mean() > 0 else np.nan)
    for col in ("Detection status", "Trace points", "Points in RT window", "Maximum XIC intensity", "Signal scans"):
        if col in d:
            t[col] = d[col].to_numpy()
    if "Result status" in d:
        unavailable = d["Result status"].isin(["Unavailable", "Excluded standard"])
        t.loc[unavailable, "Status"] = d.loc[unavailable, "Result status"]
    t.insert(9, "%CV", np.where(d["Type"].isin(["Standard", "QC"]), cv.values, np.nan))
    if "Before blank" in d:
        k = list(t.columns).index("Calculated")
        t.insert(k, "Before blank", d["Before blank"].values)
        if "Blank subtracted" in d:
            t.insert(k + 2, "Blank subtracted", d["Blank subtracted"].values)
    for col in ("Blank correction status", "IS used", "IS response", "Concentration units", "Review decision", "Integration baseline", "Integration used", "Integration status"):
        if col in d:
            t[col] = d[col].to_numpy()
    return t



REVIEW_COLUMNS = {
    "Essential": ["Sample name", "Status", "Review decision", "Concentration", "Concentration units", "Area", "Response", "Actual RT", "Flags"],
    "Calibration": ["Sample name", "Sample type", "Level", "Excluded", "Nominal", "Calculated", "%Diff", "%CV", "Flags"],
    "Peak and IS": ["Sample name", "Status", "Integration baseline", "Integration used", "Integration status", "Area", "Response", "Actual RT", "S/N", "ISTD", "IS used", "IS response", "Confirm", "Ion ratio", "Flags"],
    "Blank correction": ["Sample name", "Status", "Concentration units", "Before blank", "Blank subtracted", "Calculated", "Concentration", "Blank correction status", "Flags"],
}


def _review_columns(table, view):
    """Hide columns without discarding editor data or injection identity."""
    columns = list(table.columns)
    if view == "All columns":
        return columns
    wanted = REVIEW_COLUMNS.get(view, REVIEW_COLUMNS["Essential"])
    if table["Sample name"].duplicated().any():
        wanted = ["Filename", *wanted]
    return [c for c in ["▶", *wanted] if c in columns]


def _dr_peak_fig(c, f, row, mz, kind="quant", title_extra="", h=300, view="Full run", expected_rt=np.nan, window=.3):
    """One window: the trace, the integrated area shaded, apex line and RT / area / height labels."""
    x = S["qb_xics"].get(f, {})
    rt, y = x.get((c, kind), (np.array([]), np.array([])))
    rt,y=np.asarray(rt,float),np.asarray(y,float)
    from jilfema.ms.quant_review import peak_view_range
    limits=peak_view_range(rt,row,expected_rt,window) if view=='Peak zoom' else None
    mask=(rt>=limits[0])&(rt<=limits[1]) if limits else np.ones(len(rt),bool)
    fig = go.Figure()
    fig.add_scatter(x=rt[mask], y=y[mask], mode="lines+markers" if mask.sum()<=60 else "lines",marker=dict(size=3),line=dict(color="#222", width=1.2), name=kind,
                    hovertemplate="RT %{x:.3f}<br>%{y:.4g}<extra></extra>")
    label = ""
    if row is not None and row.get("Found") and np.isfinite(row.get("Start", np.nan)) and len(rt):
        m = (rt >= row["Start"]) & (rt <= row["End"])
        if m.any():
            from jilfema.ms.peak_display import add_integration
            profile = add_integration(fig, rt, y, row, model=Q.PEAK_MODELS[0] if kind != "quant" else None)
            k = int(np.argmax(y[m]))
            apex, height = float(rt[m][k]), float(y[m][k])
            area = profile['area'] if kind != "quant" and profile else float(row["Area"])
            if kind == "quant":
                apex = float(row.get("RT", apex))
                height = float(row.get("Height", height))
            fig.add_vline(x=apex, line_color="#08766e", line_width=1.5)
            label = f"Apex {apex:.3f} min · Area {area:.5g} intensity × s · Height {height:.5g}"
            if profile:
                label += " · " + profile["label"]
    mass_label = f"m/z {mz:.6f}" if np.isfinite(mz) else "Stored transition"
    fig.update_layout(title=dict(text=mass_label + title_extra, font=dict(size=13)),
                      meta={"integration": label}, height=h, margin=dict(l=45, r=14, t=42, b=35), showlegend=False,
                      xaxis_title="Retention time (min)", yaxis_title="Intensity", dragmode="select",
                      yaxis=dict(exponentformat="E"))
    if limits:fig.update_xaxes(range=list(limits))
    return fig


REASONS = ["Baseline set incorrectly", "Peak split / shoulder", "Wrong peak chosen", "Interference / co-elution",
           "Tailing or fronting", "Noise / low signal", "Other"]


def _audit(action, f, c, bounds=None):
    """Record a manual-integration change (time, injection, compound, boundaries, reason) when switched on."""
    if not S.get("qb_audit_on", True):
        return
    import datetime as dt
    reason = S.get("qb_int_reason", REASONS[0])
    note = S.get("qb_int_note", "")
    S.setdefault("qb_int_audit", []).append({
        "Time": dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S"), "Injection": f, "Compound": c, "Action": action,
        "Start": None if bounds is None else round(float(bounds[0]), 4),
        "End": None if bounds is None else round(float(bounds[1]), 4),
        "Reason": reason if action != "automatic" else "", "Note": note if action != "automatic" else ""})
    from jilfema import activity
    activity.log("Manual integration" if action != "automatic" else "Automatic integration",
                 f"{c} in {f}" + (f": {bounds[0]:.3f}–{bounds[1]:.3f} min ({reason}{'; ' + note if note else ''})"
                                  if bounds is not None else ""))


def _reintegrate(key, f, c):
    """Callback: a box dragged over the quan peak sets new peak boundaries (manual integration)."""
    def cb():
        try:
            box = S[key]["selection"]["box"]
        except (KeyError, TypeError):
            return
        if box:
            xs = box[0].get("x", [])
            if len(xs) == 2 and xs[1] != xs[0]:
                S.setdefault("qb_override", {})[(f, c)] = (float(min(xs)), float(max(xs)))
                _audit("manual (dragged)", f, c, S["qb_override"][(f, c)])
    return cb


def _integration_box(c, f, row, d):
    """Auto or manual integration of this peak, and the same for all injections of the compound."""
    ov = S.setdefault("qb_override", {})
    manual = (f, c) in ov
    mode = st.radio("Integration", ["Auto", "Manual"], index=int(manual), horizontal=True,
                    key=f"qb_dr_mode_{c}_{f}_{int(manual)}",
                    help="Auto: boundaries found by the batch settings (baseline, peak model, which peak — section "
                         "4). Manual: your own start and end, by dragging a box over the peak or typing them.")
    if mode == "Auto" and manual:
        ov.pop((f, c))
        _audit("automatic", f, c)
        st.rerun()
    if mode == "Manual" and S.get("qb_audit_on", True):
        rc = st.columns([1, 1])
        S["qb_int_reason"] = rc[0].selectbox("Reason", REASONS, index=REASONS.index(S.get("qb_int_reason", REASONS[0]))
                                             if S.get("qb_int_reason") in REASONS else 0, key=f"qb_int_reason_{c}_{f}",
                                             help="Recorded with every manual integration")
        S["qb_int_note"] = rc[1].text_input("Note (optional)", S.get("qb_int_note", ""), key=f"qb_int_note_{c}_{f}")
    if mode == "Manual":
        s0 = float(row["Start"]) if row and np.isfinite(row.get("Start", np.nan)) else 0.0
        e0 = float(row["End"]) if row and np.isfinite(row.get("End", np.nan)) else 0.0
        cc = st.columns([1, 1, 1])
        a = cc[0].number_input("Start (min)", value=s0, step=0.005, format="%.3f", key=f"qb_dr_s_{c}_{f}_{s0:.4f}")
        b = cc[1].number_input("End (min)", value=e0, step=0.005, format="%.3f", key=f"qb_dr_e_{c}_{f}_{e0:.4f}")
        if responsive(cc[2].button, "Integrate", key=f"qb_dr_go_{c}_{f}", stretch=True, disabled=b <= a):
            ov[(f, c)] = (a, b)
            _audit("manual (typed)", f, c, (a, b))
            st.rerun()
        if not manual:
            st.caption("…or drag a box across the peak above.")
    x = S["qb_xics"].get(f, {}).get((c, "quant"))
    if x is not None and len(x[0]) > 5:
        rt, y = np.asarray(x[0], float), np.asarray(x[1], float)
        ys = Q._smooth(y, 5)
        cand = [i for i in range(1, len(ys) - 1) if ys[i] >= ys[i - 1] and ys[i] > ys[i + 1]
                and ys[i] >= 0.05 * ys.max()]
        if len(cand) > 1:
            opts = [f"RT {rt[i]:.3f} — height {ys[i]:.3g}" for i in cand]
            cur = int(np.argmin([abs(rt[i] - row["RT"]) for i in cand])) if row and row.get("Found") else 0
            pick = st.selectbox(f"Detected peaks in the window ({len(cand)})", opts, index=cur,
                                key=f"qb_dr_pick_{c}_{f}_{cur}",
                                help="Choose another peak (e.g. an isomer): its boundaries are found automatically "
                                     "and kept as a manual integration.")
            k = opts.index(pick)
            if k != cur:
                p = Q.integrate(rt, y, rt[cand[k]], 0.02)
                if p["Found"]:
                    ov[(f, c)] = (p["Start"], p["End"])
                    _audit("manual (other peak chosen)", f, c, ov[(f, c)])
                    st.rerun()
    with st.popover("All injections of this compound"):
        if manual and st.button(f"📋 Use these boundaries ({ov[(f, c)][0]:.3f}–{ov[(f, c)][1]:.3f} min) for every "
                                f"injection of {c}", key=f"qb_dr_all_{c}"):
            for g in d["File"]:
                ov[(g, c)] = ov[(f, c)]
                _audit("manual (copied to all)", g, c, ov[(f, c)])
            st.rerun()
        n_man = sum(1 for (g, x) in ov if x == c)
        if st.button(f"🤖 Auto-integrate every injection of {c} ({n_man} manual now)", key=f"qb_dr_autoall_{c}",
                     disabled=not n_man):
            for k in [k for k in ov if k[1] == c]:
                ov.pop(k)
                _audit("automatic", k[0], c)
            st.rerun()
        if st.button(f"🤖 Auto-integrate everything ({len(ov)} manual peaks in the batch)", key=f"qb_dr_autoall__{c}",
                     disabled=not ov):
            for k in list(ov):
                _audit("automatic", k[0], k[1])
            ov.clear()
            st.rerun()
        st.caption("Manual integrations are marked ✋ and listed in the results (column Manual); they are saved with "
                   "the project.")


def _footer(row, mz):
    if row is None or not row.get("Found"):
        st.caption(f"m/z: {mz:.6f} · not found")
        return
    st.caption(f"m/z: {mz:.6f} · Apex RT: {row['RT']:.2f} · Left RT: {row['Start']:.2f} · Right RT: "
               f"{row['End']:.2f}" + (" · ✋ manual" if row.get("Manual") else ""))


def data_review(meth, cal, res, fits, analytes):
    """Data review in the style of a vendor quantitation browser: compound list (left), sample results (top, with
    status and the Excluded box), and the compound details below — quan peak, internal standard, confirming ion
    and calibration curve (4 windows) or quan peak and curve (2 windows). Choosing a row updates all windows; a box
    dragged across the quan peak re-integrates it."""
    mi = meth.set_index("Compound")
    bar = st.columns([3, 3, 1, 1])
    types = bar[0].multiselect("Show", ["Standard", "QC", "Blank", "Sample"], ["Standard", "QC", "Blank", "Sample"],
                               key="qb_dr_types")
    from jilfema.ms import review as R
    mode = bar[1].selectbox("Review filter", R.FILTERS, key="qb_dr_review_filter")
    subset = res[res["Type"].isin(types)]
    available = subset[R.mask(subset, mode)]
    bar[2].metric("Results", len(available))
    bar[3].metric("Need review", int(R.mask(subset, "Needs review").sum()))
    left, right = st.columns([1, 5])
    with left:
        comps = pd.DataFrame({"Compound": list(meth["Compound"]),
                              "RT": meth["RT (min)"].round(2).values,
                              "R²": [cal.set_index("Compound")["R²"].get(x, np.nan) if "R²" in cal else np.nan
                                     for x in meth["Compound"]]})
        if mode != "All results":
            comps = comps[comps["Compound"].isin(available["Compound"])]
        if comps.empty:
            st.info("No compounds match this review filter.")
            return
        st.markdown("**Compounds**")
        ev = st.dataframe(comps.style.format({"RT": "{:.2f}", "R²": "{:.4f}"}, na_rep=""), hide_index=True,
                          on_select="rerun", selection_mode="single-row", key="qb_dr_cmps", height=280)
        rows = ev.selection.rows if ev and ev.selection else []
        if rows and 0 <= rows[0] < len(comps):
            S["qb_dr_cmp"] = comps.iloc[rows[0]]["Compound"]
    c = S.get("qb_dr_cmp")
    if c not in set(comps["Compound"]):
        c = comps["Compound"].iloc[0]
    with left:
        with st.expander("Compound settings"):
            _role_box(c, meth)
    is_is = bool(mi.at[c, "Is internal standard"])
    d = available[available["Compound"] == c].reset_index(drop=True)
    if d.empty:
        right.info("No injections of these types.")
        return
    sel = S.get("qb_dr_file")
    if sel not in set(d["File"]):
        stds = d.loc[d["Type"] == "Standard", "File"]
        sel = stds.iloc[0] if len(stds) else d["File"].iloc[0]
    with right:
        st.markdown(f"**Sample results — {c}**" + (" (internal standard)" if is_is else ""))
        t = _dr_table(d, c)
        t.insert(0, "▶", t["Filename"] == sel)
        ver = S.get("qb_dr_ver", 0)
        is_opts = ["(compound list)", Q.NO_IS] + list(mi.index[mi["Is internal standard"]])
        ov_now = {(f_, c_): k_ for f_, c_, k_ in (S.get("qb_is_ov") if S.get("qb_is_ov") is not None else
                                                 pd.DataFrame(columns=["File", "Compound", "Internal standard"]))
                  [["File", "Compound", "Internal standard"]].itertuples(index=False)}
        t.insert(4, "ISTD", [ov_now.get((f_, c), "(compound list)") for f_ in t["Filename"]] if not is_is
                 else [""] * len(t))
        controls = st.columns([2, 1])
        view = controls[0].selectbox("Table view", [*REVIEW_COLUMNS, "All columns", "Custom"], key="qb_dr_table_view")
        visible = _review_columns(t, view)
        if view == "Custom":
            with st.popover("Choose columns"):
                optional = [name for name in t if name != "▶"]
                saved = S.get("qb_dr_custom_columns", REVIEW_COLUMNS["Essential"])
                S["qb_dr_custom_columns"] = [name for name in saved if name in optional]
                visible = ["▶", *st.multiselect("Visible columns", optional, key="qb_dr_custom_columns")]
        height = controls[1].selectbox("Table height", ["Compact", "Expanded"], key="qb_dr_table_height")
        units = str(mi.at[c, "Concentration units"]) if "Concentration units" in mi else ""
        st.caption(f"Selected injection: {sel} · {len(t)} results · concentration units: {units or 'Unspecified'}. Table views change the display only.")
        st.caption("Status describes processing flags. Review decision records a person’s review; it is not batch approval.")
        ed = st.data_editor(
            t, column_order=visible, hide_index=True, height=260 if height == "Compact" else 450, key=f"qb_dr_tab_{c}_{ver}",
            disabled=[x for x in t.columns if x not in ("▶", "Excluded", "Sample type", "Level")
                      + (() if is_is else ("ISTD",))],
            column_config={"▶": st.column_config.CheckboxColumn("▶", help="Show this injection below", width="small"),
                           "Sample type": st.column_config.SelectboxColumn(
                               options=Q.TYPES, required=True,
                               help="Standard (with its level), QC, Blank, Sample or Skip — the calibration is redone "
                                    "at once"),
                           "Level": st.column_config.TextColumn(help="Standards and QCs: the concentration"),
                           "ISTD": st.column_config.SelectboxColumn(
                               options=is_opts, help="Internal standard for this compound in this injection"),
                           "Excluded": st.column_config.CheckboxColumn(help="Leave this standard out of the curve"),
                           "Area": st.column_config.NumberColumn(format="%.8g", help="Baseline-corrected integrated intensity × seconds; not normalized to 100%."),
                           "Response": st.column_config.NumberColumn(format="%.8g", help="Accepted area or height, divided by the internal-standard response if assigned. Rejected detections contribute zero raw response."),
                           "Actual RT": st.column_config.NumberColumn(format="%.2f"),
                           "%CV": st.column_config.NumberColumn(format="%.2f"),
                           "Nominal": st.column_config.NumberColumn(format="%.4g"),
                           "Calculated": st.column_config.NumberColumn(format="%.4g"),
                           "Before blank": st.column_config.NumberColumn(format="%.4g", help="Calculated before the "
                                                                         "blank was subtracted"),
                           "Blank subtracted": st.column_config.NumberColumn(format="%.4g", help="Mean of the blanks"),
                           "%Diff": st.column_config.NumberColumn(format="%.2f"),
                           "Concentration": st.column_config.NumberColumn(format="%.4g"),
                           "Ion ratio": st.column_config.NumberColumn(format="%.3f"),
                           "S/N": st.column_config.NumberColumn(format="%.0f"),
                           "Confirm": st.column_config.TextColumn(help="✓ all confirming ions within their ratio "
                                                                         "window, ✗ at least one outside")})
        changed = False
        picked = [f for f, v, old in zip(ed["Filename"], ed["▶"], t["▶"]) if v and not old]
        if picked:
            S["qb_dr_file"], changed = picked[0], True
        stds = set(d.loc[d["Type"] == "Standard", "File"])
        new_ex = {f for f, v in zip(ed["Filename"], ed["Excluded"]) if v and f in stds}
        old_ex = {f for f in stds if (f, c) in S.get("qb_excl", set())}
        if new_ex != old_ex and not is_is:
            S["qb_excl"] = {(f, x) for f, x in S.get("qb_excl", set()) if x != c or f not in stds} | {(f, c) for f in new_ex}
            changed = True
        # sample type / level → sample list; ISTD → per-injection override table
        sl = S.get("qb_samples")
        if sl is not None:
            sl = sl.copy()
            for f_, ty, lv, ty0, lv0 in zip(ed["Filename"], ed["Sample type"], ed["Level"], t["Sample type"],
                                             t["Level"]):
                if ty != ty0 or _txt(lv) != _txt(lv0):
                    sl.loc[sl["File"] == f_, ["Type", "Level"]] = [ty, _txt(lv)]
                    changed = True
            if changed:
                S["qb_samples"] = sl
                S["qb_samples_ver"] = S.get("qb_samples_ver", 0) + 1
        if not is_is:
            new_ov = {f_: (k_ or "(compound list)") for f_, k_, k0 in zip(ed["Filename"], ed["ISTD"], t["ISTD"])
                      if (k_ or "(compound list)") != k0}
            if new_ov:
                ov = S.get("qb_is_ov")
                ov = ov if ov is not None else pd.DataFrame(columns=["File", "Compound", "Internal standard"])
                ov = ov[~((ov["Compound"] == c) & ov["File"].isin(list(new_ov)))]
                add = [{"File": f_, "Compound": c, "Internal standard": k_} for f_, k_ in new_ov.items()
                       if k_ != "(compound list)"]
                S["qb_is_ov"] = pd.concat([ov, pd.DataFrame(add)], ignore_index=True)
                S["qb_is_ov_ver"] = S.get("qb_is_ov_ver", 0) + 1
                changed = True
        if changed:
            S["qb_dr_ver"] = ver + 1
            st.rerun()
        files = list(d["File"])
        i = files.index(sel)
        nav = st.columns([1, 1, 6])
        if responsive(nav[0].button, "◀", key="qb_dr_prev", stretch=True, disabled=i == 0):
            S["qb_dr_file"], S["qb_dr_ver"] = files[i - 1], ver + 1
            st.rerun()
        if responsive(nav[1].button, "▶", key="qb_dr_next", stretch=True, disabled=i == len(files) - 1):
            S["qb_dr_file"], S["qb_dr_ver"] = files[i + 1], ver + 1
            st.rerun()
        nav[2].caption("No flags = no configured warnings; this is not analytical approval. Review / Problem: inspect Flags. "
                       "Tick the first column to show an injection; in Calibration view, use Excluded to drop a "
                       "standard from the curve.")
    row = _injection_row(res, c, sel)
    mz = float(mi.at[c, "m/z"]) if pd.notna(mi.at[c, "m/z"]) else float("nan")
    iu = row.get("IS used", "") if row else ""
    ctx = {"c": c, "sel": sel, "row": row, "mz": mz, "iu": iu, "mi": mi, "res": res, "fits": fits, "d": d,
           "is_is": is_is}
    target = mi.loc[c]
    half = Q.mass_half_width(mz, target.get('Tolerance (ppm)', 5), target.get('Tolerance (Da)', np.nan))
    st.caption(f"Acquisition: MS{target['MS level']:g} · function {target['Function'] if pd.notna(target['Function']) else 'any selected'} · {target['Polarity']} · m/z {mz:.6f} ± {half:.6g} Da ({half / mz * 1e6:.3g} ppm)")
    _windows_area(ctx)


# ------------------------------------------------------------------------------------------------ windows
WINDOWS = ["Quan peak", "Internal standard", "Confirming ions", "Ion overlay", "Calibration curve", "Spectrum"]
WIN_PRESETS = {"4 windows (quan · IS · confirming · curve)": ["Quan peak", "Internal standard", "Confirming ions",
                                                               "Calibration curve"],
               "2 windows (quan · curve)": ["Quan peak", "Calibration curve"],
               "All windows": WINDOWS,
               "Identification (quan · spectrum · confirming)": ["Quan peak", "Spectrum", "Confirming ions"],
               "Confirmation (quan · confirming · overlay)": ["Quan peak", "Confirming ions", "Ion overlay"]}
HEIGHTS = {"Small": 240, "Medium": 320, "Large": 440, "Extra large": 600}


def _win_state():
    """Window layout kept in the session: order, open / minimised / closed, width (1–4) and height."""
    st_ = S.get("qb_dr_wins")
    if not st_ or set(w["name"] for w in st_) != set(WINDOWS):
        preset = S.get("qb_dr_preset", "2 windows (quan · curve)")
        names = WIN_PRESETS.get(preset, WIN_PRESETS["2 windows (quan · curve)"])
        st_ = [{"name": n, "state": "open" if n in names else "closed",
                "width": 2 if len(names) == 2 else 1, "height": "Medium"} for n in WINDOWS]
        S["qb_dr_wins"] = st_
    return st_


def _quick_layout(name):
    S["qb_dr_preset"] = name
    _apply_preset()


def _apply_preset():
    names = WIN_PRESETS[S["qb_dr_preset"]]
    wins = _win_state()
    order = names + [w["name"] for w in wins if w["name"] not in names]
    by = {w["name"]: w for w in wins}
    two_panel = len(names) == 2
    S["qb_dr_wins"] = [{**by[n], "state": "open" if n in names else "closed",
                          "width": 2 if two_panel else 1, "height": "Large" if two_panel else "Medium"} for n in order]
    S[f"qb_dr_show_is_{S['qb_dr_preset']}"] = "Internal standard" in names
    for n in order:
        S[f"qb_dr_wd_{n}"] = 2 if two_panel else 1
        S[f"qb_dr_h_{n}"] = "Large" if two_panel else "Medium"


def _win_action(name, action):
    def cb():
        wins = _win_state()
        i = next(k for k, w in enumerate(wins) if w["name"] == name)
        w = wins[i]
        if action == "min":
            w["state"] = "min"
        elif action in ("restore", "open"):
            w["state"] = "open"
        elif action == "close":
            w["state"] = "closed"
        elif action == "wider":
            w["width"] = min(4, w["width"] + 1)
        elif action == "narrower":
            w["width"] = max(1, w["width"] - 1)
        elif action in ("left", "right"):
            opened = [k for k, x in enumerate(wins) if x["state"] == "open"]
            pos = opened.index(i)
            j = opened[pos - 1] if action == "left" and pos > 0 else opened[pos + 1] \
                if action == "right" and pos < len(opened) - 1 else None
            if j is not None:
                wins[i], wins[j] = wins[j], wins[i]
        elif action == "only":
            for x in wins:
                x["state"] = "open" if x["name"] == name else ("min" if x["state"] == "open" else x["state"])
            w["width"] = 4
        S["qb_dr_wins"] = wins
    return cb


def _windows_area(ctx):
    """The compound-detail windows: each can be moved, resized, minimised to the dock (top right, as a small live
    view) or closed; presets give the usual layouts."""
    wins = _win_state()
    quick = st.columns([1, 1, 3])
    presets = list(WIN_PRESETS)
    quick[0].button("Four review panels", key="qb_dr_four", on_click=_quick_layout, args=(presets[0],))
    quick[1].button("Peak + calibration", key="qb_dr_two", on_click=_quick_layout, args=(presets[1],))
    single = quick[2].toggle("One panel at a time", key="qb_one_panel")
    bar = st.columns([3, 2, 2, 2])
    bar[0].selectbox("Window layout", list(WIN_PRESETS), index=1, key="qb_dr_preset", on_change=_apply_preset)
    show_is = bar[1].toggle("Internal standard window", next(w for w in wins if w["name"] == "Internal standard")
                            ["state"] != "closed", key=f"qb_dr_show_is_{S.get('qb_dr_preset', '')}")
    isw = next(w for w in wins if w["name"] == "Internal standard")
    if show_is and isw["state"] == "closed":
        isw["state"] = "open"
    elif not show_is and isw["state"] != "closed":
        isw["state"] = "closed"
    bar[2].toggle("IS trace on the quan peak", False, key="qb_dr_is_overlay",
                  help="Draw the internal standard (scaled to the analyte) in the quan-peak window.")
    bar[3].toggle("Confirming ions on the quan peak", False, key="qb_dr_q_overlay")
    closed = [w["name"] for w in wins if w["state"] == "closed"]
    if closed:
        with st.popover(f"➕ Open a window ({len(closed)} closed)"):
            for n in closed:
                st.button(n, key=f"qb_dr_open_{n}", on_click=_win_action(n, "open"))
    opened = [w for w in wins if w["state"] == "open"]
    docked = [w for w in wins if w["state"] == "min"]
    st.markdown(f"**Compound details — {ctx['c']}** · {ctx['sel']}")
    if single:
        panel = st.selectbox("Show panel", WINDOWS, key="qb_selected_panel")
        with st.container(border=True):
            _draw_window(panel, ctx, 380, panel + "_single")
        return
    area, dock = st.columns([6, 1.2]) if docked else (st.container(), None)
    with area:
        row_w, rows, cur = 0, [], []
        for w in opened:  # wrap into rows of at most 4 width units
            if row_w + w["width"] > 4 and cur:
                rows.append(cur)
                cur, row_w = [], 0
            cur.append(w)
            row_w += w["width"]
        if cur:
            rows.append(cur)
        for r_ in rows:
            cols = st.columns([w["width"] for w in r_])
            for col, w in zip(cols, r_):
                with col.container(border=True):
                    _win_toolbar(w)
                    _draw_window(w["name"], ctx, HEIGHTS[w["height"]], f"{w['name']}_main")
        if not opened:
            st.info("All windows are minimised or closed: restore one from the dock or open one above.")
    if dock is not None:
        with dock:
            st.caption("Minimised")
            for w in docked:
                with st.container(border=True):
                    responsive(st.button, f"⬆ {w['name']}", key=f"qb_dr_restore_{w['name']}", stretch=True,
                              on_click=_win_action(w["name"], "restore"))
                    _draw_window(w["name"], ctx, 150, f"{w['name']}_dock", mini=True)


def _win_toolbar(w):
    n = w["name"]
    title, options = st.columns([4, 1])
    title.markdown(f"**{n}**")
    with options.popover("⋮", help="Move, resize, minimise or close this panel"):
        h = st.radio("Height", list(HEIGHTS), index=list(HEIGHTS).index(w["height"]), key=f"qb_dr_h_{n}")
        w["height"] = h
        w["width"] = st.slider("Width (of 4)", 1, 4, w["width"], key=f"qb_dr_wd_{n}")
        st.button("Move left", key=f"qb_dr_l_{n}", on_click=_win_action(n, "left"))
        st.button("Move right", key=f"qb_dr_r_{n}", on_click=_win_action(n, "right"))
        st.button("Resize width", key=f"qb_dr_w_{n}", on_click=_win_action(n, "wider" if w["width"] < 4 else "narrower"))
        st.button("Minimise", key=f"qb_dr_m_{n}", on_click=_win_action(n, "min"))
        st.button("Close panel", key=f"qb_dr_x_{n}", on_click=_win_action(n, "close"))
        st.button("Only this panel", key=f"qb_dr_only_{n}", on_click=_win_action(n, "only"))


def _draw_window(name, ctx, h, key, mini=False):
    c, sel, row, mz, iu, mi, res, fits, d = (ctx[k] for k in ("c", "sel", "row", "mz", "iu", "mi", "res", "fits", "d"))
    small = (lambda f: f.update_layout(height=h, margin=dict(l=10, r=5, t=20, b=10), title=None, xaxis_title=None,
                                       yaxis_title=None, showlegend=False, font=dict(size=8))) if mini else None
    if name == "Quan peak" and not mini and iu and iu in mi.index:
        what = st.radio("Show", [f"Analyte ({c})", f"Internal standard ({iu})"], horizontal=True,
                        key=f"qb_dr_show_{c}", label_visibility="collapsed")
        if what.startswith("Internal"):
            is_open = any(w["name"] == "Internal standard" and w["state"] == "open" for w in _win_state())
            if not is_open:
                _draw_window("Internal standard", ctx, h, key)
                return
            irow = _injection_row(res, iu, sel)
            imz = float(mi.at[iu, "m/z"]) if pd.notna(mi.at[iu, "m/z"]) else float("nan")
            show_fig(_dr_peak_fig(iu, sel, irow, imz, h=h), key=f"qb_dr_qis_{c}_{sel}", compact=True)
            _footer(irow, imz)
            st.caption("Integrate it in the *Internal standard* window (or close that window to do it here).")
            return
    if name == "Quan peak":
        view='Peak zoom' if mini else st.radio('Peak display',['Peak zoom','Full run'],horizontal=True,key=f'qb_quan_zoom_{key}_{c}')
        f = _dr_peak_fig(c, sel, row, mz, h=h,view=view,expected_rt=mi.at[c,'RT (min)'],window=mi.at[c,'RT window (min)'])
        _overlays(f, ctx)
        if mini:
            small(f)
            show_fig(f, key=f"qb_dr_{key}_{c}_{sel}", compact=True)
            return
        k = f"qb_dr_quan_{c}_{sel}"
        show_fig(f, key=k, compact=True, on_select=_reintegrate(k, sel, c), selection_mode=("box",))
        if f.layout.meta["integration"]:
            st.caption(f.layout.meta["integration"])
        st.caption("Drag a box across the peak to re-integrate it.")
        _footer(row, mz)
        from jilfema.ms.quant_review import peak_scan_support
        trace=S['qb_xics'].get(sel,{}).get((c,'quant'),(np.array([]),np.array([])))
        support=peak_scan_support(*trace,row)
        if support:
            st.caption(f"Scan times across integration: {support['Scans']} · with matching signal: {support['With signal']}")
            if support['With signal']<3:
                st.warning('Fewer than 3 signal-bearing scan times support this integration. This may be an isolated spike; review exact m/z, tolerance and acquisition function before treating it as a chromatographic peak.')
        _quan_tolerance_box(c,mi.loc[c],key)
        with st.expander('Peak diagnostics · small ZIP'):
            st.caption('Export this injection’s extracted traces, method, settings and result. The large raw data file is not included.')
            import hashlib,json
            from jilfema.ms import diagnostics as D
            processed=mi.loc[c].to_dict()
            requested=Q.prepare_method(S['qb_method']).set_index('Compound').loc[c].to_dict()
            settings={k:S.get(k) for k in SETTING_KEYS}
            signature=hashlib.sha256(json.dumps(D.clean([c,sel,processed,requested,row,settings,id(S['qb_xics'])]),sort_keys=True).encode()).hexdigest()
            if st.button('Prepare peak diagnostic ZIP',key=f'qb_diagnostic_{key}_{c}_{sel}'):
                try:S['qb_diagnostic_zip']=(signature,D.peak_zip(S['qb_xics'][sel],c,sel,processed,requested,row,settings))
                except (ValueError,KeyError) as exc:st.error(str(exc))
            saved=S.get('qb_diagnostic_zip')
            if saved and saved[0]==signature:
                st.download_button('Download peak diagnostics',saved[1],'peak_diagnostics.zip','application/zip',key=f'qb_diagnostic_dl_{key}_{c}_{sel}')
        if row and row.get("Found") and np.isfinite(row.get("RT", np.nan)):
            exp = mi.at[c, "RT (min)"]
            if not np.isfinite(exp) or abs(row["RT"] - exp) >= 0.005:
                if st.button(f"📌 Use RT {row['RT']:.3f} as the expected RT of {c}"
                             + (f" (now {exp:.3f})" if np.isfinite(exp) else ""), key=f"qb_dr_rtref_{c}_{sel}",
                             help="Follows column ageing / RT drift: the RT window is re-centred on this peak "
                                  "(within 0.5 min no files are read again)."):
                    _set_expected_rt(c, float(row["RT"]))
        _integration_box(c, sel, row, d)
    elif name == "Internal standard":
        if not iu or iu not in mi.index:
            st.info("No internal standard for this injection.")
            return
        irow = _injection_row(res, iu, sel)
        imz = float(mi.at[iu, "m/z"]) if pd.notna(mi.at[iu, "m/z"]) else float("nan")
        f = _dr_peak_fig(iu, sel, irow, imz, h=h)
        if mini:
            small(f)
            show_fig(f, key=f"qb_dr_{key}_{c}_{sel}", compact=True)
            return
        k = f"qb_dr_is_{key}_{c}_{sel}"
        show_fig(f, key=k, compact=True, on_select=_reintegrate(k, sel, iu), selection_mode=("box",))
        _footer(irow, imz)
        _integration_box(iu, sel, irow, res[res["Compound"] == iu])
    elif name == "Confirming ions":
        _confirming(ctx, h, key, mini)
    elif name == "Ion overlay":
        f = _ion_overlay(ctx, h)
        if f is None:
            st.info("No confirming ion for this compound.")
            return
        if mini:
            small(f)
        show_fig(f, key=f"qb_dr_{key}_{c}_{sel}", compact=True)
    elif name == "Spectrum":
        _spectrum_window(ctx, h, key, mini)
    elif name == "Calibration curve":
        if ctx["is_is"]:
            st.info("Internal standards have no calibration curve.")
            return
        fit = fits.get((c, iu), fits.get(c))
        f = calibration_fig(c, fit, res, is_used=iu, highlight=sel)
        if not mini:
            st.caption(f"{c} · Internal standard {iu}" if iu else f"{c} · External calibration")
        f.update_layout(title=None, height=h, margin=dict(l=45, r=10, t=18, b=40),
                        legend=dict(orientation="h", y=-0.32, yanchor="top", font=dict(size=10)))
        if mini:
            small(f)
            show_fig(f, key=f"qb_dr_{key}_{c}", compact=True)
            return
        show_fig(f, key=f"qb_dr_{key}_{c}", compact=True)
        with st.expander("Calibration settings & levels"):
            _curve_settings(c, res, iu)
            _levels_box(c, res)
        if fit is not None and fit.get("RF RSD %") is not None and np.isfinite(fit.get("RF RSD %", np.nan)):
            st.caption(f"RSD of the response factors {fit['RF RSD %']:.1f} % (US EPA 8000D: ≤ 20 %).")
        with st.expander("Compare weightings and models"):
            st.dataframe(_weighting_table(c, res, iu).round(4), hide_index=True)
            st.caption("Σ|%RE| = sum of the absolute back-calculation errors of the standards: the weighting with the "
                       "smallest value usually fits the whole range best (FDA/EMA bioanalytical practice). R² alone "
                       "favours the high standards.")


def _curve_settings(c, res, iu):
    """Model, weighting (1/x, 1/x², 1/y, 1/y² …) and origin of this compound's curve, right in the window."""
    pc = S.setdefault("qb_percmp", {}).get(c)
    cur = pc or (S.get("qb_model", Q.MODELS[0]), S.get("qb_weight", "1/x"), S.get("qb_origin", Q.ORIGINS[0]))
    cc = st.columns(3)
    mdl = cc[0].selectbox("Model", Q.MODELS, index=Q.MODELS.index(cur[0]) if cur[0] in Q.MODELS else 0,
                          key=f"qb_dr_cm_{c}_{cur}")
    wt = cc[1].selectbox("Weighting", Q.WEIGHTS, index=Q.WEIGHTS.index(cur[1]) if cur[1] in Q.WEIGHTS else 0,
                         key=f"qb_dr_cw_{c}_{cur}")
    org = cc[2].selectbox("Origin", Q.ORIGINS, index=Q.ORIGINS.index(cur[2]) if cur[2] in Q.ORIGINS else 0,
                          key=f"qb_dr_co_{c}_{cur}")
    if (mdl, wt, org) != tuple(cur):
        S["qb_percmp"][c] = (mdl, wt, org)
        st.rerun()
    b = st.columns(2)
    if pc and b[0].button("↩️ Batch setting", key=f"qb_dr_cb_{c}", help="Use the batch settings for this compound"):
        S["qb_percmp"].pop(c, None)
        st.rerun()
    if b[1].button("Apply to all compounds", key=f"qb_dr_call_{c}"):
        S["qb_model"], S["qb_weight"], S["qb_origin"] = mdl, wt, org
        S["qb_percmp"] = {}
        st.rerun()


def _levels_box(c, res):
    """Which calibration levels make the curve (e.g. 7 of 11, down to 1); single injections via *Excluded*."""
    std = res[(res["Compound"] == c) & (res["Type"] == "Standard") & res["Nominal"].notna()]
    if std.empty:
        return
    excl = S.setdefault("qb_excl", set())
    levels = sorted(std["Nominal"].unique())
    used_now = [v for v in levels if any((f, c) not in excl for f in std.loc[std["Nominal"] == v, "File"])]
    lab = {v: f"{v:g}" for v in levels}
    keep = st.multiselect(f"Levels in the curve ({len(used_now)} of {len(levels)})", levels, used_now,
                          format_func=lab.get, key=f"qb_dr_lv_{c}_{len(excl)}",
                          help="Untick a level to leave all its injections out (1 level = single-point calibration "
                               "through the origin, 2 = straight line). Single injections: the Excluded column.")
    if set(keep) != set(used_now):
        drop = {f for f, v in zip(std["File"], std["Nominal"]) if v not in keep}
        back = {f for f, v in zip(std["File"], std["Nominal"]) if v in keep and v not in used_now}
        S["qb_excl"] = (excl - {(f, c) for f in back}) | {(f, c) for f in drop}
        S["qb_dr_ver"] = S.get("qb_dr_ver", 0) + 1
        st.rerun()
    n = int(sum((f, c) not in excl for f in std["File"]))
    if len(keep) == 1:
        st.caption(f"Single-point calibration ({n} injection(s) of {lab[keep[0]]}) through the origin.")


def _weighting_table(c, res, iu):
    """R², Σ|%RE| and the worst standard for every model × weighting of one compound."""
    d = res[(res["Compound"] == c) & (res["Type"] == "Standard") & res["Found"] & res["Nominal"].notna()]
    if iu is not None and "IS used" in d:
        d = d[d["IS used"] == iu]
    excl = S.get("qb_excl", set())
    d = d.loc[~d["File"].map(lambda f: (f, c) in excl).astype(bool)]
    rows = []
    x, y = d["Nominal"].to_numpy(float), d["Response"].to_numpy(float)
    for m in Q.MODELS:
        for w in (Q.WEIGHTS if m in ("Linear", "Quadratic") else ["None"]):
            fit = Q.fit_curve(x, y, m, w, S.get("qb_origin", Q.ORIGINS[0]))
            if fit is None:
                continue
            re_ = (Q.inverse(fit, y) / x - 1) * 100
            rows.append({"Model": m, "Weighting": w, "R²": fit["R²"], "Σ|%RE|": float(np.nansum(np.abs(re_))),
                         "Worst standard (%RE)": float(re_[np.nanargmax(np.abs(re_))]) if np.isfinite(re_).any()
                         else np.nan})
    t = pd.DataFrame(rows)
    if len(t):
        fitted = t["Model"] != "Point to point"  # passes through every level: no back-calculation error by design
        best = t.loc[fitted, "Σ|%RE|"].min() if fitted.any() else np.nan
        t["Best"] = np.where(fitted & (t["Σ|%RE|"] == best), "⭐", "")
    return t


def _run_for(f):
    """The raw data of one injection (for spectra): from the loaded runs, or read from its file (last 2 kept)."""
    src = S.get("qb_sources")
    if isinstance(src, dict):
        return src.get(f)
    if isinstance(src, (list, tuple)):
        path = next((p for p in src if os.path.basename(str(p).rstrip("/\\")) == f), None)
        if path is None:
            return None
        cache = S.setdefault("_qb_runcache", {})
        if f not in cache:
            from jilfema.ms import io as msio
            cache[f] = msio.read_any(path, name=f)
            while len(cache) > 2:
                cache.pop(next(iter(cache)))
        return cache[f]
    return None


def _spectrum_window(ctx, h, key, mini):
    """MS1 spectrum at the peak apex (target and confirming ions marked) and the MS/MS scan of the precursor, with a
    library match when spectral libraries are installed."""
    c, sel, row, mi = ctx["c"], ctx["sel"], ctx["row"], ctx["mi"]
    if not row or not row.get("Found"):
        st.info("No peak in this injection.")
        return
    try:
        run = _run_for(sel)
    except Exception as e:  # noqa: BLE001
        st.info(f"The raw data could not be read: {e}")
        return
    if run is None:
        st.info("Spectra need the raw data (a reopened project keeps the traces only): choose the files again.")
        return
    from jilfema.ms.inspection import apex_scan_candidates
    from jilfema.ms.display import points
    ms1, ms2, precursor = apex_scan_candidates(run, mi.loc[c], row['RT'])
    if not ms1:
        st.info("No matching MS1 survey scans; use Peak explorer to review acquisition roles and MS/MS-only data.")
        return
    sp = min(ms1,key=lambda item:abs(item.rt-row['RT']))
    zoom = True if mini else st.toggle("Zoom around the ion (−5 … +10 m/z)", True, key=f"qb_dr_spz_{c}")
    m_, it_, removed = points(sp)
    if removed:st.caption(f"{removed} invalid points excluded from display; source arrays are unchanged.")
    if zoom and np.isfinite(precursor):
        k = (m_ >= precursor - 5) & (m_ <= precursor + 10)
        m_, it_ = m_[k], it_[k]
    fig = go.Figure(go.Bar(x=m_, y=it_, width=max((m_.max() - m_.min()) / 400, 0.01) if len(m_) else 0.05,
                           marker_color="#333", hovertemplate="m/z %{x:.6f}<br>%{y:.4g}<extra></extra>"))
    for q, col in [(precursor, "#d1495b")] + [(v, "#e9a03b") for v in _qual_mzs(mi, c)]:
        if np.isfinite(q):
            fig.add_vline(x=q, line_color=col, line_dash="dot", line_width=1)
    top = np.argsort(it_)[::-1][:6] if len(it_) else []
    for t in top:
        fig.add_annotation(x=m_[t], y=it_[t], text=f"{m_[t]:.4f}", showarrow=False, yshift=8, font=dict(size=9))
    fig.update_layout(height=h if not mini else 150, margin=dict(l=45, r=10, t=35, b=35), bargap=0,
                      title=dict(text=f"MS1 at {sp.rt:.2f} min (apex)" if not mini else None, font=dict(size=12)),
                      xaxis_title=None if mini else "m/z", yaxis_title=None if mini else "Intensity", showlegend=False)
    show_fig(fig, key=f"qb_dr_{key}_ms1_{c}_{sel}", compact=True)
    if mini:
        return
    if not ms2:
        st.caption("No matching isolated MS/MS near the apex. For unisolated MSE/DIA, review function roles and coelution in Peak explorer.")
        return
    s2 = min(ms2, key=lambda scan: abs(scan.rt-row["RT"]))
    st.caption("Nearest matching acquisition near the apex; co-isolation/coelution and library score do not establish identity.")
    product_mz,product_intensity,_=points(s2)
    f2 = go.Figure(go.Bar(x=product_mz, y=product_intensity, width=0.4, marker_color="#1f6f8b",hovertemplate="m/z %{x:.6f}<br>%{y:.4g}<extra></extra>"))
    f2.update_layout(height=max(200, h - 80), margin=dict(l=45, r=10, t=35, b=35), bargap=0, showlegend=False,
                     title=dict(text=f"MS/MS of {precursor:.6f} at {s2.rt:.2f} min", font=dict(size=12)),
                     xaxis_title="m/z")
    show_fig(f2, key=f"qb_dr_{key}_ms2_{c}_{sel}", compact=True)
    from jilfema.ms import library as mslib
    libs = list(mslib.installed())
    if libs:
        try:
            hits = mslib.search([mslib.Library(n) for n in libs], np.asarray(s2.mz), np.asarray(s2.intensity),
                                float(precursor), top=3)
            if len(hits):
                h0 = hits.iloc[0]
                st.caption(f"Library: **{h0['Name']}** ({h0['Library']}), score {h0['Score']:.2f}" +
                           ("" if str(h0["Name"]).lower() == c.lower() else " — not the target name"))
        except Exception:  # noqa: BLE001 - the match is extra information
            pass
    else:
        st.caption("Install a spectral library (📚 Spectral library search) to match this spectrum.")


def _overlays(f, ctx):
    """Optional IS and confirming-ion traces drawn in the quan-peak window, scaled to the quantifier."""
    c, sel, iu = ctx["c"], ctx["sel"], ctx["iu"]
    x = S["qb_xics"].get(sel, {})
    qt, qy = x.get((c, "quant"), (np.array([]), np.array([])))
    visible=np.asarray(f.data[0].y,float) if len(f.data) else np.asarray(qy,float)
    top = float(np.max(visible)) if len(visible) and np.max(visible)>0 else 1.0
    limits=f.layout.xaxis.range
    def shown(t,y):
        t,y=np.asarray(t,float),np.asarray(y,float)
        keep=(t>=limits[0])&(t<=limits[1]) if limits else np.ones(len(t),bool)
        return t[keep],y[keep]
    if S.get("qb_dr_is_overlay") and iu and (iu, "quant") in x:
        t, y = shown(*x[(iu, "quant")])
        if len(y) and np.max(y) > 0:
            f.add_scatter(x=t, y=np.asarray(y) / np.max(y) * top, mode="lines", name=f"{iu} (scaled)",
                          line=dict(color="#2a9d8f", dash="dash", width=1))
    if S.get("qb_dr_q_overlay"):
        for k, kind in enumerate(Q.qualifier_kinds(x, c)):
            t, y = shown(*x[(c, kind)])
            f.add_scatter(x=t, y=y, mode="lines", name=kind, line=dict(width=1, dash="dot"),
                          line_color=["#d1495b", "#e9a03b", "#6d597a", "#3d5a80"][k % 4])


def _qual_mzs(mi, c):
    r = mi.loc[c]
    primary = r.get("Qualifier Q3 (MRM)", np.nan)
    if pd.isna(primary):
        primary = r.get("Qualifier m/z", np.nan)
    out = [primary] if pd.notna(primary) else []
    return out + [v for _, v in Q.extra_qualifiers(r)]


def _confirming(ctx, h, key, mini):
    """One small chart per confirming ion with its ratio to the quantifier and the accepted window."""
    c, sel, row, mi = ctx["c"], ctx["sel"], ctx["row"], ctx["mi"]
    x = S["qb_xics"].get(sel, {})
    kinds = Q.qualifier_kinds(x, c)
    if not kinds:
        st.info("No confirming ion for this compound. Add a *Qualifier m/z* (and more in *More qualifier m/z*, "
                "separated by ;) in the compound list and process the batch again.")
        return
    mzs = _qual_mzs(mi, c)
    tol = float(S.get("qb_irtol", 30.0))
    label = {k: f"Ion {i + 1}: m/z {mzs[i]:.4f}" if i < len(mzs) else k for i, k in enumerate(kinds)}
    show = st.multiselect("Ions", kinds, kinds, key=f"qb_dr_qsel_{c}", label_visibility="collapsed",
                          format_func=label.get) if len(kinds) > 1 and not mini else kinds
    cols = st.columns(max(1, len(show))) if not mini else [st.container()]
    for k, kind in enumerate(show):
        idx = kinds.index(kind)
        qmz = mzs[idx] if idx < len(mzs) else float("nan")
        col_name = "Ion ratio" if kind == "qual" else f"Ion ratio {kind[4:]}"
        ref = row.get(col_name + " ref", np.nan) if row else np.nan
        val = row.get(col_name, np.nan) if row else np.nan
        ok = np.isfinite(val) and np.isfinite(ref) and ref > 0 and abs(val / ref - 1) * 100 <= tol
        q1 = mi.loc[c].get("Q1 (MRM/SIR)", np.nan)
        ion = (f"{q1:g} → {qmz:g}" if np.isfinite(q1) else f"m/z {qmz:.4f}") if np.isfinite(qmz) else "Qualifier"
        with cols[k] if not mini else cols[0]:
            f = _dr_peak_fig(c, sel, row, qmz, kind=kind, h=h if not mini else 150)
            f.update_layout(title_text=ion)
            if mini:
                f.update_layout(margin=dict(l=10, r=5, t=20, b=10), title=None, xaxis_title=None, yaxis_title=None,
                                font=dict(size=8))
                show_fig(f, key=f"qb_dr_{key}_{c}_{sel}_{kind}", compact=True)
                break
            show_fig(f, key=f"qb_dr_{key}_{c}_{sel}_{kind}", compact=True)
            if np.isfinite(val) and np.isfinite(ref) and ref > 0:
                st.caption(f"{'Pass' if ok else 'Review'} · {ion} · {100 * val:.2f} % (expected "
                           f"{100 * ref * (1 - tol / 100):.2f}–{100 * ref * (1 + tol / 100):.2f} %)")
            else:
                st.caption(f"{ion} · Reference or qualifier unavailable")


def _ion_overlay(ctx, h):
    """Quantifier and confirming ions in one chart, as % of the quantifier apex (ion overlay)."""
    c, sel, row = ctx["c"], ctx["sel"], ctx["row"]
    x = S["qb_xics"].get(sel, {})
    kinds = Q.qualifier_kinds(x, c)
    if not kinds:
        return None
    qt, qy = x.get((c, "quant"), (np.array([]), np.array([])))
    top = float(np.max(qy)) if len(qy) and np.max(qy) > 0 else 1.0
    f = go.Figure()
    f.add_scatter(x=qt, y=np.asarray(qy) / top * 100, mode="lines", name="Quantifier", fill="tozeroy",
                  line=dict(color="#333", width=1.2), fillcolor="rgba(120,120,120,0.35)")
    colours = ["#d1495b", "#e9a03b", "#6d597a", "#3d5a80", "#2a9d8f"]
    for k, kind in enumerate(kinds):
        t, y = x[(c, kind)]
        f.add_scatter(x=t, y=np.asarray(y) / top * 100, mode="lines", name=kind, fill="tozeroy",
                      line=dict(color=colours[k % 5], width=1), opacity=0.7)
    if row and row.get("Found"):
        f.add_vline(x=row["RT"], line_color="#d1495b", line_width=1)
    f.update_layout(height=h, margin=dict(l=45, r=10, t=35, b=35), yaxis_title="Relative intensity (%)",
                    xaxis_title="RT (min)", title=dict(text=f"{sel}  {c}", font=dict(size=12)),
                    legend=dict(orientation="h", y=-0.2))
    return f


def workspace(meth, cal, res, fits, analytes):
    """Several windows at once (sample list, analyte peak, internal-standard peak, calibration curve, details …),
    all following the same compound and injection; ◀ ▶ step through the injections."""
    if not analytes:
        st.info("No analytes.")
        return
    top = st.columns([2, 3, 1, 1, 1])
    c = top[0].selectbox("Compound", analytes, key="qb_ws_cmp")
    panels = top[1].multiselect("Windows", PANELS, PANELS[:5], key="qb_ws_panels")
    ncol = top[2].selectbox("Columns", [1, 2, 3], index=1, key="qb_ws_ncol")
    d = res[res["Compound"] == c].reset_index(drop=True)
    files = list(d["File"])
    cur = S.get("qb_ws_file")
    if cur not in files:
        first = d.loc[d["Type"] == "Sample", "File"]
        cur = first.iloc[0] if len(first) else files[0]
    i = files.index(cur)
    if responsive(top[3].button, "◀", key="qb_ws_prev", help="Previous injection", stretch=True) and i > 0:
        cur = files[i - 1]
    if responsive(top[4].button, "▶", key="qb_ws_next", help="Next injection", stretch=True) and i < len(files) - 1:
        cur = files[i + 1]
    S["qb_ws_file"] = cur
    row = _injection_row(res, c, cur)
    is_used = row.get("IS used", "") if row else ""
    st.caption(f"**{c}** in **{row['Sample name'] if row else cur}** ({row['Type'] if row else ''}) — "
               f"internal standard: {is_used or 'none'} · injection {files.index(cur) + 1} of {len(files)}")
    def spectrum_at_peak():
        rt=row.get('RT',np.nan) if row else np.nan
        if not np.isfinite(rt):st.info('A detected retention time is needed.');return
        _spectrum_window({'c':c,'sel':cur,'row':row,'mz':float(meth.set_index('Compound').loc[c,'m/z']),'mi':meth.set_index('Compound')},330,'qb_ws_spectrum',False)
    draw = {"Spectrum at peak": spectrum_at_peak, "Sample list": lambda: _ws_sample_list(d, c),
            "Analyte peak": lambda: show_fig(_small(peak_fig(c, cur, row, meth)), key="qb_ws_peak"),
            "Internal standard peak": lambda: _ws_is_peak(res, meth, is_used, cur),
            "Calibration curve": lambda: show_fig(_small(calibration_fig(c, fits.get((c, is_used), fits.get(c)), res,
                                                                          is_used=is_used, highlight=cur)),
                                                  key="qb_ws_cal"),
            "Result details": lambda: _ws_details(row),
            "Compounds in this injection": lambda: _ws_compounds(res, cur, meth),
            "Qualifier ion": lambda: _ws_qualifier(c, cur, row),
            "Internal standard stability": lambda: _ws_is_trend(res, meth, is_used, cur)}
    for k in range(0, len(panels), ncol):
        cols = st.columns(ncol)
        for col, name in zip(cols, panels[k:k + ncol]):
            with col.container(border=True):
                st.markdown(f"**{name}**")
                draw[name]()


def _small(fig, h=330):
    fig.update_layout(height=h, margin=dict(l=40, r=10, t=55, b=40))
    return fig


def _ws_sample_list(d, c):
    show = d[["Sample name", "Type", "Concentration", "Accuracy %", "Flags"]]
    ev = st.dataframe(_flag_style(show).format(precision=3, na_rep=""), hide_index=True, on_select="rerun",
                      selection_mode="single-row", key=f"qb_ws_list_{c}", height=300)
    rows = ev.selection.rows if ev and ev.selection else []
    if rows and d.loc[rows[0], "File"] != S.get("qb_ws_file"):
        S["qb_ws_file"] = d.loc[rows[0], "File"]
        st.rerun()


def _ws_is_peak(res, meth, is_used, f):
    if not is_used:
        st.info("This injection is quantified without an internal standard.")
        return
    show_fig(_small(peak_fig(is_used, f, _injection_row(res, is_used, f), meth)), key="qb_ws_is")


def _ws_details(row):
    if not row:
        st.info("No result.")
        return
    c1, c2 = st.columns(2)
    conc = row.get("Concentration", np.nan)
    c1.metric("Concentration", f"{conc:.4g}" if np.isfinite(conc) else "—",
              help="Calculated × dilution factor")
    acc = row.get("Accuracy %", np.nan)
    c2.metric("Accuracy", f"{acc:.1f} %" if np.isfinite(acc) else "—")
    keys = ["RT", "Area", "Height", "S/N", "Raw response", "IS used", "IS response", "Response", "Nominal",
            "Calculated", "Dilution factor", "Ion ratio", "Manual", "Flags"]
    st.dataframe(pd.Series({k: row.get(k) for k in keys if k in row}, name="Value").astype(str), height=300)


def _ws_compounds(res, f, meth):
    d = res[(res["File"] == f) & ~res["Compound"].isin(meth.loc[meth["Is internal standard"], "Compound"])]
    ev = st.dataframe(_flag_style(d[["Compound", "Concentration", "Flags"]]).format(precision=3, na_rep=""),
                      hide_index=True, on_select="rerun", selection_mode="single-row", key="qb_ws_cmps", height=300)
    rows = ev.selection.rows if ev and ev.selection else []
    if rows:
        S["qb_ws_cmp"] = d.iloc[rows[0]]["Compound"]
        st.rerun()


def _ws_qualifier(c, f, row):
    x = S["qb_xics"].get(f, {})
    if (c, "qual") not in x:
        st.info("No qualifier ion for this compound (add a *Qualifier m/z* in the compound list).")
        return
    show_fig(_small(peak_fig(c, f, row, S.get("qb_meth_used")) if S.get("qb_meth_used") is not None else go.Figure()),
             key="qb_ws_qual")
    if row and np.isfinite(row.get("Ion ratio", np.nan)):
        st.caption(f"Ion ratio {row['Ion ratio']:.3f}")


def _ws_is_trend(res, meth, is_used, f):
    stab = Q.is_stability(res, meth)
    if not is_used or stab.empty:
        st.info("No internal standard.")
        return
    g = stab[stab["Compound"] == is_used]
    fig = go.Figure(go.Bar(x=g["Sample name"], y=g["% of standards"],
                           marker_color=["#ffb000" if x == f else TYPE_COLOURS.get(t, "#333")
                                         for x, t in zip(g["File"], g["Type"])]))
    fig.add_hrect(y0=50, y1=150, fillcolor="#2a9d8f", opacity=0.08, line_width=0)
    fig.update_layout(title=f"{is_used}: % of the standards", xaxis=dict(showticklabels=False))
    show_fig(_small(fig), key="qb_ws_istrend")
