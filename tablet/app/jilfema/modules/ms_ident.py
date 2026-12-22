"""MS identification: one page with a drop-down of functions (import & convert, viewer, formula tools)."""

import os

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from jilfema.common import download_df, show_fig
from jilfema.platform import IS_BROWSER
from jilfema.ms import chem
from jilfema.ms import acquisition as acq
from jilfema.ms import io as msio
from jilfema.ms import library as mslib
from jilfema.ms import library_review as libreview
from jilfema.ms import tools as mstools

FUNCTIONS = ["📂 Import & convert files", "🖥️ Chromatogram workspace (interactive)", "📈 Data viewer", "🔎 Peak explorer (click a peak)", "🧩 Fragments of a peak",
             "🧬 Transformation products & metabolites", "📚 Spectral library search",
             "🎯 MRM / SIR quantification", "📊 Quantitation batch (many samples & compounds)",
             "🧪 Non-target screening (many samples)", "⏱️ Retention-time prediction", "🧮 Formula calculator",
             "🔬 Mass defect & homologues", "🔍 Fragment & neutral-loss search (MassQL)",
             "🧬 Structure similarity & clustering", "📏 GC-MS retention index & SIM ions", "📋 Compound property table"]
FUNCTIONS.append("🌐 Find compounds online")
COMING = ""
# the tools in three steps of a usual workflow (simpler than one long list)
STEPS = {
    "1 · Open & look at the data": ["📂 Import & convert files", "🖥️ Chromatogram workspace (interactive)",
                                    "📈 Data viewer"],
    "2 · Quantify target compounds": ["📊 Quantitation batch (many samples & compounds)",
                                      "🎯 MRM / SIR quantification"],
    "3 · Identify unknowns & suspects": ["🧪 Non-target screening (many samples)", "🔎 Peak explorer (click a peak)",
                                         "🧩 Fragments of a peak", "📚 Spectral library search",
                                         "⏱️ Retention-time prediction", "🧮 Formula calculator",
                                         "🔍 Fragment & neutral-loss search (MassQL)",
                                         "🧬 Structure similarity & clustering", "📏 GC-MS retention index & SIM ions",
                                         "🔬 Mass defect & homologues", "🧬 Transformation products & metabolites",
                                         "📋 Compound property table"],
}
STEPS["3 · Identify unknowns & suspects"].append("🌐 Find compounds online")
TOOL_HELP = {
    "🌐 Find compounds online": "Search PubChem and save candidates for MS, suspect screening, transformation products and prediction.",
    "📂 Import & convert files": "Open mzML, mzXML, MGF, Waters .raw, Thermo .raw … and convert between formats.",
    "🖥️ Chromatogram workspace (interactive)": "TIC/BPC/EIC, hover for m/z, click a peak for its spectrum and "
                                               "fragments, overlay files, print EICs.",
    "📈 Data viewer": "Scans, spectra, functions and stored chromatograms of one file.",
    "📊 Quantitation batch (many samples & compounds)": "Standards, QCs and samples of a whole batch: calibration, "
                                                        "concentrations, internal standards, mass accuracy, peak "
                                                        "quality.",
    "🎯 MRM / SIR quantification": "Quick look at the MRM / SIR transitions of one file.",
    "🧪 Non-target screening (many samples)": "Features of many samples, alignment, blanks, statistics, "
                                              "annotation with scores, m/z recalibration.",
    "🔎 Peak explorer (click a peak)": "One peak: fragments, formula prediction and ranked candidate structures "
                                      "(databases, libraries, in-silico, predicted RT, PubChem).",
    "🧩 Fragments of a peak": "Fragment XICs and co-elution of one precursor.",
    "📚 Spectral library search": "MS/MS spectra against MassBank, MoNA, GNPS, NIST exports or your own library.",
    "⏱️ Retention-time prediction": "Train a model on your standards to predict retention times of candidates.",
    "🧮 Formula calculator": "Formula ↔ m/z, isotope patterns, mass differences.",
    "🔬 Mass defect & homologues": "Kendrick mass defect plots and homologous series (e.g. PFAS).",
    "🧬 Transformation products & metabolites": "Predicted transformation products and a suspect list of them.",
    "📋 Compound property table": "A list of compounds → ESI, use, CAS, formula, masses, solubility, pKa, speciation, "
                                  "log Kow, log D, quantifier / qualifier ions (with 2D structures) → Excel, Word, "
                                  "PDF, PNG.",
    "🔍 Fragment & neutral-loss search (MassQL)": "All scans with a diagnostic fragment, neutral loss, precursor "
                                                  "or isotope pattern (e.g. PFAS, glucuronides).",
    "🧬 Structure similarity & clustering": "Similar structures in a database and structural families of a list.",
    "📏 GC-MS retention index & SIM ions": "Kováts / van den Dool retention indices and SIM ions for GC-MS targets.",
}


def _step_of(tool):
    return next((k for k, v in STEPS.items() if tool in v), next(iter(STEPS)))


def _first_tool():
    st.session_state["ms_function"] = STEPS[st.session_state["ms_step"]][0]


def _choose_tool():
    """Step (open / quantify / identify), then the tool of that step."""
    S = st.session_state
    cur = S.get("ms_function")
    if cur not in FUNCTIONS:
        S["ms_function"] = cur = FUNCTIONS[0]
    if S.get("ms_step") not in STEPS or cur not in STEPS[S["ms_step"]]:
        S["ms_step"] = _step_of(cur)  # a tool chosen elsewhere (e.g. a button on another page)
    step = st.radio("Step", list(STEPS), horizontal=True, key="ms_step", on_change=_first_tool,
                    label_visibility="collapsed")
    fn = st.selectbox("Tool", STEPS[step], key="ms_function")
    st.caption(TOOL_HELP.get(fn, ""))
    return fn


def runs():
    return st.session_state.setdefault("ms_runs", {})


def open_path(path, name=None):
    """Open a file from disk; large mzML/mzXML are indexed (with a progress bar) instead of loaded."""
    name = name or os.path.basename(path)
    size = os.path.getsize(path)
    if size > msio.LARGE_FILE_MB * 1e6 and msio.file_kind(path) in (".mzml", ".mzxml"):
        text = f"Indexing {name} ({size / 1e9:.2f} GB) — only the first time; later it opens instantly…"
        bar = st.progress(0.0, text=text)
        run = msio.read_run(path, name=name, progress=lambda f: bar.progress(float(f), text=text))
        bar.empty()
        return run
    with st.spinner(f"Reading {name}…"):
        return msio.read_run(path, name=name)


def add_run(run):
    if not run.spectra:
        st.warning(f"{run.name}: " + msio.NO_SPECTRA_HELP)
    name, i = run.name, 2
    while name in runs():
        name, i = f"{run.name} ({i})", i + 1
    run.name = name
    runs()[name] = run
    return name


# ---------------------------------------------------------------- import & convert

def _folder_open():
    """Open every injection of a folder at once (mzML/mzXML and vendor raw data, e.g. a Waters MassLynx project's
    Data folder with its .raw folders)."""
    with st.expander("📁 Open every file in a folder (e.g. all Waters .raw folders of a run)"):
        c1, c2 = st.columns([4, 1])
        folder = c1.text_input("Folder", key="ms_folder", placeholder=r"C:\MassLynx\Project.PRO\Data")
        files = []
        if folder.strip() and os.path.isdir(folder.strip().strip('"')):
            files = msio.list_data(folder.strip().strip('"'))
            kinds = pd.Series([msio.vendor_kind(f) or os.path.splitext(f)[1].lower() for f in files]).value_counts()
            c1.caption(f"{len(files)} injections: " + ", ".join(f"{v} {k}" for k, v in kinds.items()) if files
                       else "No mzML, mzXML or vendor raw data in this folder.")
        elif folder.strip():
            c1.caption("Folder not found.")
        pick = st.multiselect("Files to open (empty = all)", [os.path.basename(f.rstrip("/\\")) for f in files],
                              key="ms_folder_pick") if files else []
        if len(files) > 30 and not pick:
            st.info(f"{len(files)} files: for quantitation or non-target screening of a whole batch, give this folder "
                    "as the source in *📊 Quantitation batch* or *🧪 Non-target screening* instead — those read the "
                    "files in parallel and keep only a few in memory. Opening them all here holds every file in "
                    "memory.")
        if c2.button("Open", key="ms_folder_go", disabled=not files, width="stretch"):
            todo = [f for f in files if not pick or os.path.basename(f.rstrip("/\\")) in pick]
            bar = st.progress(0.0, text="Opening…")
            ok, bad = 0, []
            for k, f in enumerate(todo):
                name = os.path.basename(f.rstrip("/\\"))
                bar.progress(k / len(todo), text=f"Opening {name} ({k + 1} of {len(todo)})…")
                try:
                    add_run(msio.read_any(f, name=name))
                    ok += 1
                except Exception as e:  # noqa: BLE001 - keep going with the other files
                    bad.append(f"{name}: {e}")
            bar.empty()
            st.success(f"Opened {ok} of {len(todo)} files.")
            if bad:
                st.warning("Not opened: " + "; ".join(bad[:10]))


def import_page():
    sources = ["Open-format files", "Convert / export"] if IS_BROWSER else \
        ["Open-format files", "Sample list → linked data files", "Vendor raw files (Waters, Thermo, Agilent…)", "Convert / export"]
    tab = st.radio("Source", sources,
                   horizontal=True, label_visibility="collapsed", key="ms_src")
    if tab.startswith("Open"):
        st.caption("mzML, mzXML, MGF, MSP or a CSV peak list (also .gz)." + (
            " In the WebAssembly (browser / tablet) version, files must fit in the browser's memory: convert vendor "
            "raw files with the normal version first, and prefer "
            "centroided files of a few hundred MB at most." if IS_BROWSER else
            " **Vendor raw data opens directly:** give the path of a Waters .raw folder, a Thermo .raw file or an "
            "Agilent .d folder below (or upload a Thermo .raw). Waters full-scan/MSᴱ data are decoded directly; other "
            "data and acquisition modes are converted in the background (needs ProteoWizard or ThermoRawFileParser). "
            "Uploads accept up to 30 GiB per file. For files near this size, use a local path or linked sample list "
            "to avoid the browser upload buffer; large mzML/mzXML files are indexed on disk."))
        ups = st.file_uploader("Upload files", accept_multiple_files=True, key="ms_upload",
                               type=["mzml", "mzxml", "mgf", "msp", "csv", "txt", "gz"] +
                               ([] if IS_BROWSER else ["raw", "wiff"]))
        c1, c2 = st.columns([4, 1])
        path = "" if IS_BROWSER else c1.text_input("…or path to a file on this computer", key="ms_path",
                                                   placeholder=r"C:\Data\run01.mzML  or  C:\MSdata\sample.raw")
        load_path = c2.button("Load", key="ms_load", width="stretch") if not IS_BROWSER else False
        if ups or load_path:
            from jilfema.ms.uploads import stage_upload
            loaded_ids = st.session_state.setdefault("ms_loaded_upload_ids", set())
            digests = st.session_state.setdefault("ms_digest_runs", {})
            failures = st.session_state.setdefault("ms_upload_failures", {})
            for upload in ups or []:
                upload_id = getattr(upload,"file_id",None)
                if upload_id is not None and upload_id in loaded_ids:
                    continue
                if upload_id is not None and upload_id in failures:
                    st.error(f"{upload.name}: {failures[upload_id]}")
                    continue
                name = upload.name
                try:
                    with stage_upload(upload) as staged:
                        previous=runs().get(digests.get(staged.sha256))
                        if previous is not None and getattr(previous,'_upload_sha256',None)==staged.sha256:
                            if upload_id is not None:
                                loaded_ids.add(upload_id)
                            continue
                        if name.lower().endswith((".raw", ".wiff")):
                            with st.spinner(f"Converting {name} (vendor raw file)…"):
                                run, note = msio.open_vendor(staged.path)
                            run.name = name
                            st.success(f"{name}: {note}")
                        else:
                            run = open_path(staged.path, name)
                        run._upload_sha256=staged.sha256
                        registered = add_run(run)
                        backing = getattr(run,"path",None)
                        if backing is not None and os.path.realpath(backing)==os.path.realpath(staged.path):
                            staged.retain()
                            run._uploaded_backing_path=staged.path
                        digests[staged.sha256] = registered
                        if upload_id is not None:
                            loaded_ids.add(upload_id)
                except Exception as exc:
                    if upload_id is not None:
                        failures[upload_id]=str(exc)
                    st.error(f"{name}: {exc}")
            if failures and st.button("Retry failed uploads",key="ms_retry_uploads"):
                failures.clear()
                st.rerun()
            if load_path and path.strip():
                p = path.strip().strip('"')
                if not os.path.exists(p):
                    st.error(f"File not found: {p}")
                elif msio.vendor_kind(p):
                    bar = st.progress(0.0, text=f"Opening {os.path.basename(p.rstrip(os.sep))}…")
                    try:
                        run, note = msio.open_vendor(p, progress=lambda f: bar.progress(float(f),
                                                     text="Reading the raw data (first time only)…"))
                        add_run(run)
                        st.success(f"{run.name}: {note}")
                    except Exception as e:  # noqa: BLE001 - show why the raw file could not be opened
                        st.error(str(e))
                    finally:
                        bar.empty()
                else:
                    try:
                        add_run(open_path(p))
                    except Exception as e:  # noqa: BLE001
                        st.error(str(e))
        if not IS_BROWSER:
            _folder_open()
    elif tab.startswith("Sample list"):
        from jilfema.modules.sequence_import import tool
        tool()
    elif tab.startswith("Vendor"):
        vendor_page()
    else:
        export_page()

    if runs():
        st.subheader("Loaded data")
        tab = pd.DataFrame([r.summary() for r in runs().values()]).set_index("File")
        st.dataframe(tab)
        c1, c2 = st.columns([3, 1])
        drop = c1.selectbox("Remove a file from this session", ["—"] + list(runs()), key="ms_drop")
        if c2.button("Remove", key="ms_remove", width="stretch") and drop != "—":
            removed=runs().pop(drop)
            from jilfema.ms.uploads import cleanup_uploaded_run
            try:
                cleanup_uploaded_run(removed)
            except OSError as exc:
                st.warning(f"The run was removed, but its upload temporary file could not be deleted: {exc}")
            st.rerun()


def vendor_page():
    tools = msio.find_tools()
    st.markdown("**Converters found on this computer**")
    c = st.columns(3)
    for col, (tool, what) in zip(c, [("msconvert", "ProteoWizard — Waters, Thermo, Agilent, Sciex, Bruker (Windows)"),
                                     ("ThermoRawFileParser", "Thermo .raw — Windows, Mac, Linux"),
                                     ("docker", "Docker — runs msconvert on Mac/Linux")]):
        col.markdown(f"{'✅' if tool in tools else '⬜'} **{tool}**  \n<small>{what}</small>", unsafe_allow_html=True)
    if not tools:
        st.info("No converter found. Install the free **ProteoWizard** (includes msconvert) from "
                "proteowizard.sourceforge.io — on the computer with MassLynx/Xcalibur/MassHunter it reads all three "
                "vendors. For Thermo files on any system, **ThermoRawFileParser** also works. Restart JILFEMA after "
                "installing.")
    with st.expander("Path to a converter that was not found automatically"):
        manual = st.text_input("Full path to msconvert(.exe) or ThermoRawFileParser(.exe)", key="ms_tool_manual")
        if manual and os.path.exists(manual):
            tools["ThermoRawFileParser" if "thermo" in manual.lower() else "msconvert"] = manual

    srcs = st.text_area("Vendor files or folders (one per line)", key="ms_vendor_src", height=90,
                        placeholder=r"C:\MassLynx\Project.PRO\Data\Sample01.raw" + "\n" + r"D:\Orbitrap\run05.raw")
    paths = [s.strip().strip('"') for s in srcs.splitlines() if s.strip()]
    rows = []
    for p in paths:
        kind = msio.vendor_kind(p) if os.path.exists(p) else None
        rows.append({"Path": p, "Found": os.path.exists(p), "Type": msio.VENDORS.get(kind, "not recognised")})
    if rows:
        st.dataframe(pd.DataFrame(rows), hide_index=True)
        for r in rows:
            if r["Type"].startswith("Waters") and st.button(f"🔎 Quick look (no conversion): {os.path.basename(r['Path'])}",
                                                           key=f"ql_{r['Path']}"):
                st.session_state["ms_quicklook"] = r["Path"]
        if st.session_state.get("ms_quicklook") in [r["Path"] for r in rows]:
            waters_quick_look(st.session_state["ms_quicklook"])

    c1, c2, c3 = st.columns(3)
    fmt = c1.selectbox("Output format", ["mzML", "MGF"], key="ms_vfmt")
    centroid = c2.checkbox("Centroid (vendor peak picking)", value=True, key="ms_centroid",
                           help="Recommended: converts profile data to centroid peaks with the vendor's algorithm.")
    open_after = c3.checkbox("Open after converting", value=True, key="ms_open_after")
    lock = None
    if any(r["Type"].startswith("Waters") for r in rows):
        if st.checkbox("Waters lock-mass correction", key="ms_lock",
                       help="Recalibrates with the lock-spray reference. Leucine enkephalin: [M+H]+ 556.2766, "
                            "[M−H]− 554.2620. Skip if the data were already lock-mass corrected in MassLynx."):
            l1, l2 = st.columns(2)
            lock = (l1.number_input("Lock mass, positive mode", value=556.2766, format="%.4f", key="ms_lockp"),
                    l2.number_input("Lock mass, negative mode", value=554.2620, format="%.4f", key="ms_lockn"))
        st.caption("Waters MSᴱ data keep their low- and high-energy functions; the Data viewer lets you pick a function.")
    outdir = st.text_input("Save converted files to", key="ms_outdir",
                           value=os.path.join(os.path.expanduser("~"), "JILFEMA_converted"))

    if st.button("Convert", type="primary", disabled=not paths or not tools, key="ms_convert"):
        os.makedirs(outdir, exist_ok=True)
        for p in paths:
            kind = msio.vendor_kind(p) if os.path.exists(p) else None
            if kind is None:
                st.error(f"{p}: not found or not a recognised vendor file.")
                continue
            if kind == "waters":
                from jilfema.ms import waters
                problems = waters.check_folder(p)
                if problems:
                    st.error(f"**{os.path.basename(p)} cannot give spectra as it is — not converted:**\n\n"
                             + "\n".join(f"- {m}" for m in problems))
                    continue
            if kind == "thermo" and "ThermoRawFileParser" in tools and fmt in ("mzML", "MGF"):
                tool = "ThermoRawFileParser"
            elif "msconvert" in tools:
                tool = "msconvert"
            elif "docker" in tools:
                tool = "docker"
            else:
                st.error(f"{os.path.basename(p)}: no converter can read {msio.VENDORS[kind]} files on this computer.")
                continue
            cmd = msio.conversion_command(tool, tools[tool], p, outdir, fmt, centroid, lock if kind == "waters" else None)
            with st.spinner(f"Converting {os.path.basename(p)} with {tool}… (large files can take minutes)"):
                ok, log = msio.run_conversion(cmd)
            out = msio.converted_file(p, outdir, fmt)
            with st.expander(f"{'✅' if ok and out else '❌'} {os.path.basename(p)} — command and log"):
                st.code(" ".join(f'"{x}"' if " " in x else x for x in cmd))
                st.code(log[-4000:] or "(no output)")
            if ok and out:
                st.success(f"Saved {out}")
                if open_after:
                    try:
                        add_run(open_path(out))
                    except Exception as e:  # noqa: BLE001
                        st.error(f"Converted, but could not open the result: {e}")
            elif ok:
                st.warning("The converter finished but no output file was found in the output folder.")
            else:
                st.error(f"Conversion of {os.path.basename(p)} failed — see the log above.")


def waters_quick_look(path):
    """Header, functions, TIC per function and analog traces of a Waters .raw folder, without converting."""
    from plotly.subplots import make_subplots
    from jilfema.ms import waters
    with st.spinner("Reading the run description and scan index…"):
        q = waters.quick_look(path)
    st.subheader(f"Quick look: {os.path.basename(path.rstrip(os.sep))}")
    if q["issues"]:
        st.error("**This run will not convert to spectra as it is:**\n\n" + "\n".join(f"- {m}" for m in q["issues"]))
    else:
        st.success("All MS data files are present and complete — ready to convert.")
    st.caption("Read directly from the .raw folder (header, method settings, scan index and analog channels). "
               "Spectra are not decoded here — convert the run to open them in the Data viewer.")
    c1, c2 = st.columns([1, 2])
    with c1:
        st.dataframe(pd.Series(q["info"], name="Value"), height=420)
    with c2:
        st.dataframe(q["functions"], hide_index=True)
        download_df(q["functions"], "waters_functions")
    traces = [(f"Function {n} TIC", rt, tic, "counts") for n, (rt, tic) in q["tics"].items()]
    traces += [(name, t, y, unit) for name, unit, t, y in q["channels"]]
    if traces:
        default = [t[0] for t in traces if t[0].endswith("TIC") or "PDA" in t[0]][:4] or [traces[0][0]]
        pick = st.multiselect("Traces", [t[0] for t in traces], default=default, key=f"ql_tr_{path}")
        sel = [t for t in traces if t[0] in pick]
        if sel:
            fig = make_subplots(rows=len(sel), cols=1, shared_xaxes=True, vertical_spacing=0.06,
                                subplot_titles=[f"{n} ({u})" if u else n for n, _, _, u in sel])
            for i, (n, t, y, u) in enumerate(sel, 1):
                fig.add_scatter(x=t, y=y, mode="lines", line=dict(width=1), name=n, row=i, col=1, showlegend=False)
            fig.update_xaxes(title_text="Retention time (min)", row=len(sel), col=1)
            fig.update_layout(height=220 * len(sel) + 80, title=f"{q['info'].get('Acquired Name', '')} — chromatograms")
            show_fig(fig)
    waters_decode(path, q)


def waters_decode(path, q):
    """Experimental: decode spectra straight from the .DAT files and check them against the index TIC."""
    from jilfema.ms import waters
    funcs = [int(f) for f in q["tics"]]
    if not funcs:
        return
    with st.expander("🧪 Decode spectra directly (experimental)"):
        st.caption("Reads the peak records of the .DAT files without conversion (12-, 8- and 6-byte Waters "
                   "layouts, m/z calibrated with the _HEADER.TXT polynomial; no lock-mass correction). The check "
                   "below compares the decoded intensity sum of each scan with the TIC Waters stored in the index: "
                   "a ratio of 1.000 means the decoding is right. Works on a partial .DAT file too.")
        c1, c2 = st.columns(2)
        func = c1.selectbox("Function", funcs, key=f"wd_f_{path}")
        n = c2.number_input("Scans to check", 5, 2000, 50, key=f"wd_n_{path}")
        try:
            chk = waters.tic_check(path, func, int(n))
        except (OSError, ValueError) as err:
            st.error(f"Could not decode: {err}")
            return
        if chk.empty:
            st.warning("No complete scan in the .DAT file.")
            return
        r = chk["Ratio"].dropna()
        if len(r) and np.allclose(r, 1, atol=0.002):
            st.success(f"Decoded sums match the stored TIC in all {len(r)} scans (median ratio {r.median():.5f}).")
        elif len(r):
            st.error(f"Decoded sums do NOT match the stored TIC (median ratio {r.median():.4f}). "
                     "Do not use these spectra; please report this.")
        st.dataframe(chk.style.format(precision=4), hide_index=True)
        download_df(chk, f"waters_tic_check_f{func}")
        scan = st.slider("Scan", 0, len(chk) - 1, 0, key=f"wd_s_{path}") if len(chk) > 1 else 0
        mz, inten, _ = waters.read_scan(path, func, int(scan))
        sp = msio.Spectrum(mz=mz, intensity=inten, ms_level=1, rt=float(chk.loc[scan, "RT (min)"]),
                           scan_id=str(scan), centroided=False, function=func)
        show_fig(spectrum_fig(sp, f"Function {func}, scan {scan} ({sp.rt:.3f} min)", rel=False))


def export_page():
    if not runs():
        st.info("Load a file first.")
        return
    c1, c2 = st.columns(2)
    name = c1.selectbox("File", list(runs()), key="ms_exp_run")
    fmt = c2.selectbox("Convert to", list(msio.WRITERS), key="ms_exp_fmt")
    run = runs()[name]
    levels = sorted({s.ms_level for s in run.spectra})
    pols = sorted({s.polarity for s in run.spectra if s.polarity})
    c1, c2, c3 = st.columns(3)
    keep_lv = c1.multiselect("MS levels", levels, default=levels, key="ms_exp_lv")
    keep_pol = c2.multiselect("Polarity", pols, default=pols, key="ms_exp_pol") if len(pols) > 1 else pols
    rts = [s.rt for s in run.spectra if not np.isnan(s.rt)]
    rt_rng = c3.slider("Retention time (min)", float(min(rts)), float(max(rts)) + 1e-6,
                       (float(min(rts)), float(max(rts)) + 1e-6), key="ms_exp_rt") if len(rts) > 1 else None
    sel = [s for s in run.spectra if s.ms_level in keep_lv and (not pols or s.polarity in keep_pol)
           and (rt_rng is None or np.isnan(s.rt) or rt_rng[0] <= s.rt <= rt_rng[1])]
    st.caption(f"{len(sel)} of {len(run.spectra)} spectra selected."
               + (" MGF and MSP hold MS/MS spectra; MS1 scans are left out when MS/MS is present."
                  if fmt.startswith(("MGF", "MSP")) else ""))
    stem = os.path.splitext(run.name.replace(".gz", ""))[0]
    sub = msio.Run(run.name, sel, run.source_format)
    if getattr(run, "path", None) and not IS_BROWSER:
        # large files: write straight to disk instead of building the file in memory for a download
        target = st.text_input("Save to", os.path.join(os.path.dirname(run.path), stem + "_jilfema" + msio.WRITERS[fmt]),
                               key=f"ms_exp_path_{fmt}")
        if st.button("Save file", key="ms_exp_save", disabled=not sel):
            with st.spinner(f"Writing {len(sel):,} spectra…"):
                msio.export(sub, fmt, target)
            st.success(f"Saved {target} ({os.path.getsize(target) / 1e6:,.1f} MB)")
    elif st.button("Prepare file", key="ms_exp_go", disabled=not sel):
        with st.spinner("Writing…"):
            data = msio.export_bytes(sub, fmt)
        st.download_button(f"⬇️ Download {stem}{msio.WRITERS[fmt]} ({len(data) / 1e6:.1f} MB)", data,
                           f"{stem}{msio.WRITERS[fmt]}", key="ms_exp_dl")


# ---------------------------------------------------------------- viewer

def spectrum_label(run_name, s):
    bits = [run_name, f"scan {s.scan_id}" if len(s.scan_id) < 30 else s.scan_id[-28:]]
    if not np.isnan(s.rt):
        bits.append(f"{s.rt:.2f} min")
    if not np.isnan(s.precursor_mz):
        bits.append(f"prec {s.precursor_mz:.4f}")
    if s.name:
        bits.append(s.name[:40])
    return " | ".join(bits)


def spectrum_fig(s, title, top=10, rel=True, mirror=None, mirror_title="", mz_range=None,
                 measured_color="#1f6f8b", reference_color="#d1495b", style="As recorded"):
    from jilfema.ms import display
    import hashlib
    fig = go.Figure()
    visible_limits={}
    if mz_range is not None and (len(mz_range)!=2 or not np.isfinite(mz_range).all() or mz_range[0]>=mz_range[1]):
        raise ValueError('Spectrum m/z range needs a finite lower bound below its upper bound.')

    def trace(sp, sign, color, name):
        mz, raw, removed = display.points(sp)
        relative = display.relative(raw)
        y = relative if rel else raw
        custom = np.column_stack([raw, relative])
        hover = 'm/z %{x:.6f}<br>Intensity %{customdata[0]:.6g}<br>Relative %{customdata[1]:.3f}%<extra>%{fullData.name}</extra>'
        sticks = sp.centroided if style == 'As recorded' else style == 'Sticks (display only)'
        if sticks:
            xs = np.repeat(mz, 3)
            ys = np.column_stack([np.zeros_like(y), sign*y, np.full_like(y,np.nan)]).ravel()
            fig.add_scatter(x=xs,y=ys,mode='lines',line=dict(color=color,width=1.4),name=name,hoverinfo='skip')
            fig.add_scatter(x=mz,y=sign*y,mode='markers',marker=dict(size=4,color=color),customdata=custom,
                            name=name,showlegend=False,hovertemplate=hover)
        else:
            fig.add_scatter(x=mz,y=sign*y,mode='lines',line=dict(color=color,width=1),name=name,
                            customdata=custom,hovertemplate=hover)
        visible=(mz>=mz_range[0])&(mz<=mz_range[1]) if mz_range is not None else np.ones(len(mz),dtype=bool)
        visible_limits[sign]=float(y[visible].max()) if visible.any() else 0.
        candidates = np.flatnonzero(y>0)
        if mz_range is not None:candidates=candidates[(mz[candidates]>=mz_range[0])&(mz[candidates]<=mz_range[1])]
        if top:
            for i in candidates[np.argsort(y[candidates],kind='stable')[::-1][:max(0,int(top))]]:
                fig.add_annotation(x=float(mz[i]),y=float(sign*y[i]),text=f'{mz[i]:.5f}',showarrow=False,
                                   yshift=12*sign,font=dict(size=10,color=color))
        return mz,raw,removed

    mz,raw,removed=trace(s,1,measured_color,title)
    if mirror is not None:
        trace(mirror,-1,reference_color,mirror_title or 'Reference')
        fig.add_hline(y=0,line_color='black',line_width=1)
    if np.isfinite(s.precursor_mz) and s.precursor_mz>0 and (mz_range is None or mz_range[0]<=s.precursor_mz<=mz_range[1]):
        fig.add_vline(x=s.precursor_mz,line_dash='dot',line_color='gray',annotation_text=f'precursor {s.precursor_mz:.5f}')
    if not len(raw) or not np.any(raw>0):
        fig.add_annotation(text='No positive finite spectrum signal',xref='paper',yref='paper',x=.5,y=.5,showarrow=False)
    signature=hashlib.sha256(mz.tobytes()+raw.tobytes()+str((s.scan_id,s.rt,s.function,s.polarity,mz_range,rel,style)).encode()).hexdigest()[:20]
    fig.update_layout(title=title[:120],xaxis_title='m/z',yaxis_title='Relative intensity (%)' if rel else 'Intensity',
                      height=520,showlegend=mirror is not None,legend=dict(orientation='h',y=-.2),
                      uirevision=signature,hovermode='closest',margin=dict(t=75))
    if mz_range is not None:
        fig.update_xaxes(range=list(mz_range),autorange=False)
        upper=visible_limits.get(1,0.)*1.2
        lower=-visible_limits.get(-1,0.)*1.2 if mirror is not None else 0.
        fig.update_yaxes(range=[lower,upper if upper>0 else 1.],autorange=False)
        if not visible_limits.get(1,0.):
            fig.add_annotation(text='No positive measured signal in this m/z range',xref='paper',yref='paper',x=.5,y=.8,showarrow=False)
    return fig


def tolerance_input(container, label, key, default=5.0, unit="ppm"):
    """Mass tolerance with a unit choice (ppm, mDa, Da). Returns (value, unit)."""
    c1, c2 = container.columns([3, 2])
    u = c2.selectbox("Unit", chem.TOL_UNITS, index=chem.TOL_UNITS.index(unit), key=f"{key}_unit",
                     help="ppm: relative to the m/z (usual for high-resolution MS). mDa/Da: the same absolute "
                          "window at every m/z (useful at low m/z, for low-resolution data or wide windows).")
    lims = {"ppm": (0.1, 1000.0, default, 0.5), "mDa": (0.1, 1000.0, 5.0, 0.5), "Da": (0.0001, 5.0, 0.01, 0.005)}[u]
    v = c1.number_input(f"{label} ({u})", lims[0], lims[1], lims[2], lims[3], key=f"{key}_{u}",
                        format="%.4f" if u == "Da" else "%.2f")
    return v, u


def tol_label(v, u):
    return f"±{v:g} {u}"


def quick_cosine(a, b, tol=0.02, unit="Da"):
    """Cosine similarity of two centroid spectra with greedy peak matching (√-scaled intensities)."""
    if not len(a.mz) or not len(b.mz):
        return 0.0, 0
    from jilfema.ms import display
    am, ay, _ = display.points(a)
    bm, by, _ = display.points(b)
    if not np.isfinite(tol) or tol<=0:raise ValueError('Matching tolerance must be positive and finite.')
    ia, ib = np.sqrt(display.relative(ay)), np.sqrt(display.relative(by))
    norm = np.linalg.norm(ia)*np.linalg.norm(ib)
    if not norm:return 0.0,0
    pairs = sorted(((ia[i]*ib[j],i,j) for i in range(len(am))
                    for j in np.nonzero(np.abs(bm-am[i])<=chem.tol_da(am[i],tol,unit))[0]
                    if ia[i]>0 and ib[j]>0),reverse=True)
    used_a,used_b,score=set(),set(),0.
    for prod,i,j in pairs:
        if i not in used_a and j not in used_b:
            used_a.add(i);used_b.add(j);score+=prod
    return float(np.clip(score/norm,0,1)),len(used_a)


def stored_chromatograms(run, key):
    """Plot the chromatograms stored in the file (TIC, pressure, temperatures, PDA channels…)."""
    from plotly.subplots import make_subplots
    chroms = run.chromatograms
    labels = [f"{cid} ({kind.replace(' chromatogram', '')})" for cid, kind, _, _ in chroms]
    pick = st.multiselect("Stored traces", labels, default=labels[:4], key=key)
    sel = [c for c, lab in zip(chroms, labels) if lab in pick]
    if not sel:
        return
    fig = make_subplots(rows=len(sel), cols=1, shared_xaxes=True, vertical_spacing=0.06,
                        subplot_titles=[c[0] for c in sel])
    for i, (cid, _, t, y) in enumerate(sel, 1):
        fig.add_scatter(x=t, y=y, mode="lines", line=dict(width=1), name=cid, row=i, col=1, showlegend=False)
    fig.update_xaxes(title_text="Retention time (min)", row=len(sel), col=1)
    fig.update_layout(height=220 * len(sel) + 80, title=f"Stored chromatograms — {run.name}")
    show_fig(fig)


def _viewer_chrom_click(run_name):
    event=st.session_state.get('ms_view_chrom',{})
    points=event.get('selection',{}).get('points',[]) if hasattr(event,'get') else []
    if points:
        rt=points[-1].get('x')
        if rt is not None and np.isfinite(float(rt)):
            st.session_state['ms_view_rt_request']={'Run':run_name,'RT':float(rt)}


def _viewer_table_selected():
    st.session_state.pop('ms_view_scan_focus',None)
    st.session_state.pop('ms_view_rt_request',None)


def viewer_page():
    if not runs():
        st.info("Load or convert a file under *Import & convert files* first.")
        return
    name = st.selectbox("File", list(runs()), key="ms_view_run")
    run = runs()[name]
    with st.expander("File summary", expanded=False):
        st.dataframe(pd.Series(run.summary(), name="Value").astype(str))
    modes = acq.describe(run)
    with st.expander("Acquisition modes in this file", expanded=True):
        if len(modes):
            st.dataframe(modes, hide_index=True)
            hints = {"MRM": "🎯 MRM / SIR quantification", "SIR": "🎯 MRM / SIR quantification",
                     "DDA": "🧩 Fragments of a peak", "DIA": "🧩 Fragments of a peak", "MSᴱ": "🧩 Fragments of a peak",
                     "PRM": "🧩 Fragments of a peak", "All": "🧩 Fragments of a peak"}
            used = sorted({v for k, v in hints.items() if modes["Mode"].str.contains(k).any()})
            if used:
                st.caption("Next steps for these data: " + " · ".join(f"*{u}*" for u in used) +
                           " (choose in the Function list above).")
            prec = acq.precursor_table(run)
            if len(prec):
                st.write(f"**MS/MS precursors** ({len(prec)})")
                st.dataframe(prec.style.format({"Precursor m/z": "{:.2f}", "First RT": "{:.2f}", "Last RT": "{:.2f}",
                                                "CE (eV)": "{:g}"}), hide_index=True, height=200)
                download_df(prec, "msms_precursors")
    if not run.spectra:
        if any(getattr(c, "is_transition", False) or getattr(c, "is_sim", False) for c in run.chromatograms):
            st.info("This file holds MRM/SRM or SIR/SIM chromatograms (no spectra) — open *🎯 MRM / SIR "
                    "quantification* to view and integrate them.")
            return
        st.warning(msio.NO_SPECTRA_HELP)
        if run.chromatograms:
            stored_chromatograms(run, "ms_stored_only")
        return
    if run.chromatograms:
        with st.expander(f"Chromatograms stored in the file ({len(run.chromatograms)}: TIC, pressure, PDA…)"):
            stored_chromatograms(run, "ms_stored")
    funcs = sorted({s.function for s in run.spectra if s.function})
    has_ms1 = any(s.ms_level == 1 for s in run.spectra)
    has_rt = any(not np.isnan(s.rt) for s in run.spectra)

    if has_ms1 and has_rt:
        st.subheader("Chromatograms")
        c1, c2, c3 = st.columns(3)
        kind = c1.radio("Trace", ["TIC", "BPC"], horizontal=True, key="ms_trace")
        func = c2.selectbox("Waters function", ["all"] + funcs, key="ms_func",
                            help="MSᴱ: function 1 = low energy, 2 = high energy.") if funcs else "all"
        func = None if func == "all" else func
        xic_txt = c3.text_input("Extract ions (m/z, comma-separated)", key="ms_xic", placeholder="195.0877, 237.1022")
        c1, c2 = st.columns([1, 2])
        tol, tol_u = tolerance_input(c1, "XIC tolerance", "ms_xic_tol")
        with c2.popover("m/z from a formula"):
            f = st.text_input("Formula", "C8H10N4O2", key="ms_xic_f")
            a = st.selectbox("Adduct", list(chem.ADDUCTS), key="ms_xic_a")
            try:
                st.code(f"{chem.ADDUCTS[a].mz(chem.monoisotopic_mass(chem.parse_formula(f))):.5f}")
            except ValueError as e:
                st.error(str(e))
        exact = True
        if getattr(run, "path", None):
            exact = st.checkbox("Exact XIC (reads the whole file; slower)", key="ms_exact",
                                help="Large files use a fast XIC from the 300 most intense peaks of each scan, which "
                                     "is exact for any ion that stands out in its scan. Tick for trace-level ions.")
        if xic_txt.strip() and not exact:
            st.warning("Preview uses only the 300 strongest survey ions per scan. Enable Exact XIC before interpreting a missing or weak peak.")
        rt, y = run.chromatogram(kind, 1, func)
        fig = go.Figure()
        fig.add_scatter(x=rt, y=y, mode="lines", name=kind, line=dict(color="#555", width=1))
        for i, v in enumerate(x for x in xic_txt.replace(";", ",").split(",") if x.strip()):
            try:
                mz = float(v)
            except ValueError:
                st.error(f"Not a number: {v}")
                continue
            xr, xy = run.xic(mz, tol_abs=chem.tol_da(mz, tol, tol_u), ms_level=1, function=func, exact=exact)
            fig.add_scatter(x=xr, y=xy, mode="lines", name=f"{'Exact' if exact else 'Top 300 preview'} XIC {mz:.4f} {tol_label(tol, tol_u)}",
                            line=dict(width=1.6, color=["#1f6f8b", "#d1495b", "#2a9d8f", "#e9c46a", "#6d597a"][i % 5]),
                            yaxis="y2" if st.session_state.get("ms_xic_axis", True) else "y")
        fig.update_layout(title=f"{kind}{' + XIC' if xic_txt.strip() else ''} — {run.name}", xaxis_title="Retention time (min)",
                          yaxis_title="Intensity", height=420, legend=dict(orientation="h", y=-0.25),
                          yaxis2=dict(overlaying="y", side="right", title="XIC intensity"))
        fig.update_layout(clickmode='event+select')
        for trace in fig.data:
            trace.mode='lines+markers'
            trace.marker=dict(size=3)
        show_fig(fig,key='ms_view_chrom',on_select=lambda:_viewer_chrom_click(name))
        st.caption('Click an actual chromatogram point to inspect the nearest spectrum matching the selected MS level, function, polarity and precursor filter below. A nearest scan is not proof of precursor purity.')
        st.checkbox("Plot XICs on their own axis (right)", value=True, key="ms_xic_axis")

    from jilfema.ms import display as spectrum_display
    st.subheader("Spectra")
    levels = sorted({s.ms_level for s in run.spectra})
    if not levels:
        st.info('This file contains stored chromatograms but no mass spectra. Use MRM / SIR quantification or the quantification batch to review those traces.')
        return
    c1, c2, c3 = st.columns(3)
    lv = c1.selectbox("MS level", levels, index=levels.index(2) if 2 in levels else 0, key="ms_lv")
    top = c2.slider("Label top peaks", 0, 30, 10, key="ms_top")
    rel = c3.checkbox("Relative intensity", True, key="ms_rel")
    pool = [s for s in run.spectra if s.ms_level == lv]
    selection=st.columns(2)
    functions=sorted({s.function for s in pool})
    selected_function=selection[0].selectbox('Spectrum acquisition function',['All functions']+functions,key='ms_spectrum_function')
    selected_polarity=selection[1].selectbox('Spectrum polarity',['All polarities']+sorted({s.polarity or 'Unknown' for s in pool}),key='ms_spectrum_polarity')
    pool=[s for s in pool if (selected_function=='All functions' or s.function==selected_function) and (selected_polarity=='All polarities' or (s.polarity or 'Unknown')==selected_polarity)]
    if not pool:
        st.session_state.pop('ms_current_spectrum',None)
        st.info('No spectra match the selected function and polarity.');return
    if lv > 1:
        c1, c2 = st.columns(2)
        target = c1.number_input("Filter by precursor m/z (0 = all)", 0.0, value=0.0, format="%.4f", key="ms_pfilt")
        ptol = c2.number_input("± Da", 0.001, 10.0, 0.01, key="ms_pftol")
        if target:
            pool = [s for s in pool if abs(s.precursor_mz - target) <= ptol]
        table = pd.DataFrame([{"Scan": s.scan_id, "RT (min)": s.rt, "Precursor m/z": s.precursor_mz,
                               "Charge": s.precursor_charge or None, "Function":str(s.function) if s.function else 'Unknown', "Polarity":s.polarity or 'Unknown', "CE": s.collision_energy, "Peaks": s.n_peaks,
                               "Base peak m/z": spectrum_display.base_peak(s), "Name": s.name} for s in pool])
        if table.empty:
            st.session_state.pop('ms_current_spectrum',None)
            st.info("No spectra match.")
            return
        st.caption(f"{len(pool)} MS{lv} spectra — click a row to view it.")
        ev = st.dataframe(table.dropna(axis=1, how="all"), hide_index=True, on_select=_viewer_table_selected,
                          selection_mode="single-row", key="ms_ms2_table", height=260)
        rows = ev.selection.rows if ev and ev.selection else []
        context=(name,lv,selected_function,selected_polarity,target)
        request=st.session_state.pop('ms_view_rt_request',None)
        if request and request.get('Run')==name:
            finite=[i for i,scan in enumerate(pool) if np.isfinite(scan.rt)]
            if finite:
                index=min(finite,key=lambda i:abs(pool[i].rt-request['RT']))
                st.session_state['ms_view_scan_focus']={'context':context,'index':index,'requested_rt':request['RT']}
            else:st.info('These spectra have no finite retention times; choose a scan in the table.')
        focus=st.session_state.get('ms_view_scan_focus',{})
        if tuple(focus.get('context',()))==context and 0<=focus.get('index',-1)<len(pool):
            spec=pool[focus['index']]
            st.caption(f"Chromatogram selection {focus['requested_rt']:.5f} min → nearest matching scan {spec.rt:.5f} min. Select a table row to leave chromatogram selection.")
        else:spec = pool[rows[0]] if rows and 0<=rows[0]<len(pool) else pool[0]
        download_df(table, f"ms{lv}_spectra_list")
    else:
        rts = np.array([s.rt for s in pool])
        finite=np.flatnonzero(np.isfinite(rts))
        request=st.session_state.pop('ms_view_rt_request',None)
        if request and request.get('Run')==name and len(finite):
            picked=int(finite[np.argmin(np.abs(rts[finite]-request['RT']))])
            st.session_state['ms_rt_pick']=float(rts[picked])
            st.session_state['ms_scan_index']=picked+1
        if len(finite)>1 and np.ptp(rts[finite])>0:
            default=int(finite[np.argmax(np.nan_to_num([pool[i].tic for i in finite],nan=-np.inf))])
            if 'ms_rt_pick' in st.session_state:st.session_state['ms_rt_pick']=float(np.clip(st.session_state['ms_rt_pick'],rts[finite].min(),rts[finite].max()))
            t=st.slider('Retention time (min)',float(rts[finite].min()),float(rts[finite].max()),float(rts[default]),key='ms_rt_pick')
            spec=pool[int(finite[np.argmin(np.abs(rts[finite]-t))])]
        elif len(pool)>1:
            if 'ms_scan_index' in st.session_state:st.session_state['ms_scan_index']=int(np.clip(st.session_state['ms_scan_index'],1,len(pool)))
            index=int(st.number_input('Scan number (shared or unavailable RT)',1,len(pool),1,key='ms_scan_index'))-1
            spec=pool[index]
        else:spec=pool[0]

    mirror = None
    others = [(rn, s) for rn, r in runs().items() for s in r.spectra if s.ms_level == spec.ms_level and s is not spec]
    with st.expander("Compare with another spectrum (mirror plot)"):
        if others:
            labels = [spectrum_label(rn, s) for rn, s in others[:2000]]
            pick = st.selectbox("Reference spectrum", ["—"] + labels, key="ms_mirror")
            if pick != "—":
                mirror = others[labels.index(pick)][1]
                mt, mu = tolerance_input(st, "Peak matching tolerance", "ms_mirror_tol", default=10.0, unit="mDa")
                cos, n = quick_cosine(spec, mirror, mt, mu)
                prec = spec.precursor_mz if not np.isnan(spec.precursor_mz) else None
                ent = mstools.entropy_similarity(spec.mz, spec.intensity, mirror.mz, mirror.intensity, mt, mu,
                                                 max_mz=prec - 1.6 if prec else None)
                c1, c2 = st.columns(2)
                c1.metric("Entropy similarity", f"{ent:.3f}", help="Weighted spectral entropy similarity (Li et al. "
                          "2021, Nat. Methods): more reliable than cosine for compound identification. Peaks above "
                          "precursor − 1.6 are ignored; > 0.75 is a typical match threshold.")
                c2.metric("Cosine similarity", f"{cos:.3f}", help=f"{n} matched peaks, {tol_label(mt, mu)}.")
        else:
            st.caption("Load a second spectrum (e.g. a library MSP/MGF) to compare.")
    st.caption(f"Selected spectrum: MS{spec.ms_level} · function {spec.function or 'Unknown'} · {spec.polarity or 'Unknown polarity'}")
    title = spectrum_label(run.name, spec)
    from jilfema.ms import display as spectrum_display
    mz, clean_y, removed = spectrum_display.points(spec)
    with st.expander('Spectrum display · range, colours and recorded/profile style'):
        view = st.radio('Spectrum m/z view',['Full spectrum','Custom range'],horizontal=True,key='ms_spectrum_view')
        bounds=None
        if view=='Custom range':
            c=st.columns(2)
            low=c[0].number_input('Lower m/z',value=float(mz.min()) if len(mz) else 0.,key='ms_spectrum_low',format='%.6f')
            high=c[1].number_input('Upper m/z',value=float(mz.max()) if len(mz) else 1000.,key='ms_spectrum_high',format='%.6f')
            if low>=high:st.warning('Lower m/z must be below upper m/z. Showing full spectrum.')
            else:bounds=(low,high)
        c=st.columns(3)
        measured_color=c[0].color_picker('Measured spectrum colour','#1f6f8b',key='ms_spectrum_color')
        reference_color=c[1].color_picker('Reference spectrum colour','#d1495b',key='ms_reference_color')
        style=c[2].selectbox('Spectrum drawing',['As recorded','Sticks (display only)','Profile line (display only)'],key='ms_spectrum_style')
        st.caption('Drawing style does not centroid, smooth or alter the data. Custom m/z range fits the y-axis to visible points while retaining their intensity values. Double-click the plot or use Autoscale to reset a mouse zoom; choose Full spectrum to leave a custom range.')
    st.caption(f'{len(clean_y)} valid signal points in the scan; {removed} non-finite/negative signal or nonpositive-mass points excluded from display only. '
               + ('Relative intensities use each spectrum’s own full-scan base peak; zoom does not rescale them.' if rel else 'Absolute intensities are retained; amplitudes across different sources are not necessarily calibrated to the same units.'))
    show_fig(spectrum_fig(spec,title,top,rel,mirror,spectrum_label('reference',mirror) if mirror else '',
                          mz_range=bounds,measured_color=measured_color,reference_color=reference_color,style=style),key='ms_spectrum_plot')
    peaks = pd.DataFrame({"m/z": spec.mz, "Intensity": spec.intensity,
                          "Relative %": np.where(np.isfinite(spec.intensity)&(spec.intensity>=0),spec.intensity/(clean_y.max() if len(clean_y) and clean_y.max()>0 else 1.)*100,np.nan)})
    with st.expander(f"Peak list ({len(peaks)} peaks)"):
        st.dataframe(peaks.style.format({"m/z": "{:.5f}", "Intensity": "{:.4g}", "Relative %": "{:.2f}"}),
                     hide_index=True, height=250)
        download_df(peaks, "spectrum_peaks")
    st.session_state["ms_current_spectrum"] = spec


# ---------------------------------------------------------------- formula calculator

PRESETS = {
    "Metabolites (CHNOPS)": {"C": (0, 60), "H": (0, 120), "N": (0, 10), "O": (0, 20), "S": (0, 3), "P": (0, 3)},
    "Pharmaceuticals (CHNOPS + F, Cl, Br)": {"C": (0, 60), "H": (0, 100), "N": (0, 10), "O": (0, 15), "S": (0, 3),
                                             "P": (0, 2), "F": (0, 9), "Cl": (0, 4), "Br": (0, 2)},
    "Pesticides & contaminants (+ F, Cl, Br, I, P, S)": {"C": (0, 50), "H": (0, 80), "N": (0, 8), "O": (0, 12),
                                                         "S": (0, 4), "P": (0, 2), "F": (0, 12), "Cl": (0, 8),
                                                         "Br": (0, 4), "I": (0, 2)},
    "PFAS (many fluorines)": {"C": (0, 25), "H": (0, 20), "N": (0, 3), "O": (0, 8), "S": (0, 2), "P": (0, 1),
                              "F": (0, 45), "Cl": (0, 2)},
}
RESOLUTIONS = {"Nominal clusters": None, "Low (5 000)": 5000, "QTof (30 000)": 30000, "Orbitrap 70 000": 70000,
               "Orbitrap 140 000": 140000, "Fine structure (1 000 000)": 1e6}


def parse_peaks(text):
    peaks = []
    for line in text.replace(",", " ").splitlines():
        nums = line.split()
        if len(nums) >= 2:
            try:
                peaks.append((float(nums[0]), float(nums[1])))
            except ValueError:
                pass
    return peaks


def formula_to_mz():
    c1, c2 = st.columns([2, 1])
    text = c1.text_input("Neutral formula", "C8H10N4O2", key="fc_formula",
                         help="e.g. C15H12N2O, C9H14ClN5, C2H3(OH)2 — brackets allowed.")
    pol = c2.radio("Ion mode", ["Positive", "Negative"], horizontal=True, key="fc_pol")
    try:
        comp = chem.parse_formula(text)
    except ValueError as e:
        st.error(str(e))
        return
    M = chem.monoisotopic_mass(comp)
    m = st.columns(4)
    m[0].metric("Monoisotopic mass", f"{M:.5f}")
    m[1].metric("Formula", chem.format_formula(comp))
    m[2].metric("RDBE", f"{chem.rdbe(comp):g}")
    fails = chem.golden_rules(comp, M)
    m[3].metric("Golden rules", "pass" if not fails else f"{len(fails)} fail")
    names = chem.POSITIVE if pol == "Positive" else chem.NEGATIVE
    obs = st.number_input("Observed m/z (optional, for ppm error)", 0.0, value=0.0, format="%.5f", key="fc_obs")
    rows = []
    for n in names:
        a = chem.ADDUCTS[n]
        mz = a.mz(M)
        ion = a.ion_formula(comp)
        if min(ion.values(), default=0) < 0:
            continue
        rows.append({"Adduct": n, "Ion formula": chem.format_formula(ion), "m/z": mz,
                     "ppm error": chem.ppm(obs, mz) if obs else np.nan})
    tab = pd.DataFrame(rows)
    if not obs:
        tab = tab.drop(columns="ppm error")
    st.dataframe(tab.style.format({"m/z": "{:.5f}", "ppm error": "{:+.2f}"}), hide_index=True)
    download_df(tab, "adduct_masses")

    st.markdown("**Isotope pattern**")
    c1, c2 = st.columns(2)
    add_name = c1.selectbox("Ion", [r["Adduct"] for r in rows], key="fc_iso_add")
    res_name = c2.selectbox("Resolution", list(RESOLUTIONS), index=2, key="fc_iso_res")
    a = chem.ADDUCTS[add_name]
    pat = chem.isotope_pattern(a.ion_formula(comp), a.charge, 0.05, RESOLUTIONS[res_name])
    pt = pd.DataFrame(pat, columns=["m/z", "Relative %"])
    pt.insert(0, "Peak", [f"M+{round((m - pat[0][0]) * abs(a.charge))}" if i else "M" for i, (m, _) in enumerate(pat)])
    c1, c2 = st.columns([1, 2])
    c1.dataframe(pt.style.format({"m/z": "{:.5f}", "Relative %": "{:.2f}"}), hide_index=True, height=300)
    fig = go.Figure(go.Bar(x=pt["m/z"], y=pt["Relative %"], width=0.02 if RESOLUTIONS[res_name] else 0.08,
                           marker_color="#1f6f8b", hovertemplate="%{x:.5f}<br>%{y:.2f} %<extra></extra>"))
    for _, r in pt[pt["Relative %"] > 2].iterrows():
        fig.add_annotation(x=r["m/z"], y=r["Relative %"], text=f"{r['m/z']:.4f}<br>{r['Relative %']:.1f}%",
                           showarrow=False, yshift=16, font=dict(size=10))
    fig.update_layout(title=f"Isotope pattern {chem.format_formula(a.ion_formula(comp))} {add_name}",
                      xaxis_title="m/z", yaxis_title="Relative intensity (%)", height=380, bargap=0)
    with c2:
        show_fig(fig)
    download_df(pt, "isotope_pattern")
    if fails:
        st.caption("Golden-rule notes: " + "; ".join(fails))


def mz_to_formula():
    c1, c2, c3 = st.columns(3)
    mz = c1.number_input("Observed m/z", 0.0, value=195.0877, format="%.5f", key="fg_mz")
    pol = c2.radio("Ion mode", ["Positive", "Negative"], horizontal=True, key="fg_pol")
    tol, tol_u = tolerance_input(c3, "Tolerance", "fg_tol")
    names = chem.POSITIVE if pol == "Positive" else chem.NEGATIVE
    adducts = st.multiselect("Adducts to consider", names, default=names[:1], key=f"fg_add_{pol}")
    preset = st.selectbox("Element ranges", list(PRESETS), key="fg_preset")
    lim = PRESETS[preset]
    with st.expander("Edit element ranges"):
        ed = st.data_editor(pd.DataFrame([{"Element": k, "Min": v[0], "Max": v[1]} for k, v in lim.items()]),
                            hide_index=True, key=f"fg_lim_{preset}", num_rows="dynamic")
        lim = {r.Element: (int(r.Min), int(r.Max)) for r in ed.itertuples() if r.Element in chem.VALENCE}
    c1, c2 = st.columns(2)
    rules = c1.checkbox("Apply the Seven Golden Rules filter", True, key="fg_rules")
    halo = preset.startswith(("PFAS", "Pesticides"))
    relax = chem.HALOGENATED if c1.checkbox(
        "Relax H/C and halogen/C limits (PFAS, organochlorines)", halo, key=f"fg_relax_{preset}",
        help="The Golden Rules were derived from typical organic molecules; perfluorinated and highly "
             "chlorinated compounds (PFOS: F/C = 2.1, H/C = 0.1; mirex: no H) break the ratio limits.") else ()
    iso_txt = c2.text_area("Observed isotope peaks (optional: 'm/z intensity' per line)", key="fg_iso", height=100,
                           placeholder="195.0877 100\n196.0905 10.4\n197.0925 0.9")
    if st.button("Use peaks around this m/z from the spectrum in the Data viewer", key="fg_from_spec"):
        s = st.session_state.get("ms_current_spectrum")
        if s is not None and len(s.mz):
            sel = (s.mz >= mz - 0.05) & (s.mz <= mz + 3.1)
            st.session_state["fg_iso"] = "\n".join(f"{m:.5f} {i:.4g}" for m, i in zip(s.mz[sel], s.intensity[sel]))
            st.rerun()
        else:
            st.warning("Open a spectrum in the Data viewer first.")
    observed = parse_peaks(iso_txt)
    if not adducts:
        return
    rows = []
    with st.spinner("Searching formulas…"):
        for an in adducts:
            a = chem.ADDUCTS[an]
            neutral = a.neutral(mz)
            if neutral <= 0:
                continue
            for comp, mm, _ in chem.generate_formulas(neutral, limits=lim, tol_abs=chem.tol_da(mz, tol, tol_u)):
                fails = chem.golden_rules(comp, mm, relax)
                if rules and fails:
                    continue
                ion = a.ion_formula(comp)
                if min(ion.values(), default=0) < 0:
                    continue
                theo = a.mz(mm)
                row = {"Formula": chem.format_formula(comp), "Adduct": an, "Ion formula": chem.format_formula(ion),
                       "Theoretical m/z": theo, "ppm error": chem.ppm(mz, theo), "Error (mDa)": (mz - theo) * 1000,
                       "RDBE": chem.rdbe(comp),
                       "Golden rules": "pass" if not fails else "; ".join(fails)}
                if observed:
                    row["Isotope score"] = chem.isotope_score(chem.isotope_pattern(ion, a.charge, 0.05), observed)
                rows.append(row)
    if not rows:
        st.warning("No formula found. Widen the tolerance or element ranges, or try other adducts.")
        return
    res = pd.DataFrame(rows)
    res["Score"] = np.exp(-(res["Error (mDa)"] / (1000 * chem.tol_da(mz, tol, tol_u))) ** 2 / 2) * (res["Isotope score"].fillna(0.5) if observed else 1)
    res = res.sort_values(["Score"], ascending=False).reset_index(drop=True)
    res.index += 1
    st.success(f"{len(res)} candidate formula(s). Ranked by mass error"
               + (" and isotope-pattern agreement." if observed else "; add isotope peaks to improve the ranking."))
    st.dataframe(res.head(200).style.format({"Theoretical m/z": "{:.5f}", "ppm error": "{:+.2f}",
                                             "Error (mDa)": "{:+.3f}", "RDBE": "{:g}",
                                             "Isotope score": "{:.3f}", "Score": "{:.3f}"}, na_rep=""))
    download_df(res, "formula_candidates")
    st.caption("Exact mass alone rarely gives a single formula above ~300 Da; isotope peaks (especially M+1/M+2 for "
               "C, S, Cl, Br) and MS/MS fragments narrow the list. Identification confidence: level 4 "
               "(unequivocal formula) at best from this step (Schymanski et al., 2014).")


def mass_difference():
    st.caption("Explain the mass difference between two ions — e.g. a parent compound and a suspected "
               "transformation product or metabolite, or a precursor and a fragment (neutral loss).")
    c1, c2, c3 = st.columns(3)
    m1 = c1.number_input("m/z 1 (e.g. parent)", 0.0, value=237.1022, format="%.5f", key="md_1")
    m2 = c2.number_input("m/z 2 (e.g. product)", 0.0, value=253.0972, format="%.5f", key="md_2")
    tol, tol_u = tolerance_input(c3, "Tolerance", "md_tol")
    d = m2 - m1
    tol_da = chem.tol_da(max(m1, m2), tol, tol_u)
    st.metric("Mass difference (2 − 1)", f"{d:+.5f} Da")
    rows = []
    for name in chem.TRANSFORMATIONS:
        delta = chem.transformation_delta(name)
        if abs(delta - d) <= tol_da:
            rows.append({"Explanation": name, "Theoretical Δ": delta, "Error (mDa)": (d - delta) * 1000})
    for f, desc in chem.neutral_losses().items():
        delta = -chem.monoisotopic_mass(chem.parse_formula(f))
        if abs(delta - d) <= tol_da:
            rows.append({"Explanation": f"Loss of {f} ({desc})", "Theoretical Δ": delta, "Error (mDa)": (d - delta) * 1000})
    if rows:
        st.success("Matches with known transformations / neutral losses:")
        st.dataframe(pd.DataFrame(rows).style.format({"Theoretical Δ": "{:+.5f}", "Error (mDa)": "{:+.2f}"}),
                     hide_index=True)
    else:
        st.info("No common transformation or neutral loss matches within the tolerance.")
    if abs(d) > 1:
        st.markdown("**Formulas that fit the difference** (gain if positive, loss if negative)")
        lim = {"C": (0, 15), "H": (0, 30), "N": (0, 4), "O": (0, 8), "S": (0, 2), "P": (0, 1), "Cl": (0, 2),
               "F": (0, 3), "Br": (0, 1)}
        cands = chem.generate_formulas(abs(d), tol * max(m1, m2) / abs(d), lim, 200)
        tab = pd.DataFrame([{"Formula": ("+" if d > 0 else "−") + chem.format_formula(c), "Mass": mm,
                             "Error (mDa)": (abs(d) - mm) * 1000} for c, mm, _ in cands])
        if len(tab):
            st.dataframe(tab.head(30).style.format({"Mass": "{:.5f}", "Error (mDa)": "{:+.2f}"}), hide_index=True)
            download_df(tab, "mass_difference_formulas")
    with st.expander("All transformations in the table"):
        st.dataframe(pd.DataFrame([{"Transformation": k, "Δ mass": chem.transformation_delta(k)}
                                   for k in chem.TRANSFORMATIONS]).style.format({"Δ mass": "{:+.5f}"}), hide_index=True)


def formula_page():
    sub = st.radio("Tool", ["Formula → m/z & isotopes", "m/z → formula", "Mass difference / neutral loss"],
                   horizontal=True, key="fc_tool", label_visibility="collapsed")
    if sub.startswith("Formula"):
        formula_to_mz()
    elif sub.startswith("m/z"):
        mz_to_formula()
    else:
        mass_difference()


# ---------------------------------------------------------------- fragments of a peak

FRAG_COLORS = ["#d1495b", "#2a9d8f", "#e9c46a", "#6d597a", "#f4a261", "#3a86ff", "#8ac926", "#ff006e", "#8338ec",
               "#fb5607"]


def fragments_page():
    if not runs():
        st.info("Load a file under *Import & convert files* first.")
        return
    st.caption("Checks the fragments of one chromatographic peak. JILFEMA finds the MS/MS scans of the peak — DDA, "
               "PRM/ToF-MRM or DIA scans that selected the precursor, or the high-energy scans of MSᴱ / All Ions — "
               "and plots the chromatograms of its main fragments with the precursor's. Real fragments co-elute "
               "with the precursor (same apex, correlation ≥ 0.8); interferences do not. Fragments are annotated "
               "with sub-formulas of the precursor and neutral losses.")
    c1, c2, c3 = st.columns(3)
    name = c1.selectbox("File", list(runs()), key="fr_run")
    run = runs()[name]
    how = c2.radio("Precursor", ["m/z", "formula + adduct"], horizontal=True, key="fr_how")
    formula = None
    if how == "m/z":
        prec = c3.number_input("Precursor m/z", 0.0, value=195.0877, format="%.5f", key="fr_mz")
        f_txt = st.text_input("Precursor formula (optional, for fragment formulas), neutral", "", key="fr_formula",
                              placeholder="C8H10N4O2")
        add_name = st.selectbox("Adduct of the precursor ion", list(chem.ADDUCTS), key="fr_add1") if f_txt else None
    else:
        f_txt = c3.text_input("Formula (neutral)", "C8H10N4O2", key="fr_formula2")
        add_name = st.selectbox("Adduct", list(chem.ADDUCTS), key="fr_add2")
        prec = None
    if f_txt:
        try:
            comp = chem.parse_formula(f_txt)
            add = chem.ADDUCTS[add_name]
            formula = add.ion_formula(comp)
            if prec is None:
                prec = add.mz(chem.monoisotopic_mass(comp))
                st.caption(f"Precursor m/z {prec:.5f} ({chem.format_formula(formula)})")
        except (ValueError, KeyError) as e:
            st.error(str(e))
            return
    rts = [s.rt for s in run.spectra if np.isfinite(s.rt)]
    if not rts or prec is None:
        st.warning("This file has no retention times or no precursor was given.")
        return
    c1, c2, c3, c4 = st.columns(4)
    rt = c1.number_input("Peak RT (min)", float(min(rts)), float(max(rts)), float(np.median(rts)), 0.01,
                         key="fr_rt")
    win = c2.number_input("RT window (± min)", 0.05, 5.0, 0.5, 0.05, key="fr_win")
    with c3:
        tol, tol_u = tolerance_input(st, "Tolerance", "fr_tol", default=10.0)
    nfr = c4.number_input("Number of fragments", 1, 10, 3, key="fr_n")
    manual = st.text_input("…or check these fragment m/z (comma-separated)", key="fr_manual",
                           placeholder="138.0662, 110.0713, 83.0604")
    try:
        fixed = [float(x) for x in manual.replace(";", ",").split(",") if x.strip()] if manual.strip() else None
        if fixed is not None and (not np.isfinite(fixed).all() or any(m<=0 for m in fixed)):
            raise ValueError("Fragment masses must be finite positive numbers.")
    except ValueError as exc:
        st.error(f"Invalid fragment m/z list: {exc}")
        return
    from jilfema.modules.acquisition_controls import function_roles
    polarities=sorted({scan.polarity for scan in run.spectra if scan.polarity})
    with st.expander("Acquisition roles · polarity, survey and MSᴱ"):
        pol=st.selectbox("Fragment evidence polarity",polarities or ["Unknown"],key="fr_polarity")
        polarity_scope=None if pol=="Unknown" else pol
        survey_function,mse_functions=function_roles(run,f"fr_roles_{name}",polarity_scope)
    sources=acq.fragment_sources(run,prec,rt-win,rt+win,survey_function=survey_function,
                                 mse_functions=mse_functions,polarity=polarity_scope)
    if not sources:
        st.info("No matching fragment scans. Check precursor, RT, polarity and MSᴱ function roles.")
        return
    labels=[label for label,_ in sources]
    source_label=st.selectbox("Fragment acquisition / collision energy",labels,key="fr_source")
    label,scans=sources[labels.index(source_label)]
    with st.spinner("Extracting fragment chromatograms…"):
        res = acq.fragment_check(run,prec,rt,win,tol,tol_u,int(nfr),fixed,source=(scans,label),
                                 survey_function=survey_function,polarity=polarity_scope)
    st.write(f"Fragment scans: **{res['how']}**")
    if res["ms1"] is None and not res["fragments"]:
        st.warning("No scans of this precursor in the RT window. Check the m/z, the retention time and the "
                   "acquisition mode (see *Acquisition modes* in the Data viewer).")
        return
    norm = st.checkbox("Normalise each trace to its maximum", True, key="fr_norm")
    fig = go.Figure()
    if res["ms1"] is not None:
        t, y = res["ms1"]
        fig.add_scatter(x=t, y=y / y.max() * 100 if norm and y.max() > 0 else y, mode="lines",
                        name=f"precursor {prec:.4f}", line=dict(color="#222", width=3))
    for i, (m, t, y) in enumerate(res["fragments"]):
        fig.add_scatter(x=t, y=y / y.max() * 100 if norm and y.max() > 0 else y, mode="lines",
                        name=f"fragment {m:.4f}", line=dict(color=FRAG_COLORS[i % 10], width=2, dash="dot"))
    fig.add_vline(x=rt, line_dash="dash", line_color="#999")
    fig.update_layout(title=f"Precursor and fragment chromatograms — {prec:.4f}", xaxis_title="Retention time (min)",
                      yaxis_title="Relative intensity (%)" if norm else "Intensity", height=440,
                      legend=dict(orientation="h", y=-0.25))
    show_fig(fig)
    tab = res["table"].copy()
    if len(tab):
        expl, forms = [], []
        losses = {f: d for f, d in chem.neutral_losses().items()}
        for _, r in tab.iterrows():
            hits = [f"{f} ({d})" for f, d in losses.items()
                    if abs(chem.monoisotopic_mass(chem.parse_formula(f)) - r["Neutral loss (Da)"]) <= 0.005]
            expl.append(", ".join(hits[:2]))
            if formula:
                sub = chem.subformulas(formula, r["Fragment m/z"], chem.tol_da(r["Fragment m/z"], tol, tol_u) + 0.001)
                forms.append(", ".join(f"{chem.format_formula(f)}⁺ ({e:+.2f} mDa)" for f, _, e in sub[:2]))
        if formula:
            tab["Fragment formula (sub-formula of precursor)"] = forms
        tab["Known neutral loss"] = expl
        n_ok = int(tab["Co-elutes"].sum())
        (st.success if n_ok >= min(3, len(tab)) else st.warning)(
            f"{n_ok} of {len(tab)} fragment(s) co-elute with the precursor (r ≥ 0.8, apex within 6 s).")
        st.dataframe(tab.style.format({"Fragment m/z": "{:.5f}", "Relative intensity (%)": "{:.1f}",
                                       "Correlation with precursor": "{:.3f}", "Apex shift (s)": "{:+.1f}",
                                       "Neutral loss (Da)": "{:.4f}"}), hide_index=True)
        download_df(tab, "fragment_check")
    if res["apex_spectrum"] is not None:
        mz, it, art = res["apex_spectrum"]
        sp = msio.Spectrum(mz=mz, intensity=it, ms_level=2, rt=art, centroided=True, precursor_mz=prec)
        st.session_state["lib_query"] = (sp, f"fragment spectrum of {prec:.4f} at {art:.2f} min ({name})")
        f2 = spectrum_fig(sp, f"Fragment spectrum at {art:.2f} min ({res['how']})", top=0, rel=True)
        for i, (m, _, _) in enumerate(res["fragments"]):
            f2.add_vline(x=m, line_dash="dot", line_color=FRAG_COLORS[i % 10], annotation_text=f"{m:.4f}")
        if prec:
            f2.add_vline(x=prec, line_dash="dash", line_color="#222", annotation_text="precursor")
        show_fig(f2)
    if res["apex_spectrum"] is not None:
        st.caption("This fragment spectrum can be searched in your libraries: open *📚 Spectral library search* → "
                   "*Search one spectrum* → source *Fragments of a peak*.")
    st.caption("Identification confidence (Schymanski et al. 2014): ≥ 3 co-eluting fragments explained by the "
               "candidate structure support level 3 (tentative candidate); level 2 needs a library or diagnostic "
               "match, level 1 a reference standard measured on the same system.")


# ---------------------------------------------------------------- spectral library search

def library_page():
    st.caption("Identify MS/MS spectra by searching spectral libraries on this computer: free MassBank, MoNA and GNPS "
               "libraries, your in-house library, or your licensed NIST MS/MS library exported to MSP. Libraries are "
               "imported once (indexed under ~/.jilfema/libraries) and searched offline.")
    st.info("Library scores rank candidate spectra. Verify acquisition, fragments and retention time before assigning an identity.")
    tab1, tab2, tab3 = st.tabs(["Libraries", "Search one spectrum", "Search all MS/MS of a file"])
    with tab1:
        library_manager()
    have = mslib.installed()
    with tab2:
        if not have:
            st.info("Import a library first (tab *Libraries*).")
        else:
            library_search_one(have)
    with tab3:
        if not have:
            st.info("Import a library first (tab *Libraries*).")
        else:
            library_search_batch(have)


def library_manager():
    from jilfema.modules.ms_sources_page import panel as sources_panel
    sources_panel('lib_sources', download_susdat=False)
    have = mslib.installed()
    if have:
        st.dataframe(pd.DataFrame({"Library": list(have), "Spectra": list(have.values())}), hide_index=True)
        c1, c2 = st.columns([2, 1])
        rm = c1.selectbox("Remove a library", ["—"] + list(have), key="lib_rm")
        if rm != "—" and c2.button("Remove", key="lib_rm_btn"):
            mslib.remove(rm)
            st.rerun()
    else:
        st.info("No library imported yet.")
    st.subheader("Import a library file (MSP, MGF, also .gz, or MassBank records)")
    c1, c2 = st.columns([3, 1])
    path = c1.text_input("Path to the file (or a folder of MassBank .txt records) on this computer", key="lib_path",
                         placeholder=r"C:\Libraries\MassBank_NISTformat.msp" if not IS_BROWSER else "")
    lname = c2.text_input("Name (optional)", key="lib_name")
    up = None if path else st.file_uploader("…or upload (small libraries; MassBank records as .txt or a .zip of them)",
                                            type=["msp", "mgf", "gz", "txt", "zip"], key="lib_up")
    if st.button("Import", key="lib_import", type="primary", disabled=not (path or up)):
        src = path.strip().strip('"') if path else msio.bytes_to_tempfile(up.getvalue(), "_" + up.name)
        bar = st.progress(0.0, text="Reading the library (large libraries take a few minutes)…")
        try:
            n = mslib.build_index(src, lname or (None if path else os.path.splitext(up.name)[0]),
                                  progress=lambda f: bar.progress(float(f)))
            st.success(f"Imported **{n}** ({mslib.installed().get(n, 0):,} spectra).")
        except (OSError, ValueError) as err:
            st.error(str(err))
        finally:
            bar.empty()
    with st.expander("📥 Where to get libraries (free and NIST)"):
        st.dataframe(pd.DataFrame(mslib.SOURCES).drop(columns="File"), hide_index=True,
                     column_config={"Page": st.column_config.LinkColumn("Download page")})
        st.caption("Download the MSP file from the page and import it above. Check each library's licence before "
                   "publishing results or redistributing spectra; NIST is commercial and needs your own licence — "
                   "export it to MSP with NIST's lib2nist program.")
        if not IS_BROWSER:
            free = [s_ for s_ in mslib.SOURCES if s_["File"]]
            pick = st.selectbox("Or download directly (online add-on — needs internet once)",
                                ["—"] + [s_["Library"] for s_ in free], key="lib_dl_pick")
            if pick != "—":
                url = st.text_input("File link (edit if the link has moved)",
                                    next(s_["File"] for s_ in free if s_["Library"] == pick), key=f"lib_dl_url_{pick}")
                if st.button("Download and import", key="lib_dl_btn"):
                    bar = st.progress(0.0, text="Downloading…")
                    try:
                        f = mslib.download(url, progress=lambda x: bar.progress(float(x), text="Downloading…"))
                        bar.progress(0.0, text="Indexing…")
                        n = mslib.build_index(f, pick.split(" ")[0], progress=lambda x: bar.progress(float(x),
                                                                                                     text="Indexing…"))
                        st.success(f"Downloaded and imported {n}. The download is recorded in "
                                   "~/.jilfema/online_log.txt (address, size, SHA-256 checksum).")
                    except Exception as err:  # noqa: BLE001 - network or format problems are shown to the user
                        st.error(f"Download failed ({err}). Download the file from the page in your browser and "
                                 "import it with the path above.")
                    finally:
                        bar.empty()


def _search_settings(key):
    c1, c2, c3 = st.columns(3)
    with c1:
        ptol, pu = tolerance_input(st, "Precursor tolerance", f"{key}_ptol", default=10.0)
    with c2:
        ftol, fu = tolerance_input(st, "Fragment tolerance", f"{key}_ftol", default=10.0, unit="mDa")
    method = c3.selectbox("Score", list(mslib.SCORE_METHODS), key=f"{key}_method",
                          help="Entropy and square-root-intensity cosine give similarity scores, not identification probabilities. Compare settings on your standards.")
    c1, c2, c3 = st.columns(3)
    min_score = c1.slider("Minimum score", 0.0, 1.0, 0.5, 0.05, key=f"{key}_min")
    min_matched = c2.number_input("Minimum matched peaks", 1, 20, 3, key=f"{key}_mp",
                                  help="At least 3 matched fragments is a common requirement for a reliable hit.")
    pol = c3.radio("Polarity", ["from the spectrum", "positive", "negative", "any"], horizontal=True, key=f"{key}_pol")
    with st.expander("Spectrum preparation"):
        c1, c2 = st.columns(2)
        noise = c1.number_input("Remove peaks below (% of base peak)", 0., 100., 1., .1, key=key+"_noise")
        exclusion = c2.number_input("Exclude precursor region (Da below precursor)", 0., 100., 1.6, .1,
                                    key=key+"_exclude")
        st.caption("0 Da keeps the precursor region. Peaks above precursor minus this value are removed. Check this setting for multiply charged ions. Peaks within twice the fragment tolerance are merged before scoring.")
    return dict(noise=noise/100, precursor_exclusion=exclusion, precursor_tol=ptol, precursor_unit=pu, tol=ftol, unit=fu, method=method, min_score=min_score,
                min_matched=int(min_matched)), pol


def _polarity_code(choice, spectrum):
    if choice == "positive":
        return 1
    if choice == "negative":
        return -1
    if choice == "from the spectrum":
        return {"positive": 1, "negative": -1}.get(getattr(spectrum, "polarity", ""), 0)
    return 0


def _library_columns(table, key, default):
    with st.expander("Table columns"):
        choices = list(table.columns)
        if key in st.session_state:
            st.session_state[key] = [c for c in st.session_state[key] if c in choices]
        return st.multiselect("Columns to display", choices, [c for c in default if c in choices], key=key)


def library_search_one(have):
    libs = st.multiselect("Libraries", list(have), default=list(have), key="lib_use")
    if not libs:
        return
    choices = ["Spectrum from a loaded file", "Type or paste peaks"]
    if st.session_state.get("lib_query"):
        choices.insert(0, "Fragments of a peak (last check)")
    src = st.radio("Query", choices, horizontal=True, key="lib_src")
    query = None
    if src.startswith("Fragments"):
        query, label = st.session_state["lib_query"]
        st.caption(f"Query: {label}")
        st.warning("For MSᴱ / all-ions data, co-elution can associate fragments from several compounds. Inspect fragment association before interpreting a library match.")
    elif src.startswith("Spectrum"):
        if not runs():
            st.info("Load a file under *Import & convert files*.")
            return
        rn = st.selectbox("File", list(runs()), key="lib_q_run")
        ms2 = [s_ for _, s_ in libreview.scans(runs()[rn])]
        if not ms2:
            st.info("This file has no MS/MS spectra with a precursor. For MSᴱ / All-ions data use *🧩 Fragments of a "
                    "peak* first; its fragment spectrum can then be searched here.")
            return
        if len(ms2) > 5000:
            st.caption("The single-spectrum picker shows the first 5,000 spectra. Use batch search for the full selection.")
        labels = [f"{i + 1} · {spectrum_label(rn, s_)}" for i, s_ in enumerate(ms2[:5000])]
        query = ms2[labels.index(st.selectbox("MS/MS spectrum", labels, key="lib_q_spec"))]
    else:
        c1, c2 = st.columns([1, 2])
        pmz = c1.number_input("Precursor m/z", 0.0, value=195.0877, format="%.5f", key="lib_q_pmz")
        txt = c2.text_area("Peaks: 'm/z intensity' per line", key="lib_q_peaks", height=120,
                           placeholder="138.0662 1000\n110.0713 450\n83.0604 200")
        pk = parse_peaks(txt)
        if not pk:
            return
        a = np.array(pk)
        query = msio.Spectrum(mz=a[:, 0], intensity=a[:, 1], ms_level=2, precursor_mz=pmz)
    settings, pol = _search_settings("lib1")
    try:
        loaded = [mslib.Library(n) for n in libs]
        with st.spinner("Searching…"):
            hits = mslib.search(loaded, query.mz, query.intensity, query.precursor_mz,
                               polarity=_polarity_code(pol, query), top=20, **settings)
    except (ValueError, OSError) as exc:
        st.error(f"Search unavailable. {exc}")
        return
    if hits.empty:
        st.warning("No candidate passed these thresholds. Check polarity, precursor/adduct, collision energy, spectrum preparation and library coverage. Validate any tolerance change against your method.")
        return
    best = hits.iloc[0]
    st.info(
        f"Top candidate: **{best['Name']}** ({best['Formula']}, {best['Adduct']}) — score {best['Score']:.3f}, "
        f"{best['Matched peaks']} matched peaks, Δ precursor {best['Δ precursor (ppm)']:+.1f} ppm.")
    show = hits.drop(columns="_index")
    visible = _library_columns(show, "lib_single_columns", ["Score", "Matched peaks", "Name", "Adduct",
                               "Query coverage (%)", "Reference coverage (%)", "Δ precursor (ppm)", "Library", "CE"])
    st.dataframe(show[visible].style.format({"Score": "{:.3f}", "Library precursor": "{:.4f}", "Δ precursor (ppm)": "{:+.1f}"}),
                 hide_index=True)
    download_df(show, "library_hits")
    import json
    from jilfema import __version__
    from jilfema.ms.diagnostics import clean
    record = {"Schema": "JILFEMA spectral search 1", "JILFEMA": __version__, "Settings": settings,
              "Polarity choice": pol, "Libraries": libs,
              "Query": {"Precursor m/z": query.precursor_mz, "RT (min)": query.rt,
                        "MS level": query.ms_level, "Function": query.function, "Polarity": query.polarity,
                        "Scan": query.scan_id, "m/z": query.mz.tolist(), "Intensity": query.intensity.tolist()},
              "Candidates": show.to_dict("records")}
    st.download_button("Download spectrum and search record", json.dumps(clean(record), allow_nan=False, indent=2),
                       "spectrum_search_record.json", "application/json", key="lib1_record")
    pick = st.selectbox("Mirror plot with", [f"{i + 1}. {r['Name']} ({r['Library']})" for i, r in hits.iterrows()],
                        key="lib_mirror")
    h = hits.iloc[int(pick.split(".")[0]) - 1]
    lib = next(lb for lb in loaded if lb.name == h["Library"])
    lmz, lint = lib.peaks(int(h["_index"]))
    ref = msio.Spectrum(mz=lmz, intensity=lint, ms_level=2, precursor_mz=lib.prec[int(h["_index"])], centroided=True)
    processed = st.radio("Mirror peak lists", ["Scored peaks", "Original peaks"], horizontal=True, key="lib_plot_peaks")
    if processed == "Scored peaks":
        def prepare(s):
            mz, intensity = mslib.prepared(s.mz, s.intensity, s.precursor_mz, settings["tol"], settings["unit"],
                                         settings["noise"], settings["precursor_exclusion"])
            return msio.Spectrum(mz=mz, intensity=intensity, ms_level=2, precursor_mz=s.precursor_mz)
        query, ref = prepare(query), prepare(ref)
    show_fig(spectrum_fig(query, "Query · " + processed.lower(), top=8, rel=True, mirror=ref,
                          mirror_title=f"Reference · {h['Name']}"), key="lib_match_mirror")
    st.caption("Coverage is the share of intensity matched after cleaning. Check both spectra and the alternatives. Scores are not probabilities, NIST match factors or automatic confidence assignments. Unknown polarity and collision energy require review. Confirm with a measured reference standard for level 1.")


def library_search_batch(have):
    available = runs()
    if not available:
        st.info("Load a file with precursor-linked MS/MS. For MSᴱ / all-ions data use Fragments of a peak first.")
        return
    libs = st.multiselect("Libraries", list(have), default=list(have), key="lib_b_use")
    rn = st.selectbox("File", list(available), key="lib_b_run")
    spectra = libreview.scans(available[rn])
    functions = sorted({s.function for _, s in spectra}, key=str)
    function = st.selectbox("Acquisition function", [None] + functions,
                            format_func=lambda value: "All MS/MS functions" if value is None else str(value),
                            key="lib_b_function")
    spectra = [(i, s) for i, s in spectra if function is None or s.function == function]
    st.caption(f"{len(spectra)} precursor-linked MS/MS spectra in this selection. The scan outcomes retain unmatched spectra.")
    if not spectra or not libs:
        return
    settings, pol = _search_settings("libb")
    maximum = min(len(spectra), 100000)
    if st.session_state.get("lib_b_max", 1) > maximum:
        st.session_state["lib_b_max"] = maximum
    max_n = st.number_input("Search at most this many spectra (most intense first)", 1, maximum,
                            min(maximum, 500), key="lib_b_max")
    top = st.number_input("Candidate spectra retained per scan", 1, 20, 3, key="lib_b_top")
    order = sorted(spectra, key=lambda pair: -np.nan_to_num(pair[1].tic, nan=0.))[:int(max_n)]
    try:
        identity = libreview.signature(rn, order, libs, settings, pol, int(top))
        if st.button("Search all", key="lib_b_go", type="primary"):
            st.session_state.pop("lib_batch_review", None)
            loaded = [mslib.Library(n) for n in libs]
            bar = st.progress(0.)
            try:
                summary, candidates = libreview.batch(loaded, order, settings, pol, int(top), bar.progress)
            finally:
                bar.empty()
            st.session_state["lib_batch_review"] = (identity, summary, candidates)
    except (OSError, ValueError) as exc:
        st.error(f"Search unavailable. {exc}")
        return
    saved = st.session_state.get("lib_batch_review")
    if saved is None:
        return
    if saved[0] != identity:
        st.info("File, spectra, library or search settings changed. Run Search all to refresh the results.")
        return
    summary, candidates = saved[1:]
    st.write(f"**{summary['Search outcome'].eq('Candidate match').sum()} of {len(summary)} searched spectra have candidates.**")
    st.caption(f"{len(spectra) - len(summary)} eligible spectra were outside the selected search limit. Repeated names can represent different peaks, functions or isomers.")
    st.dataframe(summary, hide_index=True)
    download_df(summary, "library_scan_outcomes")
    if not candidates.empty:
        st.markdown("**Candidate spectra · retain alternatives for review**")
        columns = _library_columns(candidates, "lib_batch_columns", ["Spectrum index", "RT (min)", "Function", "Rank", "Name",
                                    "Score", "Matched peaks", "Query coverage (%)", "Library"])
        st.dataframe(candidates[columns], hide_index=True)
        download_df(candidates, "library_batch_candidates")
    import json
    from jilfema import __version__
    record = {"JILFEMA": __version__, "File": rn, "Fingerprint": identity, "Settings": settings,
              "Polarity": pol, "Libraries": libs, "Eligible scans": len(spectra), "Searched scans": len(summary),
              "Candidates per scan": int(top)}
    st.download_button("Download search settings", json.dumps(record, indent=2), "library_search_settings.json",
                       "application/json", key="lib_b_settings_export")
    st.caption("Candidate matches need review of fragments, retention time and acquisition conditions. No match does not establish absence. MSᴱ high-energy scans without an isolated precursor need fragment association first.")


# ---------------------------------------------------------------- MRM / SIR

def mrm_page():
    traces = [(rn, c) for rn, r in runs().items() for c in r.chromatograms
              if getattr(c, "is_transition", False) or getattr(c, "is_sim", False)]
    if not traces:
        st.info("No MRM/SRM or SIR/SIM chromatograms loaded. Triple-quadrupole MRM data (Waters Xevo TQ, Agilent "
                "6400) and SIR/SIM channels arrive as chromatograms in mzML: convert the raw files with msconvert "
                "(*Import & convert files → Vendor raw files*) and open the mzML here. ToF-MRM and PRM data are MS/MS "
                "spectra — use *🧩 Fragments of a peak* for those.")
        return
    files = sorted({rn for rn, _ in traces})
    name = st.selectbox("File", files, key="mrm_run")
    chroms = [c for rn, c in traces if rn == name]
    rows = [{"Trace": c[0], "Type": "MRM" if c.is_transition else "SIR/SIM",
             "Q1 (precursor)": c.q1, "Q3 (product)": c.q3, "CE (eV)": c.ce, "Max intensity": float(np.max(c[3]))}
            for c in chroms]
    tt = pd.DataFrame(rows)
    st.dataframe(tt.style.format({"Q1 (precursor)": "{:.3f}", "Q3 (product)": "{:.3f}", "CE (eV)": "{:g}",
                                  "Max intensity": "{:.3g}"}, na_rep="—"), hide_index=True, height=220)
    q1s = sorted({round(c.q1, 2) for c in chroms if np.isfinite(c.q1)})
    c1, c2 = st.columns([1, 2])
    group = c1.selectbox("Compound (precursor Q1)", ["all"] + q1s, key="mrm_q1")
    sel = [c for c in chroms if group == "all" or (np.isfinite(c.q1) and round(c.q1, 2) == group)]
    labels = [c[0] for c in sel]
    pick = c2.multiselect("Transitions", labels, default=labels[:6], key=f"mrm_pick_{group}")
    sel = [c for c in sel if c[0] in pick]
    if not sel:
        return
    t_all = np.concatenate([c[2] for c in sel]);t_all=t_all[np.isfinite(t_all)]
    if not len(t_all) or t_all.max()<=t_all.min():
        st.info('These transitions have no finite RT span to integrate. Choose a trace with at least two distinct retention times.');return
    c1, c2, c3 = st.columns(3)
    mode = c1.radio("Integration window", ["Around the highest peak", "Manual"], key="mrm_mode")
    if mode == "Manual":
        lo, hi = c2.slider("RT range (min)", float(t_all.min()), float(t_all.max()),
                           (float(t_all.min()), float(t_all.max())), key="mrm_rng")
        hw = None
    else:
        hw = c2.number_input("Half width (min)", 0.02, 2.0, 0.15, 0.01, key="mrm_hw")
        lo = hi = None
    base = c3.radio("Baseline", ["linear", "none"], key="mrm_base")

    def gkey(c):
        return round(c.q1, 2) if np.isfinite(c.q1) else c[0]

    def windows(cs):
        """Integration window per compound (precursor): manual range, or around that compound's highest trace."""
        if mode == "Manual":
            return {gkey(c): (lo, hi) for c in cs}
        w = {}
        for c in cs:
            k = gkey(c)
            if k not in w or np.max(c[3]) > w[k][2]:
                w[k] = (*acq.auto_window(c[2], c[3], hw), np.max(c[3]))
        return {k: v[:2] for k, v in w.items()}

    win = windows(sel)
    fig = go.Figure()
    res = []
    for i, c in enumerate(sel):
        cid, _, t, y = c
        fig.add_scatter(x=t, y=y, mode="lines", name=cid, line=dict(color=FRAG_COLORS[i % 10], width=1.6))
        a, b = win[gkey(c)]
        r = acq.integrate(t, y, a, b, base)
        res.append({"Compound (Q1)": gkey(c), "Trace": cid, "Q1": c.q1, "Q3": c.q3, "Window": f"{a:.2f}–{b:.2f}", **r})
    for a, b in set(win.values()):
        fig.add_vrect(x0=a, x1=b, fillcolor="rgba(42,157,143,0.10)", line_width=0)
    fig.update_layout(title=f"MRM / SIR chromatograms — {name}", xaxis_title="Retention time (min)",
                      yaxis_title="Intensity", height=440, legend=dict(orientation="h", y=-0.25))
    show_fig(fig)
    rt_ = pd.DataFrame(res)
    # ion ratio of each qualifier relative to the most intense (quantifier) transition of the same compound
    rt_["Ion ratio (vs quantifier, %)"] = 100 * rt_["Area (×min)"] / rt_.groupby("Compound (Q1)")["Area (×min)"].transform("max")
    rt_["Role"] = np.where(rt_["Ion ratio (vs quantifier, %)"] >= 99.999, "quantifier", "qualifier")
    st.dataframe(rt_.style.format({"Q1": "{:.3f}", "Q3": "{:.3f}", "Area (×min)": "{:.4g}", "Area (×s)": "{:.4g}",
                                   "Height": "{:.4g}", "Apex RT": "{:.3f}", "FWHM (s)": "{:.1f}", "S/N": "{:.1f}",
                                   "Ion ratio (vs quantifier, %)": "{:.1f}"}, na_rep="—"), hide_index=True)
    download_df(rt_, "mrm_integration")
    st.caption("Area by the trapezoid rule above a straight baseline between the window ends; S/N = height / "
               "(1.4826 × median absolute deviation of the trace outside the window). Each compound (precursor) gets "
               "its own window around its most intense transition (the quantifier); ion ratios of the qualifiers "
               "should agree with a reference standard within the tolerances of SANTE/11312/2021 (±30 % relative) "
               "or 2002/657/EC.")
    if st.button(f"Integrate the same transitions in all {len(files)} loaded file(s)", key="mrm_batch"):
        batch = []
        for rn in files:
            cmap = {c[0]: c for r_, c in traces if r_ == rn}
            present = [cmap[c[0]] for c in sel if c[0] in cmap]
            wins = windows(present)  # windows found per file, so small RT shifts between injections are followed
            row = {"File": rn}
            for c in sel:
                cc = cmap.get(c[0])
                row[c[0]] = (acq.integrate(cc[2], cc[3], *wins[gkey(cc)], base)["Area (×min)"] if cc is not None
                             else np.nan)
            batch.append(row)
        st.session_state["mrm_batch_table"] = pd.DataFrame(batch)
    bt = st.session_state.get("mrm_batch_table")
    if bt is not None:
        st.dataframe(bt.style.format(precision=4), hide_index=True)
        download_df(bt, "mrm_batch_areas")
        if st.button("Use this table as the data set (e.g. for *Calibration & validation*)", key="mrm_to_df"):
            st.session_state["df"] = bt
            st.session_state["data_name"] = "MRM peak areas"
            st.session_state["data_version"] = st.session_state.get("data_version", 0) + 1
            st.success("Loaded as the current data set — add a concentration column under *Data*, then use "
                       "*Calibration & validation*.")


# ---------------------------------------------------------------- mass defect tools

def _ion_list(df):
    """m/z (and optional RT, intensity, name) from the current spectrum, the loaded data table or pasted text."""
    src = st.radio("Ions from", ["Peaks of the spectrum in the Data viewer", "Data table (sidebar)", "Paste a list"],
                   horizontal=True, key="md_src")
    if src.startswith("Peaks"):
        s = st.session_state.get("ms_current_spectrum")
        if s is None or not len(s.mz):
            st.info("Open a spectrum in the Data viewer first, or choose another source.")
            return None
        return pd.DataFrame({"m/z": s.mz, "Intensity": s.intensity})
    if src.startswith("Data"):
        if df is None or df.empty:
            st.info("Load a feature table (e.g. m/z, RT, intensity columns) in the sidebar.")
            return None
        num = df.select_dtypes("number").columns.tolist()
        c1, c2, c3 = st.columns(3)
        mzc = c1.selectbox("m/z column", num, index=next((i for i, c in enumerate(num) if "mz" in c.lower().replace("/", "")), 0),
                           key="md_mzc")
        rtc = c2.selectbox("RT column (optional)", ["(none)"] + num, key="md_rtc")
        ic = c3.selectbox("Intensity column (optional)", ["(none)"] + num, key="md_ic")
        out = pd.DataFrame({"m/z": df[mzc].astype(float)})
        if rtc != "(none)":
            out["RT"] = df[rtc].astype(float)
        if ic != "(none)":
            out["Intensity"] = df[ic].astype(float)
        names = [c for c in df.columns if c not in num]
        if names:
            out.insert(0, "Name", df[names[0]].astype(str))
        return out.dropna(subset=["m/z"])
    txt = st.text_area("One ion per line: m/z [RT] [intensity]", key="md_txt", height=140,
                       placeholder="412.9664 7.1 2.3e5\n462.9632 7.9 1.1e5\n362.9696 6.2 8.0e4")
    rows = [r.replace(",", " ").split() for r in txt.splitlines() if r.strip()]
    try:
        vals = [[float(x) for x in r[:3]] for r in rows]
    except ValueError:
        st.error("Each line must start with numbers: m/z, then optionally RT and intensity.")
        return None
    if not vals:
        return None
    cols = ["m/z", "RT", "Intensity"][:max(len(v) for v in vals)]
    return pd.DataFrame([v + [np.nan] * (len(cols) - len(v)) for v in vals], columns=cols)


def mass_defect_page(df=None):
    st.caption("Kendrick mass defect (KMD) plots reveal homologous series — ions differing by repeats of a unit such as "
               "CF₂ (PFAS), CH₂ or C₂H₄O (ethoxylates) line up horizontally. The mass defect filter keeps ions whose "
               "mass defect is close to a parent compound's, a quick way to find metabolites and transformation products.")
    ions = _ion_list(st.session_state.get("df"))
    if ions is None or ions.empty:
        return
    tab1, tab2 = st.tabs(["Kendrick mass defect", "Mass defect filter"])
    with tab1:
        c1, c2, c3, c4 = st.columns(4)
        base = c1.selectbox("Repeating unit", list(mstools.KMD_BASES) + ["Custom formula"], key="md_base")
        unit = mstools.KMD_BASES.get(base) or c1.text_input("Formula of the unit", "C2H2O", key="md_custom")
        kmd_tol = c2.number_input("KMD tolerance (mDa)", 0.1, 20.0, 2.0, 0.5, key="md_kmdtol") / 1000
        min_n = c3.number_input("Minimum series length", 2, 20, 3, key="md_minn")
        xaxis = c4.radio("X axis", ["m/z", "Kendrick mass"], key="md_x")
        try:
            km, kmd = mstools.kendrick(ions["m/z"], unit)
        except ValueError as e:
            st.error(str(e))
            return
        t = ions.copy()
        t["Kendrick mass"], t["KMD"] = km, kmd
        t["Series"] = mstools.homologue_series(t["m/z"].to_numpy(), unit, kmd_tol, int(min_n))
        t["Series"] = np.where(t["Series"] >= 0, "S" + (t["Series"] + 1).astype(str), "—")
        size = None
        if "Intensity" in t and t["Intensity"].notna().any():
            size = np.clip(np.sqrt(t["Intensity"] / t["Intensity"].max()) * 22, 4, 22)
        fig = go.Figure()
        for i, (sname, g) in enumerate(t.groupby("Series")):
            fig.add_scatter(x=g[xaxis], y=g["KMD"], mode="markers+lines" if sname != "—" else "markers",
                            name=sname if sname != "—" else "not in a series",
                            marker=dict(size=size[g.index] if size is not None else 8,
                                        color="#bbbbbb" if sname == "—" else None, line=dict(color="white", width=0.5)),
                            line=dict(width=1, dash="dot"),
                            hovertemplate="m/z %{customdata:.4f}<br>KMD %{y:.4f}<extra>" + sname + "</extra>",
                            customdata=g["m/z"])
        fig.update_layout(title=f"Kendrick mass defect ({unit} base)", xaxis_title=xaxis,
                          yaxis_title=f"KMD ({unit})", height=520)
        show_fig(fig)
        series = t[t["Series"] != "—"].groupby("Series").agg(Members=("m/z", "size"), **{"KMD": ("KMD", "mean"),
                                                             "m/z from": ("m/z", "min"), "m/z to": ("m/z", "max")})
        st.write(f"**{len(series)} homologous series** with ≥ {min_n} members (KMD within ±{kmd_tol * 1000:g} mDa, "
                 f"spaced by whole {unit} units).")
        if len(series):
            st.dataframe(series.style.format(precision=4))
        st.dataframe(t.style.format({"m/z": "{:.5f}", "Kendrick mass": "{:.5f}", "KMD": "{:.5f}"}, precision=3),
                     hide_index=True, height=260)
        download_df(t, "kendrick_mass_defect")
        st.caption("KM = m/z × round(M_unit)/M_unit; KMD = round(KM) − KM (Hughey et al. 2001). For PFAS the CF₂ "
                   "base is standard; members of a series also elute in order of chain length.")
    with tab2:
        c1, c2, c3, c4 = st.columns(4)
        parent = c1.number_input("Parent m/z", 0.0, value=float(ions["m/z"].median()), format="%.5f", key="mdf_parent")
        win = c2.number_input("Mass defect window (± mDa)", 1.0, 500.0, 50.0, 5.0, key="mdf_win")
        lo = c3.number_input("Mass range below parent (Da)", 0.0, 2000.0, 50.0, key="mdf_lo")
        hi = c4.number_input("Mass range above parent (Da)", 0.0, 2000.0, 200.0, key="mdf_hi")
        keep = mstools.mass_defect_filter(ions["m/z"], parent, win, (-lo, hi))
        t = ions.copy()
        t["Mass defect (mDa)"] = mstools.mass_defect(t["m/z"]) * 1000
        t["Δm from parent"] = t["m/z"] - parent
        t["Passes filter"] = keep
        fig = go.Figure()
        md0 = mstools.mass_defect(parent) * 1000
        fig.add_shape(type="rect", x0=parent - lo, x1=parent + hi, y0=md0 - win, y1=md0 + win,
                      fillcolor="rgba(42,157,143,0.12)", line=dict(width=0))
        for flag, col, name in ((False, "#bbbbbb", "outside the filter"), (True, "#2a9d8f", "passes the filter")):
            g = t[t["Passes filter"] == flag]
            fig.add_scatter(x=g["m/z"], y=g["Mass defect (mDa)"], mode="markers", name=name,
                            marker=dict(color=col, size=8))
        fig.add_scatter(x=[parent], y=[md0], mode="markers", name="parent", marker=dict(color="#d1495b", size=13,
                                                                                        symbol="star"))
        fig.update_layout(title="Mass defect filter", xaxis_title="m/z", yaxis_title="Mass defect (mDa)", height=480)
        show_fig(fig)
        res = t[keep].copy()
        expl = []
        for d in res["Δm from parent"]:
            hits = [n for n in chem.TRANSFORMATIONS if abs(chem.transformation_delta(n) - d) <= 0.005]
            expl.append(", ".join(hits[:3]))
        res["Possible transformation (±5 mDa)"] = expl
        st.write(f"**{len(res)} of {len(t)} ions** pass the filter.")
        st.dataframe(res.style.format({"m/z": "{:.5f}", "Mass defect (mDa)": "{:.1f}", "Δm from parent": "{:+.4f}"},
                                      precision=3), hide_index=True)
        download_df(res, "mass_defect_filter")
        st.caption("Zhang et al. (2003): drug metabolites usually lie within ±50 mDa of the parent's mass defect. "
                   "Halogen loss or conjugation (glucuronide, sulfate) shifts the mass defect more — widen the window.")


def _props_page():
    from jilfema.modules import props_page
    props_page.render()


def _tp_page():
    from jilfema.modules import ms_tp
    ms_tp.page()


def _peak_explorer():
    from jilfema.modules import ms_peak
    ms_peak.page()


def _workspace():
    from jilfema.modules import ms_workspace
    ms_workspace.render()


def _quant_batch():
    from jilfema.modules import quant_page
    quant_page.render()


def _nontarget():
    from jilfema.modules import nontarget_page
    nontarget_page.render()


def _extra(name):
    def page():
        from jilfema.modules import ms_extra_tools
        getattr(ms_extra_tools, name)()
    return page


def _rt_page():
    from jilfema.modules import rt_page
    rt_page.render()


def render(df):
    st.header("MS identification")
    if st.session_state.get("ms_runs"):
        st.caption(f"{len(st.session_state['ms_runs'])} MS files remain loaded in "
                   f"{st.session_state.get('proj_name', 'this project')}. Switch sections freely; reload raw files after restarting.")
    from jilfema.reference_sites import panel as reference_panel
    reference_panel('ms','ms_reference_sites')
    fn = _choose_tool()
    if COMING:
        st.caption(COMING)
    st.divider()
    from jilfema.ms.lazy import DamagedScan
    from jilfema.modules.compound_finder import render as find_compounds
    pages = {"🌐 Find compounds online": find_compounds,"📂 Import & convert files": import_page, "📈 Data viewer": viewer_page,
     "🔎 Peak explorer (click a peak)": _peak_explorer, "🧩 Fragments of a peak": fragments_page,
     "🧬 Transformation products & metabolites": _tp_page, "📚 Spectral library search": library_page,
     "📋 Compound property table": _props_page,
     "🎯 MRM / SIR quantification": mrm_page, "🧮 Formula calculator": formula_page,
     "🧪 Non-target screening (many samples)": _nontarget,
     "📊 Quantitation batch (many samples & compounds)": _quant_batch,
     "🖥️ Chromatogram workspace (interactive)": _workspace,
     "🔬 Mass defect & homologues": mass_defect_page, "⏱️ Retention-time prediction": _rt_page,
     "🔍 Fragment & neutral-loss search (MassQL)": _extra("massql_page"),
     "🧬 Structure similarity & clustering": _extra("similarity_page"),
     "📏 GC-MS retention index & SIM ions": _extra("gcms_page")}
    try:
        pages[fn]()
    except DamagedScan as e:
        st.error(f"⚠️ {e}")
