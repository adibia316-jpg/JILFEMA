"""MS identification → Transformation products & metabolites: predict TPs of a parent compound, draw the pathway,
and look for the predicted TPs in the loaded LC-MS files."""

from jilfema.streamlit_compat import responsive

import pandas as pd
import streamlit as st

from jilfema.common import download_df, show_svg
from jilfema.platform import RDKIT_MISSING
from jilfema.ms import compounds as mscomp
from jilfema.ms import transform as tp
from jilfema.modules import ms_ident as ui

S = st.session_state
ADDUCTS = ["[M+H]+", "[M-H]-", "[M+Na]+", "[M+NH4]+", "[M+HCOO]-"]


def _open_in_explorer(run, rt, mz):
    st.session_state["ms_function"] = "🔎 Peak explorer (click a peak)"
    st.session_state["pe_run"] = run
    st.session_state[f"pe_rt_{run}"] = round(float(rt), 3)
    st.session_state[f"pe_mz_{run}"] = round(float(mz), 5)


SIZES = ["Natural size", *tp.PAPER_MM, "Custom size (mm)"]


def _sized_pathway(sub, name):
    """The pathway at the chosen size: natural, a paper sheet (A5 … A3, Letter) or any width × height in mm, with
    the structure size and the wrapping of long columns; shown at the chosen zoom. Returns (SVG, file name)."""
    c = st.columns([1.5, 1, 1, 1])
    size = c[0].selectbox("Chart size", SIZES, key="tp_size",
                          help="A sheet size fits the whole pathway on that sheet (white page with margins): print "
                               "or insert the downloaded SVG at 100 %. Custom: any width × height in mm.")
    scale = c[1].slider("Structure size (%)", 50, 200, 100, 10, key="tp_scale",
                        help="Larger or smaller structures, text and spacing within the chart") / 100
    view = c[2].select_slider("View", ["Fit to the window", "25 %", "50 %", "75 %", "100 %", "150 %", "200 %"],
                              "Fit to the window", key="tp_view", help="Only how big it is shown here")
    n_max = int(sub.nodes["Generation"].value_counts().max())
    paper = size != SIZES[0]
    if size == "Custom size (mm)":
        cc = st.columns(3)
        w_mm = cc[0].number_input("Width (mm)", 30.0, 2000.0, 250.0, 5.0, key="tp_w_mm")
        h_mm = cc[1].number_input("Height (mm)", 30.0, 2000.0, 180.0, 5.0, key="tp_h_mm")
        margin = cc[2].number_input("Margin (mm)", 0.0, 50.0, 10.0, 1.0, key="tp_margin")
    elif paper:
        w_mm, h_mm = tp.PAPER_MM[size]
        margin = c[3].number_input("Margin (mm)", 0.0, 50.0, 10.0, 1.0, key="tp_margin")
    rows_opts = ["Automatic"] + [str(k) for k in range(1, n_max + 1)]
    rows = (c[3] if not paper or size == "Custom size (mm)" else st).selectbox(
        "Structures per column", rows_opts, key="tp_rows",
        help="Wrap long generations into several columns. Automatic: one column per generation on screen, the "
             "arrangement that gives the largest structures on a sheet.") if n_max > 2 else "Automatic"
    if rows == "Automatic":
        r = tp.best_rows(sub, w_mm, h_mm, margin, scale) if paper else None
    else:
        r = int(rows)
    svg = tp.pathway_svg(sub, max_rows=r, scale=scale)
    if paper:
        svg, k = tp.fit_svg(svg, w_mm, h_mm, margin)
        dims = f"{w_mm:g} × {h_mm:g} mm"
        msg = (f"{size if size != 'Custom size (mm)' else dims}: the structures are printed at {k * scale:.0%} of "
               f"their natural size" + (f", {r} per column" if r else "") + ".")
        (st.warning if k * scale < 0.4 else st.caption)(
            msg + (" Small on this sheet — try landscape, a larger sheet, fewer structures or a larger structure "
                   "size." if k * scale < 0.4 else ""))
        natural_px = (w_mm * tp.PX_PER_MM, h_mm * tp.PX_PER_MM)
        fname = f"{name}_TP_pathway_{(size if size != 'Custom size (mm)' else dims).replace(' ', '_')}.svg"
    else:
        natural_px = tp.svg_size(svg)
        fname = f"{name}_TP_pathway.svg"
    width = "100%" if view.startswith("Fit") else f"{natural_px[0] * int(view.split()[0]) / 100:.0f}px"
    show_svg(svg, max_height=900, border=True, width=width)
    return svg, fname.replace("/", "-")


def _suspect_list_builder(known):
    """Predicted metabolites of many parents as one suspect list (as the wastewater suspect list of Meyer, Stravs &
    Hollender 2024: parents with phase I, phase II and phase I + II metabolites)."""
    from jilfema.ms import props as P
    st.caption("Give the parents (e.g. the most consumed pharmaceuticals): their predicted metabolites form one "
               "suspect list with exact masses, ready for suspect screening (saved as a compound list, it is "
               "searched in the non-target screening and the Peak explorer). Add metabolites known from the "
               "literature (human biomonitoring, DrugBank, Swiss Compendium) as a compound list of their own — "
               "predictions complement them, they do not replace them.")
    c = st.columns([3, 1])
    text = c[0].text_area("Parent compounds (one per line; names, CAS or SMILES)", key="tp_many",
                          placeholder="carbamazepine\nirbesartan\nvenlafaxine\n…", height=140)
    responsive(c[1].button, "Fill with the primary compounds", key="tp_many_prim", stretch=True,
                on_click=lambda: S.update(tp_many="\n".join(mscomp.primary_compounds()["Name"])))
    names = [n.strip() for n in str(text).splitlines() if n.strip()]
    c = st.columns(4)
    scen = c[0].selectbox("Scenario", list(tp.SCENARIOS), key="tp_many_scen")
    gens = c[1].number_input("Generations", 1, 3, 2, key="tp_many_gen")
    per = c[2].number_input("Max. products per generation", 3, 60, 15, key="tp_many_per")
    adducts = c[3].multiselect("Ions", ADDUCTS, default=ADDUCTS[:2], key="tp_many_add")
    if st.button(f"🧬 Build the suspect list ({len(names)} parent(s))", key="tp_many_go", type="primary",
                 disabled=not names):
        res = P.resolve(names)
        miss = list(res.loc[res["SMILES"] == "", "Query"])
        bar = st.progress(0.0)
        sl, prob = tp.suspect_list(res[res["SMILES"] != ""], tp.SCENARIOS[scen], int(gens), int(per), known=known,
                                   adducts=tuple(adducts), progress=lambda f, n: bar.progress(f, text=n))
        bar.empty()
        S["tp_many_res"] = (sl, prob + [f"{m}: not found (give the SMILES)" for m in miss])
    if not S.get("tp_many_res"):
        return
    sl, prob = S["tp_many_res"]
    for p in prob:
        st.warning(p)
    if sl.empty:
        return
    k = st.columns(4)
    k[0].metric("Parents", sl["Parent"].nunique())
    k[1].metric("Suspects", int((sl["Type"] != "parent").sum()))
    k[2].metric("Phase I", int((sl["Type"] == "phase I").sum()))
    k[3].metric("Phase II (incl. I + II)", int(sl["Type"].isin(["phase II", "phase I + II"]).sum()))
    st.dataframe(sl, hide_index=True, height=420, column_config={"Likelihood": st.column_config.NumberColumn("Rule score")})
    download_df(sl, "metabolite_suspect_list", key="tp_many_dl")
    if st.button("Use this TP list in suspect / non-target annotation", key="tp_many_to_annotation"):
        S["tp_annotation_suspects"] = tp.annotation_suspects(sl)
        st.success("TP suspects are ready in Non-target screening → Annotation & scores.")
    c = st.columns(2)
    nm = c[0].text_input("Save as a compound list named", "Predicted metabolite suspects", key="tp_many_name")
    if c[1].button("💾 Save (used in non-target screening and the Peak explorer)", key="tp_many_save"):
        n = mscomp.import_db(tp.annotation_suspects(sl), nm)
        st.success(f"Saved {n} suspects as “{nm}”.")


def _parent_by_name(col):
    """Pick the parent by name from every compound list, or look the name up on PubChem (opt-in). Returns
    (SMILES, name) or None."""
    from jilfema import online
    q = col.text_input("Compound name", key="tp_q", placeholder="carbamazepine, diclofenac, PFOA, imidacloprid …",
                       help="Searched in all your compound lists at once; part of a name is enough.")
    hits = mscomp.search_all(q)
    web = st.session_state.setdefault("tp_web", {})
    key = q.strip().lower()
    if key in web:  # found on PubChem earlier in this session
        hits = pd.concat([pd.DataFrame([web[key]]), hits], ignore_index=True)
    if len(hits):
        labels = [f"{n}  ·  {f}  ·  {lst}" for n, f, lst in zip(hits["Name"], hits["Formula"], hits["List"])]
        k = col.selectbox(f"Parent compound ({len(hits)} found)", range(len(hits)), format_func=lambda i: labels[i],
                          key=f"tp_pick_{key}")
        row = hits.iloc[k]
        if row["List"] == "PubChem" and col.button(f"💾 Keep “{row['Name']}” in *{mscomp.MY_LIST}*",
                                                    key="tp_keep_web"):
            mscomp.add_compounds([row.to_dict()])
            col.success(f"Saved in *{mscomp.MY_LIST}* — found offline from now on.")
        return row["SMILES"], str(row["Name"])
    if not key:
        col.info("Type a name.")
        return None
    col.info(f"“{q}” is not in your compound lists. Look it up on PubChem, give its structure (*Structure (SMILES)*), "
             "or add it below.")
    if online.enabled():
        if col.button(f"🌐 Find “{q}” on PubChem", key="tp_web_go", help="Only the name is sent (HTTPS); the "
                                                                          "answer is kept for 30 days."):
            try:
                from jilfema.compound_search import search
                hit, _ = search(q)
            except Exception as e:  # noqa: BLE001 — network problems are shown, never fatal
                col.error(f"PubChem could not be reached: {e}")
                return None
            if hit and hit[0].get("SMILES"):
                web[key] = {**hit[0], "Name": hit[0]["Name"] or q, "List": "PubChem"}
                st.rerun()
            col.warning(f"PubChem does not know “{q}”. Check the spelling or use the SMILES.")
    else:
        col.caption("To look up any name on PubChem, switch on *Online look-ups* in the sidebar (⚙️ Online "
                    "services). Only the name is sent; JILFEMA stays offline otherwise.")
    return None


def _add_compounds_box():
    with st.expander("➕ Add compounds to your lists (one by one, or a whole list)"):
        t1, t2 = st.tabs(["Add one or a few", "Import a list (CSV / Excel)"])
        with t1:
            ed = st.data_editor(pd.DataFrame({"Name": [""], "SMILES": [""]}), num_rows="dynamic", hide_index=True,
                                key="tp_add_ed", column_config={"SMILES": st.column_config.TextColumn(
                                    help="From PubChem, ChemSpider or the CompTox dashboard")})
            if st.button(f"💾 Add to *{mscomp.MY_LIST}*", key="tp_add_go"):
                rows = ed[(ed["Name"].astype(str).str.strip() != "") & (ed["SMILES"].astype(str).str.strip() != "")]
                if not len(rows):
                    st.warning("Give a name and a SMILES on each row.")
                else:
                    try:
                        n = mscomp.add_compounds(rows)
                        st.success(f"Added {len(rows)} — {n} compound(s) in *{mscomp.MY_LIST}*. Search them by name.")
                    except ValueError as e:
                        st.error(str(e))
        with t2:
            up = st.file_uploader("Compound list with names and SMILES (e.g. NORMAN SusDat, PubChemLite, CompTox "
                                  "export, your own suspect list)", type=["csv", "tsv", "txt", "xlsx", "xls", "gz"],
                                  key="tp_add_up")
            nm = st.text_input("Save as", "My suspect list", key="tp_add_name")
            if up is not None and st.button("📥 Import", key="tp_add_imp"):
                import os
                import tempfile
                suffix = "." + up.name.split(".", 1)[-1]
                with tempfile.NamedTemporaryFile(suffix=suffix, delete=False) as fh:
                    fh.write(up.getvalue())
                try:
                    n = mscomp.import_db(fh.name, nm.strip() or "My suspect list")
                    st.success(f"Imported {n} compounds as “{nm}”. They are searched with every name search.")
                except (ValueError, KeyError) as e:
                    st.error(f"Could not read the list: {e}")
                finally:
                    os.unlink(fh.name)
            st.caption("Large free lists: " + "; ".join(f"[{t.split(' (')[0]}]({u})" for t, u in mscomp.SOURCES))


def page():
    st.caption("Predicts transformation products (TPs) and metabolites of a parent compound from its structure, with "
               "JILFEMA's reaction rules (phase I and II metabolism, microbial biodegradation, hydrolysis and "
               "dehalogenation). SyGMa, enviPath/EAWAG-BBD and BioTransformer are external method references, not engines running here. The pathway is drawn with arrows "
               "from the parent to each generation of products; the TPs can then be searched in your LC-MS files.")
    if not tp.available():
        st.warning(RDKIT_MISSING + " Formula mode works without it.")
    c1, c2 = st.columns([1, 2])
    how = c1.radio("Parent given as", ["Name (any compound)", "Structure (SMILES)", "Formula only",
                                       "Many parents → one suspect list"],
                   key="tp_how", index=0 if tp.available() else 2,
                   help="Name: searched in every compound list (built-in examples, your own lists, imported "
                        "suspect lists such as NORMAN SusDat or PubChemLite) and, if you allow it, on PubChem.")
    known = pd.concat([mscomp.load(db) for db in mscomp.builtin_lists() + mscomp.installed()], ignore_index=True)
    if how.startswith("Many"):
        _suspect_list_builder(known)
        return
    smiles = formula = None
    name = "parent"
    if how.startswith("Name"):
        got = _parent_by_name(c2)
        if got is None:
            _add_compounds_box()
            return
        smiles, name = got
    elif how.startswith("Structure"):
        smiles = c2.text_input("SMILES of the parent", "NC(=O)N1c2ccccc2C=Cc2ccccc21", key="tp_smiles",
                               help="Copy the SMILES from PubChem, ChemSpider or the CompTox dashboard.")
        name = c2.text_input("Name (for the report)", "Carbamazepine", key="tp_name")
        if c2.button(f"💾 Keep “{name}” in *{mscomp.MY_LIST}* (find it by name next time)", key="tp_keep_smi"):
            try:
                n = mscomp.add_compounds([{"Name": name, "SMILES": smiles}])
                c2.success(f"Saved — {n} compound(s) in *{mscomp.MY_LIST}*.")
            except ValueError as e:
                c2.error(str(e))
    else:
        formula = c2.text_input("Formula of the parent (neutral)", "C15H12N2O", key="tp_formula")
        name = formula
    if how.startswith("Name"):
        _add_compounds_box()

    c1, c2, c3, c4 = st.columns(4)
    scen = c1.selectbox("Scenario", list(tp.SCENARIOS), key="tp_scen", disabled=formula is not None)
    gens = c2.number_input("Generations", 1, 3, 2, key="tp_gen")
    per = c3.number_input("Max. TPs per generation", 3, 80, 15, key="tp_per")
    collapse = c4.checkbox("Group positional isomers", True, key="tp_collapse",
                           help="Hydroxylation at different ring positions gives products with the same formula and "
                                "nearly the same spectrum; show one representative and count the others.")
    adducts = st.multiselect("Ions to list and screen", ADDUCTS, default=ADDUCTS[:2], key="tp_add")

    if formula is not None:
        try:
            d = tp.predict_formula(formula, tuple(adducts), int(min(gens, 2)))
        except (ValueError, KeyError) as e:
            st.error(str(e))
            return
        st.dataframe(d.style.format({c: "{:.5f}" for c in d.columns if "m/z" in c or "mass" in c}), hide_index=True)
        download_df(d, "tp_formula_mode", key="tp_dl_f")
        st.caption("Formula mode lists the mass changes of common reactions; it cannot tell which are chemically "
                   "possible for the structure. Give a structure for a pathway.")
        _screen_ui(d, adducts)
        return

    params = (smiles, scen, int(gens), int(per), collapse, tuple(adducts))
    if st.session_state.get("tp_result", (None,))[0] != params:
        try:
            with st.spinner("Applying the transformation rules…"):
                pw = tp.predict(smiles, tp.SCENARIOS[scen], int(gens), int(per), known=known,
                                adducts=tuple(adducts), collapse_isomers=collapse)
        except ValueError as e:
            st.error(str(e))
            return
        for db in mscomp.installed():  # name TPs that are in the user's compound lists
            pw = tp.Pathway(tp.name_known(pw.nodes, mscomp.load(db)), pw.edges)
        st.session_state["tp_result"] = (params, pw)
    pw = st.session_state["tp_result"][1]
    nd = pw.nodes
    if len(nd) == 1:
        st.info(f"No rule of this scenario applies to {name} (no reactive group for it). Try another scenario.")
        return
    st.success(f"{len(nd) - 1} predicted TP(s) of **{name}** in {int(gens)} generation(s).")

    tabs = st.tabs(["🗺️ Pathway", "📋 TP list", "🔍 Find the TPs in my data"])
    with tabs[0]:
        n_show = st.slider("Structures in the diagram", 2, max(len(nd), 3), min(len(nd), 25), key="tp_nshow")
        sub = tp.Pathway(nd.head(n_show), pw.edges)
        svg, fname = _sized_pathway(sub, name)
        st.download_button("Download the pathway at this size (SVG, for Word/PowerPoint/Inkscape/printing)", svg,
                           fname, "image/svg+xml", key="tp_svg")
        with st.expander("Export pathway as PNG"):
            from jilfema.image_export import dpi_control, svg_png
            import hashlib
            dpi = dpi_control("tp_pathway_dpi", 300)
            svg_w, svg_h = tp.svg_size(svg)
            st.caption(f"{svg_w/96*2.54:.2f} × {svg_h/96*2.54:.2f} cm. Choose a paper/custom size above to resize. SVG retains vector quality at any DPI.")
            signature = hashlib.sha256((svg + str(dpi)).encode()).hexdigest()
            cached = S.get("tp_pathway_png")
            if cached and cached[0] != signature:
                S.pop("tp_pathway_png", None)
                cached = None
            if st.button("Prepare pathway PNG", key="tp_pathway_png_prepare"):
                try:
                    cached = (signature, svg_png(svg, svg_w/96*2.54, svg_h/96*2.54, dpi))
                    S["tp_pathway_png"] = cached
                except (RuntimeError, ValueError) as exc:
                    st.warning(str(exc))
            if cached:
                st.download_button("Download pathway PNG", cached[1], fname.removesuffix(".svg")+".png", "image/png", key="tp_pathway_png_download")
        st.caption("Arrows: grey = phase I / degradation, green = phase II conjugation. Score = heuristic rule weight (product of "
                   "rule weights along the path), not an occurrence probability. Known names are library matches, not confirmed sample detections.")
    with tabs[1]:
        cols = ["ID", "Known as", "Generation", "Likelihood", "Formula", "Monoisotopic mass",
                *[f"{a} m/z" for a in adducts], "Δ mass vs parent", "Positional isomers", "Formed by", "SMILES", "Evidence type", "Score interpretation"]
        st.dataframe(nd[cols].style.format({"Likelihood": "{:.3f}", "Monoisotopic mass": "{:.5f}",
                                            "Δ mass vs parent": "{:+.4f}",
                                            **{f"{a} m/z": "{:.5f}" for a in adducts}}), hide_index=True, column_config={"Likelihood": st.column_config.NumberColumn("Rule score", help="Heuristic ranking weight; not a calibrated probability")})
        download_df(nd[cols], f"{name}_TPs", key="tp_dl")
        st.download_button("Download the reactions (CSV)", pw.edges.to_csv(index=False), f"{name}_TP_reactions.csv",
                           "text/csv", key="tp_dl_e")
        c1, c2 = st.columns(2)
        dbn = c1.text_input("Save the TPs as a compound list named", f"TPs of {name}", key="tp_dbn")
        if c2.button("💾 Save (used by *Compound candidates* in the Peak explorer)", key="tp_save"):
            lst = nd.assign(Name=[f"{i} ({k})" if k else f"{i} of {name}" for i, k in zip(nd["ID"], nd["Known as"])])
            n = mscomp.import_db(lst[["Name", "Formula", "SMILES"]], dbn)
            st.success(f"Saved {n} structures as “{dbn}”.")
    with tabs[2]:
        _screen_ui(nd, adducts)
    with st.expander("How the prediction works, and other free tools"):
        st.markdown(
            "- **Rules**: each reaction is an RDKit reaction SMARTS applied to every matching site. Its prior "
            "(0–1) reflects how often the reaction is reported when the group is present. A TP's likelihood is "
            "the product along its path. Phase II conjugates are not transformed further.\n"
            "- **Rules used**: " + ", ".join(sorted({r.name.split(' (')[0] for r in tp.RULES})) + ".\n"
            "- **Other free, established predictors** you can compare with (export their SMILES list and import "
            "it as a compound list): [BioTransformer 3.0](https://biotransformer.ca) (human, gut, environmental "
            "metabolism; Djoumbou-Feunang et al. 2019), [enviPath](https://envipath.org) (EAWAG-BBD biodegradation "
            "rules, activated sludge and soil packages; Wicker et al. 2016), [GLORYx](https://nerdd.univie.ac.at/gloryx/) "
            "(phase I + II, machine learning; de Bruyn Kops et al. 2021), "
            "[SyGMa](https://github.com/3D-e-Chem/sygma) (Python, GPL; Ridder & Wagener 2008), and the US EPA "
            "[Chemical Transformation Simulator](https://qed.epa.gov/cts/).\n"
            "- **Confidence**: a predicted TP found in the data at the right m/z is a mass-only suspect (level 5). MS/MS "
            "evidence that matches the predicted structure → level 3; library or diagnostic evidence → level 2; a "
            "reference standard → level 1 (Schymanski et al. 2014).")


def _screen_ui(table, adducts):
    if st.button("Use this TP list in suspect / non-target annotation", key="tp_to_annotation"):
        st.session_state["tp_annotation_suspects"] = tp.annotation_suspects(table)
        st.success("TP list is ready. In Non-target screening → Annotation & scores, tick Include predicted TP suspect list.")
    st.caption("Predictions and rule likelihoods prioritize candidates; they do not establish presence or identity.")
    if not ui.runs():
        st.info("Load LC-MS files under *Import & convert files* to search them for the predicted TPs.")
        return
    c1, c2, c3 = st.columns(3)
    with c1:
        tol, tol_u = ui.tolerance_input(st, "Mass tolerance", "tp_tol", default=5.0)
    sn = c2.number_input("Minimum S/N", 1.0, 1000.0, 10.0, key="tp_sn")
    files = c3.multiselect("Files", list(ui.runs()), default=list(ui.runs()), key="tp_files")
    from jilfema.modules.acquisition_controls import survey_selection
    survey, pol = survey_selection("tp_survey")
    signature = (table.to_json(orient="split"), tuple(adducts), tol, tol_u, sn, tuple(files),
                 tuple(id(ui.runs()[f]) for f in files), survey, pol)
    if st.button("🔍 Search the files for the parent and its TPs", type="primary", key="tp_screen"):
        try:
            with st.spinner("Extracting ion chromatograms…"):
                res = tp.screen({k: ui.runs()[k] for k in files}, table, adducts, tol, tol_u, sn, function=survey, polarity=pol)
        except ValueError as exc:
            st.error(str(exc))
            return
        st.session_state["tp_screen_res"] = res
        st.session_state["tp_screen_signature"] = signature
    res = st.session_state.get("tp_screen_res")
    if res is None:
        return
    if st.session_state.get("tp_screen_signature") != signature:
        st.info("The TP list, files or extraction settings changed. Search again to refresh the results.")
        return
    if not len(res):
        st.info("No candidate peaks were found with these extraction settings.")
        return
    st.write(f"**{res['ID'].nunique()}** of {len(table)} candidates have mass-window peaks ({len(res)} file/ion results; identities unconfirmed). Click a row, then open it "
             "in the Peak explorer to check its fragments and formula.")
    ev = st.dataframe(res.style.format({"m/z": "{:.5f}", "Apex RT": "{:.2f}", "Height": "{:.3g}",
                                        "Area (×min)": "{:.3g}", "S/N": "{:.0f}", "Likelihood": "{:.3f}"}),
                      hide_index=True, column_config={"Likelihood": st.column_config.NumberColumn("Rule score", help="Heuristic rule weight, not occurrence probability")}, on_select="rerun", selection_mode="single-row", key="tp_screen_tab")
    download_df(res, "tp_screening", key="tp_dl_s")
    rows = ev.selection.rows if ev and ev.selection else []
    if rows:
        r = res.iloc[rows[0]]
        st.button(f"🔎 Open {r['ID']} ({r['m/z']:.4f} at {r['Apex RT']:.2f} min) in the Peak explorer",
                  key="tp_open", on_click=_open_in_explorer, args=(r["File"], r["Apex RT"], r["m/z"]))
