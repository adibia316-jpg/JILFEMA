"""MS identification → 📋 Compound property table: give a list of compounds, get the table of a paper's 'target
compounds' section (ESI, use, CAS, formula, masses, solubility, pKa, speciation, log Kow, log D, quantifier and
qualifier ions …), choose and order the columns (with or without 2D structures), edit values, preview and download as
CSV, Excel, Word, PDF or PNG."""

import pandas as pd
import streamlit as st

from jilfema.ms import props as P
from jilfema.ms import props_export as X

S = st.session_state
EDITABLE = ["Category/Use", "CAS No", "Water solubility (mol/L)", "pKa (acid)", "pKa (base)", "Log Kow",
            "Quantifier ion (m/z)", "Qualifier ion (m/z)"]


def _names_from_text(text):
    out = []
    for line in str(text).replace(";", "\n").replace("\t", "\n").splitlines():
        for part in ([line] if any(ch in line for ch in "()=#[]") else line.split(",")):
            part = part.strip().strip('"').strip()
            if part:
                out.append(part)
    return out


def _input():
    how = st.radio("Compounds", ["Type or paste names", "Upload a list (CSV / Excel)", "All primary compounds", "Find compounds online", "Saved compound list", "All offline compounds"],
                   horizontal=True, key="pp_how",
                   help="Names (any spelling close to the real one is found), abbreviations such as EE2, CAS numbers or "
                        "SMILES. Each line one compound (commas also separate).")
    extra = None
    if how.startswith("Type"):
        text = st.text_area("Compound names", key="pp_text", height=170,
                            placeholder="EE2\nE2\nAzithromycin\ncarbamazepine\n…")
        names = _names_from_text(text)
    elif how.startswith("Upload"):
        up = st.file_uploader("List of compounds", type=["csv", "txt", "tsv", "xlsx", "xls"], key="pp_up")
        if up is None:
            return [], None
        df = pd.read_excel(up) if up.name.lower().endswith(("xlsx", "xls")) else \
            pd.read_csv(up, sep=None, engine="python")
        cols = list(df.columns)
        guess = next((c for c in cols if any(w in str(c).lower() for w in ("compound", "name", "analyte"))), cols[0])
        c = st.columns(3)
        ncol = c[0].selectbox("Name column", cols, index=cols.index(guess), key="pp_ncol")
        smi = c[1].selectbox("SMILES column (optional)", ["(none)"] + cols,
                             index=1 + cols.index(next((x for x in cols if "smiles" in str(x).lower()), cols[0]))
                             if any("smiles" in str(x).lower() for x in cols) else 0, key="pp_scol")
        names = df[ncol].dropna().astype(str).tolist()
        extra = df.set_index(df[ncol].astype(str))
        if smi != "(none)":
            names = [s if isinstance(s, str) and s.strip() else n for n, s in zip(df[ncol].astype(str), df[smi])]
            extra = df.set_index(pd.Series(names))
    elif how in ("Saved compound list", "All offline compounds"):
        from jilfema.ms import compounds as mc
        lists = mc.builtin_lists() + mc.installed()
        chosen = st.selectbox("Compound list", lists, key="pp_saved_list") if how == "Saved compound list" else "All offline compounds"
        frame = mc.load(chosen) if how == "Saved compound list" else pd.concat([mc.load(n) for n in lists], ignore_index=True).drop_duplicates(["Name", "SMILES"])
        if "Category" in frame:
            categories = sorted(set(frame["Category"].fillna("").astype(str)) - {""})
            category = st.selectbox("Compound class", ["All classes"] + categories, key="pp_class")
            if category != "All classes":
                frame = frame.loc[frame["Category"] == category]
        records = frame.fillna("").to_dict("records")
        st.caption(f"{len(records)} compounds from {chosen}. Calculations use locally saved structures.")
        from jilfema.compound_search import resolved_frame
        return resolved_frame(records), None
    elif how == "Find compounds online":
        from jilfema.modules.compound_finder import picker
        from jilfema.compound_search import resolved_frame
        return resolved_frame(picker("pp_online")), None
    else:
        from jilfema.ms import compounds as mc
        names = mc.primary_compounds()["Name"].tolist()
        st.caption(f"{len(names)} built-in primary compounds.")
    return names, extra


def find_missing_online(missing, key):
    """Button: look the names that were not found up on PubChem (opt-in; only the names are sent). Returns a resolve()
    frame of the found ones, or None."""
    from jilfema import online
    names = [m for m in missing if "(" not in m]
    if not names:
        return None
    if not online.enabled():
        st.caption("Names not in your compound lists can be looked up on PubChem: switch on *Online look-ups* "
                   "(sidebar → ⚙️ Online services). Or give their SMILES.")
        return None
    if not st.button(f"🌐 Find {len(names)} missing name(s) on PubChem", key=key):
        return None
    rows = []
    with st.spinner("Asking PubChem…"):
        for q in names:
            try:
                from jilfema.compound_search import search
                hit, _ = search(q)
            except Exception as e:  # noqa: BLE001
                st.warning(f"{q}: {e}")
                continue
            if hit and hit[0].get("SMILES"):
                from jilfema.compound_search import resolved_frame
                record = resolved_frame(hit).iloc[0].to_dict()
                record['Query'] = q
                rows.append(record)
    if not rows:
        st.warning("PubChem found none of them.")
        return None
    return pd.DataFrame(rows)


def _apply_upload_columns(t, extra, names):
    """Category / CAS columns of an uploaded list replace the built-in values."""
    if extra is None or t.empty:
        return t
    low = {str(c).lower(): c for c in extra.columns}
    cat = next((low[k] for k in low if "categor" in k or k in ("use", "class", "group")), None)
    cas = next((low[k] for k in low if "cas" in k), None)
    by_name = dict(zip(t["Compound"], range(len(t))))
    for q, (_, r) in zip(names, extra.iterrows()):
        k = by_name.get(q) if q in by_name else None
        if k is None:
            continue
        if cat and pd.notna(r[cat]):
            t.at[k, "Category/Use"] = str(r[cat])
        if cas and pd.notna(r[cas]):
            t.at[k, "CAS No"] = str(r[cas])
    return t


def _online(t):
    from jilfema import online
    if not online.enabled():
        st.caption("Optional: switch on *Online look-ups* (sidebar → ⚙️ Online services) to fill CAS numbers from "
                   "PubChem and measured / OPERA values from CompTox (with your free CompTox key). Only the compound "
                   "names are sent.")
        return t
    c = st.columns(3)
    if c[2].button("🌐 Complete from the internet (PubChem, MassBank)", key="pp_full", type="primary",
                   use_container_width=True, help="For every compound: CAS, category / use, measured pKa, log Kow and "
                                                  "solubility from PubChem, and ions from MassBank spectra where only "
                                                  "predicted ones exist. Only names, InChIKeys and formulas are sent."):
        bar = st.progress(0.0)
        t, msgs = P.enrich_online(t, S.get("pp_ph", P.PH_DEFAULT), progress=lambda f, n: bar.progress(f, text=n))
        bar.empty()
        for m in msgs[:10]:
            st.warning(m)
        st.success("Completed from PubChem / MassBank — see the *Sources* and *Fragment source* columns.")
        S["pp_ver"] = S.get("pp_ver", 0) + 1
    if c[0].button("🌐 Fill missing CAS numbers from PubChem", key="pp_cas", use_container_width=True):
        n = 0
        with st.spinner("Asking PubChem…"):
            for i, r in t.iterrows():
                if not str(r.get("CAS No") or "").strip():
                    try:
                        cas = online.pubchem_cas(r["Compound"].split(" (")[0])
                    except Exception as e:  # noqa: BLE001
                        st.warning(f"{r['Compound']}: {e}")
                        continue
                    if cas:
                        t.at[i, "CAS No"] = cas
                        t.at[i, "Sources"] += "; CAS: PubChem"
                        n += 1
        st.success(f"{n} CAS number(s) added.")
    if c[1].button("🌐 Measured / OPERA values from CompTox", key="pp_ctx", use_container_width=True,
                   disabled=not online.settings().get("comptox_key")):
        n = 0
        with st.spinner("Asking CompTox…"):
            for i, r in t.iterrows():
                try:
                    p = online.comptox_properties(r["Compound"].split(" (")[0])
                except Exception as e:  # noqa: BLE001
                    st.warning(f"{r['Compound']}: {e}")
                    continue
                for f in ("Water solubility (mol/L)", "Log Kow", "pKa (acid)", "pKa (base)"):
                    if f in p:
                        t.at[i, f] = p[f]
                        t.at[i, "Sources"] += f"; {f}: {p[f + ' source']}"
                        n += 1
                if p.get("CAS") and not str(r.get("CAS No") or "").strip():
                    t.at[i, "CAS No"] = p["CAS"]
        st.success(f"{n} value(s) from CompTox.")
        t = _refresh(t)
    return t


def _refresh(t, ph=None):
    ph = ph if ph is not None else S.get("pp_ph", P.PH_DEFAULT)
    rows = [P.finish(dict(r), ph) for _, r in t.iterrows()]
    return pd.DataFrame(rows, columns=t.columns)


def render():
    st.caption("Give a list of compounds (names, abbreviations, CAS numbers or SMILES) and get the property table of "
               "a paper's target-compound section. Choose and order the columns, show 2D structures or not, type in "
               "measured values (speciation and log D follow), preview and download as CSV, Excel, Word, PDF or PNG.")
    from jilfema.ms import insilico
    if not insilico.available():
        from jilfema.platform import RDKIT_MISSING
        st.warning(RDKIT_MISSING + " The property table needs it to read the structures.")
        return
    names, extra = _input()
    c = st.columns([1, 1, 2])
    ph = c[0].number_input("pH for speciation and log D", 0.0, 14.0, P.PH_DEFAULT, 0.1, key="pp_ph")
    from jilfema.ms import library as L
    libs = list(L.installed())
    use_libs = c[1].multiselect("Spectral libraries for the fragments", libs, default=libs, key="pp_libs",
                                help="Quantifier / qualifier ions from library spectra of the compound when available")
    if c[2].button(f"📋 Make the table ({len(names)} compound(s))", key="pp_go", type="primary",
                   disabled=len(names) == 0, use_container_width=True):
        bar = st.progress(0.0)
        t, missing = P.table(names, ph, use_libs, progress=lambda f, n: bar.progress(f, text=n))
        bar.empty()
        t = _apply_upload_columns(t, extra, names)
        S["pp_table"], S["pp_missing"], S["pp_ver"] = t, missing, S.get("pp_ver", 0) + 1
    t = S.get("pp_table")
    if t is None or t.empty:
        if S.get("pp_missing"):
            st.warning("Not found: " + ", ".join(S["pp_missing"]))
            found = find_missing_online(S["pp_missing"], "pp_web_initial")
            if found is not None:
                S["pp_table"], S["pp_missing"] = P.table(found, ph, use_libs)
                S["pp_ver"] = S.get("pp_ver", 0) + 1
                st.rerun()
        return
    if abs(ph - S.get("pp_ph_used", ph)) > 1e-9:
        t = _refresh(t, ph)
    S["pp_ph_used"] = ph
    if S.get("pp_missing"):
        st.warning("Not found: " + ", ".join(S["pp_missing"]) + ". Give the SMILES instead, or add them in *🧬 "
                   "Transformation products → ➕ Add compounds*.")
        found = find_missing_online(S["pp_missing"], "pp_web")
        if found is not None:
            more, still = P.table(found, ph, use_libs)
            t = pd.concat([t, more], ignore_index=True)
            S["pp_missing"] = [m for m in S["pp_missing"] if m not in set(found["Query"])] + still
            S["pp_ver"] = S.get("pp_ver", 0) + 1
    guessed = t[t["Matched as"].astype(str).str.startswith("closest")]
    if len(guessed):
        st.info("Matched by the closest spelling — check: " + "; ".join(
            f"{m.split(': ', 1)[1]}" for m in guessed["Matched as"]))
    t = _online(t)

    # ---- values that can be typed over (measured / literature values)
    with st.expander("✏️ Edit values (measured or literature pKa, log Kow, solubility, CAS, use, ions)"):
        ed = st.data_editor(t[["Compound"] + EDITABLE], hide_index=True, key=f"pp_ed_{S.get('pp_ver', 0)}",
                            disabled=["Compound"],
                            column_config={"pKa (acid)": st.column_config.NumberColumn(format="%.2f"),
                                           "pKa (base)": st.column_config.NumberColumn(format="%.2f"),
                                           "Water solubility (mol/L)": st.column_config.NumberColumn(format="%.3e")})
        if not ed[EDITABLE].astype(str).equals(t[EDITABLE].astype(str)):
            for col in EDITABLE:
                t[col] = ed[col].values
            t = _refresh(t, ph)
        st.caption("Speciation, the pKa text and log D are recalculated from the values here.")
    S["pp_table"] = t

    # ---- columns: choose, order, structures
    allc = [X.STRUCT] + P.COLUMNS + [c for c in P.EXTRA if c not in P.COLUMNS]
    default = list(P.DEFAULT_SHOW)
    c = st.columns([5, 1, 1])
    cols = c[0].multiselect("Columns (in this order; remove ✕ or add any)", allc, default=default, key="pp_cols",
                            help="Tick '2D structure' to draw the structures in the table, Excel, Word, PDF and PNG")
    if c[1].button("All", key="pp_all", use_container_width=True):
        S["pp_cols"] = allc
        st.rerun()
    if c[2].button("Default", key="pp_def", use_container_width=True):
        S["pp_cols"] = default
        st.rerun()
    if not cols:
        st.info("Choose at least one column.")
        return
    shown = [x for x in cols if x != X.STRUCT]
    view = t[shown].rename(columns={"Speciation (pH)": f"Speciation (pH {ph:g})", "Log D (pH)": f"Log D (pH {ph:g})"})
    st.dataframe(view, hide_index=True, column_config={
        c: st.column_config.NumberColumn(format="%.4f") for c in view.columns if X._is_mass(c)})

    # ---- preview and downloads
    exp = X.frame_for_export(t, cols).rename(columns={"Speciation (pH)": f"Speciation (pH {ph:g})",
                                                     "Log D (pH)": f"Log D (pH {ph:g})"})
    ecols = [x.replace("Speciation (pH)", f"Speciation (pH {ph:g})").replace("Log D (pH)", f"Log D (pH {ph:g})")
             for x in cols]
    c = st.columns([2, 1, 1])
    title = c[0].text_input("Title", "Target compounds and their properties", key="pp_title")
    page = c[1].selectbox("PDF page", ["A4", "A3"], key="pp_page")
    notes = c[2].checkbox("Add the method notes", True, key="pp_notes")
    note_txt = X.notes_text(ph) if notes else ""
    with st.expander("👁️ Preview (as it will be printed)", expanded=True):
        n_prev = min(len(exp), 30)
        st.image(X.to_png(exp.head(n_prev), ecols, title, dpi=110), use_container_width=True)
        if len(exp) > n_prev:
            st.caption(f"First {n_prev} of {len(exp)} compounds shown; the downloads have all of them.")
    c = st.columns(5)
    c[0].download_button("⬇️ CSV", view.to_csv(index=False).encode("utf-8"), "compound_properties.csv", "text/csv",
                         key="pp_csv", use_container_width=True)
    for col, (lab, fn, ext, mime) in zip(c[1:], [
            ("⬇️ Excel", X.to_excel, "xlsx", "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"),
            ("⬇️ Word", X.to_docx, "docx", "application/vnd.openxmlformats-officedocument.wordprocessingml.document"),
            ("⬇️ PDF", None, "pdf", "application/pdf"), ("⬇️ PNG image", None, "png", "image/png")]):
        try:
            if ext == "pdf":
                data = X.to_pdf(exp, ecols, title, note_txt, page)
            elif ext == "png":
                data = X.to_png(exp, ecols, title)
            else:
                data = fn(exp, ecols, title, note_txt)
            col.download_button(lab, data, f"compound_properties.{ext}", mime, key=f"pp_dl_{ext}",
                                use_container_width=True)
        except Exception as e:  # noqa: BLE001
            col.warning(f"{ext}: {e}")
    if st.button("➕ Add the table to the report", key="pp_rep"):
        from jilfema import report
        report.add("table", title, view)
        st.toast("Added to the report")
    st.caption("Values: masses exact; log Kow Wildman–Crippen, solubility ESOL and pKa group estimates unless you type "
               "measured values or take them from CompTox; quantifier / qualifier ions from your library, typical "
               "literature transitions (nominal) or predicted neutral losses — the *Fragment source* column says "
               "which. Confirm ions and retention with reference standards.")
