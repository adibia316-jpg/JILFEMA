"""Report page: arrange collected tables and charts, then export to Word, PDF, Excel or HTML."""

import datetime as dt
import hashlib
import json

import pandas as pd
import streamlit as st

from jilfema import report
from jilfema.common import chart_editor
from jilfema.platform import IS_BROWSER

DOCX = "application/vnd.openxmlformats-officedocument.wordprocessingml.document"
XLSX = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"


def move(i, step):
    its = report.items()
    j = i + step
    if 0 <= j < len(its):
        its[i], its[j] = its[j], its[i]


def remove(i):
    report.items().pop(i)


def add_text():
    title = st.session_state.get("new_heading", "").strip()
    if title:
        report.add("text", title, st.session_state.get("new_text", ""))
        st.session_state["new_heading"] = ""
        st.session_state["new_text"] = ""


def _summarise(its):
    from jilfema import ai, explain
    S = st.session_state
    results = [i for i in its if i["kind"] in ("table", "figure")]
    if not results:
        return
    path = ai.ready_path(S)
    if path:
        desc = "\n\n".join(f"### {i['title']} ({i.get('module', '')})\n"
                            + explain.describe(i["kind"], i["data"] if i["kind"] == "table" else report.figure(i))[:1200]
                            + (f"\nNote: {i['note'][:300]}" if i.get("note") else "") for i in results)
        msgs = [{"role": "system", "content": explain.SYSTEM.replace("Explain this result", "Summarise these results")
                 + "\n\nRESULTS:\n" + desc},
                {"role": "user", "content": "Write a short summary of the main findings of these results (about "
                                            "150–250 words), suitable as the opening of a results section."}]
        with st.container(border=True):
            try:
                llm = ai.load(path, threads=ai.threads_for(ai.CPU_SHARES.get(S.get("help_ai_cpu"), 1.0)))
                text = st.write_stream(ai.stream_answer(llm, msgs, max_tokens=500))
                ai.unload_later(S.get("help_ai_idle", 10))
                text += "\n\n*Draft written by JILFEMA AI on this computer — check every statement.*"
            except Exception as e:  # noqa: BLE001
                text = f"(JILFEMA AI could not answer: {e})"
    else:
        text = "\n\n".join(f"**{i['title']}**\n" + explain.builtin(i["kind"], i["data"] if i["kind"] == "table"
                                                                    else None, i["title"])
                            for i in results if i["kind"] == "table")
    its[:] = [i for i in its if i["title"] != "Summary of results (draft)"]
    report.add("text", "Summary of results (draft)", text)
    its.insert(0, its.pop(-1))


def _add_methods():
    from jilfema import methods
    text, refs = methods.write(st.session_state)
    its = report.items()
    its[:] = [i for i in its if i["title"] not in ("Methods (draft — check and edit)", "References")]
    report.add("text", "Methods (draft — check and edit)", text)
    report.add("text", "References", "\n".join(f"{n}. {r}" for n, r in enumerate(refs, 1)))
    its.insert(0, its.pop(-2))  # methods at the top, references at the end
    st.session_state["_methods_msg"] = True


def _add_log():
    from jilfema import activity
    report.add("table", "Activity log", activity.table())
    v = activity.versions()
    report.add("table", "Software versions", pd.DataFrame({"Software": list(v), "Version": list(v.values())}))


def activity_box():
    from jilfema import activity
    tab = activity.table()
    with st.expander(f"🧾 Activity log ({len(tab)} entries) — what was done, with which data and software"):
        st.caption("Recorded automatically: data loaded or changed (with a SHA-256 checksum of the table), pages "
                   "opened, items added to the report, downloads, projects saved and opened, software versions. "
                   "Saved with the project. It supports traceability but is not a tamper-proof audit trail.")
        st.dataframe(tab.iloc[::-1], hide_index=True, height=260)
        c1, c2 = st.columns(2)
        c1.download_button("Download the log (CSV)", tab.to_csv(index=False).encode("utf-8"), "activity_log.csv",
                           "text/csv", key="log_dl")
        c2.button("➕ Add the log and software versions to the report", key="log_add", on_click=_add_log)


def set_up_chart_engine():
    try:
        import kaleido
        kaleido.get_chrome_sync()
        st.session_state.pop("chart_engine", None)
        st.session_state["engine_msg"] = ("success", "Chart engine installed. Build the report again.")
    except Exception as e:  # noqa: BLE001 - show the reason (usually no internet)
        st.session_state["engine_msg"] = ("error", f"Could not download the chart engine: {e}")


def render(df):
    st.header("Report")
    st.caption("Collect results with the **➕ Add table to report** / **➕ Add chart to report** buttons under "
               "any table or chart in JILFEMA, arrange them here, then export to Word, PDF, Excel or HTML.")

    c1, c2 = st.columns(2)
    title = c1.text_input("Report title", "JILFEMA analysis report", key="rep_title")
    author = c2.text_input("Author", key="rep_author")
    c1, c2 = st.columns(2)
    project = c1.text_input("Project / lab / sample ID", key="rep_project")
    date = c2.date_input("Date", dt.date.today(), key="rep_date")
    summary = st.text_area("Summary / aim (appears at the top of the report)", key="rep_summary", height=90)

    with st.expander("➕ Add a heading or text section (e.g. method, conclusions)"):
        st.text_input("Heading", key="new_heading")
        st.text_area("Text", key="new_text", height=100)
        st.button("Add section", on_click=add_text)

    with st.expander("✍️ Methods paragraph and references (written from what you used)"):
        st.caption("Writes a draft *Methods / Statistical analysis* paragraph from the analyses in the report (or the "
                   "pages you used), their main settings and the software versions, with the references to cite. "
                   "It is added to the report as text you can edit below — check it against what you actually did.")
        st.button("✍️ Write the methods paragraph", key="methods_go", on_click=_add_methods)
        if st.session_state.pop("_methods_msg", None):
            st.success("Added at the top of the report (and the references at the end). Edit them below.")
    activity_box()
    from jilfema.modules.bibliography_page import panel as bibliography_panel
    bibliography_panel()
    its = report.items()
    if not its:
        st.info("The report is empty. Go to any module and click **➕ Add table to report** or "
                "**➕ Add chart to report** under the results you want to keep.")
        return

    st.subheader(f"Contents ({len(its)} item{'s' if len(its) != 1 else ''})")
    icons = {"table": "📋", "figure": "📈", "text": "📝"}
    for i, it in enumerate(its):
        with st.container(border=True):
            c = st.columns([0.4, 5, 0.6, 0.6, 0.6])
            c[0].markdown(f"### {icons[it['kind']]}")
            it["title"] = c[1].text_input("Title", it["title"], key=f"title_{it['id']}",
                                          label_visibility="collapsed")
            c[2].button("↑", key=f"up_{it['id']}", on_click=move, args=(i, -1), disabled=i == 0, help="Move up")
            c[3].button("↓", key=f"dn_{it['id']}", on_click=move, args=(i, 1), disabled=i == len(its) - 1,
                        help="Move down")
            c[4].button("✕", key=f"rm_{it['id']}", on_click=remove, args=(i,), help="Remove")
            if it["kind"] == "text":
                it["data"] = st.text_area("Text", it["data"], key=f"text_{it['id']}", height=80)
                continue
            st.caption(f"{it['module']} · added {it['added']}")
            pending = st.session_state.pop(f"_note_add_{it['id']}", None)
            if pending:  # an explanation goes into the comment box (before the box is drawn)
                it["note"] = (st.session_state.get(f"note_{it['id']}", it["note"]) + "\n\n" + pending).strip()
                st.session_state[f"note_{it['id']}"] = it["note"]
            it["note"] = st.text_area("Comment / interpretation (optional)", it["note"], key=f"note_{it['id']}",
                                      height=68 if not it["note"] else 160,
                                      placeholder="e.g. The linear model is adequate (lack of fit p = 0.63).")
            if st.button("🧠 Explain this result into the comment", key=f"expl_{it['id']}", type="tertiary"):
                from jilfema import explain
                with st.container(border=True):
                    data = it["data"] if it["kind"] == "table" else report.figure(it)
                    st.session_state[f"_note_add_{it['id']}"] = explain.run(it["kind"], data, it["title"],
                                                                            it.get("module", ""), it["note"])
                st.rerun()
            if it["kind"] == "table":
                if st.toggle("✏️ Edit table", key=f"edt_{it['id']}",
                             help="Change cells, column names stay as they are; add or delete rows."):
                    it["data"] = st.data_editor(it["data"], key=f"ted_{it['id']}", num_rows="dynamic")
                elif st.toggle("Preview", key=f"prev_{it['id']}"):
                    st.dataframe(it["data"])
            else:
                c1, c2 = st.columns([1, 4])
                fig = chart_editor(report.figure(it), f"rep_{it['id']}", container=c1)
                it["data"] = fig.to_json()  # edits (titles, axes, ranges, fonts, legend) go into the report
                if c2.toggle("Preview", key=f"prev_{it['id']}"):
                    st.plotly_chart(fig, key=f"pf_{it['id']}", theme=None, config={"displayModeBar": False})

    c1, c2 = st.columns([3, 1])
    if c1.button("🧠 Summarise the whole report", key="rep_summarise",
                 help="A draft summary of all results (JILFEMA AI if set up, otherwise the key numbers), added as "
                      "a text section at the top."):
        _summarise(its)
        st.rerun()
    if c2.button("🗑️ Clear the whole report"):
        its.clear()
        st.session_state.pop("built", None)
        st.rerun()

    outdated = [item["title"] for item in its if item.get("batch_revision")
                and item["batch_revision"] != st.session_state.get("qb_result_revision")]
    if outdated:
        st.warning("These items refer to an older or unopened target batch. Open the saved batch or replace the items before exporting.")
        st.write(outdated)
        return
    st.subheader("Export")
    c1, c2 = st.columns(2)
    landscape = c1.checkbox("Landscape pages (wide tables)", key="rep_land")
    include_data = c2.checkbox("Include the current dataset (Excel)", value=df is not None, key="rep_data",
                               disabled=df is None)
    from jilfema.image_export import dpi_control
    chart_dpi = dpi_control("rep_chart_dpi", 300)
    st.caption("Resolution applies to chart images embedded in Word, PDF and Excel. Placement in a document changes their effective printed size; HTML remains interactive.")
    meta = {"Title": title or "JILFEMA report", "Author": author, "Project / lab": project,
            "Date": date.strftime("%d %B %Y"), "Summary": summary,
            "Data": (f"{st.session_state.get('data_name', '')} ({df.shape[0]} rows × {df.shape[1]} columns)"
                     if df is not None else ""),
            "data": df if include_data and df is not None else None}

    def content(i):  # full content, so edits anywhere in a table or chart are noticed
        d = i["data"].to_csv() if hasattr(i["data"], "to_csv") else str(i["data"])
        return hashlib.sha1(d.encode()).hexdigest()

    sig = hashlib.sha1(json.dumps([[i["id"], i["title"], i["note"], content(i)] for i in its]
                                  + [{k: str(v) for k, v in meta.items() if k != "data"}, landscape, include_data, chart_dpi,
                                     hashlib.sha256(df.to_csv().encode()).hexdigest() if include_data and df is not None else ""])
                       .encode()).hexdigest()
    with st.expander("Review draft before building files", expanded=False):
        st.caption("Live content preview: current order, titles, notes, tables and interactive charts. "
                   "This is a web layout; inspect the built PDF for page breaks and print layout.")
        from jilfema.streamlit_compat import html_frame
        html_frame(report.build_html(its, meta).decode("utf-8"), height=800, scrolling=True)
    if st.button("📄 Build report files", type="primary"):
        figs = [report.figure(i) for i in its if i["kind"] == "figure"]
        with st.spinner(f"Building report{f' and converting {len(figs)} chart(s) to images' if figs else ''}…"):
            imgs = iter(report.render_images(figs, dpi=chart_dpi)) if figs else iter([])
            images = [next(imgs) if i["kind"] == "figure" else None for i in its]
            built = {"sig": sig, "missing": sum(1 for i, im in zip(its, images) if i["kind"] == "figure" and not im)}
            modes = st.session_state.get("_last_image_modes", []) if figs else []
            built["figure_checks"] = [(item["title"], mode) for item, mode in
                                       zip((i for i in its if i["kind"] == "figure"), modes)
                                       if mode != "Full"]
            for name, fn in [("docx", lambda: report.build_docx(its, meta, images, landscape)),
                             ("pdf", lambda: report.build_pdf(its, meta, images, landscape)),
                             ("xlsx", lambda: report.build_excel(its, meta, images)),
                             ("html", lambda: report.build_html(its, meta))]:
                try:
                    built[name] = fn()
                except Exception as e:  # noqa: BLE001 - report the failing format, keep the others
                    built[f"{name}_error"] = str(e)
            st.session_state["built"] = built

    built = st.session_state.get("built")
    if built and built["sig"] == sig:
        if built.get("figure_checks"):
            st.warning("Review these figures before downloading. Simplified images can omit annotations. HTML keeps the interactive originals.")
            st.dataframe(pd.DataFrame(built["figure_checks"], columns=["Figure", "Word / PDF / Excel"]), hide_index=True)
        preview(built, its, meta)
        st.subheader("Download reviewed report")
        stem = "".join(ch if ch.isalnum() or ch in " -_" else "_" for ch in meta["Title"]).strip().replace(" ", "_")
        c = st.columns(4)
        for col, (key, label, mime) in zip(c, [("docx", "⬇️ Word (.docx)", DOCX), ("pdf", "⬇️ PDF", "application/pdf"),
                                               ("xlsx", "⬇️ Excel (.xlsx)", XLSX),
                                               ("html", "⬇️ HTML (interactive)", "text/html")]):
            if key in built:
                col.download_button(label, built[key], f"{stem}.{key}", mime, key=f"dl_{key}")
            else:
                col.error(f"{key.upper()} failed: {built.get(f'{key}_error', '')[:200]}")
        if built["missing"]:
            ok, msg = report.chart_engine_status()
            st.warning(f"{built['missing']} chart(s) could not be included as images in Word/PDF/Excel. {msg} "
                       "JILFEMA uses Google Chrome or Microsoft Edge to draw chart images — install one of them, or "
                       "download a private copy once (needs internet). The HTML report always includes the charts.")
            if not IS_BROWSER:
                st.button("Download chart engine (one-time, ~150 MB)", on_click=set_up_chart_engine)
        elif not built.get("figure_checks"):
            st.success("Report ready. Check it below, edit above if needed (then build again), and download.")
    elif built:
        st.caption("The report has changed since the files were built — click *Build report files* again.")
    msg = st.session_state.pop("engine_msg", None)
    if msg:
        getattr(st, msg[0])(msg[1])


def _pdf_pages(pdf_bytes, scale=1.4):
    """PNG images of the PDF pages (needs pypdfium2), or None."""
    try:
        import io

        import pypdfium2 as pdfium
    except ImportError:
        return None
    doc = pdfium.PdfDocument(pdf_bytes)
    pages = []
    for i in range(len(doc)):
        img = doc[i].render(scale=scale).to_pil()
        buf = io.BytesIO()
        img.save(buf, format="PNG")
        pages.append(buf.getvalue())
    doc.close()
    return pages


def preview(built, its, meta):
    """Look at the report before downloading: the PDF pages as they will print, or the document as a web page."""
    st.subheader("👁️ Preview before downloading")
    st.caption("Word contains the same ordered content; pagination can differ from the PDF. To change "
               "something, edit the titles, comments, tables or charts (✏️ Edit chart) above and click "
               "*Build report files* again.")
    tabs = st.tabs(["PDF pages", "Document (web view)"])
    with tabs[0]:
        if "pdf" not in built:
            st.info("The PDF could not be built; see the message above.")
        else:
            pages = _pdf_pages(built["pdf"])
            if pages is None:
                st.info("Install pypdfium2 (`pip install pypdfium2`) to see the PDF pages here; the web view shows "
                        "the same content.")
            else:
                n = st.slider("Page", 1, len(pages), 1, key="rep_prev_page") if len(pages) > 1 else 1
                st.image(pages[n - 1], caption=f"Page {n} of {len(pages)}", width=760)
    with tabs[1]:
        if "html" in built:
            from jilfema.streamlit_compat import html_frame
            html_frame(built["html"].decode("utf-8") if isinstance(built["html"], bytes) else built["html"],
                            height=900, scrolling=True)
