# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""JILFEMA — offline statistics for chemical analysis.

Developed by Adibia .U. Nathan.

Run with:  streamlit run app.py
"""

from pathlib import Path

import streamlit as st

from jilfema import (
    activity,
    i18n,
    presentation,
    project,
    report,
    security,
    state,
    workspaces,
)
from jilfema.common import EXAMPLES, PLOT_TEMPLATES, download_df, read_table_clean
from jilfema.modules import (
    batch_page,
    calibration,
    charts,
    descriptive,
    doe,
    dossier_page,
    ecotox,
    gallery_page,
    genomics,
    help_page,
    kinetics,
    models_page,
    ms_ident,
    multivariate,
    power_page,
    qc,
    regression,
    report_page,
    spatial_page,
    tests,
    water,
)
from jilfema.platform import IS_BROWSER

st.set_page_config(
    page_title="JILFEMA", page_icon=str(presentation.logo_path()), layout="wide"
)
i18n.install()  # every text on screen goes through the chosen language's translation file
if "ui_lang" not in st.session_state:
    st.session_state["ui_lang"] = i18n.saved_language()
i18n.set_language(
    st.session_state["ui_lang"], st.session_state.get("i18n_collect", False)
)
if i18n.current() in i18n.RTL:
    st.markdown(i18n.RTL_CSS, unsafe_allow_html=True)
if security.token_required() and not st.session_state.get("_access_ok"):
    # started by launch.py: only pages opened with this start's access key may use JILFEMA
    if security.token_ok(st.query_params.get("token")):
        st.session_state["_access_ok"] = (
            True  # the key stays in the address so that refreshing (F5) works
        )
    else:
        st.error(
            "Access denied. Open JILFEMA with its launcher (desktop icon, start_windows.bat or "
            "start_mac.command); the address it opens contains a one-time access key."
        )
        st.stop()
st.session_state["_seq"] = (
    0  # restart widget-key numbering on every run (see report.next_key)
)
workspaces.ensure(st.session_state)
state.restore()  # settings of pages that are not on screen come back when you return to them

PAGES = {
    "🏠 Data": None,
    "🗂️ Compound evidence": dossier_page.render,
    "📊 Descriptive statistics": descriptive.render,
    "🧪 Hypothesis tests": tests.render,
    "📈 Correlation & regression": regression.render,
    "📏 Calibration & validation": calibration.render,
    "🧭 Design of experiments": doe.render,
    "🔬 Multivariate (PCA, HCA, PLS)": multivariate.render,
    "⏱️ Kinetics & degradation": kinetics.render,
    "💧 Water quality": water.render,
    "🐟 Ecotoxicology": ecotox.render,
    "🧬 MS identification": ms_ident.render,
    "🌳 Sequences & phylogeny": genomics.render,
    "✅ QC control charts": qc.render,
    "🗺️ Spatial analysis": spatial_page.render,
    "🎨 Chart builder": charts.render,
    "🖼️ Chart gallery": gallery_page.render,
    "🧮 Mixed models & GLMs": models_page.render,
    "📐 Power & sample size": power_page.render,
    "🧰 Templates & batch": batch_page.render,
    "📄 Report": report_page.render,
    "❓ Help": help_page.render,
}


# Keep canonical page names so saved projects and help shortcuts keep working.
WORKFLOWS = {
    "MS · targets & screening": ["🧬 MS identification"],
    "Start & data": ["🏠 Data", "🧰 Templates & batch"],
    "Statistics & modelling": [
        "📊 Descriptive statistics",
        "🧪 Hypothesis tests",
        "📈 Correlation & regression",
        "🔬 Multivariate (PCA, HCA, PLS)",
        "🧮 Mixed models & GLMs",
        "📐 Power & sample size",
    ],
    "Method development & QC": [
        "📏 Calibration & validation",
        "🧭 Design of experiments",
        "✅ QC control charts",
    ],
    "Chemical & biological analysis": [
        "🗂️ Compound evidence",
        "⏱️ Kinetics & degradation",
        "💧 Water quality",
        "🐟 Ecotoxicology",
        "🌳 Sequences & phylogeny",
        "🗺️ Spatial analysis",
    ],
    "Charts & reporting": ["🎨 Chart builder", "🖼️ Chart gallery", "📄 Report"],
    "Help & guidance": ["❓ Help"],
}


def _change_workflow():
    st.session_state["nav_page"] = WORKFLOWS[st.session_state["nav_workflow"]][0]


def _open_chemistry(tool):
    st.session_state["nav_page"] = "🧬 MS identification"
    st.session_state["ms_function"] = tool


def _open_ecotoxicity():
    st.session_state["nav_page"] = "🐟 Ecotoxicology"
    st.session_state["et_function"] = "🦠 Algae & cyanobacteria growth (OECD 201)"


def _show_projects():
    st.session_state["show_project_panel"] = True


def data_page():
    st.subheader("Analysis workspace")
    st.button("Open project", on_click=_show_projects)
    if st.session_state.get("show_project_panel"):
        project_box(st)
        st.button(
            "Close project panel",
            on_click=lambda: st.session_state.pop("show_project_panel", None),
        )
    st.markdown(
        "Your workspace for **chemical analysis**: target quantification, suspect screening, non-target "
        "analysis and ecotoxicity, supported by calibration, statistics, QC and reporting. "
        "Core analysis runs locally on your computer."
    )
    st.subheader("Your chemical analysis workflow")
    st.caption(
        "Import and review your measurements, quantify known targets, then investigate suspects and unknown features."
    )
    tracks = [
        (
            "Target analysis",
            "Quantify known compounds using standards, internal standards, blanks and QCs.",
            "📊 Quantitation batch (many samples & compounds)",
        ),
        (
            "Suspect screening",
            "Match features to a candidate list, then review MS/MS, retention time and other evidence.",
            "🧪 Non-target screening (many samples)",
        ),
        (
            "Non-target analysis",
            "Detect and align features, check blanks and QCs, compare samples and investigate unknowns.",
            "🧪 Non-target screening (many samples)",
        ),
    ]
    for column, (title, description, tool) in zip(st.columns(3), tracks):
        with column.container(border=True):
            st.markdown(f"**{title}**")
            st.caption(description)
            st.button(
                f"Open {title.lower()}",
                key=f"start_{title}",
                on_click=_open_chemistry,
                args=(tool,),
            )
    st.button(
        "Import & inspect MS files",
        on_click=_open_chemistry,
        args=("📂 Import & convert files",),
    )
    st.button("Cyanobacteria ecotoxicity · OECD 201", on_click=_open_ecotoxicity)
    st.caption(
        "Waters Xevo G3 QTof and Agilent LC-HRMS: start with Import & inspect MS files. "
        "Vendor support depends on the acquisition and available converter; mzML is the common interchange format. "
        "The same workflows accept wastewater and other sample matrices."
    )
    st.caption(
        "Suspect and non-target workflows share the same feature table. Suspect matching is in the Suspects "
        "and annotation views after processing; a mass match alone does not confirm identity."
    )
    from jilfema.modules import instrument_page

    instrument_page.tool()
    df = st.session_state.get("df")
    if df is None:
        st.info(
            "**Start here:** load a CSV or Excel file in the sidebar, choose an example dataset, "
            "or create an experimental design under *Design of experiments*. New to JILFEMA? Open "
            "**❓ Help** in the *Help & guidance* workflow for how to use every module, workflows and demo charts."
        )
        return
    st.subheader(f"Current data: {st.session_state.get('data_name', '')}")
    st.caption(
        f"{df.shape[0]} rows × {df.shape[1]} columns. You can edit cells, paste values, or add rows below."
    )
    edited = st.data_editor(
        df, num_rows="dynamic", key=f"editor_{st.session_state.get('data_version', 0)}"
    )
    if st.button("Apply edits"):
        st.session_state["df"] = edited.reset_index(drop=True)
        st.session_state["data_version"] = st.session_state.get("data_version", 0) + 1
        st.rerun()
    download_df(edited.reset_index(drop=True), "jilfema_data", "Download data (CSV)")
    with st.expander("Column types"):
        st.dataframe(df.dtypes.astype(str).rename("Type"))
    from jilfema.modules import missing_page

    missing_page.tool(
        df
    )  # shown only if the data have empty cells or values below the limit


def _open_project(data, label):
    try:
        proj = project.read(data)
        project.apply(st.session_state, proj)
    except (OSError, ValueError) as e:
        st.session_state["_proj_msg"] = ("error", str(e))
        return
    st.session_state["_proj_msg"] = ("success", f"Opened {label}.")


def _open_uploaded():
    up = st.session_state.get("proj_up")
    if up is not None:
        _open_project(up.getvalue(), up.name)


def _open_autosave():
    with open(project.autosave_path(), "rb") as fh:
        _open_project(fh.read(), "the last session")


def _project_action(action):
    S = st.session_state
    try:
        if action == "new":
            workspaces.new(
                S, S.get("new_project_name"), S.get("new_project_folder") or None
            )
        elif action == "open":
            workspaces.open_saved(S, S["saved_project_choice"])
        elif action == "browse":
            selected = workspaces.browse_folder(S["project_directory"])
            if selected:
                workspaces.use_folder(S, selected)
                S["project_folder_input"] = selected
        elif action == "folder":
            workspaces.use_folder(S, S.get("project_folder_input", ""))
        elif action == "save":
            path = workspaces.save(S)
            S["_proj_msg"] = ("success", f"Saved {path}")
    except (OSError, ValueError, KeyError) as exc:
        S["_proj_msg"] = ("error", str(exc))


def project_box(sb):
    S = st.session_state
    with sb.expander("Project · new, save or open"):
        msg = S.pop("_proj_msg", None)
        if msg:
            getattr(st, msg[0])(msg[1])
        st.text_input("Project name", key="proj_name")
        st.caption(
            "Page settings and tables stay with this project. MS raw files stay loaded while switching "
            "between projects in this session; reopen their original files after restarting the app."
        )
        if not IS_BROWSER:
            st.text_input(
                "Save folder on this computer",
                value=S["project_directory"],
                key="project_folder_input",
            )
            st.button("Use this folder", on_click=_project_action, args=("folder",))
            import sys
            if sys.platform == "win32":
                st.button("Browse for folder", on_click=_project_action, args=("browse",))
            st.caption("Current folder: " + S["project_directory"])
            st.button(
                "Save project to folder", on_click=_project_action, args=("save",)
            )
        if st.button("Prepare downloadable project", key="proj_build"):
            try:
                S["_proj_bytes"] = project.build(S, S["proj_name"])
            except (OSError, ValueError) as exc:
                st.error(str(exc))
        if S.get("_proj_bytes"):
            st.caption("Snapshot: prepare again after editing.")
            st.download_button(
                "Download project",
                S["_proj_bytes"],
                workspaces.safe_name(S["proj_name"]) + project.SUFFIX,
                "application/zip",
                key="proj_dl",
            )
        st.text_input("New project name (optional)", key="new_project_name")
        if not IS_BROWSER:
            st.text_input(
                "New project folder (optional absolute path)", key="new_project_folder"
            )
        st.button("New project", on_click=_project_action, args=("new",))
        if not IS_BROWSER:
            records = workspaces.registry()
            available = [k for k in records if k != S["project_id"]]
            if available:
                st.selectbox(
                    "Saved projects",
                    available,
                    key="saved_project_choice",
                    format_func=lambda k: records[k]["name"],
                )
                st.button(
                    "Open saved project", on_click=_project_action, args=("open",)
                )
        st.file_uploader(
            "Open a project file", type=[project.SUFFIX.lstrip(".")], key="proj_up"
        )
        st.button(
            "Open uploaded project",
            key="proj_open",
            on_click=_open_uploaded,
            disabled=S.get("proj_up") is None,
        )
        if not IS_BROWSER:
            st.checkbox("Autosave to this computer", True, key="proj_autosave")
            if S.get("_autosave_error"):
                st.warning("Autosave did not complete: " + S["_autosave_error"])
            if Path(project.autosave_path()).is_file():
                st.button("Recover previous-version autosave", on_click=_open_autosave)
            path = workspaces.autosave_file(S)
            if path.exists() and not S.get("_autosave_t"):
                st.button(
                    "Recover this project's autosave",
                    on_click=lambda: _open_project(path.read_bytes(), path.name),
                )


def sidebar():
    sb = st.sidebar
    sb.subheader("Workspace")
    from jilfema import __author__, __copyright__, __version__

    with sb.expander("About JILFEMA"):
        st.write(f"Developed by {__author__}")
        st.caption(f"Version {__version__}")
        st.caption(__copyright__)
        st.caption(
            "Source credits and bibliography: open Report → Credits & references."
        )
    sb.selectbox(
        "🌐 Language",
        list(i18n.LANGUAGES),
        key="ui_lang",
        format_func=i18n.label,
        on_change=lambda: i18n.save_language(st.session_state["ui_lang"]),
        help="Language of the menus, buttons and help texts that have been translated (others stay in "
        "English) and of the AI assistant's answers. Translations can be improved in ❓ Help → "
        "🌐 Translations.",
    )
    current = st.session_state.get("nav_page", "🏠 Data")
    if current not in PAGES:
        current = "🏠 Data"
        st.session_state["nav_page"] = current
    workflow = next(name for name, pages in WORKFLOWS.items() if current in pages)
    st.session_state["nav_workflow"] = workflow
    sb.selectbox(
        "Workflow", list(WORKFLOWS), key="nav_workflow", on_change=_change_workflow
    )
    page = sb.radio("Analysis", WORKFLOWS[workflow], key="nav_page", format_func=i18n.t)
    sb.caption(
        "Choose a workflow to see its related analyses. Your data stay loaded when you switch."
    )
    workspaces.switch_data(st.session_state, page)
    basket = (
        sb.empty()
    )  # filled in after the page has run, so the count includes items just added
    sb.divider()
    sb.subheader("Data")
    up = sb.file_uploader(
        "Load CSV / Excel",
        type=["csv", "txt", "tsv", "xlsx", "xls"],
        key="workspace_upload_" + st.session_state["workspace_scope"],
    )
    sheet = None
    if up is not None and up.name.lower().endswith((".xlsx", ".xls")):
        import pandas as pd

        try:
            sheets = pd.ExcelFile(up).sheet_names
            sheet = sb.selectbox("Sheet", sheets, key=f"sheet_{up.file_id}")
            up.seek(0)
            if (
                st.session_state.get("_ec_excel_upload", {}).get("File id")
                != up.file_id
            ):
                st.session_state["_ec_excel_upload"] = {
                    "Name": up.name,
                    "Data": up.getvalue(),
                    "File id": up.file_id,
                }
        except Exception as exc:
            sb.error(f"Could not read workbook: {exc}")
            up = None
    upload_key = (up.file_id, sheet) if up is not None else None
    if up is not None and st.session_state.get("upload_id") != upload_key:
        try:
            st.session_state["df"] = read_table_clean(up, sheet_name=sheet)
            st.session_state["data_name"] = up.name
            st.session_state["upload_id"] = upload_key
            st.session_state["data_version"] = (
                st.session_state.get("data_version", 0) + 1
            )
        except Exception as e:  # noqa: BLE001 - show any parse error to the user
            sb.error(f"Could not read file: {e}")
    ex = sb.selectbox("…or load an example", ["—"] + list(EXAMPLES))
    if ex != "—" and sb.button("Load example"):
        st.session_state["df"] = EXAMPLES[ex]()
        st.session_state["data_name"] = ex
        st.session_state.pop("load_report", None)
        st.session_state["data_version"] = st.session_state.get("data_version", 0) + 1
    if st.session_state.get("df") is not None:
        df = st.session_state["df"]
        sb.caption(
            f"Loaded: **{st.session_state.get('data_name', '')}** ({df.shape[0]}×{df.shape[1]})"
        )
    if not st.session_state.get("show_project_panel"):
        project_box(sb)
    sb.divider()
    with sb.expander("Plot settings"):
        st.selectbox("Plot style", PLOT_TEMPLATES, key="template")
        st.selectbox(
            "Export image format", ["png", "svg", "jpeg", "webp"], key="export_format"
        )
        size = st.radio(
            "Export size",
            ["As on screen", "Fixed size (cm, dpi)"],
            key="export_size",
            help="Fixed size: the saved image has exactly this size and resolution (as R ggsave), "
            "e.g. 8.5 cm (one journal column) or 17 cm (two columns) at 300–600 dpi.",
        )
        if size == "As on screen":
            st.slider("Export resolution (scale)", 1, 6, 3, key="export_scale")
        else:
            c1, c2, c3 = st.columns(3)
            c1.number_input("Width (cm)", 3.0, 60.0, 17.0, 0.5, key="export_w_cm")
            c2.number_input("Height (cm)", 3.0, 60.0, 12.0, 0.5, key="export_h_cm")
            c3.number_input("dpi", 72, 1200, 300, 50, key="export_dpi")
    with sb.expander("🗒️ Activity log"):
        st.toggle(
            "Record what is done (activity log)",
            True,
            key="activity_on",
            help="Data loaded or changed, pages, report items, downloads … with time and data checksum; saved "
            "with the project. Off: nothing is recorded.",
        )
        st.toggle(
            "Record manual integrations (who changed which peak, when and why)",
            True,
            key="qb_audit_on",
            help="Every manual integration, its boundaries and the reason you choose; listed in the "
            "quantitation QA/QC view and saved with the batch.",
        )
    with sb.expander("⚙️ Online services (off by default)"):
        online_settings()
    return page, basket


def online_settings():
    """Switches for the optional online features; nothing goes online unless one is switched on."""
    from jilfema import online, updater

    s = online.settings()
    st.caption(
        "JILFEMA works offline. Each switch allows one kind of request; only formulas, masses, names, public sequence/literature queries, accession IDs or "
        "fragment lists are sent — never your files or results. Every request is logged in "
        "~/.jilfema/online_log.txt."
    )
    new = {
        "lookups": st.toggle(
            "Online look-ups (PubChem, NCBI, PubMed, MassBank, CompTox)",
            s["lookups"],
            key="os_lookups",
        ),
        "maps": st.toggle(
            "Map backgrounds (street, satellite, terrain)", s["maps"], key="os_maps"
        ),
        "limits": st.toggle(
            "Fetch current limit-value lists (EQS)", s["limits"], key="os_limits"
        ),
        "updates": st.toggle("Check for new versions", s["updates"], key="os_updates"),
    }
    new["comptox_key"] = st.text_input(
        "CompTox API key (optional, free from the US EPA)",
        s["comptox_key"],
        type="password",
        key="os_ctx",
    )
    if new != {k: s[k] for k in new}:
        online.save_settings(**new)
    if new["updates"]:
        st.caption(f"This version: {updater.__version__}")
        if st.button("Check now", key="os_check"):
            try:
                st.session_state["update_info"] = updater.check()
            except Exception as e:  # noqa: BLE001
                st.session_state["update_info"] = {"error": str(e)}
        info = st.session_state.get("update_info")
        if info and info.get("error"):
            st.warning(f"Could not check: {info['error']}")
        elif info:
            if not info["newer"]:
                st.success(f"Up to date (latest: {info['version'] or '—'}).")
            else:
                st.info(f"New version {info['version']} available.")
                if info.get("notes"):
                    st.markdown(info["notes"][:1500])
                if updater.can_update_in_place():
                    if st.button("⬇️ Download and install", key="os_update"):
                        try:
                            b = updater.update(info)
                            st.success(
                                f"Installed. Restart JILFEMA. The old version is kept in {b}."
                            )
                        except Exception as e:  # noqa: BLE001
                            st.error(str(e))
                elif info.get("page"):
                    st.markdown(
                        f"[Open the release page]({info['page']}) to download it."
                    )


presentation.header(st.session_state["proj_name"])
page, basket = sidebar()
st.session_state["current_page"] = page.split(" ", 1)[1]
st.session_state["_page_names"] = list(PAGES)
help_page.page_help(page)
if PAGES[page] is None:
    data_page()
else:
    PAGES[page](st.session_state.get("df"))

n = len(report.items())
if n:
    basket.caption(
        f"📄 Report basket: **{n}** item{'s' if n != 1 else ''} — "
        "open *Report* to export"
    )

st.caption("Developed by Adibia .U. Nathan")
state.remember()
activity.track()
if not IS_BROWSER and st.session_state.get("proj_autosave", True):
    project.autosave(st.session_state)
