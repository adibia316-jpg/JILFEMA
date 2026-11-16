"""One optional source panel feeding the existing endpoint evidence table."""

import json
import hashlib
import math

import pandas as pd
import streamlit as st
from jilfema import ecotox_sources as X, ecotox_endpoints as E, online
from jilfema.common import read_table


def _review(base, records):
    if not records:
        return
    st.markdown("**Review retrieved / imported records**")
    table = pd.DataFrame(records)
    leading = [
        "Compound",
        "Source",
        "Source record ID",
        "Endpoint",
        "Value",
        "Units",
        "Qualifier",
        "Species / strain",
        "Duration (h)",
        "Title",
        "Parameter",
        "Reported value",
        "Reference",
        "Source URL",
    ]
    front = [k for k in leading if k in table]
    st.dataframe(table[front], hide_index=True, column_config={"Source URL": st.column_config.LinkColumn()})
    st.download_button(
        "Download source records with original metadata",
        table.to_csv(index=False).encode("utf-8-sig"),
        "ecotoxicity_source_records.csv",
        "text/csv",
        key="ecsrc_download",
    )
    choice = st.selectbox(
        "Record to review",
        range(len(records)),
        format_func=lambda i: " · ".join(
            str(records[i].get(k) or "")
            for k in (
                "Compound",
                "Source",
                "Source record ID",
                "Endpoint",
                "Value",
                "Units",
                "Species / strain",
                "Duration (h)",
                "Title",
                "Parameter",
            )
        ),
        key="ecsrc_review",
    )
    r = records[choice]
    if r.get("Source") == "ChEMBL" and r.get("Document ID"):
        if st.button(
            "Retrieve original ChEMBL study citation",
            disabled=not online.enabled(),
            key="ecsrc_study_citation",
        ):
            try:
                updated = X.chembl_study(r)
                st.session_state["ec_source_records"] = X.merge(
                    st.session_state.get("ec_source_records", []), [updated]
                )
                r = updated
                st.success("Original article metadata added; numerical endpoint unchanged.")
            except Exception as exc:
                st.error(f"Study citation: {exc}")
    signature = str(r.get("Source record ID")) + str(choice)
    key = "ecsrc_confirm_" + signature
    with st.expander("Original metadata and reference"):
        st.json(r)
    if r.get("Source") in ("Europe PMC", "PubMed"):
        st.info(
            "This is a paper citation, not an extracted EC50. Open the paper, verify a numerical endpoint and use the endpoint entry/import below. Copy its reference and record URL."
        )
        st.text_area("Study reference to copy", str(r.get("Reference") or ""), key=key + "_citation")
        return
    if "threshold" in str(r.get("Evidence type", "")).lower():
        st.info(
            "This is a reference threshold (PNEC), not an EC10/EC50 observation. It remains available in the source records and bibliography."
        )
        return
    st.caption(
        "Confirm the biological group, source endpoint, relation, units, evidence type and exposure from the original record. "
        "Target names are not inferred from assay descriptions. A fish LC50 or cellular IC50 is not automatically EC50."
    )
    c = st.columns(3)
    group = c[0].selectbox("Confirmed organism / receptor", ["Choose…"] + E.GROUPS, key=key + "_group")
    endpoints = [
        "EC10",
        "EC50",
        "LC10",
        "LC50",
        "IC10",
        "IC50",
        "AC10",
        "AC50",
        "ErC10",
        "ErC50",
        "EyC10",
        "EyC50",
    ]
    endpoint = c[1].selectbox(
        "Confirmed endpoint",
        ["Choose…"] + endpoints,
        index=1 + endpoints.index(r["Endpoint"]) if r.get("Endpoint") in endpoints else 0,
        key=key + "_endpoint",
    )
    types = ["Measured", "Predicted", "Read-across", "Unspecified"]
    evidence = c[2].selectbox(
        "Confirmed evidence type",
        ["Choose…"] + types,
        index=1 + types.index(r["Evidence type"])
        if r.get("Evidence type") in types and r["Evidence type"] != "Unspecified"
        else 0,
        key=key + "_type",
    )
    c = st.columns(3)
    try:
        value = float(str(r.get("Value")).replace(",", "."))
        if not math.isfinite(value):
            value = None
    except (ValueError, TypeError):
        value = None
    value = c[0].number_input("Confirmed numerical value", value=value, format="%.8g", key=key + "_value")
    units = ["mg/L", "µg/L", "ng/L", "M", "mM", "µM", "nM", "pM", "pEC50"]
    unit = str(r.get("Units") or "").replace("ug/L", "µg/L").replace("uM", "µM")
    unit = c[1].selectbox(
        "Confirmed units",
        ["Choose…"] + units,
        index=1 + units.index(unit) if unit in units else 0,
        key=key + "_units",
    )
    relations = ["=", "<", ">", "<=", ">="]
    relation = c[2].selectbox(
        "Confirmed qualifier",
        ["Choose…"] + relations,
        index=1 + relations.index(r["Qualifier"]) if r.get("Qualifier") in relations else 0,
        key=key + "_relation",
    )
    c = st.columns(3)
    species = c[0].text_input(
        "Species / strain (retain source wording)", str(r.get("Species / strain") or ""), key=key + "_species"
    )
    duration = c[1].number_input(
        "Exposure duration (hours; blank = not reported)", min_value=0.0, value=None, key=key + "_duration"
    )
    mode = c[2].selectbox(
        "Assay mode",
        ["Unspecified", "Growth inhibition", "Agonist", "Antagonist", "Binding"],
        key=key + "_mode",
    )
    target = st.text_input("Receptor subtype (AR / ER only)", key=key + "_target")
    c = st.columns(3)
    levels = ["Unspecified", "Primary study", "Dossier summary", "Database compilation", "Prediction"]
    level = c[0].selectbox(
        "Evidence provenance level",
        levels,
        index=levels.index(r.get("Evidence level")) if r.get("Evidence level") in levels else 0,
        key=key + "_level",
    )
    region = c[1].text_input("Country / region", str(r.get("Country / region") or ""), key=key + "_region")
    reliability = c[2].text_input(
        "Study reliability (retain source scheme)",
        str(r.get("Study reliability") or ""),
        key=key + "_reliability",
    )
    guideline = st.text_input(
        "Test guideline / method", str(r.get("Test guideline") or ""), key=key + "_guideline"
    )
    original_reference = st.text_area(
        "Underlying original study reference (if supplied by dossier)",
        str(r.get("Original study reference") or ""),
        key=key + "_original_reference",
    )
    reference = st.text_area(
        "Study citation / additional reference", str(r.get("Reference") or ""), key=key + "_reference"
    )
    url = st.text_input("Source record URL", str(r.get("Source URL") or ""), key=key + "_url")
    agreed = st.checkbox(
        "I checked chemical identity and the endpoint context against the source", key=key + "_checked"
    )
    if st.button("Add reviewed observation to endpoint table", key=key + "_add", disabled=not agreed):
        try:
            if "Choose…" in (group, endpoint, evidence, unit, relation) or value is None:
                raise ValueError(
                    "Confirm group, endpoint, evidence type, numerical value, units and qualifier."
                )
            context = {
                "Group": group,
                "Endpoint": endpoint,
                "Evidence type": evidence,
                "Value": value,
                "Units": unit,
                "Qualifier": relation,
                "Species / strain": species,
                "Duration (h)": duration,
                "Assay mode": mode,
                "Receptor subtype": target,
                "Reference": reference,
                "Source URL": url,
                "Evidence level": level,
                "Country / region": region,
                "Study reliability": reliability,
                "Test guideline": guideline,
                "Original study reference": original_reference,
            }
            result = X.confirmed(r, base, context)
            st.session_state["ec_extra_records"] = E.merge(
                st.session_state.get("ec_extra_records", []), result
            )
            st.success(
                "Added to the existing endpoint table with source provenance. Refresh the view or change a filter to see it."
            )
        except (ValueError, TypeError, KeyError) as exc:
            st.error(str(exc))


def _imports(base):
    st.caption(
        "CSV/TSV/XLSX exports from any listed source can be mapped here. Native IUCLID .i6z archives, PDFs and merged/raw ECOTOX database ZIPs are not tabular endpoint exports."
    )
    upload = st.file_uploader("Source observation export", type=["csv", "tsv", "xlsx"], key="ecsrc_upload")
    if upload is None:
        return
    try:
        sheet = None
        if upload.name.lower().endswith(".xlsx"):
            sheet = st.selectbox("Source worksheet", pd.ExcelFile(upload).sheet_names, key="ecsrc_sheet")
        header = st.number_input("Source header row", min_value=1, value=1, step=1, key="ecsrc_header")
        upload.seek(0)
        frame = read_table(upload, sheet_name=sheet, header=int(header) - 1)
        if frame.empty:
            raise ValueError("No populated observations in this sheet/header selection.")
        st.dataframe(frame.head(100), hide_index=True)
        provider = st.selectbox(
            "Source of this export",
            X.directory().Source.tolist() + ["Other referenced source"],
            key="ecsrc_import_provider",
        )
        if provider == "Other referenced source":
            provider = st.text_input("Original source name", key="ecsrc_import_other")
        st.caption(
            "Map column names explicitly. Compound values must match your current list. Unmapped context can be confirmed one record at a time after staging. Retain study IDs and source citations."
        )
        keys = [
            "Compound",
            "Endpoint",
            "Value",
            "Units",
            "Qualifier",
            "Group",
            "Species / strain",
            "Duration (h)",
            "Source record ID",
            "Evidence type",
            "Reference",
            "Source URL",
            "Notes",
            "Evidence level",
            "Country / region",
            "Study reliability",
            "Test guideline",
            "Original study reference",
        ]
        mapping = {}
        mapping_id = hashlib.sha256(
            upload.getvalue() + str((sheet, int(header), list(frame.columns))).encode()
        ).hexdigest()[:12]
        options = ["Not mapped"] + frame.columns.tolist()
        for start in range(0, len(keys), 3):
            columns = st.columns(3)
            for field, column in zip(keys[start : start + 3], columns):
                candidate = next(
                    (
                        j + 1
                        for j, col in enumerate(frame.columns)
                        if str(col).strip().casefold() == field.casefold()
                    ),
                    0,
                )
                selected = column.selectbox(
                    field + " column", options, index=candidate, key="ecsrc_map_" + mapping_id + "_" + field
                )
                if selected != "Not mapped":
                    mapping[field] = selected
        default_ref = st.text_input(
            "Default study reference (only fills missing references)", key="ecsrc_import_ref"
        )
        default_url = st.text_input(
            "Default source record URL (only fills missing URLs)", key="ecsrc_import_url"
        )
        if st.button("Stage mapped source observations", key="ecsrc_stage"):
            if not provider.strip():
                raise ValueError("Name the original source.")
            staged = pd.DataFrame({field: frame[col] for field, col in mapping.items()})
            staged["Original record"] = [
                json.dumps(row, ensure_ascii=False, sort_keys=True, default=str)
                for row in frame.to_dict("records")
            ]
            defaults = {"Reference": default_ref, "Source URL": default_url}
            records = X.import_staged(staged, base, provider, upload.name, defaults)
            st.session_state["ec_source_records"] = X.merge(
                st.session_state.get("ec_source_records", []), records
            )
            st.success(
                f"{len(records)} rows staged. Review the source records below; no automatic endpoint pooling or numeric inference was performed."
            )
    except (ValueError, TypeError, KeyError, OSError) as exc:
        st.error(f"Source import: {exc}")


def panel(base):
    with st.expander("Find endpoint evidence · databases, literature and imports"):
        st.caption(
            "Search or import additional sources into this project, then review observations in the existing endpoint table. "
            "Network lookups follow your Online look-ups switch; previously retrieved records and imports work offline. "
            "Only the chemical query/identifier is sent, not sample files or measurements."
        )
        with st.expander("Available sources and access methods"):
            frame = X.directory()
            st.dataframe(frame, hide_index=True, column_config={"URL": st.column_config.LinkColumn()})
            st.download_button(
                "Download source directory",
                frame.to_csv(index=False).encode(),
                "ecotoxicity_sources.csv",
                "text/csv",
                key="ecsrc_directory",
            )
        view = st.radio(
            "Source workflow",
            [
                "Literature search",
                "ChEMBL effect concentrations",
                "NORMAN reference thresholds",
                "Import source export",
            ],
            horizontal=True,
            key="ecsrc_mode",
        )
        names = base.Compound.tolist()
        compound_name = st.selectbox("Compound for source lookup", names, key="ecsrc_compound")
        compound = base.loc[base.Compound.eq(compound_name)].iloc[0]
        disabled = not online.enabled()
        if view == "Literature search":
            query = st.text_input(
                "Paper search query (chemical name/CAS and endpoint or organism)",
                compound_name + " AND (EC50 OR LC50 OR ecotoxicity)",
                key="ecsrc_query_" + str(compound_name),
            )
            sources = st.multiselect(
                "Literature databases",
                ["Europe PMC", "PubMed"],
                default=["Europe PMC"],
                key="ecsrc_literature_sources",
            )
            limit = st.number_input("Paper results per source (up to 50)", 1, 50, 20, key="ecsrc_paper_limit")
            if st.button(
                "Search literature sources", disabled=disabled or not sources, key="ecsrc_literature_search"
            ):
                for source in sources:
                    try:
                        rows, total = X.literature(compound, query, source, limit)
                        st.session_state["ec_source_records"] = X.merge(
                            st.session_state.get("ec_source_records", []), rows
                        )
                        st.info(
                            f"{source}: {len(rows)} records returned of {total} matches. Results are limited, not exhaustive evidence."
                        )
                    except Exception as exc:
                        st.error(f"{source}: {exc}")
        elif view == "ChEMBL effect concentrations":
            query = st.text_input(
                "ChEMBL chemical identity query",
                compound_name,
                key="ecsrc_chembl_query_" + str(compound_name),
            )
            if st.button("Find ChEMBL chemical identities", disabled=disabled, key="ecsrc_chembl_find"):
                try:
                    st.session_state["ecsrc_molecules"] = {
                        "Compound": compound_name,
                        "SMILES": str(compound.SMILES),
                        "rows": X.chembl_molecules(query),
                    }
                except Exception as exc:
                    st.error(f"ChEMBL identity search: {exc}")
            saved = st.session_state.get("ecsrc_molecules", {})
            if saved.get("Compound") == compound_name and saved.get("SMILES") == str(compound.SMILES):
                rows = saved["rows"]
                if rows:
                    st.dataframe(pd.DataFrame(rows), hide_index=True)
                    idx = st.selectbox(
                        "ChEMBL identity to use",
                        range(len(rows)),
                        format_func=lambda i: rows[i]["ChEMBL ID"] + " · " + rows[i]["Preferred name"],
                        key="ecsrc_molecule",
                    )
                    identifier = rows[idx]["ChEMBL ID"]
                    confirmed = st.checkbox(
                        "This ChEMBL identity matches the selected compound (check structure/salt/stereochemistry)",
                        key="ecsrc_identity_" + identifier + "_" + str(compound.SMILES),
                    )
                    limit = st.number_input(
                        "Activity records to retrieve (up to 100)", 1, 100, 50, key="ecsrc_activity_limit"
                    )
                    if st.button(
                        "Retrieve ChEMBL effect concentrations",
                        disabled=disabled or not confirmed,
                        key="ecsrc_chembl_get",
                    ):
                        try:
                            rows, total = X.chembl_activities(compound, identifier, limit)
                            st.session_state["ec_source_records"] = X.merge(
                                st.session_state.get("ec_source_records", []), rows
                            )
                            st.info(
                                f"{len(rows)} activities returned of {total} matches. First-page retrieval is limited; no organism or receptor group assigned automatically."
                            )
                        except Exception as exc:
                            st.error(f"ChEMBL activities: {exc}")
                else:
                    st.info("No matching identity returned; try a synonym/CAS or import a referenced export.")
        elif view == "NORMAN reference thresholds":
            nsid = st.text_input("NORMAN SusDat ID (NS followed by 8 digits)", key="ecsrc_nsid")
            checked = st.checkbox(
                "I checked the NORMAN substance identity against this compound",
                key="ecsrc_norman_identity_" + compound_name,
            )
            if st.button(
                "Retrieve NORMAN PNEC reference values",
                disabled=disabled or not checked,
                key="ecsrc_norman_get",
            ):
                try:
                    rows = X.norman_thresholds(compound, nsid)
                    st.session_state["ec_source_records"] = X.merge(
                        st.session_state.get("ec_source_records", []), rows
                    )
                    st.info(
                        f"{len(rows)} reference thresholds returned; these do not populate the EC50 chart."
                    )
                except Exception as exc:
                    st.error(f"NORMAN: {exc}")
        else:
            _imports(base)
        if disabled and view != "Import source export":
            st.caption("Online look-ups are off. Enable them in Settings → Online services to send a query.")
        records = X.current(st.session_state.get("ec_source_records", []), base)
        _review(base, records)
        st.caption(
            "Several sources can cite the same experiment. Source records are not independent replicates; no cross-source mean or study count is calculated automatically."
        )
