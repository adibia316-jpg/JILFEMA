"""Explicit local Toolbox connection and source-preserving batch evidence retrieval."""

from jilfema.streamlit_compat import responsive

import hashlib
import json
import sys
import pandas as pd
import streamlit as st
from jilfema import toolbox as T


def _catalog(client, route):
    result = client.get(route)
    if not isinstance(result, list):
        raise ValueError("The service did not return a documented catalog list.")
    return result


def _reference(client, guid):
    try:
        return client.get("/api/v6/about/object/{objectGuid}", {"objectGuid": guid})
    except Exception as exc:
        return {"Reference status": "Unavailable", "Error": str(exc)}


def render(base):
    S = st.session_state
    st.subheader("OECD QSAR Toolbox · local WebAPI")
    st.caption(
        "Run desktop JILFEMA and Toolbox WebSuite on the same Windows computer. This connector uses the supplied v6 API contract. "
        "It does not require internet or the Online look-ups switch. Selected calculations run in your Toolbox installation; "
        "database records, model predictions and EPI outputs remain distinct."
    )
    address = st.text_input("Toolbox local service address", T.DEFAULT, key="tb_address")
    enabled = st.checkbox("Enable local Toolbox requests", False, key="tb_enabled")
    if sys.platform == "emscripten":
        st.info(
            "The tablet browser version supports saved evidence review. Live Toolbox requests require desktop Python on the Toolbox computer."
        )
        enabled = False
    if st.button("Connect and check Toolbox versions", disabled=not enabled, key="tb_connect"):
        S.pop("tb_client", None)
        S.pop("tb_connection", None)
        try:
            client = T.Client(address, enabled=enabled)
            versions = client.connect()
            S["tb_client"] = client
            S["tb_connection"] = versions
            for key in (
                "tb_matches",
                "tb_match_signature",
                "tb_calculators",
                "tb_models",
                "tb_positions",
                "tb_endpoints",
                "tb_errors",
                "tb_retrieval_errors",
            ):
                S.pop(key, None)
        except Exception as exc:
            st.error(str(exc))
    client = S.get("tb_client") if enabled else None
    try:
        if client and client.address != T.origin(address):
            client = None
    except ValueError:
        client = None
    if client:
        st.success("Connected to " + client.address)
        st.json(S.get("tb_connection", {}), expanded=False)
        selected = st.multiselect(
            "Compounds to match in Toolbox",
            base.Compound.tolist(),
            default=base.Compound.tolist()[:10],
            key="tb_compounds",
        )
        ignore = st.checkbox(
            "Allow the same connectivity with different or unspecified stereochemistry",
            False,
            key="tb_ignore_stereo",
        )
        signature = hashlib.sha256(
            (
                client.address
                + str(ignore)
                + json.dumps(sorted(selected))
                + base[["Compound", "SMILES"]].to_json()
            ).encode()
        ).hexdigest()
        if st.button("Match selected compounds in Toolbox", disabled=not selected, key="tb_match"):
            matches = {}
            errors = []
            for _, row in base[base.Compound.isin(selected)].iterrows():
                try:
                    matches[row["Compound"]] = client.match(row, ignore)
                    if not matches[row["Compound"]]:
                        errors.append(
                            row["Compound"]
                            + ": no verified match. Register unknown structures in Toolbox itself, then retry."
                        )
                except Exception as exc:
                    errors.append(f"{row['Compound']}: {exc}")
            S["tb_matches"] = matches
            S["tb_match_signature"] = signature
            S["tb_errors"] = errors
        for error in S.get("tb_errors", []):
            st.warning(error)
        matches = S.get("tb_matches", {}) if S.get("tb_match_signature") == signature else {}
        chemicals = {}
        for name, candidates in matches.items():
            if not candidates:
                continue
            options = {str(T.field(c, "ChemId")): c for c in candidates}
            id_ = st.selectbox(
                "Toolbox identity for " + name,
                list(options),
                format_func=lambda k, opts=options: (
                    str((T.field(opts[k], "Names") or ["Unnamed"])[0]) + " · ChemID " + k
                ),
                key="tb_chem_" + hashlib.sha256((signature + name).encode()).hexdigest()[:12],
            )
            chemicals[name] = options[id_]
            with st.expander(name + " · returned structure and identifiers"):
                st.json(options[id_])
        if chemicals:
            st.caption(
                "All retrieval buttons below run over the verified selected compounds. Ambiguous matches require an explicit identity choice; no unknown compound is registered automatically."
            )
            if st.button("Load available property calculators", key="tb_load_calculators"):
                try:
                    S["tb_calculators"] = _catalog(client, "/api/v6/calculation")
                except Exception as exc:
                    st.error(str(exc))
            calculators = S.get("tb_calculators", [])
            catalog = {str(T.field(c, "Guid")): c for c in calculators}
            chosen = st.multiselect(
                "Property calculators (choose BCF, log Kow or other available calculators)",
                list(catalog),
                format_func=lambda k: (
                    str(T.field(catalog[k], "Caption", k))
                    + " · "
                    + str(T.field(catalog[k], "Units", "") or "")
                ),
                key="tb_calculator_choice",
            )
            if chosen:
                with st.expander("Calculator descriptions and observed/calculated status"):
                    st.dataframe(pd.DataFrame([catalog[k] for k in chosen]), hide_index=True)
            if st.button(
                "Run selected calculators for matched compounds",
                disabled=not chosen,
                key="tb_run_calculators",
            ):
                records = S.get("tb_records", [])
                errors = []
                for guid in chosen:
                    reference = _reference(client, guid)
                    for _, row in base[base.Compound.isin(chemicals)].iterrows():
                        chem = chemicals[row["Compound"]]
                        try:
                            id_ = T.field(chem, "ChemId")
                            route = "/api/v6/calculation/{calculatorGuid}/{chemId}"
                            value = client.get(route, {"calculatorGuid": guid, "chemId": id_})
                            if value is None:
                                raise ValueError("The calculator returned no result.")
                            url = route.replace("{calculatorGuid}", guid).replace("{chemId}", str(id_))
                            records.append(
                                client.record(row, chem, "Calculator", value, url, catalog[guid], reference)
                            )
                        except Exception as exc:
                            errors.append(
                                f"{row['Compound']} / {T.field(catalog[guid], 'Caption', guid)}: {exc}"
                            )
                S["tb_records"] = records
                S["tb_retrieval_errors"] = errors
            with st.expander("Retrieve database endpoint records · preserve study metadata"):
                st.caption(
                    "Data can contain experimental, predicted or read-across records. Review DataType and original metadata; a database row is not automatically a measured endpoint."
                )
                if st.button("Load endpoint positions", key="tb_load_endpoints"):
                    try:
                        S["tb_positions"] = _catalog(client, "/api/v6/data/endpointtree")
                    except Exception as exc:
                        st.error(str(exc))
                positions = S.get("tb_positions", [])
                if positions:
                    position = st.selectbox("Endpoint-tree position", positions, key="tb_position")
                    if st.button("Load endpoints at this position", key="tb_load_endpoint_names"):
                        try:
                            S["tb_endpoints"] = {
                                "position": position,
                                "values": client.get("/api/v6/data/endpoint", query={"position": position}),
                            }
                        except Exception as exc:
                            st.error(str(exc))
                    listed = S.get("tb_endpoints", {})
                    endpoints = listed.get("values", []) if listed.get("position") == position else []
                    endpoint = st.selectbox("Endpoint", endpoints, key="tb_endpoint") if endpoints else None
                    if endpoint and st.button("Retrieve selected endpoint records", key="tb_run_data"):
                        records = S.get("tb_records", [])
                        errors = []
                        for _, row in base[base.Compound.isin(chemicals)].iterrows():
                            chem = chemicals[row["Compound"]]
                            id_ = T.field(chem, "ChemId")
                            try:
                                route = "/api/v6/data/{chemId}"
                                result = client.get(
                                    route,
                                    {"chemId": id_},
                                    {"position": position, "endpoint": endpoint, "includeMetadata": True},
                                )
                                records.append(
                                    client.record(
                                        row,
                                        chem,
                                        "Database",
                                        result,
                                        route.replace("{chemId}", str(id_)),
                                        reference={
                                            "Position": position,
                                            "Endpoint": endpoint,
                                            "Metadata requested": True,
                                        },
                                    )
                                )
                            except Exception as exc:
                                errors.append(f"{row['Compound']}: {exc}")
                        S["tb_records"] = records
                        S["tb_retrieval_errors"] = errors
                    if st.button("Load QSAR models at this position", key="tb_load_models"):
                        try:
                            S["tb_models"] = {
                                "position": position,
                                "values": client.get("/api/v6/qsar/list/{position}", {"position": position}),
                            }
                        except Exception as exc:
                            st.error(str(exc))
                    models = S.get("tb_models", {})
                    models = models.get("values", []) if models.get("position") == position else []
                    model_map = {str(T.field(m, "Guid")): m for m in models}
                    model = (
                        st.selectbox(
                            "QSAR model",
                            list(model_map),
                            format_func=lambda k: str(T.field(model_map[k], "Caption", k)),
                            key="tb_model",
                        )
                        if model_map
                        else None
                    )
                    if model and st.button("Check domain and run selected QSAR model", key="tb_run_model"):
                        records = S.get("tb_records", [])
                        errors = []
                        reference = _reference(client, model)
                        for _, row in base[base.Compound.isin(chemicals)].iterrows():
                            chem = chemicals[row["Compound"]]
                            id_ = T.field(chem, "ChemId")
                            params = {"qsarGuid": model, "chemId": id_}
                            try:
                                domain = client.get("/api/v6/qsar/domain/{qsarGuid}/{chemId}", params)
                                result = client.get("/api/v6/qsar/apply/{qsarGuid}/{chemId}", params)
                                if result is None:
                                    raise ValueError("The model returned no prediction.")
                                records.append(
                                    client.record(
                                        row,
                                        chem,
                                        "QSAR prediction",
                                        result,
                                        f"/api/v6/qsar/apply/{model}/{id_}",
                                        model_map[model],
                                        reference,
                                        domain,
                                    )
                                )
                            except Exception as exc:
                                errors.append(f"{row['Compound']}: {exc}")
                        S["tb_records"] = records
                        S["tb_retrieval_errors"] = errors
    else:
        st.info(
            "Start Toolbox WebSuite, enable the local connection and click Connect. Saved evidence below can be reviewed without a live service."
        )
    for error in S.get("tb_retrieval_errors", []):
        st.warning(error)
    with st.expander("Import saved JILFEMA Toolbox evidence JSON"):
        up = st.file_uploader("Toolbox evidence JSON", type=["json"], key="tb_evidence_upload")
        if up is not None and st.button("Import Toolbox evidence", key="tb_evidence_import"):
            try:
                doc = json.loads(up.getvalue())
                if not isinstance(doc, list) or not all(
                    isinstance(r, dict)
                    and r.get("Kind") in ("Calculator", "Database", "QSAR prediction")
                    and "Result" in r
                    for r in doc
                ):
                    raise ValueError("Use a JILFEMA Toolbox evidence JSON export.")
                accepted = T.current_records(doc, base)
                if not accepted:
                    raise ValueError("No evidence matches the current compound names and structures.")
                S["tb_records"] = accepted
                st.success("Toolbox evidence imported offline.")
            except (ValueError, TypeError) as exc:
                st.error(str(exc))
    saved = S.get("tb_records", [])
    records = T.current_records(saved, base)
    if len(records) < len(saved):
        st.caption("Evidence for other compound names/structures is hidden.")
    if records:
        st.subheader("Toolbox source evidence")
        st.warning(
            "Keep qualifiers, ranges, original metadata, model references and domain explanations. These records do not overwrite measured inputs or EPI predictions."
        )
        table = T.records_table(records)
        if not table.empty:
            front = [
                "Compound",
                "Kind",
                "Parameter / model",
                "Endpoint",
                "Value",
                "Qualifier",
                "MinValue",
                "MinQualifier",
                "MaxValue",
                "MaxQualifier",
                "Unit",
                "Evidence type",
                "DomainResult",
                "Domain check",
                "MetaData",
            ]
            ordered = table[[c for c in front if c in table] + [c for c in table if c not in front]]
            responsive(st.dataframe, ordered, hide_index=True, stretch=True)
            st.download_button(
                "Download Toolbox evidence CSV",
                table.to_csv(index=False).encode("utf-8-sig"),
                "toolbox_evidence.csv",
                "text/csv",
                key="tb_csv",
            )
        else:
            st.warning(
                "The saved responses contain no tabular evidence rows. CSV export is unavailable. Review the raw response and retrieval errors, or save JSON for diagnosis."
            )
        st.download_button(
            "Save full Toolbox evidence JSON",
            json.dumps(records, indent=2, ensure_ascii=False),
            "toolbox_evidence.json",
            "application/json",
            key="tb_json",
        )
        with st.expander("Raw Toolbox responses and references"):
            st.json(records)
        if st.button("Clear saved Toolbox evidence", key="tb_clear_records"):
            S.pop("tb_records", None)
            st.rerun()
