# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Ecotoxicity source access, staged observations and literature metadata.

Retrieval never assigns an aquatic organism or receptor target from assay text.
A paper hit, regulatory threshold, read-across result and EC50 are distinct evidence.
"""

import hashlib
import json
import re
from datetime import datetime, timezone
from urllib.parse import urlencode, quote

import pandas as pd
from jilfema import online

# Access describes the implemented workflow, not a promise that every service is public/keyless.
SOURCES = [
    (
        "EPA ECOTOX",
        "https://www.epa.gov/comptox-tools/ecotoxicology-ecotox-knowledgebase-resource-hub",
        "Import / website",
        "Experimental aquatic and terrestrial studies; export selected results and map columns. No public search API assumed.",
    ),
    (
        "ECHA CHEM",
        "https://chem.echa.europa.eu/",
        "Import / website",
        "Regulatory study summaries. Retain original study reliability, method, qualifier and citation; coverage/access vary.",
    ),
    (
        "IUCLID",
        "https://iuclid6.echa.europa.eu/public-api",
        "Import / external installation",
        "Map tabular exports. Native .i6z archives and installation-specific REST authentication are not automatically parsed or connected.",
    ),
    (
        "OECD eChemPortal",
        "https://www.oecd.org/en/data/tools/echemportal-global-portal-to-information-on-chemical-substances.html",
        "Website / discovery",
        "Cross-database discovery; cite the underlying study/database, not the portal as an independent replicate.",
    ),
    (
        "ChEMBL",
        "https://www.ebi.ac.uk/chembl/",
        "Direct API",
        "Search identity, retrieve reported effect concentrations, then explicitly confirm assay target and conditions.",
    ),
    (
        "PubChem BioAssay",
        "https://pubchem.ncbi.nlm.nih.gov/",
        "Existing connector",
        "Use BioAssay/phenotype CID/AID/SID retrieval; confirm readout, units and target before transferring endpoints.",
    ),
    (
        "Europe PMC",
        "https://europepmc.org/",
        "Direct literature API",
        "Search papers and retain bibliographic metadata. No EC50 is inferred from a title or abstract.",
    ),
    (
        "PubMed",
        "https://pubmed.ncbi.nlm.nih.gov/",
        "Direct literature API",
        "Search original studies; numerical endpoints require review of the paper.",
    ),
    (
        "NORMAN Ecotoxicology",
        "https://www.norman-network.com/nds/ecotox/",
        "Direct PNEC API / website",
        "NSID lookup returns reference thresholds. PNECs are never relabelled as measured EC50 values; study access may require membership.",
    ),
    (
        "EnviroTox",
        "https://envirotoxdatabase.org/",
        "Import / website",
        "Curated aquatic studies; availability and export permissions depend on the provider.",
    ),
    (
        "UBA ETOX",
        "https://recherche.chemikalieninfo.de/etox",
        "Import / website",
        "Aquatic/terrestrial test information and environmental quality criteria; keep criteria separate from effect concentrations.",
    ),
    (
        "EFSA OpenFoodTox",
        "https://www.efsa.europa.eu/en/data-report/chemical-hazards-database-openfoodtox",
        "Import / website",
        "EFSA hazard summaries and related opinions; identify the original ecotoxicological endpoint and study.",
    ),
    (
        "CompTox / ToxCast / Tox21",
        "https://comptox.epa.gov/dashboard/",
        "Existing property connector / endpoint import",
        "Property connector uses your EPA key; bioactivity tables can be mapped from exports. AC50 is not automatically aquatic EC50.",
    ),
    (
        "EPA ToxValDB",
        "https://www.epa.gov/comptox-tools/downloadable-computational-toxicology-data",
        "Import / download",
        "Toxicity values and assessment quantities; import only explicitly identified effect endpoints, not NOAEL/PNEC as EC50.",
    ),
    (
        "BindingDB",
        "https://www.bindingdb.org/",
        "Import / website",
        "Binding/bioactivity records; Ki and Kd remain binding evidence and cannot populate EC50 plots.",
    ),
    (
        "NITE CHRIP",
        "https://www.chem-info.nite.go.jp/en/chem/chrip/chrip_search/srhInput",
        "Website / discovery",
        "Japanese chemical/regulatory information; follow and cite the original endpoint source.",
    ),
    (
        "J-CHECK",
        "https://www.nite.go.jp/chem/jcheck/top.action?request_locale=en",
        "Import / website",
        "Japanese safety-testing information; review species, conditions, reliability and source documents.",
    ),
    (
        "OECD QSAR Toolbox",
        "https://www.oecd.org/en/data/tools/oecd-qsar-toolbox.html",
        "Existing local connector",
        "Existing local WebAPI workflow: database observations, QSAR and read-across remain distinguishable.",
    ),
    (
        "EPA EPI Suite / ECOSAR",
        "https://www.epa.gov/tsca-screening-tools/ecological-structure-activity-relationships-ecosar-predictive-model",
        "Existing prediction connector / import",
        "Existing EPI/ECOSAR workflow. Predictions retain model/class and applicability; not experimental literature data.",
    ),
    (
        "EPA T.E.S.T.",
        "https://www.epa.gov/chemical-research/toxicity-estimation-software-tool-test",
        "Prediction import / external tool",
        "Import explicit model outputs and version/applicability; models are not executed through a fabricated online API.",
    ),
    (
        "VEGA HUB",
        "https://www.vegahub.eu/",
        "Prediction import / external tool",
        "Import supported endpoints with model/version and applicability; distinguish predictions from measurements.",
    ),
    (
        "OCHEM",
        "https://ochem.eu/",
        "Prediction import / website",
        "Model-specific permissions and endpoints apply. Review model applicability and retain its reference.",
    ),
    (
        "QsarDB",
        "https://qsardb.org/",
        "Model discovery / prediction import",
        "Model repository; availability of an executable model depends on the record. No universal prediction API assumed.",
    ),
]

SOURCES += [
    (
        "Swiss Ecotox Centre dossiers",
        "https://www.ecotoxcentre.ch/expert-service/quality-criteria/quality-criteria-for-surface-waters",
        "Dossier / tabular import",
        "Swiss quality criteria and derivation dossiers. EQS/PNEC are thresholds, not EC50; extract underlying study endpoints with their original citations.",
    ),
    (
        "Swiss FOEN chemicals",
        "https://www.bafu.admin.ch/bafu/en/home/topics/chemicals.html",
        "Dossier / website",
        "Swiss chemical assessments and linked regulatory information; identify the underlying study and endpoint before import.",
    ),
    (
        "Danish EPA chemical assessments",
        "https://eng.mst.dk/chemicals/chemicals-in-products/consumer-and-consumer-products/chemicals-in-consumer-products-database",
        "Dossier / website",
        "National chemical assessments and source documents; retain study context, reliability and original citation.",
    ),
    (
        "Danish (Q)SAR Database (DTU)",
        "https://qsardb.food.dtu.dk/database/index.html",
        "Prediction export / website",
        "Precalculated QSAR outputs and model documentation; predicted values must remain labelled Predicted, with model/version and applicability.",
    ),
    (
        "Danish (Q)SAR Models (DTU)",
        "https://qsarmodels.food.dtu.dk/",
        "External prediction tool / import",
        "Provider-generated model reports; no universal unauthenticated API assumed. Retain model and prediction applicability.",
    ),
    (
        "EU Water Framework Directive / EQS",
        "https://environment.ec.europa.eu/topics/water/surface-water_en",
        "Dossier / website",
        "EU priority-substance and quality-standard context. A regulatory limit cannot be relabelled as an experimental EC50.",
    ),
    (
        "EU Pesticides Database",
        "https://ec.europa.eu/food/plant/pesticides/eu-pesticides-database/start/screen/active-substances",
        "Dossier / website",
        "Active-substance approvals and assessment resources; use ecotoxicological study endpoints from referenced dossiers, not approval limits.",
    ),
]


def directory():
    return pd.DataFrame(SOURCES, columns=["Source", "URL", "Access in JILFEMA", "Scope / limitations"])


def _limit(limit):
    if isinstance(limit, bool) or int(limit) != limit or not 1 <= int(limit) <= 100:
        raise ValueError("Request 1–100 records per source.")
    return int(limit)


def _stamp(source, record_id, url):
    now = datetime.now(timezone.utc).isoformat(timespec="seconds")
    return {"Source": source, "Source record ID": str(record_id), "Source URL": url, "Accessed (UTC)": now}


def _identity(compound):
    return {"Compound": str(compound["Compound"]), "SMILES": str(compound["SMILES"])}


def chembl_molecules(query, limit=20):
    if not str(query).strip():
        raise ValueError("Enter a chemical name or a ChEMBL identifier.")
    params = {"q": str(query).strip(), "limit": _limit(limit), "offset": 0}
    data = online.fetch("https://www.ebi.ac.uk/chembl/api/data/molecule/search.json?" + urlencode(params))
    if not isinstance(data.get("molecules"), list):
        raise ValueError("ChEMBL returned an incomplete molecule response; retry later.")
    return [
        {
            "ChEMBL ID": r["molecule_chembl_id"],
            "Preferred name": r.get("pref_name") or "",
            "SMILES": (r.get("molecule_structures") or {}).get("canonical_smiles") or "",
            "InChIKey": (r.get("molecule_structures") or {}).get("standard_inchi_key") or "",
            "Source URL": "https://www.ebi.ac.uk/chembl/explore/compound/" + r["molecule_chembl_id"],
        }
        for r in data["molecules"]
        if re.fullmatch(r"CHEMBL\d+", str(r.get("molecule_chembl_id", "")))
    ]


def chembl_activities(compound, identifier, limit=50):
    if not re.fullmatch(r"CHEMBL\d+", str(identifier)):
        raise ValueError("Select a valid CHEMBL identifier after reviewing identity.")
    params = {
        "molecule_chembl_id": identifier,
        "standard_type__in": "EC10,EC50,LC10,LC50,IC10,IC50,AC10,AC50,ErC10,ErC50,EyC10,EyC50",
        "limit": _limit(limit),
        "offset": 0,
    }
    data = online.fetch("https://www.ebi.ac.uk/chembl/api/data/activity.json?" + urlencode(params))
    if not isinstance(data.get("activities"), list):
        raise ValueError("ChEMBL returned an incomplete activity response; retry later.")
    records = []
    for a in data["activities"]:
        aid = a.get("activity_id")
        if aid is None:
            continue
        assay = str(a.get("assay_chembl_id") or "")
        url = (
            "https://www.ebi.ac.uk/chembl/explore/assay/" + quote(assay, safe="")
            if assay
            else "https://www.ebi.ac.uk/chembl/explore/compound/" + identifier
        )
        doc = a.get("document_chembl_id") or ""
        records.append(
            {
                **_identity(compound),
                **_stamp("ChEMBL", aid, url),
                "Endpoint": a.get("standard_type") or "",
                "Value": a.get("standard_value"),
                "Units": a.get("standard_units") or "",
                "Qualifier": a.get("standard_relation") or "",
                "Species / strain": a.get("assay_organism") or "",
                "Duration (h)": None,
                "Assay description": a.get("assay_description") or "",
                "Target ID": a.get("target_chembl_id") or "",
                "Molecule ID": identifier,
                "Document ID": doc,
                "Evidence type": "Unspecified",
                "Reference": f"ChEMBL activity {aid}; assay {assay}; document {doc}. {url}",
                "Applicability / warnings": "; ".join(
                    str(a[k])
                    for k in ("data_validity_comment", "activity_comment", "potential_duplicate")
                    if a.get(k)
                ),
                "Notes": "Reported bioactivity: verify experimental design, target, evidence type and exposure before use.",
                "Original record": json.dumps(a, ensure_ascii=False, sort_keys=True),
            }
        )
    total = int((data.get("page_meta") or {}).get("total_count", len(records)))
    return records, total


def literature(compound, query, source="Europe PMC", limit=20):
    if not str(query).strip():
        raise ValueError("Enter a literature query.")
    limit = _limit(limit)
    if source == "PubMed":
        from jilfema import bio_online

        records, total = bio_online.search_literature(query, min(limit, 50))
        rows = [{**r, **_identity(compound), "Source record ID": r["PMID"]} for r in records]
        try:
            abstracts = pubmed_abstracts([r["PMID"] for r in rows])
            rows = [
                {
                    **r,
                    **abstracts.get(r["PMID"], {"Abstract": "", "Abstract status": "Not supplied by source"}),
                }
                for r in rows
            ]
        except Exception as exc:
            rows = [
                {**r, "Abstract": "", "Abstract status": "Abstract retrieval failed: " + str(exc)}
                for r in rows
            ]
        return rows, total
    if source != "Europe PMC":
        raise ValueError("Choose Europe PMC or PubMed.")
    params = {"query": query, "format": "json", "pageSize": limit, "resultType": "core"}
    data = online.fetch("https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urlencode(params))
    if "hitCount" not in data or not isinstance(data.get("resultList", {}).get("result"), list):
        raise ValueError(
            "Europe PMC returned an incomplete response; retry later. No absence of evidence inferred."
        )
    records = []
    for r in data["resultList"]["result"]:
        identifier, collection = str(r.get("id") or ""), str(r.get("source") or "")
        if not identifier or not collection:
            continue
        url = "https://europepmc.org/article/" + quote(collection, safe="") + "/" + quote(identifier, safe="")
        authors = r.get("authorString") or ""
        records.append(
            {
                **_identity(compound),
                **_stamp("Europe PMC", collection + ":" + identifier, url),
                "Title": r.get("title") or "",
                "Authors": authors,
                "Year": r.get("pubYear") or "",
                "DOI": r.get("doi") or "",
                "PMID": r.get("pmid") or "",
                "Journal": (r.get("journalInfo") or {}).get("journal", {}).get("title") or "",
                "Abstract": r.get("abstractText") or "",
                "Publication types": "; ".join((r.get("pubTypeList") or {}).get("pubType") or []),
                "Abstract status": "Available" if r.get("abstractText") else "Not supplied by source",
                "Evidence type": "Literature record; endpoints not extracted",
                "Reference": f"{authors} ({r.get('pubYear') or 'n.d.'}). {r.get('title') or ''}. DOI: {r.get('doi') or 'not supplied'}. {url}",
            }
        )
    return records, int(data["hitCount"])


def norman_thresholds(compound, nsid):
    nsid = str(nsid).strip().upper()
    if not re.fullmatch(r"NS\d{8}", nsid):
        raise ValueError("Use a NORMAN SusDat identifier such as NS00010282.")
    url = "https://www.norman-network.com/nds/api/ecotox/nsid/" + nsid + "/JSON"
    data = online.fetch(url)
    if not isinstance(data, dict) or data.get("NORMAN SusDat ID") != nsid:
        raise ValueError("NORMAN returned an unexpected substance record.")
    cas_value = compound.get("CAS No")
    known = "" if cas_value is None or pd.isna(cas_value) else str(cas_value).strip()
    if known and str(data.get("CAS RN") or "").strip() != known:
        raise ValueError("NORMAN CAS does not match the selected compound; review chemical identity.")
    return [
        {
            **_identity(compound),
            **_stamp("NORMAN Ecotoxicology", nsid, url),
            "Parameter": k,
            "Reported value": v,
            "Reported compound": data.get("Compound name", ""),
            "CAS": data.get("CAS RN", ""),
            "Evidence type": "Reference threshold; not EC50",
            "Reference": f"NORMAN Ecotoxicology, {nsid}; {k}. {url}",
            "Original record": json.dumps(data, ensure_ascii=False, sort_keys=True),
        }
        for k, v in data.items()
        if "PNEC" in k and v not in (None, "")
    ]


def merge(existing, new):
    """Deduplicate repeated provider records per structure, preserving alternatives across sources."""

    def key(r):
        # A NORMAN record contains several parameters, not several EC50 studies.
        return tuple(
            str(r.get(k, ""))
            for k in (
                "Compound",
                "SMILES",
                "Source",
                "Source record ID",
                "Source observation ID",
                "Parameter",
            )
        )

    out = {key(r): r for r in existing}
    for r in new:
        out[key(r)] = dict(r)
    return list(out.values())


def current(records, base):
    names = {(str(r.Compound), str(r.SMILES)) for _, r in base.iterrows()}
    return [r for r in records if (r.get("Compound"), r.get("SMILES")) in names]


def import_staged(frame, base, provider, filename="", defaults=None):
    """Stage mapped observations without guessing biological targets or converting units."""
    if not {"Compound", "Endpoint", "Value", "Units"} <= set(frame):
        raise ValueError("Map Compound, Endpoint, Value and Units before staging.")
    by_name = {str(r.Compound).strip().casefold(): r for _, r in base.iterrows()}
    if len(by_name) != len(base):
        raise ValueError("Use unique compound names.")
    rows = []
    for _, raw in frame.dropna(subset=["Compound", "Endpoint", "Value"]).iterrows():
        row = {k: ("" if pd.isna(v) else v) for k, v in raw.items()}
        name = str(row["Compound"]).strip().casefold()
        if name not in by_name:
            raise ValueError(f"{row['Compound']}: compound is absent from the current list.")
        record = {**(defaults or {}), **{k: v for k, v in row.items() if v != ""}, **_identity(by_name[name])}
        prediction_sources = {
            "Danish (Q)SAR Database (DTU)",
            "Danish (Q)SAR Models (DTU)",
            "EPA EPI Suite / ECOSAR",
            "EPA T.E.S.T.",
            "VEGA HUB",
            "OCHEM",
            "QsarDB",
        }
        if provider in prediction_sources:
            if record.get("Evidence type") not in (None, "", "Unspecified", "Predicted"):
                raise ValueError(
                    "This provider workflow supplies predictions; do not label its output Measured."
                )
            record["Evidence type"] = "Predicted"
        record["Source"] = str(provider)
        record.setdefault("Original record", json.dumps(row, ensure_ascii=False, sort_keys=True, default=str))
        record["Notes"] = (
            str(record.get("Notes") or "")
            + f"\nImported from {filename}; biological context requires review."
        ).strip()
        record.setdefault(
            "Source record ID",
            hashlib.sha256(json.dumps(record, sort_keys=True, default=str).encode()).hexdigest()[:20],
        )
        record["Source observation ID"] = hashlib.sha256(str(record["Original record"]).encode()).hexdigest()[
            :20
        ]
        record.setdefault("Accessed (UTC)", datetime.now(timezone.utc).isoformat(timespec="seconds"))
        rows.append(record)
    if not rows:
        raise ValueError("No populated observation rows found.")
    return rows


def confirmed(record, base, context):
    """Explicitly reviewed numeric endpoints enter the existing endpoint table."""
    from jilfema import ecotox_endpoints as E

    if (
        record.get("Source") in ("Europe PMC", "PubMed")
        or "threshold" in str(record.get("Evidence type", "")).lower()
    ):
        raise ValueError(
            "Literature hits and reference thresholds are not numeric effect observations. Enter a referenced study endpoint instead."
        )
    if not current([record], base):
        raise ValueError("This evidence belongs to a different compound or structure.")
    quantity = str(record.get("Endpoint") or "").strip().upper()
    if quantity in (
        "PNEC",
        "EQS",
        "AA-EQS",
        "MAC-EQS",
        "NOEC",
        "NOAEC",
        "NOEL",
        "LOEC",
        "LOAEL",
        "KI",
        "KD",
        "CHV",
        "MATC",
    ):
        raise ValueError(
            "This source quantity is not an effect concentration at 10% or 50%; it cannot be relabelled as EC50."
        )
    try:
        reported_endpoint = E.parsed_endpoint(record.get("Endpoint"))[0]
    except ValueError:
        reported_endpoint = None
    if reported_endpoint and context.get("Endpoint", reported_endpoint) != reported_endpoint:
        raise ValueError(
            "Retain the reported endpoint: LC50, EC50 and IC50 cannot be relabelled as each other."
        )
    reported_relation = record.get("Qualifier")
    if (
        reported_relation in ("=", "<", ">", "<=", ">=")
        and context.get("Qualifier", reported_relation) != reported_relation
    ):
        raise ValueError("Retain the reported qualifier; a bound cannot be converted to an exact point.")
    source_type = str(record.get("Evidence type") or "")
    if (
        source_type in ("Predicted", "Read-across")
        and context.get("Evidence type", source_type) != source_type
    ):
        raise ValueError("Predicted/read-across source evidence cannot be relabelled as measured.")
    raw = record.get("Original record") or "{}"
    try:
        original = json.loads(raw)
    except (ValueError, TypeError):
        original = {}
    if any(original.get(k) not in (None, "") for k in ("MinValue", "MaxValue", "Lower value", "Upper value")):
        raise ValueError(
            "The original record contains a range; retain it as source evidence rather than a single EC50."
        )
    protected = {k: record.get(k, "") for k in ("Compound", "SMILES", "Source", "Accessed (UTC)")}
    row = {**record, **context, **protected}
    old_ref, new_ref = str(record.get("Reference") or "").strip(), str(context.get("Reference") or "").strip()
    row["Reference"] = "\n".join(dict.fromkeys(v for v in (old_ref, new_ref) if v))
    row["Source URL"] = record.get("Source URL") or context.get("Source URL") or ""
    row["Notes"] = (
        str(row.get("Notes") or "")
        + "\nOriginal source record: "
        + str(record.get("Source record ID", ""))
        + "\n"
        + str(record.get("Original record") or "")
    )
    if not row.get("Qualifier"):
        raise ValueError("Confirm a qualifier; an absent source relation is not assumed to be exact.")
    return E.import_rows(pd.DataFrame([row]), base)


def pubmed_abstracts(pmids):
    from jilfema import bio_online
    import xml.etree.ElementTree as ET

    if not pmids:
        return {}
    if len(pmids) > 50 or any(not re.fullmatch(r"\d+", str(v)) for v in pmids):
        raise ValueError("Use 1–50 numerical PubMed IDs.")
    text = bio_online._get(
        "efetch.fcgi", response_format="text", db="pubmed", id=",".join(pmids), retmode="xml"
    )
    root = ET.fromstring(text)
    results = {}
    for article in root.findall(".//PubmedArticle"):
        pmid = article.findtext("./MedlineCitation/PMID")
        if not pmid:
            continue
        parts = []
        for item in article.findall(".//Abstract/AbstractText"):
            content = "".join(item.itertext()).strip()
            if content:
                parts.append(
                    (item.attrib.get("Label", "") + ": " if item.attrib.get("Label") else "") + content
                )
        results[pmid] = {
            "Abstract": "\n".join(parts),
            "Abstract status": "Available" if parts else "Not supplied by source",
            "Abstract copyright": article.findtext(".//Abstract/CopyrightInformation") or "",
            "Publication types": "; ".join(
                "".join(v.itertext()) for v in article.findall(".//PublicationTypeList/PublicationType")
            ),
        }
    return results


def chembl_study(record):
    identifier = str(record.get("Document ID") or "")
    if record.get("Source") != "ChEMBL" or not re.fullmatch(r"CHEMBL\d+", identifier):
        raise ValueError("This record has no valid ChEMBL study identifier.")
    data = online.fetch("https://www.ebi.ac.uk/chembl/api/data/document/" + identifier + ".json")
    if data.get("document_chembl_id") != identifier:
        raise ValueError("Unexpected ChEMBL document response.")
    doi = str(data.get("doi") or "")
    citation = f"{data.get('authors') or 'Author not supplied'} ({data.get('year') or 'n.d.'}). {data.get('title') or ''}. {data.get('journal') or ''}. DOI: {doi or 'not supplied'}."
    return {
        **record,
        "Title": data.get("title") or "",
        "Authors": data.get("authors") or "",
        "Year": data.get("year") or "",
        "DOI": doi,
        "PMID": str(data.get("pubmed_id") or ""),
        "Reference": str(record.get("Reference") or "") + "\n" + citation,
    }
