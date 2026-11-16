# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Versioned suspect-list retrieval and explicit access modes for MS resources."""

import hashlib
import os
import re
from datetime import datetime, timezone
from urllib.parse import quote

import pandas as pd
from jilfema import online, security

RESOURCES = [
    (
        "NORMAN SusDat",
        "Suspect structures",
        "Versioned download + offline import",
        "https://www.norman-network.com/nds/susdat/",
        "Names, formulas, identifiers, CAS and contributor lists. Predicted RTI/PNEC are metadata, not measured RT or EC50.",
    ),
    (
        "NORMAN Suspect List Exchange",
        "Suspect structures / transformation products",
        "Download / import",
        "https://www.norman-network.com/nds/SLE/",
        "Select an individual contributor list, including environmental contaminants and transformation products; retain its DOI/version.",
    ),
    (
        "NORMAN-SLE Zenodo collection",
        "Versioned source data",
        "Versioned download / import",
        "https://zenodo.org/communities/norman-sle",
        "Persistent list records and versions. Lists can overlap; contributor membership is not independent confirmation.",
    ),
    (
        "MassBank Europe / NORMAN contributors",
        "Experimental reference spectra",
        "Existing online formula/mass/fragment lookup + library import",
        "https://massbank.eu/",
        "Record-specific polarity, precursor/adduct, collision energy, instrument and licence matter. NORMAN membership is not itself a spectral match.",
    ),
    (
        "MoNA / MassBank North America",
        "Reference spectra",
        "Website + MSP import",
        "https://mona.fiehnlab.ucdavis.edu/downloads",
        "Import compatible MSP exports; check collection licences and instrument/polarity context.",
    ),
    (
        "GNPS / GNPS2",
        "Reference spectra / molecular networks",
        "Existing library download + website search",
        "https://external.gnps2.org/gnpslibrary",
        "Experimental and third-party collections vary; molecular-network neighbors alone do not establish identity.",
    ),
    (
        "mzCloud",
        "Reference spectra / fragmentation trees",
        "Website / licensed integration",
        "https://www.mzcloud.org/",
        "Online search is available from the provider. No unauthenticated JILFEMA API or unrestricted bulk export is assumed.",
    ),
    (
        "mzVault",
        "Local reference-library software",
        "Licensed export / external tool",
        "https://www.thermofisher.com/us/en/home/industrial/mass-spectrometry/liquid-chromatography-mass-spectrometry-lc-ms/lc-ms-software/mass-spectral-libraries.html",
        "Use a permitted MSP/MGF export if available. Proprietary mzVault databases are not opened directly.",
    ),
    (
        "MS-DIAL / RIKEN public MSP libraries",
        "Reference spectra",
        "Download + MSP import",
        "https://systemsomicslab.github.io/compms/msdial/main.html",
        "Select LC-MS/MS or GC-EI library as appropriate. Some collections are predicted; preserve that distinction.",
    ),
    (
        "HMDB",
        "Metabolite structures / spectra",
        "Website / compatible export import",
        "https://hmdb.ca/",
        "Useful for endogenous metabolites. Native HMDB XML is not parsed by the MSP/MGF importer; use a compatible permitted export.",
    ),
    (
        "LIPID MAPS",
        "Lipid structures / reference resources",
        "Website / compound-list import",
        "https://www.lipidmaps.org/",
        "Lipid resources may include simulated spectra; exact class/species identification needs appropriate evidence.",
    ),
    (
        "MassIVE",
        "Public raw-MS datasets",
        "Website / download",
        "https://massive.ucsd.edu/",
        "Raw study data are not an authenticated reference library; use the appropriate raw-data reader after download.",
    ),
    (
        "MetaboLights",
        "Public metabolomics studies",
        "Website / download",
        "https://www.ebi.ac.uk/metabolights/",
        "Study metadata and raw files; reference spectra and annotations vary by study.",
    ),
    (
        "PubChemLite for Exposomics",
        "Candidate structures",
        "Existing compound-list import",
        "https://zenodo.org/records/13589676/latest",
        "Candidate structures and literature counts, not proof of identity.",
    ),
    (
        "EPA CompTox / MS-ready lists",
        "Candidate structures",
        "Existing key-based search / list import",
        "https://comptox.epa.gov/dashboard/chemical-lists",
        "Retain DTXSID/MS-ready form and source list; mass/formula matches remain candidates.",
    ),
    (
        "NIST MS/MS",
        "Reference spectra",
        "Licensed MSP export import",
        "https://chemdata.nist.gov/",
        "Your licence must permit export/use; no redistribution or unauthorised web API is provided.",
    ),
    (
        "SIRIUS / CSI:FingerID / CANOPUS",
        "Formula / structure / class tools",
        "External tool / referenced results",
        "https://bio.informatik.uni-jena.de/software/sirius/",
        "External prediction/annotation tools have their own access and licence conditions; not executed by this directory.",
    ),
    (
        "MetFrag",
        "In-silico candidate ranking",
        "External tool / referenced results",
        "https://msbi.ipb-halle.de/MetFrag/",
        "Predicted fragmentation/ranking supports candidate review, not reference-standard confirmation.",
    ),
]

RESOURCES += [
    (
        "MassBank Japan / MSSJ",
        "Reference spectra",
        "Website / compatible record import",
        "https://www.massbank.jp/",
        "Japanese MassBank reference records; use the existing MassBank text/MSP importer for permitted exports.",
    ),
    (
        "ReSpect / RIKEN phytochemical spectra",
        "Reference spectra",
        "Compatible MSP export via MoNA / website",
        "https://mona.fiehnlab.ucdavis.edu/downloads",
        "Select the ReSpect collection; plant-metabolite spectra are not a universal environmental-contaminant library.",
    ),
    (
        "RIKEN public research datasets",
        "Study/raw data resources",
        "Website / download",
        "https://data.riken.jp/en/database/",
        "Use study-specific metadata and compatible files. Raw study features are not automatically confirmed reference spectra.",
    ),
]


def directory():
    return pd.DataFrame(
        RESOURCES, columns=["Resource", "Data type", "Access in JILFEMA", "URL", "Interpretation / limits"]
    )


def norman_release(record_id="15741861"):
    """Read Zenodo metadata; follow only an explicit same-service latest-record API link."""
    if not re.fullmatch(r"\d{1,12}", str(record_id)):
        raise ValueError("Enter the numerical Zenodo record ID from the NORMAN S0 SusDat release.")
    data = online.fetch("https://zenodo.org/api/records/" + str(record_id), cache_days=0)
    latest = (data.get("links") or {}).get("latest")
    if (
        latest
        and re.fullmatch(r"https://zenodo.org/api/records/\d{1,12}", latest)
        and latest.rsplit("/", 1)[-1] != str(data.get("id"))
    ):
        data = online.fetch(latest, cache_days=0)
    meta = data.get("metadata") or {}
    title = str(meta.get("title") or "")
    if "susdat" not in title.casefold() or not re.fullmatch(r"\d+", str(data.get("id", ""))):
        raise ValueError(
            "This Zenodo record is not identified as a SusDat release; use the NORMAN S0 source record."
        )
    files = []
    for f in data.get("files") or []:
        name = str(f.get("key") or "")
        if (
            not name
            or "/" in name
            or "\\" in name
            or not name.lower().endswith((".csv", ".csv.gz", ".tsv", ".tsv.gz", ".xlsx"))
            or "metadata" in name.lower()
        ):
            continue
        if "susdat" not in name.lower():
            continue
        files.append(
            {
                "Name": name,
                "Bytes": int(f.get("size") or 0),
                "Provider checksum": str(f.get("checksum") or ""),
                "URL": "https://zenodo.org/records/"
                + str(data["id"])
                + "/files/"
                + quote(name, safe="")
                + "?download=1",
            }
        )
    files.sort(key=lambda f: (not f["Name"].lower().endswith((".csv", ".csv.gz")), f["Name"]))
    if not files:
        raise ValueError(
            "No supported SusDat data table advertised in this release. Download the appropriate table in your browser."
        )
    license_value = meta.get("license") or {}
    return {
        "Record ID": str(data["id"]),
        "Title": title,
        "DOI": str(data.get("doi") or meta.get("doi") or ""),
        "Version": str(meta.get("version") or ""),
        "Publication date": str(meta.get("publication_date") or ""),
        "Licence": str(license_value.get("id") or "")
        if isinstance(license_value, dict)
        else str(license_value),
        "Source URL": "https://zenodo.org/records/" + str(data["id"]),
        "Files": files,
    }


def install_norman(release, file, list_name="NORMAN SusDat", progress=None):
    from jilfema.ms import compounds

    if not online.enabled():
        raise online.OnlineOff("Enable Online look-ups before downloading a source list.")
    if file not in release.get("Files", []):
        raise ValueError("Select a file from the reviewed release metadata.")
    if (
        not list_name.strip()
        or os.path.basename(list_name) != list_name
        or any(v in list_name for v in ("/", "\\"))
    ):
        raise ValueError("Use a database name without file-path separators.")
    # The URL remains a permitted HTTPS Zenodo file; no metadata-provided arbitrary host is followed.
    expected = "https://zenodo.org/records/" + str(release["Record ID"]) + "/files/"
    if not file["URL"].startswith(expected):
        raise ValueError("The download URL does not belong to this release.")
    folder = os.path.join(security.HOME, "cache", "susdat")
    path, digest = security.download(file["URL"], folder, progress=progress)
    checksum = file.get("Provider checksum", "")
    if checksum:
        algorithm, separator, expected_digest = checksum.partition(":")
        if not separator or algorithm not in ("md5", "sha256"):
            raise ValueError("Unsupported provider checksum; verify the source download manually.")
        actual = hashlib.new(algorithm)
        with open(path, "rb") as stream:
            for chunk in iter(lambda: stream.read(1 << 20), b""):
                actual.update(chunk)
        if actual.hexdigest().lower() != expected_digest.lower():
            raise ValueError(
                "SusDat download checksum does not match the provider record; no database imported."
            )
    provenance = {
        "Source": "NORMAN SusDat",
        "Source URL": release["Source URL"],
        "Reference": release["Title"] + "; DOI: " + release["DOI"] + "; version: " + release["Version"],
        "Accessed (UTC)": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "Source version": release["Version"] or release["Record ID"],
        "Source licence": release["Licence"],
        "Source file URL": file["URL"],
        "Source checksum (SHA-256)": digest,
    }
    return compounds.import_db(path, list_name.strip(), provenance=provenance)
