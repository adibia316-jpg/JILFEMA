# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Reproducible, per-scan spectral candidate searches with explicit unmatched scans."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from jilfema.ms import library


def scans(run, function=None):
    return [
        (i, s)
        for i, s in enumerate(run.spectra)
        if s.ms_level >= 2
        and np.isfinite(s.precursor_mz)
        and s.precursor_mz > 0
        and (function is None or s.function == function)
    ]


def polarity_code(choice, spectrum):
    return {"positive": 1, "negative": -1}.get(
        spectrum.polarity if choice == "from the spectrum" else choice, 0
    )


def signature(name, spectra, libraries, settings, polarity, top):
    """Detect query, control and library file replacements before displaying a stored result."""
    digest = hashlib.sha256(json.dumps([name, settings, polarity, top], sort_keys=True).encode())
    for number, spectrum in spectra:
        digest.update(
            repr(
                (
                    number,
                    spectrum.precursor_mz,
                    spectrum.rt,
                    spectrum.scan_id,
                    spectrum.function,
                    spectrum.polarity, spectrum.ms_level,
                )
            ).encode()
        )
        for array in (spectrum.mz, spectrum.intensity):
            digest.update(np.asarray(array, dtype=np.float64).tobytes())
    for label in libraries:
        for extension in (".npz", ".json"):
            path = Path(library.LIB_DIR) / (label + extension)
            status = path.stat()
            digest.update(
                repr((label, extension, status.st_size, status.st_mtime_ns, status.st_ctime_ns)).encode()
            )
    return digest.hexdigest()


def batch(libraries, spectra, settings, polarity="from the spectrum", top=3, progress=None):
    """Return every scan outcome and up to top candidate spectra for each searched scan."""
    summary, candidates = [], []
    for k, (number, spectrum) in enumerate(spectra):
        identity = {
            "Spectrum index": number,
            "Scan": spectrum.scan_id,
            "RT (min)": spectrum.rt,
            "MS level": spectrum.ms_level, "Function": spectrum.function,
            "Polarity": spectrum.polarity,
            "Precursor m/z": spectrum.precursor_mz,
        }
        try:
            cleaned = library.prepared(
                spectrum.mz,
                spectrum.intensity,
                spectrum.precursor_mz,
                settings.get("tol", 0.02),
                settings.get("unit", "Da"),
                settings.get("noise", 0.01),
                settings.get("precursor_exclusion", 1.6),
            )
            if not len(cleaned[0]):
                raise ValueError("No usable fragments after spectrum preparation.")
            hits = library.search(
                libraries,
                spectrum.mz,
                spectrum.intensity,
                spectrum.precursor_mz,
                polarity=polarity_code(polarity, spectrum),
                top=top,
                **settings,
            )
            if hits.empty:
                outcome = {
                    "Search outcome": "No match above thresholds",
                    "Top candidate": "",
                    "Score": np.nan,
                }
            else:
                outcome = {
                    "Search outcome": "Candidate match",
                    "Top candidate": hits.iloc[0]["Name"],
                    "Score": hits.iloc[0]["Score"],
                }
                for rank, hit in hits.iterrows():
                    candidates.append({**identity, "Rank": int(rank) + 1, **hit.drop("_index").to_dict()})
        except ValueError as exc:
            outcome = {
                "Search outcome": "Invalid spectrum",
                "Top candidate": "",
                "Score": np.nan,
                "Issue": str(exc),
            }
        summary.append({**identity, **outcome})
        if progress:
            progress((k + 1) / len(spectra))
    return pd.DataFrame(summary), pd.DataFrame(candidates)
