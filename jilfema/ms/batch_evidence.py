# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""Decisions about a particular extraction and the evidence exported with it."""

import json

import numpy as np
import pandas as pd

from jilfema import __version__, review
from jilfema.ms.diagnostics import clean


def rt_candidates(peaks, samples, method, revision):
    """Key each exception to its target, source revision, boundaries and evidence."""
    if "RT outside expected" not in peaks:
        return {}
    files = samples.loc[samples["Type"] == "Standard"].set_index("File")
    outside = peaks["RT outside expected"].fillna(False).astype(bool)
    candidates = peaks[outside & peaks["Found"] & peaks["File"].isin(files.index)]
    result = {}
    if candidates.empty:
        return result
    context = review.snapshot(revision, method)
    for row in candidates.to_dict("records"):
        file = row["File"]
        key = review.snapshot(context, clean(files.loc[file].to_dict()), clean(row))
        result[key] = row
    return result


def accepted_keys(candidates, decisions):
    return {
        (r["File"], r["Compound"])
        for key, r in candidates.items()
        if key in decisions
        and decisions[key].get("accepted")
        and str(decisions[key].get("reason") or "").strip()
    }


def result_revision(state, method, planned, results, rules, setting_keys=()):
    controls = (
        *setting_keys,
        "qb_blank_on",
        "qb_blank_qc",
        "qb_blank_cmps",
        "qb_percmp",
        "qb_content_check",
        "qb_content_check_time",
    )
    return review.snapshot(
        state.get("qb_revision"),
        method,
        planned,
        results,
        rules,
        state.get("qb_errors"),
        sorted(state.get("qb_excl", ())),
        state.get("qb_rt_reviews", {}),
        state.get("qb_int_audit", []),
        {k: state.get(k) for k in controls},
        state.get("qb_levels"),
        state.get("qb_is_ov"),
        sorted(state.get("qb_override", {}).items()),
        state.get("batch_review_records", []),
    )


def processing_record(state, method, planned, calibration, results, checks, rules, setting_keys, redact=True):
    """A strict JSON record with controlled source path disclosure, including unsuccessful files."""
    from jilfema.project import runtime_versions

    sources = state.get("qb_source_signatures", {})
    errors = state.get("qb_errors", {})
    if redact:
        sources = {
            f: (
                [entry[0], "path omitted", entry[-1] if entry[0] == "file" else None]
                if entry and entry[0] in ("file", "unavailable")
                else entry
            )
            for f, entry in sources.items()
        }
        errors = {f: "File failed. Check local diagnostics." for f in errors}
    content = state.get("qb_content_check", "Not rechecked")
    if redact and content.startswith("Verification failed"):
        content = "Verification failed"
    record = {
        "schema": "JILFEMA batch review 1",
        "JILFEMA": __version__,
        "runtime": runtime_versions(),
        "result_revision": state.get("qb_result_revision"),
        "extraction_revision": state.get("qb_revision"),
        "method": method.to_dict("records"),
        "planned_samples": planned.to_dict("records"),
        "samples": planned[planned["File"].isin(results["File"])].to_dict("records"),
        "failed_files": errors,
        "integration_settings": {k: state.get(k) for k in setting_keys},
        "source_metadata": sources,
        "source_content_reference": state.get("qb_source_content", {}),
        "content_check": content,
        "content_check_utc": state.get("qb_content_check_time"),
        "source_paths_omitted": redact,
        "calibration": calibration.to_dict("records"),
        "per_compound": state.get("qb_percmp", {}),
        "blank_settings": {key: state.get(key) for key in ("qb_blank_on", "qb_blank_qc", "qb_blank_cmps")},
        "manual_exclusions": sorted(state.get("qb_excl", [])),
        "rt_reviews": state.get("qb_rt_reviews", {}),
        "integration_history": state.get("qb_int_audit", []),
        "manual_bounds": [[f, c, *values] for (f, c), values in state.get("qb_override", {}).items()],
        "review_history": state.get("batch_review_records", []),
        "results": results.to_dict("records"),
        "qa_rules": rules,
        "qa_checks": checks.to_dict("records"),
        "units": {"area": "intensity × s", "retention time": "min", "concentration": "per result"},
    }
    for key in ("qb_levels", "qb_is_ov"):
        if isinstance(state.get(key), pd.DataFrame):
            record[key] = state[key].to_dict("records")
    return json.dumps(clean(record), ensure_ascii=False, allow_nan=False, indent=2).encode("utf-8")


def screened_results(results, checks, method=None):
    """Conservative sample view. A passing row still requires a laboratory decision."""
    out = results[results["Type"].eq("Sample")].copy()
    if method is not None:
        standards = method.loc[method["Is internal standard"], "Compound"]
        out = out.loc[~out["Compound"].isin(standards)].copy()
    blocked = checks.loc[checks["Result"].ne("pass"), "Compound"]
    calibrated = checks.loc[checks["Rule"].eq("Calibration R²") & checks["Result"].eq("pass"), "Compound"]
    units = out["Concentration units"].fillna("").astype(str).str.strip().str.lower()
    reasons = [
        (~out["Found"].fillna(False), "No peak"),
        (~np.isfinite(out["Concentration"]) | ~out["Concentration"].gt(0), "No positive estimate"),
        (~out["Flags"].fillna("").eq(""), "Inspect flags"),
        (units.isin(["", "unspecified"]), "Specify units"),
        (~out["Compound"].isin(calibrated), "Check calibration"),
        (out["Compound"].isin(blocked), "Check QA/QC"),
        (~out["Review decision"].eq("Reviewed"), "Review required"),
    ]
    out["Next check"] = np.select(
        [mask.fillna(True).to_numpy(dtype=bool) for mask, _ in reasons],
        [label for _, label in reasons],
        default="Check lab criteria",
    )
    eligible = out["Next check"].eq("Check lab criteria")
    out["Screened concentration"] = out["Concentration"].where(eligible)
    out["Reporting status"] = np.where(eligible, "Reviewed, check lab criteria", "Withheld")
    return out[
        [
            "File",
            "Sample name",
            "Compound",
            "Screened concentration",
            "Concentration units",
            "Reporting status",
            "Next check",
            "Review decision",
            "Result status",
            "Flags",
        ]
    ]
