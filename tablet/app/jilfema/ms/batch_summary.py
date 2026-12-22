# Copyright (c) 2026 Adibia .U. Nathan. All rights reserved.
"""A bounded one-page batch review cover sheet; full check details remain in CSV."""

import hashlib
import io
import json
from datetime import datetime, timezone
from html import escape

import pandas as pd

CATEGORIES = [
    "Calibration R²",
    "Standard back-calculation",
    "Blank contamination",
    "Carry-over",
    "QC / check standard",
    "Internal standard recovery",
    "Spike recovery",
    "Duplicate RPD",
]


def summarize(checks):
    rows = []
    rules = list(dict.fromkeys(CATEGORIES + checks.get("Rule", pd.Series(dtype=str)).tolist()))
    for rule in rules:
        subset = checks.loc[checks["Rule"] == rule] if "Rule" in checks else pd.DataFrame()
        failed = int((subset["Result"] == "fail").sum()) if len(subset) else 0
        missing = int(subset["Result"].eq("unavailable").sum()) if len(subset) else 0
        rows.append(
            {
                "Check": rule,
                "Evaluated": len(subset) - missing,
                "Failed": failed,
                "Review": "Not evaluated"
                if subset.empty
                else f"{missing} unavailable, review required"
                if missing
                else "Review failures"
                if failed
                else "No failures in evaluated checks",
            }
        )
    return pd.DataFrame(rows)


def fingerprint(checks, results, samples, rules, calibration=None, method=None, audit=None):
    digest = hashlib.sha256()
    for table in (checks, results, samples, calibration, method):
        digest.update(("<none>" if table is None else table.to_csv(index=False)).encode())
        digest.update(b"\0")
    digest.update(json.dumps({"rules": rules, "audit": audit}, sort_keys=True, default=str).encode())
    return digest.hexdigest()


def pdf(
    checks, results, samples, rules, *, label="", method_name="", calibration=None, method=None, audit=None
):
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import getSampleStyleSheet
    from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle

    output = io.BytesIO()
    styles = getSampleStyleSheet()
    story = []

    def paragraph(text, style="BodyText"):
        story.append(Paragraph(escape(str(text)), styles[style]))

    paragraph("JILFEMA · Batch review summary", "Title")
    paragraph(f"Batch: {label[:120] or 'Unnamed'} · Method: {method_name[:120] or 'Unspecified'}")
    paragraph("Generated UTC: " + datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M"))
    paragraph(
        f"{samples['File'].nunique() if 'File' in samples else len(samples)} listed injections · "
        f"{results['Compound'].nunique() if 'Compound' in results else 0} compounds · {len(results)} result rows"
    )
    flags = results.get("Flags", pd.Series(dtype=str)).fillna("").astype(str).str.strip()
    paragraph(
        f"Flagged result rows: {int(flags.ne('').sum())} · Manual integration audit entries: {len(audit or [])}"
    )
    paragraph(
        "Review cover sheet only. Not evaluated does not mean pass. Failed file processing and missing "
        "experiments require separate review. No automatic SANTE / ICH M10 compliance decision."
    )
    story.append(Spacer(1, 12))
    summary = summarize(checks)
    # Rule names are finite in the current QA engine; cap unexpected future extensions.
    visible = summary.head(16)
    table = Table(
        [
            [Paragraph(escape(str(x)), styles["BodyText"]) for x in row]
            for row in [visible.columns.tolist()] + visible.values.tolist()
        ],
        colWidths=[135, 70, 45, 261],
        repeatRows=1,
    )
    table.setStyle(
        TableStyle(
            [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e9f0f5")),
                ("VALIGN", (0, 0), (-1, -1), "TOP"),
                ("GRID", (0, 0), (-1, -1), 0.3, colors.lightgrey),
            ]
        )
    )
    story.append(table)
    if len(summary) > len(visible):
        paragraph(f"{len(summary) - len(visible)} additional rule categories: see the checks CSV.")
    paragraph(
        "Criteria (user-adjustable, not a complete regulatory profile): " + json.dumps(rules, sort_keys=True)
    )
    paragraph(
        "Review calibration fits, QCs, blanks, carry-over, IS responses and flagged peaks. Retain full "
        "checks CSV, batch completeness report, method and project with this cover sheet. "
        "No reviewer signature or batch approval is implied."
    )
    paragraph(
        "Data/settings SHA-256: " + fingerprint(checks, results, samples, rules, calibration, method, audit)
    )
    paragraph("Prepared by: ____________________  Reviewed by/date: ____________________")
    SimpleDocTemplate(
        output, pagesize=A4, leftMargin=40, rightMargin=40, topMargin=32, bottomMargin=32
    ).build(story)
    return output.getvalue()
