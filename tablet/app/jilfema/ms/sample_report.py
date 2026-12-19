"""Sample reports of a quantitation batch: one section per injection with its details, the results of every compound
(RT, area, internal standard, concentration, confirmation, flags) and a grid of its chromatograms with the
integrated area shaded — as the high-density sample reports of vendor software. PDF (A4), drawn with matplotlib.
"""

import datetime as dt
import io

import numpy as np

PER_PAGE = 16  # chromatograms per page (4 × 4)


def _fmt(v, f="{:.4g}"):
    try:
        return "" if v is None or (isinstance(v, float) and not np.isfinite(v)) else f.format(v)
    except (TypeError, ValueError):
        return str(v)


def pdf(res, xics, samples, files=None, lab="", method_name="", compounds=None):
    """PDF bytes with a report for each injection in `files` (default: all samples and QCs)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    smp = samples.set_index("File")
    files = files or list(samples.loc[samples["Type"].isin(["Sample", "QC"]), "File"])
    buf = io.BytesIO()
    A4 = (8.27, 11.69)
    when = dt.datetime.now().strftime("%Y-%m-%d %H:%M")
    with PdfPages(buf) as out:
        for f in files:
            d = res[res["File"] == f]
            if compounds:
                d = d[d["Compound"].isin(compounds)]
            if d.empty:
                continue
            info = smp.loc[f] if f in smp.index else {}
            # page 1: header and results table
            fig = plt.figure(figsize=A4)
            fig.text(0.06, 0.965, "Sample report", fontsize=15, weight="bold")
            fig.text(0.06, 0.945, f"{lab}  {method_name}".strip(), fontsize=9, color="#555")
            rows = [("Sample", str(info.get("Sample name", f))), ("File", f), ("Type", str(info.get("Type", ""))),
                    ("Level", str(info.get("Level", "") or "")),
                    ("Dilution factor", _fmt(info.get("Dilution factor", 1.0), "{:g}")), ("Printed", when)]
            for k, (a, b) in enumerate(rows):
                fig.text(0.06 + (k % 3) * 0.31, 0.915 - (k // 3) * 0.02, f"{a}: {b}", fontsize=8)
            cols = ["Compound", "RT", "Area", "IS used", "Concentration", "Confirm", "Flags"]
            table = [[str(r.get("Compound", "")), _fmt(r.get("RT"), "{:.2f}"), _fmt(r.get("Area")),
                      str(r.get("IS used", "") or ""), (_fmt(r.get("Concentration")) + " " + str(r.get("Concentration units", "Unspecified"))), str(r.get("Confirm", "") or ""),
                      str(r.get("Flags", "") or "")[:40]] for _, r in d.iterrows()]
            per = 52
            for start in range(0, len(table), per):
                if start:
                    out.savefig(fig)
                    plt.close(fig)
                    fig = plt.figure(figsize=A4)
                    fig.text(0.06, 0.965, f"{info.get('Sample name', f)} (continued)", fontsize=11, weight="bold")
                ax = fig.add_axes([0.05, 0.05, 0.9, 0.84 if not start else 0.88])
                ax.axis("off")
                t = ax.table(cellText=table[start:start + per], colLabels=cols, loc="upper left", cellLoc="left",
                             colWidths=[0.22, 0.07, 0.11, 0.16, 0.12, 0.07, 0.25])
                t.auto_set_font_size(False)
                t.set_fontsize(6.5)
                t.scale(1, 1.15)
                for (i, j), cell in t.get_celld().items():
                    cell.set_linewidth(0.2)
                    if i == 0:
                        cell.set_facecolor("#e8eef2")
                    elif j == 6 and table[start + i - 1][6]:
                        cell.set_facecolor("#fff3cd")
            out.savefig(fig)
            plt.close(fig)
            # chromatogram pages
            x = xics.get(f, {})
            comps = list(d["Compound"])
            for p0 in range(0, len(comps), PER_PAGE):
                fig, axes = plt.subplots(4, 4, figsize=A4)
                fig.suptitle(f"{info.get('Sample name', f)} — chromatograms", x=0.06, ha="left", fontsize=10)
                for ax, c in zip(axes.ravel(), comps[p0:p0 + PER_PAGE] + [None] * PER_PAGE):
                    if c is None:
                        ax.axis("off")
                        continue
                    rt, y = x.get((c, "quant"), (np.array([]), np.array([])))
                    r = d[d["Compound"] == c].iloc[0]
                    ax.plot(rt, y, color="#222", lw=0.7)
                    from .peak_display import draw_matplotlib
                    draw_matplotlib(ax, rt, y, r)
                    ax.set_title(f"{c}\n{_fmt(r.get('Concentration'))} {r.get('Concentration units', 'Unspecified')} {('· ' + str(r.get('Flags'))[:18]) if r.get('Flags') else ''}",
                                 fontsize=6, loc="left")
                    if r.get("Integration used"):
                        ax.set_xlabel(str(r["Integration used"]) + (" · full tails" if r["Integration used"] != "Sum of the points (trapezoid)" else " · fallback" if str(r.get("Integration status", "")).startswith("Numerical fallback") else ""), fontsize=4)
                    ax.tick_params(labelsize=5)
                    ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 3))
                    ax.yaxis.get_offset_text().set_fontsize(5)
                fig.tight_layout(rect=(0, 0, 1, 0.97))
                out.savefig(fig)
                plt.close(fig)
    return buf.getvalue()


def preview_first_page(data):
    """Render one page only; avoid allocating every image in a multi-sample PDF."""
    import io
    try:
        import pypdfium2 as pdfium
    except ImportError:
        return None
    doc=pdfium.PdfDocument(data)
    try:
        if not len(doc):return None
        image=doc[0].render(scale=1.2).to_pil()
        out=io.BytesIO();image.save(out,format='PNG');return out.getvalue()
    finally:
        doc.close()
