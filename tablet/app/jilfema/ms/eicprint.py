"""Printing extracted-ion chromatograms (EICs): several at once, as one overlay, as a grid, or one per page, to
PDF (A4, ready to print) or PNG images in a zip. Drawn with matplotlib, so it works offline everywhere.

A trace is a dict: label, rt, y (arrays); optional title, start/end (integrated area, shaded), rt_expected
(dashed line), extra [(label, rt, y)] (qualifier, internal standard …) and note (text under the title).
"""

import io
import zipfile

import numpy as np

LAYOUTS = ["One EIC per page", "Grid (several per page)", "Overlay (all in one chart)"]
COLORS = ["#1f6f8b", "#d1495b", "#2a9d8f", "#e9a03b", "#6d597a", "#3d5a80", "#ef476f", "#118ab2", "#8d6a9f",
          "#06d6a0"]


def _draw(ax, tr, colour="#1f6f8b", small=False):
    rt, y = np.asarray(tr["rt"], float), np.asarray(tr["y"], float)
    ax.plot(rt, y, color=colour, lw=0.9)
    profile = None
    if tr.get("start") is not None and np.isfinite(tr.get("start", np.nan)):
        from .peak_display import draw_matplotlib
        row = dict(tr.get('integration', {}))
        row.update(Found=True, Start=tr['start'], End=tr['end'])
        profile = draw_matplotlib(ax, rt, y, row)
    for k, (lab, xr, xy) in enumerate(tr.get("extra", [])):
        ax.plot(xr, xy, lw=0.8, ls="--", color=COLORS[(k + 3) % len(COLORS)], label=lab)
    if np.isfinite(tr.get("rt_expected", np.nan)):
        ax.axvline(tr["rt_expected"], color="#999", lw=0.6, ls=":")
    title = tr.get("title", tr["label"])
    if profile:
        title += "\n" + profile["label"]
    ax.set_title(title + (f"\n{tr['note']}" if tr.get("note") else ""), fontsize=7 if small else 10, loc="left")
    ax.tick_params(labelsize=6 if small else 8)
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-3, 4))
    if not small:
        ax.set_xlabel("Retention time (min)", fontsize=9)
        ax.set_ylabel("Intensity", fontsize=9)
    if tr.get("extra"):
        ax.legend(fontsize=6 if small else 8, frameon=False)


def figures(traces, layout=LAYOUTS[0], per_page=6, ncol=2, title="Extracted-ion chromatograms", normalise=False):
    """matplotlib figures (A4 portrait) for the traces in the chosen layout."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    A4 = (8.27, 11.69)
    figs = []
    if layout == LAYOUTS[2]:
        fig, ax = plt.subplots(figsize=(A4[1], A4[0]))  # landscape
        for k, tr in enumerate(traces):
            y = np.asarray(tr["y"], float)
            if normalise and y.max() > 0:
                y = y / y.max()
            ax.plot(tr["rt"], y, lw=1, color=COLORS[k % len(COLORS)], label=tr["label"])
        ax.set_title(title, loc="left")
        ax.set_xlabel("Retention time (min)")
        ax.set_ylabel("Intensity" + (" (normalised)" if normalise else ""))
        ax.legend(fontsize=7, ncol=2 if len(traces) > 12 else 1, frameon=False)
        fig.tight_layout()
        return [fig]
    if layout == LAYOUTS[0]:
        for tr in traces:
            fig, ax = plt.subplots(figsize=(A4[1], A4[0] * 0.75))
            _draw(ax, tr)
            fig.tight_layout()
            figs.append(fig)
        return figs
    nrow = int(np.ceil(per_page / ncol))
    for p in range(0, len(traces), per_page):
        fig, axes = plt.subplots(nrow, ncol, figsize=A4, squeeze=False)
        for k, ax in enumerate(axes.ravel()):
            if p + k < len(traces):
                _draw(ax, traces[p + k], small=True)
            else:
                ax.axis("off")
        fig.suptitle(f"{title} ({p // per_page + 1}/{int(np.ceil(len(traces) / per_page))})", fontsize=10, x=0.02,
                     ha="left")
        fig.tight_layout(rect=(0, 0, 1, 0.97))
        figs.append(fig)
    return figs


def to_pdf(traces, **kw):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    buf = io.BytesIO()
    with PdfPages(buf) as pdf:
        for fig in figures(traces, **kw):
            pdf.savefig(fig)
            plt.close(fig)
    return buf.getvalue()


def to_png_zip(traces, dpi=200, **kw):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    buf = io.BytesIO()
    figs = figures(traces, **kw)
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for k, fig in enumerate(figs):
            b = io.BytesIO()
            try:
                from jilfema.image_export import check_pixels
                check_pixels(*(round(v*dpi) for v in fig.get_size_inches()))
                fig.savefig(b, format="png", dpi=dpi)
            finally:
                plt.close(fig)
            label = traces[k]["label"] if kw.get("layout", LAYOUTS[0]) == LAYOUTS[0] and k < len(traces) else \
                f"page_{k + 1}"
            safe = "".join(ch if ch.isalnum() or ch in "-_." else "_" for ch in str(label))[:80]
            z.writestr(f"{k + 1:03d}_{safe}.png", b.getvalue())
    return buf.getvalue()
