"""Checks of EIC printing: one per page, grids and overlays as PDF pages or PNG images.
Run with: python tests/test_eicprint.py"""

import io
import os
import sys
import zipfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from jilfema.ms import eicprint as EP  # noqa: E402


def _traces(n):
    t = np.linspace(4, 6, 200)
    return [{"label": f"ion {k}", "rt": t, "y": 1e4 * np.exp(-0.5 * ((t - 5) / 0.05) ** 2) * (k + 1),
             "start": 4.8, "end": 5.2, "rt_expected": 5.0, "note": "test",
             "extra": [("qualifier", t, 3e3 * np.exp(-0.5 * ((t - 5) / 0.05) ** 2))]} for k in range(n)]


def test_page_counts():
    tr = _traces(7)
    assert len(EP.figures(tr, EP.LAYOUTS[0])) == 7
    assert len(EP.figures(tr, EP.LAYOUTS[1], per_page=6)) == 2
    assert len(EP.figures(tr, EP.LAYOUTS[2])) == 1


def test_pdf_and_png_files():
    tr = _traces(3)
    pdf = EP.to_pdf(tr, layout=EP.LAYOUTS[0])
    assert pdf.startswith(b"%PDF") and pdf.count(b"/Type /Page") - pdf.count(b"/Type /Pages") == 3
    z = zipfile.ZipFile(io.BytesIO(EP.to_png_zip(tr, layout=EP.LAYOUTS[0])))
    names = z.namelist()
    assert len(names) == 3 and names[0].endswith("ion_0.png") and z.read(names[0])[:4] == b"\x89PNG"


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("passed:", name)
