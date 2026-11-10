"""Where JILFEMA runs: on a computer (normal Python) or inside a web browser (Pyodide / stlite, e.g. on a tablet).

In the browser there are no other programs to call (vendor converters, Chrome for chart images), no access to
files by path, and calculations are slower. Set JILFEMA_BROWSER=1 to try the browser behaviour on a computer.
"""

import os
import sys

IS_BROWSER = sys.platform == "emscripten" or os.environ.get("JILFEMA_BROWSER") == "1"


RDKIT_MISSING = ("RDKit is not available in the WebAssembly (browser / tablet) version, so structure features "
                 "are switched off (use the normal version: start_windows.bat or the desktop app)." if IS_BROWSER else
                 "This needs RDKit (free): run `pip install rdkit` once, then restart JILFEMA.")
