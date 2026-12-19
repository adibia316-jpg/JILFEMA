# PyInstaller recipe for the JILFEMA desktop app (own window; no Python installation needed).
# Build from the repository root:   pyinstaller desktop/jilfema.spec --noconfirm
# Result: dist/JILFEMA/ (Windows, Linux) or dist/JILFEMA.app (macOS). The installers are made from these by
# desktop/installer.iss (Windows, Inno Setup) and hdiutil (macOS), see .github/workflows/desktop.yml.
import os
import sys

from PyInstaller.utils.hooks import collect_all, collect_data_files, collect_submodules, copy_metadata

ROOT = os.path.abspath(os.path.join(SPECPATH, ".."))
sys.path.insert(0, ROOT)  # so that the jilfema package can be found and collected
datas, binaries, hidden = [], [], []

# the app itself: app.py is run by Streamlit as a script, the jilfema package is imported
datas += [(os.path.join(ROOT, "app.py"), "."), (os.path.join(ROOT, ".streamlit", "config.toml"), ".streamlit")]
datas += [(os.path.join(ROOT, name), ".") for name in ("requirements.txt", "requirements-tested-py312.txt", "constraints-py312.txt")]
hidden += ["dependency_setup"]
hidden += collect_submodules("jilfema")
datas += [(os.path.join(ROOT, "jilfema", "assets"), os.path.join("jilfema", "assets"))]
datas += [(os.path.join(ROOT, "jilfema", "locales"), os.path.join("jilfema", "locales"))]  # translations
assert any(m.startswith("jilfema.modules") for m in hidden), "the jilfema package was not found"

# packages with data files, plug-ins or version look-ups at run time
for pkg in ("streamlit", "plotly", "pyteomics", "psims", "pypdfium2", "pypdfium2_raw", "rdkit", "webview",
            "docx", "reportlab", "openpyxl", "altair", "pydeck", "kaleido", "sklearn", "statsmodels", "lxml", "Bio",
            "llama_cpp"):
    try:
        d, b, h = collect_all(pkg)
        datas += d
        binaries += b
        hidden += h
    except Exception as e:  # an optional package that is not installed
        print(f"note: {pkg} not collected ({e})")
for pkg in ("streamlit", "pandas", "numpy", "scipy", "plotly", "pyarrow", "rdkit", "pywebview", "matplotlib"):
    try:
        datas += copy_metadata(pkg)
    except Exception:
        pass
datas += collect_data_files("matplotlib")

a = Analysis(
    [os.path.join(ROOT, "launch.py")],
    pathex=[ROOT],
    binaries=binaries,
    datas=datas,
    hiddenimports=hidden + ["streamlit.web.bootstrap", "streamlit.runtime.scriptrunner.magic_funcs"],
    excludes=["tkinter", "pytest", "IPython", "jupyter", "notebook"],
    noarchive=False,
)
pyz = PYZ(a.pure)
icon = os.path.join(SPECPATH, "jilfema.icns" if sys.platform == "darwin" else "jilfema.ico")
exe = EXE(pyz, a.scripts, [], exclude_binaries=True, name="JILFEMA", console=False, icon=icon,
          disable_windowed_traceback=False, upx=False)
coll = COLLECT(exe, a.binaries, a.datas, name="JILFEMA", upx=False)
if sys.platform == "darwin":
    app = BUNDLE(coll, name="JILFEMA.app", icon=icon, bundle_identifier="org.jilfema.app",
                 info_plist={"NSHighResolutionCapable": True, "CFBundleShortVersionString": os.environ.get(
                     "JILFEMA_VERSION", "1.0.0"), "NSRequiresAquaSystemAppearance": False})
