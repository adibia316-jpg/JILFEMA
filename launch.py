"""Start JILFEMA in its own window (desktop app) or in the web browser.

    python launch.py              # desktop window if pywebview is installed, else the browser
    python launch.py --browser    # always the web browser
    python launch.py --desktop    # own window (needs pywebview)
    python launch.py --selftest   # start the server, check that it answers, stop (used by the installer builds)

Security (see jilfema/security.py): the server listens only on 127.0.0.1 (this computer, never the network), on a
free port, with a new random access key at every start; pages opened without the key are refused. Nothing is sent
anywhere: usage statistics are off.
"""

import multiprocessing
import os
import secrets
import socket
import sys
import time
import urllib.request
import webbrowser

from jilfema.limits import MAX_UPLOAD_MB

APP_NAME = "JILFEMA"


def root_dir():
    """Folder with app.py (inside the installed app when frozen by PyInstaller)."""
    return getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))


def free_port():
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


FLAGS = {
    "server.address": "127.0.0.1",
    "server.headless": True,
    "server.enableXsrfProtection": True,
    "server.enableCORS": True,
    "server.fileWatcherType": "none",
    "server.runOnSave": False,
    "server.maxUploadSize": MAX_UPLOAD_MB,
    "browser.gatherUsageStats": False,
    "global.developmentMode": False,
    "theme.base": "light",
    "theme.primaryColor": "#1f6f8b",
    "client.toolbarMode": "minimal",
}


def serve(port, token, root):
    """Run the Streamlit server (in its own process)."""
    os.environ["JILFEMA_TOKEN"] = token
    os.environ["JILFEMA_DESKTOP"] = os.environ.get("JILFEMA_DESKTOP", "")
    os.chdir(root)
    from streamlit.web import bootstrap
    flags = dict(FLAGS, **{"server.port": port})
    bootstrap.load_config_options(flag_options=flags)
    bootstrap.run(os.path.join(root, "app.py"), False, [], flags)


def wait_until_up(port, timeout=180):
    url = f"http://127.0.0.1:{port}/_stcore/health"
    t0 = time.time()
    while time.time() - t0 < timeout:
        try:
            with urllib.request.urlopen(url, timeout=2) as r:
                if r.status == 200:
                    return True
        except OSError:
            time.sleep(0.4)
    return False


def start_server(desktop=False):
    port, token = free_port(), secrets.token_urlsafe(24)
    if desktop:
        os.environ["JILFEMA_DESKTOP"] = "1"
    proc = multiprocessing.Process(target=serve, args=(port, token, root_dir()), daemon=True)
    proc.start()
    if not wait_until_up(port):
        proc.terminate()
        raise RuntimeError("JILFEMA did not start within 3 minutes.")
    return proc, f"http://127.0.0.1:{port}/?token={token}"


# modules imported at start → the pip package that provides each (checked before the server starts)
CORE = [("numpy", "numpy"), ("scipy.stats", "scipy"), ("pandas", "pandas"), ("statsmodels.api", "statsmodels"),
        ("sklearn.decomposition", "scikit-learn"), ("plotly.graph_objects", "plotly"), ("streamlit", "streamlit")]


def _import_error(module):
    """'' if the module imports in a fresh Python, else the last line of the error."""
    import subprocess
    r = subprocess.run([sys.executable, "-c", f"import {module}"], capture_output=True, text=True)
    if r.returncode == 0:
        return ""
    lines = [x for x in (r.stderr or "").strip().splitlines() if x.strip()]
    return lines[-1] if lines else f"exit code {r.returncode}"


SMART_APP_CONTROL_HELP = """
Windows Smart App Control (or an application-control policy) blocked a program file of a Python package
(numpy, scipy, statsmodels … contain compiled .pyd files that are not digitally signed). Reinstalling does not help.
Choose one:
  A. Start JILFEMA with "start_windows_webassembly.bat" instead: JILFEMA then runs inside Edge or Chrome
     (WebAssembly), which Smart App Control does not block. Slower, and without the vendor converters, the AI
     and parallel processing; everything else works, offline after the first start.
  B. Turn Smart App Control off: Windows Security -> App & browser control -> Smart App Control settings -> Off.
     On some Windows versions it can only be switched on again by reinstalling Windows: decide carefully, and do
     not do it on a computer managed by your organisation without asking IT.
  C. On a managed computer, ask IT to allow the JILFEMA folder (or the Python packages) in the policy."""


def check_packages(repair=True):
    """Check that the scientific packages work; a damaged or mismatched install (an interrupted first install, an
    antivirus that blocked a file, numpy and statsmodels built for different versions) is reinstalled cleanly.
    Returns True when everything imports."""
    if getattr(sys, "frozen", False):
        return True  # the desktop app bundles its packages
    print("Checking the installed packages…", flush=True)
    if not _import_error("; import ".join(mod for mod, _ in CORE)):  # one quick pass when all is well
        return True
    bad = {pkg: err for mod, pkg in CORE for err in [_import_error(mod)] if err}
    if not bad:
        return True
    print("Some packages do not work:", flush=True)
    for pkg, err in bad.items():
        print(f"   {pkg}: {err}")
    if any(k in " ".join(bad.values()) for k in ("Application Control", "4551", "blocked by your organization",
                                                   "This program is blocked")):
        print(SMART_APP_CONTROL_HELP, flush=True)
        return False
    if not repair:
        return False
    import subprocess
    pkgs = list(bad)
    if any(k in " ".join(bad.values()) for k in ("numpy", "dtype size", "_ARRAY_API", "compiled using NumPy")):
        pkgs = list(dict.fromkeys(["numpy"] + pkgs + ["scipy", "pandas", "statsmodels", "scikit-learn"]))
    print("Reinstalling them cleanly (needs internet, a few minutes): " + ", ".join(pkgs), flush=True)
    req = os.path.join(root_dir(), "requirements.txt")
    cmd = [sys.executable, "-m", "pip", "install", "--disable-pip-version-check", "--force-reinstall", "--no-cache-dir",
           *pkgs] + (["-c", req] if os.path.exists(req) else [])
    from dependency_setup import installation_plan
    selected, _ = installation_plan(root_dir())
    constraints = os.path.join(root_dir(), "constraints-py312.txt")
    if os.path.basename(selected) == "requirements-tested-py312.txt":
        cmd += ["-c", constraints]
    subprocess.run(cmd)
    still = {pkg: err for mod, pkg in CORE for err in [_import_error(mod)] if err}
    if not still:
        print("Repaired.", flush=True)
        return True
    print("\nJILFEMA cannot start because these packages still do not work:")
    for pkg, err in still.items():
        print(f"   {pkg}: {err}")
    environment = sys.prefix if sys.prefix != sys.base_prefix else os.path.join(root_dir(), ".venv")
    print(f"""
Python environment: {environment}
What to do (Python {sys.version.split()[0]}):
  1. Close JILFEMA, delete or rename the Python environment folder shown above, and use the launcher again
     (packages are installed fresh).
  2. If your antivirus reported or quarantined a file, allow the JILFEMA folder and repeat step 1.
  3. Use Python 3.10 or newer (3.12 recommended) from https://www.python.org/downloads/ (the newest Python versions sometimes
     have no ready-made scientific packages yet), then repeat step 1.
  4. Keep the JILFEMA folder in a short path without OneDrive syncing, e.g. C:\\JILFEMA.""", flush=True)
    return False


def run_browser():
    if not check_packages():
        return
    print(f"Starting {APP_NAME} (the first start can take a minute)…", flush=True)
    proc, url = start_server()
    webbrowser.open(url)
    print(f"{APP_NAME} is running in your web browser (only on this computer).", flush=True)
    print("If no browser window opened, copy this address into your browser (it contains a one-time access key):")
    print("   " + url)
    print("Close this window (or press Ctrl+C) to stop JILFEMA.", flush=True)
    try:
        proc.join()
    except KeyboardInterrupt:
        pass
    finally:
        proc.terminate()


def run_desktop():
    try:
        import webview
    except ImportError:
        print("The desktop window needs pywebview (pip install pywebview); opening the browser instead.")
        return run_browser()
    proc, url = start_server(desktop=True)
    try:
        from webview.menu import Menu, MenuAction
        menu = [Menu(APP_NAME, [MenuAction("Open in web browser", lambda: webbrowser.open(url)),
                                MenuAction("Quit", lambda: [w.destroy() for w in webview.windows])])]
    except ImportError:  # older pywebview: no menus
        menu = []
    webview.create_window(APP_NAME, url, width=1440, height=920, min_size=(900, 600), text_select=True)
    try:
        webview.start(menu=menu, private_mode=False) if menu else webview.start(private_mode=False)
    except Exception as e:  # noqa: BLE001 - no usable web engine: fall back to the browser
        print(f"The desktop window could not open ({e}); opening the browser instead.")
        webbrowser.open(url)
        proc.join()
    finally:
        proc.terminate()


def selftest():
    """Start the server, load the page, stop. Exit code 0 = OK. The result is also written to the file named in
    JILFEMA_SELFTEST_OUT (the windowed app has no console)."""
    out = os.environ.get("JILFEMA_SELFTEST_OUT")
    ok, msg = False, ""
    proc = None
    try:
        proc, url = start_server()
        base = url.split("?")[0]
        with urllib.request.urlopen(base, timeout=20) as r:
            ok = r.status == 200 and b"<html" in r.read().lower()
        msg = ("SELFTEST OK " if ok else "SELFTEST FAILED: unexpected page ") + base
        try:  # report whether the AI engine was bundled (optional; the app works without it)
            import llama_cpp
            msg += f"; AI engine {llama_cpp.__version__}"
        except Exception:  # noqa: BLE001
            msg += "; AI engine not included"
    except Exception as e:  # noqa: BLE001 - reported, never shown as a dialog
        msg = f"SELFTEST FAILED: {e!r}"
    finally:
        if proc is not None:
            proc.terminate()
    print(msg, flush=True)
    if out:
        with open(out, "w", encoding="utf-8") as fh:
            fh.write(msg + "\n")
    sys.exit(0 if ok else 1)


def main(argv):
    if "--selftest" in argv:
        return selftest()
    if "--browser" in argv:
        return run_browser()
    if "--desktop" in argv or getattr(sys, "frozen", False):
        return run_desktop()
    import importlib.util
    return run_desktop() if importlib.util.find_spec("webview") else run_browser()


if __name__ == "__main__":
    multiprocessing.freeze_support()
    main(sys.argv[1:])
