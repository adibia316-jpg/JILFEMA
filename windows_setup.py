"""Windows source-ZIP bootstrap. Keep dependency paths independent of the extraction folder."""
from __future__ import annotations

import hashlib
import os
from pathlib import Path
import subprocess
import sys
import venv
from dependency_setup import installation_plan


def runtime_dir(requirements: bytes, environ=None) -> Path:
    env = os.environ if environ is None else environ
    override = env.get("JILFEMA_VENV", "").strip()
    if override:
        folder = Path(os.path.expandvars(override)).expanduser()
        if not folder.is_absolute():
            raise ValueError("JILFEMA_VENV must be an absolute folder path.")
        return folder
    base = Path(env.get("LOCALAPPDATA") or Path.home() / "AppData" / "Local")
    if not base.is_absolute():
        raise ValueError("LOCALAPPDATA must be an absolute folder path.")
    identity = str(Path(sys.executable).resolve()).encode() + sys.version.encode()
    digest = hashlib.sha256(identity + requirements.replace(b"\r\n", b"\n")).hexdigest()[:12]
    return base / "JILFEMA" / "v" / digest


def env_python(folder: Path) -> Path:
    return folder / ("Scripts/python.exe" if os.name == "nt" else "bin/python")


def ensure_runtime(app: Path, environ=None) -> Path:
    requirement_file, requirements = installation_plan(app)
    folder = runtime_dir(requirements, environ)
    python = env_python(folder)
    marker = folder / "requirements.installed"
    print(f"JILFEMA Python environment: {folder}", flush=True)
    if not python.is_file():
        print("Creating the Python environment outside the app folder...", flush=True)
        venv.EnvBuilder(with_pip=True).create(folder)
    installed = marker.read_bytes() if marker.is_file() else None
    if installed != requirements:
        # A failed/partial installation never gets a success marker; the next launch retries.
        if subprocess.run([str(python), "-m", "pip", "--version"], stdout=subprocess.DEVNULL,
                          stderr=subprocess.DEVNULL).returncode:
            subprocess.run([str(python), "-m", "ensurepip", "--upgrade"], check=True)
        print("Installing the required packages (internet needed)...", flush=True)
        subprocess.run([str(python), "-m", "pip", "install", "--disable-pip-version-check",
                        "--require-virtualenv", "--upgrade", "pip"], check=True)
        subprocess.run([str(python), "-m", "pip", "install", "--disable-pip-version-check",
                        "--require-virtualenv", "-r", str(requirement_file)], check=True)
        marker.write_bytes(requirements)
    return python


def main(app=None) -> int:
    if sys.version_info < (3, 10):
        print("JILFEMA requires Python 3.10 or newer: https://www.python.org/downloads/")
        return 1
    app = Path(app).resolve() if app is not None else Path(__file__).resolve().parent
    try:
        if "--python-path" in sys.argv[1:]:
            print(env_python(runtime_dir(installation_plan(app)[1])))
            return 0
        python = ensure_runtime(app)
        if "--workbench" in sys.argv[1:]:
            return subprocess.call([str(python), str(app / "workbench.py")], cwd=app)
        return subprocess.call([str(python), str(app / "launch.py"), "--browser"], cwd=app)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f"JILFEMA setup could not finish: {error}", file=sys.stderr)
        print("If WinError 206 appears above, use a shorter runtime path. In Command Prompt run:\n"
              '  set "JILFEMA_VENV=C:\\JILFEMA_env"\n'
              "then run start_windows.bat from the same Command Prompt.\n"
              "Alternatively extract the app directly into C:\\JILFEMA and retry.", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
