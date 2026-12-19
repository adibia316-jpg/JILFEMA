#!/usr/bin/env bash
# JILFEMA launcher for macOS: double-click in Finder (opens JILFEMA in your web browser, only on this computer).
# The first run installs the required packages (needs internet once); they are installed again only when
# requirements.txt changes (new JILFEMA version).
cd "$(dirname "$0")"
if [ ! -d .venv ]; then
    echo "Setting up JILFEMA for the first time..."
    python3 -m venv .venv || { echo "Python 3.10+ is required: https://www.python.org/downloads/"; exit 1; }
fi
requirements_file="$(.venv/bin/python dependency_setup.py --file)" || exit 1
requirements_signature="$(.venv/bin/python dependency_setup.py --signature)" || exit 1
if [ "$requirements_signature" != "$(cat .venv/requirements.installed 2>/dev/null)" ]; then
    echo "Installing or updating the required packages from the Python Package Index (HTTPS)..."
    .venv/bin/python -m pip install --disable-pip-version-check --upgrade pip
    .venv/bin/python -m pip install --disable-pip-version-check -r "$requirements_file" || { echo "Package installation failed."; exit 1; }
    printf '%s' "$requirements_signature" > .venv/requirements.installed
fi
if [ "$#" -gt 0 ]; then
    .venv/bin/python launch.py "$@"
else
    .venv/bin/python launch.py --browser
fi
