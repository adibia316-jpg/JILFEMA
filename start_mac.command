#!/usr/bin/env bash
# JILFEMA launcher for macOS: double-click in Finder (opens JILFEMA in your web browser, only on this computer).
# The first run installs the required packages (needs internet once); they are installed again only when
# requirements.txt changes (new JILFEMA version).
cd "$(dirname "$0")"
if [ ! -d .venv ]; then
    echo "Setting up JILFEMA for the first time..."
    python3 -m venv .venv || { echo "Python 3.10+ is required: https://www.python.org/downloads/"; exit 1; }
fi
if ! cmp -s requirements.txt .venv/requirements.installed; then
    echo "Installing or updating the required packages from the Python Package Index (HTTPS)..."
    .venv/bin/python -m pip install --disable-pip-version-check --upgrade pip
    .venv/bin/python -m pip install --disable-pip-version-check -r requirements.txt || { echo "Package installation failed."; exit 1; }
    cp requirements.txt .venv/requirements.installed
fi
if [ "$#" -gt 0 ]; then
    .venv/bin/python launch.py "$@"
else
    .venv/bin/python launch.py --browser
fi
