@echo off
REM JILFEMA in the web browser (WebAssembly): Python runs inside Edge or Chrome, so Windows Smart App Control does
REM not block it. Needs Python (only to serve the files on this computer) and internet at the first start.
cd /d "%~dp0tablet"
python --version >nul 2>&1 || (echo Python is required: https://www.python.org/downloads/ & pause & exit /b 1)
if not exist vendor\stlite\stlite.js (
    echo First start: downloading the browser engine once...
    python build.py --fetch-only || (echo The download failed - check the internet connection. & pause & exit /b 1)
)
echo Starting JILFEMA (WebAssembly) at http://localhost:8765  - only on this computer.
echo The first start also downloads the browser Python once (1-3 minutes); later starts work offline.
echo Close this window to stop JILFEMA.
start "" "http://localhost:8765/"
python -m http.server 8765 --bind 127.0.0.1
pause
