@echo off
REM JILFEMA launcher for Windows (opens JILFEMA in your web browser, only on this computer).
REM The first run installs the required packages (needs internet once); they are installed again only when
REM requirements.txt changes (new JILFEMA version).
cd /d "%~dp0"
if not exist .venv (
    echo Setting up JILFEMA for the first time...
    python -m venv .venv || (echo Python 3.10+ is required: https://www.python.org/downloads/ & pause & exit /b 1)
)
fc /b requirements.txt .venv\requirements.installed >nul 2>&1
if errorlevel 1 (
    echo Installing or updating the required packages from the Python Package Index ^(HTTPS^)...
    .venv\Scripts\python -m pip install --disable-pip-version-check --upgrade pip
    .venv\Scripts\python -m pip install --disable-pip-version-check -r requirements.txt || (echo Package installation failed. & pause & exit /b 1)
    copy /y requirements.txt .venv\requirements.installed >nul
)
.venv\Scripts\python launch.py --browser
pause
