@echo off
REM Keep Python packages outside the ZIP folder to avoid Windows path-length errors.
cd /d "%~dp0"
python windows_setup.py
if errorlevel 1 echo Setup or launch failed. See the message above. Python 3.10+ is required: https://www.python.org/downloads/
pause
