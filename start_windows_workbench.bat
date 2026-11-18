@echo off
REM Uses the same free Python environment as the main app, without starting Streamlit.
cd /d "%~dp0"
python windows_setup.py --workbench
if errorlevel 1 echo Workbench setup or launch failed. Read the message above.
pause
