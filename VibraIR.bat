@echo off
cd /d "%~dp0"
start "" pythonw app.py
if errorlevel 1 (
  echo.
  echo Could not start VibraIR with pythonw. Trying python...
  python app.py
  if errorlevel 1 (
    echo.
    echo VibraIR did not start. The usual reasons:
    echo.
    echo   - Python is not installed, or not on the PATH.
    echo     Install it from python.org and tick "Add Python to PATH".
    echo.
    echo   - A library is missing. Run this once:
    echo       pip install -r requirements.txt
    echo.
    pause
  )
)
