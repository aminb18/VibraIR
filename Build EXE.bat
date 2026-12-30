@echo off
cd /d "%~dp0"
echo Building "VibraIR.exe" - this takes a few minutes...
echo.

python -c "import os,sys; m=[n for n in ('app.py','spectrum_io.py','prepare.py','peaks.py','plotting.py','interpret.py','narrate.py','uvvis.py','rules_data.py') if not os.path.exists(n)]; sys.exit('ERROR: missing from this folder: '+', '.join(m)+'. Unzip the whole release, do not copy single files.') if m else print('All source files are here.')"
if errorlevel 1 (
  pause
  exit /b 1
)

if exist build rmdir /s /q build

python -c "import PyInstaller" 2>nul
if errorlevel 1 (
  echo Step 1/2: downloading PyInstaller. On a slow connection this takes a while...
  python -m pip install --user --default-timeout=300 --retries 10 pyinstaller
  python -c "import PyInstaller" 2>nul
  if errorlevel 1 (
    echo.
    echo Could not download PyInstaller - the connection is too slow or blocked.
    echo Try again later, on another network, or with a VPN.
    pause
    exit /b 1
  )
) else (
  echo Step 1/2: PyInstaller is already installed.
)

echo.
echo Step 2/2: building the exe...
python -m PyInstaller --noconfirm --clean --onefile --windowed --name "VibraIR" --icon vibrair.ico ^
  --add-data "vibrair.ico;." ^
  --hidden-import spectrum_io --hidden-import prepare --hidden-import peaks ^
  --hidden-import plotting --hidden-import interpret --hidden-import narrate ^
  --hidden-import uvvis --hidden-import rules_data ^
  --hidden-import matplotlib.backends.backend_tkagg ^
  --exclude-module pandas --exclude-module IPython --exclude-module PyQt5 ^
  --exclude-module PySide2 --exclude-module notebook --exclude-module jupyter ^
  --exclude-module sklearn --exclude-module tornado --exclude-module sympy ^
  --exclude-module numba --exclude-module dask --exclude-module bokeh ^
  --exclude-module sphinx --exclude-module astropy --exclude-module skimage ^
  --exclude-module pytest ^
  app.py

if not exist "dist\VibraIR.exe" (
  echo.
  echo Build failed. Send a photo of the messages above.
  pause
  exit /b 1
)

echo.
echo Done: dist\VibraIR.exe
python make_shortcut.py
pause
