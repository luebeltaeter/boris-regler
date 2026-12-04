@echo off
REM ======================================================================
REM  BORIS Regler-Assistent  ->  BORIS-Regler.exe bauen
REM  Einfach doppelklicken. Dauert beim ersten Mal ein paar Minuten.
REM  Ergebnis: dist\BORIS-Regler.exe  (laeuft dann ohne Python)
REM ======================================================================
cd /d "%~dp0"
where python >nul 2>nul || (echo Python nicht gefunden - bitte Python 3.9+ installieren. & pause & exit /b 1)

echo [1/2] Pakete installieren/aktualisieren ...
python -m pip install --upgrade pip >nul
python -m pip install --upgrade pyinstaller numpy scipy matplotlib || (echo pip fehlgeschlagen & pause & exit /b 1)

echo [2/2] EXE bauen ...
python -m PyInstaller --noconfirm --clean --onefile --windowed ^
  --name "BORIS-Regler" ^
  --icon "boris_regler.ico" ^
  --add-data "boris_regler.ico;." ^
  --add-data "boris_regler.png;." ^
  --hidden-import boris_regler --hidden-import PIL._tkinter_finder --hidden-import matplotlib.backends.backend_pdf ^
  --exclude-module PyQt5 --exclude-module PyQt6 --exclude-module PySide2 --exclude-module PySide6 ^
  --exclude-module IPython --exclude-module notebook --exclude-module pytest ^
  boris_gui.py || (echo Build fehlgeschlagen & pause & exit /b 1)

copy /y "dist\BORIS-Regler.exe" "BORIS-Regler.exe" >nul
echo.
echo Fertig:  %~dp0BORIS-Regler.exe
echo (Ordner build\ und dist\ sowie BORIS-Regler.spec koennen geloescht werden.)
pause
