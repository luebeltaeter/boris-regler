@echo off
REM Startet die Oberflaeche direkt mit Python (ohne die .exe zu bauen)
cd /d "%~dp0"
start "" pythonw boris_gui.py %*
