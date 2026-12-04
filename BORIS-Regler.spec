# -*- mode: python ; coding: utf-8 -*-


a = Analysis(
    ['boris_gui.py'],
    pathex=[],
    binaries=[],
    datas=[('boris_regler.ico', '.'), ('boris_regler.png', '.')],
    hiddenimports=['boris_regler', 'PIL._tkinter_finder', 'matplotlib.backends.backend_pdf'],
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=['PyQt5', 'PyQt6', 'PySide2', 'PySide6', 'IPython', 'notebook', 'pytest'],
    noarchive=False,
    optimize=0,
)
pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.datas,
    [],
    name='BORIS-Regler',
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    upx_exclude=[],
    runtime_tmpdir=None,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    icon=['boris_regler.ico'],
)
