# BORIS Regler-Assistent

Datei rein, Reglerwerte raus: Das Tool liest BORIS-Systemdateien (`.bsy`), Superblockdateien (`.sbl`) oder Messdaten (`.txt`, `.csv`, `.dat`, `.tab`), identifiziert die Regelstrecke und legt Regler aus (einschleifig oder Kaskade, Chien/Hrones/Reswick bzw. T-Summen-Regel), inklusive Vorsteuerung, Störgrößenaufschaltung, Frequenzgang und Bericht mit Diagrammen.

## Download

Die fertige Windows-Version (`BORIS-Regler.exe`, läuft ohne Python) gibt es unter **Releases**.

## Aus dem Quellcode starten

Benötigt Python 3.9+:

```
pip install numpy scipy matplotlib
python boris_gui.py
```

Oder `BORIS-Regler starten (ohne exe).bat` doppelklicken.

Kommandozeile ohne GUI:

```
python boris_regler.py <datei> [Optionen]
python boris_regler.py --rechner
```

Alle Optionen stehen im Kopf von `boris_regler.py`.

## EXE selbst bauen

`build_exe.bat` doppelklicken. Ergebnis: `BORIS-Regler.exe`.

## Dateien

| Datei | Inhalt |
|---|---|
| `boris_gui.py` | Oberfläche (tkinter) |
| `boris_regler.py` | Rechenkern und Kommandozeilen-Tool |
| `Test/` | Beispiel-Strecken mit erzeugten Berichten und Diagrammen |
| `Aufgabe_6_1.bsy` | Beispiel-Systemdatei |
