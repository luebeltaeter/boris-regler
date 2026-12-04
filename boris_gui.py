#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
BORIS Regler-Assistent - grafische Oberflaeche
==============================================

Start:   python boris_gui.py            (oder die gebaute BORIS-Regler.exe)
         Datei auf die .exe ziehen -> wird sofort ausgewertet

Zwei Bereiche:
  * Datei auswerten   - .bsy / .sbl / Messdaten -> Kennwerte, Regler, Vorsteuerung (Kap. 6),
                        Stoergroessenaufschaltung (Kap. 7), Frequenzgang; Diagramme im Fenster
  * Rechner           - Glieder eingeben (PT1, PT2, I, PID, Totzeit ...), verschalten
                        -> G(s) und die Koeffizienten fuer den BORIS-Block

Die Rechenlogik steckt unveraendert in boris_regler.py (muss im selben Ordner liegen).
"""

import io
import math
import os
import queue
import re
import sys
import threading
import traceback

import tkinter as tk
from tkinter import ttk, filedialog, messagebox

import numpy as np
import matplotlib
matplotlib.use("Agg")                       # Figuren werden selbst in Tk eingebettet
import matplotlib.pyplot as plt             # noqa: E402
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk  # noqa: E402

import boris_regler as br                   # noqa: E402

APP_TITEL = "BORIS Regler-Assistent"
MONO = ("Consolas", 10) if os.name == "nt" else ("DejaVu Sans Mono", 10)

# Anzeigenamen der Glied-Parameter
PARAM_LABEL = {"K": "K", "KI": "K_I", "KD": "K_D", "T": "T [s]", "T1": "T1 [s]", "T2": "T2 [s]",
               "D": "D", "W0": "ω0 [1/s]", "N": "n", "TV": "T_V [s]", "TI": "T_i [s]",
               "TD": "T_d [s]", "TT": "Tt [s]"}
PARAM_HILFE = {
    "K": "Verstärkung K: um wie viel sich der Ausgang stationär ändert, wenn der Eingang um 1 springt "
         "(K = Δx / Δy).",
    "KI": "Integrierbeiwert K_I [1/s]: Steigung der Rampe am Ausgang bei Eingangssprung 1. "
          "Alternativ T_I wählen (K_I = 1/T_I): Zeit, bis der Ausgang den Wert 1 erreicht.",
    "KD": "Differenzierbeiwert K_D [s]: G = K_D·s.",
    "T": "Zeitkonstante T [s]: Bei PT1 sind nach T 63 % des Endwerts erreicht, nach 5T praktisch 100 %.",
    "T1": "erste Zeitkonstante [s] (Reihenfolge egal).",
    "T2": "zweite Zeitkonstante [s] (Reihenfolge egal).",
    "D": "Dämpfung D: < 1 schwingt (je kleiner, desto stärker), = 1 aperiodischer Grenzfall, "
         "> 1 kriecht (dann besser PT1T2 nehmen).",
    "W0": "Kennkreisfrequenz ω0 [1/s] (ungedämpfte Eigenfrequenz). Alternativ T = 1/ω0 wählen.",
    "N": "Ordnung n: so viele gleiche PT1-Glieder (gleiches T) hintereinander.",
    "TV": "Vorhaltzeit T_V [s] des D-Anteils: G = K·(1 + T_V·s).",
    "TI": "Nachstellzeit T_i [s] des I-Anteils (BORIS: Tn).",
    "TD": "Vorhaltzeit T_d [s] des D-Anteils (BORIS: Tv).",
    "TT": "Totzeit Tt [s]: Ausgang reagiert erst nach Tt. In BORIS als eigener Totzeit-Block.",
    "B": "Zählerkoeffizienten AUFSTEIGEND wie im BORIS-Dialog: b0, b1, b2 … (für b0 + b1·s + b2·s² …). "
         "Mit Leerzeichen trennen, Komma oder Punkt als Dezimalzeichen.",
    "A": "Nennerkoeffizienten AUFSTEIGEND: a0, a1, a2 … (für a0 + a1·s + a2·s² …). Beispiel PT1 mit T = 2: „1 2“.",
}
VERSCHALTUNG_HILFE = {
    "kaskade": "Kaskadenregelung: die Glieder bis zur Messstelle „innen bis“ bilden den inneren Teil "
               "(Hilfsregelgrösse x_i, z.B. x_Zuluft), der Rest den äusseren Teil (Regelgrösse x).\n"
               "Beim Regler-Test legt der Rechner automatisch\n"
               "  1) den Hilfsregler RE_h auf den inneren Teil aus,\n"
               "  2) bestimmt die Ersatzstrecke (innerer Kreis geschlossen · äusserer Teil) per Simulation,\n"
               "  3) legt darauf den Hauptregler RE_m aus\n"
               "und vergleicht mit einem einschleifigen Regler. Totzeiten im inneren Teil sind erlaubt.",
    "reihe": "Glieder hintereinander: G = G1·G2·…  (z.B. zwei Streckenteile RS1 → RS2). "
             "Verstärkungen multiplizieren sich, Totzeiten addieren sich.",
    "parallel": "Alle Glieder bekommen dasselbe Eingangssignal, die Ausgänge werden addiert: G = G1 + G2 + …",
    "gegen": "Gegenkopplung: alle Glieder ausser dem letzten im Vorwärtszweig, das LETZTE Glied in der "
             "Rückführung:  G = G_vor / (1 + G_vor·G_rück).",
    "kreis": "Geschlossener Regelkreis mit Einheitsrückführung: G_w = G0 / (1 + G0) mit G0 = G1·G2·… "
             "Sinnvoll, wenn der REGLER als Glied mit eingegeben ist (z.B. G1 = PI, G2/G3 = Strecke) → "
             "Führungsübertragungsfunktion w → x.",
    "formel": "Beliebige Verschaltung als Formel mit G1 … Gn, Zahlen, + − * / und Klammern.\n"
              "Beispiele:  G1*G2/(1+G1*G2)   (G1+G2)*G3   G2/G1   1/G1\n"
              "Mit eigenen Namen (Feld links neben dem Typ) z.B. Kaskade:\n"
              "  Hilfsregler*RS1/(1+Hilfsregler*RS1)*RS2   = geschlossener innerer Kreis · RS2\n"
              "  = die Ersatzstrecke für den Hauptregler.",
}

# Parameter mit alternativer Eingabe (Auswahl im Feld davor)
ALTERNATIV = {("I", "KI"): (["K_I", "T_I [s]"], "T"),
              ("IT1", "KI"): (["K_I", "T_I [s]"], "TI"),
              ("PT2S", "W0"): (["ω0 [1/s]", "T [s]"], "T")}


def _ressource(name):
    base = getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__)))
    return os.path.join(base, name)


class _Fertig(Exception):
    """interner Rueckgabeweg aus dem try-Block"""


class QueueWriter(io.TextIOBase):
    def __init__(self, q):
        self.q = q

    def write(self, s):
        if s:
            self.q.put(("log", s))
        return len(s)

    def flush(self):
        pass


class Tooltip:
    """Erklaerung, die beim Darueberfahren mit der Maus erscheint."""

    def __init__(self, widget, text, breite=360):
        self.w, self.text, self.breite = widget, text, breite
        self.tip, self.job = None, None
        widget.bind("<Enter>", self._plan, add="+")
        widget.bind("<Leave>", self._weg, add="+")
        widget.bind("<ButtonPress>", self._weg, add="+")

    def _plan(self, _e=None):
        self._weg()
        self.job = self.w.after(450, self._zeigen)

    def _zeigen(self):
        text = self.text() if callable(self.text) else self.text
        if self.tip or not text:
            return
        x = self.w.winfo_rootx() + 12
        y = self.w.winfo_rooty() + self.w.winfo_height() + 4
        self.tip = tw = tk.Toplevel(self.w)
        tw.wm_overrideredirect(True)
        tw.attributes("-topmost", True)
        tk.Label(tw, text=text, justify="left", wraplength=self.breite, background="#fffbe6",
                 foreground="#1d1d1b", relief="solid", borderwidth=1, padx=8, pady=6,
                 font=("Segoe UI", 9)).pack()
        tw.update_idletasks()
        sw = self.w.winfo_screenwidth()
        if x + tw.winfo_width() > sw:
            x = sw - tw.winfo_width() - 8
        tw.wm_geometry(f"+{x}+{y}")

    def _weg(self, _e=None):
        if self.job:
            self.w.after_cancel(self.job)
            self.job = None
        if self.tip:
            self.tip.destroy()
            self.tip = None


def tip(text, *widgets):
    for w in widgets:
        Tooltip(w, text)


HILFE = {
    "datei": "Die BORIS-Datei, die ausgewertet wird:\n"
             "• .bsy – ganzes System. Enthält es einen Superblock, wird dieser als Strecke genommen, "
             "sonst sucht das Tool die Streckenblöcke (PT1, PT2, Totzeit …) hinter dem Regler.\n"
             "• .sbl – ein Superblock (= die Regelstrecke).\n"
             "• .txt/.csv – Messdaten (Spalte 1 = Zeit, dann Stell- und Messgrössen).\n"
             "Tipp: Datei einfach auf die BORIS-Regler.exe ziehen.",
    "regler": "PI-Regler: Standard, keine bleibende Regelabweichung, ruhiges Verhalten.\n"
              "PID-Regler: zusätzlicher D-Anteil → schneller, aber unruhiger und empfindlich auf "
              "Messrauschen. Im Kurs meistens PI.",
    "ziel": "Wofür wird der (Haupt-)Regler nach CHR ausgelegt?\n"
            "• Führung: Die Regelgrösse soll einem neuen SOLLWERT gut folgen (Sollwertsprung).\n"
            "• Störung: STÖRUNGEN sollen schnell ausgeregelt werden (Sollwert bleibt gleich).\n"
            "• Automatisch: bei Kaskade → Führung; bei einem Regelkreis mit Störeingang → Störung (Kap. 7), "
            "ohne Störeingang → Führung (Kap. 6, z.B. Aufgabe 6.2).\n"
            "Steht in der Aufgabe z.B. „gutes Führungsverhalten“, hier „Führung“ wählen.",
    "ziel_i": "Nur bei Kaskadenregelung (2 Messgrössen): Auslegung des inneren Hilfsreglers RE_h.\n"
              "Üblich ist „Störung“: der innere Kreis soll Störungen im inneren Teil schnell "
              "wegregeln, bevor sie aussen ankommen.",
    "einschl": "Hat die Strecke zwei Messgrössen (z.B. x_Zuluft und x_Raum), baut das Tool automatisch "
               "eine Kaskade (innerer + äusserer Regler). Häkchen setzen, wenn nur EIN Regler auf die "
               "äussere Grösse gewünscht ist.",
    "ueber": "CHR hat zwei Tabellen:\n• ohne Häkchen: „aperiodisch“ = ohne Überschwingen (langsamer, sicher)\n"
             "• mit Häkchen: „20 % Überschwingen“ = schneller, darf überschwingen.\n"
             "Was verlangt ist, steht meist in der Aufgabe.",
    "opt": "Ohne Häkchen: reine Lehrbuchwerte nach CHR / T-Summen-Regel (so wie in der Musterlösung).\n"
           "Mit Häkchen: Das Tool probiert per Simulation bessere K_PR/T_i (kürzere Ausregelzeit, "
           "Überschwingen begrenzt). Weicht dann von der Lehrbuchlösung ab!",
    "ymin": "Stellbereich der Stellgrösse y (z.B. Ventil 0 … 100 %). Wird für Begrenzung, "
            "Anti-Windup und die Prüfung „Sollwert erreichbar?“ verwendet. Leer = aus dem Namen des "
            "Eingangs erkannt (z.B. „y_0-100%“) oder unbegrenzt.",
    "sollwert": "Sollwert w für die Test-Simulation (Gesamttest). Leer = aus dem Generator der .bsy, "
                "sonst automatisch ein sinnvoller Wert.",
    "sprung": "Wie gross der Stellgrössensprung für die Bestimmung von K_S, Tu, Tg ist. Leer = automatisch "
              "(20 % des Stellbereichs bzw. 1). Bei nichtlinearen Strecken klein wählen.",
    "stoerung": "Grösse des Störsprungs im Test (Störverhalten, Kap. 7). Leer = aus dem Störgenerator der "
                "Datei bzw. automatisch.",
    "innen": "Nur bei Kaskade: welche Messgrösse der INNERE (schnelle) Kreis regelt – Name oder Nummer "
             "des Superblock-Ausgangs. Leer = automatisch (die schnellere Grösse).",
    "kennlinie": "Endwerte aller Ausgänge für y = Stellbereich-Anfang … Ende (11 Punkte), wie BORIS "
                 "„Statische Kennlinie“ (Aufgabe 2.1 Kennlinie). Gerade = linear, gekrümmt = nichtlinear → "
                 "Kennwerte gelten nur am Arbeitspunkt. Wird automatisch gerechnet, wenn die .bsy einen "
                 "Kennlinien-Plot hat oder die Strecke nichtlinear ist. Braucht einen Stellbereich.",
    "verfahren": "Nach welchem Verfahren der Regler eingestellt wird:\n"
                 "• Automatisch: CHR-Tabelle; ist Tg/Tu > 25 (fast kein Verzug, PT1-ähnlich), die T-Summen-Regel\n"
                 "• immer CHR: auch wenn Tg/Tu > 25 – wenn die Aufgabe ausdrücklich „nach CHR“ verlangt "
                 "(z.B. Aufgabe 2.2 DC-Motor)\n"
                 "• immer T-Summen-Regel: K_PR = 0.5/K, T_i = 0.5·T_Σ (PI) bzw. 1/K, 0.66·T_Σ, 0.167·T_Σ (PID)",
    "fest": "Superblock-Eingänge, die während der ganzen Auswertung einen festen Wert haben sollen, "
            "z.B. „Rotor blockiert?=0; Last=2“. Am einfachsten über „🔍 Prüfen + zuordnen“ setzen.",
    "pruefen": "Liest die Datei, ohne auszuwerten, und zeigt mit Ampel:\n"
               "• jeden Block – bekannt/linear (grün), Achtung (gelb), nicht unterstützt (rot)\n"
               "• welche Eingänge Stellgrösse, Störgrösse, Schalter sind und welche Ausgänge innen/aussen\n"
               "• die exakte Übertragungsfunktion und den Streckentyp (integrierend, schwingend, Allpass, "
               "instabil, nichtlinear)\n"
               "Die Zuordnung kannst du dort per Dropdown korrigieren. Wird beim Auswerten auch automatisch "
               "gemacht (Reiter „Datei-Check“).",
    "aussen": "Welche Messgrösse die eigentliche Regelgrösse ist (äusserer Kreis bzw. einziger Regler) – "
              "Name oder Nummer. Leer = automatisch (die langsamere/letzte Grösse).",
    "vs": "Kapitel 6 – Vorsteuerung: Der Sollwert wird über F_VS ≈ 1/F_RS direkt auf die Stellgrösse "
          "gegeben → schnelleres Führungsverhalten. Das Tool berechnet statische (1/K) und dynamische "
          "Vorsteuerung inkl. BORIS-Koeffizienten und vergleicht per Simulation.",
    "sga": "Kapitel 7 – Störgrössenaufschaltung: Eine MESSBARE Störung z wird über F_SGA = 1/F_RS1 vom "
           "Reglerausgang abgezogen, bevor sie die Regelgrösse verfälscht. Das Tool bestimmt F_RS1 selbst, "
           "rechnet statische + dynamische SGA (BORIS-Koeffizienten) und vergleicht Störsprünge.",
    "sinus": "Frequenzgang per Sinus-Anregung: Bode-Diagramm, Ortskurve (Nyquist), Phasen- und "
             "Amplitudenreserve, Sinus-Tests. Dauert deutlich länger.",
    "stoereingang": "Welcher Eingang die messbare Störgrösse z ist (Name oder Nummer, z.B. „2“ oder "
                    "„z_Zuluft“). Leer = Störgenerator aus der .bsy, sonst Eingang 2.",
    "tp_faktor": "Parasitäre Zeitkonstante Tp für dynamische Vorsteuerung/SGA: Tp = kleinste Zeitkonstante "
                 "÷ Faktor. Kurs: 5 … 20 (Standard 10). Grösser = genauer, aber heftigere Stellgrössenspitzen.",
    "tp": "Tp direkt vorgeben (in Sekunden). Überschreibt den Faktor darüber. Leer = Faktor benutzen.",
    "auswerten": "Startet die Auswertung. Ergebnis: Bericht (alle Zahlen für BORIS) + Diagramme als Reiter.",
    "speichern": "Bericht (.txt) und alle Diagramme (.png) neben der ausgewerteten Datei speichern.",
}

RECHNER_ANLEITUNG = """KURZANLEITUNG – Übertragungsfunktions-Rechner
=============================================

1. Glieder eingeben: optional einen Namen (RS1, RS2, Hilfsregler …), Typ wählen, Werte eintragen.
   „+ Glied hinzufügen“ für weitere, „🗑 Entfernen“ in der Zeile löscht ein Glied (oder „− Letztes entfernen“ / „Alle löschen“ unten). Komma oder Punkt sind beide ok.

2. Verschaltung wählen:
     Reihe          Streckenteile hintereinander, z.B. RS1 → RS2          G = G1·G2
     Parallel       gleiche Eingänge, Ausgänge addiert                     G = G1 + G2
     Gegenkopplung  letztes Glied sitzt in der Rückführung                 G = G1/(1 + G1·G2)
     Regelkreis     Regler + Strecke, geschlossen (Führung w → x)          G = G0/(1 + G0)
     eigene Formel  alles andere, z.B. G2/G1 – auch mit deinen Namen:
                    Kaskade: G1 = Hilfsregler (PI), G2 = RS1, G3 = RS2 →
                    Hilfsregler*RS1/(1+Hilfsregler*RS1)*RS2  = Ersatzstrecke für den Hauptregler

3. ▶ Berechnen. Ergebnis:
     G(s) als Polynom und in Produktform  K / ((1 + T1 s)(1 + T2 s) …)
     → genau diese b- und a-Werte in BORIS eintragen:
        Palette „Dynamik“ → „Benutzerdefinierte s-Übertragungsfunktion“
        Zählergrad / Nennergrad, dann b0, b1 … und a0, a1 … (aufsteigend)
     Totzeit kommt als eigener Totzeit-Block dazu.
     Dazu: K bzw. K_I, Pole, Zeitkonstanten, T-Summe, Tu/Tg, Sprungantwort + Bode.

4. Regler auslegen + testen (unterer Balken): Regler und Ziel wählen, Sollwert w, Störort, Δz und
   Zeitpunkt eintragen → CHR-Tabelle (deine Wahl markiert), Reglerwerte für den BORIS-PID-Block,
   Simulation Führung + Störung, – mit Störung – statische/dynamische Störgrössenaufschaltung (b–e),
   immer die statische/dynamische Vorsteuerung (f, g) und das Bode-Diagramm des Regelkreises
   (Durchtrittsfrequenz, Phasenreserve, Amplitudenreserve). Unten „Frequenz ablesen“: ω eingeben →
   Betrag + Phasenverschiebung von G, G0 und G_w genau bei dieser Frequenz.

Beispiel Aufgabe 7.1:  G1 = PT1 (K 2, T 1),  G2 = PT1T2 (K 1, T1 1, T2 10),  Reihe
                       → G = 2 / (1 + 12 s + 21 s² + 10 s³)
                       Regler: PI, Führung, w = 2, Störung „vor G2“, Δz = 1, bei t = 50
                       → K_PR ≈ 1.67, T_i ≈ 16.6 s,  F_SGA statisch 0.5, dynamisch (1 + s)/(2 + 0.2 s)
                         F_VS statisch 0.5, dynamisch (1 + 12 s + 21 s² + 10 s³)/(2 (1 + 0.1 s)³)

Tipp: Mit der Maus über einem Feld verweilen → Erklärung erscheint.
"""

ANLEITUNG = """KURZANLEITUNG – Datei auswerten
==============================

1. Oben eine BORIS-Datei wählen (…), oder die Datei auf die BORIS-Regler.exe ziehen.
     .bsy = ganzes System   .sbl = Superblock (Strecke)   .txt/.csv = Messdaten

2. Reglerentwurf einstellen – meistens reicht:
     • Reglertyp:          PI-Regler
     • Optimieren auf:     das, was in der Aufgabe steht
                           („gutes Führungsverhalten“ → Führung, „Störverhalten“ → Störung)
     • 20 % Überschwingen: nur wenn die Aufgabe das verlangt
   Alle anderen Felder dürfen leer bleiben – das Tool erkennt sie aus der Datei.

3. ▶ Auswerten. Danach erscheinen hier:
     Bericht        alle Zahlen: K_S, Tu, Tg, Regler (K_PR, T_i, T_d), Übertragungsfunktionen,
                    Vorsteuerung, Störgrössenaufschaltung – inkl. Koeffizienten für BORIS
     Identifikation Sprungantwort mit Wendetangente
     Regelkreis     Blockschaltbild mit den Reglerwerten
     Simulation     Führungs- + Störsprung wie in BORIS
     Vorsteuerung / Stoeraufschaltung   Vergleich ohne / statisch / dynamisch

4. „Speichern“ legt Bericht + Bilder neben der Datei ab.

Tipp: Mit der Maus über einer Option verweilen → Erklärung erscheint.
"""



# =============================================================================
class FigurTabs(ttk.Notebook):
    """Notebook, das Text und Matplotlib-Figuren als Reiter anzeigt."""

    def __init__(self, master):
        super().__init__(master)
        self.figs = []

    def leeren(self):
        for t in self.tabs():
            self.forget(t)
        for f in self.figs:
            plt.close(f)
        self.figs = []

    def text_tab(self, titel, inhalt, hilfe=False):
        fr = ttk.Frame(self)
        fr._hilfe = hilfe
        txt = tk.Text(fr, wrap="none", font=MONO, relief="flat", padx=10, pady=8,
                      background="#fcfcfb", foreground="#0b0b0b")
        sy = ttk.Scrollbar(fr, orient="vertical", command=txt.yview)
        sx = ttk.Scrollbar(fr, orient="horizontal", command=txt.xview)
        txt.configure(yscrollcommand=sy.set, xscrollcommand=sx.set)
        txt.grid(row=0, column=0, sticky="nsew")
        sy.grid(row=0, column=1, sticky="ns")
        sx.grid(row=1, column=0, sticky="ew")
        fr.rowconfigure(0, weight=1)
        fr.columnconfigure(0, weight=1)
        txt.insert("1.0", inhalt)
        txt.configure(state="disabled")
        fr._txt = txt
        self.add(fr, text=titel)
        return txt

    def fig_tab(self, titel, fig):
        fr = ttk.Frame(self)
        canvas = FigureCanvasTkAgg(fig, master=fr)
        tb = NavigationToolbar2Tk(canvas, fr, pack_toolbar=False)
        tb.update()
        tb.pack(side="bottom", fill="x")
        canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
        try:
            fig.set_layout_engine("tight")
        except Exception:
            pass
        canvas.draw_idle()
        fr._fig = fig
        self.add(fr, text=titel)
        self.figs.append(fig)


# =============================================================================
# PDF-Export
# =============================================================================
EINST_DATEI = os.path.join(os.path.expanduser("~"), ".boris_regler.json")


def _einst_laden():
    try:
        import json
        with open(EINST_DATEI, encoding="utf-8") as f:
            return json.load(f)
    except Exception:
        return {}


def _einst_speichern(d):
    try:
        import json
        with open(EINST_DATEI, "w", encoding="utf-8") as f:
            json.dump(d, f, ensure_ascii=False, indent=1)
    except Exception:
        pass


def _dateiname(s):
    s = re.sub(r"[\\\\/:*?\"<>|]+", "_", s).strip(" ._")
    return re.sub(r"\s+", "_", s) or "Bericht"


def _sonderordner(art):
    """Echter Desktop-/Dokumente-Ordner (unter Windows auch wenn per OneDrive umgeleitet)."""
    if os.name == "nt":
        try:
            import ctypes
            from ctypes import wintypes
            guid = {"Desktop": "{B4BFCC3A-DB2C-424C-B029-7FE99A87C641}",
                    "Dokumente": "{FDD39AD0-238F-46AF-ADB4-6C85480369C7}"}[art]

            class GUID(ctypes.Structure):
                _fields_ = [("a", wintypes.DWORD), ("b", wintypes.WORD), ("c", wintypes.WORD),
                            ("d", ctypes.c_ubyte * 8)]
            g = GUID()
            ctypes.windll.ole32.CLSIDFromString(ctypes.c_wchar_p(guid), ctypes.byref(g))
            pp = ctypes.c_wchar_p()
            if ctypes.windll.shell32.SHGetKnownFolderPath(ctypes.byref(g), 0, None, ctypes.byref(pp)) == 0:
                pfad = pp.value
                ctypes.windll.ole32.CoTaskMemFree(pp)
                if pfad and os.path.isdir(pfad):
                    return pfad
        except Exception:
            pass
    h = os.path.expanduser("~")
    for n in {"Desktop": ["Desktop", "Schreibtisch"], "Dokumente": ["Documents", "Dokumente"]}[art]:
        for k in (os.path.join(h, n), os.path.join(h, "OneDrive", n)):
            if os.path.isdir(k):
                return k
    return h


class PdfDialog(tk.Toplevel):
    ORTE_DATEI = "Neben der ausgewerteten BORIS-Datei"
    ORT_LETZT = "Zuletzt verwendeter Ordner"
    ORT_STD = "Mein Standard-Ordner"
    ORT_DESK = "Desktop"
    ORT_DOK = "Dokumente"
    ORT_EIGEN = "Anderer Ordner …"

    def __init__(self, master, datei_ordner=None, vorschlag_aufgabe="", mit_aufbau=False):
        super().__init__(master)
        self.title("PDF exportieren")
        self.transient(master.winfo_toplevel())
        self.resizable(False, False)
        self.erg = None
        e = self.e = _einst_laden()
        self.datei_ordner = datei_ordner
        fr = ttk.Frame(self, padding=14)
        fr.pack(fill="both", expand=True)
        self.v_name = tk.StringVar(value=e.get("name", ""))
        self.v_fach = tk.StringVar(value=e.get("fach", ""))
        self.v_aufg = tk.StringVar(value=vorschlag_aufgabe or e.get("aufgabe", ""))
        self.v_datei = tk.StringVar()
        self.v_aufbau = tk.BooleanVar(value=mit_aufbau)
        self.v_hilfe = tk.BooleanVar(value=False)
        zeilen = [("Name", self.v_name, "z.B. Luca Muster"), ("Fach", self.v_fach, "z.B. SYS_RE2"),
                  ("Aufgabe / Titel", self.v_aufg, "z.B. Aufgabe 7.1 – Störgrössenaufschaltung")]
        for i, (lab, v, hint) in enumerate(zeilen):
            ttk.Label(fr, text=lab).grid(row=i, column=0, sticky="w", pady=3, padx=(0, 10))
            en = ttk.Entry(fr, textvariable=v, width=50)
            en.grid(row=i, column=1, columnspan=2, sticky="ew", pady=3)
            tip(hint, en)
            v.trace_add("write", lambda *_: self._vorschlag())
        ttk.Label(fr, text="Dateiname").grid(row=3, column=0, sticky="w", pady=3)
        en = ttk.Entry(fr, textvariable=self.v_datei, width=50)
        en.grid(row=3, column=1, columnspan=2, sticky="ew", pady=3)
        en.bind("<Key>", lambda _e: setattr(self, "_manuell", True))
        tip("Wird aus Fach, Aufgabe und Name vorgeschlagen. Sobald du hier selbst tippst, bleibt dein Name stehen.",
            en)
        self.v_datum = tk.BooleanVar(value=e.get("datum_im_namen", False))
        cb = ttk.Checkbutton(fr, text="Datum vorne an den Dateinamen (2026-11-20_…)", variable=self.v_datum,
                             command=self._vorschlag)
        cb.grid(row=4, column=1, columnspan=2, sticky="w")

        # ---- Speicherort
        lf = ttk.LabelFrame(fr, text="Speicherort", padding=8)
        lf.grid(row=5, column=0, columnspan=3, sticky="ew", pady=(10, 0))
        orte = []
        if datei_ordner:
            orte.append(self.ORTE_DATEI)
        if e.get("standard_ordner"):
            orte.append(self.ORT_STD)
        if e.get("ordner"):
            orte.append(self.ORT_LETZT)
        orte += [self.ORT_DESK, self.ORT_DOK, self.ORT_EIGEN]
        start = e.get("ort_wahl") if e.get("ort_wahl") in orte else orte[0]
        self.v_ortwahl = tk.StringVar(value=start)
        ttk.Label(lf, text="Ablegen in").grid(row=0, column=0, sticky="w", padx=(0, 10))
        self.cb_ort = ttk.Combobox(lf, textvariable=self.v_ortwahl, values=orte, state="readonly", width=36)
        self.cb_ort.grid(row=0, column=1, sticky="w")
        self.cb_ort.bind("<<ComboboxSelected>>", lambda _e: self._ort_gewaehlt(frage=True))
        tip("Wohin das PDF gespeichert wird:\n"
            "• Neben der BORIS-Datei – landet im selben Ordner wie die .sbl/.bsy (nur im Datei-Reiter)\n"
            "• Mein Standard-Ordner – den du unten mit „als Standard merken“ festgelegt hast\n"
            "• Zuletzt verwendet – wo das letzte PDF hinging\n"
            "• Desktop / Dokumente\n"
            "• Anderer Ordner … – Ordner frei auswählen", self.cb_ort)
        self.v_ordner = tk.StringVar()
        ttk.Label(lf, text="Ordner").grid(row=1, column=0, sticky="w", pady=(6, 0))
        of = ttk.Frame(lf)
        of.grid(row=1, column=1, columnspan=2, sticky="ew", pady=(6, 0))
        eo = ttk.Entry(of, textvariable=self.v_ordner, width=44)
        eo.pack(side="left", fill="x", expand=True)
        tip("Kannst du auch direkt eintippen oder einfügen. Gibt es den Ordner nicht, wird er angelegt.", eo)
        ttk.Button(of, text="Durchsuchen …", command=self._durchsuchen).pack(side="left", padx=(4, 0))
        self.v_unter = tk.BooleanVar(value=e.get("unterordner_fach", False))
        self.v_unter_aufg = tk.BooleanVar(value=e.get("unterordner_aufgabe", False))
        ttk.Checkbutton(lf, text="Unterordner für das Fach anlegen  (…\\SYS_RE2\\)", variable=self.v_unter,
                        command=self._vorschlag).grid(row=2, column=1, columnspan=2, sticky="w", pady=(6, 0))
        ttk.Checkbutton(lf, text="Unterordner für die Aufgabe anlegen  (…\\Aufgabe_7.1\\)",
                        variable=self.v_unter_aufg, command=self._vorschlag).grid(row=3, column=1, columnspan=2,
                                                                                    sticky="w")
        self.v_std = tk.BooleanVar(value=False)
        ttk.Checkbutton(lf, text="Diesen Ordner als meinen Standard-Ordner merken", variable=self.v_std).grid(
            row=4, column=1, columnspan=2, sticky="w")
        ttk.Label(lf, text="Danach").grid(row=5, column=0, sticky="w", pady=(6, 0))
        self.v_danach = tk.StringVar(value=e.get("danach", "PDF öffnen"))
        ttk.Combobox(lf, textvariable=self.v_danach, state="readonly", width=20,
                     values=["PDF öffnen", "Ordner öffnen", "nichts"]).grid(row=5, column=1, sticky="w", pady=(6, 0))
        self.v_ziel = tk.StringVar()
        ttk.Label(lf, textvariable=self.v_ziel, foreground="#52514e", font=("Segoe UI", 8), wraplength=470,
                  justify="left").grid(row=6, column=0, columnspan=3, sticky="w", pady=(8, 0))
        lf.columnconfigure(1, weight=1)
        self.v_ordner.trace_add("write", lambda *_: self._ziel_anzeigen())

        r = 6
        if mit_aufbau:
            ttk.Checkbutton(fr, text="Live-Aufbau (Blockschaltbild) auf die erste Seite", variable=self.v_aufbau).grid(
                row=r, column=1, columnspan=2, sticky="w", pady=(8, 0))
            r += 1
        ttk.Checkbutton(fr, text="Anleitung / Protokoll mit ausgeben", variable=self.v_hilfe).grid(
            row=r, column=1, columnspan=2, sticky="w")
        bf = ttk.Frame(fr)
        bf.grid(row=r + 1, column=0, columnspan=3, sticky="e", pady=(14, 0))
        ttk.Button(bf, text="Abbrechen", command=self.destroy).pack(side="right")
        ttk.Button(bf, text="PDF erstellen", style="Accent.TButton", command=self._ok).pack(side="right", padx=(0, 8))
        fr.columnconfigure(1, weight=1)
        self._manuell = False
        self._ort_gewaehlt(frage=False)
        self._vorschlag()
        self.grab_set()

    # -- Ort
    def _ort_gewaehlt(self, frage):
        w = self.v_ortwahl.get()
        e = self.e
        if w == self.ORTE_DATEI:
            o = self.datei_ordner
        elif w == self.ORT_STD:
            o = e.get("standard_ordner")
        elif w == self.ORT_LETZT:
            o = e.get("ordner")
        elif w == self.ORT_DESK:
            o = _sonderordner("Desktop")
        elif w == self.ORT_DOK:
            o = _sonderordner("Dokumente")
        else:
            o = e.get("eigen_ordner") or e.get("ordner") or os.path.expanduser("~")
            if frage:
                p = filedialog.askdirectory(parent=self, title="Ordner für das PDF wählen", initialdir=o,
                                            mustexist=False)
                if p:
                    o = p
        self.v_ordner.set(os.path.normpath(o or os.path.expanduser("~")))

    def _durchsuchen(self):
        p = filedialog.askdirectory(parent=self, title="Ordner für das PDF wählen",
                                    initialdir=self.v_ordner.get() or os.path.expanduser("~"), mustexist=False)
        if p:
            self.v_ortwahl.set(self.ORT_EIGEN)
            self.v_ordner.set(os.path.normpath(p))

    def _zielordner(self):
        o = self.v_ordner.get().strip().strip('"') or os.path.expanduser("~")
        o = os.path.expanduser(o)
        if self.v_unter.get() and self.v_fach.get().strip():
            o = os.path.join(o, _dateiname(self.v_fach.get().strip()))
        if self.v_unter_aufg.get() and self.v_aufg.get().strip():
            o = os.path.join(o, _dateiname(self.v_aufg.get().strip()))
        return os.path.normpath(o)

    def _ziel_anzeigen(self):
        name = self.v_datei.get().strip() or "Bericht.pdf"
        if not name.lower().endswith(".pdf"):
            name += ".pdf"
        self.v_ziel.set("Wird gespeichert als:\n" + os.path.join(self._zielordner(), name))

    def _vorschlag(self):
        if not self._manuell:
            teile = [self.v_fach.get().strip(), self.v_aufg.get().strip(), self.v_name.get().strip()]
            n = _dateiname("_".join(t for t in teile if t))
            if self.v_datum.get():
                import datetime
                n = datetime.date.today().isoformat() + "_" + n
            self.v_datei.set(n + ".pdf")
        self._ziel_anzeigen()

    def _ok(self):
        name = self.v_datei.get().strip() or "Bericht.pdf"
        if not name.lower().endswith(".pdf"):
            name += ".pdf"
        name = _dateiname(name[:-4]) + ".pdf"
        ordner = self._zielordner()
        try:
            os.makedirs(ordner, exist_ok=True)
        except OSError as ex:
            messagebox.showerror(APP_TITEL, f"Ordner kann nicht angelegt werden:\n{ordner}\n\n{ex}", parent=self)
            return
        pfad = os.path.join(ordner, name)
        if os.path.exists(pfad) and not messagebox.askyesno(APP_TITEL, f"{name} existiert dort schon. "
                                                                       "Überschreiben?", parent=self):
            return
        basis = self.v_ordner.get().strip().strip('"')
        e = dict(self.e)
        e.update({"name": self.v_name.get().strip(), "fach": self.v_fach.get().strip(),
                  "aufgabe": self.v_aufg.get().strip(), "ordner": basis, "ort_wahl": self.v_ortwahl.get(),
                  "unterordner_fach": self.v_unter.get(), "unterordner_aufgabe": self.v_unter_aufg.get(),
                  "datum_im_namen": self.v_datum.get(), "danach": self.v_danach.get()})
        if self.v_ortwahl.get() == self.ORT_EIGEN:
            e["eigen_ordner"] = basis
        if self.v_std.get():
            e["standard_ordner"] = basis
            e["ort_wahl"] = self.ORT_STD
        _einst_speichern(e)
        self.erg = {"name": self.v_name.get().strip(), "fach": self.v_fach.get().strip(),
                    "aufgabe": self.v_aufg.get().strip(), "pfad": pfad, "danach": self.v_danach.get(),
                    "aufbau": self.v_aufbau.get(), "hilfe": self.v_hilfe.get()}
        self.destroy()


def canvas_fig(cv):
    """Zeichnet alle Elemente eines Tk-Canvas als Vektorgrafik in eine Matplotlib-Figur (fuer das PDF)."""
    import tkinter.font as tkfont
    from matplotlib.patches import Ellipse, Rectangle, FancyArrowPatch
    from matplotlib.figure import Figure
    cv.update_idletasks()
    bb = cv.bbox("all")
    if not bb:
        return None
    try:
        s = float(cv.tk.call("tk", "scaling"))          # Pixel pro Punkt
    except Exception:
        s = 1.33
    x0, y0, x1, y1 = bb[0] - 6, bb[1] - 6, bb[2] + 6, bb[3] + 6
    fig = Figure(figsize=((x1 - x0) / (72 * s), (y1 - y0) / (72 * s)))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(x0, x1)
    ax.set_ylim(y1, y0)
    ax.axis("off")

    def farbe(c):
        if not c:
            return "none"
        try:
            r, g, b = cv.winfo_rgb(c)
            return (r / 65535, g / 65535, b / 65535)
        except Exception:
            return "black"

    def strich(i):
        d = cv.itemcget(i, "dash")
        if not d:
            return "-"
        try:
            z = [float(v) / s for v in str(d).split()]
            return (0, z if len(z) > 1 else z * 2)
        except Exception:
            return "--"

    txt_liste = []
    anker = {"center": ("center", "center"), "n": ("center", "top"), "s": ("center", "bottom"),
             "e": ("right", "center"), "w": ("left", "center"), "ne": ("right", "top"),
             "nw": ("left", "top"), "se": ("right", "bottom"), "sw": ("left", "bottom")}
    for i in cv.find_all():
        typ = cv.type(i)
        if cv.itemcget(i, "state") == "hidden":
            continue
        k = cv.coords(i)
        if typ == "line":
            lw = float(cv.itemcget(i, "width") or 1) / s
            col = farbe(cv.itemcget(i, "fill"))
            xs, ys = k[0::2], k[1::2]
            ar = cv.itemcget(i, "arrow")
            ax.plot(xs, ys, color=col, lw=lw, linestyle=strich(i), solid_capstyle="butt")
            enden = []
            if ar in ("last", "both"):
                enden.append(((xs[-2], ys[-2]), (xs[-1], ys[-1])))
            if ar in ("first", "both"):
                enden.append(((xs[1], ys[1]), (xs[0], ys[0])))
            for (a, b) in enden:
                ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=9, color=col, lw=0,
                                             shrinkA=0, shrinkB=0))
        elif typ in ("oval", "rectangle"):
            lw = float(cv.itemcget(i, "width") or 1) / s
            fc, ec = farbe(cv.itemcget(i, "fill")), farbe(cv.itemcget(i, "outline"))
            if typ == "oval":
                p = Ellipse(((k[0] + k[2]) / 2, (k[1] + k[3]) / 2), k[2] - k[0], k[3] - k[1])
            else:
                p = Rectangle((k[0], k[1]), k[2] - k[0], k[3] - k[1])
            p.set(facecolor=fc, edgecolor=ec, lw=lw if ec != "none" else 0, linestyle=strich(i))
            ax.add_patch(p)
        elif typ == "text":
            t = cv.itemcget(i, "text")
            if not t:
                continue
            try:
                f = tkfont.Font(font=cv.itemcget(i, "font")).actual()
            except Exception:
                f = {"size": 9, "weight": "normal", "slant": "roman"}
            gr = f.get("size", 9)
            gr = abs(gr) / s if gr < 0 else gr
            ha, va = anker.get(cv.itemcget(i, "anchor"), ("center", "center"))
            tb = cv.bbox(i)
            tkb = tb[2] - tb[0] if tb else None
            try:
                wrap = float(cv.itemcget(i, "width") or 0)
            except Exception:
                wrap = 0
            if wrap > 0:                        # Tk bricht bei 'width' um -> Kastenbreite ist die Grenze
                tkb = max(tkb or 0, wrap)
            txt_liste.append((tkb, gr))
            txt_liste[-1] = (txt_liste[-1], ax.text(k[0], k[1], t, ha=ha, va=va, fontsize=gr, color=farbe(cv.itemcget(i, "fill")),
                    fontweight="bold" if f.get("weight") == "bold" else "normal",
                    fontstyle="italic" if f.get("slant") == "italic" else "normal",
                    multialignment=cv.itemcget(i, "justify") or "center", linespacing=1.15))
    # Schrift so weit verkleinern, dass jeder Text nicht breiter wird als im Tk-Canvas (Windows-Fonts sind
    # schmaler als DejaVu, sonst laufen Texte aus den Kaesten)
    try:
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        FigureCanvasAgg(fig)
        r = fig.canvas.get_renderer()
        px_pro_einheit = fig.get_figwidth() * fig.dpi / (x1 - x0)
        for (tkb, gr), art in txt_liste:
            if not tkb:
                continue
            ist = art.get_window_extent(r).width
            soll = tkb * px_pro_einheit
            if ist > soll > 0:
                art.set_fontsize(gr * soll / ist)
    except Exception:
        pass
    return fig


def pdf_erstellen(info, quelle, teile, aufbau_bild=None, glieder_text=None):
    """teile: Liste (titel, 'text', str) oder (titel, 'fig', Figure). -> Pfad"""
    from matplotlib.backends.backend_pdf import PdfPages
    import datetime
    import io as _io
    import textwrap
    datum = datetime.date.today().strftime("%d.%m.%Y")
    kopf = " · ".join(t for t in (info["fach"], info["aufgabe"]) if t) or "BORIS Regler-Assistent"
    fuss_name = info["name"] or ""
    A4P, A4L = (8.27, 11.69), (11.69, 8.27)
    seite = [0]
    mono = "DejaVu Sans Mono"

    def deko(fig, titel=None):
        seite[0] += 1
        fig.text(0.05, 0.975, kopf, fontsize=8.5, color="#52514e", va="top")
        fig.text(0.95, 0.975, datum, fontsize=8.5, color="#52514e", va="top", ha="right")
        fig.add_artist(matplotlib.lines.Line2D([0.05, 0.95], [0.958, 0.958], color="#c9c8c3", lw=0.8,
                                               transform=fig.transFigure))
        fig.text(0.05, 0.018, fuss_name, fontsize=8, color="#8a8984")
        fig.text(0.95, 0.018, f"Seite {seite[0]}", fontsize=8, color="#8a8984", ha="right")
        fig.text(0.5, 0.018, "erstellt mit BORIS Regler-Assistent", fontsize=7, color="#b5b4af", ha="center")
        if titel:
            fig.text(0.05, 0.94, titel, fontsize=12, fontweight="bold", color="#0b0b0b", va="top")

    with PdfPages(info["pfad"]) as pdf:
        # --- Deckblatt
        fig = plt.figure(figsize=A4P)
        deko(fig)
        fig.text(0.08, 0.86, info["aufgabe"] or "Regelungstechnik", fontsize=22, fontweight="bold", color="#0b0b0b",
                 va="top", wrap=True)
        y = 0.80
        for lab, val in (("Name", info["name"]), ("Fach", info["fach"]), ("Datum", datum), ("Grundlage", quelle)):
            if val:
                fig.text(0.08, y, lab, fontsize=10, color="#8a8984")
                fig.text(0.26, y, val, fontsize=10.5, color="#1d1d1b")
                y -= 0.03
        y -= 0.015
        fig.text(0.08, y, "Inhalt", fontsize=11, fontweight="bold")
        y -= 0.025
        for i, (t, _, _) in enumerate(teile, 1):
            fig.text(0.1, y, f"{i}.  {t}", fontsize=9.5, color="#3a3a38")
            y -= 0.02
        if glieder_text:
            y -= 0.02
            fig.text(0.08, y, "Eingabe", fontsize=11, fontweight="bold")
            y -= 0.012
            fig.text(0.1, y, glieder_text, fontsize=8, family=mono, va="top", color="#1d1d1b")
            y -= 0.016 * (glieder_text.count("\n") + 2)
        if aufbau_bild is not None:
            buf = _io.BytesIO()
            aufbau_bild.savefig(buf, format="png", dpi=300, facecolor="white")
            buf.seek(0)
            aufbau_bild = plt.imread(buf)
            unten = 0.06
            hoehe = max(0.12, y - 0.04 - unten)
            ih, iw = aufbau_bild.shape[0], aufbau_bild.shape[1]
            breite = min(0.84, hoehe * (A4P[1] / A4P[0]) * iw / ih)
            hoehe = breite * (A4P[0] / A4P[1]) * ih / iw
            ax = fig.add_axes([0.08, y - 0.03 - hoehe, breite, hoehe])
            ax.imshow(aufbau_bild)
            ax.axis("off")
            fig.text(0.08, y - 0.015, "Aufbau (Blockschaltbild)", fontsize=11, fontweight="bold")
        pdf.savefig(fig)
        plt.close(fig)
        # --- Teile
        for titel, art, inhalt in teile:
            if art == "text":
                zeilen = []
                for l in inhalt.rstrip().splitlines():
                    if len(l) <= 118:
                        zeilen.append(l)
                    else:
                        einzug = len(l) - len(l.lstrip()) + 4
                        zeilen += textwrap.wrap(l, 118, subsequent_indent=" " * einzug) or [""]
                pro = 82
                for s0 in range(0, max(len(zeilen), 1), pro):
                    fig = plt.figure(figsize=A4P)
                    deko(fig, titel + (" (Fortsetzung)" if s0 else ""))
                    fig.text(0.05, 0.915, "\n".join(zeilen[s0:s0 + pro]), fontsize=7.1, family=mono, va="top",
                             color="#1d1d1b", linespacing=1.18)
                    pdf.savefig(fig)
                    plt.close(fig)
            else:
                buf = _io.BytesIO()
                # Fuer das PDF in fester A4-quer-Groesse rendern (im Programm ist die Figur oft gestaucht)
                alt = inhalt.get_size_inches().copy()
                try:
                    inhalt.set_size_inches(10.6, 6.9, forward=False)
                    try:
                        inhalt.set_layout_engine("tight")
                    except Exception:
                        pass
                    inhalt.savefig(buf, format="png", dpi=200, facecolor=inhalt.get_facecolor())
                finally:
                    inhalt.set_size_inches(*alt, forward=False)
                    try:
                        inhalt.canvas.draw_idle()
                    except Exception:
                        pass
                buf.seek(0)
                img = plt.imread(buf)
                fig = plt.figure(figsize=A4L)
                deko(fig, titel)
                ih, iw = img.shape[0], img.shape[1]
                max_b, max_h = 0.9, 0.84
                b = max_b
                h = b * (A4L[0] / A4L[1]) * ih / iw
                if h > max_h:
                    h = max_h
                    b = h * (A4L[1] / A4L[0]) * iw / ih
                ax = fig.add_axes([(1 - b) / 2, 0.06 + (max_h - h) / 2, b, h])
                ax.imshow(img)
                ax.axis("off")
                pdf.savefig(fig)
                plt.close(fig)
        d = pdf.infodict()
        d["Title"] = info["aufgabe"] or "Regelungstechnik"
        d["Author"] = info["name"]
        d["Subject"] = info["fach"]
    return info["pfad"]


def tabs_teile(tabs, mit_hilfe):
    """Reiter eines FigurTabs in (titel, art, inhalt) umwandeln."""
    teile = []
    for tid in tabs.tabs():
        fr = tabs.nametowidget(tid)
        titel = tabs.tab(tid, "text").strip()
        if getattr(fr, "_hilfe", False) and not mit_hilfe:
            continue
        if getattr(fr, "_fig", None) is not None:
            teile.append((titel, "fig", fr._fig))
        elif getattr(fr, "_txt", None) is not None:
            inhalt = fr._txt.get("1.0", "end").rstrip()
            if inhalt:
                teile.append((titel, "text", inhalt))
    return teile


def pdf_export(master, tabs, ordner, aufgabe, quelle, schema_cv=None, glieder_text=None):
    dlg = PdfDialog(master, ordner, aufgabe, mit_aufbau=schema_cv is not None)
    master.wait_window(dlg)
    if not dlg.erg:
        return
    info = dlg.erg
    teile = tabs_teile(tabs, info["hilfe"])
    if not teile:
        messagebox.showinfo(APP_TITEL, "Noch nichts zum Exportieren – zuerst berechnen/auswerten.")
        return
    master.winfo_toplevel().configure(cursor="watch")
    master.update_idletasks()
    try:
        bild = canvas_fig(schema_cv) if (schema_cv is not None and info["aufbau"]) else None
        pdf_erstellen(info, quelle, teile, bild, glieder_text)
    except PermissionError:
        messagebox.showerror(APP_TITEL, f"Kann {os.path.basename(info['pfad'])} nicht schreiben – "
                                        "ist das PDF noch in einem Viewer geöffnet?")
        return
    except Exception as e:
        traceback.print_exc()
        messagebox.showerror(APP_TITEL, f"PDF-Export fehlgeschlagen:\n{e}")
        return
    finally:
        master.winfo_toplevel().configure(cursor="")
    d = info.get("danach", "PDF öffnen")
    if d == "PDF öffnen":
        _oeffne(info["pfad"])
    elif d == "Ordner öffnen":
        if os.name == "nt":
            import subprocess
            subprocess.Popen(["explorer", "/select,", os.path.normpath(info["pfad"])])
        else:
            _oeffne(os.path.dirname(info["pfad"]))
    try:
        master.winfo_toplevel().status(f"PDF gespeichert: {info['pfad']}")
    except Exception:
        pass


def _ampel_tags(txt):
    """Zeilen mit [ OK ] / [ !! ] / [FEHL] einfaerben."""
    txt.configure(state="normal")
    for tag, mark, fg, bg in (("ok", "[ OK ]", "#0f6b35", None), ("warn", "[ !! ]", "#7a5a00", "#fff8e1"),
                              ("err", "[FEHL]", "#a3221a", "#fdecea")):
        txt.tag_configure(tag, foreground=fg, background=bg or "")
        start = "1.0"
        while True:
            pos = txt.search(mark, start, "end")
            if not pos:
                break
            txt.tag_add(tag, pos, f"{pos} lineend")
            start = f"{pos} lineend"
    txt.configure(state="disabled")


class CheckDialog(tk.Toplevel):
    R_Y, R_Z, R_FEST, R_BLOCK, R_FREI = ("Stellgrösse y", "Störgrösse z (gemessen)", "fest auf Wert …",
                                         "Blockier-Schalter (innen 1, aussen 0)", "frei (bleibt 0)")
    A_X, A_I, A_N = "Regelgrösse x (aussen)", "Hilfsregelgrösse (innen)", "nicht verwenden"

    def __init__(self, tab, c):
        super().__init__(tab)
        self.tab, self.c = tab, c
        self.title(f"Datei-Check – {os.path.basename(c['datei'])}")
        self.transient(tab.winfo_toplevel())
        self.geometry("980x760")
        bg, fg, t = DateiTab.AMPEL_FARBE[c["gesamt"]]
        tk.Label(self, text=t, background=bg, foreground=fg, font=("Segoe UI", 11, "bold"), anchor="w",
                 padx=12, pady=8).pack(fill="x")
        oben = ttk.LabelFrame(self, text="Zuordnung  (so wird ausgewertet – hier korrigieren)", padding=8)
        oben.pack(fill="x", padx=10, pady=(8, 4))
        r = c.get("rollen", {})
        fest_alt = {}
        try:
            fest_alt = br.parse_fest(tab.felder["fest"].get(), c["ein"]) if tab.felder["fest"].get().strip() else {}
        except Exception:
            pass
        z_feld = tab.felder["stoereingang"].get().strip()
        self.ein = []
        ttk.Label(oben, text="Eingänge", font=("Segoe UI", 9, "bold")).grid(row=0, column=0, sticky="w")
        for k, nm in enumerate(c["ein"]):
            ttk.Label(oben, text=f"{k + 1}: {nm}").grid(row=k + 1, column=0, sticky="w", padx=(8, 8))
            if k == 0:
                werte = [self.R_Y]
            else:
                werte = [self.R_Z, self.R_FEST] + ([self.R_BLOCK] if k == r.get("block") else []) + [self.R_FREI]
            if k == 0:
                start = self.R_Y
            elif k in fest_alt:
                start = self.R_FEST
            elif z_feld and _passt(z_feld, nm, k):
                start = self.R_Z
            elif not z_feld and k == r.get("z"):
                start = self.R_Z
            elif k == r.get("block"):
                start = self.R_BLOCK
            else:
                start = self.R_FREI
            v = tk.StringVar(value=start)
            cb = ttk.Combobox(oben, textvariable=v, values=werte, state="readonly", width=34)
            cb.grid(row=k + 1, column=1, sticky="w", pady=1)
            vw = tk.StringVar(value=_fmtz(fest_alt.get(k, 0.0)))
            ew = ttk.Entry(oben, textvariable=vw, width=8)
            ew.grid(row=k + 1, column=2, sticky="w", padx=(6, 0))
            def _sicht(*_a, v=v, ew=ew):
                if v.get() == self.R_FEST:
                    ew.grid()
                else:
                    ew.grid_remove()
            v.trace_add("write", _sicht)
            _sicht()
            self.ein.append((k, nm, v, vw))
        tip("Stellgrösse y = Eingang 1 (dort greift der Regler an).\n"
            "Störgrösse z = messbare Störung für Störgrössenaufschaltung (Kap. 7) und den Störtest.\n"
            "fest auf Wert = Eingang bleibt während der Auswertung konstant (z.B. Schalter, Lastfall).\n"
            "Blockier-Schalter = innerer Kreis wird mit 1 identifiziert (Rotor blockiert), aussen mit 0.\n"
            "frei = Eingang bleibt 0.", oben)
        sp = 4
        ttk.Label(oben, text="Ausgänge", font=("Segoe UI", 9, "bold")).grid(row=0, column=sp, sticky="w",
                                                                             padx=(30, 0))
        innen_f, aussen_f = tab.felder["innen"].get().strip(), tab.felder["aussen"].get().strip()
        self.aus = []
        for j, nm in enumerate(c["aus"]):
            ttk.Label(oben, text=f"{j + 1}: {nm}").grid(row=j + 1, column=sp, sticky="w", padx=(38, 8))
            if aussen_f and _passt(aussen_f, nm, j):
                start = self.A_X
            elif innen_f and _passt(innen_f, nm, j):
                start = self.A_I
            elif not aussen_f and j == r.get("aussen"):
                start = self.A_X
            elif not innen_f and j == r.get("innen") and len(c["aus"]) > 1 and not tab.v_einschl.get():
                start = self.A_I
            else:
                start = self.A_N
            v = tk.StringVar(value=start)
            ttk.Combobox(oben, textvariable=v, values=[self.A_X, self.A_I, self.A_N], state="readonly",
                         width=26).grid(row=j + 1, column=sp + 1, sticky="w", pady=1)
            self.aus.append((j, nm, v))
        self.v_info = tk.StringVar()
        ttk.Label(oben, textvariable=self.v_info, foreground="#a3221a").grid(
            row=max(len(c["ein"]), len(c["aus"])) + 1, column=0, columnspan=6, sticky="w", pady=(6, 0))
        # Bericht
        fr = ttk.Frame(self)
        fr.pack(fill="both", expand=True, padx=10, pady=4)
        txt = tk.Text(fr, wrap="none", font=MONO, relief="flat", padx=10, pady=8, background="#fcfcfb")
        sy = ttk.Scrollbar(fr, orient="vertical", command=txt.yview)
        sx = ttk.Scrollbar(fr, orient="horizontal", command=txt.xview)
        txt.configure(yscrollcommand=sy.set, xscrollcommand=sx.set)
        txt.grid(row=0, column=0, sticky="nsew")
        sy.grid(row=0, column=1, sticky="ns")
        sx.grid(row=1, column=0, sticky="ew")
        fr.rowconfigure(0, weight=1)
        fr.columnconfigure(0, weight=1)
        txt.insert("1.0", br.check_bericht(c))
        _ampel_tags(txt)
        bf = ttk.Frame(self, padding=(10, 4, 10, 10))
        bf.pack(fill="x")
        ttk.Button(bf, text="Schliessen", command=self.destroy).pack(side="right")
        ttk.Button(bf, text="▶  Übernehmen + Auswerten", style="Accent.TButton",
                   command=lambda: self._ok(True)).pack(side="right", padx=(0, 8))
        ttk.Button(bf, text="Übernehmen", command=lambda: self._ok(False)).pack(side="right", padx=(0, 8))
        ttk.Button(bf, text="↻  Mit dieser Zuordnung neu prüfen", command=self._neu).pack(side="left")

    def _sammeln(self):
        z = [nm for k, nm, v, _ in self.ein if v.get() == self.R_Z]
        fest = []
        for k, nm, v, vw in self.ein:
            if v.get() == self.R_FEST:
                w = vw.get().strip().replace(",", ".")
                float(w)
                fest.append(f"{nm}={w}")
        x = [nm for j, nm, v in self.aus if v.get() == self.A_X]
        i = [nm for j, nm, v in self.aus if v.get() == self.A_I]
        if len(x) != 1:
            raise ValueError("Genau EIN Ausgang muss „Regelgrösse x (aussen)“ sein.")
        if len(i) > 1:
            raise ValueError("Höchstens EIN Ausgang kann „Hilfsregelgrösse (innen)“ sein.")
        if len(z) > 1:
            raise ValueError("Höchstens EIN Eingang kann „Störgrösse z“ sein (Kap. 7 arbeitet mit einer Störgrösse).")
        return x[0], (i[0] if i else ""), (z[0] if z else ""), "; ".join(fest)

    def _ok(self, auswerten):
        try:
            x, i, z, fest = self._sammeln()
        except ValueError as e:
            self.v_info.set(str(e) if str(e) else "Wert bei „fest auf Wert“ ist keine Zahl.")
            return
        t = self.tab
        t.felder["aussen"].set(x)
        t.felder["innen"].set(i)
        t.felder["stoereingang"].set(z)
        t.felder["fest"].set(fest)
        t.v_einschl.set(not i)
        if not z and len(self.c["ein"]) > 1:
            t.v_sga.set(False)
        self.destroy()
        t.v_status.set("Zuordnung übernommen: x = " + x + (f", innen = {i}" if i else ", ohne Kaskade")
                       + (f", z = {z}" if z else "") + (f", fest: {fest}" if fest else ""))
        if auswerten:
            t.start()

    def _neu(self):
        try:
            x, i, z, fest = self._sammeln()
        except ValueError as e:
            self.v_info.set(str(e) if str(e) else "Wert bei „fest auf Wert“ ist keine Zahl.")
            return
        t = self.tab
        t.felder["fest"].set(fest)
        t.felder["aussen"].set(x)
        t.felder["innen"].set(i)
        t.felder["stoereingang"].set(z)
        t.v_einschl.set(not i)
        self.destroy()
        t.pruefen()


def _verf_kurz(t):
    return "chr" if "CHR" in t and not t.startswith("Auto") else ("tsumme" if "T-Summen" in t and not t.startswith("Auto")
                                                                   else "auto")


def _passt(feld, name, idx):
    f = feld.strip()
    if f.isdigit():
        return int(f) - 1 == idx
    return f.lower() == name.lower() or (f.lower() in name.lower())


def _fmtz(v):
    return f"{v:g}"


# =============================================================================
class DateiTab(ttk.Frame):
    def __init__(self, master, app):
        super().__init__(master, padding=8)
        self.app = app
        self.q = queue.Queue()
        self.ergebnis = None
        self.laeuft = False
        self._baue()

    # ------------------------------------------------------------------ GUI
    def _baue(self):
        aussen = ttk.Frame(self)
        aussen.pack(side="left", fill="y", padx=(0, 8))
        cv = tk.Canvas(aussen, width=345, highlightthickness=0, borderwidth=0)
        sb = ttk.Scrollbar(aussen, orient="vertical", command=cv.yview)
        cv.configure(yscrollcommand=sb.set)
        cv.pack(side="left", fill="y")
        links = ttk.Frame(cv)
        win = cv.create_window((0, 0), window=links, anchor="nw")

        def _groesse(_e=None):
            cv.configure(scrollregion=cv.bbox("all"), width=links.winfo_reqwidth())
            if links.winfo_reqheight() > cv.winfo_height() > 1:
                sb.pack(side="right", fill="y")
            else:
                sb.pack_forget()
        links.bind("<Configure>", _groesse)
        cv.bind("<Configure>", _groesse)

        def _rad(e):
            if links.winfo_reqheight() > cv.winfo_height():
                cv.yview_scroll(int(-e.delta / 120) if e.delta else (1 if e.num == 5 else -1), "units")
        for w in (cv, links):
            w.bind("<Enter>", lambda e: (cv.bind_all("<MouseWheel>", _rad), cv.bind_all("<Button-4>", _rad),
                                         cv.bind_all("<Button-5>", _rad)))
            w.bind("<Leave>", lambda e: (cv.unbind_all("<MouseWheel>"), cv.unbind_all("<Button-4>"),
                                         cv.unbind_all("<Button-5>")))
        rechts = ttk.Frame(self)
        rechts.pack(side="left", fill="both", expand=True)

        # Datei
        g = ttk.LabelFrame(links, text="1  Datei wählen", padding=8)
        g.pack(fill="x", pady=(0, 6))
        self.v_datei = tk.StringVar()
        self.v_datei.trace_add("write", self._datei_neu)
        e = ttk.Entry(g, textvariable=self.v_datei, width=34)
        e.grid(row=0, column=0, sticky="ew")
        bw = ttk.Button(g, text="…", width=3, command=self.waehle)
        bw.grid(row=0, column=1, padx=(4, 0))
        ttk.Label(g, text=".bsy (System)  ·  .sbl (Superblock)  ·  .txt/.csv (Messdaten)",
                  foreground="#8a8984", font=("Segoe UI", 8)).grid(row=1, column=0, columnspan=2, sticky="w")
        tip(HILFE["datei"], e, bw)
        g.columnconfigure(0, weight=1)

        # Aktionen
        g = ttk.Frame(links)
        g.pack(fill="x", pady=(2, 4))
        self.b_start = ttk.Button(g, text="▶  Auswerten", style="Accent.TButton", command=self.start)
        self.b_start.pack(fill="x")
        tip(HILFE["auswerten"], self.b_start)
        self.b_check = ttk.Button(g, text="🔍  Prüfen + Ein-/Ausgänge zuordnen …", command=self.pruefen)
        self.b_check.pack(fill="x", pady=(6, 0))
        tip(HILFE["pruefen"], self.b_check)
        self.v_ampel = tk.StringVar(value="")
        self.l_ampel = tk.Label(g, textvariable=self.v_ampel, anchor="w", font=("Segoe UI", 9, "bold"),
                                padx=6, pady=3)
        g2 = ttk.Frame(g)
        g2.pack(fill="x", pady=(6, 0))
        self.b_save = ttk.Button(g2, text="Speichern", command=self.speichern, state="disabled")
        self.b_save.pack(side="left", fill="x", expand=True)
        self.b_ordner = ttk.Button(g2, text="Ordner öffnen", command=self.ordner, state="disabled")
        self.b_ordner.pack(side="left", fill="x", expand=True, padx=(6, 0))
        self.b_pdf = ttk.Button(g2, text="PDF", width=6, command=self.pdf, state="disabled")
        self.b_pdf.pack(side="left", padx=(6, 0))
        tip("Exportiert Bericht und alle Diagramme als ein PDF – mit deinem Namen, Fach, Aufgabe, Datum "
            "und Seitenzahlen. Name und Fach werden fürs nächste Mal gemerkt.", self.b_pdf)
        bh = ttk.Button(g2, text="?  Hilfe", width=8, command=self.hilfe)
        bh.pack(side="left", padx=(6, 0))
        tip(HILFE["speichern"], self.b_save)
        self.b_import = ttk.Button(g, text="→  In Rechner übernehmen", command=self.in_rechner, state="disabled")
        self.b_import.pack(fill="x", pady=(6, 0))
        tip("Überträgt die ausgewertete Strecke als Glieder in den Übertragungsfunktions-Rechner:\n"
            "• Strecke exakt aus den Blöcken, an den Messstellen aufgeteilt (RS1, RS2 …), Totzeiten als eigene "
            "Glieder, Störort, Sollwert und Störsprung aus der Datei\n"
            "• bei Kaskade alternativ die Ersatzstrecke für den Hauptregler (innerer Kreis geschlossen)\n"
            "Danach im Rechner direkt Regler auslegen, Kompensation wählen, Bode ansehen. "
            "Begrenzer und Offsets werden nicht übernommen (Rechner ist linear).", self.b_import)
        self.pb = ttk.Progressbar(links, mode="indeterminate")
        self.pb.pack(fill="x", pady=(6, 0))
        self.v_status = tk.StringVar(value="Datei wählen und auswerten.")
        ttk.Label(links, textvariable=self.v_status, wraplength=320, foreground="#52514e").pack(fill="x", pady=(2, 4))

        # Regler
        g = ttk.LabelFrame(links, text="2  Reglerentwurf (CHR / T-Summen-Regel)", padding=8)
        g.pack(fill="x", pady=6)
        self.v_regler = tk.StringVar(value="PI-Regler")
        self.v_ziel = tk.StringVar(value="Automatisch")
        self.v_ziel_i = tk.StringVar(value="Störung ausregeln")
        self._zeile_combo(g, 0, "Reglertyp", self.v_regler, ["PI-Regler", "PID-Regler"], HILFE["regler"])
        self._zeile_combo(g, 1, "Optimieren auf", self.v_ziel,
                          ["Automatisch", "Führung (Sollwert folgen)", "Störung ausregeln"], HILFE["ziel"])
        self._zeile_combo(g, 2, "Hilfsregler (Kaskade)", self.v_ziel_i,
                          ["Störung ausregeln", "Führung (Sollwert folgen)"], HILFE["ziel_i"])
        self.v_einschl = tk.BooleanVar()
        self.v_ueber = tk.BooleanVar()
        self.v_opt = tk.BooleanVar()
        for r, (txt, var, key) in enumerate([
                ("Nur ein Regelkreis (keine Kaskade)", self.v_einschl, "einschl"),
                ("20 % Überschwingen erlauben (schneller)", self.v_ueber, "ueber"),
                ("Werte per Simulation verfeinern", self.v_opt, "opt")], start=3):
            cb = ttk.Checkbutton(g, text=txt, variable=var, command=self._formel_zeigen)
            cb.grid(row=r, column=0, columnspan=2, sticky="w", pady=(6 if r == 3 else 0, 0))
            tip(HILFE[key], cb)
        self.v_formel = tk.StringVar()
        lf = ttk.Label(g, textvariable=self.v_formel, wraplength=310, foreground="#2a78d6",
                       font=("Segoe UI", 8), justify="left")
        lf.grid(row=6, column=0, columnspan=2, sticky="w", pady=(6, 0))
        tip("So rechnet das Tool den Regler aus (Tu, Tg aus der Wendetangente, K = K_S der Strecke). "
            "Ist Tg/Tu > 25 (fast kein Verzug), nimmt es statt CHR die T-Summen-Regel.", lf)
        self.v_verf = tk.StringVar(value="Automatisch (CHR, bei Tg/Tu > 25 T-Summe)")
        self._zeile_combo(g, 7, "Verfahren", self.v_verf, ["Automatisch (CHR, bei Tg/Tu > 25 T-Summe)", "immer CHR", "immer T-Summen-Regel"], HILFE["verfahren"])
        for v in (self.v_regler, self.v_ziel, self.v_ueber):
            v.trace_add("write", lambda *_: self._formel_zeigen())
        self._formel_zeigen()
        g.columnconfigure(1, weight=1)

        # Werte
        g = ttk.LabelFrame(links, text="3  Optionale Werte (leer = automatisch)", padding=8)
        g.pack(fill="x", pady=6)
        self.felder = {}
        for i, (key, lab, hk) in enumerate([("ymin", "Stellbereich von", "ymin"), ("ymax", "Stellbereich bis", "ymin"),
                                            ("sollwert", "Sollwert w (Test)", "sollwert"),
                                            ("sprung", "Sprunghöhe (Ident.)", "sprung"),
                                            ("stoerung", "Störsprung Δz (Test)", "stoerung"),
                                            ("innen", "Messgrösse innen", "innen"),
                                            ("aussen", "Regelgrösse x", "aussen"),
                                            ("fest", "Eingänge fest", "fest")]):
            l = ttk.Label(g, text=lab)
            l.grid(row=i, column=0, sticky="w", pady=1)
            v = tk.StringVar()
            e = ttk.Entry(g, textvariable=v, width=12)
            e.grid(row=i, column=1, sticky="ew", pady=1)
            tip(HILFE[hk], l, e)
            self.felder[key] = v
        g.columnconfigure(1, weight=1)

        # Zusatzanalysen
        g = ttk.LabelFrame(links, text="4  Zusatzanalysen", padding=8)
        g.pack(fill="x", pady=6)
        self.v_vs = tk.BooleanVar(value=True)
        self.v_sga = tk.BooleanVar(value=True)
        self.v_sin = tk.BooleanVar(value=False)
        self.v_kenn = tk.BooleanVar(value=False)
        for r, (txt, var, key) in enumerate([
                ("Statische Kennlinie x(y)", self.v_kenn, "kennlinie"),
                ("Vorsteuerung (Kap. 6)", self.v_vs, "vs"),
                ("Störgrössenaufschaltung (Kap. 7)", self.v_sga, "sga"),
                ("Frequenzgang / Bode / Sinus (langsamer)", self.v_sin, "sinus")]):
            cb = ttk.Checkbutton(g, text=txt, variable=var)
            cb.grid(row=r, column=0, columnspan=2, sticky="w")
            tip(HILFE[key], cb)
        for i, (key, lab, d) in enumerate([("stoereingang", "Störeingang z", ""),
                                           ("tp_faktor", "Tp-Faktor (5…20)", "10"),
                                           ("tp", "Tp fest [s]", "")], start=4):
            l = ttk.Label(g, text=lab)
            l.grid(row=i, column=0, sticky="w", pady=1)
            v = tk.StringVar(value=d)
            e = ttk.Entry(g, textvariable=v, width=12)
            e.grid(row=i, column=1, sticky="ew", pady=1)
            tip(HILFE[key], l, e)
            self.felder[key] = v
        g.columnconfigure(1, weight=1)
        ttk.Label(links, text="ⓘ  Maus über eine Option halten → Erklärung",
                  foreground="#8a8984", font=("Segoe UI", 8)).pack(anchor="w", pady=(2, 8))

        # Ergebnisbereich
        self.tabs = FigurTabs(rechts)
        self.tabs.pack(fill="both", expand=True)
        self.tabs.text_tab("Anleitung", ANLEITUNG, hilfe=True)
        self.log = self.tabs.text_tab("Protokoll", "", hilfe=True)
        self.log.configure(state="normal")

    def _zeile_combo(self, g, r, lab, var, werte, hilfe=""):
        l = ttk.Label(g, text=lab)
        l.grid(row=r, column=0, sticky="w", pady=1)
        cb = ttk.Combobox(g, textvariable=var, values=werte, state="readonly", width=22)
        cb.grid(row=r, column=1, sticky="ew", pady=1, padx=(6, 0))
        if hilfe:
            tip(hilfe, l, cb)

    def _formel_zeigen(self):
        typ = "PID" if "PID" in self.v_regler.get() else "PI"
        z = self.v_ziel.get()
        os20 = 20 if self.v_ueber.get() else 0
        art = " mit 20 % Überschwingen" if os20 else " ohne Überschwingen"

        def zeile(goal):
            f, tn, tv = br.CHR[(goal, os20)][typ]
            s_ = f"K_PR = {f:g}·Tg/(K·Tu)"
            if tn:
                s_ += f",  T_i = {tn[1]:g}·{tn[0]}"
            if tv:
                s_ += f",  T_d = {tv:g}·Tu"
            return s_
        if z.startswith("Führung"):
            t = f"→ CHR Führung{art}:\n   {zeile('fuehr')}"
        elif z.startswith("Störung"):
            t = f"→ CHR Störung{art}:\n   {zeile('stoer')}"
        else:
            t = (f"→ Kaskade: aussen CHR Führung. Einschleifig: mit Störeingang CHR Störung, "
                 f"ohne CHR Führung{art}\n"
                 f"   Führung: {zeile('fuehr')}\n   Störung: {zeile('stoer')}")
        self.v_formel.set(t)

    def hilfe(self):
        self.tabs.select(0)

    # ---------------------------------------------------------------- Logik
    def waehle(self):
        p = filedialog.askopenfilename(
            title="BORIS-Datei oder Messdaten wählen",
            filetypes=[("BORIS / Daten", "*.bsy *.sbl *.SBL *.BSY *.txt *.TXT *.csv *.dat *.tab"),
                       ("Alle Dateien", "*.*")])
        if p:
            self.v_datei.set(p)

    def _datei_neu(self, *_):
        self.check = None
        # dateibezogene Zuordnung zuruecksetzen (sonst passen Namen der alten Datei nicht)
        neu = os.path.abspath(self.v_datei.get().strip().strip('"')) if self.v_datei.get().strip() else ""
        if getattr(self, "_letzte_datei", None) not in (None, neu) and hasattr(self, "felder"):
            for k in ("innen", "aussen", "stoereingang", "fest"):
                if k in self.felder:
                    self.felder[k].set("")
        self._letzte_datei = neu
        try:
            self.l_ampel.pack_forget()
        except Exception:
            pass

    def _args(self):
        a = []
        f = {k: v.get().strip().replace(",", ".") if k not in ("innen", "aussen", "stoereingang", "fest")
             else v.get().strip() for k, v in self.felder.items()}
        for k in ("ymin", "ymax", "sollwert", "sprung", "stoerung", "tp"):
            if f[k]:
                float(f[k])            # prueft Eingabe
                a += [f"--{k}", f[k]]
        if f["tp_faktor"]:
            a += ["--tp-faktor", f["tp_faktor"]]
        for k in ("innen", "aussen", "stoereingang", "fest"):
            if f[k]:
                a += [f"--{k}", f[k]]
        a += ["--regler", "PID" if "PID" in self.v_regler.get() else "PI"]

        def ziel(t):
            return "fuehr" if t.startswith("Führung") else ("stoer" if t.startswith("Störung") else None)
        if ziel(self.v_ziel.get()):
            a += ["--ziel", ziel(self.v_ziel.get())]
        a += ["--ziel-innen", ziel(self.v_ziel_i.get()) or "stoer"]
        a += ["--verfahren", _verf_kurz(self.v_verf.get())]
        if self.v_einschl.get():
            a.append("--einschleifig")
        if self.v_ueber.get():
            a.append("--ueberschwingen")
        if self.v_opt.get():
            a.append("--optimieren")
        if not self.v_vs.get():
            a.append("--keinvs")
        if not self.v_sga.get():
            a.append("--keinsga")
        if not self.v_sin.get():
            a.append("--keinsinus")
        if self.v_kenn.get():
            a.append("--kennlinie")
        a.append("--keinplot")
        return br.build_parser().parse_args(a)

    def start(self):
        if self.laeuft:
            return
        path = self.v_datei.get().strip().strip('"')
        if not path or not os.path.isfile(path):
            messagebox.showwarning(APP_TITEL, "Bitte zuerst eine vorhandene Datei wählen.")
            return
        try:
            args = self._args()
        except (ValueError, SystemExit):
            messagebox.showerror(APP_TITEL, "Ein Zahlenfeld enthält keine gültige Zahl.")
            return
        self.tabs.leeren()
        self.tabs.text_tab("Anleitung", ANLEITUNG, hilfe=True)
        self.log = self.tabs.text_tab("Protokoll", "", hilfe=True)
        self.log.configure(state="normal")
        self.tabs.select(1)
        self.check = None
        self.ergebnis = None
        self.b_save.configure(state="disabled")
        self.b_pdf.configure(state="disabled")
        self.b_ordner.configure(state="disabled")
        self.b_import.configure(state="disabled")
        self.b_start.configure(state="disabled")
        self.laeuft = True
        self.pb.start(12)
        self.v_status.set(f"Rechne {os.path.basename(path)} …")
        threading.Thread(target=self._arbeit, args=(path, args), daemon=True).start()
        self.after(100, self._poll)

    def _arbeit(self, path, args):
        alt = sys.stdout
        sys.stdout = QueueWriter(self.q)
        try:
            if os.path.splitext(path)[1].lower() in (".sbl", ".bsy"):
                try:
                    fest = None
                    if getattr(args, "fest", None):
                        try:
                            nm = br.datei_check(path)["ein"]
                            fest = br.parse_fest(args.fest, nm)
                        except Exception:
                            fest = None
                    self.q.put(("check", br.datei_check(path, args.sprung, fest)))
                except Exception:
                    pass
            res = br.run_file(path, args, plt)
            self.q.put(("ok", res))
        except br.ToolError as e:
            self.q.put(("fehler", str(e)))
        except Exception:
            self.q.put(("fehler", traceback.format_exc()))
        finally:
            sys.stdout = alt

    def _poll(self):
        fertig = None
        try:
            while True:
                art, inhalt = self.q.get_nowait()
                if art == "log":
                    self.log.insert("end", inhalt)
                    self.log.see("end")
                elif art == "check":
                    self.check = inhalt
                    self._ampel_zeigen(inhalt)
                    self._check_tab(inhalt)
                else:
                    fertig = (art, inhalt)
        except queue.Empty:
            pass
        if fertig is None:
            self.after(100, self._poll)
            return
        self.pb.stop()
        self.laeuft = False
        self.b_start.configure(state="normal")
        art, inhalt = fertig
        if art == "fehler":
            self.v_status.set("Fehler - siehe Meldung / Protokoll.")
            self.log.insert("end", "\nFEHLER:\n" + inhalt)
            zusatz = ""
            c = getattr(self, "check", None)
            if c and c.get("gesamt") != br.OK:
                zusatz = "\n\n→ Siehe Reiter „Datei-Check“: dort steht, welcher Block/welche Eigenschaft das Problem ist."
            messagebox.showerror(APP_TITEL, inhalt[-1500:] + zusatz)
            return
        text, figs, base = inhalt
        self.ergebnis = (text, figs, base)
        self.tabs.text_tab("Bericht", text)
        for name, fig in figs:
            self.tabs.fig_tab(name.capitalize(), fig)
        for tid in self.tabs.tabs():
            if self.tabs.tab(tid, "text") == "Bericht":
                self.tabs.select(tid)
        self.b_save.configure(state="normal")
        self.b_pdf.configure(state="normal")
        self.b_import.configure(state="normal" if getattr(br.run_file, "last", None) else "disabled")
        self.v_status.set(f"Fertig: {len(figs)} Diagramme. Speichern legt Bericht + PNGs neben der Datei ab.")
        c = getattr(self, "check", None)
        if c and c.get("gesamt") == br.ROT:
            rot = [f"• {b['name']} ({b['typ']}): {b['info']}" for b in c["bloecke"] if b["ampel"] == br.ROT]
            rot += [f"• {st['name']}: " + "; ".join(st["eig"][:2]) for st in c["strecken"] if st["ampel"] == br.ROT]
            messagebox.showwarning(APP_TITEL, "Der Datei-Check hat Probleme gefunden – die Ergebnisse können "
                                              "falsch sein:\n\n" + "\n".join(rot[:6])
                                   + "\n\nDetails im Reiter „Datei-Check“.")

    def in_rechner(self):
        last = getattr(br.run_file, "last", None)
        if not last:
            return
        P, rep = last
        modus = "exakt"
        if rep.get("casc") and rep.get("ersatz") is not None:
            modus = self._modus_dialog(P, rep)
            if modus is None:
                return
        try:
            imp = br.rechner_import(P, rep, "exakt" if modus == "kaskade" else modus)
        except br.ToolError as e:
            messagebox.showerror(APP_TITEL, str(e))
            return
        if modus == "kaskade":
            if not imp.get("k_innen"):
                messagebox.showwarning(APP_TITEL, "Die Strecke lässt sich nicht exakt an der inneren Messstelle "
                                                  "aufteilen – übernehme sie als Reihe.")
            else:
                imp["art"] = "kaskade"
                imp["notes"].append(f"Kaskade: Messstelle innen nach G{imp['k_innen']} "
                                    f"({P.out_names[rep['ii']]}); Hilfsregler-Ziel wie im Datei-Reiter")
                imp["rziel_i"] = self.v_ziel_i.get()
        ziel = self.v_ziel.get()
        if ziel.startswith("Automatisch"):
            ziel = "Führung (Sollwert folgen)" if modus in ("ersatz", "kaskade") else "Störung ausregeln"
        imp["rtyp"] = self.v_regler.get()
        imp["rziel"] = ziel if not ziel.startswith("Automatisch") else "Führung (Sollwert folgen)"
        self.app.rechner.uebernehmen(imp)
        self.app.nb.select(1)
        messagebox.showinfo(APP_TITEL, "In den Rechner übernommen:\n\n• " + "\n• ".join(imp["notes"])
                            + "\n\nJetzt im Rechner „▶ Regler auslegen + testen“ drücken.")

    def _modus_dialog(self, P, rep):
        dlg = tk.Toplevel(self)
        dlg.title("In Rechner übernehmen")
        dlg.transient(self.winfo_toplevel())
        dlg.grab_set()
        v = tk.StringVar(value="kaskade")
        fr = ttk.Frame(dlg, padding=14)
        fr.pack(fill="both", expand=True)
        ttk.Label(fr, text="Die Strecke ist eine Kaskade. Was soll in den Rechner?",
                  font=("Segoe UI", 10, "bold")).pack(anchor="w", pady=(0, 8))
        ttk.Radiobutton(fr, value="kaskade", variable=v,
                        text=f"Kaskade im Rechner:  RS1 → Messstelle {P.out_names[rep['ii']]} → RS2, "
                             f"Hilfsregler + Hauptregler werden dort ausgelegt").pack(anchor="w")
        ttk.Label(fr, text="     ganze Aufgabe im Rechner: beide Regler, Vergleich mit einschleifig, SGA, Vorsteuerung",
                  foreground="#8a8984").pack(anchor="w", pady=(0, 6))
        ttk.Radiobutton(fr, value="exakt", variable=v,
                        text=f"Strecke exakt aus den Blöcken:  RS1 ({P.in_names[0]} → {P.out_names[rep['ii']]})  →  "
                             f"RS2 (→ {P.out_names[rep['oo']]})").pack(anchor="w")
        ttk.Label(fr, text="     für einen Regler über die ganze Strecke, Störgrössenaufschaltung, Vorsteuerung",
                  foreground="#8a8984").pack(anchor="w", pady=(0, 6))
        ttk.Radiobutton(fr, value="ersatz", variable=v,
                        text=f"Ersatzstrecke für den Hauptregler  (innerer Kreis mit Hilfsregler geschlossen, "
                             f"{rep['ersatz'].model_str()})").pack(anchor="w")
        ttk.Label(fr, text="     für die Auslegung des äusseren Reglers einer Kaskade",
                  foreground="#8a8984").pack(anchor="w")
        erg = {"m": None}
        bf = ttk.Frame(fr)
        bf.pack(fill="x", pady=(12, 0))

        def ok():
            erg["m"] = v.get()
            dlg.destroy()
        ttk.Button(bf, text="Übernehmen", style="Accent.TButton", command=ok).pack(side="right")
        ttk.Button(bf, text="Abbrechen", command=dlg.destroy).pack(side="right", padx=(0, 8))
        dlg.wait_window()
        return erg["m"]

    # ------------------------------------------------------------ Datei-Check
    AMPEL_FARBE = {"ok": ("#e3f4e8", "#0f6b35", "🟢  Datei-Check: alles im grünen Bereich"),
                   "warn": ("#fff4d6", "#7a5a00", "🟡  Datei-Check: auswertbar, Hinweise beachten"),
                   "err": ("#fde4e2", "#a3221a", "🔴  Datei-Check: Problem gefunden – Details ansehen")}

    def _ampel_zeigen(self, c):
        bg, fg, t = self.AMPEL_FARBE[c["gesamt"]]
        self.v_ampel.set(t)
        self.l_ampel.configure(background=bg, foreground=fg, cursor="hand2")
        self.l_ampel.pack(fill="x", pady=(6, 0))
        self.l_ampel.bind("<Button-1>", lambda e: self.pruefen(c))

    def _check_tab(self, c):
        txt = self.tabs.text_tab("Datei-Check", br.check_bericht(c))
        _ampel_tags(txt)

    def pruefen(self, c=None):
        path = self.v_datei.get().strip().strip('"')
        if not path or not os.path.isfile(path):
            messagebox.showwarning(APP_TITEL, "Bitte zuerst eine vorhandene Datei wählen.")
            return
        if os.path.splitext(path)[1].lower() not in (".sbl", ".bsy"):
            messagebox.showinfo(APP_TITEL, "Der Datei-Check geht nur für BORIS-Dateien (.sbl / .bsy).")
            return
        if c is None or c.get("datei") != os.path.abspath(path):
            self.winfo_toplevel().configure(cursor="watch")
            self.update_idletasks()
            try:
                fest = None
                if self.felder["fest"].get().strip():
                    try:
                        fest = br.parse_fest(self.felder["fest"].get(), br.datei_check(path)["ein"])
                    except Exception:
                        fest = None
                sp = self.felder["sprung"].get().strip().replace(",", ".")
                c = br.datei_check(path, float(sp) if sp else None, fest)
            except Exception as e:
                messagebox.showerror(APP_TITEL, f"Datei-Check fehlgeschlagen:\n{e}")
                return
            finally:
                self.winfo_toplevel().configure(cursor="")
        self.check = c
        self._ampel_zeigen(c)
        CheckDialog(self, c)

    def speichern(self):
        if not self.ergebnis:
            return
        text, figs, base = self.ergebnis
        try:
            n = br.save_results(text, figs, base)
        except OSError as e:
            messagebox.showerror(APP_TITEL, f"Speichern fehlgeschlagen:\n{e}")
            return
        self.b_ordner.configure(state="normal")
        self.v_status.set(f"Gespeichert: {os.path.basename(base)}_bericht.txt + {n} Bilder in\n{os.path.dirname(base)}")

    def pdf(self):
        if not self.ergebnis:
            return
        base = self.ergebnis[2]
        pfad = self.v_datei.get().strip().strip('"')
        quelle = os.path.basename(pfad) if pfad else os.path.basename(base)
        pdf_export(self, self.tabs, os.path.dirname(base) or os.getcwd(),
                   os.path.splitext(quelle)[0].replace("_", " "), quelle)

    def ordner(self):
        if self.ergebnis:
            _oeffne(os.path.dirname(self.ergebnis[2]))


# =============================================================================
class GliedZeile:
    def __init__(self, tab, nr):
        self.tab = tab
        self.fr = ttk.Frame(tab.liste, padding=(0, 3))
        self.fr.pack(fill="x")
        self.v_typ = tk.StringVar(value="PT1")
        self.lab = ttk.Label(self.fr, text=f"G{nr}", width=4, font=("Segoe UI", 10, "bold"))
        self.lab.pack(side="left")
        self.v_name = tk.StringVar()
        self.v_name.trace_add("write", lambda *_: (tab._orte() if hasattr(tab, "cb_ort") else None,
                                                    tab.schema_spaeter()))
        en = ttk.Entry(self.fr, textvariable=self.v_name, width=12)
        en.pack(side="left", padx=(0, 6))
        tip("Eigener Name für dieses Glied (optional), z.B. RS1, RS2, Hilfsregler, Stellglied.\n"
            "Erscheint im Bericht und bei „Störung greift ein“. In der eigenen Formel darfst du den Namen "
            "statt G1, G2 … schreiben, z.B.  Hilfsregler*RS1/(1+Hilfsregler*RS1)*RS2.\n"
            "Erlaubt: Buchstaben, Ziffern, _ (nicht mit Ziffer beginnen).", en)
        cb = ttk.Combobox(self.fr, textvariable=self.v_typ, state="readonly", width=7,
                          values=[k for k, _, _ in br.GLIED_TYPEN])
        cb.pack(side="left", padx=(0, 6))
        cb.bind("<<ComboboxSelected>>", lambda e: self.felder_bauen())
        Tooltip(cb, lambda: "Gliedtyp: " + br.GLIED_INFO[self.v_typ.get()][0])
        bx = ttk.Button(self.fr, text="🗑 Entfernen", width=11, command=self.loeschen)
        bx.pack(side="left", padx=(0, 8))
        tip("Dieses Glied löschen. Die anderen werden neu nummeriert (G1, G2 …).", bx)
        self.pfr = ttk.Frame(self.fr)
        self.pfr.pack(side="left", fill="x", expand=True)
        self.werte = {}
        self.alt = {}
        self.felder_bauen()

    def felder_bauen(self):
        for w in self.pfr.winfo_children():
            w.destroy()
        self.werte, self.alt = {}, {}
        typ = self.v_typ.get()
        if typ == "UFKT":
            for key, lab, d in (("B", "b0, b1, …", "1"), ("A", "a0, a1, …", "1, 1")):
                l = ttk.Label(self.pfr, text=lab)
                l.pack(side="left")
                v = tk.StringVar(value=d)
                e = ttk.Entry(self.pfr, textvariable=v, width=14)
                e.pack(side="left", padx=(2, 8))
                tip(PARAM_HILFE[key], l, e)
                self.werte[key] = v
        else:
            for name, _, d in br.GLIED_INFO[typ][1]:
                if (typ, name) in ALTERNATIV:
                    opts, _ = ALTERNATIV[(typ, name)]
                    va = tk.StringVar(value=opts[0])
                    l = ttk.Combobox(self.pfr, textvariable=va, values=opts, state="readonly", width=7)
                    l.pack(side="left")
                    self.alt[name] = va
                else:
                    l = ttk.Label(self.pfr, text=PARAM_LABEL.get(name, name))
                    l.pack(side="left")
                v = tk.StringVar(value=str(d))
                e = ttk.Entry(self.pfr, textvariable=v, width=7)
                e.pack(side="left", padx=(2, 8))
                tip(PARAM_HILFE.get(name, ""), l, e)
                self.werte[name] = v
        self.tab.beschreibung_zeigen(typ)
        for v in list(self.werte.values()) + list(self.alt.values()):
            v.trace_add("write", lambda *_: self.tab._geaendert())
        self.tab._geaendert()

    def loeschen(self, frage=True):
        if len(self.tab.zeilen) <= 1:
            # das letzte Glied nicht wegwerfen, sondern auf Standard zuruecksetzen
            self.v_name.set("")
            self.v_typ.set("PT1")
            self.felder_bauen()
            self.tab._geaendert()
            self.tab.schema_spaeter()
            return
        self.fr.destroy()
        self.tab.zeilen.remove(self)
        self.tab.nummerieren()
        self.tab._orte()
        self.tab._geaendert()
        self.tab.schema_spaeter()

    def name(self):
        return self.v_name.get().strip()

    def text(self):
        typ = self.v_typ.get()
        if typ == "UFKT":
            def liste(s):
                # Trenner: Leerzeichen oder ';'  ->  Komma ist dann Dezimalkomma ("0,5 1,2").
                # Nur Kommas ohne Leerzeichen ("1,11,10") -> Komma ist Trenner.
                s = s.strip()
                if ";" in s or " " in s:
                    teile = [x.strip().replace(",", ".") for x in s.replace(";", " ").split()]
                else:
                    teile = [x.strip() for x in s.split(",")]
                teile = [x.rstrip(".") for x in teile if x.strip(".")]
                for x in teile:
                    float(x)
                return ",".join(teile)
            return f"UFKT b={liste(self.werte['B'].get())} a={liste(self.werte['A'].get())}"
        teile = [typ]
        for name, v in self.werte.items():
            val = v.get().strip().replace(",", ".")
            if not val:
                raise ValueError(f"{PARAM_LABEL.get(name, name)} fehlt")
            float(val)
            if name in self.alt and self.alt[name].get() != ALTERNATIV[(typ, name)][0][0]:
                teile.append(f"{ALTERNATIV[(typ, name)][1]}={val}")
            else:
                teile.append(f"{name}={val}")
        return " ".join(teile)


# =============================================================================
class Schema(ttk.Frame):
    """Live-Blockschaltbild des Rechners (zeichnet bei jeder Eingabe neu)."""
    BW, BH = 126, 64          # Blockgroesse
    GAP = 46                  # Abstand zwischen Elementen
    R = 11                    # Radius Summierstelle
    F_STRECKE = "#f1f0ec"
    F_REGLER = "#dce9f8"
    C_LINIE = "#3a3a38"
    C_Z = "#eb6834"
    C_SGA = "#1baf7a"
    C_VS = "#8a5cc7"

    def __init__(self, master, tab):
        super().__init__(master)
        self.tab = tab
        kopf = ttk.Frame(self)
        kopf.pack(fill="x")
        ttk.Label(kopf, text="Aufbau (live)", font=("Segoe UI", 10, "bold")).pack(side="left", padx=(2, 10))
        self.v_kreis = tk.BooleanVar(value=True)
        self.v_aufsch = tk.BooleanVar(value=True)
        c1 = ttk.Checkbutton(kopf, text="Regelkreis zeigen", variable=self.v_kreis, command=self.neu)
        c1.pack(side="left")
        c2 = ttk.Checkbutton(kopf, text="Kompensation zeigen", variable=self.v_aufsch, command=self.neu)
        c2.pack(side="left", padx=(8, 0))
        tip("Zeichnet den geschlossenen Regelkreis mit dem Regler aus „Regler auslegen + testen“ "
            "(Vergleicher, Rückführung, Störung z an der gewählten Stelle). Ohne Häkchen: nur die Strecke.", c1)
        tip("Zeigt die Vorsteuerung (w → F_VS → +) und die Störgrössenaufschaltung (z → F_SGA → −).\n"
            "Farbig mit durchgezogener Linie = im Gesamttest eingeschaltet (Auswahl „Kompensation“), "
            "grau gepunktet = aus.", c2)
        fr = ttk.Frame(self)
        fr.pack(fill="both", expand=True)
        self.cv = tk.Canvas(fr, background="#fcfcfb", highlightthickness=1, highlightbackground="#e6e5e1")
        sx = ttk.Scrollbar(fr, orient="horizontal", command=self.cv.xview)
        sy = ttk.Scrollbar(fr, orient="vertical", command=self.cv.yview)
        self.cv.configure(xscrollcommand=sx.set, yscrollcommand=sy.set)
        self.cv.grid(row=0, column=0, sticky="nsew")
        sy.grid(row=0, column=1, sticky="ns")
        sx.grid(row=1, column=0, sticky="ew")
        fr.rowconfigure(0, weight=1)
        fr.columnconfigure(0, weight=1)
        self.cv.bind("<Configure>", lambda e: self.neu())
        self._job = None

    # ------------------------------------------------------------ Grundformen
    def _box(self, x, y, titel, zeilen, fill=None, dash=None, farbe=None, breite=None):
        bw = breite or self.BW
        c = self.cv
        c.create_rectangle(x, y - self.BH / 2, x + bw, y + self.BH / 2, fill=fill or self.F_STRECKE,
                           outline=farbe or "#8a8984", width=1.4, dash=dash)
        c.create_text(x + bw / 2, y - self.BH / 2 + 12, text=titel, font=("Segoe UI", 9, "bold"),
                      fill=farbe or "#0b0b0b", width=bw - 8)
        c.create_text(x + bw / 2, y + 8, text="\n".join(zeilen), font=("Segoe UI", 8),
                      fill="#52514e", width=bw - 8, justify="center")
        return x + bw

    def _pfeil(self, x1, y1, x2, y2, farbe=None, dash=None, text=None, tdy=-9):
        self.cv.create_line(x1, y1, x2, y2, arrow="last", fill=farbe or self.C_LINIE, width=1.4,
                            dash=dash, arrowshape=(9, 10, 4))
        if text:
            self.cv.create_text((x1 + x2) / 2, min(y1, y2) + tdy, text=text, font=("Segoe UI", 8, "italic"),
                                fill=farbe or "#52514e")

    def _linie(self, pts, farbe=None, dash=None, pfeil=True):
        self.cv.create_line(*pts, arrow="last" if pfeil else "none", fill=farbe or self.C_LINIE, width=1.4,
                            dash=dash, arrowshape=(9, 10, 4))

    def _summe(self, x, y, zeichen):
        """Summierstelle mit Mittelpunkt (x+R, y). zeichen: dict seite->'+'/'-'."""
        r = self.R
        self.cv.create_oval(x, y - r, x + 2 * r, y + r, outline=self.C_LINIE, width=1.4, fill="#ffffff")
        pos = {"links": (x - 7, y - 9), "oben": (x + r + 9, y - r - 6), "unten": (x + r + 9, y + r + 7)}
        for seite, z in zeichen.items():
            px, py = pos[seite]
            self.cv.create_text(px, py, text=z, font=("Segoe UI", 10, "bold"),
                                fill="#c0392b" if z == "−" else "#1d1d1b")
        return x + 2 * r

    def _text(self, x, y, t, farbe=None, anchor="center", bold=False, size=9):
        self.cv.create_text(x, y, text=t, anchor=anchor, fill=farbe or "#0b0b0b",
                            font=("Segoe UI", size, "bold" if bold else "normal"))

    # ------------------------------------------------------------ Bausteine
    def _kette(self, x, y, glieder, z_vor=None, z_label="z"):
        """Glieder in Reihe ab x (Eingangspfeil schon da). z_vor = Index, VOR dem z eingreift
        (len = am Ausgang). -> (x_ende, x_z_summe_mitte oder None)"""
        xz = None
        for i, g in enumerate(glieder):
            if z_vor == i:
                xs = x
                x = self._summe(x, y, {"links": "+", "oben": "+"})
                xz = xs + self.R
                self._pfeil(x, y, x + self.GAP * 0.6, y)
                x += self.GAP * 0.6
            x = self._box(x, y, g["titel"], g["zeilen"])
            if i < len(glieder) - 1 or z_vor == len(glieder):
                self._pfeil(x, y, x + self.GAP, y)
                x += self.GAP
        if z_vor is not None and z_vor >= len(glieder):
            xs = x
            x = self._summe(x, y, {"links": "+", "oben": "+"})
            xz = xs + self.R
        if xz is not None:
            self._pfeil(xz, y - 58, xz, y - self.R, farbe=self.C_Z)
            if getattr(self, "_zlabel", "z"):
                self._text(xz, y - 66, z_label, farbe=self.C_Z, bold=True)
        return x, xz

    def _struktur(self, x, y, info, z_vor=None):
        """Strecke gemaess Verschaltung zeichnen, Eingang bei x. -> (x_ende, y_unten, xz)"""
        gl, art = info["glieder"], info["art"]
        n = len(gl)
        if art in ("reihe", "kaskade") or n == 1:
            xe, xz = self._kette(x, y, gl, z_vor)
            return xe, y + self.BH / 2, xz
        if art == "parallel":
            dy = self.BH + 22
            y0 = y - (n - 1) * dy / 2
            xk = x + 18
            self.cv.create_oval(x + 15, y - 3, x + 21, y + 3, fill=self.C_LINIE, outline="")
            for i, g in enumerate(gl):
                yi = y0 + i * dy
                self._linie([xk, y, xk, yi, xk + 26, yi])
                xe = self._box(xk + 26, yi, g["titel"], g["zeilen"])
            xs = xe + 30
            for i in range(n):
                yi = y0 + i * dy
                self._linie([xe, yi, xs + self.R, yi, xs + self.R, y + (-self.R if yi < y else self.R)] if abs(yi - y) > 1
                            else [xe, yi, xs, yi])
            zeichen = {"links": "+"}
            if n > 1:
                zeichen.update({"oben": "+", "unten": "+"})
            xe = self._summe(xs, y, zeichen)
            return xe, y0 + (n - 1) * dy + self.BH / 2, None
        if art in ("gegen", "kreis"):
            xs = x
            x = self._summe(x, y, {"links": "+", "unten": "−"})
            self._pfeil(x, y, x + self.GAP * 0.6, y)
            vor = gl[:-1] if art == "gegen" else gl
            xe, _ = self._kette(x + self.GAP * 0.6, y, vor)
            xo = xe + 34
            self._linie([xe, y, xo, y], pfeil=False)
            self.cv.create_oval(xo - 3, y - 3, xo + 3, y + 3, fill=self.C_LINIE, outline="")
            yr = y + self.BH / 2 + 46
            if art == "gegen":
                g = gl[-1]
                xm = (xs + xo) / 2 - self.BW / 2
                self._linie([xo, y, xo, yr, xm + self.BW, yr])
                self._box(xm, yr, g["titel"] + "  (Rückführung)", g["zeilen"])
                self._linie([xm, yr, xs + self.R, yr, xs + self.R, y + self.R])
                yu = yr + self.BH / 2
            else:
                self._linie([xo, y, xo, yr, xs + self.R, yr, xs + self.R, y + self.R])
                self._text((xs + xo) / 2, yr + 10, "Rückführung = 1  (Regler muss als Glied drin sein)",
                           farbe="#8a8984", size=8)
                yu = yr + 16
            return xo, yu, None
        # eigene Formel
        f = info["formel_anzeige"]
        xe = self._box(x, y, "G =", [f], breite=max(self.BW, 7 * len(f) + 20), farbe="#2a78d6")
        yl = y + self.BH / 2 + 26
        self._text(x, yl, "mit:", anchor="w", farbe="#52514e", size=8)
        xx = x
        for g in gl:
            xx = self._box(xx, yl + 14 + self.BH / 2, g["titel"], g["zeilen"]) + 14
        return xe, yl + 14 + self.BH, None

    # ------------------------------------------------------------ Kaskade
    def _kaskade(self, info):
        c = self.cv
        gl, n, k, kz = info["glieder"], len(info["glieder"]), info["k"], info["kz"]
        if not 1 <= k < n:
            self._text(20, 30, "Kaskade: mindestens 2 Glieder und „Messstelle innen“ zwischen zwei Gliedern wählen.",
                       anchor="w", farbe="#c0392b")
            return
        aufsch = self.v_aufsch.get()
        ks, kv = info["komp"]["sga"], info["komp"]["vs"]
        sga_at = None
        if kz is not None:
            sga_at = "u" if kz <= k else "w"
        y = 170
        x = 20
        self._text(x, y - 9, "w", bold=True)
        if info["w"]:
            self._text(x, y + 10, f"= {info['w']}", farbe="#52514e", size=8)
        self._pfeil(x + 8, y, x + 40, y)
        xso = x + 40
        x = self._summe(xso, y, {"links": "+", "unten": "−"})
        self._pfeil(x, y, x + 24, y, text="e")
        x += 24
        x = self._box(x, y, info["regler"]["titel"], info["regler"]["zeilen"], fill=self.F_REGLER, farbe="#2a78d6")
        xsw = None
        if aufsch:
            self._pfeil(x, y, x + 30, y)
            xsw = x + 30
            x = self._summe(xsw, y, {"links": "+", "unten": "+", "oben": "−" if sga_at == "w" else "+"})
        self._pfeil(x, y, x + 34, y, text="w_h")
        x += 34
        xsi = x
        x = self._summe(xsi, y, {"links": "+", "unten": "−"})
        self._pfeil(x, y, x + 24, y, text="e_h")
        x += 24
        x = self._box(x, y, info["regler_i"]["titel"], info["regler_i"]["zeilen"], fill="#e3f1fb", farbe="#2a78d6")
        xsu = None
        if aufsch and sga_at == "u":
            self._pfeil(x, y, x + 30, y)
            xsu = x + 30
            x = self._summe(xsu, y, {"links": "+", "oben": "−"})
        self._pfeil(x, y, x + 32, y, text="y")
        x += 32
        self._zlabel = "" if (aufsch and kz is not None) else "z"
        innen = gl[:k]
        z_in = kz if (kz is not None and kz <= k) else None
        xe, xz1 = self._kette(x, y, innen, z_in)
        # Messstelle x_i
        xi = xe + 26
        self._linie([xe, y, xi, y], pfeil=False)
        c.create_oval(xi - 4, y - 4, xi + 4, y + 4, fill="#2a78d6", outline="")
        self._text(xi, y - 16, "x_i", farbe="#2a78d6", bold=True, size=9)
        self._pfeil(xi, y, xi + 30, y)
        z_out = (kz - k) if (kz is not None and kz > k) else None
        xe2, xz2 = self._kette(xi + 30, y, gl[k:], z_out)
        self._zlabel = "z"
        xz = xz1 if xz1 is not None else xz2
        xo = xe2 + 36
        self._linie([xe2, y, xo + 22, y])
        self._text(xo + 30, y, "x", bold=True, anchor="w")
        c.create_oval(xo - 3, y - 3, xo + 3, y + 3, fill=self.C_LINIE, outline="")
        # Rueckfuehrungen
        yi = y + self.BH / 2 + 26
        self._linie([xi, y, xi, yi, xsi + self.R, yi, xsi + self.R, y + self.R], farbe="#2a78d6")
        self._text((xi + xsi) / 2, yi + 10, "innerer Kreis (Hilfsregelgrösse x_i)", farbe="#2a78d6", size=8)
        yo = yi + 34
        self._linie([xo, y, xo, yo, xso + self.R, yo, xso + self.R, y + self.R])
        self._text((xo + xso) / 2, yo + 10, "äusserer Kreis (Regelgrösse x)", farbe="#52514e", size=8)
        yu = yo + 16
        if aufsch:
            # SGA
            if kz is not None:
                an = ks["mode"] != "aus"
                col = self.C_SGA if an else "#b5b4af"
                st = None if an else (2, 4)
                xm = (xsu if sga_at == "u" else xsw) + self.R
                ya = y - self.BH / 2 - 62
                yt = ya - 30
                if xz is not None:
                    self._linie([xz, y - 58, xz, yt], pfeil=False, farbe=self.C_Z)
                    self._text(xz, yt - 10, "z (gemessen)", farbe=self.C_Z, bold=True, size=8)
                    c.create_oval(xz - 3, yt - 3, xz + 3, yt + 3, fill=self.C_Z, outline="")
                    self._linie([xz, yt, xm, yt, xm, ya + 14 - self.BH / 2], farbe=col, dash=st)
                self._box(xm - 46, ya + 14, "F_SGA", ks["zeilen"] + (["→ y" if sga_at == "u" else "→ w_h"]),
                          dash=st, farbe=col, breite=92, fill="#e8f7f0" if an else "#f6f6f4")
                self._linie([xm, ya + 14 + self.BH / 2, xm, y - self.R], farbe=col, dash=st)
            elif ks["mode"] != "aus":
                self._text(xsw + 30, y - self.BH / 2 - 40, "SGA gewählt, aber keine Störung – Störort wählen",
                           anchor="w", farbe="#c0392b", size=8, bold=True)
            # VS auf w_h
            an = kv["mode"] != "aus"
            col = self.C_VS if an else "#b5b4af"
            st = None if an else (2, 4)
            yv = yu + 50
            x0 = 34
            c.create_oval(x0 - 3, y - 3, x0 + 3, y + 3, fill=col, outline="")
            self._linie([x0, y, x0, yv, xsw - 72, yv], farbe=col, dash=st)
            self._box(xsw - 72, yv, "F_VS", kv["zeilen"] + ["→ w_h"], dash=st, farbe=col, breite=92,
                      fill="#f1eaf9" if an else "#f6f6f4")
            self._linie([xsw + 20, yv, xsw + self.R, yv, xsw + self.R, y + self.R], farbe=col, dash=st)
        bb = c.bbox("all")
        if bb:
            c.configure(scrollregion=(min(0, bb[0] - 10), min(0, bb[1] - 10), bb[2] + 20, bb[3] + 20))

    # ------------------------------------------------------------ Zeichnen
    def neu(self):
        if self._job:
            self.after_cancel(self._job)
        self._job = self.after(120, self._zeichnen)

    def _zeichnen(self):
        self._job = None
        breite = max(self.cv.winfo_width(), 200)
        for bw, gap, bh in ((126, 46, 64), (112, 32, 66), (100, 24, 70)):
            self.BW, self.GAP, self.BH = bw, gap, bh
            self._zeichnen_einmal()
            bb = self.cv.bbox("all")
            if not bb or bb[2] - min(0, bb[0]) <= breite - 6:
                break

    def _zeichnen_einmal(self):
        c = self.cv
        c.delete("all")
        try:
            info = self.tab.schema_info()
        except Exception as e:
            self._text(20, 30, f"(Aufbau nicht darstellbar: {e})", anchor="w", farbe="#c0392b")
            return
        if not info["glieder"]:
            self._text(20, 30, "Noch keine Glieder.", anchor="w", farbe="#8a8984")
            return
        y = 150
        x = 20
        kz = info["kz"]
        reihe = info["art"] in ("reihe", "kaskade") or len(info["glieder"]) == 1
        if self.v_kreis.get() and info["art"] == "kaskade":
            self._kaskade(info)
            return
        if self.v_kreis.get():
            r = info["regler"]
            self._text(x, y - 9, "w", bold=True)
            if info["w"]:
                self._text(x, y + 10, f"= {info['w']}", farbe="#52514e", size=8)
            vfi = info["komp"].get("vf") or {}
            if vfi.get("mode", "aus") != "aus":
                self._pfeil(x + 8, y, x + 40, y)
                xb = self._box(x + 40, y, "F_VF", vfi["zeilen"], farbe="#b7791f", breite=110, fill="#fff4e0")
                self._pfeil(xb, y, xb + 40, y, text="w_VF", tdy=-12)
                xv = xb + 40
            else:
                self._pfeil(x + 8, y, x + 44, y)
                xv = x + 44
            x = self._summe(xv, y, {"links": "+", "unten": "−"})
            self._pfeil(x, y, x + 30, y, text="e")
            x += 30
            x = self._box(x, y, r["titel"], r["zeilen"], fill=self.F_REGLER, farbe="#2a78d6")
            aufsch = self.v_aufsch.get()
            sga = aufsch and kz is not None
            if aufsch:
                self._pfeil(x, y, x + 44, y, text="y_RE", tdy=-12)
                xs2 = x + 44
                x = self._summe(xs2, y, {"links": "+", "oben": "+" if not sga else "−", "unten": "+"})
                self._pfeil(x, y, x + 34, y, text="y")
                x += 34
            else:
                self._pfeil(x, y, x + 40, y, text="y")
                x += 40
            x_strecke = x
            if reihe:
                self._zlabel = "" if (aufsch and kz is not None) else "z"
                xe, _, xz = self._struktur(x, y, info, z_vor=kz)
                self._zlabel = "z"
                y_unten = y + self.BH / 2
            else:
                xe = self._box(x, y, "Strecke G", [info["formel_anzeige"] if info["art"] == "formel"
                                                     else info["art_text"]], breite=150)
                xz = None
                y_unten = y + self.BH / 2
            # Ausgang + Rueckfuehrung
            xo = xe + 40
            self._linie([xe, y, xo + 24, y])
            self._text(xo + 34, y, "x", bold=True, anchor="w")
            self.cv.create_oval(xo - 3, y - 3, xo + 3, y + 3, fill=self.C_LINIE, outline="")
            yr = y_unten + 40
            self._linie([xo, y, xo, yr, xv + self.R, yr, xv + self.R, y + self.R])
            # Aufschaltungen
            if aufsch:
                ya = y - self.BH / 2 - 62
                if sga and xz is not None:
                    xm = xs2 + self.R                       # Mitte der Stellgroessen-Summe
                    yt = ya - 30                            # Hoehe der Messleitung
                    self._linie([xz, y - 58, xz, yt], pfeil=False, farbe=self.C_Z)
                    self._text(xz, yt - 10, "z (gemessen)", farbe=self.C_Z, bold=True, size=8)
                    self.cv.create_oval(xz - 3, yt - 3, xz + 3, yt + 3, fill=self.C_Z, outline="")
                    ks = info["komp"]["sga"]
                    an = ks["mode"] != "aus"
                    col = self.C_SGA if an else "#b5b4af"
                    st = None if an else (2, 4)
                    self._linie([xz, yt, xm, yt, xm, ya + 14 - self.BH / 2], farbe=col, dash=st or (5, 3) if not an else None)
                    self._box(xm - 46, ya + 14, "F_SGA", ks["zeilen"], dash=st, farbe=col, breite=92,
                              fill="#e8f7f0" if an else "#f6f6f4")
                    self._linie([xm, ya + 14 + self.BH / 2, xm, y - self.R], farbe=col, dash=st)
                kv = info["komp"]["vs"]
                an = kv["mode"] != "aus"
                col = self.C_VS if an else "#b5b4af"
                st = None if an else (2, 4)
                yv = y_unten + 92
                x0 = 40
                self.cv.create_oval(x0 - 3, y - 3, x0 + 3, y + 3, fill=col, outline="")
                self._linie([x0, y, x0, yv, xs2 - 82, yv], farbe=col, dash=st)
                self._box(xs2 - 82, yv, "F_VS", kv["zeilen"], dash=st, farbe=col, breite=92,
                          fill="#f1eaf9" if an else "#f6f6f4")
                self._linie([xs2 + 10, yv, xs2 + self.R, yv, xs2 + self.R, y + self.R], farbe=col, dash=st)
                yu = yv + self.BH / 2
                if kz is None and info["komp"]["sga"]["mode"] != "aus":
                    xm = xs2 + self.R
                    ya = y - self.BH / 2 - 62
                    self._box(xm - 46, ya + 14, "F_SGA", [info["komp"]["sga"]["mode"], "ohne Störort!"],
                              dash=(2, 4), farbe="#c0392b", breite=92, fill="#fdecea")
                    self._linie([xm, ya + 14 + self.BH / 2, xm, y - self.R], farbe="#c0392b", dash=(2, 4))
                    self._text(xm + 56, ya + 4, "SGA braucht eine gemessene Störung z:", anchor="w",
                               farbe="#c0392b", size=8, bold=True)
                    self._text(xm + 56, ya + 20, "bei „Störung greift ein“ einen Ort wählen (z.B. „vor G2“)",
                               anchor="w", farbe="#c0392b", size=8)
            else:
                yu = yr
            if not reihe:
                self._text(20, yu + 30, "Strecke G im Detail (Verschaltung):", anchor="w", bold=True, size=9)
                _, yu2, _ = self._struktur(40, yu + 50 + self.BH / 2 + (60 if info["art"] == "parallel" else 0), info)
                yu = yu2
                if kz is not None and 0 < kz < len(info["glieder"]):
                    self._text(20, yu + 20, "! Störung zwischen den Gliedern geht nur mit Verschaltung „Reihe“",
                               anchor="w", farbe="#c0392b", size=8)
        else:
            self._text(x, y - 9, "y", bold=True)
            self._pfeil(x + 8, y, x + 44, y)
            xe, yu, _ = self._struktur(x + 44, y, info, z_vor=kz if reihe else None)
            self._pfeil(xe, y, xe + 36, y)
            self._text(xe + 44, y, "x", bold=True, anchor="w")
        bb = c.bbox("all")
        if bb:
            c.configure(scrollregion=(min(0, bb[0] - 10), min(0, bb[1] - 10), bb[2] + 20, bb[3] + 20))


class RechnerTab(ttk.Frame):
    def __init__(self, master, app):
        super().__init__(master, padding=8)
        self.app = app
        self.zeilen = []
        self.R = None
        self._baue()
        for typ in ("PT1", "PT1"):
            self.neu(typ)

    def _baue(self):
        oben = ttk.Frame(self)
        oben.pack(fill="x")
        links = ttk.LabelFrame(oben, text="Glieder", padding=8)
        links.pack(side="left", fill="both", expand=True)
        self.liste = ttk.Frame(links)
        self.liste.pack(fill="x")
        zl = ttk.Frame(links)
        zl.pack(fill="x", pady=(6, 0))
        ttk.Button(zl, text="+ Glied hinzufügen", command=self.neu).pack(side="left")
        b_l = ttk.Button(zl, text="− Letztes entfernen", command=lambda: self.zeilen and self.zeilen[-1].loeschen())
        b_l.pack(side="left", padx=(6, 0))
        tip("Entfernt das unterste Glied.", b_l)
        b_a = ttk.Button(zl, text="Alle löschen", command=self.alle_loeschen)
        b_a.pack(side="left", padx=(6, 0))
        tip("Alle Glieder entfernen und mit einem leeren G1 (PT1) neu anfangen.", b_a)
        self.v_info = tk.StringVar()
        ttk.Label(zl, textvariable=self.v_info, foreground="#52514e").pack(side="left", padx=10)

        rechts = ttk.LabelFrame(oben, text="Verschaltung", padding=8)
        rechts.pack(side="left", fill="y", padx=(8, 0))
        self.v_art = tk.StringVar(value="reihe")
        for wert, lab in (("reihe", "Reihe (hintereinander)   G1·G2·…"),
                          ("parallel", "Parallel (Summe)   G1+G2+…"),
                          ("gegen", "Gegenkopplung (letztes Glied = Rückführung)"),
                          ("kreis", "Regelkreis mit Regler   G0/(1+G0)"),
                          ("kaskade", "Kaskade (innerer + äusserer Kreis)")):
            rb = ttk.Radiobutton(rechts, text=lab, value=wert, variable=self.v_art)
            rb.pack(anchor="w")
            tip(VERSCHALTUNG_HILFE[wert], rb)
        fk = ttk.Frame(rechts)
        fk.pack(fill="x", padx=(22, 0), pady=(0, 2))
        self.v_kinnen = tk.StringVar(value="nach G1")
        self.v_rtyp_i = tk.StringVar(value="PI-Regler")
        self.v_rziel_i = tk.StringVar(value="Störung ausregeln")
        l1 = ttk.Label(fk, text="Messstelle innen")
        l1.grid(row=0, column=0, sticky="w")
        self.cb_kinnen = ttk.Combobox(fk, textvariable=self.v_kinnen, state="readonly", width=16,
                                      postcommand=self._kinnen_werte)
        self.cb_kinnen.grid(row=0, column=1, sticky="w", padx=(4, 0))
        l2 = ttk.Label(fk, text="Hilfsregler")
        l2.grid(row=1, column=0, sticky="w")
        f2 = ttk.Frame(fk)
        f2.grid(row=1, column=1, sticky="w", padx=(4, 0))
        ttk.Combobox(f2, textvariable=self.v_rtyp_i, values=["PI-Regler", "PID-Regler"], state="readonly",
                     width=8).pack(side="left")
        ttk.Combobox(f2, textvariable=self.v_rziel_i, values=["Störung ausregeln", "Führung (Sollwert folgen)"],
                     state="readonly", width=15).pack(side="left", padx=(4, 0))
        tip("Nur bei „Kaskade“: nach welchem Glied die Hilfsregelgrösse x_i gemessen wird. Alles davor "
            "(inkl. diesem Glied) ist der innere Teil, alles danach der äussere.\n"
            "Greift die Störung genau dort ein („vor“ dem ersten äusseren Glied), zählt sie zur Messung x_i "
            "(wie z_Zuluft bei Raum-Zuluft).", l1, self.cb_kinnen)
        tip("Typ und Auslegungsziel des inneren Hilfsreglers RE_h (üblich: PI, Störung ausregeln).\n"
            "Der Hauptregler RE_m wird mit den Einstellungen unten im Balken „Regler auslegen“ ausgelegt.", l2)
        rb = ttk.Radiobutton(rechts, text="eigene Formel:", value="formel", variable=self.v_art)
        rb.pack(anchor="w")
        tip(VERSCHALTUNG_HILFE["formel"], rb)
        self.v_formel = tk.StringVar(value="G1*G2/(1+G1*G2)")
        ef = ttk.Entry(rechts, textvariable=self.v_formel, width=30)
        ef.pack(fill="x", pady=(2, 8))
        ef.bind("<FocusIn>", lambda e: self.v_art.set("formel"))
        tip(VERSCHALTUNG_HILFE["formel"], ef)
        bb = ttk.Button(rechts, text="▶  Berechnen", style="Accent.TButton", command=self.rechnen)
        bb.pack(fill="x")
        tip("Berechnet die Gesamt-Übertragungsfunktion G(s), die Koeffizienten für den BORIS-Block "
            "„Benutzerdefinierte s-Übertragungsfunktion“, Kennwerte, Sprungantwort und Bode-Diagramm.", bb)
        bk = ttk.Button(rechts, text="BORIS-Koeffizienten kopieren", command=self.kopieren)
        bk.pack(fill="x", pady=(6, 0))
        tip("Kopiert b0, b1 … und a0, a1 … (und ggf. die Totzeit) in die Zwischenablage.", bk)
        bp = ttk.Button(rechts, text="PDF exportieren …", command=self.pdf)
        bp.pack(fill="x", pady=(6, 0))
        tip("Alles in ein PDF: Deckblatt mit Name, Fach, Aufgabe und Datum, deine Glieder, der Live-Aufbau "
            "als Blockschaltbild, danach alle Reiter (Ergebnis, Regler, Diagramme, Bode) je auf einer Seite. "
            "Name und Fach werden gemerkt, der Dateiname wird daraus vorgeschlagen.", bp)

        # ---- Regler auslegen + testen
        rg = ttk.LabelFrame(self, text="Regler auslegen + testen  (Strecke = Ergebnis der Verschaltung oben)",
                            padding=8)
        rg.pack(fill="x", pady=(8, 0))
        self.v_rtyp = tk.StringVar(value="PI-Regler")
        self.v_rziel = tk.StringVar(value="Führung (Sollwert folgen)")
        self.v_r20 = tk.BooleanVar()
        self.v_rw = tk.StringVar(value="1")
        self.v_rdz = tk.StringVar(value="1")
        self.v_rtz = tk.StringVar(value="")
        self.v_rort = tk.StringVar(value="keine Störung")
        self.v_rtp = tk.StringVar(value="10")
        sp, zeile = 0, 0

        def feld(lab, widget, hilfe, breite=None):
            nonlocal sp
            l = ttk.Label(rg, text=lab)
            l.grid(row=zeile, column=sp, sticky="w", padx=(0 if sp == 0 else 10, 3), pady=2)
            widget.grid(row=zeile, column=sp + 1, sticky="w", pady=2)
            tip(hilfe, l, widget)
            sp += 2
        feld("Regler", ttk.Combobox(rg, textvariable=self.v_rtyp, values=["PI-Regler", "PID-Regler"],
                                    state="readonly", width=10), HILFE["regler"])
        feld("Optimieren auf", ttk.Combobox(rg, textvariable=self.v_rziel, state="readonly", width=24,
                                            values=["Führung (Sollwert folgen)", "Störung ausregeln"]),
             HILFE["ziel"])
        c20 = ttk.Checkbutton(rg, text="20 % Überschwingen", variable=self.v_r20)
        c20.grid(row=0, column=sp, padx=(10, 0), sticky="w")
        tip(HILFE["ueber"], c20)
        sp += 1
        feld("Sollwert w", ttk.Entry(rg, textvariable=self.v_rw, width=6),
             "Höhe des Sollwertsprungs bei t = 0 (Generator w), z.B. 2 in Aufgabe 7.1.")
        sp, zeile = 0, 1
        self.cb_ort = ttk.Combobox(rg, textvariable=self.v_rort, state="readonly", width=18,
                                   postcommand=self._orte)
        feld("Störung greift ein", self.cb_ort,
             "Wo die (messbare) Störgrösse z in die Strecke eingreift:\n"
             "• keine Störung – nur Führungsverhalten testen\n"
             "• am Eingang (vor G1) – z wirkt wie die Stellgrösse\n"
             "• vor G2 … – z greift zwischen den Gliedern an (Aufgabe 7.1: vor G2, also zwischen RS1 und RS2)\n"
             "• am Ausgang – z addiert sich direkt zur Regelgrösse\n"
             "Mit Störung wird zusätzlich die Störgrössenaufschaltung (Kap. 7) berechnet und verglichen. "
             "„Zwischen den Gliedern“ geht nur mit Verschaltung „Reihe“.")
        feld("Δz", ttk.Entry(rg, textvariable=self.v_rdz, width=5),
             "Höhe des Störsprungs (Generator z), z.B. 1 in Aufgabe 7.1.")
        feld("bei t [s]", ttk.Entry(rg, textvariable=self.v_rtz, width=6),
             "Zeitpunkt des Störsprungs (Verzögerung des Generators z), z.B. 50 in Aufgabe 7.1. "
             "Leer = automatisch (wenn der Führungssprung abgeklungen ist).")
        feld("Tp-Faktor", ttk.Entry(rg, textvariable=self.v_rtp, width=4), HILFE["tp_faktor"])
        br_ = ttk.Button(rg, text="▶  Regler auslegen + testen", style="Accent.TButton", command=self.regler)
        br_.grid(row=1, column=sp, columnspan=3, padx=(16, 0), sticky="w")
        fk = ttk.Frame(rg)
        fk.grid(row=2, column=0, columnspan=20, sticky="w", pady=(6, 0))
        self._fk_zeile = fk
        lk = ttk.Label(fk, text="Kompensation:")
        lk.pack(side="left")
        self.v_kvs = tk.StringVar(value="aus")
        self.v_ksga = tk.StringVar(value="aus")
        ttk.Label(fk, text="Vorsteuerung").pack(side="left", padx=(8, 3))
        cvs = ttk.Combobox(fk, textvariable=self.v_kvs, values=["aus", "statisch", "dynamisch"],
                           state="readonly", width=10)
        cvs.pack(side="left")
        ttk.Label(fk, text="Störgrössenaufschaltung").pack(side="left", padx=(14, 3))
        csg = ttk.Combobox(fk, textvariable=self.v_ksga, values=["aus", "statisch", "dynamisch"],
                           state="readonly", width=10)
        csg.pack(side="left")
        tip("Welche Kompensation im Gesamttest EINGESCHALTET ist (wie der Schalter in Aufgabe 7.1 e):\n"
            "• statisch: nur der Kehrwert der Verstärkung  (F = 1/K, ein P-Glied)\n"
            "• dynamisch: Kehrwert der ganzen Übertragungsfunktion mit Tp-Gliedern  (F = 1/F_RS · 1/(1+Tp s)^r)\n"
            "Die Simulation rechnet genau diese Kombination und vergleicht mit „ohne“; der Live-Aufbau "
            "zeigt die aktiven Blöcke. Die Tabellen b–g (alle Varianten) stehen unabhängig davon im Bericht.",
            lk, cvs, csg)
        tip(HILFE["vs"], cvs)
        tip(HILFE["sga"], csg)
        ttk.Label(self._fk_zeile, text="     Verfahren").pack(side="left")
        self.v_verf = tk.StringVar(value="Automatisch (CHR, bei Tg/Tu > 25 T-Summe)")
        cvf = ttk.Combobox(self._fk_zeile, textvariable=self.v_verf, state="readonly", width=34, values=["Automatisch (CHR, bei Tg/Tu > 25 T-Summe)", "immer CHR", "immer T-Summen-Regel"])
        cvf.pack(side="left", padx=(4, 0))
        tip(HILFE["verfahren"], cvf)
        self.v_verf.trace_add("write", lambda *_: self._geaendert())
        fz = ttk.Frame(rg)
        fz.grid(row=3, column=0, columnspan=20, sticky="w", pady=(6, 0))
        lw = ttk.Label(fz, text="Frequenz ablesen  ω [1/s]")
        lw.pack(side="left")
        self.v_omega = tk.StringVar()
        ew = ttk.Entry(fz, textvariable=self.v_omega, width=8)
        ew.pack(side="left", padx=(4, 4))
        ew.bind("<Return>", lambda e: self.ablesen())
        bw = ttk.Button(fz, text="Ablesen", command=self.ablesen)
        bw.pack(side="left")
        ttk.Label(fz, text="   dB ↔ linear").pack(side="left")
        self.v_db = tk.StringVar()
        edb = ttk.Entry(fz, textvariable=self.v_db, width=9)
        edb.pack(side="left", padx=(4, 4))
        self.v_db_erg = tk.StringVar()
        ttk.Label(fz, textvariable=self.v_db_erg, font=MONO, foreground="#1baf7a").pack(side="left")
        self.v_db.trace_add("write", lambda *_: self._db_umrechnen())
        tip("Umrechner (Kap. 3):  „26 dB“ eingeben → A = 10^(26/20) = 19.95;  eine Zahl ohne dB (z.B. „20“) → "
            "20·log10(20) = 26.02 dB.", edb)
        fvf = ttk.Frame(rg)
        fvf.grid(row=5, column=0, columnspan=20, sticky="w", pady=(6, 0))
        lvf = ttk.Label(fvf, text="Vorfilter (Kap. 8)")
        lvf.pack(side="left")
        self.v_vf = tk.StringVar(value="aus")
        cvf8 = ttk.Combobox(fvf, textvariable=self.v_vf, state="readonly", width=22,
                            values=["aus", "PT1-Sollwertfilter", "inverser Vorfilter 1/F_c"])
        cvf8.pack(side="left", padx=(4, 10))
        self.v_vf_k = tk.StringVar(value="2")
        self.v_vf_tpk = tk.StringVar(value="4")
        self.v_vf_tp = tk.StringVar()
        self.v_vf_wc = tk.StringVar()
        felder_vf = []
        for lab, var, bt in (("T_VF = ", self.v_vf_k, 4), ("/ω_c    Tp = 1/(", self.v_vf_tpk, 4),
                             ("·ω_c)  oder Tp fest", self.v_vf_tp, 7), ("s    ω_c fest", self.v_vf_wc, 7)):
            ttk.Label(fvf, text=lab).pack(side="left")
            e_ = ttk.Entry(fvf, textvariable=var, width=bt)
            e_.pack(side="left", padx=(2, 2))
            felder_vf.append(e_)
            var.trace_add("write", lambda *_: self._geaendert())
        ttk.Label(fvf, text="1/s").pack(side="left")
        tip("Kapitel 8 – Vorfilter: liegt VOR dem Regelkreis (ausserhalb der Rückführung) und formt den Sollwert, "
            "den der Regler sieht. Stabilität und Störverhalten bleiben gleich.\n"
            "• PT1-Sollwertfilter: F_VF = 1/(1 + jω·T_VF), T_VF = (1…3)/ω_c  (2 = Grenzfrequenz halbe Bandbreite, "
            "Aufgabe 8.1)\n"
            "• inverser Vorfilter: F_VF = 1/F_c = (1+F_0)/F_0, nicht realisierbar → (1 + jω·Tp)^r in den Nenner, "
            "Tp = 1/((2…5)·ω_c)  (4 = Aufgabe 8.2)\n"
            "ω_c = Durchtrittsfrequenz des offenen Kreises ≈ Bandbreite – wird berechnet. Hast du ω_c im "
            "Bode-Diagramm abgelesen (z.B. 1.7), trag ihn bei „ω_c fest“ ein, dann stimmen die Zahlen mit der "
            "Musterlösung überein; ebenso ein gerundetes „Tp fest“ (z.B. 0.15).\n"
            "Die Auswahl hier bestimmt, was im Live-Aufbau gezeichnet wird; der Bericht und der Reiter "
            "„Vorfilter“ vergleichen immer ohne / PT1 / invers.", lvf, cvf8, *felder_vf)
        self.v_vf.trace_add("write", lambda *_: self.schema_spaeter())
        self.vf_res = None
        self.v_ablesen = tk.StringVar(value="(erst „Berechnen“, dann ω eingeben – f in Hz geht als „f=5“)")
        ttk.Label(rg, textvariable=self.v_ablesen, font=MONO, foreground="#2a78d6").grid(
            row=4, column=0, columnspan=20, sticky="w", pady=(2, 0))
        tip("Betrag, Phase, Real- und Imaginärteil bei genau dieser Kreisfrequenz ω – für die Strecke G und, "
            "nach „Regler auslegen“, auch für den offenen Kreis G0 und den geschlossenen Kreis G_w.\n"
            "Dazu der Reiter „Sinusantwort“: Eingang sin(ωt), Ausgang eingeschwungen, A und φ = −ω·Δt "
            "(wie Aufgabe 3.2).\nHinweis: ω = 2π·f – „f=5“ eingeben rechnet mit f = 5 Hz.", lw, ew, bw)
        self.bode = None
        self.bode_fig = None
        self._bode_linien = []
        tip("Legt den Regler für die berechnete Strecke nach CHR aus (alle Varianten als Tabelle, deine Wahl "
            "markiert), simuliert Sollwertsprung + Störsprung und – wenn eine Störung eingreift – die statische "
            "und dynamische Störgrössenaufschaltung mit BORIS-Koeffizienten.", br_)

        pw = ttk.PanedWindow(self, orient="horizontal")
        pw.pack(fill="both", expand=True, pady=(8, 0))
        self.schema = Schema(pw, self)
        rechts_unten = ttk.Frame(pw)
        pw.add(self.schema, weight=1)
        pw.add(rechts_unten, weight=1)

        self._sash_ok = False

        def _sash(_e=None):
            try:
                b = pw.winfo_width()
                if b > 300 and (not self._sash_ok or pw.sashpos(0) < 0.2 * b):
                    pw.sashpos(0, int(b * 0.55))
                    self._sash_ok = True
            except Exception:
                pass
        pw.bind("<Configure>", _sash, add="+")
        self.after(400, _sash)
        self.tabs = FigurTabs(rechts_unten)
        self.tabs.pack(fill="both", expand=True)
        self.tabs.text_tab("Ergebnis", RECHNER_ANLEITUNG, hilfe=True)
        self.regler_werte = None
        self.komp_tf = None
        for v in (self.v_kvs, self.v_ksga):
            v.trace_add("write", lambda *_: self.schema_spaeter())
        self.kas_werte = None
        for v in (self.v_kinnen, self.v_rtyp_i, self.v_rziel_i):
            v.trace_add("write", lambda *_: self._geaendert())
        for v in (self.v_art, self.v_formel, self.v_rtyp, self.v_rziel, self.v_r20, self.v_rw, self.v_rort,
                  self.v_rdz, self.v_rtz):
            v.trace_add("write", lambda *_: self._geaendert())

    def _geaendert(self):
        self.vf_res = None
        self.regler_werte = None
        self.komp_tf = None
        self.kas_werte = None
        self.schema_spaeter()

    def schema_spaeter(self):
        if hasattr(self, "schema"):
            self.schema.neu()

    def schema_info(self):
        gl = []
        for i, z in enumerate(self.zeilen, 1):
            typ = z.v_typ.get()
            nm = z.name()
            titel = f"G{i}  {nm}" if nm else f"G{i}"
            if typ == "UFKT":
                zeilen = ["s-Ü-Funktion", f"b: {z.werte['B'].get()}", f"a: {z.werte['A'].get()}"]
            else:
                par = []
                for name, v in z.werte.items():
                    lab = PARAM_LABEL.get(name, name).split(" [")[0]
                    if name in z.alt:
                        lab = z.alt[name].get().split(" [")[0]
                    par.append(f"{lab}={v.get().strip()}")
                zeilen = [typ, "  ".join(par[:2])] + (["  ".join(par[2:])] if len(par) > 2 else [])
            gl.append({"titel": titel, "zeilen": zeilen})
        art = self.v_art.get()
        try:
            formel = self.v_formel.get().strip()
        except Exception:
            formel = ""
        ort = self.v_rort.get()
        n = len(self.zeilen)
        if ort.startswith("am Eingang"):
            kz = 0
        elif ort.startswith("am Ausgang"):
            kz = n
        else:
            m = re.search(r"vor G(\d+)", ort)
            kz = int(m.group(1)) - 1 if m else None
            if kz is not None and kz >= n:
                kz = None
        typ = "PID" if "PID" in self.v_rtyp.get() else "PI"
        ziel = "Störung" if self.v_rziel.get().startswith("Störung") else "Führung"
        # Regler als Glied eingetragen -> nicht als Strecke zeichnen, sondern im Reglerkasten
        idx_reg = []
        if art in ("reihe", "kreis") and len(self.zeilen) > 1:
            idx_reg = [i for i, z in enumerate(self.zeilen) if self._ist_regler(z)][:1]
        if idx_reg:
            i0 = idx_reg[0]
            gl_reg = gl.pop(i0)
            if kz is not None and kz > i0:
                kz -= 1
            art = "reihe"
        if idx_reg and (getattr(self, "_regler_vorgabe", False) or not self.regler_werte):
            rz = [f"G{idx_reg[0] + 1}: " + gl_reg["zeilen"][0], gl_reg["zeilen"][1] if len(gl_reg["zeilen"]) > 1 else "",
                  "dein Regler"]
        elif self.regler_werte:
            kp, tn, tv = self.regler_werte
            rz = [f"{typ}  K_PR={br.fmt(kp, 4)}", f"T_i={br.fmt(tn, 4)} s" if tn else "",
                  f"T_d={br.fmt(tv, 4)} s" if tv else f"CHR {ziel}"]
        else:
            rz = [f"{typ} · CHR {ziel}" + (" 20 %" if self.v_r20.get() else ""), "Werte: ▶ Regler auslegen"]
        arttext = {"reihe": "Reihe", "parallel": "Parallel", "gegen": "Gegenkopplung",
                   "kreis": "Regelkreis G0/(1+G0)", "formel": "Formel", "kaskade": "Kaskade"}[art]
        typ_i = "PID" if "PID" in self.v_rtyp_i.get() else "PI"
        ziel_i = "Störung" if self.v_rziel_i.get().startswith("Störung") else "Führung"
        if self.kas_werte:
            kp, tn, tv = self.kas_werte
            rzi = [f"{typ_i}  K_PR={br.fmt(kp, 4)}", f"T_i={br.fmt(tn, 4)} s" if tn else "",
                   f"T_d={br.fmt(tv, 4)} s" if tv else f"CHR {ziel_i}"]
        else:
            rzi = [f"{typ_i} · CHR {ziel_i}", "Werte: ▶ Regler auslegen"]
        def komp(kurz, var):
            mode = var.get()
            zeilen = [mode]
            tfk = (self.komp_tf or {}).get((kurz, mode)) if mode != "aus" else None
            if tfk is not None:
                n_, d_ = br._trim(np.asarray(tfk[0], float)), br._trim(np.asarray(tfk[1], float))
                if len(n_) == 1 and len(d_) == 1:
                    zeilen.append(f"= {br.fmt(float(n_[0] / d_[0]), 4)}")
                else:
                    zeilen.append(f"Grad {len(n_) - 1}/{len(d_) - 1}")
            elif mode != "aus":
                zeilen.append("1/K" if mode == "statisch" else "1/F · 1/(1+Tp s)^r")
            return {"mode": mode, "zeilen": zeilen}
        kinfo = {"vs": komp("vs", self.v_kvs), "sga": komp("sga", self.v_ksga)}
        vmode = self.v_vf.get() if hasattr(self, "v_vf") else "aus"
        vz = ["PT1" if vmode.startswith("PT1") else "1/F_c · 1/(1+Tp s)^r"]
        vr = getattr(self, "vf_res", None)
        if vr and vmode.startswith("PT1"):
            vz.append(f"T_VF={br.fmt(vr['T_vf'], 3)} s")
        elif vr and vr.get("real") is not None:
            vz.append(f"Grad {len(br._trim(vr['real'][0])) - 1}/{len(br._trim(vr['real'][1])) - 1}"
                      + (f", Tp={br.fmt(vr['Tp'], 3)}" if vr.get("Tp") else ""))
        elif vr and not vmode.startswith("PT1"):
            vz.append("nicht möglich")
        kinfo["vf"] = {"mode": vmode, "zeilen": vz}
        return {"komp": kinfo, "glieder": gl, "art": art, "art_text": arttext, "formel_anzeige": formel or "?",
                "kz": kz, "w": self.v_rw.get().strip(), "k": self.k_innen(),
                "regler": {"titel": "RE_m (Haupt)" if art == "kaskade" else
                           (f"Regler  {self.zeilen[idx_reg[0]].name()}" if idx_reg and
                            self.zeilen[idx_reg[0]].name().lower() not in ("", "regler") else "Regler"),
                           "zeilen": [r for r in rz if r]},
                "regler_i": {"titel": "RE_h (Hilfs)", "zeilen": [r for r in rzi if r]}}

    def beschreibung_zeigen(self, typ):
        self.v_info.set(br.GLIED_INFO[typ][0])

    def alle_loeschen(self):
        if len(self.zeilen) > 1 and not messagebox.askyesno(APP_TITEL, f"Alle {len(self.zeilen)} Glieder löschen?",
                                                            parent=self):
            return
        for z in list(self.zeilen[1:]):
            z.loeschen()
        if self.zeilen:
            self.zeilen[0].loeschen()

    def neu(self, typ=None):
        z = GliedZeile(self, len(self.zeilen) + 1)
        self.zeilen.append(z)
        if typ:
            z.v_typ.set(typ)
            z.felder_bauen()
        if hasattr(self, "cb_ort"):
            self._orte()
        self._geaendert()

    def nummerieren(self):
        for i, z in enumerate(self.zeilen, 1):
            z.lab.configure(text=f"G{i}")

    def _kinnen_werte(self):
        n = len(self.zeilen)
        werte = []
        for k in range(1, n):
            nm = self.zeilen[k - 1].name()
            werte.append(f"nach G{k}" + (f" ({nm})" if nm else ""))
        self.cb_kinnen.configure(values=werte or ["(mind. 2 Glieder)"])
        if self.v_kinnen.get() not in werte and werte:
            m = re.search(r"nach G(\d+)", self.v_kinnen.get())
            k = int(m.group(1)) if m else 1
            self.v_kinnen.set(werte[min(max(k, 1), len(werte)) - 1])

    def k_innen(self):
        m = re.search(r"nach G(\d+)", self.v_kinnen.get())
        return int(m.group(1)) if m else 1

    def _formel(self):
        n = len(self.zeilen)
        std = "*".join(f"G{i}" for i in range(1, n + 1))
        art = self.v_art.get()
        if art == "kaskade":
            return std
        if art == "parallel":
            return "+".join(f"G{i}" for i in range(1, n + 1))
        if art == "gegen":
            if n < 2:
                raise br.ToolError("Gegenkopplung braucht mindestens 2 Glieder")
            gv = "*".join(f"G{i}" for i in range(1, n))
            return f"({gv})/(1+({gv})*G{n})"
        if art == "kreis":
            return f"({std})/(1+{std})"
        if art == "formel":
            f = self.v_formel.get().strip() or std
            namen = [(z.name(), i) for i, z in enumerate(self.zeilen, 1) if z.name()]
            for nm, i in sorted(namen, key=lambda x: -len(x[0])):
                if not re.fullmatch(r"[A-Za-z_ÄÖÜäöüß][\w]*", nm):
                    raise br.ToolError(f"Name „{nm}“ von G{i} kann nicht in der Formel verwendet werden "
                                       "(nur Buchstaben, Ziffern, _; nicht mit Ziffer beginnen).")
                if re.fullmatch(r"[Gg]\d+", nm):
                    raise br.ToolError(f"Name „{nm}“ von G{i} ist mehrdeutig – bitte anders benennen.")
                f = re.sub(rf"(?<![\w]){re.escape(nm)}(?![\w])", f"G{i}", f)
            return f
        return std

    def rechnen(self):
        if not self.zeilen:
            messagebox.showwarning(APP_TITEL, "Mindestens ein Glied eingeben.")
            return False
        if self.v_art.get() == "kreis" and not any(z.v_typ.get() in ("P", "PI", "PID") for z in self.zeilen):
            antw = messagebox.askyesnocancel(
                APP_TITEL,
                "„Regelkreis mit Regler“ ist gewählt, aber unter den Gliedern ist KEIN Regler (P, PI oder PID).\n\n"
                "Dann wird die Strecke mit direkter Rückführung (Regler = 1) gerechnet – das ist meistens "
                "nicht gewollt.\n\n"
                "Ja = stattdessen „Reihe“ rechnen (Gesamtstrecke, z.B. RS1·RS2)\n"
                "Nein = trotzdem G0/(1+G0) rechnen\n"
                "Abbrechen = Regler zuerst als Glied hinzufügen")
            if antw is None:
                return False
            if antw:
                self.v_art.set("reihe")
        try:
            G = []
            for i, z in enumerate(self.zeilen, 1):
                try:
                    txt = z.text()
                except ValueError as e:
                    raise br.ToolError(f"G{i}: {e}")
                _, _, tf = br.parse_glied(txt)
                tf.name = (f"{z.name()}  =  {txt}" if z.name() else txt)
                tf.label = z.name()
                G.append(tf)
            formel = self._formel()
            R = br.parse_formel(formel, G).simplify()
            L = br.rechner_bericht(G, formel, R)
            if self.v_art.get() == "formel" and self.v_formel.get().strip() and \
                    self.v_formel.get().strip().replace(" ", "") != formel.replace(" ", ""):
                for k, l in enumerate(L):
                    if l.startswith("Verschaltung:"):
                        L[k] = f"Verschaltung: G = {self.v_formel.get().strip()}"
                        L.insert(k + 1, f"              = {formel}")
                        break
            t, y, I = br.rechner_sprung(R)
            if I is not None:
                br._vor_freq(L, f"    Sprungantwort (Wendetangente): Tu = {br.fmt(I.Tu, 4)} s   Tg = {br.fmt(I.Tg, 4)} s")
            L.append("=" * 72)
            fig = br.plot_rechner(R, t, y, I, formel, plt)
        except br.ToolError as e:
            messagebox.showerror(APP_TITEL, str(e))
            return False
        except Exception as e:
            messagebox.showerror(APP_TITEL, f"Berechnung nicht möglich:\n{e}")
            return False
        self.R, self.G = R, G
        self.tabs.leeren()
        self.tabs.text_tab("Ergebnis", "\n".join(L))
        self.tabs.fig_tab("Sprungantwort + Bode", fig)
        self.tabs.select(0)
        return True

    def _db_umrechnen(self):
        t = self.v_db.get().strip().lower().replace(",", ".")
        try:
            if t.endswith("db"):
                v = float(t[:-2])
                self.v_db_erg.set(f"→ A = {br.fmt(10 ** (v / 20), 5)}")
            elif t:
                v = float(t)
                self.v_db_erg.set(f"→ {br.fmt(20 * math.log10(abs(v)), 5)} dB" if v != 0 else "→ −∞ dB")
            else:
                self.v_db_erg.set("")
        except ValueError:
            self.v_db_erg.set("")

    def ablesen(self, wechseln=True):
        if self.R is None:
            messagebox.showinfo(APP_TITEL, "Zuerst „▶ Berechnen“ ausführen.")
            return
        t = self.v_omega.get().strip().replace(",", ".").lower().replace(" ", "")
        try:
            if t.startswith("f="):
                w = 2 * math.pi * float(t[2:])
            else:
                w = float(t.replace("ω=", "").replace("w=", ""))
            if w <= 0:
                raise ValueError
        except ValueError:
            messagebox.showerror(APP_TITEL, "ω bitte als positive Zahl in 1/s eingeben (z.B. 0.3), "
                                            "oder Frequenz in Hz als „f=5“.")
            return
        F, ph = br.fr_einzel(self.R, w)
        zeilen = [f"ω = {br.fmt(w, 4)} 1/s (f = {br.fmt(w / (2 * math.pi), 4)} Hz)   G: A = {br.fmt(abs(F), 4)} = "
                  f"{br.fmt(20 * math.log10(max(abs(F), 1e-300)), 4)} dB   φ = {br.fmt(ph, 4)}°   "
                  f"Re = {br.fmt(F.real, 4)}   Im = {br.fmt(F.imag, 4)}"]
        werte = br.fr_punkt(self.bode, w) if self.bode is not None else []
        if werte:
            zeilen.append("   ".join(f"{nm}: {br.fmt(db, 3)} dB / {br.fmt(ph_, 4)}°" for nm, _, db, ph_ in werte[1:]))
        self.v_ablesen.set("\n".join(zeilen))
        # Sinusantwort-Reiter (ersetzen)
        try:
            sa = br.sinus_antwort(self.R, w)
            for tid in self.tabs.tabs():
                if self.tabs.tab(tid, "text").startswith("Sinusantwort"):
                    fr = self.tabs.nametowidget(tid)
                    if getattr(fr, "_fig", None) is not None and fr._fig in self.tabs.figs:
                        self.tabs.figs.remove(fr._fig)
                        plt.close(fr._fig)
                    self.tabs.forget(tid)
            self.tabs.fig_tab(f"Sinusantwort ω={br.fmt(w, 3)}", br.plot_sinus(sa, plt))
        except Exception:
            traceback.print_exc()
        if self.bode_fig is not None and werte:
            for l in self._bode_linien:
                try:
                    l.remove()
                except Exception:
                    pass
            self._bode_linien = []
            a1, a2 = self.bode_fig.axes[:2]
            for a in (a1, a2):
                self._bode_linien.append(a.axvline(w, color="#c0392b", lw=1.2, ls="-."))
            for (nm, _, db, ph_), col in zip(werte, ("#8a8984", "#2a78d6", "#eb6834")):
                self._bode_linien.append(a1.plot([w], [db], "o", color=col, ms=6)[0])
                self._bode_linien.append(a2.plot([w], [ph_], "o", color=col, ms=6)[0])
            self._bode_linien.append(a2.text(w * 1.1, a2.get_ylim()[1] - 15, f"ω = {br.fmt(w, 3)}",
                                             color="#c0392b", fontsize=9, va="top"))
            self.bode_fig.canvas.draw_idle()
        if wechseln:
            ziel = "Bode Regelkreis" if werte else "Sinusantwort"
            for tid in self.tabs.tabs():
                if self.tabs.tab(tid, "text").startswith(ziel):
                    self.tabs.select(tid)

    def uebernehmen(self, imp):
        for z in list(self.zeilen):
            z.fr.destroy()
        self.zeilen = []
        for g in imp["glieder"]:
            self.neu(g["typ"])
            z = self.zeilen[-1]
            z.v_name.set(g["name"])
            for k, v in g["params"].items():
                if k in z.werte:
                    z.werte[k].set(v)
        self.nummerieren()
        self.v_art.set(imp.get("art", "reihe"))
        if imp.get("art") == "kaskade" and imp.get("k_innen"):
            self._kinnen_werte()
            werte = list(self.cb_kinnen.cget("values"))
            if 1 <= imp["k_innen"] <= len(werte):
                self.v_kinnen.set(werte[imp["k_innen"] - 1])
            if imp.get("rziel_i"):
                self.v_rziel_i.set(imp["rziel_i"] if not imp["rziel_i"].startswith("Automatisch")
                                   else "Störung ausregeln")
        self._orte()
        ort = imp.get("stoerort", "keine")
        werte = list(self.cb_ort.cget("values"))
        wahl = "keine Störung"
        for w_ in werte:
            if (ort.startswith("vor G") and w_.startswith(ort + " ")) or w_ == ort or \
                    (ort == "am Eingang" and w_.startswith("am Eingang")) or \
                    (ort == "am Ausgang" and w_.startswith("am Ausgang")):
                wahl = w_
                break
        self.v_rort.set(wahl)
        if imp.get("w") is not None:
            self.v_rw.set(br.fmt(imp["w"], 4))
        if imp.get("dz") is not None:
            self.v_rdz.set(br.fmt(imp["dz"], 4))
        if imp.get("t_z") is not None:
            self.v_rtz.set(br.fmt(imp["t_z"], 4))
        if imp.get("rtyp"):
            self.v_rtyp.set(imp["rtyp"])
        if imp.get("rziel"):
            self.v_rziel.set(imp["rziel"])
        self._geaendert()
        self.rechnen()

    def _orte(self):
        n = len(self.zeilen)
        def nm(k):
            t = self.zeilen[k - 1].name() if 0 < k <= n else ""
            return f" ({t})" if t else ""
        werte = ["keine Störung", f"am Eingang (vor G1{nm(1)})"] + [f"vor G{k}{nm(k)}" for k in range(2, n + 1)] \
            + [f"am Ausgang (nach G{n}{nm(n)})"]
        alt = self.v_rort.get()
        self.cb_ort.configure(values=werte)
        if alt not in werte:
            m = re.search(r"vor G(\d+)", alt)
            if alt.startswith("am Eingang"):
                self.v_rort.set(werte[1])
            elif alt.startswith("am Ausgang"):
                self.v_rort.set(werte[-1])
            elif m and 2 <= int(m.group(1)) <= n:
                self.v_rort.set(werte[int(m.group(1))])
            else:
                self.v_rort.set("keine Störung")

    def _ist_regler(self, z):
        return z.v_typ.get() in ("PI", "PID") or bool(re.search(r"regler|^re($|[_ \-])|^r$", z.name().strip(), re.I))

    def _regler_aus_glied(self, z):
        t = z.text()
        typ, w, _ = br.parse_glied(t)
        K = float(w.get("K", 1.0))
        Tn = w.get("TI") or None
        Tv = w.get("TD") or w.get("TV") or None
        if typ in ("P", "PD"):
            Tn = None
        c = br.Ctrl(K, float(Tn) if Tn else None, float(Tv) if Tv else None)
        c.method = f"DEIN Regler aus G{self.zeilen.index(z) + 1}" + (f" ({z.name()})" if z.name() else "")
        return c

    def regler(self):
        br.VERFAHREN = _verf_kurz(self.v_verf.get())
        self._orte()
        if not self.rechnen():
            return
        ort = self.v_rort.get()
        n = len(self.zeilen)
        # --- Regler als Glied eingetragen?  Dann gehoert er NICHT zur Strecke.
        c_vorgabe = None
        self._regler_vorgabe = False
        G_strecke, R_strecke, reihe = self.G, self.R, self.v_art.get() == "reihe"
        idx_reg = [i for i, z in enumerate(self.zeilen) if self._ist_regler(z)]
        if idx_reg and self.v_art.get() not in ("kaskade", "formel"):
            nm = ", ".join(f"G{i + 1}" + (f" „{self.zeilen[i].name()}“" if self.zeilen[i].name() else "")
                           for i in idx_reg)
            rest = [i for i in range(n) if i not in idx_reg]
            if not rest:
                messagebox.showerror(APP_TITEL, f"{nm} ist ein Regler – es fehlt aber die Strecke.\n\n"
                                                "Die Glieder G1, G2 … sind die REGELSTRECKE. Trag die Strecke "
                                                "als weitere Glieder ein (z.B. G2 = PT1 …). Den Regler legt "
                                                "„Regler auslegen + testen“ selbst aus – oder testet deinen.")
                return
            if self.v_art.get() not in ("reihe", "kreis") or len(idx_reg) > 1:
                messagebox.showerror(APP_TITEL, f"{nm} ist ein Regler. Für die Reglerauslegung bitte nur die "
                                                "Strecke eingeben (Verschaltung „Reihe“) – der Regler wird "
                                                "automatisch davor geschaltet.")
                return
            a = messagebox.askyesnocancel(
                APP_TITEL, f"{nm} ist ein Regler, die Glieder davor/danach sind die Strecke.\n\n"
                           f"Ja = DEINEN Regler aus {nm} im Regelkreis testen (Simulation, Bode, "
                           "Phasenreserve)\nNein = einen NEUEN Regler nach CHR / T-Summe für die Strecke "
                           "auslegen (ohne " + nm + ")", parent=self)
            if a is None:
                return
            if a:
                try:
                    c_vorgabe = self._regler_aus_glied(self.zeilen[idx_reg[0]])
                    self._regler_vorgabe = True
                except Exception as e:
                    messagebox.showerror(APP_TITEL, f"Reglerwerte aus {nm} nicht lesbar:\n{e}")
                    return
            G_strecke = [self.G[i] for i in rest]
            R_strecke = br._produkt(G_strecke)
            reihe = True
        ort = self.v_rort.get()
        if ort.startswith("keine"):
            kz = None
        elif ort.startswith("am Eingang"):
            kz = 0
        elif ort.startswith("am Ausgang"):
            kz = n
        else:
            kz = int(re.search(r"vor G(\d+)", ort).group(1)) - 1

        def zahl(v, name, leer=None):
            t = v.get().strip().replace(",", ".")
            if not t:
                return leer
            try:
                return float(t)
            except ValueError:
                raise br.ToolError(f"„{name}“ ist keine Zahl: {t}")
        try:
            if self.v_art.get() == "kaskade":
                self._kinnen_werte()
                for g, z in zip(self.G, self.zeilen):
                    g.label = z.name()
                L, res = br.rechner_kaskade(
                    self.G, self.k_innen(),
                    typ="PID" if "PID" in self.v_rtyp.get() else "PI",
                    goal="stoer" if self.v_rziel.get().startswith("Störung") else "fuehr",
                    os20=self.v_r20.get(),
                    typ_i="PID" if "PID" in self.v_rtyp_i.get() else "PI",
                    goal_i="stoer" if self.v_rziel_i.get().startswith("Störung") else "fuehr",
                    w_soll=zahl(self.v_rw, "Sollwert w", 1.0), dz=zahl(self.v_rdz, "Δz", 1.0),
                    t_z=zahl(self.v_rtz, "bei t"), kz=kz, tp_faktor=zahl(self.v_rtp, "Tp-Faktor", 10.0),
                    vs_mode=self.v_kvs.get(), sga_mode=self.v_ksga.get())
                fig = br.plot_rechner_regler(res, plt)
                fig_vs = br.plot_rechner_vs(res, plt)
                raise _Fertig((L, res, fig, fig_vs))
            if idx_reg and G_strecke is not self.G and kz is not None:
                kz = kz - sum(1 for i in idx_reg if i < kz)
                kz = max(0, min(kz, len(G_strecke)))
            L, res = br.rechner_regler(
                G_strecke, R_strecke, reihe, c_vorgabe=c_vorgabe,
                typ="PID" if "PID" in self.v_rtyp.get() else "PI",
                goal="stoer" if self.v_rziel.get().startswith("Störung") else "fuehr",
                os20=self.v_r20.get(), w_soll=zahl(self.v_rw, "Sollwert w", 1.0),
                dz=zahl(self.v_rdz, "Δz", 1.0), t_z=zahl(self.v_rtz, "bei t"), kz=kz,
                tp_faktor=zahl(self.v_rtp, "Tp-Faktor", 10.0),
                vs_mode=self.v_kvs.get(), sga_mode=self.v_ksga.get(),
                vf_faktor=zahl(self.v_vf_k, "T_VF-Faktor", 2.0), vf_tp_faktor=zahl(self.v_vf_tpk, "Tp-Faktor VF", 4.0),
                vf_tp=zahl(self.v_vf_tp, "Tp fest"), vf_wc=zahl(self.v_vf_wc, "ω_c fest"), vf_mode=self.v_vf.get())
            fig = br.plot_rechner_regler(res, plt)
            fig_vs = br.plot_rechner_vs(res, plt)
        except _Fertig as f:
            L, res, fig, fig_vs = f.args[0]
        except br.ToolError as e:
            messagebox.showerror(APP_TITEL, str(e))
            return
        except Exception as e:
            messagebox.showerror(APP_TITEL, f"Reglerauslegung nicht möglich:\n{e}")
            return
        c = res["c"]
        self.regler_werte = (c.Kp, c.Tn, c.Tv)
        if res.get("kas"):
            ci = res["kas"]["ci"]
            self.kas_werte = (ci.Kp, ci.Tn, ci.Tv)
        ff, sg = res.get("ff") or {}, res.get("sga") or {}
        self.komp_tf = {("vs", "statisch"): ff.get("static"), ("vs", "dynamisch"): ff.get("dyn"),
                        ("sga", "statisch"): sg.get("static"), ("sga", "dynamisch"): sg.get("dyn")}
        self.schema_spaeter()
        self.tabs.text_tab("Regler", "\n".join(L))
        self.tabs.fig_tab("Regler-Simulation", fig)
        if fig_vs is not None:
            self.tabs.fig_tab("Vorsteuerung", fig_vs)
        self.vf_res = res.get("vf")
        try:
            fig_vf = br.plot_rechner_vf(res, plt)
        except Exception:
            fig_vf = None
        if fig_vf is not None:
            self.tabs.fig_tab("Vorfilter", fig_vf)
        self.schema_spaeter()
        self.bode = res.get("bode")
        self.bode_fig = None
        self._bode_linien = []
        if self.bode is not None:
            self.bode_fig = br.plot_rechner_bode(self.bode, plt)
            self.tabs.fig_tab("Bode Regelkreis", self.bode_fig)
            m = self.bode["m"]
            if m.get("wc"):
                self.v_ablesen.set(f"Phasenreserve {br.fmt(m['pm'], 3)}° bei ω_D = {br.fmt(m['wc'], 4)} 1/s"
                                   " – für andere ω Wert eingeben + Ablesen")
            if self.v_omega.get().strip():
                self.ablesen(wechseln=False)
        self.tabs.select(2)

    def pdf(self):
        if self.regler_werte is None and self.kas_werte is None:
            a = messagebox.askyesnocancel(
                APP_TITEL, "Der Regler ist noch nicht ausgelegt – das PDF enthält dann nur die Strecke "
                           "(Ergebnis + Sprungantwort).\n\nJa = jetzt „Regler auslegen + testen“ und dann "
                           "exportieren\nNein = nur die Strecke exportieren", parent=self)
            if a is None:
                return
            if a:
                self.regler()
                self.update()
                if self.regler_werte is None and self.kas_werte is None:
                    return
        arten = {"reihe": "Reihe", "parallel": "Parallel", "gegen": "Gegenkopplung",
                 "kreis": "Regelkreis mit Regler", "formel": "Formel"}
        art = self.v_art.get()
        z = []
        for i, g in enumerate(self.zeilen, 1):
            try:
                t = g.text()
            except Exception:
                t = "?"
            nm = g.name()
            z.append(f"G{i}{' (' + nm + ')' if nm else ''}:  {t}")
        if art == "formel":
            z.append(f"Verschaltung: Formel  {self.v_formel.get().strip()}")
        elif art == "kaskade":
            z.append(f"Verschaltung: Kaskade, Messstelle innen {self.v_kinnen.get()}, "
                     f"Hilfsregler {self.v_rtyp_i.get()} / {self.v_rziel_i.get()}")
        else:
            z.append(f"Verschaltung: {arten.get(art, art)}")
        if self.regler_werte is not None or self.kas_werte is not None:
            z.append(f"Regler: {self.v_rtyp.get()} / {self.v_rziel.get()}"
                     f"{' / 20 % Überschwingen' if self.v_r20.get() else ''}"
                     f"   Kompensation VS: {self.v_kvs.get()}, SGA: {self.v_ksga.get()}")
        pdf_export(self, self.tabs, None, "",
                   "Übertragungsfunktions-Rechner", schema_cv=self.schema.cv, glieder_text="\n".join(z))

    def kopieren(self):
        if self.R is None:
            return
        n, d = br._trim(self.R.num), br._trim(self.R.den)
        s = (f"Zaehlergrad {len(n) - 1}: {br.coeff_str(n, 'b')}\n"
             f"Nennergrad {len(d) - 1}: {br.coeff_str(d, 'a')}")
        if self.R.Tt > 1e-12:
            s += f"\nTotzeit Tt = {br.fmt(self.R.Tt, 6)} s"
        self.clipboard_clear()
        self.clipboard_append(s)
        self.app.status("Koeffizienten in die Zwischenablage kopiert.")


# =============================================================================
def _oeffne(p):
    try:
        if os.name == "nt":
            os.startfile(p)               # noqa
        elif sys.platform == "darwin":
            os.system(f'open "{p}"')
        else:
            os.system(f'xdg-open "{p}" >/dev/null 2>&1 &')
    except Exception:
        pass


class App(tk.Tk):
    def __init__(self, datei=None):
        super().__init__()
        self.title(APP_TITEL)
        self.geometry("1360x860")
        self.minsize(1050, 650)
        self._stil()
        try:
            if os.name == "nt" and os.path.isfile(_ressource("boris_regler.ico")):
                self.iconbitmap(_ressource("boris_regler.ico"))
            elif os.path.isfile(_ressource("boris_regler.png")):
                self.iconphoto(True, tk.PhotoImage(file=_ressource("boris_regler.png")))
        except Exception:
            pass
        nb = ttk.Notebook(self)
        nb.pack(fill="both", expand=True, padx=6, pady=6)
        self.nb = nb
        self.datei = DateiTab(nb, self)
        self.rechner = RechnerTab(nb, self)
        nb.add(self.datei, text="  Datei auswerten  ")
        nb.add(self.rechner, text="  Übertragungsfunktions-Rechner  ")
        self.v_status = tk.StringVar()
        ttk.Label(self, textvariable=self.v_status, anchor="w", padding=(10, 2),
                  foreground="#52514e").pack(fill="x", side="bottom")
        if datei:
            self.datei.v_datei.set(datei)
            self.after(300, self.datei.start)
        self.protocol("WM_DELETE_WINDOW", self.ende)

    def _stil(self):
        st = ttk.Style(self)
        for th in ("vista", "clam"):
            if th in st.theme_names():
                st.theme_use(th)
                break
        st.configure("Accent.TButton", font=("Segoe UI", 10, "bold"), padding=6)
        st.configure("TLabelframe.Label", font=("Segoe UI", 9, "bold"))

    def status(self, s):
        self.v_status.set(s)
        self.after(5000, lambda: self.v_status.set(""))

    def ende(self):
        plt.close("all")
        self.destroy()


def main():
    if os.name == "nt":
        try:
            import ctypes
            ctypes.windll.shcore.SetProcessDpiAwareness(1)   # scharfe Schrift auf HiDPI
        except Exception:
            pass
    datei = sys.argv[1] if len(sys.argv) > 1 and os.path.isfile(sys.argv[1]) else None
    App(datei).mainloop()


if __name__ == "__main__":
    main()
