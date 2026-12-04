#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
BORIS Regler-Assistent
======================

Datei rein, Reglerwerte raus. Das Tool versteht:

  * BORIS-Systemdateien (.bsy)
      - enthaelt die Datei einen SUPERBLOCK, wird dessen .SBL als Strecke benutzt
      - sonst wird die Regelstrecke (PT1, PT2, PT1T2, PTn, Totzeit, I, P ...)
        automatisch aus der Struktur herausgesucht
  * BORIS-Superblockdateien (.sbl)
  * Tabellen / Messdaten (.txt, .csv, .dat, .tab) - z.B. aus TABFILEINPUT
    oder Tabellenausgabe: Spalte 1 = Zeit, dann Stellgroesse und Messgroessen

Was es macht:
  1. Sprungantwort(en) der Strecke bestimmen (simuliert oder gemessen)
     -> Offset und Sprunghoehe werden automatisch korrekt beruecksichtigt
  2. Kennwerte K_S, Tu, Tg, T-Summe + PTn-Modell bestimmen
  3. Bei 2 Messgroessen: Kaskade entwerfen (innen zuerst, aussen auf den
     GESCHLOSSENEN inneren Kreis), sonst einschleifiger Regelkreis
  4. Regler nach Chien/Hrones/Reswick bzw. T-Summen-Regel auslegen und
     per Simulation nachschaerfen (Ueberschwingen begrenzen)
  5. Begrenzungen + Anti-Windup empfehlen, Erreichbarkeit pruefen
  6. Bericht + Diagramme (Identifikation, Blockschaltbild, Simulation)

Benutzung:
  Windows: Datei einfach auf "Regler_Tool.bat" ziehen
  oder:    python boris_regler.py <datei> [Optionen]
           python boris_regler.py            (oeffnet Dateiauswahl)

Wichtige Optionen (alle optional):
  --ymin / --ymax     Stellbereich des inneren Reglers (z.B. 0 30)
  --sollwert W        Sollwert fuer den Test
  --sprung DU         Sprunghoehe fuer die Identifikation
  --innen NAME|NR     Messgroesse fuer den inneren Kreis erzwingen
  --aussen NAME|NR    Messgroesse fuer den aeusseren Kreis erzwingen
  --einschleifig      keine Kaskade, nur ein Regelkreis
  --regler PI|PID     Reglertyp (Standard PI)
  --ueberschwingen    "mit 20 % Ueberschwingen" statt aperiodisch
  --stoerung DZ       Groesse des Stoersprungs im Test
  --keinplot          Diagramme nur speichern, nicht anzeigen
  --optimieren        CHR-Werte per Simulation nachschaerfen (Standard: reine Lehrbuchwerte)
  --ziel stoer|fuehr  Entwurfsziel aussen / einschleifig (Standard: Kaskade fuehr, einschleifig stoer)
  --ziel-innen ...    Entwurfsziel RE_h (Standard: stoer)
  --keinsinus         Frequenzgang / Sinustests auslassen (schneller)
  --keinvs            Vorsteuerung (Kapitel 6) auslassen
  --tp T / --tp-faktor F   parasitaere Zeitkonstante der Vorsteuerung (Standard: kleinste T / 10)
  --keinsga           Stoergroessenaufschaltung (Kapitel 7) auslassen
  --stoereingang NAME|NR   welcher Superblock-Eingang die (messbare) Stoergroesse z ist
                      (Standard: Stoergenerator aus der .bsy, sonst Eingang 2)

Uebertragungsfunktionen + Vorsteuerung (automatisch):
  * G(s) jeder Strecke: exakt aus den Bloecken der .sbl/.bsy und als identifiziertes Modell
    (PTn oder PT1T2 + Totzeit), mit Koeffizienten b0.., a0.. fuer den BORIS-Block
  * Regler G_R(s), offener/geschlossener Kreis als Formel
  * Vorsteuerung: statisch (1/K) und dynamisch (1/F_RS * 1/(1+Tp s)^r), Offset-Korrektur,
    Simulation mit/ohne Vorsteuerung, Begrenzung der Summe + Anti-Windup
  * Stoergroessenaufschaltung (Kapitel 7): y = y_RE - y_SGA, F_SGA = 1/F_RS1
    - F_RS1 (Stelleingriff -> Stoerangriffspunkt) wird automatisch bestimmt als
      F_RS1 = G_y->x / G_z->x  (F_RS2 kuerzt sich heraus, spielt keine Rolle)
    - statisch (K_RS1) und dynamisch (1/F_RS1 * 1/(1+Tp s)^r), BORIS-Koeffizienten
    - Vergleich Stoersprung ohne / statisch / dynamisch + Gesamttest mit/ohne SGA
  --sinusfreq W       Kreisfrequenz fuer den Sinustest [rad/s]
  --sinusamp A        Amplitude fuer den Sinus-Fuehrungstest

Uebertragungsfunktions-Rechner (ohne Datei):
  python boris_regler.py --rechner        Glieder abfragen (P, I, D, PT1, PT1T2, PT2S, PTn, IT1,
                                          DT1, PD, PDT1, PI, PID, Totzeit, eigene UeFkt), dann
                                          Reihe / Parallel / Gegenkopplung / Regelkreis / eigene Formel
                                          -> G(s), Produktform, BORIS-Koeffizienten b0.., a0..,
                                             K bzw. K_I, Pole, T_Sigma, Tu/Tg, Sprungantwort + Bode
  python boris_regler.py --glieder "PT1 K=2 T=1; PT1 K=1 T=10" [--formel "G1*G2"]
  (auch ohne Argumente startbar -> Auswahlmenue)

Sinus / Frequenzgang (automatisch):
  * Bode-Diagramm der Strecke(n) per Sinus-Anregung, offener + geschlossener Kreis
  * Durchtrittsfrequenz, Phasenreserve, Amplitudenreserve, Bandbreite
  * Ortskurve (Nyquist), Sinustest Fuehrung + Sinus-Stoerung im Zeitbereich
  * Messdatei mit Sinus-Eingang -> Amplitudenverhaeltnis + Phase (Frequenzgang-Punkt)

Benoetigt: Python 3.9+, numpy, scipy, matplotlib
  (pip install numpy scipy matplotlib)
"""

import argparse
import copy
import math
import os
import re
import sys
from collections import deque

import numpy as np
from scipy import signal
from scipy.optimize import least_squares

_trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")

# ---------------------------------------------------------------- Farben ---
C_BLUE, C_ORANGE, C_AQUA, C_YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
C_TEXT, C_TEXT2, C_MUTED = "#0b0b0b", "#52514e", "#8a8984"
C_SURF, C_GRID, C_BOX = "#fcfcfb", "#e6e5e1", "#f1f0ec"


class ToolError(Exception):
    pass


WARN = []
VERFAHREN = "auto"   # auto: CHR, bei Tg/Tu > 25 T-Summe | chr: immer CHR | tsumme: immer T-Summen-Regel
ONLY_CHR = True   # Standard: reine Lehrbuchwerte; --optimieren schaltet das Nachschaerfen ein


def warn(msg):
    if msg not in WARN:
        WARN.append(msg)
        print("  ! " + msg)


def fmt(v, digits=4):
    if v is None:
        return "-"
    if isinstance(v, float) and (math.isinf(v) or math.isnan(v)):
        return "unbegrenzt" if math.isinf(v) else "nan"
    if v == 0:
        return "0"
    a = abs(v)
    if a >= 1e5 or a < 1e-3:
        return f"{v:.{digits - 1}e}"
    return f"{v:.{digits}g}"


# ============================================================ Dateien lesen ==
def read_text(path):
    for enc in ("utf-8", "cp1252", "latin-1"):
        try:
            with open(path, "r", encoding=enc) as f:
                return f.read()
        except UnicodeDecodeError:
            continue
    raise ToolError(f"Datei nicht lesbar: {path}")


def resolve_ref(ref, base_dir):
    """Pfad aus einer BORIS-Datei finden (oft absoluter Windows-Pfad)."""
    ref = ref.strip().strip('"')
    if ref and os.path.isfile(ref):
        return ref
    name = re.split(r"[\\/]", ref)[-1]
    for d in (base_dir, os.getcwd()):
        p = os.path.join(d, name)
        if os.path.isfile(p):
            return p
        try:
            for f in os.listdir(d):
                if f.lower() == name.lower():
                    return os.path.join(d, f)
        except OSError:
            pass
    return None


def _num(s):
    s = s.strip().strip('"').strip("'")
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        try:
            return float(s.replace(",", "."))
        except ValueError:
            return None


def load_table(path):
    """Tabellen-/Messdatei laden. Erkennt Trennzeichen, Dezimalkomma, Kopfzeile."""
    lines = [l for l in read_text(path).splitlines() if l.strip()]
    best = None
    for delim in ("\t", ";", ",", None):
        rows, header = [], None
        for line in lines:
            parts = line.split(delim) if delim else line.split()
            parts = [p for p in parts if p.strip() != ""]
            vals = [_num(p) for p in parts]
            if len(vals) >= 2 and all(v is not None for v in vals):
                rows.append(vals)
            elif not rows:
                header = [p.strip().strip('"') for p in parts]
        if not rows:
            continue
        lens = [len(r) for r in rows]
        L = max(set(lens), key=lens.count)
        rows = [r for r in rows if len(r) == L]
        score = len(rows) * L
        if best is None or score > best[0]:
            best = (score, header, np.array(rows, float), L)
    if best is None:
        raise ToolError(f"Keine Zahlenspalten gefunden in {path}")
    _, header, data, L = best
    if header and len(header) == L:
        names = header
    else:
        names = ["Zeit"] + [f"Spalte {i + 1}" for i in range(1, L)]
    return names, data


# ========================================================= BSY / SBL parsen ==
class RawBlock:
    def __init__(self, idx, tid, typ, name, nin, nout, params):
        self.idx, self.tid, self.typ, self.name = idx, tid, typ, name
        self.nin, self.nout, self.params = nin, nout, params

    def line(self, i):
        if i >= len(self.params):
            return []
        out = []
        for tok in self.params[i].split():
            try:
                out.append(float(tok))
            except ValueError:
                pass
        return out


def parse_bsy(path):
    lines = read_text(path).splitlines()
    secs, cur = [], None
    for ln in lines:
        m = re.match(r"^\[(.+?)\]\s*$", ln.strip())
        if m:
            cur = [m.group(1), []]
            secs.append(cur)
        elif cur is not None:
            cur[1].append(ln)
    blocks, conns, sim = {}, [], {"tend": None, "dt": None, "ports": None}
    for title, body in secs:
        if title == "File Access":
            rest = [l.strip() for l in body[2:] if l.strip() and not l.lstrip().startswith("!")]
            try:
                if rest:
                    nin, nout = (int(v) for v in rest[0].split()[:2])
                    pins, pouts, k = [], [], 1
                    for j in range(nin + nout):
                        nm = rest[k]
                        b, p = (int(v) for v in rest[k + 1].split()[:2])
                        (pins if j < nin else pouts).append((nm, b, p))
                        k += 2
                    sim["ports"] = (pins, pouts)
            except (ValueError, IndexError):
                warn(f"{os.path.basename(path)}: Superblock-Portliste nicht lesbar")
        if re.match(r"Block #\d+$", title):
            try:
                idx = int(title.split("#")[1])
                head = body[0].split(None, 1)
                tid = int(head[0])
                typ = head[1].strip().upper() if len(head) > 1 else ""
                blocks[idx] = RawBlock(idx, tid, typ, body[1].strip(),
                                       int(body[3].split()[0]), int(body[4].split()[0]),
                                       body[6:])
            except (IndexError, ValueError):
                warn(f"{os.path.basename(path)}: Block '{title}' konnte nicht gelesen werden")
        elif re.match(r"Connection #\d+$", title):
            f = body[0].split()
            conns.append((int(f[0]), int(f[1]), int(f[2]), int(f[3])))
        elif title == "Simulation Parameters":
            f = body[0].split()
            sim["tend"], sim["dt"] = float(f[0]), float(f[1])
    if not blocks:
        raise ToolError(f"{os.path.basename(path)} sieht nicht nach einer BORIS-Datei aus")
    return blocks, conns, sim


# ============================================================ Blockmodelle ===
class BBase:
    feed = True        # Ausgang haengt im selben Schritt vom Eingang ab
    stateful = False
    kind = "?"

    def __init__(self, name, nin, nout):
        self.name, self.nin, self.nout = name, nin, nout
        self.out = [0.0] * max(nout, 1)

    def output(self):
        pass

    def compute(self, t, u):
        pass

    def update(self, t, u, dt):
        pass


class BLTI(BBase):
    stateful = True

    def __init__(self, name, num, den, dt, desc, avg=False):
        """avg=True: Ausgang = exakter Mittelwert ueber den Zeitschritt (fuer Bloecke mit
        Durchgriff/schnellen Polen wie die dynamische Vorsteuerung - erhaelt die Impulsflaeche)."""
        super().__init__(name, 1, 1)
        self.desc = desc
        self._num, self._den = list(np.atleast_1d(num)), list(np.atleast_1d(den))
        A, B, C, D = signal.tf2ss(num, den)
        if A.size == 0:
            self.static, self.Ad = float(np.atleast_2d(D)[0, 0]), None
            self.feed = True
        else:
            Ad, Bd, Cd, Dd, _ = signal.cont2discrete((A, B, C, D), dt, method="zoh")
            self.Ad, self.Bd, self.Cd = Ad, Bd[:, 0], Cd[0]
            self.Dd = float(Dd[0, 0])
            if avg:
                from scipy.linalg import expm
                nx = A.shape[0]
                M = np.zeros((3 * nx, 3 * nx))
                M[:nx, :nx] = A
                M[:nx, nx:2 * nx] = np.eye(nx)
                M[nx:2 * nx, 2 * nx:] = np.eye(nx)
                E = expm(M * dt)
                F1, F2 = E[:nx, nx:2 * nx], E[:nx, 2 * nx:]
                # y_mittel = C (F1 x + F2 B u)/dt + D u
                self.Cd = (C[0] @ F1) / dt
                self.Dd = float((C[0] @ F2 @ B[:, 0]) / dt + D[0, 0])
            self.x = np.zeros(A.shape[0])
            self.feed = abs(self.Dd) > 1e-14

    def output(self):
        self.out[0] = float(self.Cd @ self.x)

    def compute(self, t, u):
        if self.Ad is None:
            self.out[0] = self.static * u[0]
        else:
            self.out[0] = float(self.Cd @ self.x + self.Dd * u[0])

    def update(self, t, u, dt):
        if self.Ad is not None:
            self.x = self.Ad @ self.x + self.Bd * u[0]


class BPT1(BBase):
    """PT1 skalar (schneller als allgemeines LTI)."""
    stateful = True
    feed = False

    def __init__(self, name, K, T, dt):
        super().__init__(name, 1, 1)
        self.K, self.a = K, math.exp(-dt / T)
        self.y = 0.0
        self.desc = f"PT1  K={fmt(K)}  T={fmt(T)} s"

    def output(self):
        self.out[0] = self.y

    def update(self, t, u, dt):
        self.y = self.a * self.y + (1 - self.a) * self.K * u[0]


class BDelay(BBase):
    stateful = True
    feed = False

    def __init__(self, name, K, Tt, dt):
        super().__init__(name, 1, 1)
        self.K, self.n = K, int(round(Tt / dt))
        if self.n < 1:
            self.feed = True
        self.buf = deque([0.0] * max(self.n, 1))
        self.desc = f"Totzeit  Tt={fmt(Tt)} s"

    def output(self):
        self.out[0] = self.K * self.buf[0]

    def compute(self, t, u):
        self.out[0] = self.K * u[0]

    def update(self, t, u, dt):
        if self.n >= 1:
            self.buf.popleft()
            self.buf.append(u[0])


class BInt(BBase):
    stateful = True
    feed = False

    def __init__(self, name, Ti, y0, lo, hi):
        super().__init__(name, 1, 1)
        self.Ti, self.y, self.lo, self.hi = Ti, y0, lo, hi
        self.desc = f"I  Ti={fmt(Ti)} s"

    def output(self):
        self.out[0] = self.y

    def update(self, t, u, dt):
        self.y = min(max(self.y + dt * u[0] / self.Ti, self.lo), self.hi)


class Ctrl:
    """PID in BORIS-Form  y = Kp*(e + 1/Tn*Int(e) + Tv*de/dt), Begrenzung,
    Anti-Windup-Halt."""

    def __init__(self, Kp, Tn=None, Tv=None, lo=-math.inf, hi=math.inf, T1=None,
                 typ=None, i0=0.0):
        self.Kp, self.Tn, self.Tv = Kp, Tn, Tv
        self.lo, self.hi, self.T1 = lo, hi, T1
        self.typ = typ or ("P" + ("I" if Tn else "") + ("D" if Tv else ""))
        self.I, self.xf, self.sat = i0, None, 0
        self.method, self.note = "", ""
        self.bias = 0.0     # Vorsteuer-Anteil y_VS, wird VOR der Begrenzung addiert

    def reset(self, i0=0.0):
        self.I, self.xf, self.sat = i0, None, 0

    def eval(self, e, dt):
        d = 0.0
        if self.Tv:
            T1 = max(self.T1 or 0.0, dt)
            if self.xf is None:
                self.xf = e
            d = self.Kp * self.Tv * (e - self.xf) / T1
        v = self.Kp * e + self.I + d + self.bias
        y = min(max(v, self.lo), self.hi)
        self.sat = 1 if v > self.hi else (-1 if v < self.lo else 0)
        return y, v

    def commit(self, e, dt, hold=False):
        if self.Tv:
            T1 = max(self.T1 or 0.0, dt)
            self.xf += (e - self.xf) * (1 - math.exp(-dt / T1))
        if self.Tn and not hold:
            inc = self.Kp * dt / self.Tn * e
            if not ((self.sat == 1 and inc > 0) or (self.sat == -1 and inc < 0)):
                self.I += inc

    def step(self, e, dt, hold=False):
        y, _ = self.eval(e, dt)
        self.commit(e, dt, hold)
        return y

    def copy(self):
        return copy.deepcopy(self)


class BPID(BBase):
    stateful = True
    feed = True

    def __init__(self, name, ctrl):
        super().__init__(name, 1, 1)
        self.c = ctrl
        self.desc = f"{ctrl.typ}  Kp={fmt(ctrl.Kp)}"

    def compute(self, t, u):
        self.out[0], _ = self.c.eval(u[0], self._dt)

    def update(self, t, u, dt):
        self.c.commit(u[0], dt)


class BGain(BBase):
    def __init__(self, name, K):
        super().__init__(name, 1, 1)
        self.K = K
        self.desc = f"P  K={fmt(K)}"

    def compute(self, t, u):
        self.out[0] = self.K * u[0]


class BComp(BBase):
    def __init__(self, name):
        super().__init__(name, 2, 1)

    def compute(self, t, u):
        self.out[0] = u[0] - u[1]


class BSum(BBase):
    def __init__(self, name, nin, signs=None):
        super().__init__(name, nin, 1)
        self.signs = signs or [1.0] * nin

    def compute(self, t, u):
        self.out[0] = sum(sg * v for sg, v in zip(self.signs, u))


class BPass(BBase):
    def __init__(self, name, nin=1, nout=1):
        super().__init__(name, nin, nout)

    def compute(self, t, u):
        self.out[0] = u[0] if u else 0.0


class BSat(BBase):
    def __init__(self, name, lo, hi):
        super().__init__(name, 1, 1)
        self.lo, self.hi = lo, hi
        self.desc = f"Begrenzer  {fmt(lo)} ... {fmt(hi)}"

    def compute(self, t, u):
        self.out[0] = min(max(u[0], self.lo), self.hi)


class BSwitch(BBase):
    """Analogschalter: Steuereingang (2) != 0 -> Eingang 1, sonst Eingang 3."""

    def __init__(self, name):
        super().__init__(name, 3, 1)

    def compute(self, t, u):
        self.out[0] = u[0] if abs(u[1]) > 0.5 else u[2]


class BConst(BBase):
    def __init__(self, name, c):
        super().__init__(name, 0, 1)
        self.out[0] = c

    def compute(self, t, u):
        pass


class BExt(BBase):
    def __init__(self, name):
        super().__init__(name, 0, 1)
        self.val = 0.0

    def compute(self, t, u):
        self.out[0] = self.val


class BGen(BBase):
    def __init__(self, name, rb):
        super().__init__(name, 0, 1)
        l0, l1, l2, l3 = rb.line(0), rb.line(1), rb.line(2), rb.line(3)
        self.typ = int(l0[0]) if l0 else 1
        self.amp, self.off, self.td = (l1 + [1, 0, 0])[:3] if len(l1) >= 3 else (1.0, 0.0, 0.0)
        self.w, self.ph = (l2 + [1, 0])[:2]
        self.TW, self.TP = (l3 + [1e5, 1e5])[:2]
        if self.typ not in (0, 1):
            warn(f"Generator '{name}': Typ {self.typ} nicht nachgebildet, wird als Sprung behandelt")

    def compute(self, t, u):
        if t < self.td - 1e-12:
            self.out[0] = self.off
        elif self.typ == 0:
            self.out[0] = self.off + self.amp * math.sin(self.w * t + math.radians(self.ph))
        elif self.typ == 1:
            tau = (t - self.td) % self.TP if self.TP > 0 else 0.0
            self.out[0] = self.off + (self.amp if tau < self.TW else 0.0)
        else:
            self.out[0] = self.off + self.amp


class BTab(BBase):
    def __init__(self, name, path, nout):
        super().__init__(name, 0, nout)
        names, data = load_table(path)
        self.t = data[:, 0]
        self.cols = [data[:, k + 1] for k in range(min(nout, data.shape[1] - 1))]

    def compute(self, t, u):
        for k, c in enumerate(self.cols):
            self.out[k] = float(np.interp(t, self.t, c))


class BSink(BBase):
    def __init__(self, name, nin):
        super().__init__(name, nin, 0)
        self.rec = []

    def compute(self, t, u):
        self.rec.append([t] + list(u))


TRANSFER = {"PT1", "PT2", "PT1T2", "PTN", "TOTZEIT", "I", "P", "ÜFKT", "UFKT"}
CTRL_TYPES = {"PID", "P", "I"}
KNOWN = TRANSFER | {"PID", "VERGLEICHSGLIED", "BEGRENZER", "ANASWITCH2", "VERKNUEPFER", "CONST", "GENERATOR",
                    "LABEL", "TABFILEINPUT", "ZEITVERLAUF", "STATICPLOT", "TEXT",
                    "SUPERBLOCK"}


def make_block(rb, dt, base_dir, tc):
    """RawBlock -> Simulationsblock, mit exakter Uebertragungsfunktion (b.tf) wo moeglich."""
    b = _make_block(rb, dt, base_dir, tc)
    if b is None or isinstance(b, str):
        return b
    T = rb.typ
    p = rb.line(1)
    try:
        if isinstance(b, BLTI):
            b.tf = (list(b._num), list(b._den), 0.0)
        elif isinstance(b, BPT1):
            b.tf = ([p[0]], [p[1], 1.0], 0.0)
        elif isinstance(b, BDelay):
            b.tf = ([p[0]], [1.0], p[1])
        elif isinstance(b, BInt):
            b.tf = ([1.0], [p[0], 0.0], 0.0)
        elif isinstance(b, BGain):
            b.tf = ([b.K], [1.0], 0.0)
        elif isinstance(b, (BSat, BPass)) or T == "LABEL":
            b.tf = ([1.0], [1.0], 0.0)
    except (IndexError, AttributeError):
        pass
    return b


def _make_block(rb, dt, base_dir, tc):
    """RawBlock -> Simulationsblock. tc: Liste fuer Zeitkonstanten."""
    T, name = rb.typ, rb.name
    p = rb.line(1)
    if rb.tid == 0 or T == "TEXT":
        return None
    if rb.tid == 328 or T.endswith("FKT"):
        # s-Uebertragungsfunktion: Zeile 1 = Zaehlergrad Nennergrad, dann b0..bm, a0..an (aufsteigend)
        nums = []
        for ln in rb.params[1:]:
            for tok in ln.split():
                try:
                    nums.append(float(tok))
                except ValueError:
                    pass
        m, n = int(nums[0]), int(nums[1])
        b = nums[2:3 + m]
        a = nums[3 + m:4 + m + n]
        if len(b) != m + 1 or len(a) != n + 1:
            raise ToolError(f"Ue-Funktion '{name}' nicht lesbar")
        num, den = b[::-1], a[::-1]
        while len(den) > 1 and den[0] == 0:
            den = den[1:]
        poles = np.roots(den) if len(den) > 1 else []
        for p_ in poles:
            if abs(p_) > 1e-12:
                tc.append(1.0 / abs(p_))
            else:
                tc.append(1.0)
        Ts = [1.0 / abs(p_) for p_ in poles if abs(p_) > 1e-12]
        K = (b[0] / a[0]) if a[0] != 0 else math.inf
        desc = (f"Ue-Fkt  {fmt(b[0])}/(" + " + ".join(
            f"{fmt(c)}" + ("" if i == 0 else (" s" if i == 1 else f" s^{i}")) for i, c in enumerate(a) if c != 0)
            + ")" + (f"  = K={fmt(K)}, T = " + ", ".join(f"{fmt(t)} s" for t in sorted(Ts, reverse=True))
                     if m == 0 and np.all(np.isreal(poles)) else ""))
        return BLTI(name, num, den, dt, desc)
    if T == "PT1":
        K, Tc = p[0], p[1]
        tc.append(Tc)
        if len(p) > 2 and p[2] != 0:
            warn(f"PT1 '{name}': 3. Parameter = {fmt(p[2])} wird ignoriert (Anfangswert 0 angenommen)")
        return BPT1(name, K, Tc, dt)
    if T == "PT2":
        K, D, Tc = p[0], p[1], p[2]
        tc.extend([Tc, 2 * D * Tc])
        warn("PT2-Block: Parameterreihenfolge K, D, T angenommen - bitte einmal mit BORIS vergleichen")
        return BLTI(name, [K], [Tc * Tc, 2 * D * Tc, 1], dt, f"PT2  K={fmt(K)}  D={fmt(D)}  T={fmt(Tc)} s")
    if T == "PT1T2":
        K, T1, T2 = p[0], p[1], p[2]
        tc.extend([T1, T2])
        return BLTI(name, [K], np.polymul([T1, 1], [T2, 1]), dt,
                    f"PT1T2  K={fmt(K)}  T1={fmt(T1)} s  T2={fmt(T2)} s")
    if T == "PTN":
        K, Tc, n = p[0], p[1], int(round(p[2]))
        tc.extend([Tc] * n)
        den = np.poly1d([1.0])
        for _ in range(n):
            den = den * np.poly1d([Tc, 1])
        return BLTI(name, [K], den.coeffs, dt, f"PT{n}  K={fmt(K)}  T={fmt(Tc)} s")
    if T == "TOTZEIT":
        tc.append(p[1])
        return BDelay(name, p[0], p[1], dt)
    if T == "I":
        tc.append(p[0])
        return BInt(name, p[0], p[1], p[2], p[3])
    if T == "P":
        return BGain(name, rb.line(0)[0])
    if T == "PID":
        Kp, Tn, Tv, T1 = (p + [1, 1, 0, 0])[:4]
        l2, fl = rb.line(2), rb.line(3)
        lo, hi = (l2[1], l2[2]) if len(l2) >= 3 else (-math.inf, math.inf)
        lo = -math.inf if lo <= -1e30 else lo
        hi = math.inf if hi >= 1e30 else hi
        useP, useI, useD = [bool(v) for v in (fl + [1, 1, 0])[:3]]
        c = Ctrl(Kp if useP else 0.0, Tn if useI else None, Tv if useD else None, lo, hi, T1)
        b = BPID(name, c)
        b._dt = dt
        return b
    if T == "VERGLEICHSGLIED":
        return BComp(name)
    if T == "VERKNUEPFER":
        mode = rb.line(0)
        if mode and mode[0] != 0:
            warn(f"Verknuepfer '{name}': Modus {int(mode[0])} - als Summe nachgebildet")
        flags = rb.line(1)
        signs = [(-1.0 if (i < len(flags) and flags[i] == 1) else 1.0) for i in range(rb.nin)]
        return BSum(name, rb.nin, signs)
    if T == "BEGRENZER":
        l0 = rb.line(0)
        return BSat(name, l0[0], l0[1])
    if T == "ANASWITCH2":
        return BSwitch(name)
    if T == "CONST":
        return BConst(name, rb.line(0)[0])
    if T == "GENERATOR":
        return BGen(name, rb)
    if T == "LABEL":
        return BPass(name)
    if T == "TABFILEINPUT":
        ref = resolve_ref(rb.params[0], base_dir)
        if not ref:
            raise ToolError(f"Tabellendatei nicht gefunden: {rb.params[0].strip()}\n"
                            "   -> lege sie in denselben Ordner wie die .bsy")
        return BTab(name, ref, rb.nout)
    if T in ("ZEITVERLAUF", "STATICPLOT"):
        return BSink(name, rb.nin)
    return "UNKNOWN"


class Graph:
    def __init__(self):
        self.blocks, self.conns = {}, []
        self.port_in, self.port_out = [], []
        self.tc = []
        self.sinks = []
        self.existing = None

    def add(self, key, blk):
        self.blocks[key] = blk
        return key

    def conn(self, s, sp, d, dp):
        self.conns.append((s, sp, d, dp))


def load_graph(path, dt, top=True, prefix="", depth=0):
    """BORIS-Datei laden, Superbloecke rekursiv einbauen."""
    if depth > 8:
        raise ToolError("Superblock-Verschachtelung zu tief")
    raw, conns, simp = parse_bsy(path)
    base = os.path.dirname(os.path.abspath(path))
    G = Graph()
    sbmap = {}
    unknown_in, unknown_out = [], []
    for idx in sorted(raw):
        rb, key = raw[idx], prefix + str(idx)
        if rb.typ == "SUPERBLOCK":
            ref = resolve_ref(rb.params[0], base)
            if not ref:
                raise ToolError(f"Superblock-Datei nicht gefunden: {rb.params[0].strip()}\n"
                                "   -> lege die .SBL in denselben Ordner wie die .bsy")
            sub = load_graph(ref, dt, False, key + "/", depth + 1)
            G.blocks.update(sub.blocks)
            G.conns.extend(sub.conns)
            G.tc.extend(sub.tc)
            G.sinks.extend(sub.sinks)
            sbmap[key] = sub
            continue
        b = make_block(rb, dt, base, G.tc)
        if b is None:
            continue
        if b == "UNKNOWN":
            if rb.nin == 0 and rb.nout >= 1:
                b = BPass(rb.name or rb.typ, 1, 1)
                unknown_in.append(key)
            elif rb.nin >= 1 and rb.nout == 0:
                b = BPass(rb.name or rb.typ, 1, 1)
                unknown_out.append(key)
            else:
                raise ToolError(f"Blocktyp '{rb.typ}' ({os.path.basename(path)}) wird noch nicht "
                                "unterstuetzt - schick mir die Datei, dann baue ich ihn ein.")
        if isinstance(b, BSink):
            G.sinks.append(key)
        G.add(key, b)

    # Superblock-Ports: Portliste aus dem Dateikopf (BORIS-Format), sonst Heuristik
    G.port_names = None
    if simp.get("ports"):
        pins, pouts = simp["ports"]
        G.port_in, G.port_out, G.port_names = [], [], ([n for n, _, _ in pins], [n for n, _, _ in pouts])
        for j, (nm, b, p) in enumerate(pins):
            k = f"{prefix}in{j}"
            G.add(k, BPass(nm, 1, 1))
            G.port_in.append(k)
            if prefix + str(b) in G.blocks:
                G.conn(k, 0, prefix + str(b), p - 1)
        for j, (nm, b, p) in enumerate(pouts):
            k = f"{prefix}out{j}"
            G.add(k, BPass(nm, 1, 1))
            G.port_out.append(k)
            if prefix + str(b) in G.blocks:
                G.conn(prefix + str(b), p - 1, k, 0)
    elif unknown_in or unknown_out:
        G.port_in, G.port_out = unknown_in, unknown_out
    else:
        has_in = {d for (_, _, d, _) in conns}
        has_out = {s for (s, _, _, _) in conns}
        labels = [i for i in sorted(raw) if raw[i].typ == "LABEL"]
        G.port_in = [prefix + str(i) for i in labels if i not in has_in]
        G.port_out = [prefix + str(i) for i in labels if i not in has_out]

    for (s, sp, d, dp) in conns:
        sk, dk = prefix + str(s), prefix + str(d)
        if sk in sbmap:
            outs = sbmap[sk].port_out
            if sp - 1 >= len(outs):
                raise ToolError("Superblock-Ausgang nicht zuordenbar - Port-Bloecke im SBL unbekannt")
            sk, sp = outs[sp - 1], 1
        if dk in sbmap:
            ins = sbmap[dk].port_in
            if dp - 1 >= len(ins):
                raise ToolError("Superblock-Eingang nicht zuordenbar - Port-Bloecke im SBL unbekannt")
            dk, dp = ins[dp - 1], 1
        if sk in G.blocks and dk in G.blocks:
            G.conn(sk, sp - 1, dk, dp - 1)
    return G


class Engine:
    def __init__(self, G, dt):
        self.G, self.dt, self.t = G, dt, 0.0
        inmap = {k: [None] * b.nin for k, b in G.blocks.items()}
        for (s, sp, d, dp) in G.conns:
            if dp < len(inmap[d]):
                inmap[d][dp] = (G.blocks[s], sp)
        self.inmap = inmap
        feed = [k for k, b in G.blocks.items() if b.feed]
        deps = {k: set() for k in feed}
        for (s, sp, d, dp) in G.conns:
            if d in deps and s in deps:
                deps[d].add(s)
        order, ready = [], [k for k in feed if not deps[k]]
        while ready:
            k = ready.pop()
            order.append(k)
            for k2 in feed:
                if k in deps[k2]:
                    deps[k2].discard(k)
                    if not deps[k2] and k2 not in order and k2 not in ready:
                        ready.append(k2)
        if len(order) != len(feed):
            raise ToolError("Algebraische Schleife im Modell (Rueckkopplung ohne Verzoegerung)")
        self.nonfeed = [G.blocks[k] for k, b in G.blocks.items() if not b.feed]
        self.feedl = [(G.blocks[k], inmap[k]) for k in order]
        self.statel = [(b, inmap[k]) for k, b in G.blocks.items() if b.stateful]

    @staticmethod
    def _u(refs):
        return [r[0].out[r[1]] if r is not None else 0.0 for r in refs]

    def step(self):
        for b in self.nonfeed:
            b.output()
        for b, refs in self.feedl:
            b.compute(self.t, self._u(refs))
        for b, refs in self.statel:
            b.update(self.t, self._u(refs), self.dt)
        self.t += self.dt


# ================================================================ Strecke ===
class Plant:
    """Einheitliche Schnittstelle: step(u_liste) -> Ausgaenge."""

    def __init__(self, G, dt, in_names, out_names, source):
        self.G, self.dt = G, dt
        self.eng = Engine(G, dt)
        self.ext = [G.blocks[k] for k in G.port_in]
        self.taps = [G.blocks[k] for k in G.port_out]
        self.in_names, self.out_names = in_names, out_names
        self.n_in = len(self.ext)
        self.source = source
        tcs = [t for t in G.tc if t > 0]
        self.Tmin = min(tcs) if tcs else 1.0
        self.Tsum = sum(tcs) if tcs else 1.0
        self.last = [0.0] * len(self.taps)
        self.default_cascade = len(self.taps) >= 2
        self.descs = []
        self.fixed = {}

    def step(self, u):
        if self.fixed:
            u = list(u)
            for i, v in self.fixed.items():
                u[i] = v
        for b, v in zip(self.ext, u):
            b.val = v
        self.eng.step()
        self.last = [b.out[0] for b in self.taps]
        return self.last

    def run(self, u, n):
        out = np.empty((n, len(self.taps)))
        for k in range(n):
            out[k] = self.step(u)
        return out


def choose_dt(Tmin, Tsum, horizon_factor=12.0, max_steps=25000):
    horizon = horizon_factor * Tsum
    dt = Tmin / 25.0
    if horizon / dt > max_steps:
        dt = horizon / max_steps
    return dt, horizon


def plant_from_sbl(path):
    G0 = load_graph(path, 1.0)
    tcs = [t for t in G0.tc if t > 0] or [1.0]
    dt, _ = choose_dt(min(tcs), sum(tcs))
    G = load_graph(path, dt)
    if not G.port_in or not G.port_out:
        raise ToolError("Im Superblock konnten keine Ein-/Ausgaenge erkannt werden.\n"
                        "   Schick mir die .SBL-Datei, dann passe ich den Port-Erkenner an.")
    for k in G.port_in:
        old = G.blocks[k]
        G.blocks[k] = BExt(old.name)
    G.conns = [c for c in G.conns if c[2] not in G.port_in]
    if getattr(G, "port_names", None):
        in_names, out_names = G.port_names
    else:
        in_names = [G.blocks[k].name for k in G.port_in]
        out_names = [G.blocks[k].name for k in G.port_out]
    P = Plant(G, dt, in_names, out_names, f"Superblock {os.path.basename(path)}")
    P.descs = [b.desc for b in G.blocks.values() if hasattr(b, "desc") and not isinstance(b, BPID)]
    return P


def plant_from_bsy(path):
    raw, conns, sim = parse_bsy(path)
    base = os.path.dirname(os.path.abspath(path))
    succ, pred = {i: [] for i in raw}, {i: [] for i in raw}
    inport = {}
    for (s, sp, d, dp) in conns:
        if s in raw and d in raw:
            succ[s].append(d)
            pred[d].append(s)
            inport[(d, dp)] = s
    sbs = [i for i in sorted(raw) if raw[i].typ == "SUPERBLOCK"]
    if sbs:
        def _typ(k):
            return raw[k].typ if k in raw else ""

        def _is_casc(i):
            ki = inport.get((i, 1))
            c1 = inport.get((ki, 1)) if ki is not None else None
            return _typ(ki) == "PID" and _typ(c1) == "VERGLEICHSGLIED" and _typ(inport.get((c1, 1))) == "PID"

        fed = [i for i in sbs if _typ(inport.get((i, 1))) == "PID"]
        fed.sort(key=lambda i: not _is_casc(i))
        sb = fed[0] if fed else sbs[0]
        ref = resolve_ref(raw[sb].params[0], base)
        if not ref:
            raise ToolError(f"Superblock-Datei nicht gefunden: {raw[sb].params[0].strip()}\n"
                            "   -> lege die .SBL in denselben Ordner wie die .bsy")
        print(f"  Superblock gefunden -> Strecke = {os.path.basename(ref)}")
        P = plant_from_sbl(ref)
        P.staticplot = any(raw[k].typ == "STATICPLOT" for k in raw)
        # vorhandene Regler (zum Vergleich) einsammeln - einschleifig UND kaskadiert, falls beides da ist
        _, _, simtop = parse_bsy(path)
        P.file_tend = simtop.get("tend")
        for sbk in fed or [sb]:
            try:
                ki = inport.get((sbk, 1))
                if ki is None or raw[ki].typ != "PID":
                    continue
                ci = make_block(raw[ki], P.dt, base, []).c
                ci.method = f"aus Datei ({raw[ki].name})"
                cmp_ = inport.get((ki, 1))
                ko = inport.get((cmp_, 1)) if cmp_ is not None and raw[cmp_].typ == "VERGLEICHSGLIED" else None
                if ko is not None and raw[ko].typ == "PID":
                    co = make_block(raw[ko], P.dt, base, []).c
                    co.method = f"aus Datei ({raw[ko].name})"
                    if getattr(P, "existing_casc", None) is None:
                        P.existing_casc = (ci, co)
                    cmp2 = inport.get((ko, 1))
                    g = inport.get((cmp2, 1)) if cmp2 is not None else None
                else:
                    if getattr(P, "existing", None) is None:
                        P.existing = ci
                    g = inport.get((cmp_, 1)) if cmp_ is not None else None
                if g is not None and raw[g].typ == "GENERATOR" and getattr(P, "file_w", None) is None:
                    l1 = raw[g].line(1)
                    P.file_w = l1[0] + l1[1]
                # Stoergenerator auf einem Stoereingang des Superblocks
                for port in range(2, P.n_in + 1):
                    gz = inport.get((sbk, port))
                    if gz is not None and raw[gz].typ == "GENERATOR" and getattr(P, "file_z", None) is None:
                        l1 = raw[gz].line(1)
                        if len(l1) >= 3 and l1[0] != 0:
                            P.file_z = (port - 1, l1[0], l1[2])
            except Exception:
                continue
        return P, None

    ctrl = [k for k in sorted(raw) if raw[k].typ in CTRL_TYPES
            and any(raw[s].typ == "VERGLEICHSGLIED" for s in pred[k])]
    # Kaskaden erkennen: Regler_aussen -> Vergleicher -> Regler_innen
    kaskaden = []
    for co in ctrl:
        for v in succ[co]:
            if raw[v].typ == "VERGLEICHSGLIED":
                for ci in succ[v]:
                    if ci in ctrl and ci != co:
                        kaskaden.append((co, v, ci))
    if kaskaden:
        # innerer Regler der (ersten) Kaskade zuerst - er steuert die Strecke direkt
        ci0 = kaskaden[0][2]
        ctrl = [ci0] + [k for k in ctrl if k != ci0]
    else:
        # Regler, deren Ausgang (ggf. ueber Verknuepfer) direkt auf ein Streckenglied geht, zuerst
        def _direkt(k):
            return any(raw[d].typ in TRANSFER or raw[d].typ == "VERKNUEPFER" for d in succ[k])
        ctrl = sorted(ctrl, key=lambda k: not _direkt(k))
    start = None
    if ctrl:
        nxt = [d for d in succ[ctrl[0]] if raw[d].typ in TRANSFER]
        start = nxt[0] if nxt else None
        if start is None:
            # Regler -> Verknuepfer (z.B. y_RE + y_VS / - y_SGA) -> Strecke
            cur, seen = ctrl[0], set()
            while start is None and cur not in seen:
                seen.add(cur)
                sm = [d for d in succ[cur] if raw[d].typ == "VERKNUEPFER"]
                # auch ein Vergleichsglied als Summierstelle (y_RE an "+", z.B. y_SGA an "−"),
                # solange es kein Regelkreis-Vergleicher ist (sein Ausgang geht auf keinen Regler)
                sm += [d for d in succ[cur] if raw[d].typ == "VERGLEICHSGLIED"
                       and any(a_ == cur and d_ == d and dp_ == 1 for (a_, ap_, d_, dp_) in conns)
                       and not any(raw[x].typ in CTRL_TYPES for x in succ[d])]
                tr = [d for d in succ[cur] if raw[d].typ in TRANSFER]
                if tr:
                    start = tr[0]
                elif sm:
                    cur = sm[0]
                    others = [s_ for s_ in pred[cur] if s_ != ctrl[0] and s_ not in seen]
                    if others:
                        print("  Verknuepfer vor der Strecke: weitere Eingaenge "
                              f"({', '.join(raw[o].name for o in others)}) = Vorsteuerung/Aufschaltung, "
                              "fuer die Streckenanalyse ignoriert")
                else:
                    break
    if start is None:
        cands = [k for k in sorted(raw) if raw[k].typ in TRANSFER
                 and any(raw[s].typ in ("GENERATOR", "CONST") for s in pred[k])]
        start = cands[0] if cands else None
    if start is None:
        tabs = [k for k in sorted(raw) if raw[k].typ == "TABFILEINPUT"]
        if tabs:
            ref = resolve_ref(raw[tabs[0]].params[0], base)
            if ref:
                print(f"  Keine Modellstrecke, aber Tabellendatei -> {os.path.basename(ref)}")
                return None, ref
        raise ToolError("Keine Regelstrecke in der Datei gefunden (PT1/PT2/PTn/Totzeit ...)")

    # Vergleicher des Regelkreises (Eingang des Reglers) - dort endet die Strecke
    loop_cmp = {s for s in pred[ctrl[0]] if raw[s].typ == "VERGLEICHSGLIED"} if ctrl else set()
    if kaskaden:
        loop_cmp |= {s for s in pred[kaskaden[0][0]] if raw[s].typ == "VERGLEICHSGLIED"}
    SUMS = ("VERKNUEPFER", "VERGLEICHSGLIED")
    chain = [start]
    while True:
        nxt = [d for d in succ[chain[-1]] if d not in chain and d not in loop_cmp
               and (raw[d].typ in TRANSFER or raw[d].typ in SUMS)]
        if len(nxt) != 1:
            break
        chain.append(nxt[0])
    while chain and raw[chain[-1]].typ in SUMS:     # Strecke endet nicht auf einer Summe
        chain.pop()

    G0tc = []
    for k in chain:
        make_block(raw[k], 1.0, base, G0tc)
    tcs = [t for t in G0tc if t > 0] or [1.0]
    dt, _ = choose_dt(min(tcs), sum(tcs))
    G = Graph()
    G.add("u", BExt("y"))
    G.port_in = ["u"]
    in_names = ["y"]
    zgens = []
    prev = "u"
    prev_raw = None
    descs, names = [], []
    for k in chain:
        b = make_block(raw[k], dt, base, G.tc)
        G.add(str(k), b)
        if raw[k].typ in SUMS:
            # Stoerangriff zwischen Streckenteilen (Kapitel 7): Kette an ihrem Port, uebrige
            # Eingaenge (Generator/Konstante) werden Stoereingaenge der Strecke
            for dp in range(1, raw[k].nin + 1):
                src = inport.get((k, dp))
                if src == prev_raw:
                    G.conn(prev, 0, str(k), dp - 1)
                elif src is not None and raw[src].typ not in ("GENERATOR", "CONST"):
                    warn(f"Verknuepfer '{raw[k].name}': Eingang {dp} kommt von '{raw[src].name}' "
                         f"({raw[src].typ}) - kein Stoergenerator, fuer die Strecke ignoriert")
                elif src is not None:
                    zn = raw[src].name if raw[src].name.upper() != raw[src].typ else f"z{len(in_names)}"
                    key = f"z{len(in_names)}"
                    G.add(key, BExt(zn))
                    G.port_in.append(key)
                    in_names.append(zn)
                    G.conn(key, 0, str(k), dp - 1)
                    if raw[src].typ == "GENERATOR":
                        zgens.append((len(in_names) - 1, src))
                    elif raw[src].typ == "CONST":
                        warn(f"Konstante '{raw[src].name}' am Stoerangriff wird als Stoereingang "
                             f"'{zn}' behandelt (Wert {fmt(raw[src].line(0)[0])})")
            if len(in_names) > 1:
                print(f"  Stoerangriff zwischen den Streckenteilen erkannt: {', '.join(in_names[1:])}")
        else:
            G.conn(prev, 0, str(k), 0)
            descs.append(b.desc)
            nm = raw[k].name if raw[k].name.upper() != raw[k].typ else f"{raw[k].typ}#{k}"
            names.append(nm)
        prev = str(k)
        prev_raw = k
    G.port_out = [str(k) for k in chain if raw[k].typ not in SUMS]
    if kaskaden:
        # Hilfsregelgroesse: was am inneren Vergleicher (Eingang 2) ankommt - kann eine Summe MIT Stoerung sein
        vi = kaskaden[0][1]
        src = inport.get((vi, 2))
        if src is not None and src in chain and raw[src].typ in SUMS:
            j = chain.index(src)
            vor = [k for k in chain[:j] if raw[k].typ not in SUMS]
            if vor and str(vor[-1]) in G.port_out:
                ix = G.port_out.index(str(vor[-1]))
                G.port_out[ix] = str(src)
                names[ix] = names[ix] + " + z"
    names[-1] = names[-1] + " (x)"
    P = Plant(G, dt, in_names, names, f"Strecke aus {os.path.basename(path)}")
    for (iz, g) in zgens[:1]:
        l1 = raw[g].line(1)
        if len(l1) >= 3 and l1[0] != 0:
            P.file_z = (iz, l1[0], l1[2])
    P.descs = descs
    P.default_cascade = bool(kaskaden) and len(names) >= 2
    P.out_default = len(names) - 1
    if kaskaden:
        co_k, vi, ci_k = kaskaden[0]
        try:
            ci_b, co_b = make_block(raw[ci_k], dt, base, []), make_block(raw[co_k], dt, base, [])
            if isinstance(ci_b, BPID) and isinstance(co_b, BPID):
                ci_b.c.method = f"aus Datei ({raw[ci_k].name})"
                co_b.c.method = f"aus Datei ({raw[co_k].name})"
                P.existing_casc = (ci_b.c, co_b.c)
        except Exception:
            pass
        comp = [s for s in pred[co_k] if raw[s].typ == "VERGLEICHSGLIED"]
        gens = [s for s in pred[comp[0]] if raw[s].typ == "GENERATOR"] if comp else []
        if gens:
            l1 = raw[gens[0]].line(1)
            if len(l1) >= 2:
                P.file_w = l1[0] + l1[1]
        # einschleifiger Vergleichsregler in derselben Datei?
        for k in ctrl:
            if k in (co_k, ci_k):
                continue
            b_ = make_block(raw[k], dt, base, [])
            if isinstance(b_, BPID) and getattr(P, "existing", None) is None:
                P.existing = b_.c
                P.existing.method = f"aus Datei ({raw[k].name})"
    elif ctrl:
        comp = [s for s in pred[ctrl[0]] if raw[s].typ == "VERGLEICHSGLIED"]
        gens = [s for s in pred[comp[0]] if raw[s].typ == "GENERATOR"] if comp else []
        if gens:
            l1 = raw[gens[0]].line(1)
            if len(l1) >= 2:
                P.file_w = l1[0] + l1[1]
        rb = raw[ctrl[0]]
        c = make_block(rb, dt, base, [])
        if isinstance(c, BPID):
            P.existing = c.c
            P.existing.method = f"aus Datei ({rb.name})"
        elif isinstance(c, BGain):
            P.existing = Ctrl(c.K)
            P.existing.method = f"aus Datei ({rb.name})"
        elif isinstance(c, BInt):
            warn("Vorhandener Regler ist ein reiner I-Regler - wird nicht verglichen")
    return P, None


# =============================================================== Messdaten ==
def is_step(v):
    u = np.unique(np.round(v, 9))
    return len(u) <= 2


def plant_from_data(path, args):
    names, data = load_table(path)
    t = data[:, 0]
    if np.any(np.diff(t) <= 0):
        order = np.argsort(t)
        t, data = t[order], data[order]
    cols = list(range(1, data.shape[1]))
    inp = pick_col(args.eingang, names) if args.eingang else None
    if inp is None:
        for i in cols:
            if is_step(data[:, i]) and np.ptp(data[:, i]) > 0 or (
                    len(np.unique(data[:, i])) == 1 and data[0, i] != 0 and len(cols) > 1):
                inp = i
                break
    if inp is not None:
        v = data[:, inp]
        jumps = np.nonzero(np.abs(np.diff(v)) > 0)[0]
        if len(jumps) == 0:
            t0, du = t[0], v[0]
        else:
            t0, du = t[jumps[0] + 1], v[-1] - v[0]
        print(f"  Stellgroesse erkannt: '{names[inp]}'  Sprung {fmt(du)} bei t = {fmt(t0)}")
    else:
        if args.sprung is None:
            raise ToolError("Keine Stellgroessen-Spalte erkannt. Gib die Sprunghoehe mit --sprung an.")
        t0, du = (args.t0 if args.t0 is not None else t[0]), args.sprung
    if args.sprung is not None:
        du = args.sprung
    outs = [i for i in cols if i != inp and np.ptp(data[:, i]) > 1e-12]
    if not outs:
        raise ToolError("Keine Messgroesse mit Reaktion gefunden.")
    ids = [identify_step(t, data[:, i], t0, du, names[i]) for i in outs]
    for i, idn in zip(outs, ids):
        idn.raw = (t, data[:, i], t0)
    order = sorted(range(len(outs)), key=lambda j: ids[j].Tsum)
    use_casc = len(outs) >= 2 and not args.einschleifig
    G = Graph()
    G.add("y", BExt("y"))
    G.add("z", BExt("z"))
    G.port_in = ["y", "z"]
    descs = []

    def add_ptn(prefix, src, idn, Kgain):
        Tt = idn.Tt
        dt_ = G._dt
        last = src
        if Tt > dt_ / 2:
            G.add(prefix + "tt", BDelay("Tt", 1.0, Tt, dt_))
            G.conn(last, 0, prefix + "tt", 0)
            last = prefix + "tt"
        _, den, _ = idn.tf()
        G.add(prefix + "pt", BLTI("PTn", [Kgain], den, dt_, ""))
        G.conn(last, 0, prefix + "pt", 0)
        G.tc.extend(list(idn.time_constants()) + ([Tt] if Tt > 0 else []))
        return prefix + "pt"

    fast = ids[order[0]]
    tcs = list(fast.time_constants()) + [fast.Tt]
    if use_casc:
        slow = ids[order[-1]]
        tcs += list(slow.time_constants())
    tcs = [x for x in tcs if x > 0]
    G._dt, _ = choose_dt(min(tcs), sum(tcs) * (2 if use_casc else 1))

    f_out = add_ptn("f_", "y", fast, fast.K)
    G.add("f_x0", BConst("x0", fast.x0))
    G.add("f_sum", BSum("sum", 3))
    G.conn(f_out, 0, "f_sum", 0)
    G.conn("f_x0", 0, "f_sum", 1)
    G.conn("z", 0, "f_sum", 2)
    descs.append(f"{fast.name}: {fast.model_str()}")
    port_out, onames = ["f_sum"], [fast.name]
    if use_casc:
        # langsamer Teil: Eingang = Abweichung der schnellen Groesse
        slow = ids[order[-1]]
        tf_, xf_ = fast.raw[0], fast.raw[1]
        ts_, xs_ = slow.raw[0], slow.raw[1]
        ug = np.linspace(t0, ts_[-1], 4000)
        dug = ug[1] - ug[0]
        uf = np.interp(ug, tf_, xf_) - fast.x0
        ys = np.interp(ug, ts_, xs_) - slow.x0
        K2, T2, n2, Tt2, rmse2 = fit_ptn_input(ug - ug[0], uf, ys, dug, slow.Tsum - fast.Tsum)
        slow2 = copy.copy(slow)
        slow2.K, slow2.T, slow2.n, slow2.Tt = K2, T2, n2, Tt2
        slow2.kind = "PTn"
        s_out = add_ptn("s_", "s_in", slow2, K2)
        G.add("s_in", BComp("dev"))
        G.add("s_ref", BConst("x0f", fast.x0))
        G.conn("f_sum", 0, "s_in", 0)
        G.conn("s_ref", 0, "s_in", 1)
        G.add("s_x0", BConst("x0", slow.x0))
        G.add("s_sum", BSum("sum", 2))
        G.conn(s_out, 0, "s_sum", 0)
        G.conn("s_x0", 0, "s_sum", 1)
        port_out.append("s_sum")
        onames.append(slow.name)
        descs.append(f"{fast.name} -> {slow.name}: PT{n2}  K={fmt(K2)}  T={fmt(T2)} s"
                     + (f"  Tt={fmt(Tt2)} s" if Tt2 > 0 else "") + f"  (Fit-Fehler {fmt(rmse2, 2)})")
    G.port_out = port_out
    P = Plant(G, G._dt, [names[inp] if inp is not None else "y", "z (Stoerung)"], onames,
              f"Modell aus Messdaten {os.path.basename(path)}")
    P.descs = descs
    P.data_ids = ids
    P.default_cascade = use_casc
    return P


def pick_col(spec, names):
    if spec is None:
        return None
    s = str(spec).strip()
    if s.isdigit():
        return int(s) - 1
    for i, n in enumerate(names):
        if n.lower() == s.lower():
            return i
    for i, n in enumerate(names):
        if s.lower() in n.lower():
            return i
    raise ToolError(f"Spalte/Groesse '{spec}' nicht gefunden. Vorhanden: {', '.join(names)}")


# ========================================================= Identifikation ===
def ptn_step(t, T, n, Tt):
    tau = np.clip(t - Tt, 0, None) / T
    s, term = np.zeros_like(tau), np.ones_like(tau)
    for k in range(n):
        s += term
        term = term * tau / (k + 1)
    return 1 - np.exp(-tau) * s


def fit_ptn(t, h):
    Ts = max(_trapz(1 - h, t), t[-1] / 2000)
    best = None
    for n in range(1, 9):
        x0 = [Ts / (n + 0.3), 0.05 * Ts]
        try:
            r = least_squares(lambda p: ptn_step(t, p[0], n, p[1]) - h, x0,
                              bounds=([Ts * 1e-4, 0], [Ts * 5, Ts]), max_nfev=300)
        except ValueError:
            continue
        rmse = float(np.sqrt(np.mean(r.fun ** 2)))
        if best is None or rmse < best[3] * 0.93:
            best = (n, float(r.x[0]), float(r.x[1]), rmse)
    return best


def sim_ptn(u, t, K, T, n, Tt):
    dt = t[1] - t[0]
    ud = np.interp(t - Tt, t, u, left=0.0)
    a = math.exp(-dt / T)
    x = ud
    for _ in range(n):
        x = signal.lfilter([0, 1 - a], [1, -a], x)
    return K * x


def fit_ptn_input(t, u, y, dt, Ts_guess):
    K0 = y[-1] / u[-1] if abs(u[-1]) > 1e-12 else 1.0
    Ts = max(Ts_guess, t[-1] / 500)
    best = None
    for n in range(1, 7):
        try:
            r = least_squares(lambda p: sim_ptn(u, t, p[0], p[1], n, p[2]) - y,
                              [K0, Ts / n, 0.0],
                              bounds=([-np.inf, Ts * 1e-4, 0], [np.inf, Ts * 5, Ts]), max_nfev=300)
        except ValueError:
            continue
        rmse = float(np.sqrt(np.mean(r.fun ** 2)))
        if best is None or rmse < best[4] * 0.93:
            best = (float(r.x[0]), float(r.x[1]), n, float(r.x[2]), rmse)
    return best


def pt1t2_step(t, T1, T2, Tt):
    tau = np.clip(t - Tt, 0, None)
    if abs(T1 - T2) < 1e-9 * max(T1, 1e-12):
        return ptn_step(t, T1, 2, Tt)
    return 1 - (T1 * np.exp(-tau / T1) - T2 * np.exp(-tau / T2)) / (T1 - T2)


def fit_pt1t2(t, h, T0):
    best = None
    for r0 in (0.15, 0.4, 0.7):
        try:
            r = least_squares(lambda p: pt1t2_step(t, p[0], p[0] * p[1], p[2]) - h,
                              [T0 / (1 + r0), r0, 0.05 * T0],
                              bounds=([T0 * 1e-4, 0.01, 0], [T0 * 5, 0.97, T0 * 2]), max_nfev=400)
        except ValueError:
            continue
        rmse = float(np.sqrt(np.mean(r.fun ** 2)))
        if best is None or rmse < best[3]:
            best = (float(r.x[0]), float(r.x[0] * r.x[1]), float(r.x[2]), rmse)
    return best


class Ident:
    kind = "PTn"

    def model_str(self):
        if self.kind == "PT1T2":
            s = f"PT1T2  K={fmt(self.K)}  T1={fmt(self.T1)} s  T2={fmt(self.T2)} s"
        else:
            s = f"PT{self.n}  K={fmt(self.K)}  T={fmt(self.T)} s"
        if self.Tt > 0.001 * self.time_constants()[0]:
            s += f"  Tt={fmt(self.Tt)} s"
        return s

    def time_constants(self):
        return [self.T1, self.T2] if self.kind == "PT1T2" else [self.T] * self.n

    def step(self, t):
        if self.kind == "PT1T2":
            return pt1t2_step(t, self.T1, self.T2, self.Tt)
        return ptn_step(t, self.T, self.n, self.Tt)

    def tf(self):
        """(Zaehler, Nenner absteigend, Totzeit) des Modells."""
        den = np.array([1.0])
        for Tc in self.time_constants():
            den = np.polymul(den, [Tc, 1.0])
        return [self.K], list(den), self.Tt

    def fr(self, w):
        jw = 1j * np.asarray(w)
        out = self.K * np.exp(-jw * self.Tt)
        for Tc in self.time_constants():
            out = out / (1 + jw * Tc)
        return out


def identify_step(t, x, t0, du, name=""):
    t, x = np.asarray(t, float), np.asarray(x, float)
    pre = t < t0 - 1e-12
    x0 = float(np.median(x[pre][-50:])) if pre.sum() >= 3 else float(x[0])
    m = t >= t0 - 1e-12
    tt, xx = t[m] - t0, x[m]
    n = int(min(max(len(tt), 600), 20000))
    tg = np.linspace(0, tt[-1], n)
    xg = np.interp(tg, tt, xx)
    tail = max(5, n // 15)
    xe = float(np.median(xg[-tail:]))
    dx = xe - x0
    if abs(dx) < 1e-9 * max(1.0, abs(x0)):
        raise ToolError(f"'{name}' reagiert nicht auf den Sprung")
    h = (xg - x0) / dx
    a, b = np.mean(h[int(0.8 * n):int(0.9 * n)]), np.mean(h[int(0.9 * n):])
    I = Ident()
    I.settled = abs(b - a) < 0.01
    I.n, I.T, I.Tt, I.rmse = fit_ptn(tg, h)
    # Anfangs- und Endwert mitschaetzen - nur bei verrauschten Messungen
    noise = float(np.std(np.diff(xg[-tail:]))) / abs(dx)
    try:
        if noise <= 2e-3:
            raise ValueError
        r = least_squares(lambda p: p[2] + p[3] * ptn_step(tg, p[0], I.n, p[1]) - xg,
                          [I.T, I.Tt, x0, dx],
                          bounds=([I.T * 1e-3, 0, -np.inf, -np.inf], [I.T * 100, tg[-1], np.inf, np.inf]))
        if abs(r.x[3]) > 1e-12:
            I.T, I.Tt, x0, dx = (float(v) for v in r.x)
            xe = x0 + dx
            h = (xg - x0) / dx
    except ValueError:
        pass
    I.name, I.x0, I.xe, I.du, I.t0 = name, x0, xe, du, t0
    I.K = dx / du
    # zweites Modell: PT1T2 mit zwei verschiedenen Zeitkonstanten (+ Totzeit); nehmen, wenn klar besser
    if I.n >= 2 and noise <= 2e-3:
        f2 = fit_pt1t2(tg, h, I.n * I.T)
        if f2 is not None and f2[3] < 0.6 * I.rmse:
            I.kind, I.T1, I.T2, I.Tt, I.rmse = "PT1T2", f2[0], f2[1], f2[2], f2[3]
    I.Tsum = sum(I.time_constants()) + I.Tt
    # Wendetangente wie in BORIS ("Automatisch bestimmen"): an die gemessene Kurve selbst.
    # Bei Rauschen vorher glaetten; nur wenn die Kurve unbrauchbar ist, das Modell nehmen.
    hs = h
    if noise > 2e-3:
        from scipy.signal import savgol_filter
        win = max(7, (int(0.03 * n) // 2) * 2 + 1)
        hs = savgol_filter(h, win, 3)
    dh = np.gradient(hs, tg)
    iw = int(np.argmax(dh))
    src = "Messkurve"
    if dh[iw] <= 0 or iw == 0 and noise > 2e-3:
        tf = np.linspace(0, max(tg[-1], 3 * I.Tsum), 20000)
        hm = I.step(tf)
        dm = np.gradient(hm, tf)
        iw = int(np.argmax(dm))
        I.tw, I.hw, I.slope = tf[iw], hm[iw], dm[iw]
        src = "Modell"
    else:
        I.tw, I.hw, I.slope = tg[iw], hs[iw], dh[iw]
    I.tangent_src = src
    I.Tu = max(I.tw - I.hw / I.slope, 0.0)
    I.Tg = 1.0 / I.slope
    # T-Summe direkt aus der Flaeche ueber der Sprungantwort (Definition), Modell als Kontrolle
    I.Tsum_area = float(_trapz(np.clip(1 - h, -1, 1), tg))
    I.overshoot = max(0.0, float(np.max(hs)) - 1.0)
    I.tg, I.h = tg, h
    return I


# ============================================================== Entwurf ====
CHR = {
    ("stoer", 0): {"P": (0.3, None, None), "PI": (0.6, ("Tu", 4.0), None), "PID": (0.95, ("Tu", 2.4), 0.42)},
    ("stoer", 20): {"P": (0.7, None, None), "PI": (0.7, ("Tu", 2.3), None), "PID": (1.2, ("Tu", 2.0), 0.42)},
    ("fuehr", 0): {"P": (0.3, None, None), "PI": (0.35, ("Tg", 1.2), None), "PID": (0.6, ("Tg", 1.0), 0.5)},
    ("fuehr", 20): {"P": (0.7, None, None), "PI": (0.6, ("Tg", 1.0), None), "PID": (0.95, ("Tg", 1.35), 0.47)},
}


def design(I, typ="PI", goal="fuehr", os20=False):
    """Startwerte nach CHR, bei PT1-aehnlichen Strecken T-Summen-Regel."""
    ratio = I.Tg / I.Tu if I.Tu > 0 else math.inf
    if VERFAHREN == "chr" and I.Tu <= 0:
        warn("CHR verlangt, aber Tu = 0 (kein Verzug) -> T-Summen-Regel genommen")
    if (VERFAHREN == "tsumme") or (VERFAHREN == "chr" and I.Tu <= 0) or (VERFAHREN == "auto" and ratio > 25):
        Ts = I.Tsum
        if typ == "PID":
            c = Ctrl(1.0 / I.K, 0.66 * Ts, 0.167 * Ts, typ="PID")
        else:
            c = Ctrl(0.5 / I.K, 0.5 * Ts, None, typ="PI")
        c.method = (f"T-Summen-Regel (Tg/Tu = {fmt(ratio, 3)}: kaum Verzug, CHR ungeeignet)" if VERFAHREN == "auto"
                    else "T-Summen-Regel (so eingestellt)")
        return c
    f, tn, tv = CHR[(goal, 20 if os20 else 0)][typ]
    Kp = f * I.Tg / (I.K * I.Tu)
    Tn = None if tn is None else tn[1] * (I.Tu if tn[0] == "Tu" else I.Tg)
    Tv = None if tv is None else tv * I.Tu
    c = Ctrl(Kp, Tn, Tv, typ=typ)
    c.method = ("CHR " + ("Stoerverhalten" if goal == "stoer" else "Fuehrungsverhalten") + ", "
                + ("20 % Ueberschwingen" if os20 else "aperiodisch"))
    if ratio > 25:
        c.method += f"  (Hinweis: Tg/Tu = {fmt(ratio, 3)} > 25, ueblich waere hier die T-Summen-Regel)"
    if ratio < 3:
        warn(f"Tg/Tu = {ratio:.2f} < 3: schwer regelbare Strecke, Ergebnis kritisch pruefen")
    return c


# ============================================================ Simulation ===
def settle(plant, u, T):
    p = copy.deepcopy(plant)
    n = max(10, int(T / p.dt))
    out = p.run(u, n)
    return p, out[-1]


def step_test(plant, u0, du, T):
    p = copy.deepcopy(plant)
    nin = p.n_in
    ub = [u0] + [0.0] * (nin - 1)
    us = [u0 + du] + [0.0] * (nin - 1)
    n = max(50, int(T / p.dt))
    pre = int(0.05 * n)
    rec = np.vstack([p.run(ub, pre), p.run(us, n)])
    t = np.arange(len(rec)) * p.dt
    return t, rec, t[pre]


def simulate(plant, T, Ri, iout, Ro=None, oout=None, w=lambda t: 0.0, z=None,
             i_init=0.0, o_init=0.0, record_u=True, ff=None, zidx=1, sga=None):
    """ff = (Vorsteuer-Block BLTI, Offset c): y_VS = F_VS * (w - c) wird beim aeussersten Regler
    vor dessen Begrenzung addiert (Summe begrenzt, Anti-Windup sieht die Summe).
    zidx = Index des Stoereingangs (z wirkt dort).
    sga = dict(blk=BLTI, dly=BDelay|None, at='u'|'w'): Stoergroessenaufschaltung (Kap. 7),
          y_SGA = F_SGA * z wird vom Reglerausgang ABGEZOGEN (vor der Begrenzung).
    Spalten von R: t, w, w_h, u, z, Ausgaenge..., y_SGA, y_VS"""
    p = copy.deepcopy(plant)
    ffb = copy.deepcopy(ff[0]) if ff else None
    sgb = copy.deepcopy(sga["blk"]) if sga else None
    sgd = copy.deepcopy(sga["dly"]) if sga and sga.get("dly") is not None else None
    Ri = Ri.copy()
    Ri.reset(i_init)
    if Ro is not None:
        Ro = Ro.copy()
        Ro.reset(o_init)
    dt, n = p.dt, max(20, int(T / p.dt))
    y = list(p.last)
    R = np.empty((n, 7 + len(y)))
    top = Ro if Ro is not None else Ri
    for k in range(n):
        t = k * dt
        uf = 0.0
        us = 0.0
        if ffb is not None:
            uin = w(t) - ff[1]
            ffb.compute(t, [uin])
            uf = ffb.out[0]
            ffb.update(t, [uin], dt)
        if sgb is not None:
            zin = z(t) if z is not None else 0.0
            if sgd is not None:
                if sgd.n >= 1:
                    sgd.output()
                else:
                    sgd.compute(t, [zin])
                zd = sgd.out[0]
                sgd.update(t, [zin], dt)
            else:
                zd = zin
            sgb.compute(t, [zd])
            us = sgb.out[0]
            sgb.update(t, [zd], dt)
        if ffb is not None or sgb is not None:
            bi = (uf if top is Ri else 0.0) - (us if sga and sga["at"] == "u" else 0.0)
            Ri.bias = bi
            if Ro is not None:
                Ro.bias = (uf if top is Ro else 0.0) - (us if sga and sga["at"] == "w" else 0.0)
        if Ro is not None:
            eo = w(t) - y[oout]
            wh, _ = Ro.eval(eo, dt)
        else:
            eo, wh = 0.0, w(t)
        ei = wh - y[iout]
        u, _ = Ri.eval(ei, dt)
        Ri.commit(ei, dt)
        if Ro is not None:
            hold = Ri.sat != 0 and np.sign(Ro.Kp * eo) * np.sign(Ri.Kp) == Ri.sat
            Ro.commit(eo, dt, hold)
        uv = [u] + [(z(t) if (z is not None and i == zidx) else 0.0) for i in range(1, p.n_in)]
        y = p.step(uv)
        R[k, :5] = (t, w(t), wh, u, z(t) if z else 0.0)
        R[k, 5:5 + len(y)] = y
        R[k, -2] = us
        R[k, -1] = uf
        if not np.isfinite(u) or abs(u) > 1e12:
            R = R[:k + 1]
            break
    return R


def overshoot(t, x, x0, xw):
    step = xw - x0
    if abs(step) < 1e-15 or not np.all(np.isfinite(x)):
        return math.inf
    return max(0.0, float(np.max((x - xw) / step)))


def score(R, j, x0, xw):
    t, x = R[:, 0], R[:, 5 + j]
    os_ = overshoot(t, x, x0, xw)
    if not math.isfinite(os_) or len(t) < 20:
        return math.inf, math.inf
    # Dauerschwingung: Ende muss ruhig sein
    tail = x[int(0.85 * len(x)):]
    if np.ptp(tail) > 0.02 * abs(xw - x0):
        return math.inf, math.inf
    return os_, settle_time(t, x, xw, xw - x0)


def settle_time(t, x, xw, step, band=0.02):
    err = np.abs(x - xw) > band * abs(step)
    if not err.any():
        return 0.0
    last = np.nonzero(err)[0][-1]
    return float(t[min(last + 1, len(t) - 1)])


def tune(c, run, limit, label):
    """Startwerte (CHR/T-Summe) per Simulation nachschaerfen:
    kuerzeste Ausregelzeit, Ueberschwingen <= limit. run(c) -> (os, ts)."""
    K0, Tn0 = c.Kp, c.Tn
    os0, ts0 = run(c)
    if ONLY_CHR:
        c.chr, c.ts = (K0, Tn0), ts0
        return os0
    best = (ts0, 1.0, 1.0, os0) if os0 <= limit else None
    for fk in (0.2, 0.3, 0.45, 0.6, 0.75, 0.9, 1.15, 1.35, 1.6, 2.0, 2.5):
        for fn in ((0.5, 0.7, 1.0, 1.4) if Tn0 else (1.0,)):
            c.Kp, c.Tn = K0 * fk, (Tn0 * fn if Tn0 else None)
            os_, ts = run(c)
            if os_ <= limit and (best is None or ts < best[0] * 0.97):
                best = (ts, fk, fn, os_)
    if best is None:
        fk = 1.0
        c.Kp, c.Tn = K0, Tn0
        os_, ts = os0, ts0
        while os_ > limit and fk > 0.02:
            fk *= 0.8
            c.Kp = K0 * fk
            os_, ts = run(c)
        best = (ts, fk, 1.0, os_)
    ts, fk, fn, os_ = best
    c.Kp, c.Tn = K0 * fk, (Tn0 * fn if Tn0 else None)
    c.chr = (K0, Tn0)
    if abs(fk - 1) > 1e-9 or abs(fn - 1) > 1e-9:
        c.note = (f"per Simulation optimiert ({label}): Kp x{fmt(fk, 3)}"
                  + (f", Tn x{fmt(fn, 3)}" if Tn0 else "")
                  + f"  [Startwert Kp={fmt(K0)}" + (f", Tn={fmt(Tn0)} s]" if Tn0 else "]"))
    c.ts = ts
    return os_


# ================================================================ Analyse ===
def analyse(P, args):
    rep = {"plant": P, "warns": WARN, "args": args}
    lo = args.ymin if args.ymin is not None else -math.inf
    hi = args.ymax if args.ymax is not None else math.inf
    yname = P.in_names[0] if P.in_names else "y"
    if args.ymin is None and args.ymax is None:
        m = re.search(r"(-?\d+(?:[.,]\d+)?)\s*%?\s*(?:\.\.\.?|bis|-)\s*(-?\d+(?:[.,]\d+)?)\s*%", yname)
        if m:
            lo, hi = sorted(float(v.replace(",", ".")) for v in m.groups())
            print(f"  Stellbereich aus Name '{yname}' abgeleitet: {fmt(lo)} ... {fmt(hi)}")
        elif "%" in yname:
            lo, hi = 0.0, 100.0
            print(f"  Stellbereich aus Name '{yname}' angenommen: 0 ... 100")
    limited = math.isfinite(lo) and math.isfinite(hi)
    rep["ylim"] = (lo, hi)

    # Ruhelage und Sprungtest
    T_h = 12 * P.Tsum
    P0, x_rest = settle(P, [0.0] * P.n_in, T_h)
    du = args.sprung if args.sprung else (0.2 * (hi - lo) if limited else 1.0)
    for attempt in range(4):
        t, rec, t0 = step_test(P0, 0.0, du, T_h)
        ids = [identify_step(t, rec[:, j], t0, du, P.out_names[j]) for j in range(rec.shape[1])]
        if all(i.settled for i in ids):
            break
        T_h *= 2
    else:
        bad = ", ".join(i.name for i in ids if not i.settled)
        extra = ""
        try:
            for j in range(len(ids)):
                ex = exact_tf(P, j)
                if ex is None:
                    continue
                extra += (f"\n   Exakte Uebertragungsfunktion {P.in_names[0]} -> {P.out_names[j]}:"
                          f"\n      G(s) = {tf_str(*ex)}")
                f = design_ff(ex[0], ex[1], ex[2], args, "")
                if f["dyn"] is not None:
                    nv, dv = f["dyn"]
                    extra += (f"\n   Vorsteuerung (Kap. 6, Tp = {fmt(f['Tp'], 4)} s): F_VS = {tf_str(nv, dv)}"
                              f"\n      BORIS: {coeff_str(nv, 'b')};  {coeff_str(dv, 'a')}")
        except Exception:
            pass
        try:
            for j in range(len(ids)):
                ex = exact_tf(P, j)
                if ex is not None and len(_trim(ex[1])) > 1 and abs(_trim(ex[1])[-1]) < 1e-12:
                    raise Integrierend(j)
        except Integrierend:
            raise
        except Exception:
            pass
        if extra:
            print("\nUEBERTRAGUNGSFUNKTION / VORSTEUERUNG (auch ohne Reglerentwurf berechnet):" + extra)
        raise ToolError(f"'{bad}' wird nicht stationaer -> Strecke OHNE Ausgleich (I-Anteil).\n"
                        "   CHR und T-Summen-Regel gelten nur fuer Strecken mit Ausgleich.\n"
                        "   Typisch hier: P- oder PD-Regler (kein I-Anteil noetig, die Strecke integriert selbst).")
    rep["step"] = (t, rec, t0, du)
    rep["ids"] = ids

    # Linearitaet
    _, rec2, _ = step_test(P0, 0.0, 2 * du, T_h)
    nichtlin = False
    for j, I in enumerate(ids):
        K2 = (rec2[-1, j] - I.x0) / (2 * du)
        if abs(K2 - I.K) > 0.05 * abs(I.K):
            nichtlin = True
            warn(f"'{I.name}' ist nichtlinear (K bei {fmt(du)}: {fmt(I.K)}, bei {fmt(2 * du)}: {fmt(K2)})"
                 " - nahe am Arbeitspunkt identifizieren!")
    # Statische Kennlinie x(y) ueber den Stellbereich (wie BORIS 'Statische Kennlinie')
    if limited and (getattr(P, "staticplot", False) or nichtlin or getattr(args, "kennlinie", False)):
        try:
            us = np.linspace(lo, hi, 11)
            X = []
            for u_ in us:
                _, xe_ = settle(P, [u_] + [0.0] * (P.n_in - 1), T_h)
                X.append(list(xe_))
            rep["kennlinie"] = (us, np.array(X))
            print("  statische Kennlinie berechnet")
        except Exception as e:
            print(f"  (Kennlinie nicht moeglich: {e})")

    nout = len(ids)
    casc = P.default_cascade and nout >= 2 and not args.einschleifig
    if args.innen is not None or (args.aussen is not None and not args.einschleifig and nout >= 2):
        casc = nout >= 2 and not args.einschleifig
    order = sorted(range(nout), key=lambda j: ids[j].Tsum)
    if casc:
        ii = pick_col(args.innen, P.out_names) if args.innen is not None else order[0]
        oo = pick_col(args.aussen, P.out_names) if args.aussen is not None else order[-1]
        if ii == oo:
            raise ToolError("Innere und aeussere Groesse duerfen nicht gleich sein")
    else:
        ii = None
        oo = (pick_col(args.aussen, P.out_names) if args.aussen is not None
              else getattr(P, "out_default", order[-1]))
    rep["casc"], rep["ii"], rep["oo"] = casc, ii, oo
    typ = args.regler.upper()

    def xeq(j, u):
        return ids[j].x0 + ids[j].K * u

    if casc:
        # Strecke fuer den inneren Kreis: falls es einen "blockiert"-Eingang gibt (z.B. Motor),
        # wird der innere Kreis bei blockiertem Rotor identifiziert und ausgelegt
        Pin = P0
        kb = next((k for k, nm in enumerate(P.in_names) if k > 0 and re.search(r"block", nm, re.I)), None)
        if kb is not None:
            Pin = copy.deepcopy(P)
            Pin.fixed = {kb: 1.0}
            Pin, _ = settle(Pin, [0.0] * P.n_in, T_h)
            tb, recb, t0b = step_test(Pin, 0.0, du, T_h)
            Ib = identify_step(tb, recb[:, ii], t0b, du, f"{P.out_names[ii]} ({P.in_names[kb]} = 1)")
            Ib.raw = (tb, recb[:, ii], t0b)
            rep["ids_extra"] = [Ib]
            rep["block_note"] = (f"Innerer Kreis bei '{P.in_names[kb]}' = 1 identifiziert und ausgelegt "
                                 "(ohne Rueckwirkung des aeusseren Teils)")
            print(f"  {rep['block_note']}")
            ids[ii] = Ib
        else:
            xi = rep["step"][1][:, ii]
            I0 = ids[ii]
            if np.max((xi - I0.x0) / (I0.xe - I0.x0)) > 1.15:
                warn(f"'{I0.name}' laeuft nach dem Sprung wieder zurueck (Rueckwirkung, z.B. Gegen-EMK) - "
                     "die Identifikation des inneren Kreises ist so unsicher")
        Ii = ids[ii]
        # ---------- innerer Regler
        u_op = (lo + hi) / 2 if limited else du
        Pop_i, xi_op = settle(Pin, [u_op] + [0.0] * (P.n_in - 1), T_h)
        Pop, x_op = settle(P0, [u_op] + [0.0] * (P.n_in - 1), T_h)
        span_i = abs(Ii.K) * ((hi - lo) if limited else 2 * abs(du))
        dh = 0.1 * span_i
        Ri = design(Ii, typ if typ != "PID" else "PI", args.ziel_innen, args.ueberschwingen)
        Ri.method += " (Hilfsregler)"
        Ri.lo, Ri.hi = lo, hi
        T_i = 20 * Ii.Tsum

        def run_inner(c):
            c.lo, c.hi = lo, hi
            R = simulate(Pop_i, T_i, c, ii, w=lambda t: xi_op[ii] + dh, i_init=u_op)
            return score(R, ii, xi_op[ii], xi_op[ii] + dh)

        os_i = tune(Ri, run_inner, 0.10, "Ziel: max. 10 % Ueberschwingen innen")
        Rin = simulate(Pop_i, T_i, Ri, ii, w=lambda t: xi_op[ii] + dh, i_init=u_op)
        rep["inner_test"] = (Rin, xi_op[ii], dh, os_i)

        # ---------- Ersatzstrecke fuer aussen: geschlossener innerer Kreis + langsamer Teil
        # Sprung so klein, dass der Hilfsregler NICHT in die Begrenzung laeuft (Kurs, Aufgabe 2.2 b)
        dh_e = dh
        if limited and Ri.Kp > 0:
            rand = min(hi - u_op, u_op - lo)
            if rand > 0 and Ri.Kp * dh > 0.5 * rand:
                dh_e = 0.5 * rand / Ri.Kp
                print(f"  Ersatzstrecke mit kleinem Sprung w_h = {fmt(dh_e)} identifiziert "
                      f"(sonst laeuft der Hilfsregler in die Begrenzung)")
        rep["dh_ersatz"] = dh_e
        T_o = 15 * ids[oo].Tsum
        for _vers in range(4):
            Rz = simulate(Pop, T_o, Ri, ii, w=lambda t: x_op[ii] + (dh_e if t >= T_o * 0.02 else 0.0),
                          i_init=u_op)
            Ie = identify_step(Rz[:, 0], Rz[:, 5 + oo], T_o * 0.02, dh_e, f"{P.out_names[oo]} (Ersatz)")
            if Ie.settled and T_o >= 8 * Ie.Tsum:
                break
            T_o *= 2
        Ie.raw = (Rz[:, 0], Rz[:, 5 + oo], T_o * 0.02)
        rep["ersatz"] = Ie
        Iin = identify_step(Rz[:, 0], Rz[:, 5 + ii], T_o * 0.02, dh_e, "innen geschlossen")
        rep["inner_closed"] = Iin
        ratio = Ie.Tsum / max(Iin.Tsum, 1e-12)
        rep["sep"] = ratio
        if ratio < 3:
            warn(f"Innerer Kreis nur {fmt(ratio, 2)}x schneller als der aeussere (Ziel >= 3-5x) - "
                 "Kaskade bringt hier wenig, Kreise beeinflussen sich")

        # ---------- aeusserer Regler
        Ro = design(Ie, typ, args.ziel or "fuehr", args.ueberschwingen)
        zlo, zhi = sorted([xeq(ii, lo), xeq(ii, hi)]) if limited else (-math.inf, math.inf)
        Ro.lo, Ro.hi = zlo, zhi
        rep["zlim"] = (zlo, zhi)
        span_o = abs(ids[oo].K) * ((hi - lo) if limited else 2 * abs(du))
        ds = 0.1 * span_o

        def run_outer(c):
            c.lo, c.hi = zlo, zhi
            R = simulate(Pop, T_o, Ri, ii, c, oo, w=lambda t: x_op[oo] + ds,
                         i_init=u_op, o_init=x_op[ii])
            return score(R, oo, x_op[oo], x_op[oo] + ds)

        limit_o = 0.25 if args.ueberschwingen else 0.05
        os_o = tune(Ro, run_outer, limit_o, f"Ziel: max. {int(limit_o * 100)} % Ueberschwingen")
        rep["Ri"], rep["Ro"], rep["os"] = Ri, Ro, (os_i, os_o)
        rep["dsmall"] = ds
        rep["ctx"] = dict(Pop=Pop, x_op=x_op, Pop_i=Pop_i, xi_op=xi_op, u_op=u_op, dh=dh, ds=ds)
        Tend = 10 * Ie.Tsum
    else:
        Io = ids[oo]
        # Automatisch: mit Stoereingang -> Stoerverhalten (Kap. 7), ohne -> Fuehrungsverhalten (Kap. 6)
        Rs = design(Io, typ, args.ziel or ("stoer" if P.n_in >= 2 else "fuehr"), args.ueberschwingen)
        Rs.lo, Rs.hi = lo, hi
        u_op = (lo + hi) / 2 if limited else du
        Pop, x_op = settle(P0, [u_op] + [0.0] * (P.n_in - 1), T_h)
        ds = 0.1 * abs(Io.K) * ((hi - lo) if limited else 2 * abs(du))
        T_o = 20 * Io.Tsum

        def run_single(c):
            c.lo, c.hi = lo, hi
            R = simulate(Pop, T_o, c, oo, w=lambda t: x_op[oo] + ds, i_init=u_op)
            return score(R, oo, x_op[oo], x_op[oo] + ds)

        limit_o = 0.25 if args.ueberschwingen else 0.05
        os_o = tune(Rs, run_single, limit_o, f"Ziel: max. {int(limit_o * 100)} % Ueberschwingen")
        rep["Ro"], rep["os"] = Rs, (None, os_o)
        rep["ctx"] = dict(Pop=Pop, x_op=x_op, Pop_i=Pop, xi_op=x_op, u_op=u_op, dh=ds, ds=ds)
        Tend = 12 * Io.Tsum

    # ---------- Erreichbarkeit + Gesamttest wie in BORIS (aus der Ruhelage)
    if limited:
        rmin, rmax = sorted([xeq(oo, lo), xeq(oo, hi)])
        rep["reach"] = (rmin, rmax)
    else:
        rep["reach"] = None
    w_final = args.sollwert
    if w_final is None and getattr(P, "file_w", None):
        w_final = P.file_w
        print(f"  Sollwert aus dem Generator der Datei: {fmt(w_final)}")
    if w_final is None:
        if limited:
            w_final = ids[oo].x0 + 0.6 * (xeq(oo, hi) - ids[oo].x0)
        else:
            w_final = ids[oo].xe
    rep["w"] = w_final
    if rep["reach"] and not (rep["reach"][0] <= w_final <= rep["reach"][1]):
        warn(f"Sollwert {fmt(w_final)} ist NICHT erreichbar: mit {yname} = {fmt(lo)}...{fmt(hi)} "
             f"geht {P.out_names[oo]} nur von {fmt(rep['reach'][0])} bis {fmt(rep['reach'][1])}")

    if getattr(P, "file_tend", None):
        Tend = max(Tend, P.file_tend)
    t_dist = Tend / 2
    has_z = P.n_in >= 2
    fz = getattr(P, "file_z", None)
    if has_z and getattr(args, "stoereingang", None) is not None:
        kz = pick_col(args.stoereingang, P.in_names)
        if kz == 0 or kz >= P.n_in:
            raise ToolError("--stoereingang: das muss ein Stoereingang sein (nicht der Stelleingang 1)")
        if fz is not None and fz[0] != kz:
            fz = None
    else:
        kz = fz[0] if fz is not None else 1
    rep["zidx"] = kz if has_z else None
    if has_z and fz is not None and args.stoerung is None:
        _, dz, t_dist = fz
        print(f"  Stoersprung aus der Datei: {P.in_names[fz[0]]} = {fmt(dz)} bei t = {fmt(t_dist)} s")
        zf = (lambda t: dz if t >= t_dist else 0.0)
        rep["dist"] = (t_dist, dz, P.in_names[kz])
    elif has_z:
        if args.stoerung is not None:
            dz = args.stoerung
        else:
            # Stoersprung so gross waehlen, dass er die Regelgroesse ungeregelt um ~30 % des
            # Sollwertsprungs verschieben wuerde (gut sichtbar, aber nicht absurd)
            pz = copy.deepcopy(P0)
            nz = max(50, int(T_h / pz.dt))
            uz_ = [0.0] * P.n_in
            uz_[kz] = 1.0
            recz = pz.run(uz_, nz)
            Kz = recz[-1, oo] - ids[oo].x0
            dw = (w_final - ids[oo].x0) or 1.0
            dz = -0.3 * dw / Kz if abs(Kz) > 1e-12 else -0.1 * (abs(du) if not limited else (hi - lo))
            dz = float(f"{dz:.2g}")
        zf = (lambda t: dz if t >= t_dist else 0.0)
        rep["dist"] = (t_dist, dz, P.in_names[kz])
    else:
        zf, rep["dist"] = None, None
    wf = (lambda t: w_final)
    if casc:
        R = simulate(P, Tend, rep["Ri"], ii, rep["Ro"], oo, w=wf, z=zf, zidx=kz)
    else:
        R = simulate(P, Tend, rep["Ro"], oo, w=wf, z=zf, zidx=kz)
    rep["final"] = R
    xs = R[:, 5 + oo]
    rep["final_os"] = overshoot(R[:, 0], xs[:int(len(xs) * 0.5)], xs[0], w_final)
    if casc and getattr(P, "existing_casc", None) is not None:
        ci, co = P.existing_casc
        rep["existing"] = ((ci, co), simulate(P, Tend, ci, ii, co, oo, w=wf, z=zf, zidx=kz))
    if not casc and getattr(P, "existing", None) is not None:
        ex = P.existing
        rep["existing"] = (ex, simulate(P, Tend, ex, oo, w=wf, z=zf, zidx=kz))
    rep["Tend"] = Tend
    # ---------- Uebertragungsfunktionen + Vorsteuerung (Kapitel 6)
    try:
        rep["tf"] = tf_section(rep)
    except Exception as e:  # nie den Rest kaputt machen
        rep["tf"] = None
        warn(f"Uebertragungsfunktion nicht bestimmbar: {e}")
    if rep.get("tf") and not args.keinvs and rep["tf"]["ff"]["static"] is not None:
        f = rep["tf"]["ff"]
        c = rep["tf"]["c_off"]
        tcut = rep["dist"][0] if rep.get("dist") else math.inf

        def _m(RR):
            k = RR[:, 0] < tcut
            return resp_metrics(RR[k, 0], RR[k, 5 + oo], w_final)

        vs = {"metrics": [("ohne Vorsteuerung", _m(R))]}
        for kind in ("statisch", "dynamisch"):
            if kind == "dynamisch" and f["dyn"] is None:
                continue
            blk = ff_block(f, kind, P.dt)
            if casc:
                Rv = simulate(P, Tend, rep["Ri"], ii, rep["Ro"], oo, w=wf, z=zf, ff=(blk, c), zidx=kz)
            else:
                Rv = simulate(P, Tend, rep["Ro"], oo, w=wf, z=zf, ff=(blk, c), zidx=kz)
            vs["static" if kind == "statisch" else "dyn"] = Rv
            vs["metrics"].append((f"{kind}e Vorsteuerung", _m(Rv)))
            col = 2 if casc else 3
            lim = rep.get("zlim") if casc else rep["ylim"]
            if lim and math.isfinite(lim[1]) and np.any(np.abs(Rv[:, col] - lim[1]) < 1e-9) \
                    and not np.any(np.abs(R[:, col] - lim[1]) < 1e-9):
                vs["sat"] = True
        rep["vs_sim"] = vs
    # ---------- Stoergroessenaufschaltung (Kapitel 7)
    if has_z and not getattr(args, "keinsga", False):
        try:
            rep["sga"] = sga_section(rep, kz, wf, zf)
        except ToolError as e:
            rep["sga"] = None
            warn(f"Stoergroessenaufschaltung: {e}")
        except Exception as e:  # nie den Rest kaputt machen
            rep["sga"] = None
            warn(f"Stoergroessenaufschaltung nicht bestimmbar: {e}")
    if not args.keinsinus:
        print("  Frequenzgang per Sinus-Anregung ...")
        rep["fr"] = freq_analysis(rep, args)
    return rep


# ================================================================== Plots ===
def style_ax(ax, title=None):
    ax.set_facecolor(C_SURF)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(C_MUTED)
    ax.tick_params(colors=C_TEXT2, labelsize=9)
    ax.grid(True, color=C_GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    if title:
        ax.set_title(title, loc="left", fontsize=11, color=C_TEXT, fontweight="bold")


def plot_ident(rep, plt):
    ids = list(getattr(rep["plant"], "data_ids", None) or rep["ids"])
    for e in rep.get("ids_extra", []):
        if e not in ids:
            ids.append(e)
    if rep.get("ersatz"):
        ids.append(rep["ersatz"])
    n = len(ids)
    fig, axs = plt.subplots(n, 1, figsize=(10, 3.4 * n), squeeze=False)
    fig.patch.set_facecolor(C_SURF)
    t, rec, t0, du = rep["step"]
    for k, I in enumerate(ids):
        ax = axs[k, 0]
        if hasattr(I, "raw"):
            tr, xr, t0r = I.raw
        else:
            tr, xr, t0r = t, rec[:, k], t0
        ax.plot(tr - t0r, xr, color=C_BLUE, lw=1.2 if len(xr) > 1000 else 2,
                label="Messung" if hasattr(I, "raw") and I in getattr(rep["plant"], "data_ids", []) else "Sprungantwort")
        tm = np.linspace(0, I.tg[-1], 800)
        ax.plot(tm, I.x0 + (I.xe - I.x0) * I.step(tm), color=C_ORANGE,
                lw=2, ls="--", label=f"Modell {I.model_str()}")
        dx = I.xe - I.x0
        tl = np.array([I.Tu, I.Tu + I.Tg])
        ax.plot(tl, I.x0 + dx * np.array([0, 1]), color=C_TEXT2, lw=1.2, label="Wendetangente")
        ax.axhline(I.x0, color=C_MUTED, lw=1, ls=":")
        ax.axhline(I.xe, color=C_MUTED, lw=1, ls=":")
        ya, yb = I.x0 + 0.1 * dx, I.xe - 0.1 * dx
        ax.annotate("", xy=(I.Tu, ya), xytext=(0, ya),
                    arrowprops=dict(arrowstyle="<->", color=C_TEXT2, lw=1))
        ax.text(I.Tu / 2, ya + 0.03 * dx, "Tu", ha="center", va="bottom", color=C_TEXT, fontsize=9)
        ax.annotate("", xy=(I.Tu + I.Tg, yb), xytext=(I.Tu, yb),
                    arrowprops=dict(arrowstyle="<->", color=C_TEXT2, lw=1))
        ax.text(I.Tu + I.Tg / 2, yb - 0.03 * dx, "Tg", ha="center", va="top", color=C_TEXT, fontsize=9)
        ax.set_xlim(0, min(I.tg[-1], max(6 * I.Tsum, 1.4 * (I.Tu + I.Tg))))
        txt = (f"K_S = {fmt(I.K)}   Tu = {fmt(I.Tu)} s   Tg = {fmt(I.Tg)} s   "
               f"T-Summe = {fmt(I.Tsum)} s   Tg/Tu = {fmt(I.Tg / I.Tu if I.Tu else math.inf, 3)}")
        style_ax(ax, f"{I.name}  -  Sprung {fmt(I.du)} ab {fmt(I.x0)}")
        ax.text(0.99, 0.04, txt, transform=ax.transAxes, ha="right", va="bottom", fontsize=9,
                color=C_TEXT, bbox=dict(boxstyle="round,pad=0.4", fc="white", ec=C_GRID))
        ax.legend(loc="center right", fontsize=8, frameon=False, labelcolor=C_TEXT2)
        ax.set_xlabel("Zeit ab Sprung [s]", color=C_TEXT2, fontsize=9)
    fig.tight_layout()
    return fig


def _box(ax, x, y, w, h, title, lines, fc=C_BOX, ec=C_MUTED, accent=None):
    from matplotlib.patches import FancyBboxPatch
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                                fc=fc, ec=accent or ec, lw=1.6 if accent else 1.0))
    ax.text(x + w / 2, y + h - 0.13, title, ha="center", va="top", fontsize=9.5,
            fontweight="bold", color=C_TEXT)
    for i, ln in enumerate(lines):
        ax.text(x + w / 2, y + h - 0.42 - i * 0.24, ln, ha="center", va="top", fontsize=8, color=C_TEXT2)


def _sum(ax, x, y):
    from matplotlib.patches import Circle
    ax.add_patch(Circle((x, y), 0.17, fc="white", ec=C_TEXT2, lw=1.2))
    ax.text(x - 0.08, y + 0.2, "+", fontsize=9, color=C_TEXT2, ha="right")
    ax.text(x + 0.05, y - 0.22, "-", fontsize=11, color=C_TEXT2, ha="left", va="top")


def _arrow(ax, x1, y1, x2, y2, label=None, ly=0.12):
    ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                arrowprops=dict(arrowstyle="-|>", color=C_TEXT2, lw=1.3, shrinkA=0, shrinkB=0))
    if label:
        ax.text((x1 + x2) / 2, y1 + ly, label, ha="center", va="bottom", fontsize=8.5, color=C_TEXT)


def _ctrl_lines(c, lim):
    l = [f"Kp = {fmt(c.Kp)}"]
    l.append(f"Tn = {fmt(c.Tn)} s" if c.Tn else "kein I-Anteil")
    if c.Tv:
        l.append(f"Tv = {fmt(c.Tv)} s")
    if lim and math.isfinite(lim[0]):
        l.append(f"y: {fmt(lim[0])} ... {fmt(lim[1])}")
    return l


def plot_diagram(rep, plt):
    P = rep["plant"]
    fig, ax = plt.subplots(figsize=(13, 4.4))
    fig.patch.set_facecolor(C_SURF)
    ax.set_xlim(0, 15)
    ax.set_ylim(-2.6, 2.0)
    ax.axis("off")
    yc = 0.35
    if rep["casc"]:
        ii, oo = rep["ii"], rep["oo"]
        Ri, Ro = rep["Ri"], rep["Ro"]
        Ie = rep["ids"]
        ax.text(0.2, yc + 0.1, "w", fontsize=10, color=C_TEXT, ha="center")
        _arrow(ax, 0.4, yc, 1.03, yc)
        _sum(ax, 1.2, yc)
        _arrow(ax, 1.37, yc, 2.0, yc, "e")
        _box(ax, 2.0, yc - 0.75, 2.2, 1.5, "RE_m (aussen)", _ctrl_lines(Ro, rep.get("zlim")),
             accent=C_ORANGE)
        _arrow(ax, 4.2, yc, 5.03, yc, "w_h")
        _sum(ax, 5.2, yc)
        _arrow(ax, 5.37, yc, 6.0, yc, "e_h")
        _box(ax, 6.0, yc - 0.75, 2.2, 1.5, "RE_h (innen)", _ctrl_lines(Ri, rep["ylim"]),
             accent=C_BLUE)
        _arrow(ax, 8.2, yc, 8.9, yc, "y")
        _box(ax, 8.9, yc - 0.6, 2.4, 1.2, "schneller Teil", [f"K={fmt(Ie[ii].K)}",
                                                              f"T-Summe {fmt(Ie[ii].Tsum)} s"])
        _arrow(ax, 11.3, yc, 12.0, yc, P.out_names[ii][:14])
        _box(ax, 12.0, yc - 0.6, 2.2, 1.2, "langsamer Teil", [f"Ersatz T-Summe",
                                                              f"{fmt(rep['ersatz'].Tsum)} s"])
        _arrow(ax, 14.2, yc, 14.95, yc)
        ax.text(14.6, yc + 0.15, P.out_names[oo][:14], fontsize=8.5, ha="center", color=C_TEXT)
        # innere Rueckfuehrung
        xi = 11.65
        ax.plot([xi, xi, 5.2], [yc, -1.05, -1.05], color=C_BLUE, lw=1.4)
        _arrow(ax, 5.2, -1.05, 5.2, yc - 0.17)
        ax.text(8.4, -1.0, f"Rueckfuehrung {P.out_names[ii]} (innerer Kreis)", fontsize=8.5,
                color=C_BLUE, ha="center", va="bottom")
        # aeussere Rueckfuehrung
        ax.plot([14.6, 14.6, 1.2], [yc, -1.9, -1.9], color=C_ORANGE, lw=1.4)
        _arrow(ax, 1.2, -1.9, 1.2, yc - 0.17)
        ax.text(8.0, -1.85, f"Rueckfuehrung {P.out_names[oo]} (aeusserer Kreis)", fontsize=8.5,
                color=C_ORANGE, ha="center", va="bottom")
        ax.set_title("Kaskadenregelung - Werte fuer BORIS", loc="left", fontsize=12,
                     fontweight="bold", color=C_TEXT)
        ax.text(0.2, 1.75, P.source, fontsize=9, color=C_TEXT2)
    else:
        oo, Rs, I = rep["oo"], rep["Ro"], rep["ids"][rep["oo"]]
        ax.text(1.0, yc + 0.1, "w", fontsize=10, color=C_TEXT, ha="center")
        _arrow(ax, 1.2, yc, 2.83, yc)
        _sum(ax, 3.0, yc)
        _arrow(ax, 3.17, yc, 4.2, yc, "e")
        _box(ax, 4.2, yc - 0.75, 2.6, 1.5, f"Regler ({Rs.typ})", _ctrl_lines(Rs, rep["ylim"]),
             accent=C_BLUE)
        _arrow(ax, 6.8, yc, 8.0, yc, "y")
        lines = (P.descs[:4] if P.descs else []) or [I.model_str()]
        _box(ax, 8.0, yc - 0.85, 4.0, 1.7, "Strecke", lines)
        _arrow(ax, 12.0, yc, 13.8, yc)
        ax.text(13.3, yc + 0.15, P.out_names[oo][:16], fontsize=8.5, ha="center", color=C_TEXT)
        ax.plot([13.3, 13.3, 3.0], [yc, -1.4, -1.4], color=C_BLUE, lw=1.4)
        _arrow(ax, 3.0, -1.4, 3.0, yc - 0.17)
        ax.set_title("Regelkreis - Werte fuer BORIS", loc="left", fontsize=12,
                     fontweight="bold", color=C_TEXT)
        ax.text(0.2, 1.75, P.source, fontsize=9, color=C_TEXT2)
    fig.tight_layout()
    return fig


def plot_sim(rep, plt):
    P, R = rep["plant"], rep["final"]
    t = R[:, 0]
    oo = rep["oo"]
    rows = 3 if rep["casc"] else 2
    fig, axs = plt.subplots(rows, 1, figsize=(10, 2.9 * rows), sharex=True)
    fig.patch.set_facecolor(C_SURF)
    ax = axs[0]
    ax.plot(t, R[:, 1], color=C_TEXT2, lw=1.2, ls="--", label="Sollwert w")
    ax.plot(t, R[:, 5 + oo], color=C_ORANGE, lw=2, label=P.out_names[oo])
    if rep.get("existing"):
        ex, Rx = rep["existing"]
        ax.plot(Rx[:, 0], Rx[:, 5 + oo], color=C_AQUA, lw=2,
                label="Regler aus der Datei" + (" (Kaskade)" if rep["casc"] else ""))
    if rep["dist"]:
        ax.axvline(rep["dist"][0], color=C_MUTED, lw=1, ls=":")
        ax.text(rep["dist"][0], ax.get_ylim()[1], f" Stoersprung {rep['dist'][2]} = {fmt(rep['dist'][1])}",
                fontsize=8, color=C_TEXT2, va="top")
    style_ax(ax, "Regelgroesse")
    ax.legend(loc="lower right", fontsize=8, frameon=False, labelcolor=C_TEXT2)
    k = 1
    if rep["casc"]:
        ii = rep["ii"]
        ax = axs[1]
        ax.plot(t, R[:, 2], color=C_TEXT2, lw=1.2, ls="--", label="w_h (Ausgang RE_m)")
        ax.plot(t, R[:, 5 + ii], color=C_BLUE, lw=2, label=P.out_names[ii])
        style_ax(ax, "Innerer Kreis")
        ax.legend(loc="lower right", fontsize=8, frameon=False, labelcolor=C_TEXT2)
        k = 2
    ax = axs[k]
    ax.plot(t, R[:, 3], color=C_BLUE if not rep["casc"] else C_YELLOW, lw=2, label="Stellgroesse y")
    lo, hi = rep["ylim"]
    for v in (lo, hi):
        if math.isfinite(v):
            ax.axhline(v, color=C_MUTED, lw=1, ls=":")
    style_ax(ax, "Stellgroesse (Reglerausgang)")
    ax.set_xlabel("Zeit [s]", color=C_TEXT2, fontsize=9)
    fig.suptitle("Simulation: Start wie in BORIS (Zustaende = 0)" + (" + Stoersprung" if rep["dist"] else ""),
                 x=0.01, ha="left", fontsize=12, fontweight="bold", color=C_TEXT)
    fig.tight_layout()
    return fig


def plot_original(path, plt):
    """Die .bsy so simulieren, wie sie ist (Kontrolle des Einlesens)."""
    _, _, sim = parse_bsy(path)
    tend = sim["tend"] or 10.0
    dt = sim["dt"] or tend / 1000
    if tend / dt > 60000:
        dt = tend / 60000
    G = load_graph(path, dt)
    if not G.sinks:
        return None
    E = Engine(G, dt)
    for _ in range(int(round(tend / dt)) + 1):
        E.step()
    keys = [k for k in G.sinks if isinstance(G.blocks[k], BSink) and G.blocks[k].rec]
    sinks = [G.blocks[k] for k in keys]
    if not sinks:
        return None
    used = [[j + 1 for j, r in enumerate(E.inmap[k]) if r is not None] for k in keys]
    fig, axs = plt.subplots(len(sinks), 1, figsize=(10, 3.2 * len(sinks)), squeeze=False)
    fig.patch.set_facecolor(C_SURF)
    cols = [C_BLUE, C_ORANGE, C_AQUA, C_YELLOW]
    for s, ax, us in zip(sinks, axs[:, 0], used):
        r = np.array(s.rec)
        for j in us:
            ax.plot(r[:, 0], r[:, j], color=cols[(j - 1) % 4], lw=2, label=f"Kanal {j}")
        style_ax(ax, f"{s.name} (deine Datei, mit diesem Tool simuliert)")
        if len(us) > 1:
            ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2)
        ax.set_xlabel("Zeit [s]", color=C_TEXT2, fontsize=9)
    fig.tight_layout()
    return fig




# ================================================== Uebertragungsfunktionen ==
def _trim(p):
    p = np.atleast_1d(np.asarray(p, float))
    nz = np.nonzero(np.abs(p) > 1e-14 * max(1.0, float(np.max(np.abs(p))) if p.size else 1.0))[0]
    return p[nz[0]:] if len(nz) else np.array([0.0])


def tf_minreal(num, den, rtol=2e-4):
    """Gemeinsame Pol-/Nullstellen kuerzen."""
    num, den = _trim(num), _trim(den)
    if num.size == 1 and num[0] == 0:
        return np.array([0.0]), np.array([1.0])
    zs = list(np.roots(num)) if num.size > 1 else []
    ps = list(np.roots(den)) if den.size > 1 else []
    for z in list(zs):
        for p in ps:
            if abs(z - p) <= rtol * max(1.0, abs(p)):
                zs.remove(z)
                ps.remove(p)
                break
    n2 = num[0] * np.real(np.poly(zs)) if zs else np.array([num[0]])
    d2 = den[0] * np.real(np.poly(ps)) if ps else np.array([den[0]])
    return np.atleast_1d(n2), np.atleast_1d(d2)


def tf_norm(num, den):
    """Kurs-/BORIS-Form: niedrigster Nennerkoeffizient = 1 (z.B. 1 + 4 s + 1.75 s^2)."""
    num, den = _trim(num), _trim(den)
    if abs(den[-1]) <= 1e-14 * np.max(np.abs(den)):
        # Strecke mit I-Anteil (kein konstanter Nennerterm): Kursform 1/(T_I s) -> Zaehler normieren
        nz = np.nonzero(np.abs(num) > 1e-14 * np.max(np.abs(num)))[0]
        c = num[nz[-1]]
    else:
        nz = np.nonzero(np.abs(den) > 1e-14 * np.max(np.abs(den)))[0]
        c = den[nz[-1]]
    return num / c, den / c


def poly_str(p, var="s"):
    """absteigende Koeffizienten -> '1 + 4 s + 1.75 s^2' (aufsteigend wie im Kurs)."""
    p = _trim(p)
    asc = p[::-1]
    terms = []
    for i, c in enumerate(asc):
        if abs(c) < 1e-14 * max(1.0, np.max(np.abs(asc))):
            continue
        cs = fmt(float(c), 5)
        if i == 0:
            terms.append(cs)
        elif i == 1:
            terms.append(f"{cs} {var}")
        else:
            terms.append(f"{cs} {var}^{i}")
    out = " + ".join(terms) if terms else "0"
    return out.replace("+ -", "- ")


def coeff_str(p, letter):
    asc = _trim(p)[::-1]
    return ", ".join(f"{letter}{i} = {fmt(float(c), 6)}" for i, c in enumerate(asc))


def tf_str(num, den, Tt=0.0):
    s_ = f"({poly_str(num)}) / ({poly_str(den)})"
    if Tt > 1e-12:
        s_ += f" * e^(-{fmt(Tt, 5)} s)"
    return s_


def tf_gain(num, den):
    num, den = _trim(num), _trim(den)
    return float(num[-1] / den[-1]) if abs(den[-1]) > 1e-15 else math.inf


def tf_timeconst(den):
    den = _trim(den)
    if den.size < 2:
        return [], 0
    ps = np.roots(den)
    tcs = sorted([1 / abs(p) for p in ps if abs(p) > 1e-12], reverse=True)
    nint = int(sum(1 for p in ps if abs(p) <= 1e-12))
    return tcs, nint


def tf_factor_str(num, den, Tt=0.0):
    """Produktform  K/((1+T1 s)(1+T2 s)) e^-Tt s, wenn alle Pole/Nullstellen reell."""
    num, den = _trim(num), _trim(den)
    ps = np.roots(den) if den.size > 1 else np.array([])
    zs = np.roots(num) if num.size > 1 else np.array([])
    if np.any(np.abs(np.imag(ps)) > 1e-9) or np.any(np.abs(np.imag(zs)) > 1e-9):
        return None
    nint = sum(1 for p in ps if abs(p) <= 1e-12)
    fp = [f"(1 + {fmt(1 / -p.real, 5)} s)" for p in ps if abs(p) > 1e-12]
    fz = [f"(1 + {fmt(1 / -z.real, 5)} s)" for z in zs if abs(z) > 1e-12]
    nz0 = sum(1 for z in zs if abs(z) <= 1e-12)
    # Verstaerkung in Zeitkonstantenform
    numr = num[-1 - nz0] if nz0 < num.size else num[0]
    denr = den[-1 - nint] if nint < den.size else den[0]
    K = numr / denr
    top = fmt(float(K), 5) + ("" if nz0 == 0 else " s" + ("" if nz0 == 1 else f"^{nz0}")) + "".join(" " + f for f in fz)
    bot = ("s" + ("" if nint == 1 else f"^{nint}") + " " if nint else "") + " ".join(fp)
    s_ = top + (" / (" + bot.strip() + ")" if bot.strip() else "")
    if Tt > 1e-12:
        s_ += f" * e^(-{fmt(Tt, 5)} s)"
    return s_


def _statischer_wert(P, key, tiefe=0):
    """Konstanter Wert eines Signals, das nur von CONST/festen Eingaengen abhaengt (z.B. Schalter-Steuerung).
    None, wenn nicht konstant bestimmbar."""
    G = P.G
    if tiefe > 50:
        return None
    blk = G.blocks[key]
    if isinstance(blk, BConst):
        return float(blk.out[0])
    if key in G.port_in:
        k = G.port_in.index(key)
        return float(getattr(P, "fixed", {}).get(k, 0.0))
    ins = sorted((dp, a) for (a, ap, d, dp) in G.conns if d == key)
    vals = []
    for dp, a in ins:
        v = _statischer_wert(P, a, tiefe + 1)
        if v is None:
            return None
        vals.append((dp, v))
    if isinstance(blk, BGain):
        return blk.K * vals[0][1] if vals else 0.0
    if isinstance(blk, BSum):
        return sum((blk.signs[dp] if dp < len(blk.signs) else 1.0) * v for dp, v in vals)
    if isinstance(blk, BComp):
        return sum((1.0 if dp == 0 else -1.0) * v for dp, v in vals)
    if isinstance(blk, (BPass, BSat)) and not isinstance(blk, BSink):
        v = vals[0][1] if vals else 0.0
        return min(max(v, blk.lo), blk.hi) if isinstance(blk, BSat) else v
    return None


def _exact_tf_kreis(P, out_idx, in_idx=0):
    """Exakte Uebertragungsfunktion auch MIT Rueckfuehrungen (z.B. Gegen-EMK im Motor):
    lineare Bloecke als Zustandsraum zusammenschalten, Analogschalter mit konstanter Steuerung aufloesen.
    Totzeiten nur ausserhalb von Schleifen. -> (num, den, Tt) oder None"""
    G = P.G
    try:
        src = G.port_in[in_idx]
        dst = G.port_out[out_idx]
    except (IndexError, AttributeError):
        return None
    # Kanten (Quelle, Ziel, Port); Schalter mit konstanter Steuerung aufloesen
    kanten = []
    for (a, ap, d, dp) in G.conns:
        blk = G.blocks[d]
        if isinstance(blk, BSwitch):
            ctrl = next((x for (x, _, y, q) in G.conns if y == d and q == 1), None)
            c = _statischer_wert(P, ctrl) if ctrl is not None else 0.0
            if c is None:
                return None
            aktiv = 0 if abs(c) > 0.5 else 2
            if dp != aktiv:
                continue
            dp = 0
        kanten.append((a, d, dp))
    vor, rueck = {}, {}
    for a, d, dp in kanten:
        vor.setdefault(a, set()).add(d)
        rueck.setdefault(d, set()).add(a)

    def erreichbar(start, nb):
        gesehen, st = {start}, [start]
        while st:
            x = st.pop()
            for y in nb.get(x, ()):
                if y not in gesehen:
                    gesehen.add(y)
                    st.append(y)
        return gesehen
    rel = (erreichbar(src, vor) & erreichbar(dst, rueck)) - {src}
    if dst not in rel:
        return None
    knoten = sorted(rel, key=str)
    idx = {k: i for i, k in enumerate(knoten)}

    def blk_tf(blk):
        if isinstance(blk, (BSum, BComp, BSwitch)):
            return ([1.0], [1.0], 0.0)
        t_ = getattr(blk, "tf", None)
        if t_ is None and isinstance(blk, (BPass, BSat)) and not isinstance(blk, BSink):
            return ([1.0], [1.0], 0.0)
        return t_

    def port_gain(blk, dp):
        if isinstance(blk, BSum):
            return blk.signs[dp] if dp < len(blk.signs) else 1.0
        if isinstance(blk, BComp):
            return 1.0 if dp == 0 else -1.0
        return 1.0
    # Totzeiten: nur ausserhalb von Schleifen, alle Wege gleich lang
    tts = {}
    for k in knoten:
        t_ = blk_tf(G.blocks[k])
        if t_ is None:
            return None
        tts[k] = float(t_[2])
    for k in knoten:
        if tts[k] > 1e-12:
            # liegt k auf einer Schleife? (k von sich selbst aus erreichbar innerhalb rel)
            gesehen, st = set(), [y for y in vor.get(k, ()) if y in rel]
            while st:
                x = st.pop()
                if x == k:
                    return None
                if x in gesehen:
                    continue
                gesehen.add(x)
                st += [y for y in vor.get(x, ()) if y in rel]
    # Ankunftszeit je Knoten (iterativ, Schleifen ohne Totzeit -> konsistent)
    ank = {src: 0.0}
    for _ in range(len(knoten) + 2):
        neu = dict(ank)
        for a, d, dp in kanten:
            if d in rel and a in ank:
                v = ank[a] + (tts[a] if a in tts else 0.0)
                if d in neu and abs(neu[d] - v) > 1e-9:
                    return None
                neu[d] = v
        ank = neu
    Tt_ges = ank.get(dst, 0.0) + tts[dst]
    # Zustandsraum je Block (ohne Totzeit)
    from scipy.linalg import block_diag
    As, Bs, Cs, Ds = [], [], [], []
    for k in knoten:
        n_, d_, _ = blk_tf(G.blocks[k])
        n_, d_ = _trim(np.asarray(n_, float)), _trim(np.asarray(d_, float))
        if len(n_) > len(d_):
            return None
        if len(d_) == 1:
            A_, B_, C_, D_ = np.zeros((0, 0)), np.zeros((0, 1)), np.zeros((1, 0)), np.array([[n_[0] / d_[0]]])
        else:
            A_, B_, C_, D_ = signal.tf2ss(n_, d_)
        As.append(A_); Bs.append(B_); Cs.append(C_); Ds.append(np.atleast_2d(D_))
    m = len(knoten)
    A = block_diag(*As) if any(a.size for a in As) else np.zeros((0, 0))
    B = block_diag(*Bs) if A.size else np.zeros((0, m))
    C = block_diag(*Cs) if A.size else np.zeros((m, 0))
    if B.shape != (A.shape[0], m):
        B = np.zeros((A.shape[0], m)); C = np.zeros((m, A.shape[0]))
        r = 0
        for i, a in enumerate(As):
            nn = a.shape[0]
            B[r:r + nn, i:i + 1] = Bs[i]
            C[i:i + 1, r:r + nn] = Cs[i]
            r += nn
    D = np.diag([d[0, 0] for d in Ds])
    # Verschaltung: u_blk = Kmat y + e U
    Kmat = np.zeros((m, m))
    e = np.zeros((m, 1))
    for a, d, dp in kanten:
        if d not in rel:
            continue
        g = port_gain(G.blocks[d], dp)
        if a == src:
            e[idx[d], 0] += g
        elif a in rel:
            Kmat[idx[d], idx[a]] += g
    # y = C x + D (K y + e U)  ->  y = M (C x + D e U)
    try:
        M = np.linalg.inv(np.eye(m) - D @ Kmat)
    except np.linalg.LinAlgError:
        return None
    Cy, Dy = M @ C, M @ D @ e
    n_x = A.shape[0]
    j = idx[dst]
    if n_x == 0:
        return np.array([float(Dy[j, 0])]), np.array([1.0]), Tt_ges
    Acl = A + B @ Kmat @ Cy
    Bcl = B @ (Kmat @ Dy + e)
    num, den = signal.ss2tf(Acl, Bcl, Cy[j:j + 1, :], Dy[j:j + 1, :])
    num, den = tf_minreal(_trim(num[0]), _trim(den), rtol=1e-5)
    num, den = tf_norm(num, den)
    return num, den, Tt_ges


def exact_tf(P, out_idx, in_idx=0):
    """Exakte Uebertragungsfunktion Eingang -> Ausgang aus den Bloecken (ohne Offsets/Konstanten).
    Nur moeglich, wenn alle Bloecke auf den Wegen linear sind und keine Rueckfuehrung dazwischen liegt."""
    G = P.G
    try:
        src = G.port_in[in_idx]
        dst = G.port_out[out_idx]
    except (IndexError, AttributeError):
        return None
    outs = {}
    for (a, ap, d, dp) in G.conns:
        outs.setdefault(a, []).append((d, dp))
    paths = []

    def port_gain(blk, dp):
        if isinstance(blk, BSum):
            return blk.signs[dp] if dp < len(blk.signs) else 1.0
        if isinstance(blk, BComp):
            return 1.0 if dp == 0 else -1.0
        return 1.0

    def blk_tf(blk):
        if isinstance(blk, (BSum, BComp)):
            return ([1.0], [1.0], 0.0)
        t_ = getattr(blk, "tf", None)
        if t_ is None and isinstance(blk, (BPass, BSat)) and not isinstance(blk, BSink):
            return ([1.0], [1.0], 0.0)      # Port-/Label-Bloecke, Begrenzer im linearen Bereich
        return t_

    ok = [True]

    def dfs(node, num, den, Tt, onpath, depth):
        if not ok[0] or depth > 400:
            ok[0] = False
            return
        for (d, dp) in outs.get(node, []):
            if d in onpath:
                ok[0] = False          # Rueckfuehrung innerhalb der Strecke
                return
            blk = G.blocks[d]
            t_ = blk_tf(blk)
            if t_ is None:
                if isinstance(blk, BSink):
                    continue
                ok[0] = False
                return
            g = port_gain(blk, dp)
            n2 = np.polymul(num, np.asarray(t_[0], float) * g)
            d2 = np.polymul(den, t_[1])
            if d == dst:
                paths.append((n2, d2, Tt + t_[2]))
                continue
            dfs(d, n2, d2, Tt + t_[2], onpath | {d}, depth + 1)

    dfs(src, np.array([1.0]), np.array([1.0]), 0.0, {src}, 0)
    if not ok[0]:
        try:
            return _exact_tf_kreis(P, out_idx, in_idx)     # Rueckfuehrung / Schalter -> Zustandsraum
        except Exception:
            return None
    if not paths:
        return None
    Tt0 = paths[0][2]
    if any(abs(p[2] - Tt0) > 1e-9 for p in paths):
        return None
    num, den = np.array([0.0]), np.array([1.0])
    for (n2, d2, _) in paths:
        num = np.polyadd(np.polymul(num, d2), np.polymul(n2, den))
        den = np.polymul(den, d2)
    num, den = tf_minreal(num, den)
    num, den = tf_norm(num, den)
    return num, den, Tt0


def tf_divide(a, b):
    """G_a / G_b (z.B. y->Raum geteilt durch y->Zuluft = Zuluft->Raum)."""
    num = np.polymul(a[0], b[1])
    den = np.polymul(a[1], b[0])
    num, den = tf_minreal(num, den)
    num, den = tf_norm(num, den)
    return num, den, a[2] - b[2]


def ctrl_tf(c):
    """G_R(s) eines PID in BORIS-Form als (num, den) absteigend."""
    Kp, Tn, Tv = c.Kp, c.Tn, c.Tv
    if Tn and Tv:
        return [Kp * Tn * Tv, Kp * Tn, Kp], [Tn, 0.0]
    if Tn:
        return [Kp * Tn, Kp], [Tn, 0.0]
    if Tv:
        return [Kp * Tv, Kp], [1.0]
    return [Kp], [1.0]


def ctrl_tf_str(c):
    if c.Tn and c.Tv:
        form = f"Kp (1 + 1/(Tn s) + Tv s) = {fmt(c.Kp)} (1 + 1/({fmt(c.Tn)} s) + {fmt(c.Tv)} s)"
    elif c.Tn:
        form = f"Kp (1 + 1/(Tn s)) = {fmt(c.Kp)} (1 + 1/({fmt(c.Tn)} s))"
    elif c.Tv:
        form = f"Kp (1 + Tv s) = {fmt(c.Kp)} (1 + {fmt(c.Tv)} s)"
    else:
        form = f"Kp = {fmt(c.Kp)}"
    n_, d_ = ctrl_tf(c)
    return form, tf_str(n_, d_)


# ============================================================ Vorsteuerung ==
def design_ff(num, den, Tt, args, label):
    """Kapitel 6: F_VS = 1/F_RS * 1/(1+Tp s)^r  (dynamisch) bzw. 1/K (statisch)."""
    num, den = _trim(num), _trim(den)
    out = {"label": label, "plant": (num, den, Tt)}
    K = tf_gain(num, den)
    out["K"] = K
    out["static"] = (np.array([1.0 / K]), np.array([1.0])) if math.isfinite(K) and K != 0 else None
    r = den.size - num.size
    out["r"] = r
    tcs, nint = tf_timeconst(den)
    if args.tp:
        Tp = args.tp
        tp_src = "vorgegeben (--tp)"
    elif tcs:
        Tp = min(tcs) / args.tp_faktor
        tp_src = f"kleinste Zeitkonstante {fmt(min(tcs))} s / {fmt(args.tp_faktor)}"
    else:
        Tp = None
        tp_src = None
    out["Tp"], out["tp_src"] = Tp, tp_src
    zs = np.roots(num) if num.size > 1 else []
    out["rhp_zero"] = bool(any(np.real(z) > 1e-12 for z in zs))
    if r < 0 or Tp is None or out["rhp_zero"]:
        out["dyn"] = None
    else:
        dvs = np.array(num, float)
        for _ in range(r):
            dvs = np.polymul(dvs, [Tp, 1.0])
        nvs = np.array(den, float)
        out["dyn"] = (nvs, dvs)
    return out


def ff_block(ffd, kind, dt):
    if kind == "statisch" or ffd.get("dyn") is None:
        n_, d_ = ffd["static"]
    else:
        n_, d_ = ffd["dyn"]
    return BLTI("VS", list(n_), list(d_), dt, "Vorsteuerung", avg=True)


def resp_metrics(t, x, w_final):
    x0 = x[0]
    dw = w_final - x0
    if abs(dw) < 1e-12:
        return {}
    h = (x - x0) / dw
    out = {}
    i90 = np.nonzero(h >= 0.9)[0]
    out["t90"] = float(t[i90[0]]) if len(i90) else None
    i100 = np.nonzero(h >= 1.0)[0]
    out["t100"] = float(t[i100[0]]) if len(i100) else None
    out["os"] = max(0.0, float(np.max(h)) - 1.0)
    out["ts"] = settle_time(t, x, w_final, dw)
    return out


def tf_section(rep):
    """Uebertragungsfunktionen + Vorsteuerung berechnen (fuer Bericht und Simulation)."""
    P, args = rep["plant"], rep["args"]
    ii, oo, casc = rep["ii"], rep["oo"], rep["casc"]
    T = {"exact": {}, "model": {}}
    for j, I in enumerate(rep["ids"]):
        T["exact"][j] = exact_tf(P, j) if hasattr(P, "G") else None
        T["model"][j] = I.tf()
    # Strecke, die der Vorsteuerung "gegenuebersteht"
    if casc:
        ex_o, ex_i = T["exact"].get(oo), T["exact"].get(ii)
        if ex_o is not None and ex_i is not None:
            vs_plant = tf_divide(ex_o, ex_i)
            vs_src = f"exakt: {P.out_names[ii]} -> {P.out_names[oo]} (innerer Kreis als ~1 angenommen)"
        else:
            vs_plant = rep["ersatz"].tf()
            vs_src = "identifizierte Ersatzstrecke (w_h -> " + P.out_names[oo] + ")"
        Ki = rep["ids"][ii].K
        Ko = rep["ids"][oo].K
        c_off = rep["ids"][oo].x0 - (Ko / Ki) * rep["ids"][ii].x0
        T["ersatz_model"] = rep["ersatz"].tf()
    else:
        ex = T["exact"].get(oo)
        if ex is not None:
            vs_plant, vs_src = ex, f"exakt aus den Bloecken: {P.in_names[0]} -> {P.out_names[oo]}"
        else:
            vs_plant, vs_src = T["model"][oo], "identifiziertes Modell"
        c_off = rep["ids"][oo].x0
    T["vs_src"] = vs_src
    T["c_off"] = float(c_off)
    T["ff"] = design_ff(vs_plant[0], vs_plant[1], vs_plant[2], args, vs_src)
    return T


def tf_report(rep):
    T = rep.get("tf")
    if not T:
        return []
    P = rep["plant"]
    L = ["", "UEBERTRAGUNGSFUNKTIONEN  (G(s); Frequenzgang F(jw): s -> jw)"]
    for j, I in enumerate(rep["ids"]):
        L.append(f"  Strecke {P.in_names[0]} -> {P.out_names[j]}:")
        ex = T["exact"].get(j)
        if ex is not None:
            n_, d_, tt = ex
            L.append(f"    exakt (aus den Bloecken):  G(s) = {tf_str(n_, d_, tt)}")
            fs = tf_factor_str(n_, d_, tt)
            if fs:
                L.append(f"                               = {fs}")
            L.append(f"    BORIS s-Ue-Funktion: {coeff_str(n_, 'b')};  {coeff_str(d_, 'a')}"
                     + (f";  dazu Totzeit Tt = {fmt(tt, 5)} s" if tt > 1e-12 else ""))
        n_, d_, tt = T["model"][j]
        L.append(f"    identifiziert ({I.model_str()}):  G(s) = {tf_str(n_, d_, tt)}")
        if ex is None:
            L.append(f"    BORIS s-Ue-Funktion: {coeff_str(n_, 'b')};  {coeff_str(d_, 'a')}"
                     + (f";  dazu Totzeit Tt = {fmt(tt, 5)} s" if tt > 1e-12 else ""))
        L.append("    (Offset/Anfangswert ist nicht Teil von G(s): G beschreibt nur die Aenderungen.)")
    if rep["casc"]:
        n_, d_, tt = T["ersatz_model"]
        L.append(f"  Ersatzstrecke aussen (w_h -> {P.out_names[rep['oo']]}, innerer Kreis geschlossen):")
        L.append(f"    identifiziert ({rep['ersatz'].model_str()}):  G(s) = {tf_str(n_, d_, tt)}")
        regs = [("RE_h", rep["Ri"]), ("RE_m", rep["Ro"])]
    else:
        regs = [("Regler", rep["Ro"])]
    for nm, c in regs:
        form, poly = ctrl_tf_str(c)
        n_, d_ = ctrl_tf(c)
        L.append(f"  {nm}:  G_R(s) = {form}")
        L.append(f"          = {poly}    ({coeff_str(n_, 'b')}; {coeff_str(d_, 'a')})")
    L.append("  Regelkreis:  G_0(s) = G_R(s) * G_S(s)   (offener Kreis)")
    L.append("               G_w(s) = G_0 / (1 + G_0)    (Fuehrung: w -> x)")
    L.append("               G_z(s) = G_Sz / (1 + G_0)   (Stoerung: z -> x)")
    if rep["casc"]:
        L.append("  Kaskade: aussen wirkt G_0,aussen = G_R,m * G_w,innen * G_S,langsam mit G_w,innen ~ 1")
    return L


def ff_report(rep):
    T = rep.get("tf")
    if not T or not T.get("ff"):
        return []
    f = T["ff"]
    P = rep["plant"]
    num, den, Tt = f["plant"]
    L = ["", "VORSTEUERUNG  (Kapitel 6: y = y_RE + y_VS)"]
    L.append(f"  Kompensierte Strecke: {f['label']}")
    L.append(f"    F_RS = {tf_str(num, den, Tt)}")
    L.append(f"    ideal: F_VS = 1/F_RS  -> nicht realisierbar (Zaehlergrad > Nennergrad"
             + (", Totzeit nicht invertierbar)" if Tt > 1e-12 else ")"))
    if f["static"] is not None:
        L.append(f"  a) statische Kompensation:  F_VS = 1/K = 1/{fmt(f['K'], 5)} = {fmt(1 / f['K'], 5)}")
    if f["dyn"] is not None:
        nv, dv = f["dyn"]
        L.append(f"  b) dynamische Kompensation: Tp = {fmt(f['Tp'], 4)} s  ({f['tp_src']}), {f['r']} Faktor(en) (1 + Tp s)")
        L.append(f"     F_VS = 1/F_RS * 1/(1 + Tp s)^{f['r']} = {tf_str(nv, dv)}")
        L.append(f"     BORIS 'Benutzerdefinierte s-Uebertragungsfunktion' (Palette Dynamik):")
        L.append(f"       Zaehler: Grad {len(_trim(nv)) - 1}:  {coeff_str(nv, 'b')}")
        L.append(f"       Nenner:  Grad {len(_trim(dv)) - 1}:  {coeff_str(dv, 'a')}")
    elif f["rhp_zero"]:
        L.append("  b) dynamisch NICHT moeglich: Strecke hat Nullstelle rechts (Inverse waere instabil) -> nur statisch")
    elif f["Tp"] is None:
        L.append("  b) dynamisch: keine Zeitkonstante gefunden -> Tp mit --tp vorgeben")
    if Tt > 1e-12:
        L.append(f"     Hinweis: Die Totzeit {fmt(Tt, 4)} s kann keine Vorsteuerung aufheben - x reagiert fruehestens nach Tt.")
    c = T["c_off"]
    if abs(c) > 1e-9:
        L.append(f"  Offset: Die Strecke hat einen Grundwert {fmt(c, 5)} (x bei Eingang 0).")
        L.append(f"     -> Eingang der Vorsteuerung = w - {fmt(c, 5)} (Verknuepfer mit CONST), sonst stimmt y_VS stationaer nicht.")
    vs = rep.get("vs_sim")
    if vs:
        L.append("  Aufbau in BORIS:")
        tgt = "Ausgang RE_m (= Sollwert w_h)" if rep["casc"] else "Reglerausgang y_RE"
        L.append(f"     w -> [Verknuepfer w - c] -> [F_VS] -> y_VS;  Verknuepfer {tgt} + y_VS -> Begrenzer -> weiter")
        lo, hi = rep.get("zlim") if rep["casc"] else rep["ylim"]
        if math.isfinite(lo):
            L.append(f"     Begrenzer (Palette Statik) nach der Summe: {fmt(lo)} ... {fmt(hi)}; Anti-Windup im PID beibehalten")
        L.append(f"  Simulation (Sollwertsprung auf w = {fmt(rep['w'])}, Start wie BORIS):")
        L.append("                         Anregelzeit 90 %   erstes Erreichen w   Ueberschwingen   Ausregelzeit 2 %")
        for lab, m in vs["metrics"]:
            def tt_(v):
                return f"{fmt(v, 4)} s" if v is not None else "-"
            L.append(f"     {lab:<20}{tt_(m.get('t90')):>14}{tt_(m.get('t100')):>20}"
                     f"{fmt(100 * m.get('os', 0), 3) + ' %':>17}{tt_(m.get('ts')):>19}")
        if vs.get("sat"):
            L.append("     ! Mit Vorsteuerung laeuft die Stellgroesse in die Begrenzung - Effekt dadurch kleiner")
    return L


def plot_ff(rep, plt):
    vs = rep.get("vs_sim")
    if not vs:
        return None
    P, oo = rep["plant"], rep["oo"]
    fig, axs = plt.subplots(2, 1, figsize=(10, 6.6), sharex=True)
    fig.patch.set_facecolor(C_SURF)
    ax = axs[0]
    R0, Rs, Rd = rep["final"], vs.get("static"), vs.get("dyn")
    ax.plot(R0[:, 0], R0[:, 1], color=C_TEXT2, lw=1.2, ls="--", label="Sollwert w")
    ax.plot(R0[:, 0], R0[:, 5 + oo], color=C_MUTED, lw=2, label="ohne Vorsteuerung")
    if Rs is not None:
        ax.plot(Rs[:, 0], Rs[:, 5 + oo], color=C_AQUA, lw=2, label="statische Vorsteuerung")
    if Rd is not None:
        ax.plot(Rd[:, 0], Rd[:, 5 + oo], color=C_ORANGE, lw=2, label="dynamische Vorsteuerung")
    style_ax(ax, f"Regelgroesse {P.out_names[oo]}")
    ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="lower right")
    ax = axs[1]
    col = 2 if rep["casc"] else 3
    lab = "w_h (RE_m + VS)" if rep["casc"] else "y (RE + VS)"
    ax.plot(R0[:, 0], R0[:, col], color=C_MUTED, lw=1.5, label=lab.split(" ")[0] + " ohne VS")
    Rx = Rd if Rd is not None else Rs
    if Rx is not None:
        ax.plot(Rx[:, 0], Rx[:, col], color=C_ORANGE, lw=2, label=lab + " mit VS")
        ax.plot(Rx[:, 0], Rx[:, -1], color=C_BLUE, lw=1.5, ls="--", label="Anteil y_VS")
    style_ax(ax, "Stellgroesse: Summe aus Regler und Vorsteuerung (begrenzt)")
    ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="upper right")
    ax.set_xlabel("Zeit [s]", color=C_TEXT2, fontsize=9)
    tss = [m.get("ts") for _, m in vs["metrics"] if m.get("ts")]
    if tss:
        tmax = min(1.6 * max(tss), R0[-1, 0])
        if rep.get("dist") and rep["dist"][0] < R0[-1, 0]:
            tmax = min(tmax, rep["dist"][0])
        for a in axs:
            a.set_xlim(0, tmax)
    fig.suptitle("Vorsteuerung (Kapitel 6): Fuehrungssprung mit / ohne", x=0.01, ha="left",
                 fontsize=12, fontweight="bold", color=C_TEXT)
    fig.tight_layout()
    return fig


# ============================================ Stoergroessenaufschaltung (Kap. 7) ==
def _step_on(Pop, u_base, idx, du, T):
    """Sprung du auf Eingang idx ab Arbeitspunkt (Stellgroesse fest) -> t, rec, t0."""
    p = copy.deepcopy(Pop)
    n = max(50, int(T / p.dt))
    pre = int(0.05 * n)
    us = list(u_base)
    us[idx] += du
    rec = np.vstack([p.run(u_base, pre), p.run(us, n)])
    t = np.arange(len(rec)) * p.dt
    return t, rec, t[pre]


def design_sga(Gz, Gy, args):
    """Kapitel 7:  F_SGA = 1/F_RS1  mit  F_RS1 = G_y->x / G_z->x  (F_RS2 kuerzt sich).
    Gz, Gy = (num, den, Tt) absteigend. Liefert dict mit ideal/statisch/dynamisch."""
    out = {}
    rs1 = tf_divide(Gy, Gz)
    out["rs1"] = rs1
    # Kursform (wie Bsp. 6.2.2): F_SGA = Nenner(F_RS1) / Zaehler(F_RS1), z.B. (1 + T1 s) / K
    num, den, Tt = _trim(rs1[1]), _trim(rs1[0]), -rs1[2]
    out["ideal"] = (num, den, Tt)
    K = tf_gain(num, den)
    out["K"] = K
    out["static"] = (np.array([K]), np.array([1.0])) if math.isfinite(K) else None
    out["at_input"] = (num.size == 1 and den.size == 1 and abs(Tt) < 1e-12)
    # Totzeit: F_SGA = 1/F_RS1 enthaelt e^(+Tt1 s) -> nicht realisierbar
    out["Tt_rs1"] = -Tt
    out["Tt"] = Tt if Tt > 1e-12 else 0.0
    # Pole von F_SGA rechts (= Nullstellen von F_RS1 rechts) -> instabil
    ps = np.roots(den) if den.size > 1 else []
    out["unstable"] = bool(any(np.real(p) > 1e-12 for p in ps))
    r = num.size - den.size            # so viele (1 + Tp s) fehlen im Nenner
    out["r"] = max(r, 0)
    tcs, _ = tf_timeconst(num)         # = Zeitkonstanten von F_RS1 (werden invertiert)
    if args.tp:
        Tp, tp_src = args.tp, "vorgegeben (--tp)"
    elif tcs:
        Tp = min(tcs) / args.tp_faktor
        tp_src = f"kleinste Zeitkonstante von F_RS1 {fmt(min(tcs))} s / {fmt(args.tp_faktor)}"
    else:
        Tp, tp_src = None, None
    out["Tp"], out["tp_src"] = (Tp, tp_src) if r > 0 else (None, None)
    if out["unstable"] or (r > 0 and Tp is None):
        out["dyn"] = None
    else:
        dv = np.array(den, float)
        for _ in range(max(r, 0)):
            dv = np.polymul(dv, [Tp, 1.0])
        out["dyn"] = (np.array(num, float), dv)
    return out


def sga_block(d, kind, dt):
    n_, d_ = d["static"] if kind == "statisch" or d.get("dyn") is None else d["dyn"]
    return BLTI("SGA", list(n_), list(d_), dt, "Stoergroessenaufschaltung", avg=True)


def sga_dict(d, kind, dt, at):
    blk = sga_block(d, kind, dt)
    dly = BDelay("SGA_Tt", 1.0, d["Tt"], dt) if (kind != "statisch" and d["Tt"] > 0) else None
    return {"blk": blk, "dly": dly, "at": at}


def _dist_metrics(t, x, x_ref, band_abs, t_z):
    m = t >= t_z
    e = x[m] - x_ref
    tt = t[m] - t_z
    i = int(np.argmax(np.abs(e)))
    out = {"max": float(e[i]), "t_max": float(tt[i]),
           "iae": float(_trapz(np.abs(e), tt)), "e_end": float(e[-1])}
    err = np.abs(e) > band_abs
    if not err.any():
        out["ts"] = 0.0
    elif err[-1]:
        out["ts"] = None
    else:
        out["ts"] = float(tt[np.nonzero(err)[0][-1] + 1])
    return out


def sga_section(rep, kz, wf, zf):
    P, args = rep["plant"], rep["args"]
    ii, oo, casc = rep["ii"], rep["oo"], rep["casc"]
    ctx = rep["ctx"]
    Pop, x_op, u_op = ctx["Pop"], ctx["x_op"], ctx["u_op"]
    zname = P.in_names[kz]
    S = {"kz": kz, "zname": zname}
    # --- Wirkung von z (Stellgroesse festgehalten) ----------------------------
    T_h = 12 * P.Tsum
    u_base = [u_op] + [0.0] * (P.n_in - 1)
    dzt = rep["dist"][1] if rep.get("dist") else 1.0
    for _ in range(4):
        tz, recz, t0z = _step_on(Pop, u_base, kz, 1.0, T_h)
        tail = recz[int(0.9 * len(recz)):]
        if np.all(np.ptp(tail, axis=0) <= 1e-3 * np.maximum(np.max(np.abs(recz - recz[0]), axis=0), 1e-12)):
            break
        T_h *= 2
    Kz = recz[-1] - recz[0]
    S["Kz"] = Kz
    wirkt = np.abs(Kz) > 1e-9 * max(1.0, float(np.max(np.abs(recz))))
    if not wirkt[oo] and not (casc and wirkt[ii]):
        raise ToolError(f"'{zname}' wirkt (stationaer) nicht auf {P.out_names[oo]}")
    # --- Eingriffspunkt -------------------------------------------------------
    # Kaskade: Aufschaltung auf die Stellgroesse nur, wenn z rein in Reihe VOR der
    # Hilfsregelgroesse eingreift (dann gilt G_z->xo = G_z->xi * G_xi->xo). Sonst (z.B.
    # Lastmoment beim Motor) auf den Sollwert des Hilfsreglers.
    serie = False
    if casc and wirkt[ii]:
        Kyi, Kyo = rep["ids"][ii].K, rep["ids"][oo].K
        if abs(Kyi) > 1e-12:
            soll = Kz[ii] * Kyo / Kyi
            serie = abs(Kz[oo] - soll) <= 0.05 * max(abs(Kz[oo]), abs(soll), 1e-12)
    if casc and serie:
        at, j = "u", ii
        S["where"] = (f"z greift VOR der Hilfsregelgroesse {P.out_names[ii]} ein -> Aufschaltung auf die "
                      f"Stellgroesse {P.in_names[0]} (Ausgang RE_h)")
    elif casc:
        at, j = "w", oo
        S["where"] = (f"z wirkt nicht (nur) ueber {P.out_names[ii]} -> Aufschaltung auf den Sollwert des "
                      f"Hilfsreglers (Ausgang RE_m), innerer Kreis geschlossen")
    else:
        at, j = "u", oo
        S["where"] = f"Aufschaltung auf die Stellgroesse {P.in_names[0]} (Reglerausgang)"
    S["at"], S["j"] = at, j
    # --- Uebertragungsfunktionen: exakt, sonst identifiziert -----------------
    src = "exakt aus den Bloecken"
    if at == "w" and wirkt[ii]:
        Gz = None                     # z->xo haengt vom inneren Regler ab -> identifizieren
    else:
        Gz = exact_tf(P, j, kz)
    if at == "w":
        a, b = exact_tf(P, oo, 0), exact_tf(P, ii, 0)
        Gy = tf_divide(a, b) if (a is not None and b is not None) else None
    else:
        Gy = exact_tf(P, j, 0)
    if Gz is None or Gy is None:
        src = "aus identifizierten Modellen (Naeherung)"
        if at == "w":
            # Stoersprung bei geschlossenem innerem Kreis, w_h konstant
            Tz = 15 * rep["ersatz"].Tsum
            Ri0 = rep["Ri"].copy()
            Rzc = simulate(Pop, Tz, Ri0, ii, w=(lambda t: x_op[ii]),
                           z=(lambda t: 1.0 if t >= 0.02 * Tz else 0.0), i_init=u_op, zidx=kz)
            Iz = identify_step(Rzc[:, 0], Rzc[:, 5 + oo], 0.02 * Tz, 1.0,
                               f"{zname} -> {P.out_names[oo]} (innen geschlossen)")
            Gy = rep["ersatz"].tf()
        else:
            Iz = identify_step(tz, recz[:, j], t0z, 1.0, f"{zname} -> {P.out_names[j]}")
            Gy = rep["ids"][j].tf()
        Gz = Iz.tf()
        S["Iz"] = Iz
        warn("SGA aus identifizierten Modellen entworfen (Rueckfuehrung in der Strecke / innerer Kreis) - "
             "Kompensation nur naeherungsweise, in BORIS pruefen")
    S["src"] = src
    S["Gz"], S["Gy"] = Gz, Gy
    d = design_sga(Gz, Gy, args)
    S.update(d)
    if d["Tt_rs1"] > 1e-12:
        warn(f"F_RS1 enthaelt die Totzeit {fmt(d['Tt_rs1'], 4)} s - die kann keine SGA aufheben "
             "(Stoerung wirkt schneller als die Stellgroesse). Totzeit in F_SGA weggelassen.")
    if d["unstable"]:
        warn("F_RS1 hat eine Nullstelle rechts -> 1/F_RS1 instabil, nur statische SGA moeglich")

    # --- d) Stoersprung am Arbeitspunkt: ohne / statisch / dynamisch ---------
    Ts = rep["ersatz"].Tsum if casc else rep["ids"][oo].Tsum
    T = max(10 * Ts, 8 * P.Tsum)
    t_z = 0.05 * T
    # Stoersprung fuer den Vergleich so gross, dass die SGA nicht in die Begrenzung laeuft
    dz = dzt
    lim = rep["ylim"] if at == "u" else rep.get("zlim")
    ref = u_op if at == "u" else x_op[ii]
    peak = abs(d["K"]) if math.isfinite(d["K"]) else 0.0
    if d["dyn"] is not None:
        nv, dv = d["dyn"]
        if len(_trim(nv)) == len(_trim(dv)):
            peak = max(peak, abs(_trim(nv)[0] / _trim(dv)[0]))
    S["dz_red"] = False
    if lim and math.isfinite(lim[0]) and peak > 0:
        room = min(ref - lim[0], lim[1] - ref)
        if room > 0 and abs(dz) * peak > 0.8 * room:
            dz = math.copysign(float(f"{0.8 * room / peak:.2g}"), dzt)
            S["dz_red"] = True
    zf_d = (lambda t: dz if t >= t_z else 0.0)
    wc = (lambda t: x_op[oo])

    def run(sg):
        if casc:
            return simulate(Pop, T, rep["Ri"], ii, rep["Ro"], oo, w=wc, z=zf_d, i_init=u_op,
                            o_init=x_op[ii], zidx=kz, sga=sg)
        return simulate(Pop, T, rep["Ro"], oo, w=wc, z=zf_d, i_init=u_op, zidx=kz, sga=sg)

    runs = [("ohne SGA", run(None))]
    if d["static"] is not None:
        runs.append(("statische SGA", run(sga_dict(d, "statisch", P.dt, at))))
    if d["dyn"] is not None:
        runs.append(("dynamische SGA", run(sga_dict(d, "dynamisch", P.dt, at))))
    e0 = runs[0][1][:, 5 + oo] - x_op[oo]
    band = max(0.02 * float(np.max(np.abs(e0))), 1e-12)
    S["band"] = band
    S["dz"], S["t_z"], S["T"] = dz, t_z, T
    S["runs"] = [(lab, R, _dist_metrics(R[:, 0], R[:, 5 + oo], x_op[oo], band, t_z)) for lab, R in runs]
    S["x_ref"] = x_op[oo]
    S["sat"] = False
    for col, lm in ((3, rep["ylim"]), (2, rep.get("zlim") if casc else None)):
        if lm and math.isfinite(lm[0]):
            for lab, R in runs[1:]:
                if np.any(np.abs(R[:, col] - lm[0]) < 1e-9) or np.any(np.abs(R[:, col] - lm[1]) < 1e-9):
                    S["sat"] = True
    # --- e) Gesamttest wie in BORIS: Fuehrungssprung + Stoersprung, SGA an/aus -
    ms = {lab: m["iae"] for lab, _, m in S["runs"]}
    kind = "dynamisch" if d["dyn"] is not None else "statisch"
    if kind == "dynamisch" and ms.get("statische SGA", math.inf) < ms.get("dynamische SGA", math.inf):
        kind = "statisch"
    if d["static"] is not None:
        sg = sga_dict(d, kind, P.dt, at)
        if casc:
            Rg = simulate(P, rep["Tend"], rep["Ri"], ii, rep["Ro"], oo, w=wf, z=zf, zidx=kz, sga=sg)
        else:
            Rg = simulate(P, rep["Tend"], rep["Ro"], oo, w=wf, z=zf, zidx=kz, sga=sg)
        S["gesamt"] = (kind, Rg)
    return S


def sga_report(rep):
    S = rep.get("sga")
    if not S:
        return []
    P = rep["plant"]
    oo = rep["oo"]
    j = S["j"]
    L = ["", "STOERGROESSENAUFSCHALTUNG  (Kapitel 7:  y = y_RE - y_SGA,  F_SGA = 1/F_RS1)"]
    L.append(f"  Messbare Stoergroesse z = {S['zname']}   (Eingang {S['kz'] + 1})")
    L.append(f"  Eingriff: {S['where']}")
    L.append(f"  Uebertragungsfunktionen ({S['src']}):")
    yname = "w_h" if S["at"] == "w" else P.in_names[0]
    L.append(f"    z -> {P.out_names[j]}:          G_z = F_RS2      = {tf_str(*S['Gz'])}")
    L.append(f"    {yname} -> {P.out_names[j]}:  G_y = F_RS1*F_RS2 = {tf_str(*S['Gy'])}")
    n1, d1, t1 = S["rs1"]
    L.append(f"    => F_RS1 = G_y / G_z = {tf_str(n1, d1, max(t1, 0.0))}"
             + ("   (F_RS2 kuerzt sich heraus - spielt fuer die SGA keine Rolle)" if S["src"].startswith("exakt") else ""))
    fs = tf_factor_str(n1, d1, max(t1, 0.0))
    if fs:
        L.append(f"             = {fs}")
    if S["at_input"]:
        L.append("    z greift am Streckeneingang an: F_RS1 = 1  ->  F_SGA = 1 (z einfach vom Reglerausgang abziehen)")
    ni, di, ti = S["ideal"]
    L.append(f"  ideal: F_SGA = 1/F_RS1 = {tf_str(ni, di, ti if ti > 0 else 0.0)}"
             + ("" if (len(_trim(ni)) <= len(_trim(di)) and S['Tt_rs1'] <= 1e-12)
                else "   -> so nicht realisierbar"))
    if S["static"] is not None:
        L.append(f"  a) statische SGA:  F_SGA = 1/K_RS1 = {fmt(S['K'], 5)}"
                 f"   (K_RS1 = {fmt(1 / S['K'], 5) if S['K'] else 'inf'})")
    if S["dyn"] is not None:
        nv, dv = S["dyn"]
        if S["r"] > 0:
            L.append(f"  b) dynamische SGA: Tp = {fmt(S['Tp'], 4)} s  ({S['tp_src']}), "
                     f"{S['r']} Faktor(en) (1 + Tp s)")
            L.append(f"     F_SGA = 1/F_RS1 * 1/(1 + Tp s)^{S['r']} = {tf_str(nv, dv)}")
        else:
            L.append(f"  b) dynamische SGA (ohne Tp realisierbar): F_SGA = {tf_str(nv, dv)}")
        L.append("     BORIS 'Benutzerdefinierte s-Uebertragungsfunktion' (Palette Dynamik):")
        L.append(f"       Zaehler: Grad {len(_trim(nv)) - 1}:  {coeff_str(nv, 'b')}")
        L.append(f"       Nenner:  Grad {len(_trim(dv)) - 1}:  {coeff_str(dv, 'a')}")
        if S["Tt"] > 0:
            L.append(f"       + Totzeit-Block Tt = {fmt(S['Tt'], 5)} s in Reihe (z wirkt erst spaeter auf x)")
    elif S["unstable"]:
        L.append("  b) dynamisch NICHT moeglich (F_RS1 hat Nullstelle rechts) -> nur statisch")
    if S["Tt_rs1"] > 1e-12:
        L.append(f"     ! Totzeit {fmt(S['Tt_rs1'], 4)} s in F_RS1 nicht kompensierbar (waere ein Blick in die Zukunft)")
    L.append("  Aufbau in BORIS:")
    tgt = "Ausgang RE_m" if S["at"] == "w" else "Reglerausgang y_RE"
    nxt = "Sollwert RE_h" if S["at"] == "w" else "Begrenzer -> Strecke"
    L.append(f"     z (gemessen) -> [F_SGA]" + (" -> [Totzeit]" if S["Tt"] > 0 else "")
             + f" -> y_SGA;  Verknuepfer: + {tgt}, - y_SGA -> {nxt}")
    lim = rep["ylim"] if S["at"] == "u" else rep.get("zlim")
    if lim and math.isfinite(lim[0]):
        L.append(f"     Begrenzung nach der Summe: {fmt(lim[0])} ... {fmt(lim[1])}; Anti-Windup beibehalten")
    L.append(f"  d) Stoersprung {S['zname']} = {fmt(S['dz'])} am Arbeitspunkt (w konstant = {fmt(S['x_ref'])})"
             + ("  [verkleinert, damit y_SGA nicht in die Begrenzung laeuft]:" if S.get("dz_red") else ":"))
    L.append(f"                         max. Abweichung   bei        Ausregelzeit (+-{fmt(S['band'], 3)})   IAE")
    iae0 = S["runs"][0][2]["iae"]
    for lab, _, m in S["runs"]:
        ts = f"{fmt(m['ts'], 4)} s" if m["ts"] is not None else "-"
        rel = f"  ({fmt(100 * m['iae'] / iae0, 3)} %)" if iae0 > 0 and lab != "ohne SGA" else ""
        L.append(f"     {lab:<18}{fmt(m['max'], 4):>14}{fmt(m['t_max'], 4) + ' s':>11}{ts:>22}"
                 f"{fmt(m['iae'], 4):>12}{rel}")
    if S["sat"]:
        L.append("     ! Mit SGA laeuft die Stellgroesse in die Begrenzung - Kompensation dadurch unvollstaendig")
    ms = {lab: m for lab, _, m in S["runs"]}
    if "dynamische SGA" in ms and "statische SGA" in ms and ms["dynamische SGA"]["iae"] > ms["statische SGA"]["iae"]:
        why = []
        if S["Tt_rs1"] > 1e-12:
            why.append(f"die Totzeit {fmt(S['Tt_rs1'], 3)} s in F_RS1 kann nicht kompensiert werden -> "
                       "die dynamische SGA greift zu frueh ein")
        if S.get("Iz") is not None:
            why.append("Entwurf aus Naeherungsmodellen")
        if S["at"] == "w":
            why.append("Hilfskreis ist nicht ideal (~1 angenommen) und folgt den schnellen y_SGA-Spitzen nicht")
        if S["sat"]:
            why.append("Begrenzung")
        L.append("     ! Dynamische SGA ist hier NICHT besser als die statische" + (": " + "; ".join(why) if why else "")
                 + " -> statische SGA verwenden oder Tp vergroessern (--tp)")
    if S.get("gesamt"):
        kind, Rg = S["gesamt"]
        L.append(f"  e) Gesamttest wie oben (Sollwert w = {fmt(rep['w'])}, Stoersprung bei t = "
                 f"{fmt(rep['dist'][0])} s) mit {kind}er SGA (die bessere aus d) -> Bild '_stoeraufschaltung' (unten)")
    L.append("  Hinweise: SGA wirkt nur auf Stoerungen, nicht auf Fuehrung. Nie perfekt (Modellfehler,")
    L.append("     Begrenzung) - den Rest regelt der Regler aus. Voraussetzung: z messbar + Eingriffsort bekannt.")
    return L


def plot_sga(rep, plt):
    S = rep.get("sga")
    if not S:
        return None
    P, oo = rep["plant"], rep["oo"]
    has_g = S.get("gesamt") is not None
    fig, axs = plt.subplots(3 if has_g else 2, 1, figsize=(10, 9.4 if has_g else 6.6))
    fig.patch.set_facecolor(C_SURF)
    cols = {"ohne SGA": C_MUTED, "statische SGA": C_AQUA, "dynamische SGA": C_ORANGE}
    ax = axs[0]
    ax.axhline(S["x_ref"], color=C_TEXT2, lw=1.0, ls="--", label="Sollwert")
    for lab, R, m in S["runs"]:
        ax.plot(R[:, 0], R[:, 5 + oo], color=cols[lab], lw=2,
                label=f"{lab}  (max. {fmt(m['max'], 3)})")
    style_ax(ax, f"d) Stoersprung {S['zname']} = {fmt(S['dz'])} bei t = {fmt(S['t_z'], 3)} s:  "
                 f"Regelgroesse {P.out_names[oo]}")
    ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="best")
    ax = axs[1]
    col = 3 if S["at"] == "u" else 2
    lab_y = P.in_names[0] if S["at"] == "u" else "w_h"
    for lab, R, _ in S["runs"]:
        ax.plot(R[:, 0], R[:, col], color=cols[lab], lw=1.6, label=f"{lab_y} {lab}")
    R = S["runs"][-1][1]
    if len(S["runs"]) > 1:
        ax.plot(R[:, 0], -R[:, -2], color=C_BLUE, lw=1.3, ls="--", label="- y_SGA (Anteil)")
    style_ax(ax, "Stellgroesse: y_RE - y_SGA (begrenzt)" if S["at"] == "u"
             else "Sollwert Hilfsregler: w_h = Ausgang RE_m - y_SGA (begrenzt)")
    ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="upper right")
    ax.set_xlabel("Zeit [s]", color=C_TEXT2, fontsize=9)
    tss = [m["ts"] for _, _, m in S["runs"] if m["ts"]]
    if tss:
        tmax = min(S["t_z"] + 1.5 * max(tss), S["T"])
        for a in axs[:2]:
            a.set_xlim(0, tmax)
    if has_g:
        kind, Rg = S["gesamt"]
        R0 = rep["final"]
        ax = axs[2]
        ax.plot(R0[:, 0], R0[:, 1], color=C_TEXT2, lw=1.2, ls="--", label="Sollwert w")
        ax.plot(R0[:, 0], R0[:, 5 + oo], color=C_MUTED, lw=2, label="SGA aus")
        ax.plot(Rg[:, 0], Rg[:, 5 + oo], color=C_ORANGE, lw=2, label=f"{kind}e SGA an")
        if rep.get("dist"):
            ax.axvline(rep["dist"][0], color=C_YELLOW, lw=1, ls=":")
        style_ax(ax, f"e) Gesamttest: Fuehrungssprung + Stoersprung {rep['dist'][2]} = "
                     f"{fmt(rep['dist'][1])} bei t = {fmt(rep['dist'][0])} s")
        ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="best")
        ax.set_xlabel("Zeit [s]", color=C_TEXT2, fontsize=9)
    fig.suptitle("Stoergroessenaufschaltung (Kapitel 7)", x=0.01, ha="left",
                 fontsize=12, fontweight="bold", color=C_TEXT)
    fig.tight_layout()
    return fig


# ======================================================= Sinus / Frequenzgang ==
def sine_fit(t, x, w):
    """x ~ a*sin(wt) + b*cos(wt) + c + d*t  ->  Amplitude, Phase [rad], Mittelwert, Guete."""
    t = np.asarray(t, float)
    M = np.column_stack([np.sin(w * t), np.cos(w * t), np.ones_like(t), t - t.mean()])
    coef, *_ = np.linalg.lstsq(M, x, rcond=None)
    fit = M @ coef
    ss = float(np.sum((x - x.mean()) ** 2)) or 1e-30
    r2 = 1 - float(np.sum((x - fit) ** 2)) / ss
    return math.hypot(coef[0], coef[1]), math.atan2(coef[1], coef[0]), coef[2], r2


def model_fr(I, w):
    """Frequenzgang des identifizierten Modells."""
    return I.fr(w)


def ctrl_fr(c, w, dt=0.0):
    jw = 1j * np.asarray(w, float)
    C = np.ones_like(jw)
    if c.Tn:
        C = C + 1 / (jw * c.Tn)
    if c.Tv:
        C = C + jw * c.Tv / (1 + jw * max(c.T1 or 0.0, dt))
    return c.Kp * C


def fix_branch(G, Gref):
    """Phase des gemessenen Frequenzgangs auf den Zweig des Modells legen (Totzeit!)."""
    ph = np.angle(G)
    ref = np.unwrap(np.angle(Gref))
    ph = ph + 2 * np.pi * np.round((ref - ph) / (2 * np.pi))
    return np.abs(G) * np.exp(1j * ph), ph


def grid(Tsum, dt, lo=0.1, hi=30.0, n=32):
    wmax = min(hi / Tsum, 2 * np.pi / (25 * dt))
    wmin = lo / Tsum
    return np.logspace(np.log10(wmin), np.log10(max(wmax, 3 * wmin)), n)


def fr_open(Pop, u_op, amp, ws, outs, Tsum, label):
    """Strecke: Sinus auf y, Antwort an den Ausgaengen 'outs' messen."""
    G = np.zeros((len(outs), len(ws)), complex)
    for k, w in enumerate(ws):
        per = 2 * np.pi / w
        p = copy.deepcopy(Pop)
        dt = p.dt
        n_set = int(max(6 * Tsum, per) / dt)
        n_m = max(int(per / dt), 20)
        uz = [0.0] * (p.n_in - 1)
        for i in range(n_set):
            p.step([u_op + amp * math.sin(w * i * dt)] + uz)
        tt, rec = np.empty(n_m), np.empty((n_m, len(outs)))
        for i in range(n_m):
            t = (n_set + i) * dt
            y = p.step([u_op + amp * math.sin(w * t)] + uz)
            tt[i] = t + dt
            rec[i] = [y[j] for j in outs]
        for jj in range(len(outs)):
            A, ph, _, _ = sine_fit(tt, rec[:, jj], w)
            G[jj, k] = A / amp * np.exp(1j * ph)
        print(f"\r    {label}: {k + 1}/{len(ws)}", end="", flush=True)
    print()
    return G


def fr_closed(Pop, Ri, ii, oo, w0, u_op, amp, ws, Tsum, label):
    """Innerer Kreis geschlossen: Sinus auf w_h, Antwort innen (T_i) und aussen (G_ersatz)."""
    Gi, Go = np.zeros(len(ws), complex), np.zeros(len(ws), complex)
    for k, w in enumerate(ws):
        per = 2 * np.pi / w
        T = max(6 * Tsum, per) + per
        R = simulate(Pop, T, Ri, ii, w=lambda t, w=w: w0 + amp * math.sin(w * t), i_init=u_op)
        m = R[:, 0] >= R[-1, 0] - per
        tt = R[m, 0] + Pop.dt
        Ai, pi_, _, _ = sine_fit(tt, R[m, 5 + ii], w)
        Gi[k] = Ai / amp * np.exp(1j * pi_)
        if oo is not None:
            Ao, po, _, _ = sine_fit(tt, R[m, 5 + oo], w)
            Go[k] = Ao / amp * np.exp(1j * po)
        print(f"\r    {label}: {k + 1}/{len(ws)}", end="", flush=True)
    print()
    return Gi, Go


def margins(ws, L):
    """Durchtrittsfrequenz, Phasenreserve, Amplitudenreserve aus dem offenen Kreis."""
    mag = np.abs(L)
    ph = np.unwrap(np.angle(L))
    lw = np.log10(ws)
    out = {"wc": None, "pm": None, "wpi": None, "gm": None}
    idx = np.nonzero((mag[:-1] >= 1) & (mag[1:] < 1))[0]
    if len(idx):
        k = idx[0]
        f = (0 - np.log10(mag[k])) / (np.log10(mag[k + 1]) - np.log10(mag[k]))
        out["wc"] = 10 ** (lw[k] + f * (lw[k + 1] - lw[k]))
        out["pm"] = math.degrees(ph[k] + f * (ph[k + 1] - ph[k])) + 180.0
    idx = np.nonzero((ph[:-1] > -np.pi) & (ph[1:] <= -np.pi))[0]
    if len(idx):
        k = idx[0]
        f = (-np.pi - ph[k]) / (ph[k + 1] - ph[k])
        out["wpi"] = 10 ** (lw[k] + f * (lw[k + 1] - lw[k]))
        m = 10 ** (np.log10(mag[k]) + f * (np.log10(mag[k + 1]) - np.log10(mag[k])))
        out["gm"] = -20 * math.log10(m)
    T = L / (1 + L)
    Tm = np.abs(T)
    out["Mr"] = 20 * math.log10(float(Tm.max()) / max(float(Tm[0]), 1e-12))
    T0 = Tm[0]
    idx = np.nonzero(Tm < T0 / math.sqrt(2))[0]
    out["wb"] = float(ws[idx[0]]) if len(idx) else None
    return out


def pm_rating(pm):
    if pm is None:
        return "-"
    if pm < 0:
        return "INSTABIL"
    if pm < 30:
        return "kritisch, stark schwingend"
    if pm < 45:
        return "schwach gedaempft (gutes Stoerverhalten, Ueberschwingen)"
    if pm < 65:
        return "gut gedaempft (typischer Zielbereich)"
    return "sehr gut gedaempft / eher langsam"


def sine_test(rep, which, w, amp, ctx, label):
    """Zeitbereichstest: Sinus auf Sollwert ('fuehr') oder Stoerung ('stoer')."""
    P = rep["plant"]
    ii, oo, casc = rep["ii"], rep["oo"], rep["casc"]
    per = 2 * np.pi / w
    Ts = rep["ids"][oo].Tsum if not casc else rep["ersatz"].Tsum
    T = max(8 * Ts, 3 * per) + 3 * per
    x0 = ctx["x_op"]
    if which == "fuehr":
        wf = (lambda t: x0[oo] + amp * math.sin(w * t))
        zf = None
    else:
        wf = (lambda t: x0[oo])
        zf = (lambda t: amp * math.sin(w * t))
    if casc:
        R = simulate(ctx["Pop"], T, rep["Ri"], ii, rep["Ro"], oo, w=wf, z=zf,
                     i_init=ctx["u_op"], o_init=x0[ii], zidx=rep.get("zidx") or 1)
    else:
        R = simulate(ctx["Pop"], T, rep["Ro"], oo, w=wf, z=zf, i_init=ctx["u_op"],
                     zidx=rep.get("zidx") or 1)
    m = R[:, 0] >= R[-1, 0] - 2 * per
    tt = R[m, 0] + ctx["Pop"].dt
    Ax, px, _, _ = sine_fit(tt, R[m, 5 + oo], w)
    res = {"R": R, "w": w, "amp": amp, "which": which, "Ax": Ax, "label": label,
           "sat": bool(np.any(np.abs(R[m, 3] - rep["ylim"][0]) < 1e-9) or
                       np.any(np.abs(R[m, 3] - rep["ylim"][1]) < 1e-9))}
    if which == "fuehr":
        res["ratio"] = Ax / amp
        res["phase"] = math.degrees((px + np.pi) % (2 * np.pi) - np.pi)
    else:
        # ohne Regelung (Stellgroesse eingefroren) zum Vergleich
        p = copy.deepcopy(ctx["Pop"])
        n = int(T / p.dt)
        out = np.empty(n)
        for i in range(n):
            t = i * p.dt
            uu = [ctx["u_op"]] + [0.0] * (p.n_in - 1)
            uu[rep.get("zidx") or 1] = zf(t)
            out[i] = p.step(uu)[oo]
        tt0 = np.arange(n) * p.dt + p.dt
        m0 = tt0 >= tt0[-1] - 2 * per
        A0, _, _, _ = sine_fit(tt0[m0], out[m0], w)
        res["A0"], res["R0"] = A0, (tt0 - p.dt, out)
        res["ratio"] = Ax / A0 if A0 > 1e-15 else math.nan
    return res


def freq_analysis(rep, args):
    P, ctx = rep["plant"], rep["ctx"]
    ii, oo, casc = rep["ii"], rep["oo"], rep["casc"]
    lo, hi = rep["ylim"]
    limited = math.isfinite(lo) and math.isfinite(hi)
    u_op = ctx["u_op"]
    amp_u = 0.05 * (hi - lo) if limited else 0.1 * abs(rep["step"][3])
    if limited:
        amp_u = min(amp_u, 0.9 * (u_op - lo), 0.9 * (hi - u_op))
    fr = {"amp_u": amp_u, "u_op": u_op}
    dt = P.dt
    if casc:
        Ii, Ie = rep["ids"][ii], rep["ersatz"]
        wi = grid(Ii.Tsum, dt)
        Gi = fr_open(ctx["Pop_i"], u_op, amp_u, wi, [ii], Ii.Tsum, "Strecke innen")[0]
        Gi, _ = fix_branch(Gi, model_fr(Ii, wi))
        Li = ctrl_fr(rep["Ri"], wi, dt) * Gi
        fr["inner"] = dict(w=wi, G=Gi, Gm=model_fr(Ii, wi), L=Li, m=margins(wi, Li),
                           name=f"{P.out_names[ii]} (innen)")
        wo = grid(Ie.Tsum, dt, hi=20.0)
        amp_w = 0.5 * ctx["dh"]
        Ti, Ge = fr_closed(ctx["Pop"], rep["Ri"], ii, oo, ctx["x_op"][ii], u_op, amp_w, wo,
                           Ie.Tsum, "Ersatzstrecke aussen")
        Ge, _ = fix_branch(Ge, model_fr(Ie, wo))
        Lo = ctrl_fr(rep["Ro"], wo, dt) * Ge
        fr["outer"] = dict(w=wo, G=Ge, Gm=model_fr(Ie, wo), L=Lo, m=margins(wo, Lo),
                           name=f"{P.out_names[oo]} (aussen, Ersatzstrecke)")
        fr["Ti"] = (wo, Ti)
        main_m = fr["outer"]["m"]
    else:
        Io = rep["ids"][oo]
        wo = grid(Io.Tsum, dt)
        G = fr_open(ctx["Pop"], u_op, amp_u, wo, [oo], Io.Tsum, "Strecke")[0]
        G, _ = fix_branch(G, model_fr(Io, wo))
        L = ctrl_fr(rep["Ro"], wo, dt) * G
        fr["outer"] = dict(w=wo, G=G, Gm=model_fr(Io, wo), L=L, m=margins(wo, L),
                           name=P.out_names[oo])
        main_m = fr["outer"]["m"]
    # ---- Sinustests im Zeitbereich
    wc = main_m["wc"] or 1.0 / (rep["ersatz"].Tsum if casc else rep["ids"][oo].Tsum)
    w_f = args.sinusfreq if args.sinusfreq else 0.3 * wc
    a_f = args.sinusamp if args.sinusamp else ctx["ds"]
    fr["test_f"] = sine_test(rep, "fuehr", w_f, a_f, ctx, "Fuehrung")
    if P.n_in >= 2:
        if casc and fr["inner"]["m"]["wc"]:
            w_z = 0.3 * fr["inner"]["m"]["wc"]
        else:
            w_z = w_f
        if args.sinusfreq:
            w_z = args.sinusfreq
        dz = rep["dist"][1] if rep.get("dist") else 1.0
        fr["test_z"] = sine_test(rep, "stoer", w_z, abs(dz), ctx, "Stoerung")
    for key in ("inner", "outer"):
        if key in fr and fr[key]["m"]["pm"] is not None and fr[key]["m"]["pm"] < 30:
            warn(f"Phasenreserve {key} nur {fmt(fr[key]['m']['pm'], 3)} Grad - Regler zu scharf")
        if key in fr and fr[key]["m"]["gm"] is not None and fr[key]["m"]["gm"] < 6:
            warn(f"Amplitudenreserve {key} nur {fmt(fr[key]['m']['gm'], 3)} dB (< 6 dB) - "
                 "Regelkreis neigt zum Schwingen, Kp etwas verkleinern")
    if fr["test_f"]["sat"]:
        warn("Im Sinus-Fuehrungstest laeuft die Stellgroesse in die Begrenzung - Amplitude kleiner waehlen")
    return fr


def fr_report(rep):
    fr = rep.get("fr")
    if not fr:
        return []
    L = ["", "5) FREQUENZGANG (Sinus-Anregung, eingeschwungen ausgewertet)",
         f"   Sinus auf y: Offset (Arbeitspunkt) {fmt(fr['u_op'])}, Amplitude {fmt(fr['amp_u'])}"]
    for key, lab in (("inner", "innerer Kreis  (RE_h x Strecke)"), ("outer", "aeusserer Kreis" if rep["casc"]
                                                                       else "Regelkreis")):
        if key not in fr:
            continue
        m = fr[key]["m"]
        L.append(f"  {lab}:")
        if m["wc"]:
            L.append(f"    Durchtrittsfrequenz  wc = {fmt(m['wc'])} rad/s   (f = {fmt(m['wc'] / 2 / math.pi)} Hz)")
            L.append(f"    Phasenreserve        = {fmt(m['pm'], 3)} Grad   -> {pm_rating(m['pm'])}")
        else:
            L.append("    kein Durchtritt im Messbereich")
        if m["gm"] is not None:
            L.append(f"    Amplitudenreserve    = {fmt(m['gm'], 3)} dB  (bei w = {fmt(m['wpi'])} rad/s)"
                     + ("   ok" if m["gm"] >= 6 else "   ZU KLEIN (< 6 dB)"))
        else:
            L.append("    Amplitudenreserve    = > Messbereich (Phase erreicht -180 Grad nicht)")
        if m["wb"]:
            L.append(f"    Bandbreite (-3 dB)   = {fmt(m['wb'])} rad/s,  Resonanzueberhoehung {fmt(m['Mr'], 2)} dB")
    tf = fr["test_f"]
    L.append("")
    L.append("6) SINUSTEST IM ZEITBEREICH")
    L.append(f"   Fuehrung: w = Arbeitspunkt + {fmt(tf['amp'])}*sin({fmt(tf['w'])} t)   "
             f"(Periode {fmt(2 * math.pi / tf['w'], 3)} s)")
    L.append(f"     -> Regelgroesse folgt mit Amplitude {fmt(tf['Ax'])} = {fmt(100 * tf['ratio'], 3)} %,"
             f" Phasenverschiebung {fmt(tf['phase'], 3)} Grad")
    if "test_z" in fr:
        tz = fr["test_z"]
        L.append(f"   Stoerung: {rep['plant'].in_names[1]} = {fmt(tz['amp'])}*sin({fmt(tz['w'])} t)")
        L.append(f"     -> ohne Regler schwankt die Regelgroesse um +/-{fmt(tz['A0'])}, mit Regler um "
                 f"+/-{fmt(tz['Ax'])}  (= {fmt(100 * tz['ratio'], 3)} %)")
    L.append("   In BORIS nachstellen: Generator auf 'Sinus', Kreisfrequenz = w, Amplitude wie oben,")
    L.append("   Offset = Arbeitspunkt. Simulationszeit mind. 5 Perioden + Einschwingzeit.")
    return L


def _bode_col(axm, axp, d, title, color_g, color_l, plot_T=None):
    w = d["w"]
    axm.semilogx(w, 20 * np.log10(np.abs(d["Gm"])), color=color_g, lw=1.2, ls="--", label="Modell Strecke")
    axm.semilogx(w, 20 * np.log10(np.abs(d["G"])), "o", color=color_g, ms=4, label="Strecke (Sinus-Messung)")
    axm.semilogx(w, 20 * np.log10(np.abs(d["L"])), color=color_l, lw=2, label="offener Kreis R*G")
    if plot_T is not None:
        axm.semilogx(plot_T[0], 20 * np.log10(np.abs(plot_T[1])), color=C_AQUA, lw=1.5,
                     label="geschlossener Kreis")
    axm.axhline(0, color=C_MUTED, lw=1)
    ph_g = np.degrees(np.unwrap(np.angle(d["G"])))
    ph_l = np.degrees(np.unwrap(np.angle(d["L"])))
    axp.semilogx(w, np.degrees(np.unwrap(np.angle(d["Gm"]))), color=color_g, lw=1.2, ls="--")
    axp.semilogx(w, ph_g, "o", color=color_g, ms=4)
    axp.semilogx(w, ph_l, color=color_l, lw=2)
    if plot_T is not None:
        axp.semilogx(plot_T[0], np.degrees(np.unwrap(np.angle(plot_T[1]))), color=C_AQUA, lw=1.5)
    axp.axhline(-180, color=C_MUTED, lw=1)
    m = d["m"]
    if m["wc"]:
        axm.axvline(m["wc"], color=C_TEXT2, lw=1, ls=":")
        axp.axvline(m["wc"], color=C_TEXT2, lw=1, ls=":")
        axp.annotate("", xy=(m["wc"], m["pm"] - 180), xytext=(m["wc"], -180),
                     arrowprops=dict(arrowstyle="<->", color=C_TEXT, lw=1.2))
        axp.text(m["wc"] * 1.12, -180 + m["pm"] / 2, f"Phasenreserve {m['pm']:.0f} Grad",
                 fontsize=8.5, color=C_TEXT, va="center")
    if m["gm"] is not None and m["wpi"]:
        axm.annotate("", xy=(m["wpi"], 0), xytext=(m["wpi"], -m["gm"]),
                     arrowprops=dict(arrowstyle="<->", color=C_TEXT, lw=1.2))
        axm.text(m["wpi"] * 1.12, -m["gm"] / 2, f"Amplitudenreserve {m['gm']:.1f} dB",
                 fontsize=8.5, color=C_TEXT, va="center")
    style_ax(axm, title)
    style_ax(axp)
    axm.set_ylabel("Betrag [dB]", color=C_TEXT2, fontsize=9)
    axp.set_ylabel("Phase [Grad]", color=C_TEXT2, fontsize=9)
    axp.set_xlabel("Kreisfrequenz w [rad/s]", color=C_TEXT2, fontsize=9)
    axm.legend(fontsize=7.5, frameon=False, labelcolor=C_TEXT2, loc="lower left")
    lo_ = min(-60, np.nanmin(20 * np.log10(np.abs(d["L"]))))
    axm.set_ylim(max(lo_, -80), None)


def plot_bode(rep, plt):
    fr = rep["fr"]
    cols = 2 if "inner" in fr else 1
    fig, axs = plt.subplots(2, cols, figsize=(7 * cols, 7), squeeze=False, sharex="col")
    fig.patch.set_facecolor(C_SURF)
    c = 0
    if "inner" in fr:
        _bode_col(axs[0, 0], axs[1, 0], fr["inner"], "Innerer Kreis: " + fr["inner"]["name"], C_BLUE, C_ORANGE)
        c = 1
    d = fr["outer"]
    Tcl = (d["w"], d["L"] / (1 + d["L"]))
    _bode_col(axs[0, c], axs[1, c], d, ("Aeusserer Kreis: " if rep["casc"] else "Regelkreis: ") + d["name"],
              C_BLUE, C_ORANGE, Tcl)
    fig.suptitle("Bode-Diagramm (Frequenzgang aus Sinus-Anregung)", x=0.01, ha="left",
                 fontsize=12, fontweight="bold", color=C_TEXT)
    fig.tight_layout()
    return fig


def plot_nyquist(rep, plt):
    fr = rep["fr"]
    fig, ax = plt.subplots(figsize=(7, 6.2))
    fig.patch.set_facecolor(C_SURF)
    th = np.linspace(0, 2 * np.pi, 200)
    ax.plot(np.cos(th), np.sin(th), color=C_GRID, lw=1.2)
    for key, col, lab in (("inner", C_BLUE, "innen"), ("outer", C_ORANGE, "aussen" if rep["casc"] else "Kreis")):
        if key not in fr:
            continue
        L, w, m = fr[key]["L"], fr[key]["w"], fr[key]["m"]
        wlim = 2.5 * max(m["wc"] or 0, m["wpi"] or 0) or w[-1]
        k = w <= wlim
        # zwischen den Messpunkten mit dem Modellverlauf verfeinern (glatte Kurve)
        wd = np.logspace(np.log10(w[0]), np.log10(w[k][-1]), 600)
        corr = np.interp(np.log10(wd), np.log10(w), np.log(np.abs(L))) + 1j * np.interp(
            np.log10(wd), np.log10(w), np.unwrap(np.angle(L)))
        Ld = np.exp(corr)
        ax.plot(Ld.real, Ld.imag, color=col, lw=2, label=f"offener Kreis {lab}")
        ax.plot(L.real[k], L.imag[k], "o", color=col, ms=3)
        if m["pm"] is not None:
            ax.plot([0, math.cos(math.radians(m["pm"] - 180))], [0, math.sin(math.radians(m["pm"] - 180))],
                    color=col, lw=1, ls=":")
    ax.plot([-1], [0], "x", color=C_TEXT, ms=10, mew=2)
    ax.text(-1, 0.08, " kritischer Punkt -1", fontsize=8.5, color=C_TEXT)
    ax.set_xlim(-2.5, 1.5)
    ax.set_ylim(-2.5, 1.0)
    ax.set_aspect("equal")
    style_ax(ax, "Ortskurve (Nyquist) des offenen Kreises")
    ax.set_xlabel("Re", color=C_TEXT2, fontsize=9)
    ax.set_ylabel("Im", color=C_TEXT2, fontsize=9)
    ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="lower right")
    fig.tight_layout()
    return fig


def plot_sinetest(rep, plt):
    fr = rep["fr"]
    tests = [fr["test_f"]] + ([fr["test_z"]] if "test_z" in fr else [])
    fig, axs = plt.subplots(len(tests), 1, figsize=(12, 3.6 * len(tests)), squeeze=False)
    fig.patch.set_facecolor(C_SURF)
    oo = rep["oo"]
    name = rep["plant"].out_names[oo]
    for ax, tr in zip(axs[:, 0], tests):
        R = tr["R"]
        if tr["which"] == "fuehr":
            ax.plot(R[:, 0], R[:, 1], color=C_TEXT2, lw=1.2, ls="--", label="Sollwert w (Sinus)")
            ax.plot(R[:, 0], R[:, 5 + oo], color=C_ORANGE, lw=2, label=name)
            txt = (f"w = {fmt(tr['w'])} rad/s:  Amplitude {fmt(100 * tr['ratio'], 3)} %,  "
                   f"Phase {fmt(tr['phase'], 3)} Grad")
            style_ax(ax, "Sinus auf den Sollwert")
        else:
            t0, x0 = tr["R0"]
            ax.plot(t0, x0, color=C_MUTED, lw=1.5, label="ohne Regler (y fest)")
            ax.plot(R[:, 0], R[:, 5 + oo], color=C_ORANGE, lw=2, label="mit Regler")
            txt = (f"Stoerung {fmt(tr['amp'])}*sin({fmt(tr['w'])} t):  Schwankung "
                   f"+/-{fmt(tr['A0'])} -> +/-{fmt(tr['Ax'])}  ({fmt(100 * tr['ratio'], 3)} %)")
            style_ax(ax, f"Sinus-Stoerung auf {rep['plant'].in_names[1]}")
        ax.text(1.0, 1.02, txt, transform=ax.transAxes, fontsize=9, color=C_TEXT, ha="right", va="bottom")
        ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="upper left", bbox_to_anchor=(1.0, 1.0))
        ax.set_xlabel("Zeit [s]", color=C_TEXT2, fontsize=9)
    fig.tight_layout()
    return fig


# ------------------------------------------------- Sinus in Messdaten ---
def detect_sine(t, v):
    """Ist v ein Sinus? -> (w, Amplitude, Phase, Offset) oder None."""
    v = np.asarray(v, float)
    if np.ptp(v) < 1e-12 or len(v) < 40:
        return None
    tg = np.linspace(t[0], t[-1], 4096)
    vg = np.interp(tg, t, v)
    vg = vg - vg.mean()
    F = np.abs(np.fft.rfft(vg * np.hanning(len(vg))))
    k = int(np.argmax(F[1:]) + 1)
    w0 = 2 * np.pi * k / (tg[-1] - tg[0])
    best = None
    for w in w0 * np.linspace(0.85, 1.15, 61):
        A, ph, c, r2 = sine_fit(t, v, w)
        if best is None or r2 > best[4]:
            best = (w, A, ph, c, r2)
    try:
        r = least_squares(lambda p: p[1] * np.sin(p[0] * t + p[2]) + p[3] - v,
                          [best[0], best[1], best[2], best[3]])
        w, A, ph, c = r.x
        r2 = 1 - np.sum(r.fun ** 2) / np.sum((v - v.mean()) ** 2)
        if A < 0:
            A, ph = -A, ph + np.pi
        best = (abs(w), A, ph, c, r2)
    except ValueError:
        pass
    if best is None or best[4] <= 0.97:
        return None
    # echter Sinus: mindestens 2 volle Perioden in der Messung (sonst ist es z.B. eine Sprungantwort)
    if best[0] * (t[-1] - t[0]) / (2 * np.pi) < 2.0:
        return None
    return best


def sine_data_analysis(path, args, plt):
    names, data = load_table(path)
    t = data[:, 0]
    cols = list(range(1, data.shape[1]))
    inp = pick_col(args.eingang, names) if args.eingang else None
    cand = [inp] if inp is not None else cols
    found = None
    for i in cand:
        s_ = detect_sine(t, data[:, i])
        if s_ is not None and not is_step(data[:, i]):
            found = (i, s_)
            break
    if found is None:
        return None
    i, (w, A, ph_u, c, r2) = found
    print(f"  Sinus-Anregung erkannt: '{names[i]}'  w = {fmt(w)} rad/s, Amplitude {fmt(A)}, Offset {fmt(c)}")
    per = 2 * np.pi / w
    t_end = t[-1]
    m = t >= max(t[0], t_end - 2 * per * max(1, int((t_end - t[0]) / per / 4)))
    m = t >= t_end - max(2 * per, 0.5 * (t_end - t[0])) if m.sum() < 20 else m
    Au, pu, _, _ = sine_fit(t[m], data[m, i], w)
    L = ["=" * 72, "BORIS Regler-Assistent - Sinus-Messung (Frequenzgang-Punkt)", "=" * 72,
         f"Datei: {os.path.basename(path)}",
         f"Anregung '{names[i]}': Offset {fmt(c)}, Amplitude {fmt(Au)}, w = {fmt(w)} rad/s "
         f"(f = {fmt(w / 2 / np.pi)} Hz, Periode {fmt(per)} s)",
         f"Ausgewertet: letzte {fmt(t[m][-1] - t[m][0], 3)} s (eingeschwungener Teil)", ""]
    res = []
    for j in cols:
        if j == i or np.ptp(data[:, j]) < 1e-12:
            continue
        Ay, py, cy, r2y = sine_fit(t[m], data[m, j], w)
        G = Ay / Au
        dph = math.degrees((py - pu + np.pi) % (2 * np.pi) - np.pi)
        if dph > 0:
            dph -= 360
        res.append((j, Ay, cy, G, dph, r2y))
        L.append(f"  {names[j]}:")
        L.append(f"    Mittelwert {fmt(cy)}, Amplitude {fmt(Ay)}  (Fit-Guete R^2 = {fmt(r2y, 3)})")
        L.append(f"    |G(jw)| = {fmt(G)}  = {fmt(20 * math.log10(G) if G > 0 else -999, 3)} dB")
        L.append(f"    Phase   = {fmt(dph, 4)} Grad")
        if -90 < dph < 0:
            T1 = math.tan(math.radians(-dph)) / w
            K1 = G * math.sqrt(1 + (w * T1) ** 2)
            L.append(f"    falls PT1:  T = tan(-phi)/w = {fmt(T1)} s,  K = |G|*sqrt(1+(wT)^2) = {fmt(K1)}")
        if -180 < dph <= -90:
            L.append("    Phase < -90 Grad -> mindestens 2. Ordnung bzw. Totzeit; ein Messpunkt reicht nicht fuer ein Modell")
        if r2y < 0.9:
            L.append("    ! Antwort ist kaum sinusfoermig (nichtlinear/Begrenzung/noch nicht eingeschwungen?)")
    L.append("")
    L.append("Fuer ein komplettes Bode-Diagramm: Messung bei mehreren Frequenzen wiederholen")
    L.append("(z.B. 0.1/T ... 10/T) oder einen Sprung messen - dann rechnet das Tool den Regler.")
    L.append("=" * 72)
    text = "\n".join(L)
    fig, axs = plt.subplots(len(res) + 1, 1, figsize=(10, 2.8 * (len(res) + 1)), squeeze=False, sharex=True)
    fig.patch.set_facecolor(C_SURF)
    ax = axs[0, 0]
    ax.plot(t, data[:, i], color=C_BLUE, lw=1.5, label=names[i])
    style_ax(ax, f"Anregung: {names[i]}")
    for k, (j, Ay, cy, G, dph, r2y) in enumerate(res):
        ax = axs[k + 1, 0]
        ax.plot(t, data[:, j], color=C_ORANGE, lw=1.5, label=names[j])
        tf = t[m]
        Ayf, pyf, cyf, _ = sine_fit(tf, data[m, j], w)
        ax.plot(tf, cyf + Ayf * np.sin(w * tf + pyf), color=C_TEXT, lw=1, ls="--", label="Sinus-Fit")
        style_ax(ax, f"{names[j]}:  |G| = {fmt(G)},  Phase = {fmt(dph, 4)} Grad")
        ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="upper right")
    axs[-1, 0].set_xlabel("Zeit [s]", color=C_TEXT2, fontsize=9)
    fig.tight_layout()
    return text, fig


# ================================================================ Bericht ===
def ctrl_report(title, c, lim, aw=True):
    L = [f"  {title}", f"    Reglertyp      : {c.typ}", f"    KPR            = {fmt(c.Kp, 5)}"]
    L.append(f"    Ti (TN)        = {fmt(c.Tn, 5)} s" if c.Tn else "    Ti (TN)        = -  (I-Anteil aus)")
    L.append(f"    Td (TV)        = {fmt(c.Tv, 5)} s" if c.Tv else "    Td (TV)        = -  (D-Anteil aus)")
    if lim and math.isfinite(lim[0]):
        L.append(f"    Begrenzung     : ymin = {fmt(lim[0])}   ymax = {fmt(lim[1])}"
                 + ("   -> Anti-Windup-Halt" if aw and c.Tn else ""))
    else:
        L.append("    Begrenzung     : keine angegeben (mit --ymin/--ymax setzen)")
    L.append(f"    Entwurf        : {c.method}")
    if c.note:
        L.append(f"    Korrektur      : {c.note}")
    return L


def build_report(rep, path):
    P = rep["plant"]
    L = ["=" * 72, "BORIS Regler-Assistent - Ergebnis", "=" * 72,
         f"Datei   : {os.path.basename(path)}", f"Strecke : {P.source}",
         f"Eingaenge: {', '.join(P.in_names)}", f"Ausgaenge: {', '.join(P.out_names)}", ""]
    if P.descs:
        L.append("Erkannte Bloecke / Modell:")
        L += [f"  - {d}" for d in P.descs if d]
        L.append("")
    t, rec, t0, du = rep["step"]
    dids = getattr(P, "data_ids", None)
    if dids:
        L.append(f"1) STRECKENKENNWERTE  (aus der Messung, Sprung {fmt(dids[0].du)}, Offset korrigiert)")
    else:
        L.append(f"1) STRECKENKENNWERTE  (Sprung {fmt(du)} auf '{P.in_names[0]}', Offset korrigiert)")
    for I in (dids or rep["ids"]):
        L.append(f"  {I.name}:")
        L.append(f"    Anfangswert {fmt(I.x0)} -> Endwert {fmt(I.xe)}   =>  K_S = {fmt(I.K, 5)}")
        L.append(f"    Tu = {fmt(I.Tu)} s   Tg = {fmt(I.Tg)} s   Tg/Tu = "
                 f"{fmt(I.Tg / I.Tu if I.Tu else math.inf, 3)}   T-Summe = {fmt(I.Tsum)} s")
        L.append(f"    Modell: {I.model_str()}")
    L.append("    (Tu/Tg per Wendetangente an der Kurve, wie 'Automatisch bestimmen' in BORIS -")
    L.append("     aber mit korrekt abgezogenem Offset. Diese Werte in der PID-Funktion von Hand eintragen.)")
    L.append("")
    if rep["casc"]:
        ii, oo = rep["ii"], rep["oo"]
        L.append(f"2) STRUKTUR: KASKADE   innen = {P.out_names[ii]}   aussen = {P.out_names[oo]}")
        Ie = rep["ersatz"]
        L.append(f"   Ersatzstrecke fuer aussen (geschlossener innerer Kreis + langsamer Teil):")
        L.append(f"    K_S = {fmt(Ie.K, 5)}   Tu = {fmt(Ie.Tu)} s   Tg = {fmt(Ie.Tg)} s   "
                 f"T-Summe = {fmt(Ie.Tsum)} s")
        L.append(f"   Innerer Kreis geschlossen: T-Summe {fmt(rep['inner_closed'].Tsum)} s  ->  "
                 f"{fmt(rep['sep'], 3)}x schneller als aussen  (Ziel >= 3)")
        L.append("")
        L.append("3) REGLER FUER BORIS" + ("  (Lehrbuchwerte CHR / T-Summe)" if ONLY_CHR else "  (per Simulation nachgeschaerft)"))
        L += ctrl_report("RE_h  (innerer Regler)", rep["Ri"], rep["ylim"])
        L.append(f"    Test innen     : Ueberschwingen {fmt(100 * rep['os'][0], 3)} %")
        L.append("")
        L += ctrl_report("RE_m  (aeusserer Regler)", rep["Ro"], rep.get("zlim"))
        L.append(f"    Test aussen    : Ueberschwingen {fmt(100 * rep['os'][1], 3)} %  (kleiner Sprung "
                 "am Arbeitspunkt)")
        if rep.get("zlim") and math.isfinite(rep["zlim"][0]):
            L.append(f"    -> RE_m begrenzen auf den Bereich, den {P.out_names[ii]} ueberhaupt erreicht.")
        if rep.get("block_note"):
            L.append(f"   Hinweis: {rep['block_note']}.")
        if rep.get("existing"):
            (ci, co), _ = rep["existing"]
            L.append("  Zum Vergleich die Regler aus der Datei:")
            for lab, c in (("innen", ci), ("aussen", co)):
                L.append(f"    {lab}: {c.typ}  Kp={fmt(c.Kp)}" + (f"  Tn={fmt(c.Tn)} s" if c.Tn else "")
                         + (f"  Tv={fmt(c.Tv)} s" if c.Tv else "")
                         + (f"  Begrenzung {fmt(c.lo)}...{fmt(c.hi)}" if math.isfinite(c.lo) else ""))
    else:
        oo = rep["oo"]
        L.append(f"2) STRUKTUR: EINSCHLEIFIG   Regelgroesse = {P.out_names[oo]}")
        L.append("")
        L.append("3) REGLER FUER BORIS" + ("  (Lehrbuchwerte CHR / T-Summe)" if ONLY_CHR else "  (per Simulation nachgeschaerft)"))
        L += ctrl_report("Regler", rep["Ro"], rep["ylim"])
        L.append(f"    Test           : Ueberschwingen {fmt(100 * rep['os'][1], 3)} %")
        if rep.get("existing"):
            ex = rep["existing"][0]
            L.append(f"  Zum Vergleich der Regler aus der Datei: {ex.typ}  Kp={fmt(ex.Kp)}"
                     + (f"  Tn={fmt(ex.Tn)} s" if ex.Tn else "") + (f"  Tv={fmt(ex.Tv)} s" if ex.Tv else ""))
    L.append("")
    L.append("4) GESAMTTEST (Start mit allen Zustaenden = 0, wie eine BORIS-Simulation)")
    L.append(f"   Sollwert w = {fmt(rep['w'])}   Ueberschwingen = {fmt(100 * rep['final_os'], 3)} %")
    if rep["reach"]:
        L.append(f"   Erreichbar fuer {P.out_names[rep['oo']]}: {fmt(rep['reach'][0])} ... "
                 f"{fmt(rep['reach'][1])}  (bei y = {fmt(rep['ylim'][0])} ... {fmt(rep['ylim'][1])})")
    if rep["dist"]:
        L.append(f"   Stoersprung {rep['dist'][2]} = {fmt(rep['dist'][1])} bei t = {fmt(rep['dist'][0])} s")
    L.append(f"   Simulationszeit in BORIS dafuer: ca. {fmt(rep['Tend'], 3)} s")
    L += tf_report(rep)
    L += ff_report(rep)
    L += sga_report(rep)
    L += fr_report(rep)
    if WARN:
        L.append("")
        L.append("HINWEISE:")
        L += [f"  ! {w}" for w in WARN]
    L.append("=" * 72)
    return "\n".join(L)


# ================================================= Uebertragungsfunktions-Rechner ==
GLIED_TYPEN = [
    # Kuerzel, Beschreibung, Parameter (Name, Erklaerung, Standard)
    ("P", "P-Glied            G = K", [("K", "Verstaerkung K", 1.0)]),
    ("I", "I-Glied            G = K_I / s   (= 1/(T_I s))", [("KI", "K_I [1/s]  (oder T_I: Eingabe 'T=50')", 1.0)]),
    ("D", "D-Glied            G = K_D s", [("KD", "K_D [s]", 1.0)]),
    ("PT1", "PT1                G = K / (1 + T s)", [("K", "K", 1.0), ("T", "T [s]", 1.0)]),
    ("PT1T2", "PT1T2 / PT2 reell  G = K / ((1 + T1 s)(1 + T2 s))",
     [("K", "K", 1.0), ("T1", "T1 [s]", 1.0), ("T2", "T2 [s]", 1.0)]),
    ("PT2S", "PT2 schwingfaehig G = K / (1 + 2D/w0 s + s^2/w0^2)",
     [("K", "K", 1.0), ("D", "Daempfung D", 0.5), ("W0", "w0 [rad/s]  (oder T: Eingabe 'T=2')", 1.0)]),
    ("PTN", "PTn (n gleiche T)  G = K / (1 + T s)^n",
     [("K", "K", 1.0), ("T", "T [s]", 1.0), ("N", "Ordnung n", 3)]),
    ("IT1", "IT1                G = K_I / (s (1 + T s))", [("KI", "K_I [1/s]  (oder T_I: Eingabe 'TI=50')", 1.0), ("T", "T [s]", 1.0)]),
    ("DT1", "DT1                G = K_D s / (1 + T s)", [("KD", "K_D [s]", 1.0), ("T", "T [s]", 1.0)]),
    ("PD", "PD                 G = K (1 + T_V s)", [("K", "K", 1.0), ("TV", "T_V [s]", 1.0)]),
    ("PDT1", "PDT1 (Lead/Lag)    G = K (1 + T_V s) / (1 + T s)",
     [("K", "K", 1.0), ("TV", "T_V [s]", 1.0), ("T", "T [s]", 0.1)]),
    ("PI", "PI-Regler          G = K_PR (1 + 1/(T_i s))", [("K", "K_PR", 1.0), ("TI", "T_i [s]", 1.0)]),
    ("PID", "PID-Regler (ideal) G = K_PR (1 + 1/(T_i s) + T_d s)",
     [("K", "K_PR", 1.0), ("TI", "T_i [s]", 1.0), ("TD", "T_d [s]", 0.1)]),
    ("TT", "Totzeit            G = K e^(-Tt s)", [("K", "K", 1.0), ("TT", "Tt [s]", 1.0)]),
    ("UFKT", "eigene s-Ue-Funktion (b0, b1, ... / a0, a1, ...)", []),
]
GLIED_INFO = {k: (d, p) for k, d, p in GLIED_TYPEN}


class TF:
    """Uebertragungsfunktion num/den (absteigend) * e^(-Tt s)."""

    def __init__(self, num, den, Tt=0.0, name=""):
        self.num, self.den = np.atleast_1d(np.asarray(num, float)), np.atleast_1d(np.asarray(den, float))
        self.Tt, self.name = float(Tt), name

    @staticmethod
    def const(c):
        return TF([float(c)], [1.0])

    def _chk(self, o, op):
        if abs(self.Tt - o.Tt) > 1e-12:
            raise ToolError(
                f"'{op}' von Gliedern mit unterschiedlicher Totzeit ({fmt(self.Tt)} s / {fmt(o.Tt)} s) "
                "laesst sich nicht als EINE s-Uebertragungsfunktion schreiben.\n"
                "   -> in BORIS die Totzeit als eigenen Block in die Struktur setzen, oder die Totzeit "
                "hier weglassen und G ohne Totzeit berechnen.")

    def __mul__(self, o):
        o = o if isinstance(o, TF) else TF.const(o)
        return TF(np.polymul(self.num, o.num), np.polymul(self.den, o.den), self.Tt + o.Tt)

    def __add__(self, o):
        o = o if isinstance(o, TF) else TF.const(o)
        if np.allclose(self.num, 0):
            return TF(o.num, o.den, o.Tt)
        if np.allclose(o.num, 0):
            return TF(self.num, self.den, self.Tt)
        self._chk(o, "+")
        return TF(np.polyadd(np.polymul(self.num, o.den), np.polymul(o.num, self.den)),
                  np.polymul(self.den, o.den), self.Tt)

    def __neg__(self):
        return TF(-self.num, self.den, self.Tt)

    def __sub__(self, o):
        return self + (-(o if isinstance(o, TF) else TF.const(o)))

    def __truediv__(self, o):
        o = o if isinstance(o, TF) else TF.const(o)
        if np.allclose(o.num, 0):
            raise ToolError("Division durch 0")
        if o.Tt > self.Tt + 1e-12:
            raise ToolError("Totzeit im Nenner (z.B. Rueckfuehrung mit Totzeit) ist keine "
                            "s-Uebertragungsfunktion -> Totzeit in BORIS als eigenen Block verwenden.")
        return TF(np.polymul(self.num, o.den), np.polymul(self.den, o.num), self.Tt - o.Tt)

    def simplify(self):
        n, d = tf_minreal(self.num, self.den)
        n, d = tf_norm(n, d)
        return TF(n, d, self.Tt, self.name)


def glied_tf(typ, p):
    """Parameter-dict -> TF."""
    typ = typ.upper()
    if typ == "P":
        return TF([p["K"]], [1.0])
    if typ == "I":
        KI = 1.0 / p["TI_"] if "TI_" in p else p["KI"]
        return TF([KI], [1.0, 0.0])
    if typ == "D":
        return TF([p["KD"], 0.0], [1.0])
    if typ == "PT1":
        return TF([p["K"]], [p["T"], 1.0])
    if typ in ("PT1T2", "PT2"):
        return TF([p["K"]], np.polymul([p["T1"], 1.0], [p["T2"], 1.0]))
    if typ == "PT2S":
        w0 = 1.0 / p["T_"] if "T_" in p else p["W0"]
        return TF([p["K"]], [1.0 / w0 ** 2, 2 * p["D"] / w0, 1.0])
    if typ == "PTN":
        den = np.array([1.0])
        for _ in range(int(round(p["N"]))):
            den = np.polymul(den, [p["T"], 1.0])
        return TF([p["K"]], den)
    if typ == "IT1":
        KI = 1.0 / p["TI_"] if "TI_" in p else p["KI"]
        return TF([KI], np.polymul([1.0, 0.0], [p["T"], 1.0]))
    if typ == "DT1":
        return TF([p["KD"], 0.0], [p["T"], 1.0])
    if typ == "PD":
        return TF([p["K"] * p["TV"], p["K"]], [1.0])
    if typ == "PDT1":
        return TF([p["K"] * p["TV"], p["K"]], [p["T"], 1.0])
    if typ == "PI":
        return TF([p["K"] * p["TI"], p["K"]], [p["TI"], 0.0])
    if typ == "PID":
        return TF([p["K"] * p["TI"] * p["TD"], p["K"] * p["TI"], p["K"]], [p["TI"], 0.0])
    if typ in ("TT", "TOTZEIT"):
        return TF([p["K"]], [1.0], p["TT"])
    if typ == "UFKT":
        return TF(list(p["B"])[::-1], list(p["A"])[::-1])
    raise ToolError(f"Unbekannter Gliedtyp '{typ}'. Moeglich: {', '.join(GLIED_INFO)}")


def _zahl(s):
    return float(str(s).strip().replace(",", "."))


def parse_glied(text):
    """'PT1 K=2 T=1'  /  'PT1 2 1'  /  'UFKT b=1,2 a=1,3,2'  -> (typ, params, TF)"""
    tok = text.replace(";", " ").split()
    if not tok:
        raise ToolError("leeres Glied")
    typ = tok[0].upper().replace("-", "")
    alias = {"PT2REELL": "PT1T2", "TOTZEIT": "TT", "PT": "PT1", "ÜFKT": "UFKT", "UEFKT": "UFKT",
             "INTEGRATOR": "I", "PTN": "PTN", "PT2": "PT1T2"}
    typ = alias.get(typ, typ)
    if typ not in GLIED_INFO:
        raise ToolError(f"Unbekannter Gliedtyp '{tok[0]}'. Moeglich: {', '.join(GLIED_INFO)}")
    spec = GLIED_INFO[typ][1]
    p = {}
    if typ == "UFKT":
        for t in tok[1:]:
            k, _, v = t.partition("=")
            vals = [_zahl(x) for x in v.split(",") if x.strip()]
            p[k.strip().upper()] = vals
        if "B" not in p or "A" not in p:
            raise ToolError("UFKT braucht b=b0,b1,...  a=a0,a1,...  (aufsteigend wie in BORIS)")
        return typ, p, glied_tf(typ, p)
    pos = [t for t in tok[1:] if "=" not in t]
    kw = [t for t in tok[1:] if "=" in t]
    for (name, _, dflt), v in zip(spec, pos):
        p[name] = _zahl(v)
    for t in kw:
        k, _, v = t.partition("=")
        k = k.strip().upper().replace("_", "")
        if (typ == "I" and k in ("T", "TI")) or (typ == "IT1" and k == "TI"):
            p["TI_"] = _zahl(v)          # Eingabe als T_I statt K_I
            continue
        if typ == "PT2S" and k == "T":
            p["T_"] = _zahl(v)
            continue
        alias_k = {"KP": "K", "KPR": "K", "KS": "K", "TN": "TI", "TV": "TV" if typ in ("PD", "PDT1") else "TD",
                   "OMEGA0": "W0", "W": "W0", "TT": "TT", "N": "N"}
        p[alias_k.get(k, k)] = _zahl(v)
    for name, _, dflt in spec:
        if name not in p and not (name == "KI" and "TI_" in p) and not (name == "W0" and "T_" in p):
            p[name] = float(dflt)
    return typ, p, glied_tf(typ, p)


def parse_formel(f, G):
    """Ausdruck mit G1..Gn, Zahlen, + - * / ( ) -> TF."""
    toks = re.findall(r"G\d+|\d+(?:[.,]\d+)?(?:[eE][-+]?\d+)?|[()+\-*/]", f.replace(" ", "").upper())
    if "".join(toks) != f.replace(" ", "").upper().replace(",", ","):
        rest = re.sub(r"G\d+|\d+(?:[.,]\d+)?(?:[eE][-+]?\d+)?|[()+\-*/]", "", f.replace(" ", "").upper())
        if rest:
            raise ToolError(f"Formel nicht lesbar ('{rest}'). Erlaubt: G1..G{len(G)}, Zahlen, + - * / ( )")
    pos = [0]

    def peek():
        return toks[pos[0]] if pos[0] < len(toks) else None

    def take():
        pos[0] += 1
        return toks[pos[0] - 1]

    def expr():
        v = term()
        while peek() in ("+", "-"):
            v = v + term() if take() == "+" else v - term()
        return v

    def term():
        v = factor()
        while peek() in ("*", "/"):
            v = v * factor() if take() == "*" else v / factor()
        return v

    def factor():
        t = peek()
        if t is None:
            raise ToolError("Formel unvollstaendig")
        if t == "-":
            take()
            return -factor()
        if t == "(":
            take()
            v = expr()
            if take() != ")":
                raise ToolError("Klammer ')' fehlt")
            return v
        take()
        if t.startswith("G"):
            i = int(t[1:]) - 1
            if not 0 <= i < len(G):
                raise ToolError(f"{t} gibt es nicht (nur G1..G{len(G)})")
            return G[i]
        return TF.const(_zahl(t))

    v = expr()
    if pos[0] != len(toks):
        raise ToolError(f"Formel nach '{''.join(toks[:pos[0]])}' nicht lesbar")
    return v


def tf_typname(num, den, Tt):
    num, den = _trim(num), _trim(den)
    ps = np.roots(den) if den.size > 1 else np.array([])
    zs = np.roots(num) if num.size > 1 else np.array([])
    nint = int(sum(abs(p) <= 1e-12 for p in ps))
    nd0 = int(sum(abs(z) <= 1e-12 for z in zs))
    rest_p = [p for p in ps if abs(p) > 1e-12]
    rest_z = [z for z in zs if abs(z) > 1e-12]
    if nd0 > nint:
        base = "D" * (nd0 - nint)
    elif nint > nd0:
        base = "I" * (nint - nd0)
    else:
        base = "P"
    if rest_z and base == "P" and len(rest_z) == 1 and len([p for p in ps if abs(p) > 1e-12]) == 0:
        base = "PD"
        rest_z = []
    s = base
    if rest_p:
        osc = any(abs(np.imag(p)) > 1e-9 for p in rest_p)
        s += f"-T{len(rest_p)}" + ("S" if osc else "")
    if Tt > 1e-12:
        s += "-Tt"
    if rest_z:
        s += f"  + {len(rest_z)} Nullstelle(n)"
    return s


def rechner_bericht(G_list, formel, R):
    num, den, Tt = R.num, R.den, R.Tt
    L = ["=" * 72, "UEBERTRAGUNGSFUNKTIONS-RECHNER", "=" * 72, "Glieder:"]
    for i, g in enumerate(G_list, 1):
        gs = g.simplify()
        L.append(f"  G{i}: {g.name}")
        L.append(f"       = {tf_str(gs.num, gs.den, gs.Tt)}")
    L.append(f"Verschaltung: G = {formel}")
    L.append("")
    L.append("ERGEBNIS")
    L.append(f"  G(s) = {tf_str(num, den, Tt)}")
    fs = tf_factor_str(num, den, Tt)
    if fs:
        L.append(f"       = {fs}")
    L.append(f"  Typ: {tf_typname(num, den, Tt)}   (Zaehlergrad {len(_trim(num)) - 1}, Nennergrad {len(_trim(den)) - 1})")
    L.append("")
    L.append("  -> BORIS 'Benutzerdefinierte s-Uebertragungsfunktion' (Palette Dynamik):")
    L.append(f"       Zaehlergrad {len(_trim(num)) - 1}:  {coeff_str(num, 'b')}")
    L.append(f"       Nennergrad  {len(_trim(den)) - 1}:  {coeff_str(den, 'a')}")
    if Tt > 1e-12:
        L.append(f"       + Totzeit-Block (Palette Dynamik): Tt = {fmt(Tt, 6)} s  (K = 1), in Reihe")
    _bn, _an = boris_anzeige(num, den)
    L.append(f"     (Lehrbuch-Normierung a0 = 1 wie oben.  BORIS zeigt im Reiter 'Uebertragungsfunktion' a_n = 1:"
             f"  {_bn};  {_an})")
    if len(_trim(num)) > len(_trim(den)):
        L.append("       ! Zaehlergrad > Nennergrad: so NICHT realisierbar -> (1 + Tp s)-Glieder im Nenner ergaenzen")
    L.append("")
    tcs, nint = tf_timeconst(den)
    ps = np.roots(_trim(den)) if len(_trim(den)) > 1 else np.array([])
    zs = np.roots(_trim(num)) if len(_trim(num)) > 1 else np.array([])
    ps = np.array([complex(np.real(r), 0.0) if abs(np.imag(r)) <= 2e-3 * abs(r) else r for r in ps])
    zs = np.array([complex(np.real(r), 0.0) if abs(np.imag(r)) <= 2e-3 * abs(r) else r for r in zs])
    L.append("  Kennwerte:")
    K = tf_gain(num, den)
    if nint:
        nn, dd = _trim(num), _trim(den)
        KI = nn[-1] / dd[-1 - nint]
        L.append(f"    {nint} Integrator(en): K_I = {fmt(KI, 5)}" + (" 1/s" if nint == 1 else f" 1/s^{nint}")
                 + (f"   (T_I = {fmt(1 / KI, 5)} s)" if nint == 1 and KI else ""))
    elif math.isfinite(K):
        L.append(f"    statische Verstaerkung K = G(0) = {fmt(K, 6)}")
    if len(ps):
        L.append("    Pole:   " + ", ".join(_cstr(p) for p in ps))
        reell = [p for p in ps if abs(p) > 1e-12 and abs(np.imag(p)) <= 1e-9]
        if reell:
            L.append("    Zeitkonstanten T = -1/p: " + ", ".join(f"{fmt(-1 / np.real(p), 5)} s" for p in reell))
        komplex = [p for p in ps if np.imag(p) > 1e-9]
        for p in komplex:
            w0 = abs(p)
            L.append(f"    schwingfaehiges Polpaar: w0 = {fmt(w0, 5)} rad/s, D = {fmt(-np.real(p) / w0, 4)}")
    if len(zs):
        L.append("    Nullstellen: " + ", ".join(_cstr(z) for z in zs))
    if any(np.real(p) > 1e-12 for p in ps):
        L.append("    ! INSTABIL (Pol mit positivem Realteil)")
    elif nint == 0 and len(ps):
        nn, dd = _trim(num)[::-1], _trim(den)[::-1]   # aufsteigend
        a1 = dd[1] / dd[0] if len(dd) > 1 else 0.0
        b1 = nn[1] / nn[0] if len(nn) > 1 and nn[0] != 0 else 0.0
        if nn[0] != 0:
            L.append(f"    Summenzeitkonstante T_Sigma = a1/a0 - b1/b0 + Tt = {fmt(a1 - b1 + Tt, 5)} s")
    try:
        L += frequenz_abschnitt(R)
    except Exception as e:
        L.append(f"  (Frequenzgang-Tabelle nicht moeglich: {e})")
    return L


# ------------------------------------------------------- Rechner: Frequenzbereich (Kap. 3-5)
def _ecken(R):
    """Knickfrequenzen: (w, art, steigungsaenderung dB/Dek, text)"""
    out = []
    num, den = _trim(R.num), _trim(R.den)
    for wurzeln, vz, nm in ((np.roots(den) if len(den) > 1 else [], -1, "Pol"),
                            (np.roots(num) if len(num) > 1 else [], +1, "Nullstelle")):
        gesehen = []
        # numerisch aufgespaltene Mehrfachwurzeln (z.B. T2 = T3) wieder reell machen
        wurzeln = [complex(np.real(r), 0.0) if abs(np.imag(r)) <= 2e-3 * abs(r) else complex(r) for r in wurzeln]
        for r in wurzeln:
            if abs(r) < 1e-12:
                continue
            if np.imag(r) < -1e-9:
                continue
            if abs(np.imag(r)) > 1e-9:
                w0 = abs(r)
                D = -np.real(r) / w0
                out.append((w0, nm + "paar", vz * 40, f"konj. kompl. {nm}paar  ω0 = {fmt(w0, 4)} 1/s, D = {fmt(D, 3)}"
                            + ("  → Resonanzüberhöhung" if (vz < 0 and D < 0.707) else "")))
            else:
                w = abs(np.real(r))
                out.append((w, nm, vz * 20, f"{nm} bei s = {fmt(np.real(r), 4)}  → T = 1/ω = {fmt(1 / w, 4)} s"
                            + ("  (RECHTE Halbebene!)" if np.real(r) > 0 else "")))
    out = sorted(out, key=lambda e: e[0])
    zus = []
    for e in out:
        if zus and abs(zus[-1][0] - e[0]) <= 1e-3 * e[0] and zus[-1][1] == e[1] and e[1] in ("Pol", "Nullstelle"):
            n_ = zus[-1][4] + 1
            zus[-1] = (zus[-1][0], e[1], zus[-1][2] + e[2], f"{n_}× " + e[3], n_)
        else:
            zus.append(e + (1,))
    return [z[:4] for z in zus]


def _null_ordnung(R):
    """Anzahl Integratoren (>0) bzw. Differenzierer (<0) = Pole/Nullstellen bei s = 0."""
    num, den = _trim(R.num), _trim(R.den)
    ni = 0
    while len(den) > 1 and abs(den[-1]) < 1e-12 * max(1.0, np.max(np.abs(den))):
        den = den[:-1]
        ni += 1
    nd = 0
    while len(num) > 1 and abs(num[-1]) < 1e-12 * max(1.0, np.max(np.abs(num))):
        num = num[:-1]
        nd += 1
    return ni - nd, num, den


def asymptoten_db(R, ws):
    """Geraden-Naeherung des Amplitudengangs (Handskizze)."""
    k, num, den = _null_ordnung(R)
    K0 = abs(num[-1] / den[-1])
    ws = np.asarray(ws, float)
    A = 20 * np.log10(K0) - 20 * k * np.log10(ws)
    for w, art, d, _ in _ecken(R):
        A = A + np.where(ws > w, d * np.log10(ws / w), 0.0)
    return A


def frequenz_abschnitt(R):
    num, den, Tt = R.num, R.den, R.Tt
    k, n0, d0 = _null_ordnung(R)
    m_, n_ = len(_trim(num)) - 1, len(_trim(den)) - 1
    L = ["", "FREQUENZGANG  (Kap. 3-5:  s -> jω)",
         f"  F(jω) = {tf_str(num, den, Tt).replace(' s^', ' (jω)^').replace(' s)', ' jω)').replace(' s ', ' jω ')}"]
    K0 = n0[-1] / d0[-1]
    if k == 0:
        L.append(f"  tiefe Frequenzen: |F| = K = {fmt(abs(K0), 5)} = {fmt(20 * math.log10(abs(K0)), 4)} dB,"
                 f"  Phase {fmt(0 if K0 > 0 else 180, 3)}°,  Steigung 0 dB/Dek.")
    elif k > 0:
        L.append(f"  tiefe Frequenzen: {k}x I-Verhalten  K_I = {fmt(K0, 5)}" + (" 1/s" if k == 1 else "")
                 + f"  → Steigung {-20 * k} dB/Dek., Phase {-90 * k}°,  0 dB-Durchgang (ohne weitere Knicke) "
                 f"bei ω = K_I^(1/{k}) = {fmt(abs(K0) ** (1 / k), 4)} 1/s")
    else:
        L.append(f"  tiefe Frequenzen: {-k}x D-Verhalten  K_D = {fmt(K0, 5)}  → Steigung +{-20 * k} dB/Dek., "
                 f"Phase +{-90 * k}°")
    ek = _ecken(R)
    if ek:
        L.append("  Knickfrequenzen (Geraden-Näherung für die Handskizze):")
        steig = -20 * k
        for w, art, d, txt in ek:
            steig += d
            L.append(f"    ω = {fmt(w, 4):>9} 1/s   {txt}   → danach {steig:+d} dB/Dek.")
    rel = n_ - m_
    L.append(f"  hohe Frequenzen: Steigung {-20 * rel:+d} dB/Dek., Phase → {-90 * rel}°"
             + (f"  + Totzeit: zusätzlich −ω·Tt (bei ω = 1/Tt = {fmt(1 / Tt, 4)} 1/s schon −57.3°)" if Tt > 1e-12 else ""))
    if m_ > n_:
        L.append("  ! Zählergrad > Nennergrad (5.18): so NICHT realisierbar → als D-T1 / mit (1 + jω Tp) im Nenner bauen")
    # Wertetabelle
    ws = sorted({round(w, 12) for w, *_ in ek} | set())
    lo = (min(ws) if ws else 1.0) / 10
    hi = (max(ws) if ws else 1.0) * 10
    dek = [10 ** e for e in range(int(math.floor(math.log10(lo))), int(math.ceil(math.log10(hi))) + 1)]
    pts = sorted(set([float(f"{w:.4g}") for w in ws] + dek))
    F = _fr(num, den, Tt, pts)
    ph = np.degrees(np.unwrap(np.angle(F)))
    # Phase auf den Startwert der Tabelle bei tiefer Frequenz ausrichten
    ph0 = -90 * k if k else (0 if K0 > 0 else 180)
    ph = ph - 360 * round((ph[0] - ph0) / 360) if abs(ph[0] - ph0) > 90 else ph
    L.append("  Wertetabelle:")
    L.append("        ω [1/s]          A        A [dB]     φ [°]        Re(F)        Im(F)")
    for w, f, p in zip(pts, F, ph):
        L.append(f"    {fmt(w, 4):>11}  {fmt(abs(f), 4):>10}  {fmt(20 * math.log10(max(abs(f), 1e-300)), 4):>10}"
                 f"  {fmt(p, 4):>8}  {fmt(f.real, 4):>11}  {fmt(f.imag, 4):>11}")
    L.append("  Umrechnung: A_dB = 20·log10(A),  A = 10^(A_dB/20)    (Werte bei beliebigem ω: Feld „ω ablesen“)")
    return L


def boris_anzeige(num, den):
    """Koeffizienten wie BORIS sie im Reiter 'Uebertragungsfunktion' zeigt (a_n = 1)."""
    n, d = _trim(num), _trim(den)
    an = d[0]
    return coeff_str(n / an, "b"), coeff_str(d / an, "a")


def fr_einzel(R, w):
    F = _fr(R.num, R.den, R.Tt, [w])[0]
    k, n0, d0 = _null_ordnung(R)
    ws = np.logspace(math.log10(w) - 4, math.log10(w), 400)
    ph = np.degrees(np.unwrap(np.angle(_fr(R.num, R.den, R.Tt, ws))))
    K0 = n0[-1] / d0[-1]
    ph0 = -90 * k if k else (0 if K0 > 0 else 180)
    ph = ph - 360 * round((ph[0] - ph0) / 360)
    return F, float(ph[-1])


def sinus_antwort(R, w, amp=1.0, perioden=None):
    """Sinusantwort (Kap. 3): Eingang amp*sin(wt), Ausgang im eingeschwungenen Zustand.
    -> dict mit t, xe, xa, A, phi_deg, dt (Zeitversatz der Nulldurchgaenge)"""
    F, phd = fr_einzel(R, w)
    A = abs(F)
    T = 2 * math.pi / w
    # Einschwingzeit aus den langsamsten Polen
    ps = [p for p in (np.roots(_trim(R.den)) if len(_trim(R.den)) > 1 else []) if abs(p) > 1e-12]
    t_ein = 6 / min([abs(np.real(p)) for p in ps if abs(np.real(p)) > 1e-12] or [w])
    t_ein = min(t_ein, 200 * T)
    n_per = perioden or 3
    t_end = t_ein + n_per * T + R.Tt
    n = int(min(max(200 * (t_end / T), 2000), 60000))
    t = np.linspace(0, t_end, n)
    xe = amp * np.sin(w * t)
    try:
        k, n0, d0 = _null_ordnung(R)
        if k > 0:
            raise ValueError
        sys_ = signal.lti(_trim(R.num), _trim(R.den))
        _, xa, _ = signal.lsim(sys_, xe, t)
        if R.Tt > 1e-12:
            xa = np.interp(t - R.Tt, t, xa, left=0.0)
    except Exception:
        xa = amp * A * np.sin(w * t + math.radians(phd))      # eingeschwungene Loesung
    return {"t": t, "xe": xe, "xa": xa, "A": A, "AdB": 20 * math.log10(max(A, 1e-300)), "phi": phd,
            "dt": -math.radians(phd) / w, "w": w, "amp": amp, "t_ein": t_ein, "F": F}


def plot_sinus(sa, plt):
    fig, ax = plt.subplots(figsize=(11, 4.4))
    fig.patch.set_facecolor(C_SURF)
    t, xe, xa = sa["t"], sa["xe"], sa["xa"]
    T = 2 * math.pi / sa["w"]
    m = t >= t[-1] - 3 * T
    ax.plot(t[m], xe[m], color=C_MUTED, lw=1.6, label=f"Eingang  x_e = {fmt(sa['amp'])}·sin({fmt(sa['w'], 4)}·t)")
    rat = sa["A"]
    axa = ax
    if rat < 0.2 or rat > 5:                      # sehr verschiedene Amplituden -> eigene Achse rechts
        axa = ax.twinx()
        axa.tick_params(colors=C_BLUE, labelsize=8)
        axa.set_ylabel("x_a (rechte Achse)", color=C_BLUE, fontsize=9)
        axa.set_ylim(-1.25 * sa["amp"] * rat, 1.25 * sa["amp"] * rat)
        ax.set_ylim(-1.25 * sa["amp"], 1.25 * sa["amp"])
    axa.plot(t[m], xa[m], color=C_BLUE, lw=2.2, label=f"Ausgang  x_a  (Amplitude {fmt(sa['amp'] * sa['A'], 4)})")
    if axa is not ax:
        h1, l1 = ax.get_legend_handles_labels()
        h2, l2 = axa.get_legend_handles_labels()
        ax.plot([], [], color=C_BLUE, lw=2.2, label=l2[0])
    ax.axhline(0, color=C_GRID, lw=1)
    # Nulldurchgang markieren
    tz = t[m][0] + T - (t[m][0] % T)
    tz = tz if tz < t[-1] - T else tz - T
    ax.annotate("", xy=(tz + sa["dt"], 0), xytext=(tz, 0),
                arrowprops=dict(arrowstyle="<->", color=C_ORANGE, lw=1.6))
    ax.text(tz + sa["dt"] / 2, 0.06 * max(np.max(np.abs(xe[m])), np.max(np.abs(xa[m]))),
            f"Δt = {fmt(sa['dt'], 3)} s", color=C_ORANGE, ha="center", fontsize=9)
    style_ax(ax, f"Sinusantwort ω = {fmt(sa['w'], 4)} 1/s  (eingeschwungen)\n"
                 f"A = x̂_a/x̂_e = {fmt(sa['A'], 4)} = {fmt(sa['AdB'], 3)} dB     φ = −ω·Δt = {fmt(sa['phi'], 4)}°")
    ax.set_xlabel("Zeit [s]", color=C_TEXT2, fontsize=9)
    ax.legend(fontsize=8.5, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=2,
              labelcolor=C_TEXT2)
    fig.tight_layout()
    return fig


def _vor_freq(L, zeile):
    """Zeile vor den Frequenzgang-Abschnitt einfuegen (Kennwerte bleiben beisammen)."""
    i = next((k for k, l in enumerate(L) if l.startswith("FREQUENZGANG")), None)
    if i is None:
        L.append(zeile)
    else:
        L.insert(i - 1, zeile)


def _cstr(c):
    if abs(np.imag(c)) <= 1e-9:
        return fmt(float(np.real(c)), 5)
    return f"{fmt(float(np.real(c)), 5)} {'+' if np.imag(c) > 0 else '-'} j{fmt(abs(float(np.imag(c))), 5)}"


def rechner_sprung(R):
    """Sprungantwort; bei stabilem P-Verhalten zusaetzlich Tu/Tg."""
    num, den, Tt = _trim(R.num), _trim(R.den), R.Tt
    if len(num) > len(den):
        return None, None, None
    ps = np.roots(den) if len(den) > 1 else np.array([])
    if any(np.real(p) > 1e-12 for p in ps):
        return None, None, None
    tcs = [1 / abs(p) for p in ps if abs(p) > 1e-12] or [1.0]
    Tend = 8 * sum(tcs) + 2 * Tt + (5 * max(tcs) if any(abs(p) <= 1e-12 for p in ps) else 0)
    t = np.linspace(0, Tend, 4000)
    if len(den) == 1:
        y = np.full_like(t, num[0] / den[0])
    else:
        _, y = signal.step(signal.lti(num, den), T=t)
    y = np.interp(t - Tt, t, y, left=0.0)
    I = None
    nint = sum(abs(p) <= 1e-12 for p in ps)
    if nint == 0 and abs(tf_gain(num, den)) > 1e-12 and len(den) > 1:
        tt = np.concatenate([[-0.05 * Tend], t])
        yy = np.concatenate([[0.0], y])
        try:
            I = identify_step(tt, yy, 0.0, 1.0, "G")
        except Exception:
            I = None
    return t, y, I


def plot_rechner(R, t, y, I, formel, plt):
    fig = plt.figure(figsize=(14, 5.2))
    fig.patch.set_facecolor(C_SURF)
    gs = fig.add_gridspec(2, 3, width_ratios=[1.05, 1.15, 0.9], hspace=0.32, wspace=0.28)
    ax = fig.add_subplot(gs[:, 0])
    if t is not None:
        ax.plot(t, y, color=C_BLUE, lw=2, label="h(t)")
        if I is not None and I.Tg > 0:
            x0, xe = 0.0, I.xe
            ta, tb = I.Tu, I.Tu + I.Tg
            ax.plot([ta, tb], [x0, xe], color=C_ORANGE, lw=1.4, label=f"Wendetangente  Tu={fmt(I.Tu, 3)} s, Tg={fmt(I.Tg, 3)} s")
            ax.axhline(xe, color=C_MUTED, lw=1, ls=":")
        ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2)
    style_ax(ax, "Sprungantwort (Eingangssprung 1)")
    ax.set_xlabel("Zeit [s]", color=C_TEXT2, fontsize=9)
    num, den = _trim(R.num), _trim(R.den)
    ek = [e[0] for e in _ecken(R)] or [1.0]
    if R.Tt > 1e-12:
        ek.append(1 / R.Tt)
    w = np.logspace(np.log10(min(ek)) - 2, np.log10(max(ek)) + 2, 800)
    G = _fr(R.num, R.den, R.Tt, w)
    am = fig.add_subplot(gs[0, 1])
    ap = fig.add_subplot(gs[1, 1], sharex=am)
    AdB = 20 * np.log10(np.maximum(np.abs(G), 1e-300))
    am.semilogx(w, AdB, color=C_BLUE, lw=2, label="|F(jω)|")
    try:
        am.semilogx(w, asymptoten_db(R, w), color=C_ORANGE, lw=1.1, ls="--", label="Geraden-Näherung")
    except Exception:
        pass
    for e in _ecken(R):
        am.axvline(e[0], color=C_GRID, lw=1, ls=":")
    lo_, hi_ = np.percentile(AdB, 1), np.percentile(AdB, 99)
    am.set_ylim(lo_ - 10, hi_ + 10)
    am.axhline(0, color=C_MUTED, lw=0.8)
    style_ax(am, "Bode-Diagramm  Betrag [dB]")
    am.legend(fontsize=7.5, frameon=False, labelcolor=C_TEXT2, loc="best")
    plt.setp(am.get_xticklabels(), visible=False)
    k, n0, d0 = _null_ordnung(R)
    ph = np.degrees(np.unwrap(np.angle(G)))
    ph0 = -90 * k if k else (0 if n0[-1] / d0[-1] > 0 else 180)
    ph = ph - 360 * round((ph[0] - ph0) / 360)
    ap.semilogx(w, ph, color=C_ORANGE, lw=2)
    for e in _ecken(R):
        ap.axvline(e[0], color=C_GRID, lw=1, ls=":")
    style_ax(ap, "Phase [°]")
    ap.set_xlabel("ω [1/s]", color=C_TEXT2, fontsize=9)
    an = fig.add_subplot(gs[:, 2])
    wn = np.logspace(np.log10(min(ek)) - 3, np.log10(max(ek)) + 3, 3000)
    Gn = _fr(R.num, R.den, R.Tt, wn)
    gut = np.abs(Gn) < 50 * max(1.0, np.abs(Gn[np.argmin(np.abs(np.log10(wn) - np.log10(np.median(ek))))]))
    an.plot(Gn.real[gut], Gn.imag[gut], color=C_BLUE, lw=2)
    for wm in sorted(set(ek))[:4]:
        Fm = _fr(R.num, R.den, R.Tt, [wm])[0]
        if abs(Fm) < 1e6:
            an.plot([Fm.real], [Fm.imag], "o", color=C_ORANGE, ms=5)
            an.annotate(f"ω={fmt(wm, 3)}", (Fm.real, Fm.imag), fontsize=7.5, color=C_TEXT2,
                        xytext=(4, -10), textcoords="offset points")
    an.axhline(0, color=C_MUTED, lw=0.8)
    an.axvline(0, color=C_MUTED, lw=0.8)
    _ph = np.linspace(0, 2 * np.pi, 200)
    an.plot(np.cos(_ph), np.sin(_ph), color=C_MUTED, lw=0.8, ls=":")      # Einheitskreis (|F| = 1 = 0 dB)
    an.plot([-1], [0], "+", color="#c0392b", ms=9, mew=1.6)
    an.set_aspect("equal", adjustable="datalim")
    if np.sum(gut) > 10:
        i = np.nonzero(gut)[0][len(np.nonzero(gut)[0]) // 2]
        if i + 5 < len(Gn):
            an.annotate("", xy=(Gn[i + 5].real, Gn[i + 5].imag), xytext=(Gn[i].real, Gn[i].imag),
                        arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=1.5))
    style_ax(an, "Nyquist (Ortskurve, Pfeil = ω steigt)")
    an.set_xlabel("Re", color=C_TEXT2, fontsize=9)
    an.set_ylabel("Im", color=C_TEXT2, fontsize=9)
    fig.suptitle(f"G = {formel}:   {tf_str(R.num, R.den, R.Tt)}", x=0.01, ha="left",
                 fontsize=10.5, fontweight="bold", color=C_TEXT)
    fig.subplots_adjust(left=0.05, right=0.98, top=0.86, bottom=0.11)
    return fig


def _frage(prompt, default=None):
    d = f" [{default}]" if default not in (None, "") else ""
    try:
        r = input(f"{prompt}{d}: ").strip()
    except EOFError:
        r = ""
    return r if r else ("" if default is None else str(default))


def rechner_interaktiv():
    print("\nGliedtypen:")
    for i, (k, d, _) in enumerate(GLIED_TYPEN, 1):
        print(f"  [{i:>2}] {k:<6} {d}")
    while True:
        try:
            n = int(_frage("\nWie viele Glieder", 2))
            if n >= 1:
                break
        except ValueError:
            pass
    G = []
    for i in range(1, n + 1):
        while True:
            r = _frage(f"\nG{i}: Typ (Nr. oder Kuerzel, z.B. PT1)", "PT1").upper()
            if r.isdigit() and 1 <= int(r) <= len(GLIED_TYPEN):
                typ = GLIED_TYPEN[int(r) - 1][0]
            else:
                typ = {"PT2": "PT1T2", "TOTZEIT": "TT"}.get(r, r)
            if typ in GLIED_INFO:
                break
            print("   unbekannter Typ")
        if typ == "UFKT":
            b = _frage("   Zaehler b0, b1, b2 ... (aufsteigend, mit Komma oder Leerzeichen)", "1")
            a = _frage("   Nenner  a0, a1, a2 ...", "1 1")
            text = f"UFKT b={','.join(b.replace(',', ' ').split())} a={','.join(a.replace(',', ' ').split())}"
        else:
            vals = []
            for name, erkl, dflt in GLIED_INFO[typ][1]:
                v = _frage(f"   {erkl}", dflt)
                vals.append(v if "=" in v else f"{name}={v}")
            text = typ + " " + " ".join(vals)
        try:
            _, _, tf = parse_glied(text)
        except (ToolError, ValueError) as e:
            print(f"   ! {e} - bitte nochmal")
            return rechner_interaktiv()
        tf.name = text
        G.append(tf)
    std = "*".join(f"G{i}" for i in range(1, n + 1))
    print("\nVerschaltung:")
    print(f"  [1] Reihe (Produkt)            G = {std}")
    if n >= 2:
        print(f"  [2] Parallel (Summe)           G = {'+'.join(f'G{i}' for i in range(1, n + 1))}")
        print(f"  [3] Gegenkopplung              G = G_vor / (1 + G_vor * G{n})   (G{n} in der Rueckfuehrung)")
    print(f"  [4] geschlossener Regelkreis   G_w = G0 / (1 + G0) mit G0 = {std}")
    print("  [5] eigene Formel              z.B. G1*G2/(1+G1*G2*G3)  oder  (G1+G2)*G3")
    r = _frage("Auswahl", 1)
    if r == "2" and n >= 2:
        formel = "+".join(f"G{i}" for i in range(1, n + 1))
    elif r == "3" and n >= 2:
        gv = "*".join(f"G{i}" for i in range(1, n)) or "1"
        formel = f"({gv})/(1+({gv})*G{n})"
    elif r == "4":
        formel = f"({std})/(1+{std})"
    elif r == "5":
        formel = _frage("Formel", std)
    else:
        formel = std
    return G, formel


def rechner_main(args):
    import matplotlib
    if args.keinplot:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    if args.glieder:
        G = []
        for text in [x for x in args.glieder.split(";") if x.strip()]:
            _, _, tf = parse_glied(text)
            tf.name = text.strip()
            G.append(tf)
        formel = args.formel or "*".join(f"G{i}" for i in range(1, len(G) + 1))
    else:
        print("\nUEBERTRAGUNGSFUNKTIONS-RECHNER  (Werte mit Enter = Vorschlag in [])")
        G, formel = rechner_interaktiv()
    R = parse_formel(formel, G).simplify()
    L = rechner_bericht(G, formel, R)
    t, y, I = rechner_sprung(R)
    if I is not None:
        _vor_freq(L, f"    Sprungantwort (Wendetangente): Tu = {fmt(I.Tu, 4)} s   Tg = {fmt(I.Tg, 4)} s   "
                  f"Tg/Tu = {fmt(I.Tg / I.Tu if I.Tu > 1e-12 else math.inf, 3)}")
    L.append("=" * 72)
    text = "\n".join(L)
    print()
    print(text)
    fig = plot_rechner(R, t, y, I, formel, plt)
    outdir = args.ausgabe or os.getcwd()
    speichern = bool(args.ausgabe or args.glieder)
    if not args.glieder:
        speichern = _frage("\nBericht + Bild speichern? (j/n)", "n").lower().startswith("j")
    if speichern:
        base = os.path.join(outdir, "rechner_" + re.sub(r"[^A-Za-z0-9]+", "_", formel).strip("_")[:40])
        with open(base + "_bericht.txt", "w", encoding="utf-8") as f:
            f.write(text + "\n")
        fig.savefig(base + ".png", dpi=130, facecolor=C_SURF)
        print(f"Gespeichert: {base}_bericht.txt + .png")
    if not args.keinplot:
        plt.show()
    if not args.glieder and _frage("\nNoch eine Berechnung? (j/n)", "n").lower().startswith("j"):
        plt.close("all")
        return rechner_main(args)
    return 0


# ---------------------------------------------------------------- Rechner: Regler auslegen + testen
class _Kette:
    """Glieder (TF) in Reihe als Zeitbereichs-Simulation, Stoerung vor Glied k addierbar."""

    def __init__(self, tfs, dt):
        self.el = []
        for g in tfs:
            n, d = _trim(g.num), _trim(g.den)
            self.el.append((BLTI("G", list(n), list(d), dt, "") if (len(d) > 1 or len(n) > 1 or n[0] != d[0])
                            else None, BDelay("Tt", 1.0, g.Tt, dt) if g.Tt > 1e-12 else None,
                            float(n[0] / d[0]) if (len(d) == 1 and len(n) == 1) else None))
        self.dt = dt

    def schritt(self, t, u, z=0.0, kz=None):
        v = u
        for i, (lti, dly, k) in enumerate(self.el):
            if kz == i:
                v += z
            if lti is not None:
                lti.compute(t, [v])
                o = lti.out[0]
                lti.update(t, [v], self.dt)
                v = o
            elif k is not None:
                v = k * v
            if dly is not None:
                if dly.n >= 1:
                    dly.output()
                    o = dly.out[0]
                else:
                    dly.compute(t, [v])
                    o = dly.out[0]
                dly.update(t, [v], self.dt)
                v = o
        if kz is not None and kz >= len(self.el):
            v += z
        return v


def _sim_kreis(tfs, c, dt, T, w, zf, kz, sga=None, vs=None):
    """Regelkreis: e = w - x, u = Regler + y_VS - y_SGA, Strecke = Kette.
    -> Spalten t, w, u, z, x, y_SGA, y_VS"""
    kette = _Kette(tfs, dt)
    c = c.copy()
    c.reset(0.0)
    sb = copy.deepcopy(sga) if sga is not None else None
    vb = copy.deepcopy(vs) if vs is not None else None
    n = int(T / dt) + 1
    R = np.empty((n, 7))
    x = 0.0
    for k in range(n):
        t = k * dt
        zt = zf(t)
        us = 0.0
        uv = 0.0
        if sb is not None:
            sb.compute(t, [zt])
            us = sb.out[0]
            sb.update(t, [zt], dt)
        if vb is not None:
            wt = w(t)
            vb.compute(t, [wt])
            uv = vb.out[0]
            vb.update(t, [wt], dt)
        c.bias = uv - us
        e = w(t) - x
        u, _ = c.eval(e, dt)
        c.commit(e, dt)
        x = kette.schritt(t, u, zt, kz)
        R[k] = (t, w(t), u, zt, x, us, uv)
    return R


def rechner_regler(G_list, R, reihe, typ="PI", goal="fuehr", os20=False, w_soll=1.0, dz=1.0,
                   t_z=None, kz=None, tp_faktor=10.0, tp=None, vs_mode="aus", sga_mode="aus", c_vorgabe=None,
                   vf_faktor=2.0, vf_tp_faktor=4.0, vf_mode="aus", vf_wc=None, vf_tp=None):
    """Regler fuer die Rechner-Strecke R auslegen und testen.
    kz: Stoerung greift VOR Glied kz (0-basiert) ein; len(G_list) = am Ausgang; None = keine Stoerung.
    Rueckgabe: (Textzeilen, Ergebnisse-dict fuer den Plot)"""
    WARN.clear()
    t, y, I = rechner_sprung(R)
    if I is None and c_vorgabe is not None:
        I = Ident()
        I.K = tf_gain(R.num, R.den) if abs(_trim(R.den)[-1]) > 1e-12 else math.inf
        I.Tu, I.Tg, I.xe, I.x0 = 0.0, 0.0, 0.0, 0.0
    if I is None:
        raise ToolError("Fuer diese Strecke kann kein Regler nach CHR/T-Summe ausgelegt werden "
                        "(Strecke ohne Ausgleich / instabil / nicht realisierbar).\n"
                        "   CHR und T-Summen-Regel gelten nur fuer stabile Strecken mit Ausgleich.")
    K, Tu, Tg = I.K, I.Tu, I.Tg
    nn, dd = _trim(R.num)[::-1], _trim(R.den)[::-1]
    if len(dd) > 1 and abs(dd[0]) > 1e-15 and (len(nn) < 2 or abs(nn[0]) > 1e-15):
        Tsum = (dd[1] / dd[0] if len(dd) > 1 else 0.0) - (nn[1] / nn[0] if len(nn) > 1 and nn[0] else 0.0) + R.Tt
    else:
        # Strecke ohne Ausgleich (I-Anteil): Zeitkonstanten der uebrigen Pole + Zeitmass des I-Anteils
        ps = np.roots(_trim(R.den)) if len(_trim(R.den)) > 1 else []
        Tsum = sum(1 / abs(p) for p in ps if abs(p) > 1e-9) + R.Tt
        k_, n0_, d0_ = _null_ordnung(R)
        KI = abs(n0_[-1] / d0_[-1]) if len(d0_) else 1.0
        if c_vorgabe is not None and KI > 0:
            Tsum += 1.0 / (abs(c_vorgabe.Kp) * KI)
        Tsum = max(Tsum, 1e-3)
    I.Tsum = Tsum
    L = ["=" * 72, "REGLER AUSLEGEN + TESTEN", "=" * 72]
    L.append(f"Strecke: G(s) = {tf_str(R.num, R.den, R.Tt)}")
    L.append(f"  K_S = {fmt(K, 5)}   Tu = {fmt(Tu, 4)} s   Tg = {fmt(Tg, 4)} s   Tg/Tu = "
             f"{fmt(Tg / Tu if Tu > 1e-12 else math.inf, 3)}   T_Sigma = {fmt(Tsum, 4)} s")
    L.append("  (Tu, Tg aus der Wendetangente der Sprungantwort, wie in BORIS)")
    L.append("")
    # --- Tabelle aller Varianten
    L.append("  Verfahren                         Typ     K_PR        T_i [s]     T_d [s]")
    L.append("  " + "-" * 70)
    gew = (goal, 20 if os20 else 0, typ)
    if Tu > 1e-12:
        for g_ in ("fuehr", "stoer"):
            for o_ in (0, 20):
                for ty in ("PI", "PID"):
                    f, tn, tv = CHR[(g_, o_)][ty]
                    kp = f * Tg / (K * Tu)
                    ti = tn[1] * (Tu if tn[0] == "Tu" else Tg)
                    td = tv * Tu if tv else None
                    nm = f"CHR {'Fuehrung' if g_ == 'fuehr' else 'Stoerung'} {'20 %' if o_ else 'aperiod.'}"
                    mark = "►" if (g_, o_, ty) == gew else " "
                    L.append(f" {mark}{nm:<33}{ty:<8}{fmt(kp, 4):<12}{fmt(ti, 4):<12}{fmt(td, 4) if td else '-'}")
    L.append(f"  {'T-Summe normal':<33}{'PI':<8}{fmt(0.5 / K, 4):<12}{fmt(0.5 * Tsum, 4):<12}-")
    L.append(f"  {'T-Summe normal':<33}{'PID':<8}{fmt(1.0 / K, 4):<12}{fmt(0.66 * Tsum, 4):<12}{fmt(0.167 * Tsum, 4)}")
    L.append("")
    if c_vorgabe is not None:
        c = c_vorgabe
        L.append("  (Die Tabelle oben ist nur zum Vergleich - getestet wird DEIN Regler.)")
    else:
        c = design(I, typ, goal, os20)
    L.append(f"GEWAEHLTER REGLER ({c.method}):")
    L.append(f"  BORIS PID-Block:  K_PR = {fmt(c.Kp, 5)}   T_i (Tn) = {fmt(c.Tn, 5) if c.Tn else '-'} s"
             f"   T_d (Tv) = {fmt(c.Tv, 5) if c.Tv else '- (D aus)'}" + ("" if not c.Tv else " s"))
    L.append(f"  G_R(s) = {ctrl_tf_str(c)[0]}")
    # --- Simulation
    tcs = []
    for g in G_list if reihe else [R]:
        tc_, _ = tf_timeconst(g.den)
        tcs += tc_
    Tmin = min(tcs) if tcs else max(Tsum, 1e-3) / 10
    if t_z is None:
        t_z = float(f"{max(4 * Tsum, 1e-3):.2g}")
    T = t_z + max(t_z, 10 * Tsum) if kz is not None else max(8 * Tsum, 2 * t_z)
    dt = min(Tmin / 40, T / 2000)
    # hohe Kreisverstaerkung -> geschlossener Kreis viel schneller als die Strecke: feiner rechnen
    try:
        k0 = abs(c.Kp * I.K) if np.isfinite(I.K) else abs(c.Kp)
        if c.Tv:
            k0 *= 1 + c.Tv / max(Tmin, 1e-9)
        dt = min(dt, Tmin / (20 * max(1.0, k0)))
    except Exception:
        pass
    dt = max(dt, T / 200000)
    tfs = G_list if reihe else [R]
    if kz is not None and not reihe and 0 < kz < len(G_list):
        raise ToolError("Stoerangriff zwischen den Gliedern geht nur bei Verschaltung 'Reihe'")
    kz_sim = None
    if kz is not None:
        kz_sim = kz if reihe else (0 if kz == 0 else 1)
    wf = (lambda t_: w_soll)
    zf = (lambda t_: dz if (kz is not None and t_ >= t_z) else 0.0)
    runs = [("ohne SGA" if kz is not None else "Regelkreis", _sim_kreis(tfs, c, dt, T, wf, zf, kz_sim))]
    res = {"runs": runs, "w": w_soll, "t_z": t_z if kz is not None else None, "dz": dz, "c": c, "kz": kz}
    m = resp_metrics(runs[0][1][runs[0][1][:, 0] < (t_z if kz is not None else T + 1), 0],
                     runs[0][1][runs[0][1][:, 0] < (t_z if kz is not None else T + 1), 4], w_soll)
    L.append("")
    L.append(f"TEST: Sollwertsprung w = 0 -> {fmt(w_soll)} bei t = 0"
             + (f",  Stoersprung z = {fmt(dz)} bei t = {fmt(t_z)} s" if kz is not None else ""))
    if m:
        L.append(f"  Fuehrung: Ueberschwingen {fmt(100 * m.get('os', 0), 3)} %   Anregelzeit (90 %) "
                 f"{fmt(m.get('t90'), 4) if m.get('t90') else '-'} s   Ausregelzeit (2 %) "
                 f"{fmt(m.get('ts'), 4) if m.get('ts') else '-'} s")
    # --- Stoergroessenaufschaltung
    if kz is not None:
        n = len(G_list)
        if reihe:
            vor = G_list[:kz]
        else:
            vor = [R] if kz >= n else []
        Fr1 = TF([1.0], [1.0])
        for g in vor:
            Fr1 = Fr1 * g
        Fr1 = Fr1.simplify()
        def _n(i):
            lb = getattr(G_list[i - 1], "label", "") if 0 < i <= n else ""
            return f"G{i}" + (f" ({lb})" if lb else "")
        ort = (f"am Streckeneingang (vor {_n(1)})" if kz == 0 else
               (f"am Streckenausgang (nach {_n(n)})" if kz >= n else f"zwischen {_n(kz)} und {_n(kz + 1)}"))
        L.append("")
        L.append(f"STOERGROESSENAUFSCHALTUNG (Kap. 7): z greift {ort} ein")
        vor_txt = " · ".join(_n(i) for i in range(1, kz + 1)) if (reihe and kz > 0) else "-"
        L.append(f"  F_RS1 = alles vor dem Stoerangriff ({vor_txt}) = {tf_str(Fr1.num, Fr1.den, Fr1.Tt)}")

        class _A:
            pass
        a = _A()
        a.tp, a.tp_faktor = tp, tp_faktor
        d = design_sga((np.array([1.0]), np.array([1.0]), 0.0), (Fr1.num, Fr1.den, Fr1.Tt), a)
        L.append(f"  a) statisch:  F_SGA = 1/K_RS1 = {fmt(d['K'], 5)}   (BORIS: P-Glied)")
        if d["dyn"] is not None:
            nv, dv = d["dyn"]
            if d["r"] > 0:
                L.append(f"  b) dynamisch: F_SGA = 1/F_RS1 * 1/(1 + Tp s)^{d['r']},  Tp = {fmt(d['Tp'], 4)} s "
                         f"({d['tp_src']})")
            else:
                L.append("  b) dynamisch: F_SGA = 1/F_RS1 (ohne Tp realisierbar)")
            L.append(f"     F_SGA = {tf_str(nv, dv)}")
            L.append(f"     BORIS s-Ue-Funktion:  Zaehlergrad {len(_trim(nv)) - 1}: {coeff_str(nv, 'b')}")
            L.append(f"                           Nennergrad  {len(_trim(dv)) - 1}: {coeff_str(dv, 'a')}")
        if d["Tt_rs1"] > 1e-12:
            L.append(f"     ! Totzeit {fmt(d['Tt_rs1'], 4)} s in F_RS1 nicht kompensierbar -> weggelassen")
        L.append("  Aufbau: z -> [F_SGA] -> y_SGA;  Verknuepfer: + Reglerausgang, - y_SGA -> Strecke")
        # d) reiner Stoerversuch (w konstant, Kreis eingeschwungen) -> saubere Kennwerte
        Td = 12 * Tsum
        t0d = 0.02 * Td
        zd = (lambda t_: dz if t_ >= t0d else 0.0)
        w0 = (lambda t_: 0.0)
        dvers = [("ohne SGA", _sim_kreis(tfs, c, dt, Td, w0, zd, kz_sim))]
        for kind in ("statisch", "dynamisch"):
            if kind == "dynamisch" and d["dyn"] is None:
                continue
            n_, d_ = d["static"] if kind == "statisch" else d["dyn"]
            blk = BLTI("SGA", list(n_), list(d_), dt, "SGA", avg=True)
            runs.append((f"{kind}e SGA", _sim_kreis(tfs, c, dt, T, wf, zf, kz_sim, blk)))
            dvers.append((f"{kind}e SGA", _sim_kreis(tfs, c, dt, Td, w0, zd, kz_sim, blk)))
        e0 = dvers[0][1][:, 4]
        band = max(0.02 * float(np.max(np.abs(e0))), 1e-12)
        res["dvers"] = dvers
        L.append(f"  d) Stoersprung z = {fmt(dz)} (Kreis eingeschwungen):   max. Abweichung   "
                 f"Ausregelzeit (±{fmt(band, 3)})   IAE")
        iae0 = None
        for lab, RR in dvers:
            mm = _dist_metrics(RR[:, 0], RR[:, 4], 0.0, band, t0d)
            iae0 = iae0 or mm["iae"]
            ts = f"{fmt(mm['ts'], 4)} s" if mm["ts"] is not None else "-"
            L.append(f"     {lab:<16}{fmt(mm['max'], 4):>18}{ts:>22}{fmt(mm['iae'], 4):>12}"
                     + (f"  ({fmt(100 * mm['iae'] / iae0, 3)} %)" if lab != "ohne SGA" and iae0 else ""))
        L.append(f"  e) Gesamttest (w = {fmt(w_soll)} bei 0 s, z = {fmt(dz)} bei {fmt(t_z)} s) -> Diagramm")
        res["sga"] = d
    # --- Vorsteuerung (Kap. 6): f) statisch, g) dynamisch
    try:
        class _A2:
            pass
        a2 = _A2()
        a2.tp, a2.tp_faktor = tp, tp_faktor
        ff = design_ff(R.num, R.den, R.Tt, a2, "Strecke")
        res["ff"] = ff
        L.append("")
        L.append("VORSTEUERUNG (Kap. 6:  y = y_RE + y_VS,  F_VS = 1/F_RS)")
        L.append(f"  F_RS = {tf_str(R.num, R.den, R.Tt)}")
        if ff["static"] is not None:
            L.append(f"  f) statisch:  F_VS = 1/K = 1/{fmt(ff['K'], 5)} = {fmt(1 / ff['K'], 5)}   (BORIS: P-Glied)")
        else:
            L.append("  f) statisch nicht moeglich (Strecke ohne Ausgleich: K unendlich)")
        if ff["dyn"] is not None:
            nv, dv = ff["dyn"]
            if ff["r"] > 0:
                L.append(f"  g) dynamisch: F_VS = 1/F_RS * 1/(1 + Tp s)^{ff['r']},  Tp = {fmt(ff['Tp'], 4)} s "
                         f"({ff['tp_src']})")
            else:
                L.append("  g) dynamisch: F_VS = 1/F_RS (ohne Tp realisierbar)")
            L.append(f"     F_VS = {tf_str(nv, dv)}")
            L.append(f"     BORIS s-Ue-Funktion:  Zaehlergrad {len(_trim(nv)) - 1}: {coeff_str(nv, 'b')}")
            L.append(f"                           Nennergrad  {len(_trim(dv)) - 1}: {coeff_str(dv, 'a')}")
        elif ff.get("rhp_zero"):
            L.append("  g) dynamisch nicht moeglich (Nullstelle rechts -> 1/F_RS instabil)")
        if R.Tt > 1e-12:
            L.append(f"     ! Totzeit {fmt(R.Tt, 4)} s kann keine Vorsteuerung aufheben (x reagiert fruehestens nach Tt)")
        L.append("  Aufbau: w -> [F_VS] -> y_VS;  Verknuepfer: + Reglerausgang, + y_VS -> Strecke")
        Tv = max(8 * Tsum, 1e-3)
        w_v = (lambda t_: w_soll)
        z0 = (lambda t_: 0.0)
        vruns = [("ohne VS", _sim_kreis(tfs, c, dt, Tv, w_v, z0, None))]
        for kind, key in (("statisch", "static"), ("dynamisch", "dyn")):
            if ff[key] is None:
                continue
            n_, d_ = ff[key]
            blk = BLTI("VS", list(n_), list(d_), dt, "VS", avg=True)
            vruns.append((f"{kind}e VS", _sim_kreis(tfs, c, dt, Tv, w_v, z0, None, vs=blk)))
        L.append(f"  Fuehrungssprung w = 0 -> {fmt(w_soll)}:   Ueberschwingen   Anregelzeit 90 %   Ausregelzeit 2 %")
        for lab, RR in vruns:
            mm = resp_metrics(RR[:, 0], RR[:, 4], w_soll)
            L.append(f"     {lab:<16}{fmt(100 * mm.get('os', 0), 3) + ' %':>16}"
                     f"{(fmt(mm['t90'], 4) + ' s') if mm.get('t90') else '-':>19}"
                     f"{(fmt(mm['ts'], 4) + ' s') if mm.get('ts') else '-':>19}")
        u_ohne = float(np.max(np.abs(vruns[0][1][:, 2])))
        for lab, RR in vruns[1:]:
            up = float(np.max(np.abs(RR[:, 2])))
            if up > 3 * max(u_ohne, 1e-12):
                L.append(f"     ! {lab}: Stellgroessen-Spitze {fmt(up, 3)} (ohne VS max. {fmt(u_ohne, 3)}) - "
                         "real begrenzt das Stellglied; groesseres Tp (kleinerer Tp-Faktor) macht sie flacher")
        L.append("  Hinweis: Die Vorsteuerung wirkt nur auf das Fuehrungsverhalten, nicht auf Stoerungen.")
        res["vruns"] = vruns
    except Exception as e:  # nie den Rest kaputt machen
        L.append(f"  (Vorsteuerung nicht berechenbar: {e})")
    # --- ausgewaehlte Kompensation (Schalter "an"): Gesamttest mit genau dieser Kombination
    if kz is None:
        sga_mode = "aus"
    res["komp"] = {"vs": vs_mode, "sga": sga_mode, "vs_tf": None, "sga_tf": None}
    if vs_mode != "aus" or sga_mode != "aus":
        L.append("")
        L.append("AUSGEWAEHLTE KOMPENSATION  (wie Aufgabe e mit Schalter 'an')")
        vs_blk = sga_blk = None
        teile = []
        for art, mode, quelle, kurz in (("Vorsteuerung", vs_mode, res.get("ff"), "VS"),
                                        ("Stoergroessenaufschaltung", sga_mode, res.get("sga"), "SGA")):
            if mode == "aus":
                L.append(f"  {art}: aus")
                continue
            key = "static" if mode == "statisch" else "dyn"
            if not quelle or quelle.get(key) is None:
                L.append(f"  {art}: {mode} NICHT moeglich -> aus")
                continue
            n_, d_ = quelle[key]
            res["komp"][kurz.lower() + "_tf"] = (np.array(n_, float), np.array(d_, float))
            blk = BLTI(kurz, list(n_), list(d_), dt, kurz, avg=True)
            if kurz == "VS":
                vs_blk = blk
            else:
                sga_blk = blk
            teile.append(f"{kurz} {mode}")
            if len(_trim(np.array(d_, float))) == 1 and len(_trim(np.array(n_, float))) == 1:
                L.append(f"  {art}: {mode}  F_{kurz} = {fmt(float(n_[0]) / float(d_[0]), 5)}   (BORIS: P-Glied)")
            else:
                L.append(f"  {art}: {mode}  F_{kurz} = {tf_str(n_, d_)}")
                L.append(f"     BORIS s-Ue-Funktion:  Zaehlergrad {len(_trim(n_)) - 1}: {coeff_str(n_, 'b')}")
                L.append(f"                           Nennergrad  {len(_trim(d_)) - 1}: {coeff_str(d_, 'a')}")
        if vs_blk is not None or sga_blk is not None:
            lab = " + ".join(teile)
            Rsel = _sim_kreis(tfs, c, dt, T, wf, zf, kz_sim, sga_blk, vs_blk)
            res["auswahl"] = (lab, Rsel)
            R0 = runs[0][1]
            tf_end = t_z if kz is not None else T + 1
            L.append(f"  Gesamttest  w = 0 -> {fmt(w_soll)} bei 0 s"
                     + (f",  z = {fmt(dz)} bei {fmt(t_z)} s" if kz is not None else "") + ":")
            L.append(f"     {'':<28}{'Ueberschw.':>11}{'Anregelz. 90 %':>16}{'Ausregelz. 2 %':>16}"
                     + (f"{'Stoer: max. Abw.':>18}{'Ausregelz.':>12}" if kz is not None else ""))
            e_ohne = R0[R0[:, 0] >= t_z, 4] - w_soll if kz is not None else None
            band = max(0.02 * float(np.max(np.abs(e_ohne))), 1e-12) if kz is not None else None
            for nm, RR in (("ohne Kompensation", R0), (lab, Rsel)):
                msk = RR[:, 0] < tf_end
                mm = resp_metrics(RR[msk, 0], RR[msk, 4], w_soll) or {}
                z_txt = ""
                if kz is not None:
                    md = _dist_metrics(RR[:, 0], RR[:, 4], w_soll, band, t_z)
                    z_txt = (f"{fmt(md['max'], 4):>18}"
                             f"{(fmt(md['ts'], 4) + ' s') if md['ts'] is not None else '-':>12}")
                L.append(f"     {nm[:28]:<28}{fmt(100 * mm.get('os', 0), 3) + ' %':>11}"
                         f"{(fmt(mm['t90'], 4) + ' s') if mm.get('t90') else '-':>16}"
                         f"{(fmt(mm['ts'], 4) + ' s') if mm.get('ts') else '-':>16}" + z_txt)
            if kz is not None:
                L.append("     (Stoerwerte im Gesamttest enthalten den Rest des Fuehrungssprungs; "
                         "reiner Stoerversuch siehe d)")
            L.append("  Aufbau in BORIS: Verknuepfer vor der Strecke:  + Reglerausgang"
                     + ("  + y_VS (w -> F_VS)" if vs_blk is not None else "")
                     + ("  - y_SGA (z -> F_SGA)" if sga_blk is not None else ""))
    try:
        bd = rechner_bode(R, c)
        L += bd["text"]
        res["bode"] = bd
    except Exception as e:
        bd = None
        L.append(f"  (Frequenzgang nicht berechenbar: {e})")
    try:
        Lv, vf = vorfilter_abschnitt(R, c, tfs, dt, w_soll, bd, vf_faktor, vf_tp_faktor, vf_mode, vf_wc, vf_tp)
        L += Lv
        res["vf"] = vf
    except Exception as e:
        L.append(f"  (Vorfilter nicht berechenbar: {e})")
    if WARN:
        L.append("")
        L += [f"  ! {w_}" for w_ in WARN]
    L.append("=" * 72)
    return L, res


# ------------------------------------------------------- Rechner: Vorfilter (Kap. 8)
def _norm_strecke(R):
    """Strecke wie im Kurs: niedrigster Zaehlerkoeffizient = 1 (z.B. I-Glied 1/(T_I s))."""
    n, d = _trim(np.asarray(R.num, float)), _trim(np.asarray(R.den, float))
    nz = [v for v in n[::-1] if abs(v) > 1e-15]
    f = nz[0] if nz else 1.0
    return n / f, d / f


def vorfilter(R, c, wc, faktor_pt1=2.0, faktor_tp=4.0, tp_fest=None):
    """Kap. 8: Sollwertfilter (PT1) und inverser Vorfilter F_VF = 1/F_c mit (1 + Tp s)^r.
    -> dict"""
    ns, ds = _norm_strecke(R)
    nc, dc = ctrl_tf(c)
    N0 = np.polymul(nc, ns)                 # Zaehler F0
    D0 = np.polymul(dc, ds)                 # Nenner  F0
    Dc = np.polyadd(D0, N0)                 # F_c = N0 / (D0 + N0)
    out = {"wc": wc, "T_vf": faktor_pt1 / wc, "faktor_pt1": faktor_pt1, "faktor_tp": faktor_tp,
           "F0": (N0, D0), "Fc": (N0, Dc), "ideal": None, "real": None, "Tp": None, "r": 0, "grund": ""}
    if R.Tt > 1e-12:
        out["grund"] = "Totzeit im Kreis: F_c enthaelt e^(-Tt s) -> 1/F_c nicht realisierbar (nur PT1-Sollwertfilter)"
        return out
    zs = np.roots(_trim(N0)) if len(_trim(N0)) > 1 else []
    if any(np.real(z) > 1e-9 for z in zs):
        out["grund"] = "F_0 hat eine Nullstelle rechts -> 1/F_c waere instabil"
        return out
    nv, dv = _trim(Dc), _trim(N0)
    out["ideal"] = (nv, dv)
    r = max(0, (len(nv) - 1) - (len(dv) - 1))
    Tp = tp_fest if tp_fest else 1.0 / (faktor_tp * wc)
    out["tp_fest"] = bool(tp_fest)
    dr = np.asarray(dv, float)
    for _ in range(r):
        dr = np.polymul(dr, [Tp, 1.0])
    out.update(real=(nv, dr), Tp=Tp, r=r)
    return out


def _w_gefiltert(num, den, w_soll, T, dt):
    """Sollwertsprung durch ein Filter schicken -> Funktion w(t)."""
    t = np.arange(0.0, T + 2 * dt, dt)
    n_, d_ = _trim(np.asarray(num, float)), _trim(np.asarray(den, float))
    if len(n_) == 1 and len(d_) == 1:
        v = float(n_[0] / d_[0]) * w_soll
        return (lambda t_: v), t, np.full_like(t, v)
    sys_ = signal.lti(n_, d_)
    _, y, _ = signal.lsim(sys_, np.full_like(t, w_soll), t)
    return (lambda t_: float(np.interp(t_, t, y))), t, y


def vorfilter_abschnitt(R, c, tfs, dt, w_soll, bd, faktor_pt1=2.0, faktor_tp=4.0, vf_mode="aus", wc_vorgabe=None, tp_fest=None):
    L = ["", "VORFILTER (Kap. 8:  w -> [F_VF] -> w_VF -> Regelkreis;  ausserhalb der Rueckfuehrung)"]
    m = bd["m"] if bd else {}
    wc = m.get("wc")
    if wc_vorgabe:
        if wc:
            L.append(f"  (berechnet ω_c = {fmt(wc, 4)} 1/s, verwendet wird dein Wert {fmt(wc_vorgabe, 4)} 1/s)")
        wc = wc_vorgabe
    if not wc:
        L.append("  kein 0-dB-Durchgang des offenen Kreises -> Bandbreite unbekannt, kein Vorfilter-Entwurf")
        return L, None
    vf = vorfilter(R, c, wc, faktor_pt1, faktor_tp, tp_fest)
    N0, D0 = vf["F0"]
    L.append(f"  offener Kreis   F_0 = F_RE·F_RS = {tf_str(N0, D0)}")
    L.append(f"  geschlossen     F_c = F_0/(1+F_0) = {tf_str(*vf['Fc'])}")
    L.append(f"  Durchtrittsfrequenz ω_c = {fmt(wc, 4)} 1/s  (≈ Bandbreite"
             + (f", geschlossen −3 dB bei {fmt(m['wb'], 4)} 1/s" if m.get("wb") else "") + ")")
    L.append(f"  a) Sollwertfilter (PT1, K = 1):  T_VF = {fmt(faktor_pt1)}/ω_c = {fmt(vf['T_vf'], 4)} s"
             f"   -> F_VF = 1/(1 + {fmt(vf['T_vf'], 4)} s)"
             + ("   (Grenzfrequenz = halbe Bandbreite)" if abs(faktor_pt1 - 2) < 1e-9 else ""))
    L.append("     BORIS: PT1-Glied K = 1, T = " + fmt(vf["T_vf"], 4) + " s")
    if vf["ideal"] is None:
        L.append(f"  b) inverser Vorfilter: {vf['grund']}")
    else:
        nv, dv = vf["ideal"]
        L.append(f"  b) ideal  F_VF = 1/F_c = (1+F_0)/F_0 = {tf_str(nv, dv)}")
        if vf["r"] > 0:
            L.append(f"     Zaehlergrad {len(nv) - 1} > Nennergrad {len(dv) - 1} -> nicht realisierbar: "
                     f"{vf['r']}x (1 + Tp s) in den Nenner,  "
                     + (f"Tp = {fmt(vf['Tp'], 4)} s (vorgegeben)" if vf.get("tp_fest") else
                        f"Tp = 1/({fmt(faktor_tp)}·ω_c) = {fmt(vf['Tp'], 4)} s"))
        nr, dr = vf["real"]
        L.append(f"     real   F_VF = {tf_str(nr, dr)}")
        L.append(f"     BORIS s-Ue-Funktion:  Zaehlergrad {len(_trim(nr)) - 1}: {coeff_str(nr, 'b')}")
        L.append(f"                           Nennergrad  {len(_trim(dr)) - 1}: {coeff_str(dr, 'a')}")
    # Simulation
    Tsim = max(10.0 / wc, 6 * faktor_pt1 / wc)
    dts = min(dt, Tsim / 4000)
    z0 = (lambda t_: 0.0)
    runs = [("ohne Vorfilter", _sim_kreis(tfs, c, dts, Tsim, (lambda t_: w_soll), z0, None), None)]
    wpt, tg, ypt = _w_gefiltert([1.0], [vf["T_vf"], 1.0], w_soll, Tsim, dts)
    runs.append(("PT1-Sollwertfilter", _sim_kreis(tfs, c, dts, Tsim, wpt, z0, None), (tg, ypt)))
    if vf["real"] is not None:
        wre, tg2, yre = _w_gefiltert(*vf["real"], w_soll, Tsim, dts)
        runs.append(("inverser Vorfilter", _sim_kreis(tfs, c, dts, Tsim, wre, z0, None), (tg2, yre)))
    L.append(f"  c) Fuehrungssprung w = 0 -> {fmt(w_soll)}:   Ueberschwingen   Anregelzeit 90 %   "
             "Ausregelzeit 2 %   max |Stellgroesse|")
    for lab, RR, _ in runs:
        mm = resp_metrics(RR[:, 0], RR[:, 4], w_soll) or {}
        L.append(f"     {lab:<20}{fmt(100 * mm.get('os', 0), 3) + ' %':>12}"
                 f"{(fmt(mm['t90'], 4) + ' s') if mm.get('t90') else '-':>19}"
                 f"{(fmt(mm['ts'], 4) + ' s') if mm.get('ts') else '-':>19}"
                 f"{fmt(float(np.max(np.abs(RR[:, 2]))), 4):>19}")
    L.append("  Merke: Der Vorfilter aendert weder Stabilitaet noch Stoerverhalten - nur, was der Regler als")
    L.append("  Sollwert sieht. PT1 = sanfter, kleinere Stellgroesse; invers = schneller, Stellgroesse groesser.")
    L.append("  Vorsteuerung (Kap. 6) greift dagegen an der STELLGROESSE an: y_VS = F_VS·W.  Beides kombinierbar.")
    vf["runs"] = runs
    vf["w"] = w_soll
    vf["mode"] = vf_mode
    return L, vf


def plot_rechner_vf(res, plt):
    vf = res.get("vf")
    if not vf or not vf.get("runs"):
        return None
    fig, axs = plt.subplots(2, 1, figsize=(11, 7), sharex=True, gridspec_kw={"height_ratios": [1.6, 1]})
    fig.patch.set_facecolor(C_SURF)
    cols = [C_MUTED, C_AQUA, C_ORANGE]
    ax = axs[0]
    R0 = vf["runs"][0][1]
    ax.plot(R0[:, 0], R0[:, 1], color=C_TEXT2, lw=1.1, ls="--", label="Sollwert w")
    for (lab, RR, wv), col in zip(vf["runs"], cols):
        ax.plot(RR[:, 0], RR[:, 4], color=col, lw=2.2, label=f"x  {lab}")
        if wv is not None:
            ax.plot(wv[0], wv[1], color=col, lw=1.1, ls=":", label=f"w_VF  {lab}")
    style_ax(ax, f"Vorfilter (Kap. 8): Fuehrungssprung   ω_c = {fmt(vf['wc'], 3)} 1/s,  T_VF = {fmt(vf['T_vf'], 3)} s"
             + (f",  Tp = {fmt(vf['Tp'], 3)} s" if vf.get("Tp") else ""))
    xs = np.concatenate([RR[:, 4] for _, RR, _ in vf["runs"]] + [R0[:, 1]])
    lo_, hi_ = float(np.min(xs)), float(np.max(xs))
    sp = max(hi_ - lo_, 1e-9)
    ax.set_ylim(lo_ - 0.08 * sp, hi_ + 0.12 * sp)
    wmax = max((float(np.max(wv[1])) for _, _, wv in vf["runs"] if wv is not None), default=0.0)
    if wmax > hi_ + 0.12 * sp:
        ax.text(0.01, 0.97, f"w_VF des inversen Vorfilters springt kurz bis {fmt(wmax, 3)} (abgeschnitten)",
                transform=ax.transAxes, fontsize=8, va="top", color=C_TEXT2)
    ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, ncol=2, loc="lower right")
    a2 = axs[1]
    us = []
    for (lab, RR, _), col in zip(vf["runs"], cols):
        a2.plot(RR[:, 0], RR[:, 2], color=col, lw=1.6, label=f"Stellgroesse  {lab}")
        us.append(RR[:, 2])
    u = np.concatenate(us)
    q = np.percentile(np.abs(u), 98)
    if np.max(np.abs(u)) > 4 * q > 0:
        a2.set_ylim(min(-0.1 * q, 1.3 * np.min(np.clip(u, -1.3 * q, None))), 1.3 * q)
        a2.text(0.01, 0.95, f"Spitze bis {fmt(np.max(u), 3)} abgeschnitten", transform=a2.transAxes,
                fontsize=8, va="top", color=C_TEXT2)
    style_ax(a2, "Stellgroesse y")
    a2.set_xlabel("Zeit [s]", color=C_TEXT2, fontsize=9)
    a2.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2)
    fig.tight_layout()
    return fig


def plot_rechner_vs(res, plt):
    vr = res.get("vruns")
    if not vr:
        return None
    fig, axs = plt.subplots(2, 1, figsize=(11, 7), sharex=True, gridspec_kw={"height_ratios": [1.6, 1]})
    fig.patch.set_facecolor(C_SURF)
    cols = [C_MUTED, C_AQUA, C_ORANGE]
    ax = axs[0]
    ax.plot(vr[0][1][:, 0], vr[0][1][:, 1], color=C_TEXT2, lw=1.2, ls="--", label="Sollwert w")
    for (lab, RR), col in zip(vr, cols):
        ax.plot(RR[:, 0], RR[:, 4], color=col, lw=2, label=f"x  {lab}")
    style_ax(ax, "f) / g) Vorsteuerung: Fuehrungssprung ohne / statisch / dynamisch")
    ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="lower right")
    ax = axs[1]
    for (lab, RR), col in zip(vr, cols):
        ax.plot(RR[:, 0], RR[:, 2], color=col, lw=1.5, label=f"Stellgroesse u  {lab}")
    if len(vr) > 1:
        ax.plot(vr[-1][1][:, 0], vr[-1][1][:, 6], color=C_BLUE, lw=1.2, ls="--", label="Anteil y_VS")
    alle = np.concatenate([RR[:, 2] for _, RR in vr])
    lo, hi = np.percentile(alle, 0.5), np.percentile(alle, 99.5)
    ref = max(abs(vr[0][1][:, 2]).max(), 1e-12)
    if np.max(np.abs(alle)) > 4 * ref:
        rnd = max(hi - lo, ref)
        ax.set_ylim(lo - 0.3 * rnd, hi + 0.3 * rnd)
        ax.text(0.01, 0.95, f"Spitze bis {fmt(float(alle.max()), 3)} / {fmt(float(alle.min()), 3)} abgeschnitten",
                transform=ax.transAxes, fontsize=8, color=C_TEXT2, va="top")
    style_ax(ax, "Stellgroesse: Reglerausgang + y_VS")
    ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="upper right")
    ax.set_xlabel("Zeit [s]", color=C_TEXT2, fontsize=9)
    fig.tight_layout()
    return fig


def plot_rechner_regler(res, plt):
    runs = res["runs"]
    fig, axs = plt.subplots(2, 1, figsize=(11, 7), sharex=True, gridspec_kw={"height_ratios": [1.6, 1]})
    fig.patch.set_facecolor(C_SURF)
    cols = [C_MUTED, C_AQUA, C_ORANGE]
    if len(runs) == 1:
        cols = [C_BLUE]
    ax = axs[0]
    R0 = runs[0][1]
    ax.plot(R0[:, 0], R0[:, 1], color=C_TEXT2, lw=1.2, ls="--", label="Sollwert w")
    for (lab, RR), col in zip(runs, cols):
        ax.plot(RR[:, 0], RR[:, 4], color=col, lw=2, label=f"x  {lab}")
    if res.get("auswahl"):
        lab_s, Rs = res["auswahl"]
        ax.plot(Rs[:, 0], Rs[:, 4], color=C_BLUE, lw=2.6, label=f"x  Auswahl: {lab_s}", zorder=5)
    if res.get("t_z") is not None:
        ax.axvline(res["t_z"], color=C_YELLOW, lw=1, ls=":")
    c = res["c"]
    style_ax(ax, f"Regelgroesse x   (Regler: K_PR = {fmt(c.Kp, 4)}"
                 + (f", T_i = {fmt(c.Tn, 4)} s" if c.Tn else "") + (f", T_d = {fmt(c.Tv, 4)} s" if c.Tv else "") + ")")
    ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="best")
    ax = axs[1]
    for (lab, RR), col in zip(runs, cols):
        ax.plot(RR[:, 0], RR[:, 2], color=col, lw=1.5, label=f"Stellgroesse u  {lab}")
    if res.get("auswahl"):
        ax.plot(res["auswahl"][1][:, 0], res["auswahl"][1][:, 2], color=C_BLUE, lw=2.2,
                label=f"Stellgroesse u  Auswahl: {res['auswahl'][0]}", zorder=5)
    if res.get("t_z") is not None:
        ax.plot(R0[:, 0], R0[:, 3], color=C_YELLOW, lw=1.3, label="Stoerung z")
    alle = np.concatenate([RR[:, 2] for _, RR in runs] + ([res["auswahl"][1][:, 2]] if res.get("auswahl") else []))
    ref = max(float(np.max(np.abs(runs[0][1][:, 2]))), 1e-12)
    if float(np.max(np.abs(alle))) > 4 * ref:
        lo_, hi_ = np.percentile(alle, 0.5), np.percentile(alle, 99.5)
        rnd = max(hi_ - lo_, ref)
        ax.set_ylim(lo_ - 0.3 * rnd, hi_ + 0.3 * rnd)
        ax.text(0.01, 0.04, f"Spitze bis {fmt(float(alle.max()), 3)} / {fmt(float(alle.min()), 3)} abgeschnitten",
                transform=ax.transAxes, fontsize=8, color=C_TEXT2, va="bottom")
    style_ax(ax, "Stellgroesse y = Reglerausgang" + (" + y_VS" if (res.get("komp") or {}).get("vs", "aus") != "aus"
                                                     and res.get("auswahl") else "")
             + (" - y_SGA" if res.get("t_z") is not None else ""))
    ax.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="upper right")
    ax.set_xlabel("Zeit [s]", color=C_TEXT2, fontsize=9)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------- Rechner: Bode Regelkreis
def _fr(num, den, Tt, w):
    s_ = 1j * np.asarray(w, float)
    return np.polyval(num, s_) / np.polyval(den, s_) * np.exp(-s_ * Tt)


def rechner_bode(R, c):
    """Frequenzgang Strecke G, offener Kreis G0 = G_R*G, geschlossener Kreis G_w = G0/(1+G0)."""
    nc, dc = ctrl_tf(c)
    ecken = []
    for p in (list(np.roots(_trim(R.den))) if len(_trim(R.den)) > 1 else []) + \
             (list(np.roots(_trim(R.num))) if len(_trim(R.num)) > 1 else []):
        if abs(p) > 1e-12:
            ecken.append(abs(p))
    if c.Tn:
        ecken.append(1 / c.Tn)
    if c.Tv:
        ecken.append(1 / c.Tv)
    if R.Tt > 1e-12:
        ecken.append(1 / R.Tt)
    ecken = ecken or [1.0]
    # grosse Kreisverstaerkung -> Durchtritt weit rechts: Bereich entsprechend erweitern
    try:
        k0 = abs(c.Kp * tf_gain(R.num, R.den)) if abs(_trim(R.den)[-1]) > 1e-12 else abs(c.Kp)
    except Exception:
        k0 = 1.0
    extra = math.log10(max(1.0, k0)) if np.isfinite(k0) else 0.0
    ws = np.logspace(math.log10(min(ecken)) - 2, math.log10(max(ecken)) + 2 + extra, 4000)
    G = _fr(R.num, R.den, R.Tt, ws)
    C = _fr(nc, dc, 0.0, ws)
    L0 = C * G
    T = L0 / (1 + L0)
    m = margins(ws, L0)
    Lz = ["", "FREQUENZGANG REGELKREIS  (G0 = G_R · G offen,  G_w = G0/(1+G0) geschlossen)"]
    if m["wc"]:
        Lz.append(f"  Durchtrittsfrequenz   ω_D = {fmt(m['wc'], 4)} 1/s   (|G0| = 1 = 0 dB)")
        Lz.append(f"  Phasenreserve         φ_R = {fmt(m['pm'], 3)}°   -> {pm_rating(m['pm'])}")
    else:
        Lz.append("  |G0| schneidet 0 dB nicht -> keine Durchtrittsfrequenz")
    if m["wpi"]:
        Lz.append(f"  Phasenschnitt (−180°) ω_π = {fmt(m['wpi'], 4)} 1/s   Amplitudenreserve A_R = {fmt(m['gm'], 3)} dB")
    else:
        Lz.append("  Phase erreicht −180° nicht -> Amplitudenreserve unendlich")
    if m.get("wb"):
        Lz.append(f"  Bandbreite (−3 dB, geschlossen) ω_B = {fmt(m['wb'], 4)} 1/s")
    Lz.append(f"  Resonanzüberhöhung geschlossen = {fmt(m['Mr'], 3)} dB")
    Lz.append("  Faustregeln: φ_R 45 … 65° gut, < 30° stark schwingend, < 0° instabil; A_R > 6 dB")
    return {"ws": ws, "G": G, "L": L0, "T": T, "m": m, "text": Lz, "R": R, "c": c}


def fr_punkt(bd, w):
    """Betrag/Phase von G, G0, G_w bei einer Frequenz w."""
    R, c = bd["R"], bd["c"]
    nc, dc = ctrl_tf(c)
    G = _fr(R.num, R.den, R.Tt, [w])[0]
    L0 = _fr(nc, dc, 0.0, [w])[0] * G
    T = L0 / (1 + L0)
    out = []
    for nm, v in (("Strecke G", G), ("offen G0", L0), ("geschl. G_w", T)):
        # Phase stetig (wie im Diagramm) aus dem Raster interpolieren
        arr = {"Strecke G": bd["G"], "offen G0": bd["L"], "geschl. G_w": bd["T"]}[nm]
        ph = np.degrees(np.unwrap(np.angle(arr)))
        phw = float(np.interp(math.log10(w), np.log10(bd["ws"]), ph))
        # auf den exakten Wert der Stelle w korrigieren (gleicher Zweig)
        exakt = math.degrees(np.angle(v))
        phw = exakt + 360 * round((phw - exakt) / 360)
        out.append((nm, abs(v), 20 * math.log10(max(abs(v), 1e-300)), phw))
    return out


def plot_rechner_bode(bd, plt):
    ws, G, L0, T, m = bd["ws"], bd["G"], bd["L"], bd["T"], bd["m"]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 7.2), sharex=True)
    fig.patch.set_facecolor(C_SURF)
    for arr, col, lab in ((G, C_MUTED, "Strecke G"), (L0, C_BLUE, "offener Kreis G0 = G_R·G"),
                          (T, C_ORANGE, "geschlossener Kreis G_w")):
        a1.semilogx(ws, 20 * np.log10(np.maximum(np.abs(arr), 1e-300)), color=col, lw=2, label=lab)
        a2.semilogx(ws, np.degrees(np.unwrap(np.angle(arr))), color=col, lw=2, label=lab)
    a1.axhline(0, color=C_TEXT2, lw=1, ls="--")
    a2.axhline(-180, color=C_TEXT2, lw=1, ls="--")
    lo = float(np.percentile(20 * np.log10(np.maximum(np.abs(L0), 1e-300)), 2))
    a1.set_ylim(max(lo, -120), None)
    if m["wc"]:
        for a in (a1, a2):
            a.axvline(m["wc"], color=C_BLUE, lw=1, ls=":")
        phc = -180 + m["pm"]
        a2.annotate("", xy=(m["wc"], -180), xytext=(m["wc"], phc),
                    arrowprops=dict(arrowstyle="<->", color=C_AQUA, lw=1.8))
        a2.text(m["wc"] * 1.12, (phc - 180) / 2, f"φ_R = {fmt(m['pm'], 3)}°", color=C_AQUA, fontsize=9,
                fontweight="bold", va="center")
        a1.text(m["wc"] * 1.12, 3, f"ω_D = {fmt(m['wc'], 3)} 1/s", color=C_BLUE, fontsize=9, va="bottom")
    if m["wpi"]:
        a1.annotate("", xy=(m["wpi"], 0), xytext=(m["wpi"], -m["gm"]),
                    arrowprops=dict(arrowstyle="<->", color=C_YELLOW, lw=1.8))
        a1.text(m["wpi"] * 1.12, -m["gm"] / 2, f"A_R = {fmt(m['gm'], 3)} dB", color=C_YELLOW, fontsize=9,
                fontweight="bold", va="center")
    phmin = float(np.degrees(np.unwrap(np.angle(L0))).min())
    a2.set_ylim(max(phmin - 10, -540), 30)
    style_ax(a1, "Betrag [dB]")
    style_ax(a2, "Phase [°]")
    a1.legend(fontsize=8, frameon=False, labelcolor=C_TEXT2, loc="lower left")
    a2.set_xlabel("ω [1/s]", color=C_TEXT2, fontsize=9)
    c = bd["c"]
    fig.suptitle(f"Bode Regelkreis  (Regler K_PR = {fmt(c.Kp, 4)}" + (f", T_i = {fmt(c.Tn, 4)} s" if c.Tn else "")
                 + (f", T_d = {fmt(c.Tv, 4)} s" if c.Tv else "") + ")", x=0.01, ha="left",
                 fontsize=11, fontweight="bold", color=C_TEXT)
    fig.tight_layout()
    return fig


# ---------------------------------------------------------------- Datei -> Rechner uebernehmen
def _zahlstr(x):
    return f"{float(x):.6g}"


def _tf_zu_gliedern(num, den, Tt, name):
    """Uebertragungsfunktion -> Rechner-Glieder (moeglichst lesbare Typen) + Totzeit-Glied."""
    n, d = _trim(np.asarray(num, float)), _trim(np.asarray(den, float))
    n, d = tf_norm(n, d)
    n, d = _trim(np.asarray(n, float)), _trim(np.asarray(d, float))
    out = []
    ps = np.roots(d) if len(d) > 1 else np.array([])
    reell = all(abs(np.imag(p)) < 1e-9 and np.real(p) < -1e-12 for p in ps)
    if len(n) == 1 and reell and abs(d[-1]) > 1e-15:
        K = n[0] / d[-1]
        T = sorted([-1.0 / np.real(p) for p in ps], reverse=True)
        if len(T) == 0:
            out.append({"name": name, "typ": "P", "params": {"K": _zahlstr(K)}})
        elif len(T) == 1:
            out.append({"name": name, "typ": "PT1", "params": {"K": _zahlstr(K), "T": _zahlstr(T[0])}})
        elif len(T) == 2:
            out.append({"name": name, "typ": "PT1T2",
                        "params": {"K": _zahlstr(K), "T1": _zahlstr(T[0]), "T2": _zahlstr(T[1])}})
        elif max(T) - min(T) < 1e-6 * max(T):
            out.append({"name": name, "typ": "PTN",
                        "params": {"K": _zahlstr(K), "T": _zahlstr(T[0]), "N": str(len(T))}})
    if not out:
        out.append({"name": name, "typ": "UFKT",
                    "params": {"B": " ".join(_zahlstr(v) for v in n[::-1]),
                               "A": " ".join(_zahlstr(v) for v in d[::-1])}})
    if Tt and Tt > 1e-12:
        out.append({"name": f"{name}_Tt", "typ": "TT", "params": {"K": "1", "TT": _zahlstr(Tt)}})
    return out


def _ist_eins(G):
    if G is None:
        return False
    n, d = _trim(np.asarray(G[0], float)), _trim(np.asarray(G[1], float))
    return len(n) == 1 and len(d) == 1 and abs(n[0] / d[0] - 1) < 1e-9 and abs(G[2]) < 1e-12


def rechner_import(P, rep, modus="exakt"):
    """Ausgewertete Strecke -> Vorgaben fuer den Rechner.
    modus: 'exakt' (Bloecke, RS1 -> RS2) oder 'ersatz' (identifizierte Ersatzstrecke des Hauptreglers)."""
    casc, ii, oo = rep["casc"], rep["ii"], rep["oo"]
    notes = []
    gl = []
    ort = "keine"
    k_innen = None
    if modus == "ersatz":
        if not casc or rep.get("ersatz") is None:
            raise ToolError("Ersatzstrecke gibt es nur bei einer Kaskade")
        num, den, Tt = rep["ersatz"].tf()
        gl = _tf_zu_gliedern(num, den, Tt, "RS_Ersatz")
        notes.append(f"Ersatzstrecke fuer den Hauptregler (innerer Kreis mit Hilfsregler geschlossen), "
                     f"identifiziert: {rep['ersatz'].model_str() if hasattr(rep['ersatz'], 'model_str') else ''}".rstrip(": "))
        notes.append("Der Hilfsregler steckt schon in diesem Modell - der Rechner legt jetzt den HAUPTregler aus.")
        art = "reihe"
    else:
        # Strecke an den Messstellen aufteilen: Ausgaenge 0..oo der Reihe nach (RS1, RS2, ...)
        # Reihenfolge der Messstellen entlang der Strecke: bei Kaskade innen -> aussen (Index egal)
        kette = [ii, oo] if (casc and ii is not None and ii != oo) else list(range(oo + 1))
        Gy = [exact_tf(P, j, 0) for j in kette]
        stufen = None
        if all(g is not None for g in Gy) and len(kette) >= 2:
            stufen = [Gy[0]]
            for j in range(1, len(kette)):
                try:
                    st_ = tf_divide(Gy[j], Gy[j - 1])
                except Exception:
                    stufen = None
                    break
                n_, d_ = _trim(np.asarray(st_[0], float)), _trim(np.asarray(st_[1], float))
                if len(n_) > len(d_) or st_[2] < -1e-9:
                    stufen = None
                    break
                stufen.append(st_)
        grenzen = []                      # Index des ersten Glieds jeder Stufe (0-basiert)
        if stufen:
            for k, st_ in enumerate(stufen):
                grenzen.append(len(gl))
                gl += _tf_zu_gliedern(*st_, f"RS{k + 1}")
            notes.append("   ".join(f"RS{k + 1} = {P.in_names[0] if k == 0 else P.out_names[kette[k - 1]]} -> {P.out_names[kette[k]]}"
                                   for k in range(len(stufen))))
            if casc and ii in kette and len(grenzen) > kette.index(ii) + 1:
                k_innen = grenzen[kette.index(ii) + 1]
        elif Gy[-1] is not None:
            gl = _tf_zu_gliedern(*Gy[-1], "RS")
            grenzen = [0]
            stufen = [Gy[-1]]
            notes.append(f"RS = {P.in_names[0]} -> {P.out_names[oo]}")
        else:
            I = rep["ids"][oo]
            gl = _tf_zu_gliedern(*I.tf(), "RS_Modell")
            notes.append("Strecke nicht rein vorwaerts aus Bloecken berechenbar (Rueckfuehrung/Nichtlinearitaet) "
                         "-> identifiziertes Ersatzmodell uebernommen")
        art = "reihe"
        # Stoerangriff: an welcher Stufengrenze wirkt z mit Faktor 1?
        kz = rep.get("zidx")
        if kz is not None and P.n_in > kz and stufen and Gy[-1] is not None:
            Gz_o = exact_tf(P, oo, kz)
            if _ist_eins(Gz_o):
                ort = "am Ausgang"
            elif Gz_o is not None:
                for k in range(len(stufen)):
                    try:
                        rest = Gy[-1] if k == 0 else tf_divide(Gy[-1], Gy[k - 1])
                        if _ist_eins(tf_divide(Gz_o, rest)):
                            ort = "am Eingang" if k == 0 else f"vor G{grenzen[k] + 1}"
                            break
                    except Exception:
                        pass
        if kz is not None and P.n_in > kz:
            if ort != "keine":
                notes.append(f"Stoergroesse '{P.in_names[kz]}' greift {ort} ein")
            else:
                notes.append(f"Stoergroesse '{P.in_names[kz]}': Eingriffsort nicht eindeutig -> bitte selbst waehlen")
        notes.append("Nicht uebernommen: Begrenzer und Offsets/Konstanten (Rechner ist linear, "
                     "gilt um den Arbeitspunkt)")
    dist = rep.get("dist")

    def rund(x):
        return None if x is None else float(f"{float(x):.4g}")
    return {"glieder": gl, "art": art, "stoerort": ort, "w": rund(rep.get("w")), "k_innen": k_innen,
            "dz": rund(dist[1]) if dist else None, "t_z": rund(dist[0]) if dist else None, "notes": notes,
            "casc": casc}


# ---------------------------------------------------------------- Rechner: Kaskade
def _sim_kaskade(tfs, k, Ri, Ro, dt, T, w, zf, kz, sga=None, sga_at="u", vs=None):
    """Kaskade im Zeitbereich (Totzeiten erlaubt).
    tfs[:k] = innerer Teil (bis zur Hilfsregelgroesse x_i), tfs[k:] = aeusserer Teil.
    kz: Stoerung VOR Glied kz (0-basiert); kz == k wirkt noch auf x_i (Messung nach der Summe).
    Ro = None -> aeusserer Kreis offen, w ist direkt der Sollwert w_h des Hilfsreglers.
    -> Spalten t, w, u, z, x, y_SGA, y_VS, w_h, x_i"""
    innen = _Kette(tfs[:k], dt)
    aussen = _Kette(tfs[k:], dt)
    ri = Ri.copy()
    ri.reset(0.0)
    ro = Ro.copy() if Ro is not None else None
    if ro is not None:
        ro.reset(0.0)
    sb = copy.deepcopy(sga) if sga is not None else None
    vb = copy.deepcopy(vs) if vs is not None else None
    n = int(T / dt) + 1
    R = np.empty((n, 9))
    x = xi = 0.0
    for j in range(n):
        t = j * dt
        zt = zf(t)
        us = uv = 0.0
        if sb is not None:
            sb.compute(t, [zt])
            us = sb.out[0]
            sb.update(t, [zt], dt)
        wt = w(t)
        if vb is not None:
            vb.compute(t, [wt])
            uv = vb.out[0]
            vb.update(t, [wt], dt)
        if ro is not None:
            ro.bias = uv - (us if sga_at == "w" else 0.0)
            eo = wt - x
            wh, _ = ro.eval(eo, dt)
            ro.commit(eo, dt)
        else:
            wh = wt
        ri.bias = -(us if sga_at == "u" else 0.0)
        ei = wh - xi
        u, _ = ri.eval(ei, dt)
        ri.commit(ei, dt)
        kzi = kz if (kz is not None and kz < k) else None
        xi = innen.schritt(t, u, zt, kzi) if k > 0 else u
        if kz is not None and kz == k:
            xi += zt
        kza = (kz - k) if (kz is not None and kz > k) else None
        x = aussen.schritt(t, xi, zt, kza) if len(tfs) > k else xi
        R[j] = (t, wt, u, zt, x, us, uv, wh, xi)
    return R


def _produkt(tfs):
    P_ = TF([1.0], [1.0])
    for g in tfs:
        P_ = P_ * g
    return P_.simplify()


def _chr_tabelle(K, Tu, Tg, gew):
    L = ["  Verfahren                         Typ     K_PR        T_i [s]     T_d [s]",
         "  " + "-" * 70]
    for g_ in ("fuehr", "stoer"):
        for o_ in (0, 20):
            for ty in ("PI", "PID"):
                f, tn, tv = CHR[(g_, o_)][ty]
                kp = f * Tg / (K * Tu)
                ti = tn[1] * (Tu if tn[0] == "Tu" else Tg)
                td = tv * Tu if tv else None
                nm = f"CHR {'Fuehrung' if g_ == 'fuehr' else 'Stoerung'} {'20 %' if o_ else 'aperiod.'}"
                mark = "►" if (g_, o_, ty) == gew else " "
                L.append(f" {mark}{nm:<33}{ty:<8}{fmt(kp, 4):<12}{fmt(ti, 4):<12}{fmt(td, 4) if td else '-'}")
    return L


def rechner_kaskade(G_list, k, typ="PI", goal="fuehr", os20=False, typ_i="PI", goal_i="stoer", os20_i=False,
                    w_soll=1.0, dz=1.0, t_z=None, kz=None, tp_faktor=10.0, tp=None,
                    vs_mode="aus", sga_mode="aus"):
    """Kaskade: Hilfsregler auf G1..Gk, Hauptregler auf die Ersatzstrecke (innen geschlossen * Rest)."""
    WARN.clear()
    n = len(G_list)
    if not 1 <= k < n:
        raise ToolError("Kaskade: die Messstelle innen muss zwischen zwei Gliedern liegen "
                        "(innerer Teil mindestens 1 Glied, aeusserer Teil mindestens 1 Glied).")

    def nm(i):
        lb = getattr(G_list[i - 1], "label", "") if 0 < i <= n else ""
        return f"G{i}" + (f" ({lb})" if lb else "")
    Gi, Ga, Gg = _produkt(G_list[:k]), _produkt(G_list[k:]), _produkt(G_list)
    L = ["=" * 72, "KASKADENREGELUNG", "=" * 72]
    L.append(f"Innerer Teil  (bis Hilfsregelgroesse x_i): {' · '.join(nm(i) for i in range(1, k + 1))}")
    L.append(f"   = {tf_str(Gi.num, Gi.den, Gi.Tt)}")
    L.append(f"Aeusserer Teil (x_i -> x):                  {' · '.join(nm(i) for i in range(k + 1, n + 1))}")
    L.append(f"   = {tf_str(Ga.num, Ga.den, Ga.Tt)}")
    # --- 1) Hilfsregler
    _, _, Ii = rechner_sprung(Gi)
    if Ii is None:
        raise ToolError("Innerer Teil: kein Regler nach CHR moeglich (ohne Ausgleich / instabil).")
    ci = design(Ii, typ_i, goal_i, os20_i)
    L += ["", "1) HILFSREGLER RE_h  (innerer Kreis)",
          f"  Strecke innen: K_S = {fmt(Ii.K, 5)}   Tu = {fmt(Ii.Tu, 4)} s   Tg = {fmt(Ii.Tg, 4)} s   "
          f"Tg/Tu = {fmt(Ii.Tg / Ii.Tu if Ii.Tu > 1e-12 else math.inf, 3)}"]
    if Ii.Tu > 1e-12:
        L += _chr_tabelle(Ii.K, Ii.Tu, Ii.Tg, (goal_i, 20 if os20_i else 0, typ_i))
    L.append(f"  -> {ci.method}")
    L.append(f"  BORIS PID-Block RE_h:  K_PR = {fmt(ci.Kp, 5)}   T_i (Tn) = {fmt(ci.Tn, 5) if ci.Tn else '-'} s"
             f"   T_d (Tv) = {fmt(ci.Tv, 5) if ci.Tv else '- (D aus)'}" + (" s" if ci.Tv else ""))
    # --- Zeitschritt
    tcs = []
    for g in G_list:
        tc_, _ = tf_timeconst(g.den)
        tcs += tc_
    nn_, dd_ = _trim(Gg.num)[::-1], _trim(Gg.den)[::-1]
    Tsum = (dd_[1] / dd_[0] if len(dd_) > 1 else 0.0) - (nn_[1] / nn_[0] if len(nn_) > 1 and nn_[0] else 0.0) + Gg.Tt
    Tmin = min(tcs) if tcs else max(Tsum, 1e-3) / 10
    # --- 2) Ersatzstrecke: innen geschlossen, aussen offen, Sprung auf w_h
    Te = max(12 * Tsum, 1e-3)
    dt = max(min(Tmin / 40, Te / 3000), Te / 40000)
    t0 = 0.02 * Te
    Re = _sim_kaskade(G_list, k, ci, None, dt, Te, lambda t_: 1.0 if t_ >= t0 else 0.0,
                      lambda t_: 0.0, None)
    Ie = identify_step(Re[:, 0], Re[:, 4], t0, 1.0, "Ersatzstrecke")
    Ie.Tsum = getattr(Ie, "Tsum", None) or Tsum
    # innerer Kreis allein (Schnelligkeit)
    Rin = Re[:, 8]
    L += ["", "2) ERSATZSTRECKE fuer den Hauptregler  (innerer Kreis geschlossen · aeusserer Teil)",
          f"  K_S = {fmt(Ie.K, 5)}   Tu = {fmt(Ie.Tu, 4)} s   Tg = {fmt(Ie.Tg, 4)} s   "
          f"Tg/Tu = {fmt(Ie.Tg / Ie.Tu if Ie.Tu > 1e-12 else math.inf, 3)}",
          f"  Modell: {Ie.model_str()}"]
    try:
        Ii_cl = identify_step(Re[:, 0], Rin, t0, 1.0, "innen geschlossen")
        Ts_i = Ii_cl.Tu + Ii_cl.Tg
        Ts_e = Ie.Tu + Ie.Tg
        fakt = Ts_e / Ts_i if Ts_i > 0 else math.inf
        L.append(f"  innerer Kreis geschlossen: Tu+Tg = {fmt(Ts_i, 4)} s  ->  {fmt(fakt, 3)}x schneller als die "
                 f"Ersatzstrecke  (Faustregel: >= 3, sonst bringt die Kaskade wenig)")
    except Exception:
        pass
    # --- 3) Hauptregler
    co = design(Ie, typ, goal, os20)
    L += ["", "3) HAUPTREGLER RE_m  (aeusserer Kreis, auf die Ersatzstrecke)"]
    if Ie.Tu > 1e-12:
        L += _chr_tabelle(Ie.K, Ie.Tu, Ie.Tg, (goal, 20 if os20 else 0, typ))
    L.append(f"  -> {co.method}")
    L.append(f"  BORIS PID-Block RE_m:  K_PR = {fmt(co.Kp, 5)}   T_i (Tn) = {fmt(co.Tn, 5) if co.Tn else '-'} s"
             f"   T_d (Tv) = {fmt(co.Tv, 5) if co.Tv else '- (D aus)'}" + (" s" if co.Tv else ""))
    # --- 4) Vergleich mit einschleifig
    _, _, Ig = rechner_sprung(Gg)
    cg = design(Ig, typ, goal, os20) if Ig is not None else None
    if t_z is None:
        t_z = float(f"{max(4 * Tsum, 1e-3):.2g}")
    T = t_z + max(t_z, 10 * Tsum) if kz is not None else max(8 * Tsum, 2 * t_z)
    dt = max(min(Tmin / 40, T / 3000), T / 40000)
    wf = (lambda t_: w_soll)
    zf = (lambda t_: dz if (kz is not None and t_ >= t_z) else 0.0)
    Rk = _sim_kaskade(G_list, k, ci, co, dt, T, wf, zf, kz)
    runs = []
    if cg is not None:
        Rs = _sim_kreis(G_list, cg, dt, T, wf, zf, kz)
        runs.append(("einschleifig", Rs))
    runs.append(("Kaskade", Rk))
    res = {"runs": runs, "w": w_soll, "t_z": t_z if kz is not None else None, "dz": dz, "c": co,
           "kz": kz, "kas": {"k": k, "ci": ci, "co": co, "cg": cg, "Ie": Ie}}
    L += ["", f"4) TEST  w = 0 -> {fmt(w_soll)} bei 0 s" + (f",  z = {fmt(dz)} bei {fmt(t_z)} s" if kz is not None else ""),
          f"     {'':<16}{'Ueberschw.':>11}{'Anregelz. 90 %':>16}{'Ausregelz. 2 %':>16}"
          + (f"{'Stoer: max. Abw.':>18}{'Ausregelz.':>12}" if kz is not None else "")]
    band = None
    if kz is not None:
        e_ref = runs[0][1][runs[0][1][:, 0] >= t_z, 4] - w_soll
        band = max(0.02 * float(np.max(np.abs(e_ref))), 1e-12)
    for lab, RR in runs:
        msk = RR[:, 0] < (t_z if kz is not None else T + 1)
        mm = resp_metrics(RR[msk, 0], RR[msk, 4], w_soll) or {}
        z_txt = ""
        if kz is not None:
            md = _dist_metrics(RR[:, 0], RR[:, 4], w_soll, band, t_z)
            z_txt = f"{fmt(md['max'], 4):>18}{(fmt(md['ts'], 4) + ' s') if md['ts'] is not None else '-':>12}"
        L.append(f"     {lab:<16}{fmt(100 * mm.get('os', 0), 3) + ' %':>11}"
                 f"{(fmt(mm['t90'], 4) + ' s') if mm.get('t90') else '-':>16}"
                 f"{(fmt(mm['ts'], 4) + ' s') if mm.get('ts') else '-':>16}" + z_txt)
    if cg is not None:
        L.append(f"     (einschleifig = ein {typ}-Regler ueber die ganze Strecke: K_PR = {fmt(cg.Kp, 4)}"
                 + (f", T_i = {fmt(cg.Tn, 4)} s" if cg.Tn else "") + ")")

    class _A:
        pass
    a = _A()
    a.tp, a.tp_faktor = tp, tp_faktor
    # --- 5) Stoergroessenaufschaltung in der Kaskade
    sga_blk_info = None
    if kz is not None:
        if kz <= k:
            at = "u"
            Fr1 = _produkt(G_list[:kz]) if kz > 0 else TF([1.0], [1.0])
            wo = "auf die Stellgroesse (Ausgang RE_h)"
            vor = " · ".join(nm(i) for i in range(1, kz + 1)) or "-"
        else:
            at = "w"
            Fr1 = _produkt(G_list[k:kz])
            wo = "auf den Sollwert des Hilfsreglers (Ausgang RE_m), innerer Kreis ~1"
            vor = " · ".join(nm(i) for i in range(k + 1, kz + 1)) or "-"
        d = design_sga((np.array([1.0]), np.array([1.0]), 0.0), (Fr1.num, Fr1.den, Fr1.Tt), a)
        res["sga"] = d
        res["sga_at"] = at
        L += ["", "5) STOERGROESSENAUFSCHALTUNG in der Kaskade",
              f"  z greift vor {nm(kz + 1) if kz < n else 'dem Ausgang'} ein -> Aufschaltung {wo}",
              f"  F_RS1 = ({vor}) = {tf_str(Fr1.num, Fr1.den, Fr1.Tt)}",
              f"  a) statisch:  F_SGA = {fmt(d['K'], 5)}"]
        if d["dyn"] is not None:
            nv, dv = d["dyn"]
            L.append(f"  b) dynamisch: F_SGA = {tf_str(nv, dv)}"
                     + (f"   (Tp = {fmt(d['Tp'], 4)} s)" if d.get("Tp") else ""))
            L.append(f"     BORIS:  Zaehlergrad {len(_trim(nv)) - 1}: {coeff_str(nv, 'b')}")
            L.append(f"             Nennergrad  {len(_trim(dv)) - 1}: {coeff_str(dv, 'a')}")
        if d["Tt_rs1"] > 1e-12:
            L.append(f"     ! Totzeit {fmt(d['Tt_rs1'], 4)} s in F_RS1 nicht kompensierbar -> weggelassen")
    # --- 6) Vorsteuerung in der Kaskade: auf w_h mit 1/F_aussen (innen ~1)
    try:
        ff = design_ff(Ga.num, Ga.den, Ga.Tt, a, "aussen")
        res["ff"] = ff
        L += ["", "6) VORSTEUERUNG in der Kaskade  (auf den Sollwert des Hilfsreglers, F_VS = 1/F_aussen)",
              f"  f) statisch:  F_VS = {fmt(1 / ff['K'], 5) if ff['static'] is not None else '-'}"]
        if ff["dyn"] is not None:
            nv, dv = ff["dyn"]
            L.append(f"  g) dynamisch: F_VS = {tf_str(nv, dv)}")
            L.append(f"     BORIS:  Zaehlergrad {len(_trim(nv)) - 1}: {coeff_str(nv, 'b')}")
            L.append(f"             Nennergrad  {len(_trim(dv)) - 1}: {coeff_str(dv, 'a')}")
        Tv = max(8 * Tsum, 1e-3)
        z0 = (lambda t_: 0.0)
        vruns = [("ohne VS", _sim_kaskade(G_list, k, ci, co, dt, Tv, wf, z0, None))]
        for kind, key in (("statisch", "static"), ("dynamisch", "dyn")):
            if ff[key] is None:
                continue
            blk = BLTI("VS", list(ff[key][0]), list(ff[key][1]), dt, "VS", avg=True)
            vruns.append((f"{kind}e VS", _sim_kaskade(G_list, k, ci, co, dt, Tv, wf, z0, None, vs=blk)))
        res["vruns"] = vruns
    except Exception as e:
        L.append(f"  (Vorsteuerung nicht berechenbar: {e})")
    # --- Auswahl (Schalter an)
    if kz is None:
        sga_mode = "aus"
    res["komp"] = {"vs": vs_mode, "sga": sga_mode}
    blk_vs = blk_sga = None
    teile = []
    for kurz, mode, quelle in (("VS", vs_mode, res.get("ff")), ("SGA", sga_mode, res.get("sga"))):
        if mode == "aus" or not quelle:
            continue
        key = "static" if mode == "statisch" else "dyn"
        if quelle.get(key) is None:
            continue
        b = BLTI(kurz, list(quelle[key][0]), list(quelle[key][1]), dt, kurz, avg=True)
        if kurz == "VS":
            blk_vs = b
        else:
            blk_sga = b
        teile.append(f"{kurz} {mode}")
    if blk_vs is not None or blk_sga is not None:
        lab = "Kaskade + " + " + ".join(teile)
        Rsel = _sim_kaskade(G_list, k, ci, co, dt, T, wf, zf, kz, blk_sga, res.get("sga_at", "u"), blk_vs)
        res["auswahl"] = (lab, Rsel)
        msk = Rsel[:, 0] < (t_z if kz is not None else T + 1)
        mm = resp_metrics(Rsel[msk, 0], Rsel[msk, 4], w_soll) or {}
        z_txt = ""
        if kz is not None:
            md = _dist_metrics(Rsel[:, 0], Rsel[:, 4], w_soll, band, t_z)
            z_txt = f"{fmt(md['max'], 4):>18}{(fmt(md['ts'], 4) + ' s') if md['ts'] is not None else '-':>12}"
        L += ["", "AUSGEWAEHLTE KOMPENSATION (Schalter 'an'):",
              f"     {lab[:28]:<28}{fmt(100 * mm.get('os', 0), 3) + ' %':>11}"
              f"{(fmt(mm['t90'], 4) + ' s') if mm.get('t90') else '-':>16}"
              f"{(fmt(mm['ts'], 4) + ' s') if mm.get('ts') else '-':>16}" + z_txt]
    # --- Bode aeusserer Kreis (auf der Ersatzstrecke)
    try:
        ne, de, tte = Ie.tf()
        bd = rechner_bode(TF(ne, de, tte), co)
        bd["text"][1] = "FREQUENZGANG AEUSSERER KREIS  (Ersatzstrecke · RE_m)"
        L += bd["text"]
        res["bode"] = bd
    except Exception as e:
        L.append(f"  (Frequenzgang nicht berechenbar: {e})")
    if WARN:
        L.append("")
        L += [f"  ! {w_}" for w_ in WARN]
    L.append("=" * 72)
    return L, res


# =================================================================== main ===
# =============================================================================
# DATEI-CHECK  (vor der Auswertung: was ist in der Datei, was kann schiefgehen?)
# =============================================================================
OK, GELB, ROT = "ok", "warn", "err"
AMPEL_TXT = {OK: "[ OK ]", GELB: "[ !! ]", ROT: "[FEHL]"}
_LINEAR_OK = {"PT1": "Verzögerung 1. Ordnung", "PT2": "Verzögerung 2. Ordnung", "PT1T2": "zwei PT1 in Reihe",
              "PTN": "n gleiche PT1", "TOTZEIT": "Totzeit", "P": "Verstärkung", "I": "Integrator",
              "ÜFKT": "s-Übertragungsfunktion", "UFKT": "s-Übertragungsfunktion",
              "VERGLEICHSGLIED": "Vergleicher (+/−)", "LABEL": "Verbindungsmarke",
              "CONST": "Konstante (Offset/Arbeitspunkt)", "ZEITVERLAUF": "Anzeige", "STATICPLOT": "Anzeige"}


def _rohwerte_ok(rb):
    """Sind die Parameterzeilen Zahlen? (globale/Export-Parameter stehen als Namen drin)"""
    for ln in rb.params[:4]:
        for tok in ln.split():
            if re.fullmatch(r"[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?", tok):
                continue
            if re.fullmatch(r"[A-Za-z_#@$][\w#@$.]*", tok) and tok.upper() not in ("ARIAL", "OPT.DAT"):
                return tok
    return None


def _block_pruefen(rb, base, pfad):
    T = rb.typ
    e = {"pfad": pfad, "name": rb.name or T, "typ": T, "ampel": OK, "info": ""}
    if rb.tid == 0 or T == "TEXT":
        return None
    if T in _LINEAR_OK:
        e["info"] = _LINEAR_OK[T]
        if T == "PT2":
            e["ampel"], e["info"] = GELB, "PT2: Parameter als K, D, T gelesen – Werte im Bericht mit BORIS vergleichen"
        if T == "I":
            e["ampel"] = GELB
            e["info"] = "Integrator → Strecke OHNE Ausgleich (wird als I-Strecke ausgewertet)"
        if T == "CONST":
            v = rb.line(0)
            e["info"] = f"Konstante = {fmt(v[0]) if v else '?'}  (wird als Arbeitspunkt-Offset abgezogen)"
    elif T == "PID":
        e["ampel"], e["info"] = GELB, "Regler INNERHALB des Superblocks – wird als Teil der Strecke gerechnet"
    elif T == "BEGRENZER":
        l0 = rb.line(0)
        e["ampel"] = GELB
        e["info"] = (f"Begrenzer {fmt(l0[0])} … {fmt(l0[1])}: linear nur innerhalb der Grenzen"
                     if len(l0) >= 2 else "Begrenzer")
    elif T == "VERKNUEPFER":
        mode = rb.line(0)
        if mode and mode[0] != 0:
            e["ampel"] = ROT
            e["info"] = (f"Verknüpfer im Modus {int(mode[0])} (Multiplikation/Division?) – wird nur als Summe "
                         "nachgebildet → Ergebnisse FALSCH")
        else:
            fl = rb.line(1)
            e["info"] = "Summierer  " + " ".join("−" if (i < len(fl) and fl[i] == 1) else "+" for i in range(rb.nin))
    elif T == "ANASWITCH2":
        e["ampel"] = GELB
        e["info"] = "Analogschalter: Steuereingang ≠ 0 → Eingang 1, sonst Eingang 3. Steuerung muss konstant sein"
    elif T == "GENERATOR":
        e["ampel"] = GELB
        e["info"] = "Generator IM Superblock: interne Quelle, wirkt immer mit (kein Eingang)"
    elif T == "TABFILEINPUT":
        ref = resolve_ref(rb.params[0], base) if rb.params else None
        e["ampel"] = GELB if ref else ROT
        e["info"] = "Tabellendatei " + ("gefunden" if ref else f"FEHLT: {rb.params[0].strip() if rb.params else '?'}")
    elif T == "SUPERBLOCK":
        e["info"] = "verschachtelter Superblock"
    else:
        e["ampel"] = ROT
        if rb.nin == 0 and rb.nout >= 1:
            e["info"] = "unbekannter Blocktyp ohne Eingang – wird als Superblock-EINGANG behandelt (prüfen!)"
        elif rb.nin >= 1 and rb.nout == 0:
            e["info"] = "unbekannter Blocktyp ohne Ausgang – wird als Superblock-AUSGANG behandelt (prüfen!)"
        else:
            e["info"] = "Blocktyp wird nicht unterstützt – Auswertung bricht ab. Datei an Claude schicken"
    tok = _rohwerte_ok(rb) if T not in ("TEXT", "SUPERBLOCK", "TABFILEINPUT", "LABEL") else None
    if tok:
        e["ampel"] = ROT
        e["info"] = f"Parameter '{tok}' ist keine Zahl (globaler/Export-Parameter?) – Wert wird nicht gelesen. " + e["info"]
    return e


def _bloecke_sammeln(path, pfad, out, gesehen, tiefe=0, umgebung=False):
    if tiefe > 8:
        return
    raw, conns, sim = parse_bsy(path)
    base = os.path.dirname(os.path.abspath(path))
    for idx in sorted(raw):
        rb = raw[idx]
        e = _block_pruefen(rb, base, pfad)
        if e is None:
            continue
        if umgebung and rb.typ in ("GENERATOR", "PID", "VERGLEICHSGLIED", "ZEITVERLAUF", "STATICPLOT", "CONST"):
            e["ampel"] = OK
            e["info"] = {"GENERATOR": "Generator im System (Sollwert/Störung)",
                         "PID": "Regler im System (Werte werden zum Vergleich gelesen)",
                         "VERGLEICHSGLIED": "Vergleicher im Regelkreis",
                         "CONST": "Konstante im System"}.get(rb.typ, "Anzeige")
            e["pfad"] = pfad + " (System)"
        elif umgebung and e["ampel"] == ROT and "unbekannt" in e["info"] or (umgebung and e["info"].startswith("Blocktyp")):
            e["ampel"] = GELB
            e["info"] = ("Bedien-/Sonderblock im System (z.B. Taster) – wird ignoriert, solange er nicht in der "
                         "Strecke liegt")
            e["pfad"] = pfad + " (System)"
        out.append(e)
        if rb.typ == "SUPERBLOCK":
            ref = resolve_ref(rb.params[0], base) if rb.params else None
            if not ref:
                e["ampel"], e["info"] = ROT, f"Superblock-Datei FEHLT: {rb.params[0].strip() if rb.params else '?'}"
            elif ref not in gesehen:
                gesehen.add(ref)
                _bloecke_sammeln(ref, pfad + " › " + (rb.name or os.path.basename(ref)), out, gesehen, tiefe + 1)
    return raw, conns, sim


def _tf_typ(num, den, Tt):
    """Streckentyp aus Polen/Nullstellen."""
    num, den = _trim(num), _trim(den)
    ps = np.roots(den) if len(den) > 1 else np.array([])
    zs = np.roots(num) if len(num) > 1 else np.array([])
    eig = []
    amp = OK
    if any(abs(p) < 1e-9 for p in ps):
        n0 = sum(abs(p) < 1e-9 for p in ps)
        eig.append(f"{n0}× Pol bei 0 → integrierend (OHNE Ausgleich): kein Endwert, CHR/T-Summe gelten nicht "
                   "→ das Programm nimmt automatisch die I-Strecken-Auswertung (K_I, P-Regler, Vorsteuerung)")
        amp = GELB
    if any(p.real > 1e-9 for p in ps):
        eig.append("Pol mit Re > 0 → INSTABIL (Vorzeichen einer Rückführung prüfen!)")
        amp = ROT
    kompl = [p for p in ps if abs(p.imag) > 1e-9 and p.imag > 0]
    for p in kompl:
        D = -p.real / abs(p)
        if D < 0.7:
            eig.append(f"konjugiert komplexe Pole, D = {fmt(D, 3)} → schwingend (Überschwinger in der "
                       "Sprungantwort, Wendetangente verfälscht)")
            amp = max(amp, GELB, key=[OK, GELB, ROT].index)
            break
    if any(z.real > 1e-9 for z in zs):
        eig.append("Nullstelle mit Re > 0 → Allpass/nichtminimalphasig (läuft erst in die falsche Richtung, "
                   "Tu wird falsch)")
        amp = max(amp, GELB, key=[OK, GELB, ROT].index)
    if any(z.real < -1e-9 for z in zs) and not any(z.real > 1e-9 for z in zs):
        eig.append("Nullstelle(n) in der linken Halbebene → Vorhalt / kann überschwingen")
    if Tt > 0:
        eig.append(f"Totzeit {fmt(Tt)} s")
    ord_ = len(den) - 1
    return amp, ord_, eig, ps


def datei_check(path, sprung=None, fest=None):
    """Prueft eine .sbl/.bsy vor der Auswertung. -> dict (siehe check_bericht)."""
    alt = list(WARN)
    try:
        return _datei_check(path, sprung, fest)
    finally:
        WARN[:] = alt


def _datei_check(path, sprung=None, fest=None):
    path = os.path.abspath(path)
    ext = os.path.splitext(path)[1].lower()
    res = {"datei": path, "bloecke": [], "ein": [], "aus": [], "strecken": [], "hinweise": [], "fehler": None,
           "gesamt": OK, "rollen": {}, "sim": {}}
    if ext not in (".sbl", ".bsy"):
        res["hinweise"].append((GELB, "Messdaten-Datei: kein Block-Check möglich – nur Kurvenauswertung"))
        res["gesamt"] = GELB
        return res
    try:
        _, _, simtop = _bloecke_sammeln(path, os.path.basename(path), res["bloecke"], {path},
                                        umgebung=(ext == ".bsy"))
    except ToolError as e:
        res["fehler"] = str(e)
        res["gesamt"] = ROT
        return res
    # Strecke aufbauen
    try:
        with _stumm():
            if ext == ".sbl":
                P = plant_from_sbl(path)
            else:
                P, dp = plant_from_bsy(path)
                if P is None:
                    res["hinweise"].append((GELB, "Kein Superblock in der .bsy – Strecke wird aus Blöcken/Daten gebaut"))
                    P = None
    except ToolError as e:
        res["fehler"] = str(e)
        res["gesamt"] = ROT
        return res
    if P is None:
        return _gesamt(res)
    if fest:
        for k, v in fest.items():
            P.fixed[k] = v
    res["ein"] = list(P.in_names)
    res["aus"] = list(P.out_names)
    # ---- Rollen raten (wie die Auswertung es tun wird)
    rol = res["rollen"]
    rol["y"] = 0
    kb = next((k for k, nm in enumerate(P.in_names) if k > 0 and re.search(r"block", nm, re.I)), None)
    rol["block"] = kb
    fz = getattr(P, "file_z", None)
    rol["z"] = fz[0] if fz is not None else (next((k for k in range(1, P.n_in) if k != kb), None))
    rol["file_w"] = getattr(P, "file_w", None)
    rol["file_z"] = fz
    # ---- exakte Übertragungsfunktionen
    tsums = []
    for j, nm in enumerate(P.out_names):
        st = {"name": nm, "tf": None, "ampel": OK, "eig": [], "ordnung": None}
        try:
            g = exact_tf(P, j, 0)
        except Exception:
            g = None
        if g is None:
            st["ampel"] = GELB
            st["eig"].append("nicht exakt aus den Blöcken berechenbar (Nichtlinearität, Totzeit in einer Schleife "
                             "oder Schalter mit veränderlicher Steuerung) → nur Identifikation aus der Sprungantwort")
            tsums.append(None)
        else:
            st["tf"] = g
            amp, o, eig, ps = _tf_typ(*g)
            st["ampel"], st["ordnung"], st["eig"] = amp, o, eig
            K = tf_gain(g[0], g[1]) if not any(abs(p) < 1e-9 for p in ps) else math.inf
            st["K"] = K
            tsums.append(sum(1 / abs(p) for p in ps if abs(p) > 1e-12) + g[2])
        res["strecken"].append(st)
    if len(P.out_names) >= 2:
        bek = [(t, j) for j, t in enumerate(tsums) if t is not None]
        if len(bek) == len(tsums):
            order = [j for _, j in sorted(bek)]
            rol["innen"], rol["aussen"] = order[0], order[-1]
        else:
            rol["innen"], rol["aussen"] = 0, len(P.out_names) - 1
    else:
        rol["innen"], rol["aussen"] = None, 0
    # ---- Simulation: Schrittweite, Totzeit-Rundung
    sim = res["sim"]
    sim["dt"], sim["Tmin"], sim["Tsum"] = P.dt, P.Tmin, P.Tsum
    sim["n_schritte"] = int(12 * P.Tsum / P.dt)
    for b in P.G.blocks.values():
        if isinstance(b, BDelay):
            Tt_ist = b.n * P.dt
            Tt_soll = Tt_ist  # n wurde gerundet; Soll aus desc
            m = re.search(r"Tt=([\d.eE+-]+)", getattr(b, "desc", ""))
            if m:
                try:
                    Tt_soll = float(m.group(1))
                except ValueError:
                    pass
            if Tt_soll > 0 and abs(Tt_ist - Tt_soll) > 0.02 * Tt_soll:
                res["hinweise"].append((GELB, f"Totzeit '{b.name}' {fmt(Tt_soll)} s wird mit dt = {fmt(P.dt)} s "
                                              f"als {fmt(Tt_ist)} s simuliert (Rundung)"))
    if P.Tmin > 0 and P.dt > P.Tmin / 10:
        res["hinweise"].append((GELB, f"Schrittweite dt = {fmt(P.dt)} s ist grob gegenüber der kleinsten "
                                      f"Zeitkonstante {fmt(P.Tmin)} s (sehr unterschiedliche Zeitkonstanten) – "
                                      "schnelle Anteile werden ungenau"))
    tend = simtop.get("tend") if isinstance(simtop, dict) else None
    integ = any(any("Pol bei 0" in e for e in st["eig"]) for st in res["strecken"])
    if tend and P.Tsum > 0 and tend < 3 * P.Tsum and not integ:
        res["hinweise"].append((GELB, f"Simulationszeit in der Datei ({fmt(tend)} s) ist kurz gegenüber der "
                                      f"Streckenzeit (T-Summe ≈ {fmt(P.Tsum)} s) – in BORIS evtl. nicht eingeschwungen"))
    # ---- Linearitätstest numerisch (+du, −du, du/2) am Arbeitspunkt 0
    try:
        lo_hi = None
        m = re.search(r"(-?\d+(?:[.,]\d+)?)\s*%?\s*(?:\.\.\.?|bis|-)\s*(-?\d+(?:[.,]\d+)?)\s*%", P.in_names[0])
        if m:
            lo_hi = sorted(float(v.replace(",", ".")) for v in m.groups())
        du = sprung if sprung else (0.2 * (lo_hi[1] - lo_hi[0]) if lo_hi else 1.0)
        u0 = (lo_hi[0] + lo_hi[1]) / 2 if (lo_hi and lo_hi[0] >= 0) else 0.0
        sim["u0"] = u0
        T_h = min(12 * P.Tsum, 25000 * P.dt)
        with _stumm():
            P0, x0 = settle(P, [u0] + [0.0] * (P.n_in - 1), T_h)
            ks = {}
            for fak in (1.0, -1.0, 0.5):
                t, rec, t0 = step_test(P0, u0, fak * du, T_h)
                ks[fak] = (rec[-1] - rec[0]) / (fak * du)
                if fak == 1.0:
                    rec1, t1, t01 = rec, t, t0
        # innen/aussen wie die Auswertung: nach T-Summe der identifizierten Sprungantworten
        if len(P.out_names) >= 2:
            try:
                ids_ = [identify_step(t1, rec1[:, j], t01, du, P.out_names[j]) for j in range(rec1.shape[1])]
                order = sorted(range(len(ids_)), key=lambda j: ids_[j].Tsum)
                rol["innen"], rol["aussen"] = order[0], order[-1]
            except Exception:
                pass
        sim["du"] = du
        for j, nm in enumerate(P.out_names):
            k1, km, kh = ks[1.0][j], ks[-1.0][j], ks[0.5][j]
            st = res["strecken"][j]
            st["K_sim"] = (k1, km, kh)
            ref = max(abs(k1), 1e-12)
            abw = max(abs(km - k1), abs(kh - k1)) / ref
            st["nichtlinear"] = abw
            if abw > 0.03:
                st["ampel"] = max(st["ampel"], GELB, key=[OK, GELB, ROT].index)
                st["eig"].append(f"NICHTLINEAR: K bei +{fmt(du)}: {fmt(k1)}, bei −{fmt(du)}: {fmt(km)}, bei "
                                 f"+{fmt(du / 2)}: {fmt(kh)} ({fmt(100 * abw, 3)} % Abweichung) → Kennwerte gelten nur "
                                 "am Arbeitspunkt / bei dieser Sprunghöhe")
            x = rec1[:, j]
            n = len(x)
            a_, b_ = np.mean(x[int(0.8 * n):int(0.9 * n)]), np.mean(x[int(0.9 * n):])
            if abs(x[-1] - x[0]) > 1e-12 and abs(b_ - a_) > 0.01 * abs(x[-1] - x[0]) and st["tf"] is None:
                st["ampel"] = ROT
                st["eig"].append("läuft am Ende der Simulation noch weg → vermutlich integrierend oder instabil")
            if st["tf"] is not None and np.isfinite(st.get("K", math.inf)) and abs(st["K"]) > 1e-12:
                if abs(k1 - st["K"]) > 0.03 * abs(st["K"]) and abw <= 0.03:
                    st["eig"].append(f"Simulation K = {fmt(k1)} ≠ exakt {fmt(st['K'])} → Begrenzer/Schalter aktiv?")
                    st["ampel"] = max(st["ampel"], GELB, key=[OK, GELB, ROT].index)
    except Exception as ex:
        res["hinweise"].append((GELB, f"Linearitätstest nicht möglich: {ex}"))
    # ---- weitere Hinweise
    if P.n_in >= 2 and rol["z"] is None:
        res["hinweise"].append((GELB, "Mehrere Eingänge, aber keine Störgrösse erkannt – bei Bedarf zuordnen"))
    if kb is not None:
        res["hinweise"].append((OK, f"Eingang '{P.in_names[kb]}' sieht nach Blockier-Schalter aus: innerer Kreis wird "
                                    "mit Wert 1 identifiziert (Rotor blockiert), aussen mit 0"))
    if len(P.out_names) >= 3:
        res["hinweise"].append((GELB, f"{len(P.out_names)} Ausgänge – Messgrösse innen und Regelgrösse x prüfen"))
    return _gesamt(res)


def _gesamt(res):
    stufen = [b["ampel"] for b in res["bloecke"]] + [s["ampel"] for s in res["strecken"]] + \
             [h[0] for h in res["hinweise"]]
    if res["fehler"]:
        stufen.append(ROT)
    res["gesamt"] = max(stufen or [OK], key=[OK, GELB, ROT].index)
    return res


class _stumm:
    """print() und warn() waehrend des Checks unterdruecken."""
    def __enter__(self):
        import io as _io
        self._alt = sys.stdout
        sys.stdout = _io.StringIO()
        return self

    def __exit__(self, *a):
        sys.stdout = self._alt
        return False


def check_bericht(res):
    L = ["=" * 76, f"DATEI-CHECK  {os.path.basename(res['datei'])}", "=" * 76]
    ges = {OK: "alles im grünen Bereich", GELB: "auswertbar, aber Hinweise beachten",
           ROT: "PROBLEM – Ergebnisse so nicht verlässlich / Abbruch"}[res["gesamt"]]
    L.append(f"Gesamt: {AMPEL_TXT[res['gesamt']]}  {ges}")
    if res["fehler"]:
        L += ["", "FEHLER beim Laden:", "  " + res["fehler"].replace("\n", "\n  ")]
    if res["bloecke"]:
        L += ["", "1) BLÖCKE"]
        for b in res["bloecke"]:
            L.append(f"  {AMPEL_TXT[b['ampel']]}  {b['typ']:<14} {b['name'][:22]:<22} {b['info']}")
            if " › " in b["pfad"]:
                L.append(f"{'':10}(in {b['pfad']})")
    if res["ein"] or res["aus"]:
        r = res["rollen"]
        L += ["", "2) EIN- UND AUSGÄNGE  (so wird die Auswertung sie verwenden)"]
        for k, nm in enumerate(res["ein"]):
            rolle = ("Stellgrösse y" if k == r.get("y") else "Störgrösse z" if k == r.get("z")
                     else "Schalter (innen = 1, aussen = 0)" if k == r.get("block") else "bleibt 0")
            L.append(f"  Eingang {k + 1}: {nm:<26} → {rolle}")
        for j, nm in enumerate(res["aus"]):
            rolle = ("Hilfsregelgrösse (innen)" if j == r.get("innen") and len(res["aus"]) > 1
                     else "Regelgrösse x (aussen)" if j == r.get("aussen") else "nicht verwendet")
            L.append(f"  Ausgang {j + 1}: {nm:<26} → {rolle}")
        if r.get("file_w") is not None:
            L.append(f"  Sollwert-Generator in der .bsy: w = {fmt(r['file_w'])}")
        if r.get("file_z") is not None:
            fz = r["file_z"]
            L.append(f"  Stör-Generator in der .bsy: {res['ein'][fz[0]]} = {fmt(fz[1])} bei t = {fmt(fz[2])} s")
    if res["strecken"]:
        L += ["", f"3) STRECKE  (Eingang '{res['ein'][0] if res['ein'] else 'y'}' → Ausgang)"]
        for st in res["strecken"]:
            L.append(f"  {AMPEL_TXT[st['ampel']]}  → {st['name']}")
            if st["tf"] is not None:
                L.append(f"          G(s) = {tf_str(*st['tf'])}")
                L.append(f"          Ordnung {st['ordnung']}" + (f",  K_S = {fmt(st['K'])}" if np.isfinite(st.get('K', math.inf)) else ""))
            if st.get("K_sim") and not any("Pol bei 0" in e for e in st["eig"]):
                k1, km, kh = st["K_sim"]
                L.append(f"          Simulation: K(+du) = {fmt(k1)}   K(−du) = {fmt(km)}   K(du/2) = {fmt(kh)}")
            for e in st["eig"]:
                L.append(f"          • {e}")
    if res["sim"]:
        s = res["sim"]
        L += ["", "4) SIMULATION",
              f"  dt = {fmt(s['dt'])} s   kleinste Zeitkonstante {fmt(s['Tmin'])} s   Summe {fmt(s['Tsum'])} s"
              + (f"   Testsprung du = ±{fmt(s['du'])} um y = {fmt(s.get('u0', 0))}" if s.get("du") else "")]
    if res["hinweise"]:
        L += ["", "5) HINWEISE"]
        for a, h in res["hinweise"]:
            L.append(f"  {AMPEL_TXT[a]}  {h}")
    L += ["", "Legende:  [ OK ] passt   [ !! ] Hinweis – Ergebnis prüfen   [FEHL] so nicht verlässlich", "=" * 76]
    return "\n".join(L)


# =============================================================================
# STRECKEN OHNE AUSGLEICH  (I-Anteil, z.B. Aufgabe 6.3:  F_RS = 1/(50 s))
# =============================================================================
class Integrierend(Exception):
    """analyse() -> run_file(): Strecke integriert, eigener Auswerteweg."""

    def __init__(self, j):
        super().__init__("integrierend")
        self.j = j


def integ_auswertung(P, args, path, plt):
    """Auswertung einer integrierenden Strecke: K_I/T_I, Tu, P-Regler, Vorsteuerung (Kap. 6)."""
    j = pick_col(args.aussen, P.out_names) if args.aussen is not None else len(P.out_names) - 1
    if args.aussen is None:
        # den Ausgang nehmen, der wirklich integriert
        for jj in range(len(P.out_names)):
            g_ = exact_tf(P, jj, 0)
            if g_ is not None and any(abs(r) < 1e-9 for r in (np.roots(_trim(g_[1])) if len(_trim(g_[1])) > 1 else [])):
                j = jj
    g = exact_tf(P, j, 0)
    if g is None:
        raise ToolError(f"'{P.out_names[j]}' wird nicht stationaer -> Strecke OHNE Ausgleich (I-Anteil), "
                        "aber nicht exakt aus den Bloecken berechenbar.\n   Bitte die Strecke im Rechner "
                        "nachbauen (Glied I bzw. Ue-Fkt) – dort geht die I-Auswertung auch.")
    num, den, Tt = _trim(g[0]), _trim(g[1]), g[2]
    # s^k abspalten
    k = 0
    while len(den) > 1 and abs(den[-1]) < 1e-12 * max(1.0, np.max(np.abs(den))):
        den = den[:-1]
        k += 1
    K_I = float(num[-1] / den[-1])            # Integrierbeiwert (Steigung pro Stellgroessen-Einheit)
    T_I = 1.0 / abs(K_I) if K_I else math.inf
    lags = [1.0 / abs(r) for r in (np.roots(den) if len(den) > 1 else []) if abs(r) > 1e-12]
    Tsig = sum(lags) + Tt                     # Summe der kleinen Verzoegerungen = Verzugszeit Tu (I-T1-Tt)
    lo, hi = rep_ylim(P, args)
    rep = {"plant": P, "args": args, "integ": True, "j": j, "tf": (g[0], g[1], Tt), "k": k, "K_I": K_I,
           "T_I": T_I, "lags": lags, "Tsig": Tsig, "ylim": (lo, hi), "warns": WARN}
    # ---- Sprungantwort (numerisch, Kontrolle): Rampe, Verzugszeit aus der Asymptote
    du = args.sprung if args.sprung else 1.0
    T_s = max(5 * Tsig, 0.2 * T_I, 20 * P.dt)
    T_s = min(T_s, 20000 * P.dt)
    P0, _ = settle(P, [0.0] * P.n_in, min(T_s, 2000 * P.dt))
    t, rec, t0 = step_test(P0, 0.0, du, T_s)
    x = rec[:, j]
    x0 = float(x[np.searchsorted(t, t0) - 1]) if t0 > t[0] else float(x[0])
    m = t >= t0
    tt, xx = t[m] - t0, x[m] - x0
    hinten = tt >= 0.7 * tt[-1]
    a, b = np.polyfit(tt[hinten], xx[hinten], 1)
    rep["sim_KI"] = a / du
    rep["sim_Tu"] = max(0.0, -b / a) if a else 0.0
    if rep["sim_Tu"] < 1e-6 * max(T_s, 1e-12):
        rep["sim_Tu"] = 0.0
    rep["step"] = (tt, xx, du, a, b)
    # ---- Regler (P-Regler: die Strecke integriert selbst -> kein I-Anteil noetig)
    if Tsig > 1e-12:
        Kp = 1.0 / (2 * K_I * Tsig)
        regel = (f"Betragsoptimum fuer I-T1-Strecke: K_PR = 1/(2·K_I·T_sigma) = 1/(2·{fmt(K_I)}·{fmt(Tsig)})"
                 f"  (T_sigma = Summe der kleinen Zeitkonstanten + Totzeit)")
    else:
        Tw = getattr(args, "tw", None) or (T_I / 10.0)
        Kp = T_I / Tw
        regel = (f"reine I-Strecke: geschlossener Kreis wird PT1 mit T_w = T_I/K_PR.  Gewaehlt T_w = T_I/10 = "
                 f"{fmt(Tw)} s  ->  K_PR = {fmt(Kp)}  (frei waehlbar: groesser = schneller, aber Stellgroesse "
                 "laeuft eher in die Begrenzung)")
    c = Ctrl(Kp, None, None, lo, hi, typ="P")
    c.method = regel
    rep["ctrl"] = c
    if Tsig > 1e-12:
        rep["ctrl_so"] = Ctrl(1.0 / (2 * K_I * Tsig), 4 * Tsig, None, lo, hi, typ="PI")
    # ---- Vorsteuerung F_VS = 1/F_RS * 1/(1+Tp s)^r
    r = (len(den) - 1 + k) - (len(num) - 1)
    if args.tp:
        Tp, tp_txt = args.tp, f"Tp = {fmt(args.tp)} s (vorgegeben)"
    elif lags:
        Tp = min(lags) / args.tp_faktor
        tp_txt = f"Tp = kleinste Zeitkonstante {fmt(min(lags))} s / {fmt(args.tp_faktor)} = {fmt(Tp)} s"
    else:
        Tp = T_I / 1000.0
        tp_txt = (f"Tp = T_I/1000 = {fmt(Tp)} s  (reine I-Strecke hat keine Verzoegerung als Massstab -> "
                  "steht Tp in der Aufgabe, im Feld 'Tp fest' eintragen!)")
    nvs = np.polymul(den, [1.0] + [0.0] * k)          # 1/F_RS: Zaehler = Nenner der Strecke (inkl. s^k)
    dvs = np.asarray(num, float)
    for _ in range(max(r, 0)):
        dvs = np.polymul(dvs, [Tp, 1.0])
    rep["vs"] = {"num": nvs, "den": dvs, "Tp": Tp, "r": r, "tp_txt": tp_txt}
    # ---- Simulation: Fuehrungssprung ohne / mit Vorsteuerung
    w_s = args.sollwert if args.sollwert else 1.0
    Tw_ist = 1.0 / max(Kp * abs(K_I), 1e-12)          # Zeitkonstante des geschlossenen Kreises (P-Regler)
    Tsim = max(6 * (Tw_ist + Tsig), 8 * Tp, 50 * P.dt)
    dt = min(P.dt, Tp / 5) if Tp > 0 else P.dt
    dt = max(dt, Tsim / 30000)
    G = TF(g[0], g[1], Tt)
    wf = (lambda t_: w_s if t_ >= 0 else 0.0)
    z0 = (lambda t_: 0.0)
    runs = [("ohne Vorsteuerung", _sim_kreis([G], c, dt, Tsim, wf, z0, None))]
    blk = BLTI("VS", list(nvs), list(dvs), dt, "Vorsteuerung", avg=True)
    runs.append(("dynamische Vorsteuerung", _sim_kreis([G], c, dt, Tsim, wf, z0, None, vs=blk)))
    rep["runs"] = runs
    rep["w"] = w_s
    met = []
    for nm, R in runs:
        met.append((nm, resp_metrics(R[:, 0], R[:, 4], w_s)))
    rep["metrics"] = met
    text = integ_bericht(rep, path)
    figs = [("sprungantwort", plot_integ_sprung(rep, plt)), ("vorsteuerung", plot_integ_vs(rep, plt))]
    return text, figs, rep


def rep_ylim(P, args):
    lo = args.ymin if args.ymin is not None else -math.inf
    hi = args.ymax if args.ymax is not None else math.inf
    if args.ymin is None and args.ymax is None and P.in_names:
        m = re.search(r"(-?\d+(?:[.,]\d+)?)\s*%?\s*(?:\.\.\.?|bis|-)\s*(-?\d+(?:[.,]\d+)?)\s*%", P.in_names[0])
        if m:
            lo, hi = sorted(float(v.replace(",", ".")) for v in m.groups())
    return lo, hi


def integ_bericht(rep, path):
    P = rep["plant"]
    num, den, Tt = rep["tf"]
    L = ["=" * 72, "BORIS Regler-Assistent - Ergebnis  (Strecke OHNE Ausgleich)", "=" * 72,
         f"Datei   : {os.path.basename(path)}", f"Strecke : {P.source}",
         f"Eingang : {P.in_names[0]}   ->   Ausgang : {P.out_names[rep['j']]}", ""]
    L += ["1) STRECKE  (exakt aus den Bloecken)",
          f"   F_RS(s) = {tf_str(num, den, Tt)}",
          f"   -> integrierend ({rep['k']}x Pol bei s = 0): KEIN Endwert, die Sprungantwort ist eine Rampe.",
          f"   Integrierbeiwert  K_I = {fmt(rep['K_I'])} 1/s      Integrierzeit  T_I = 1/K_I = {fmt(rep['T_I'])} s",
          f"   (Kursschreibweise: F_RS = 1/(jω·T_I) = 1/(jω·{fmt(rep['T_I'])})"
          + (" · weitere Verzoegerungen" if rep["lags"] or Tt else "") + ")"]
    if rep["lags"]:
        L.append("   weitere Zeitkonstanten: " + ", ".join(f"{fmt(T)} s" for T in rep["lags"])
                 + (f",  Totzeit {fmt(Tt)} s" if Tt else ""))
    L.append(f"   Verzugszeit T_sigma (Summe kleine Zeitkonstanten + Totzeit) = {fmt(rep['Tsig'])} s")
    L += ["", "   Kontrolle per Simulation (Sprung du = " + fmt(rep["step"][2]) + "):",
          f"   Steigung der Rampe / du = {fmt(rep['sim_KI'])} 1/s   Verzugszeit (Asymptote) Tu = {fmt(rep['sim_Tu'])} s",
          "   (Wendetangente, CHR und T-Summen-Regel gelten hier NICHT - nur fuer Strecken mit Ausgleich.)", ""]
    c = rep["ctrl"]
    L += ["2) REGLER",
          "   Die Strecke integriert selbst -> ein P-Regler regelt bleibend genau (ohne Stoerung am Eingang).",
          f"   {c.method}",
          f"   BORIS PID-Block:  K_PR = {fmt(c.Kp)}   I-Anteil AUS   D-Anteil AUS"]
    if rep.get("ctrl_so"):
        so = rep["ctrl_so"]
        L.append(f"   Alternativ PI nach Symmetrischem Optimum (bei Stoerung am Streckeneingang): "
                 f"K_PR = {fmt(so.Kp)}, T_i = 4·T_sigma = {fmt(so.Tn)} s")
    vs = rep["vs"]
    L += ["", "3) VORSTEUERUNG  (Kapitel 6:  F_VS = 1/F_RS · 1/(1 + Tp s)^r)",
          f"   ideal: 1/F_RS = {tf_str(vs['num'], num)}   -> Zaehlergrad > Nennergrad: so nicht realisierbar",
          "   statisch (1/K_P): geht NICHT - eine I-Strecke hat keine endliche Verstaerkung K_P",
          f"   dynamisch: {vs['r']} Faktor(en) (1 + Tp s) im Nenner,  {vs['tp_txt']}",
          f"   F_VS(s) = {tf_str(vs['num'], vs['den'])}",
          "   BORIS 'Benutzerdefinierte s-Uebertragungsfunktion' (Palette Dynamik):",
          f"     Zaehler: Grad {len(_trim(vs['num'])) - 1}:  {coeff_str(vs['num'], 'b')}",
          f"     Nenner:  Grad {len(_trim(vs['den'])) - 1}:  {coeff_str(vs['den'], 'a')}",
          "   Aufbau: w -> [F_VS] -> y_VS ;  y = y_RE + y_VS -> Begrenzer -> Strecke",
          "", f"4) SIMULATION  (Sollwertsprung w = {fmt(rep['w'])}, P-Regler K_PR = {fmt(c.Kp)})",
          "                          Anregelzeit 90 %   erstes Erreichen w   Ueberschwingen   Ausregelzeit 2 %"]
    for nm, mt in rep["metrics"]:
        L.append(f"   {nm:<24} {fmt(mt.get('t90'), 4):>12} s   {fmt(mt.get('t100'), 4):>14} s"
                 f"   {fmt(mt.get('os', 0) * 100 if mt.get('os') is not None else None, 3):>10} %"
                 f"   {fmt(mt.get('ts'), 4):>12} s")
    if WARN:
        L += ["", "HINWEISE:"] + [f"  ! {w}" for w in WARN]
    L.append("=" * 72)
    return "\n".join(L)


def plot_integ_sprung(rep, plt):
    tt, xx, du, a, b = rep["step"]
    fig, ax = plt.subplots(figsize=(10, 4.6))
    ax.plot(tt, xx, color=C_BLUE, lw=2, label="Sprungantwort (Rampe)")
    tl = np.linspace(0, tt[-1], 50)
    ax.plot(tl, a * tl + b, "--", color="#eb6834", lw=1.4,
            label=f"Asymptote: Steigung = {fmt(a)}  →  K_I = {fmt(a / du)} 1/s,  Tu = {fmt(rep['sim_Tu'])} s")
    ax.axhline(0, color="#8a8984", lw=0.8)
    style_ax(ax, f"Sprungantwort der I-Strecke (Sprung du = {fmt(du)})")
    ax.set_xlabel("Zeit [s]")
    ax.legend(loc="upper left")
    fig.tight_layout()
    return fig


def plot_integ_vs(rep, plt):
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
    farben = ["#8a8984", "#eb6834"]
    for (nm, R), col in zip(rep["runs"], farben):
        a1.plot(R[:, 0], R[:, 4], color=col, lw=2, label=f"x  {nm}")
        a2.plot(R[:, 0], R[:, 2], color=col, lw=1.6, label=f"Stellgroesse  {nm}")
    a1.plot(rep["runs"][0][1][:, 0], rep["runs"][0][1][:, 1], "--", color="#52514e", lw=1, label="Sollwert w")
    R = rep["runs"][1][1]
    a2.plot(R[:, 0], R[:, 6], ":", color="#2a78d6", lw=1.4, label="Anteil y_VS")
    lo, hi = rep["ylim"]
    u = np.concatenate([r[1][:, 2] for r in rep["runs"]])
    if np.isfinite(lo) and np.isfinite(hi):
        a2.set_ylim(lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo))
    else:
        q = np.percentile(np.abs(u), 99)
        if np.max(np.abs(u)) > 5 * q > 0:
            a2.set_ylim(-1.2 * q if np.min(u) < 0 else -0.05 * q, 1.2 * q)
            a2.text(0.01, 0.95, f"Spitze bis {fmt(np.max(u))} abgeschnitten", transform=a2.transAxes,
                    fontsize=8, va="top", color="#52514e")
    style_ax(a1, "Vorsteuerung bei integrierender Strecke: Fuehrungssprung ohne / mit F_VS")
    style_ax(a2, "Stellgroesse")
    a2.set_xlabel("Zeit [s]")
    a1.legend(loc="lower right")
    a2.legend(loc="upper right")
    fig.tight_layout()
    return fig


def build_parser():
    ap = argparse.ArgumentParser(description="BORIS Regler-Assistent (Kaskade & einschleifig)")
    ap.add_argument("datei", nargs="?")
    ap.add_argument("--ymin", type=float)
    ap.add_argument("--ymax", type=float)
    ap.add_argument("--sollwert", type=float)
    ap.add_argument("--sprung", type=float)
    ap.add_argument("--t0", type=float)
    ap.add_argument("--eingang")
    ap.add_argument("--innen")
    ap.add_argument("--aussen")
    ap.add_argument("--einschleifig", action="store_true")
    ap.add_argument("--regler", default="PI", choices=["PI", "PID", "pi", "pid"])
    ap.add_argument("--ueberschwingen", action="store_true")
    ap.add_argument("--stoerung", type=float)
    ap.add_argument("--keinplot", action="store_true")
    ap.add_argument("--nurchr", action="store_true", help="(Standard, nur noch aus Kompatibilitaet)")
    ap.add_argument("--optimieren", action="store_true",
                    help="CHR-Startwerte zusaetzlich per Simulation nachschaerfen (weicht von der Lehrbuchloesung ab)")
    ap.add_argument("--ziel", choices=["stoer", "fuehr"],
                    help="Entwurfsziel aeusserer bzw. einschleifiger Regler (Standard: Kaskade fuehr, einschleifig stoer)")
    ap.add_argument("--ziel-innen", dest="ziel_innen", choices=["stoer", "fuehr"], default="stoer",
                    help="Entwurfsziel Hilfsregler RE_h (Standard: stoer)")
    ap.add_argument("--ausgabe", help="Ordner fuer Bericht und Bilder")
    ap.add_argument("--keinsinus", action="store_true", help="Frequenzgang/Sinustests auslassen (schneller)")
    ap.add_argument("--keinvs", action="store_true", help="keine Vorsteuerung berechnen/simulieren")
    ap.add_argument("--tp", type=float, help="parasitaere Zeitkonstante Tp der Vorsteuerung [s]")
    ap.add_argument("--tp-faktor", dest="tp_faktor", type=float, default=10.0,
                    help="Tp = kleinste Zeitkonstante / Faktor (Kurs: 5 ... 20, Standard 10)")
    ap.add_argument("--keinsga", action="store_true",
                    help="keine Stoergroessenaufschaltung (Kapitel 7) berechnen/simulieren")
    ap.add_argument("--verfahren", choices=["auto", "chr", "tsumme"], default="auto",
                    help="auto: CHR, bei Tg/Tu > 25 T-Summen-Regel | chr: immer CHR | tsumme: immer T-Summe")
    ap.add_argument("--kennlinie", action="store_true", help="statische Kennlinie x(y) ueber den Stellbereich")
    ap.add_argument("--fest", help='Eingaenge fest auf einen Wert setzen, z.B. "Rotor blockiert?=0; Last=2"')
    ap.add_argument("--stoereingang", help="Superblock-Eingang der messbaren Stoergroesse z (Name oder Nr.)")
    ap.add_argument("--rechner", action="store_true",
                    help="Uebertragungsfunktions-Rechner: Glieder eingeben -> G(s) + BORIS-Koeffizienten")
    ap.add_argument("--glieder", help='Rechner ohne Rueckfragen, z.B. "PT1 K=2 T=1; PT1 K=1 T=10"')
    ap.add_argument("--formel", help='Verschaltung fuer --glieder, z.B. "G1*G2/(1+G1*G2)" (Standard: Reihe)')
    ap.add_argument("--sinusfreq", type=float, help="Kreisfrequenz fuer den Sinustest [rad/s]")
    ap.add_argument("--sinusamp", type=float, help="Amplitude fuer den Sinus-Fuehrungstest")
    return ap


def parse_fest(text, names):
    """'Name=Wert; Nr=Wert' -> {index: wert}"""
    out = {}
    if not text:
        return out
    for teil in re.split(r"[;\n]", text):
        if "=" not in teil:
            continue
        k, v = teil.rsplit("=", 1)
        k = k.strip()
        if not k:
            continue
        out[pick_col(k, names)] = float(v.strip().replace(",", "."))
    return out


def run_file(path, args, plt):
    """Datei auswerten -> (bericht_text, [(name, fig)], basis_pfad). Speichert nichts."""
    global ONLY_CHR, VERFAHREN
    ONLY_CHR = not args.optimieren
    VERFAHREN = getattr(args, "verfahren", "auto") or "auto"
    WARN.clear()
    run_file.last = None
    if not os.path.isfile(path):
        raise ToolError(f"Datei nicht gefunden: {path}")
    print(f"\nBORIS Regler-Assistent  -  {os.path.basename(path)}")
    ext = os.path.splitext(path)[1].lower()
    outdir = args.ausgabe or os.path.dirname(os.path.abspath(path))
    if not os.access(outdir, os.W_OK):
        outdir = os.getcwd()
    stem = os.path.splitext(os.path.basename(path))[0]
    data_path = None
    if ext == ".sbl":
        P = plant_from_sbl(path)
    elif ext == ".bsy":
        P, data_path = plant_from_bsy(path)
    else:
        P, data_path = None, path
    if P is None:
        sd = sine_data_analysis(data_path, args, plt)
        if sd is not None:
            text, fig = sd
            return text, [("sinus", fig)], os.path.join(outdir, stem + "_sinus")
        P = plant_from_data(data_path, args)
    print(f"  {P.source}")
    print(f"  Eingaenge: {', '.join(P.in_names)}   Ausgaenge: {', '.join(P.out_names)}")
    for k, v in parse_fest(getattr(args, "fest", None), P.in_names).items():
        if k == 0:
            raise ToolError("--fest: der Stelleingang (Eingang 1) kann nicht fest gesetzt werden")
        P.fixed[k] = v
        print(f"  Eingang '{P.in_names[k]}' fest = {fmt(v)}")
    print("  rechne ...")
    try:
        rep = analyse(P, args)
    except Integrierend:
        print("  Strecke OHNE Ausgleich (integrierend) -> eigene Auswertung: K_I, P-Regler, Vorsteuerung")
        text, figs, rep = integ_auswertung(P, args, path, plt)
        run_file.last = None
        return text, figs, os.path.join(outdir, stem + "_regler")
    run_file.last = (P, rep)
    text = build_report(rep, path)
    figs = [("identifikation", plot_ident(rep, plt)), ("regelkreis", plot_diagram(rep, plt)),
            ("simulation", plot_sim(rep, plt))]
    fff = plot_ff(rep, plt)
    if fff is not None:
        figs.append(("vorsteuerung", fff))
    fsg = plot_sga(rep, plt)
    if fsg is not None:
        figs.append(("stoeraufschaltung", fsg))
    if rep.get("kennlinie") is not None:
        figs.append(("kennlinie", plot_kennlinie(rep, plt)))
        text = text.rstrip().rstrip("=").rstrip() + "\n\n" + kennlinie_text(rep) + "\n" + "=" * 72
    if rep.get("fr"):
        figs += [("bode", plot_bode(rep, plt)), ("nyquist", plot_nyquist(rep, plt)),
                 ("sinustest", plot_sinetest(rep, plt))]
    if ext == ".bsy":
        try:
            fo = plot_original(path, plt)
            if fo is not None:
                figs.append(("original", fo))
        except ToolError as e:
            print(f"  (Originaldatei nicht simulierbar: {e})")
    return text, figs, os.path.join(outdir, stem + "_regler")


def kennlinie_text(rep):
    us, X = rep["kennlinie"]
    P = rep["plant"]
    L = ["STATISCHE KENNLINIE  (Endwerte x bei konstantem y, wie BORIS 'Statische Kennlinie')",
         "   " + f"{P.in_names[0]:>12}" + "".join(f"{nm[:14]:>16}" for nm in P.out_names)]
    for u_, row in zip(us, X):
        L.append("   " + f"{fmt(u_, 4):>12}" + "".join(f"{fmt(v, 5):>16}" for v in row))
    for j, nm in enumerate(P.out_names):
        dx = np.diff(X[:, j]) / np.diff(us)
        if np.max(np.abs(dx)) > 0 and (np.max(dx) - np.min(dx)) > 0.05 * np.max(np.abs(dx)):
            L.append(f"   ! {nm}: Steigung (= K_S) aendert sich von {fmt(np.min(dx), 4)} bis {fmt(np.max(dx), 4)} "
                     "-> NICHTLINEAR, Kennwerte gelten nur am Arbeitspunkt")
        else:
            L.append(f"   {nm}: Gerade, Steigung K_S = {fmt(float(np.mean(dx)), 4)} (linear)")
    return "\n".join(L)


def plot_kennlinie(rep, plt):
    us, X = rep["kennlinie"]
    P = rep["plant"]
    fig, ax = plt.subplots(figsize=(9, 5))
    fig.patch.set_facecolor(C_SURF)
    for j, (nm, col) in enumerate(zip(P.out_names, [C_BLUE, C_ORANGE, C_AQUA, C_YELLOW] * 3)):
        ax.plot(us, X[:, j], "o-", color=col, lw=2, ms=4, label=nm)
    style_ax(ax, "Statische Kennlinie (Endwerte bei konstanter Stellgroesse)")
    ax.set_xlabel(P.in_names[0], color=C_TEXT2, fontsize=9)
    ax.legend(fontsize=9, frameon=False, labelcolor=C_TEXT2)
    fig.tight_layout()
    return fig


def save_results(text, figs, base, plt=None):
    """Bericht + Bilder speichern -> Anzahl gespeicherter Bilder."""
    with open(base + "_bericht.txt", "w", encoding="utf-8") as f:
        f.write(text + "\n")
    n_ok = 0
    for name, fig in figs:
        fn = base + ".png" if (len(figs) == 1 and name == "sinus") else f"{base}_{name}.png"
        try:
            fig.savefig(fn, dpi=130, facecolor=C_SURF)
            n_ok += 1
        except Exception as e:
            print(f"  ! Bild '{name}' konnte nicht gespeichert werden ({type(e).__name__}: {e})")
    return n_ok


def main():
    ap = build_parser()
    args = ap.parse_args()
    global ONLY_CHR
    ONLY_CHR = not args.optimieren

    if args.rechner or args.glieder:
        return rechner_main(args)
    path = args.datei
    if not path and sys.stdin and sys.stdin.isatty():
        print("\nBORIS Regler-Assistent")
        print("  [1] Datei auswerten (.bsy / .sbl / Messdaten)")
        print("  [2] Uebertragungsfunktions-Rechner (Glieder eingeben -> G(s) fuer BORIS)")
        if _frage("Auswahl", 1).strip() == "2":
            return rechner_main(args)
    if not path:
        try:
            import tkinter as tk
            from tkinter import filedialog
            root = tk.Tk()
            root.withdraw()
            path = filedialog.askopenfilename(
                title="BORIS-Datei oder Messdaten waehlen",
                filetypes=[("BORIS / Daten", "*.bsy *.sbl *.SBL *.txt *.TXT *.csv *.dat *.tab"),
                           ("Alle", "*.*")])
            root.destroy()
        except Exception:
            path = None
        if not path:
            ap.print_help()
            return 1

    import matplotlib
    if args.keinplot:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    text, figs, base = run_file(path, args, plt)
    print()
    print(text)
    n_ok = save_results(text, figs, base, plt)
    print(f"\nGespeichert: {base}_bericht.txt  +  {n_ok} Bild" + ("" if n_ok == 1 else "er"))
    if not args.keinplot:
        plt.show()
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ToolError as e:
        print(f"\nFEHLER: {e}")
        if os.name == "nt" and len(sys.argv) <= 2:
            input("Enter zum Beenden ...")
        sys.exit(2)
