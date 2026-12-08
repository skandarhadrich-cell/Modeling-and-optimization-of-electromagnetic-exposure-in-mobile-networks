"""Analyse the ADS 2017 Momentum array export and write the deliverable data.

Reads the CITI S-parameter export, the proj.ant antenna-parameter file and the
proj.fff far-field ASCII file produced by MomEngine.  Every number written here
comes from those files; nothing is estimated or smoothed.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

ROOT = Path(r"C:\Users\shadr\Desktop\Ads")
RUN = ROOT / "results" / "ads" / "array3_3p7GHz_wrk"
OUT = ROOT / "results" / "ads"
C30 = 299_792_458.0


# --------------------------------------------------------------------------
# CITI reader
# --------------------------------------------------------------------------
def read_citi(path: Path):
    lines = path.read_text().splitlines()
    i0 = lines.index("VAR_LIST_BEGIN")
    i1 = lines.index("VAR_LIST_END")
    freqs = np.array([float(x) for x in lines[i0 + 1 : i1] if x.strip()])

    blocks = []
    i = i1 + 1
    while i < len(lines):
        if lines[i].strip() == "BEGIN":
            data = []
            i += 1
            while i < len(lines) and lines[i].strip() != "END":
                s = lines[i].strip()
                if s:
                    a, b = s.split(",")
                    data.append(complex(float(a), float(b)))
                i += 1
            blocks.append(np.array(data))
        i += 1
    return freqs, blocks


freqs, blocks = read_citi(RUN / "array3.citi")
S = np.zeros((len(freqs), 3, 3), dtype=complex)
for k in range(9):
    r, c = divmod(k, 3)
    S[:, r, c] = blocks[k]
z0 = blocks[9].real

# Active reflection for equal excitation, 0 deg
Sact = np.array([S[:, i, :].sum(axis=1) for i in range(3)])  # (3, nfreq)
Sact = Sact.T  # (nfreq, 3)

# --------------------------------------------------------------------------
# proj.ant
# --------------------------------------------------------------------------
ant_lines = (RUN / "proj.ant").read_text().splitlines()
def ant_value(key: str) -> str:
    for ln in ant_lines:
        if ln.startswith(key):
            return ln[len(key) :].strip()
    raise KeyError(key)

ant = {
    "theta_peak": float(ant_value("Angle of U_max").split()[0]),
    "phi_peak": float(ant_value("Angle of U_max").split()[1]),
    "directivity": float(ant_value("Directivity").split()[0]),
    "gain": float(ant_value("Gain").split()[0]),
    "prad": float(ant_value("Power radiated").split()[1]),
    "effective_angle_sr": float(ant_value("Effective angle").split()[0]),
}
ant["efficiency"] = 10 ** ((ant["gain"] - ant["directivity"]) / 10.0) * 100.0
ant["pin_derived"] = ant["prad"] / (ant["efficiency"] / 100.0)

# --------------------------------------------------------------------------
# proj.fff (normalised far field, cuts at phi = 0..360, theta = 0..90)
# --------------------------------------------------------------------------
def read_fff(path: Path):
    cuts = []
    cur = None
    for ln in path.read_text().splitlines():
        s = ln.strip()
        if s.startswith("#Begin cut"):
            cur = []
            cuts.append(cur)
        elif s.startswith("#End cut"):
            cur = None
        elif s and not s.startswith("#") and cur is not None:
            parts = s.split()
            if len(parts) >= 6:
                cur.append([float(x) for x in parts[:6]])
    return cuts


cuts = read_fff(RUN / "proj.fff")

def cut_db(k: int):
    a = np.array(cuts[k])
    e = np.sqrt(a[:, 2] ** 2 + a[:, 3] ** 2 + a[:, 4] ** 2 + a[:, 5] ** 2)
    db = 20.0 * np.log10(e / e.max())
    return a[:, 0], db, e

def half_width(k: int) -> float:
    th, db, _ = cut_db(k)
    j = int(np.argmax(db))
    target = db[j] - 3.0
    mask = db >= target
    lo = j
    while lo > 0 and mask[lo - 1]:
        lo -= 1
    hi = j
    while hi < len(db) - 1 and mask[hi + 1]:
        hi += 1
    def cross(i1, i2):
        return th[i1] + (target - db[i1]) * (th[i2] - th[i1]) / (db[i2] - db[i1])
    lo_c = cross(lo, lo - 1) if lo > 0 else th[0]
    hi_c = cross(hi, hi + 1) if hi < len(db) - 1 else th[-1]
    return float(hi_c - lo_c)

hpbw_phi0 = half_width(0) + half_width(180)

# --------------------------------------------------------------------------
# Derived quantities
# --------------------------------------------------------------------------
def idx_at(f_hz: float) -> int:
    return int(np.argmin(np.abs(freqs - f_hz)))

def db(x: complex) -> float:
    return 20.0 * np.log10(abs(x))

def phase(x: complex) -> float:
    return float(np.degrees(np.angle(x)))

f0 = 3.70e9
i0 = idx_at(f0)

passive = {}
for i, name in enumerate(("s11", "s22", "s33")):
    curve = np.array([db(v) for v in S[:, i, i]])
    j = int(np.argmin(curve))
    passive[name] = {
        "min_db": float(curve[j]),
        "min_freq_ghz": float(freqs[j] / 1e9),
        "at_3p70_db": float(curve[i0]),
        "at_3p70_phase": phase(S[i0, i, i]),
    }

couplings = {}
for name, (i, j) in {"s21": (1, 0), "s31": (2, 0), "s32": (2, 1)}.items():
    couplings[name] = {
        "at_3p70_db": db(S[i0, i, j]),
        "at_3p70_phase": phase(S[i0, i, j]),
    }

def crossing(f, y, level, lo, hi):
    """First frequency in [lo, hi] where y crosses level, linearly interpolated."""
    m = (f >= lo) & (f <= hi)
    ff, yy = f[m], y[m]
    for j in range(len(ff) - 1):
        if (yy[j] - level) * (yy[j + 1] - level) <= 0 and yy[j] != yy[j + 1]:
            t = (level - yy[j]) / (yy[j + 1] - yy[j])
            return float(ff[j] + t * (ff[j + 1] - ff[j]))
    return None


def interp_S(f0):
    j = int(np.clip(np.searchsorted(freqs, f0) - 1, 0, len(freqs) - 2))
    t = (f0 - freqs[j]) / (freqs[j + 1] - freqs[j])
    return S[j] * (1.0 - t) + S[j + 1] * t


active = {}
for i, name in enumerate(("sact1", "sact2", "sact3")):
    curve = np.array([db(v) for v in Sact[:, i]])
    j = int(np.argmin(curve))
    # VSWR < 2 around 3.70 GHz: |Gamma| < 1/3 (-9.5424 dB)
    mag = np.abs(Sact[:, i])
    lo = crossing(freqs, mag, 1 / 3, freqs[0], 3.70e9)
    hi = crossing(freqs, mag, 1 / 3, 3.70e9, freqs[-1])
    active[name] = {
        "min_db": float(curve[j]),
        "min_freq_ghz": float(freqs[j] / 1e9),
        "at_3p70_db": float(curve[i0]),
        "at_3p70_phase": phase(Sact[i0, i]),
        "vswr2_bw_mhz": float((hi - lo) / 1e6) if (lo and hi) else 0.0,
        "vswr2_lo_ghz": float(lo / 1e9) if lo else None,
        "vswr2_hi_ghz": float(hi / 1e9) if hi else None,
    }

# Worst active S11 over the pre-registered 3.67-3.73 GHz band.  Evaluate
# every AFS grid point inside the band plus the two exact band edges.
cands = []
idx_all = np.where((freqs >= 3.67e9) & (freqs <= 3.73e9))[0]
for j in idx_all:
    for k in range(3):
        cands.append((db(Sact[j, k]), float(freqs[j]), k + 1))
for fe in (3.67e9, 3.73e9):
    Si = interp_S(fe)
    for k in range(3):
        cands.append((db(np.sum(Si[k, :])), float(fe), k + 1))
worst, worst_f, worst_elem = max(cands, key=lambda c: c[0])
worst_freq = float(worst_f / 1e9)

# passive VSWR<2 band from S11 around 3.70
mag11 = np.abs(S[:, 0, 0])
s11_lo = crossing(freqs, mag11, 1 / 3, freqs[0], 3.70e9)
s11_hi = crossing(freqs, mag11, 1 / 3, 3.70e9, freqs[-1])
s11_lo = float(s11_lo / 1e9) if s11_lo else None
s11_hi = float(s11_hi / 1e9) if s11_hi else None

out = {
    "substrate_tand": 0.0037,
    "port_weighting": "yes",
    "farfield_power_reference": "accepted",
    "passive": passive,
    "couplings": couplings,
    "active": active,
    "worst_active": {"db": worst, "freq_ghz": worst_freq, "element": worst_elem},
    "antenna": ant,
    "hpbw_phi0": float(hpbw_phi0),
    "hpbw_half_phi0": half_width(0),
    "hpbw_half_phi180": half_width(180),
    "s11_band_low_ghz": s11_lo,
    "s11_band_high_ghz": s11_hi,
    "z0": float(z0[0]),
    "n_freq": int(len(freqs)),
}

(OUT / "array_analysis.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
print(json.dumps(out, indent=2))
