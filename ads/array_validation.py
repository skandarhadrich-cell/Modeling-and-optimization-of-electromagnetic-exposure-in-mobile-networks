"""M8 -- independent evaluation of the ADS 2017 three-element array run.

Reads the exported Touchstone file, recomputes the three active reflection
coefficients from the complex S-matrix, evaluates the pre-registered criteria
C1--C6 (including both gain conventions), and writes
``results/csv/m8_array_validation.csv``.

Every number written here is read from the ADS export (``array_3p7GHz.s3p``)
or from the filled results CSV (``ads_array_results.csv``); nothing is
estimated.  Run from the project root:

    python main.py array        # geometry + measured evaluation
    python -m ads.array_validation
"""
from __future__ import annotations

import csv
from pathlib import Path

import numpy as np

from ads import array_design as arr
from config.parameters import CSV_DIR, PROJECT_ROOT

S3P = PROJECT_ROOT / "results" / "ads" / "array_3p7GHz.s3p"
RESULTS_CSV = CSV_DIR / "ads_array_results.csv"
OUT_CSV = CSV_DIR / "m8_array_validation.csv"

BAND_LOW_HZ = 3.67e9
BAND_HIGH_HZ = 3.73e9
VSWR2_LIMIT = 1.0 / 3.0  # |Gamma| for VSWR = 2


def read_results(path: Path = RESULTS_CSV) -> dict[str, dict[str, str]]:
    """Parse the filled key/value results CSV, ignoring ``#`` comments."""
    rows: dict[str, dict[str, str]] = {}
    with path.open(encoding="utf-8") as handle:
        reader = csv.DictReader(
            line for line in handle if not line.startswith("#")
        )
        for row in reader:
            item = (row.get("item") or "").strip()
            if item:
                rows[item] = {k: (v or "").strip() for k, v in row.items()}
    return rows


def active_reflection(freqs: np.ndarray, s: np.ndarray, phases_deg=(0, 0, 0)):
    """Complex active reflection for the given port phases (default equal)."""
    phases = np.deg2rad(np.asarray(phases_deg, dtype=float))
    weights = np.exp(1j * phases)
    return s @ weights


def _crossing(freq: np.ndarray, magnitude: np.ndarray, i_in: int, i_out: int) -> float:
    """Linear interpolation of ``magnitude = VSWR2_LIMIT`` between two samples."""
    f_in, f_out = freq[i_in], freq[i_out]
    m_in, m_out = magnitude[i_in], magnitude[i_out]
    if m_out == m_in:
        return float(f_in)
    return float(f_in + (VSWR2_LIMIT - m_in) * (f_out - f_in) / (m_out - m_in))


def vswr2_band(freq: np.ndarray, gamma: np.ndarray) -> tuple[float, float, float]:
    """Return (low_hz, high_hz, bandwidth_mhz) of the upper VSWR<2 lobe."""
    mag = np.abs(gamma)
    i = int(np.argmin(mag))
    lo = i
    while lo > 0 and mag[lo - 1] <= VSWR2_LIMIT:
        lo -= 1
    hi = i
    while hi < len(mag) - 1 and mag[hi + 1] <= VSWR2_LIMIT:
        hi += 1
    low = freq[0] if lo == 0 else _crossing(freq, mag, lo, lo - 1)
    high = freq[-1] if hi == len(mag) - 1 else _crossing(freq, mag, hi, hi + 1)
    return low, high, (high - low) / 1e6


def _status(value: float, low: float, high: float, sense: str) -> tuple[str, float]:
    if sense == "within":
        margin = min(value - low, high - value)
        return ("pass" if low <= value <= high else "fail"), margin
    # sense == "le": value must be <= high (low unused)
    margin = high - value
    return ("pass" if value <= high else "fail"), margin


def measured_quantities():
    """Load the S3P + results CSV and return all derived scalar quantities."""
    freqs, s, z0 = arr.read_touchstone(S3P)
    results = read_results()

    gamma = active_reflection(freqs, s)  # (nfreq, 3)
    gamma_db = 20.0 * np.log10(np.abs(gamma))
    passive_db = 20.0 * np.log10(np.abs(np.diagonal(s, axis1=1, axis2=2)))

    # Active band of each element and its minimum.
    active = []
    for index in range(arr.N_ELEMENTS):
        low, high, bw = vswr2_band(freqs, gamma[:, index])
        active.append(
            {
                "min_db": float(gamma_db[:, index].min()),
                "min_freq_ghz": float(freqs[np.argmin(gamma_db[:, index])] / 1e9),
                "band_low_ghz": low / 1e9,
                "band_high_ghz": high / 1e9,
                "bandwidth_mhz": bw,
                "value_3p70_db": float(gamma_db[np.argmin(np.abs(freqs - 3.70e9)), index]),
            }
        )

    # The AFS grid is adaptive and does not land exactly on the band edges.
    # Interpolate the complex active reflection densely so the worst value is
    # that of the exported curve, not of the nearest grid point.
    dense_freqs = np.linspace(BAND_LOW_HZ, BAND_HIGH_HZ, 6001)
    dense_gamma = np.array(
        [
            np.interp(dense_freqs, freqs, gamma[:, index].real)
            + 1j * np.interp(dense_freqs, freqs, gamma[:, index].imag)
            for index in range(arr.N_ELEMENTS)
        ]
    ).T
    dense_db = 20.0 * np.log10(np.abs(dense_gamma))
    worst_index = np.unravel_index(np.argmax(dense_db), dense_db.shape)
    worst_db = float(dense_db[worst_index])
    worst_freq = float(dense_freqs[worst_index[0]] / 1e9)
    worst_port = int(worst_index[1]) + 1
    edge_3p67 = [float(dense_db[0, index]) for index in range(arr.N_ELEMENTS)]
    edge_3p73 = [float(dense_db[-1, index]) for index in range(arr.N_ELEMENTS)]

    i370 = int(np.argmin(np.abs(freqs - 3.70e9)))
    s370 = s[i370]
    coupling = {
        "s21_db": float(20 * np.log10(abs(s370[1, 0]))),
        "s31_db": float(20 * np.log10(abs(s370[2, 0]))),
        "s32_db": float(20 * np.log10(abs(s370[2, 1]))),
    }

    # Incident-power gain: equal 1 V excitation, accepted power is the
    # denominator in proj.ant, so G_inc = G_acc * eta_mismatch.
    a = np.ones(arr.N_ELEMENTS) / np.sqrt(arr.N_ELEMENTS)
    gamma_equal = s370 @ a
    eta_mismatch = 1.0 - float(np.vdot(gamma_equal, gamma_equal).real)
    gain_acc = float(results["gain_3p70"]["value"])
    gain_inc = gain_acc + 10.0 * np.log10(eta_mismatch)
    g_element_eff = gain_inc - arr.ARRAY_FACTOR_DB

    return {
        "freqs": freqs,
        "z0": z0,
        "gamma_db": gamma_db,
        "passive_db": passive_db,
        "active": active,
        "worst_db": worst_db,
        "worst_freq_ghz": worst_freq,
        "worst_port": worst_port,
        "edge_3p67": edge_3p67,
        "edge_3p73": edge_3p73,
        "coupling": coupling,
        "gain_acc": gain_acc,
        "gain_inc": gain_inc,
        "eta_mismatch": eta_mismatch,
        "g_element_eff": g_element_eff,
        "efficiency": float(results["efficiency_3p70"]["value"]),
        "directivity": float(results["directivity_3p70"]["value"]),
        "hpbw": float(results["hpbw_phi0"]["value"]),
        "s11_band_low": float(results["s11_band_low"]["value"]),
        "s11_band_high": float(results["s11_band_high"]["value"]),
    }


def evaluate() -> tuple[list[dict], dict]:
    """Evaluate C1--C6 and return (criterion rows, measured quantities)."""
    m = measured_quantities()

    c1_low = arr.G_ARRAY_MEAS_DBI - 1.0
    c1_high = arr.G_ARRAY_MEAS_DBI + 1.0
    c2_low = arr.G_ARRAY_ASSUMED_DBI - 1.5
    c2_high = arr.G_ARRAY_ASSUMED_DBI + 1.5
    c6_low = arr.D_ARRAY_DBI - 1.0
    c6_high = arr.D_ARRAY_DBI + 1.0

    c1_acc_status, c1_acc_margin = _status(m["gain_acc"], c1_low, c1_high, "within")
    c1_inc_status, c1_inc_margin = _status(m["gain_inc"], c1_low, c1_high, "within")
    c2_acc_status, c2_acc_margin = _status(m["gain_acc"], c2_low, c2_high, "within")
    c2_inc_status, c2_inc_margin = _status(m["gain_inc"], c2_low, c2_high, "within")
    c3_status, c3_margin = _status(m["worst_db"], -np.inf, -10.0, "le")
    c4_worst = max(m["coupling"].values())
    c4_status, c4_margin = _status(c4_worst, -np.inf, -15.0, "le")
    c5_status, c5_margin = _status(m["hpbw"], 28.0, 40.0, "within")
    c6_status, c6_margin = _status(m["directivity"], c6_low, c6_high, "within")

    rows = [
        dict(
            criterion="C1",
            quantity="Gain reseau (puissance acceptee)",
            value=m["gain_acc"],
            unit="dBi",
            target=f"{arr.G_ARRAY_MEAS_DBI:.3f} +/- 1.0",
            status=c1_acc_status,
            margin_db=c1_acc_margin,
            note=(
                "Sortie ADS proj.ant; marge inferieure a l'incertitude "
                "de maillage (~0.5 dB) et de masse infinie (~1 dB)"
            ),
        ),
        dict(
            criterion="C1",
            quantity="Gain reseau (puissance incidente, reference optimiseur)",
            value=m["gain_inc"],
            unit="dBi",
            target=f"{arr.G_ARRAY_MEAS_DBI:.3f} +/- 1.0",
            status=c1_inc_status,
            margin_db=c1_inc_margin,
            note="G_acc + 10log10(1-|Sact|^2) a excitation egale",
        ),
        dict(
            criterion="C2",
            quantity="Gain reseau vs A11 (puissance acceptee)",
            value=m["gain_acc"],
            unit="dBi",
            target=f"{arr.G_ARRAY_ASSUMED_DBI:.3f} +/- 1.5",
            status=c2_acc_status,
            margin_db=c2_acc_margin,
            note="Marge faible",
        ),
        dict(
            criterion="C2",
            quantity="Gain reseau vs A11 (puissance incidente)",
            value=m["gain_inc"],
            unit="dBi",
            target=f"{arr.G_ARRAY_ASSUMED_DBI:.3f} +/- 1.5",
            status=c2_inc_status,
            margin_db=c2_inc_margin,
            note="Marge faible",
        ),
        dict(
            criterion="C3",
            quantity="Pire S11 actif sur 3.67-3.73 GHz",
            value=m["worst_db"],
            unit="dB",
            target="<= -10",
            status=c3_status,
            margin_db=c3_margin,
            note=(
                f"Pire valeur a {m['worst_freq_ghz']:.3f} GHz sur le port "
                f"P{m['worst_port']}; echec domine par la bande etroite de "
                "l'element, pas par le couplage (analyse post-hoc)"
            ),
        ),
        dict(
            criterion="C4",
            quantity="Pire couplage |S21|,|S31|,|S32| a 3.70 GHz",
            value=c4_worst,
            unit="dB",
            target="<= -15",
            status=c4_status,
            margin_db=c4_margin,
            note="Indicatif; passif, sans ponderation de ports",
        ),
        dict(
            criterion="C5",
            quantity="HPBW dans le plan du reseau (phi=0)",
            value=m["hpbw"],
            unit="deg",
            target="34 +/- 6",
            status=c5_status,
            margin_db=c5_margin,
            note="Indicatif; coupe proj.fff",
        ),
        dict(
            criterion="C6",
            quantity="Directivite du reseau",
            value=m["directivity"],
            unit="dBi",
            target=f"{arr.D_ARRAY_DBI:.3f} +/- 1.0",
            status=c6_status,
            margin_db=c6_margin,
            note="Indicatif; ideal G_el + 10log10(3) non atteint",
        ),
    ]
    return rows, m


def write_csv(rows: list[dict], m: dict) -> None:
    with OUT_CSV.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["category", "item", "value", "unit", "target", "status", "note"]
        )
        for row in rows:
            writer.writerow(
                [
                    "criterion",
                    row["criterion"],
                    f"{row['value']:.6g}",
                    row["unit"],
                    row["target"],
                    row["status"],
                    row["note"],
                ]
            )
        derived = [
            ("derived", "gain_accepted_dbi", m["gain_acc"], "dBi"),
            ("derived", "gain_incident_dbi", m["gain_inc"], "dBi"),
            ("derived", "mismatch_efficiency", 100.0 * m["eta_mismatch"], "%"),
            ("derived", "g_element_effective_dbi", m["g_element_eff"], "dBi"),
            ("derived", "efficiency", m["efficiency"], "%"),
            ("derived", "passive_s11_band_mhz",
             1e3 * (m["s11_band_high"] - m["s11_band_low"]), "MHz"),
            ("derived", "s21_3p70_db", m["coupling"]["s21_db"], "dB"),
            ("derived", "s31_3p70_db", m["coupling"]["s31_db"], "dB"),
            ("derived", "s32_3p70_db", m["coupling"]["s32_db"], "dB"),
        ]
        for index, element in enumerate(m["active"], start=1):
            derived += [
                ("derived", f"sact{index}_3p70_db", element["value_3p70_db"], "dB"),
                ("derived", f"sact{index}_3p67_db", m["edge_3p67"][index - 1], "dB"),
                ("derived", f"sact{index}_3p73_db", m["edge_3p73"][index - 1], "dB"),
                ("derived", f"sact{index}_band_mhz", element["bandwidth_mhz"], "MHz"),
                ("derived", f"sact{index}_band_low_ghz", element["band_low_ghz"], "GHz"),
                ("derived", f"sact{index}_band_high_ghz", element["band_high_ghz"], "GHz"),
            ]
        for category, item, value, unit in derived:
            writer.writerow([category, item, f"{value:.6g}", unit, "", "", ""])


def summary_lines(m: dict) -> list[str]:
    return [
        f"Points Touchstone      : {len(m['freqs'])} (Z0 = {m['z0']:.1f} ohm)",
        f"Bande S11 passive      : {m['s11_band_low']:.6f}-{m['s11_band_high']:.6f} GHz "
        f"({1e3 * (m['s11_band_high'] - m['s11_band_low']):.2f} MHz)",
        "S11 actif a 3.70 GHz   : "
        + " / ".join(f"{e['value_3p70_db']:.2f}" for e in m["active"])
        + " dB",
        "Bande active VSWR<2    : "
        + " / ".join(f"{e['bandwidth_mhz']:.2f}" for e in m["active"])
        + " MHz",
        f"Pire S11 actif fenetre : {m['worst_db']:.2f} dB a "
        f"{m['worst_freq_ghz']:.3f} GHz (P{m['worst_port']})",
        f"Gain accepte / incident: {m['gain_acc']:.4f} / {m['gain_inc']:.4f} dBi",
        f"G_el effectif (N=3)    : {m['g_element_eff']:.4f} dBi",
        f"Directivite / HPBW     : {m['directivity']:.4f} dBi / {m['hpbw']:.3f} deg",
    ]


def run() -> None:
    if not S3P.exists() or not RESULTS_CSV.exists():
        print("Array ADS exports not found; measured evaluation skipped.")
        return
    rows, m = evaluate()
    write_csv(rows, m)
    print("=" * 72)
    print("M8 -- ADS 2017 ARRAY RESULTS vs PRE-REGISTERED CRITERIA")
    print("=" * 72)
    for line in summary_lines(m):
        print(line)
    print("-" * 72)
    for row in rows:
        print(
            f"  {row['criterion']}  {row['quantity'][:44]:44s} "
            f"{row['value']:8.3f} {row['unit']:4s}  {row['status']}"
        )
    print(f"CSV -> {OUT_CSV}")
    print("=" * 72)


if __name__ == "__main__":
    run()
