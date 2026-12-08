"""Three-element H-plane patch array at 3.7 GHz -- Python side only.

This module prepares the ADS 2017 array validation:

* geometry and port map for three identical inset-fed patches spaced by
  ``lambda/2`` along x (H-plane);
* the expected array gain, directivity and half-power beamwidth, assuming
  ideal coherent combining;
* the complex active-reflection formulas used to read the ``3x3`` S-matrix;
* a minimal Touchstone (``.s3p``) reader used later to cross-check the ADS
  Data Display values;
* the pre-registered acceptance criteria (C1..C6).

It does **not** simulate the array.  The EM results must come from ADS 2017.
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from ads.design import (
    FINAL_ADS_D_DBI,
    FINAL_ADS_G_DBI,
    FINAL_ADS_H_M,
    FINAL_ADS_L_M,
    FINAL_ADS_Y_M,
    patch_width,
)
from config.parameters import C0, CSV_DIR, FIGURES_DIR, FREQ_HZ, SPACING_MIN

# ---------------------------------------------------------------------------
# Geometry (option A: generic dielectric, h = 0.635 mm)
# ---------------------------------------------------------------------------
N_ELEMENTS = 3
SPACING_M = SPACING_MIN                 # lambda/2 = 40.512 mm
BOARD_W_M = 130e-3
BOARD_H_M = 70e-3
PATCH_W_M = patch_width()               # 26.54 mm
PATCH_L_M = FINAL_ADS_L_M               # 21.16 mm, ADS final
FEED_W_M = 1.68e-3                      # validated 50 ohm line width
NOTCH_W_M = 2.28e-3                     # feed + 2 x 0.30 mm gap
INSET_M = FINAL_ADS_Y_M                 # 7.40 mm, not tuned
SUBSTRATE_H_M = FINAL_ADS_H_M           # 0.635 mm (25 mil)
ER = 3.66
TAN_DELTA_DESIGN = 3.7e-3               # design value; ADS capture does not show it
COPPER_M = 35e-6

# ---------------------------------------------------------------------------
# Measured single-patch values (ADS 2017) used as references
# ---------------------------------------------------------------------------
G_EL_MEAS_DBI = FINAL_ADS_G_DBI         # 4.70478 dBi
G_EL_ASSUMED_DBI = 5.0                  # optimisation assumption A11
D_EL_DBI = FINAL_ADS_D_DBI              # 6.69133 dBi

ARRAY_FACTOR_DB = 10.0 * np.log10(N_ELEMENTS)
G_ARRAY_MEAS_DBI = G_EL_MEAS_DBI + ARRAY_FACTOR_DB
G_ARRAY_ASSUMED_DBI = G_EL_ASSUMED_DBI + ARRAY_FACTOR_DB
D_ARRAY_DBI = D_EL_DBI + ARRAY_FACTOR_DB


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------
def element_centers() -> np.ndarray:
    """Return the x coordinates of the three patch centres (m)."""
    offsets = np.arange(N_ELEMENTS) - (N_ELEMENTS - 1) / 2.0
    return BOARD_W_M / 2.0 + offsets * SPACING_M


def port_positions() -> np.ndarray:
    """Return ``(x, y)`` of the three feed ports at the board edge (m)."""
    return np.column_stack([element_centers(), np.zeros(N_ELEMENTS)])


def patch_edges() -> list[dict[str, float]]:
    """Return the patch and feed extents for each element (m)."""
    rows = []
    patch_bottom = BOARD_H_M / 2.0 - PATCH_L_M / 2.0
    for cx in element_centers():
        rows.append(
            {
                "x_center": float(cx),
                "x_left": float(cx - PATCH_W_M / 2.0),
                "x_right": float(cx + PATCH_W_M / 2.0),
                "y_bottom": float(patch_bottom),
                "y_top": float(patch_bottom + PATCH_L_M),
                "feed_top": float(patch_bottom + INSET_M),
            }
        )
    return rows


# ---------------------------------------------------------------------------
# Active reflection and array factor
# ---------------------------------------------------------------------------
def active_reflection(
    s_matrix: np.ndarray, phases_deg: tuple[float, float, float] = (0.0, 0.0, 0.0)
) -> np.ndarray:
    """Complex active reflection coefficient of each element.

    With incident waves ``a_j = exp(j phi_j)`` at the three ports, the active
    reflection seen by element ``i`` is ``Gamma_i = sum_j S_ij a_j``.  For equal
    excitation (all phases zero) this reduces to the row sums
    ``S_i1 + S_i2 + S_i3``.

    Parameters
    ----------
    s_matrix
        ``3x3`` complex S-matrix at one frequency.
    phases_deg
        Incident phase of each port, in degrees.
    """
    s = np.asarray(s_matrix, dtype=complex)
    if s.shape != (N_ELEMENTS, N_ELEMENTS):
        raise ValueError(f"expected a {N_ELEMENTS}x{N_ELEMENTS} matrix, got {s.shape}")
    phases = np.deg2rad(np.asarray(phases_deg, dtype=float))
    if phases.shape != (N_ELEMENTS,):
        raise ValueError("phases_deg must contain three angles")
    return s @ np.exp(1j * phases)


def active_reflection_db(gamma: np.ndarray) -> np.ndarray:
    """Convert an active reflection coefficient to dB (20 log10 |Gamma|)."""
    return 20.0 * np.log10(np.abs(gamma))


def active_vswr(gamma: np.ndarray) -> np.ndarray:
    """Active VSWR from the active reflection coefficient."""
    magnitude = np.abs(gamma)
    return (1.0 + magnitude) / (1.0 - magnitude)


def array_factor(
    theta_deg: np.ndarray,
    steer_deg: float = 0.0,
    n: int = N_ELEMENTS,
    d_m: float = SPACING_M,
    f_hz: float = FREQ_HZ,
) -> np.ndarray:
    """Complex array factor of a uniform linear array along x.

    ``theta`` is measured from broadside in the plane containing the array.
    The progressive phase is set for a beam steered to ``steer_deg``.
    """
    theta = np.deg2rad(np.asarray(theta_deg, dtype=float))
    k0 = 2.0 * np.pi * f_hz / C0
    psi = k0 * d_m * (np.sin(theta) - np.sin(np.deg2rad(steer_deg)))
    indices = np.arange(n)
    return np.exp(1j * np.outer(psi, indices)).sum(axis=1) / n


def array_factor_db(theta_deg: np.ndarray, **kwargs) -> np.ndarray:
    """Normalised array factor in dB."""
    return 20.0 * np.log10(np.abs(array_factor(theta_deg, **kwargs)))


def hpbw_deg(**kwargs) -> float:
    """Half-power beamwidth (deg) of the array factor around broadside."""
    theta = np.linspace(-90.0, 90.0, 180_001)
    pattern = array_factor_db(theta, **kwargs)
    peak_index = int(np.argmax(pattern))
    target = pattern[peak_index] - 3.0
    left = np.where(pattern[:peak_index] <= target)[0]
    right = np.where(pattern[peak_index:] <= target)[0]
    if len(left) == 0 or len(right) == 0:
        return float("nan")
    i_left = left[-1]
    i_right = right[0] + peak_index
    # linear interpolation of the -3 dB crossing
    t_left = np.interp(target, [pattern[i_left], pattern[i_left + 1]],
                       [theta[i_left], theta[i_left + 1]])
    t_right = np.interp(target, [pattern[i_right], pattern[i_right - 1]],
                        [theta[i_right], theta[i_right - 1]])
    return float(t_right - t_left)


# ---------------------------------------------------------------------------
# Minimal Touchstone reader for the 3-port array
# ---------------------------------------------------------------------------
def read_touchstone(path: str | Path) -> tuple[np.ndarray, np.ndarray, float]:
    """Read a 3-port Touchstone file (RI, MA or DB; HZ..GHZ).

    Returns ``(frequencies_hz, s_matrix, z0)`` with ``s_matrix`` shaped
    ``(n_freq, 3, 3)``.  Touchstone 1.0 stores the full matrix row-major for
    three ports.
    """
    lines = []
    option = None
    for raw in Path(path).read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.split("!", 1)[0].strip()
        if not line:
            continue
        if line.startswith("#"):
            option = line
            continue
        lines.append(line)
    if option is None:
        raise ValueError("Touchstone option line (#) not found")

    tokens = option[1:].split()
    freq_unit = "ghz"
    data_format = "ma"
    z0 = 50.0
    i = 0
    while i < len(tokens):
        token = tokens[i].lower()
        if token in ("hz", "khz", "mhz", "ghz"):
            freq_unit = token
        elif token in ("ri", "ma", "db"):
            data_format = token
        elif token == "r" and i + 1 < len(tokens):
            z0 = float(tokens[i + 1])
            i += 1
        i += 1

    scale = {"hz": 1.0, "khz": 1e3, "mhz": 1e6, "ghz": 1e9}[freq_unit]
    values = [float(token) for line in lines for token in line.split()]
    block = 1 + 2 * N_ELEMENTS * N_ELEMENTS
    if len(values) % block:
        raise ValueError(f"data size {len(values)} is not a multiple of {block}")

    freqs = []
    matrices = []
    for start in range(0, len(values), block):
        chunk = values[start : start + block]
        freqs.append(chunk[0] * scale)
        pairs = np.asarray(chunk[1:]).reshape(N_ELEMENTS, N_ELEMENTS, 2)
        if data_format == "ri":
            matrix = pairs[..., 0] + 1j * pairs[..., 1]
        else:
            magnitude = pairs[..., 0]
            if data_format == "db":
                magnitude = 10.0 ** (magnitude / 20.0)
            matrix = magnitude * np.exp(1j * np.deg2rad(pairs[..., 1]))
        matrices.append(matrix)
    return np.asarray(freqs), np.asarray(matrices), z0


# ---------------------------------------------------------------------------
# Pre-registered criteria
# ---------------------------------------------------------------------------
CRITERIA = [
    (
        "C1",
        "Gain reseau vs element mesure",
        f"{G_ARRAY_MEAS_DBI:.2f} +/- 1.0",
        "dBi",
        "G_el,mes + 10log10(3) = 9.47 dBi",
    ),
    (
        "C2",
        "Gain reseau vs hypothese d'optimisation",
        f"{G_ARRAY_ASSUMED_DBI:.2f} +/- 1.5",
        "dBi",
        "N x G_el = 9.77 dBi (A11)",
    ),
    (
        "C3",
        "S11 actif des 3 elements",
        "<= -10",
        "dB",
        "3.67-3.73 GHz, complexe, Data Display",
    ),
    (
        "C4",
        "Couplage mutuel |S21|,|S31|,|S32|",
        "<= -15",
        "dB",
        "a 3.70 GHz, indicatif",
    ),
    (
        "C5",
        "HPBW dans le plan du reseau (phi=0)",
        "34 +/- 6",
        "deg",
        "total pattern estimate; AF alone = 36.1 deg",
    ),
    (
        "C6",
        "Directivite du reseau",
        f"{D_ARRAY_DBI:.1f} +/- 1.0",
        "dBi",
        "indicatif",
    ),
]


# ---------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------
def _plot_layout() -> None:
    board_w = BOARD_W_M * 1e3
    board_h = BOARD_H_M * 1e3
    patch_w = PATCH_W_M * 1e3
    patch_l = PATCH_L_M * 1e3
    feed_w = FEED_W_M * 1e3
    notch_w = NOTCH_W_M * 1e3
    inset = INSET_M * 1e3
    spacing = SPACING_M * 1e3
    edges = patch_edges()

    fig, ax = plt.subplots(figsize=(9.2, 5.6))
    ax.add_patch(
        Rectangle((0, 0), board_w, board_h, facecolor="#eaf1f8", edgecolor="k", lw=1.0)
    )

    for index, edge in enumerate(edges, start=1):
        x_left = edge["x_left"] * 1e3
        y_bottom = edge["y_bottom"] * 1e3
        x_center = edge["x_center"] * 1e3
        ax.add_patch(
            Rectangle(
                (x_left, y_bottom),
                patch_w,
                patch_l,
                facecolor="#b87333",
                edgecolor="k",
                lw=0.9,
            )
        )
        ax.add_patch(
            Rectangle(
                (x_center - notch_w / 2.0, y_bottom),
                notch_w,
                inset,
                facecolor="#eaf1f8",
                edgecolor="k",
                lw=0.7,
            )
        )
        ax.add_patch(
            Rectangle(
                (x_center - feed_w / 2.0, 0.0),
                feed_w,
                y_bottom + inset,
                facecolor="#b87333",
                edgecolor="k",
                lw=0.7,
            )
        )
        ax.plot([x_center], [0.0], marker="s", ms=5, color="C3", zorder=5)
        ax.text(x_center, -4.0, f"P{index}", color="C3", fontsize=8, ha="center")
        ax.text(
            x_center,
            y_bottom + patch_l + 9.0,
            f"Élément {index}",
            fontsize=8,
            ha="center",
        )

    # spacing arrow between element 1 and element 2
    y_arrow = board_h + 4.0
    ax.annotate(
        "",
        xy=(edges[0]["x_center"] * 1e3, y_arrow),
        xytext=(edges[1]["x_center"] * 1e3, y_arrow),
        arrowprops=dict(arrowstyle="<->", color="C0"),
    )
    ax.text(
        (edges[0]["x_center"] + edges[1]["x_center"]) * 0.5e3,
        y_arrow + 2.0,
        f"d = {spacing:.2f} mm = λ/2",
        color="C0",
        fontsize=8,
        ha="center",
    )

    # W and L on the middle patch
    mid = edges[1]
    x_mid = mid["x_center"] * 1e3
    y_bottom_mid = mid["y_bottom"] * 1e3
    ax.annotate(
        "",
        xy=(x_mid - patch_w / 2.0, y_bottom_mid + patch_l + 2.5),
        xytext=(x_mid + patch_w / 2.0, y_bottom_mid + patch_l + 2.5),
        arrowprops=dict(arrowstyle="<->", color="C2"),
    )
    ax.text(
        x_mid,
        y_bottom_mid + patch_l + 4.2,
        f"W = {patch_w:.2f} mm",
        color="C2",
        fontsize=7,
        ha="center",
    )
    ax.annotate(
        "",
        xy=(x_mid - patch_w / 2.0 - 2.0, y_bottom_mid),
        xytext=(x_mid - patch_w / 2.0 - 2.0, y_bottom_mid + patch_l),
        arrowprops=dict(arrowstyle="<->", color="C2"),
    )
    ax.text(
        x_mid - patch_w / 2.0 - 3.5,
        y_bottom_mid + patch_l / 2.0,
        f"L = {patch_l:.2f} mm",
        color="C2",
        fontsize=7,
        ha="right",
        va="center",
        rotation=90,
    )

    # board dimensions
    ax.annotate(
        "",
        xy=(0.0, -7.0),
        xytext=(board_w, -7.0),
        arrowprops=dict(arrowstyle="<->", color="#555555"),
    )
    ax.text(board_w / 2.0, -9.5, f"substrat {board_w:.0f} mm", fontsize=8, ha="center")
    ax.annotate(
        "",
        xy=(board_w + 4.0, 0.0),
        xytext=(board_w + 4.0, board_h),
        arrowprops=dict(arrowstyle="<->", color="#555555"),
    )
    ax.text(
        board_w + 5.5,
        board_h / 2.0,
        f"{board_h:.0f} mm",
        fontsize=8,
        rotation=90,
        va="center",
    )

    ax.set_xlim(-10.0, board_w + 12.0)
    ax.set_ylim(-13.0, board_h + 12.0)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title(
        "Réseau 3 éléments dans le plan H (d = λ/2 = 40,51 mm)\n"
        f"Implantation prévue — Python, non une capture ADS (h = {SUBSTRATE_H_M * 1e3:.3f} mm)",
        fontsize=10,
    )
    handles = [
        Rectangle((0, 0), 1, 1, facecolor="#b87333", edgecolor="k", label="Patch / ligne 50 Ω"),
        Rectangle((0, 0), 1, 1, facecolor="#eaf1f8", edgecolor="k", label="Substrat / encoche"),
        plt.Line2D([], [], marker="s", ls="", color="C3", label="Port TML 50 Ω"),
    ]
    ax.legend(handles=handles, loc="upper right", fontsize=7, framealpha=0.9)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig21_array_layout.png", dpi=200)
    plt.close(fig)


def _plot_array_factor() -> None:
    theta = np.linspace(-90.0, 90.0, 4001)
    pattern = array_factor_db(theta)
    hpbw = hpbw_deg()

    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    ax.plot(theta, pattern, color="C0", lw=1.6, label="Facteur de réseau")
    ax.axhline(-3.0, color="C3", ls="--", lw=0.9, label="-3 dB")
    if np.isfinite(hpbw):
        ax.axvline(-hpbw / 2.0, color="C3", ls=":", lw=0.8)
        ax.axvline(hpbw / 2.0, color="C3", ls=":", lw=0.8)
        ax.annotate(
            f"HPBW = {hpbw:.1f}°",
            xy=(0.0, -3.0),
            xytext=(0.0, -8.0),
            ha="center",
            fontsize=8,
            color="C3",
        )
    ax.set_xlim(-90.0, 90.0)
    ax.set_ylim(-30.0, 1.0)
    ax.set_xlabel("θ dans le plan du réseau (°)")
    ax.set_ylabel("|AF| normalisé (dB)")
    ax.set_title(
        "Facteur de réseau prévu (3 éléments, d = λ/2)\n"
        "Prédiction Python — non une simulation EM",
        fontsize=10,
    )
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig22_array_factor_prediction.png", dpi=200)
    plt.close(fig)


# ---------------------------------------------------------------------------
# CSV and console report
# ---------------------------------------------------------------------------
def _write_csv(hpbw: float) -> None:
    rows = [
        ("geometry", "frequency", f"{FREQ_HZ:.6g}", "Hz", ""),
        ("geometry", "n_elements", N_ELEMENTS, "-", ""),
        ("geometry", "spacing", f"{SPACING_M:.9g}", "m", "lambda/2"),
        ("geometry", "board_width", f"{BOARD_W_M:.9g}", "m", ""),
        ("geometry", "board_height", f"{BOARD_H_M:.9g}", "m", ""),
        ("geometry", "substrate_height", f"{SUBSTRATE_H_M:.9g}", "m", "25 mil"),
        ("geometry", "er", f"{ER:.6g}", "-", ""),
        ("geometry", "tan_delta_design", f"{TAN_DELTA_DESIGN:.6g}", "-",
         "design value; not visible in the ADS capture"),
        ("geometry", "patch_width", f"{PATCH_W_M:.9g}", "m", "unchanged"),
        ("geometry", "patch_length", f"{PATCH_L_M:.9g}", "m", "ADS final"),
        ("geometry", "notch_width", f"{NOTCH_W_M:.9g}", "m", ""),
        ("geometry", "inset_depth", f"{INSET_M:.9g}", "m", "not tuned"),
        ("geometry", "feed_width", f"{FEED_W_M:.9g}", "m", "50 ohm"),
        ("geometry", "port_y", "0", "m", "board edge"),
    ]
    for index, x_center in enumerate(element_centers(), start=1):
        rows.append(("geometry", f"x{index}", f"{x_center:.9g}", "m", f"port P{index}"))
    rows += [
        ("expected", "g_element_measured", f"{G_EL_MEAS_DBI:.6g}", "dBi",
         "ADS 2017 single patch"),
        ("expected", "g_element_assumed", f"{G_EL_ASSUMED_DBI:.6g}", "dBi", "A11"),
        ("expected", "array_factor", f"{ARRAY_FACTOR_DB:.6g}", "dB", "10 log10(3)"),
        ("expected", "g_array_from_measured", f"{G_ARRAY_MEAS_DBI:.6g}", "dBi",
         "ideal combining, no active mismatch"),
        ("expected", "g_array_from_assumed", f"{G_ARRAY_ASSUMED_DBI:.6g}", "dBi",
         "ideal combining, no active mismatch"),
        ("expected", "d_element", f"{D_EL_DBI:.6g}", "dBi", "ADS 2017"),
        ("expected", "d_array", f"{D_ARRAY_DBI:.6g}", "dBi", "ideal combining"),
        ("expected", "hpbw_af_only", f"{hpbw:.3f}", "deg",
         "array factor only; exact for N = 3"),
        ("expected", "hpbw_total_estimate", "34.0", "deg",
         "cos(theta) element pattern; indicative"),
        ("expected", "coupling", "-15 to -20", "dB", "indicative order only"),
        ("expected", "active_s11", "-16.96/-11.18/-16.69", "dB",
         "measured at 3.70 GHz; see results/csv/m8_array_validation.csv"),
    ]
    for criterion, label, threshold, unit, note in CRITERIA:
        rows.append(("criterion", criterion, threshold, unit, f"{label}; {note}"))

    with (CSV_DIR / "m7_array_design.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["category", "parameter", "value", "unit", "note"])
        writer.writerows(rows)


def run() -> None:
    hpbw = hpbw_deg()
    centers = element_centers() * 1e3

    print("=" * 72)
    print("M7 -- 3-ELEMENT H-PLANE ARRAY (ADS 2017 validation, Python side)")
    print("=" * 72)
    print(f"Frequency            : {FREQ_HZ / 1e9:.3f} GHz")
    print(f"Elements / spacing   : {N_ELEMENTS} / {SPACING_M * 1e3:.3f} mm (lambda/2)")
    print(f"Board                : {BOARD_W_M * 1e3:.0f} x {BOARD_H_M * 1e3:.0f} mm")
    print(f"Substrate            : generic dielectric, er = {ER}, "
          f"h = {SUBSTRATE_H_M * 1e3:.3f} mm")
    print(f"Element centres x    : " + ", ".join(f"{x:.3f}" for x in centers) + " mm")
    print(f"Patch W x L          : {PATCH_W_M * 1e3:.2f} x {PATCH_L_M * 1e3:.2f} mm")
    print(f"Feed / notch / y     : {FEED_W_M * 1e3:.2f} / {NOTCH_W_M * 1e3:.2f} / "
          f"{INSET_M * 1e3:.2f} mm")
    print("-" * 72)
    print("Expected values (ideal coherent combining, no active mismatch):")
    print(f"  Array factor       : {ARRAY_FACTOR_DB:.2f} dB")
    print(f"  G array (measured) : {G_ARRAY_MEAS_DBI:.2f} dBi "
          f"(4.70 + {ARRAY_FACTOR_DB:.2f})")
    print(f"  G array (assumed)  : {G_ARRAY_ASSUMED_DBI:.2f} dBi "
          f"(5.00 + {ARRAY_FACTOR_DB:.2f})")
    print(f"  D array            : {D_ARRAY_DBI:.2f} dBi")
    print(f"  HPBW (AF only)     : {hpbw:.1f} deg")
    print("  Active S11         : -16.96/-11.18/-16.69 dB at 3.70 GHz (measured)")
    print("-" * 72)
    print("Pre-registered criteria:")
    for criterion, label, threshold, unit, _ in CRITERIA:
        print(f"  {criterion}: {label:46s} {threshold} {unit}")
    print("=" * 72)

    _write_csv(hpbw)
    _plot_layout()
    _plot_array_factor()
    print(f"CSV    -> {CSV_DIR / 'm7_array_design.csv'}")
    print(f"Figure -> {FIGURES_DIR / 'fig21_array_layout.png'}")
    print(f"Figure -> {FIGURES_DIR / 'fig22_array_factor_prediction.png'}")


if __name__ == "__main__":
    run()
