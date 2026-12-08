"""M1 baseline experiment.

Reproduces the reference configuration of the specification, evaluates
Scenario A (BTS, 50 m) and Scenario B (UE, 2 cm), saves the numerical
results and produces the first four figures.

Run from the project root::

    python main.py baseline
"""
from __future__ import annotations

import csv

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

from config.materials import TISSUES
from config.parameters import (
    BANDWIDTH_HZ,
    CSV_DIR,
    FIGURES_DIR,
    KB,
    NEAR_FIELD_BOUNDARY,
    NOISE_FIGURE_DB,
    P_INTERFERENCE_W,
    REFERENCE,
    SCENARIO_A,
    SCENARIO_B,
    SIR_DB_REF,
    SPACING_MIN,
    T0_K,
    WAVELENGTH,
)
from experiments.common import reference_values, scenario_exposure
from models.antenna_array import (
    array_gain_db,
    hpbw_rad,
    normalized_array_factor,
    steering_phases,
    ula_positions,
)
from models.head_model import solve_layers
from models.propagation import (
    eirp_w,
    free_space_power_density,
    friis_received_power,
    incident_e_field_peak,
)
from models.sar import averaged_sar_10g, peak_sar, sar_profile

LAYER_COLORS = ["#f4a6a6", "#f7d08a", "#b8c9a3", "#9ecae1", "#c9b3d9"]
LIMIT_SAR = 2.0


def _layer_bounds_m() -> np.ndarray:
    bounds = [0.0]
    for tissue in TISSUES:
        if tissue.is_semi_infinite:
            break
        bounds.append(bounds[-1] + tissue.thickness_m)
    return np.asarray(bounds)


def _shade_layers(ax, z_max_m: float) -> None:
    bounds = _layer_bounds_m()
    for i in range(len(TISSUES)):
        left = bounds[i] * 1e3
        right = (bounds[i + 1] if i + 1 < len(bounds) else z_max_m) * 1e3
        ax.axvspan(left, right, color=LAYER_COLORS[i], alpha=0.35, lw=0)


def _layer_handles():
    return [
        Patch(facecolor=LAYER_COLORS[i], alpha=0.5, label=TISSUES[i].label)
        for i in range(len(TISSUES))
    ]


def _reference_values() -> dict[str, float]:
    return reference_values()


def _scenario_exposure(scenario, g_tx_dbi: float):
    return scenario_exposure(scenario, g_tx_dbi)


def _write_reference_csv(values: dict[str, float]) -> None:
    path = CSV_DIR / "m1_reference.csv"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["quantity", "value", "unit"])
        units = {
            "wavelength_m": "m",
            "spacing_min_m": "m",
            "near_field_m": "m",
            "power_density_a_w_m2": "W/m^2",
            "incident_field_a_v_m": "V/m",
            "received_power_a_w": "W",
            "eirp_a_w": "W",
            "noise_power_w": "W",
            "interference_power_w": "W",
            "sinr_ref_db": "dB",
            "rate_ref_bps": "bit/s",
            "sinr_min_linear": "-",
            "sinr_min_db": "dB",
            "rate_with_margin_bps": "bit/s",
        }
        for key, value in values.items():
            writer.writerow([key, f"{value:.12g}", units[key]])


def _write_profiles_csv(exposure_a, exposure_b) -> None:
    path = CSV_DIR / "m1_profiles.csv"
    solution_a = exposure_a["solution"]
    solution_b = exposure_b["solution"]
    sar_a = sar_profile(solution_a)
    sar_b = sar_profile(solution_b)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["z_mm", "layer", "E_a_v_m", "sar_a_w_kg", "E_b_v_m", "sar_b_w_kg"]
        )
        for k in range(solution_a.z.size):
            layer = TISSUES[solution_a.layer_index[k]].name
            writer.writerow(
                [
                    f"{solution_a.z[k] * 1e3:.6f}",
                    layer,
                    f"{abs(solution_a.e_field[k]):.9g}",
                    f"{sar_a[k]:.9g}",
                    f"{abs(solution_b.e_field[k]):.9g}",
                    f"{sar_b[k]:.9g}",
                ]
            )


def _plot_array_geometry() -> None:
    n = REFERENCE.n_elements
    positions = ula_positions(n)
    fig, ax = plt.subplots(figsize=(8.0, 2.4))
    ax.stem(positions * 1e2, np.ones(n), basefmt=" ", linefmt="C0-", markerfmt="C0o")
    ax.set_xlabel("Position le long du réseau (cm)")
    ax.set_yticks([])
    ax.set_ylim(0.0, 1.4)
    ax.set_title(
        f"Géométrie du réseau : N = {n}, d = λ/2 = {SPACING_MIN * 1e2:.2f} cm, "
        f"ouverture = {(n - 1) * SPACING_MIN * 1e2:.2f} cm"
    )
    ax.annotate(
        "",
        xy=(positions[1] * 1e2, 1.15),
        xytext=(positions[0] * 1e2, 1.15),
        arrowprops=dict(arrowstyle="<->", color="C3"),
    )
    ax.text(
        0.5 * (positions[0] + positions[1]) * 1e2,
        1.22,
        "d = λ/2",
        ha="center",
        color="C3",
        fontsize=9,
    )
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig01_array_geometry.png", dpi=200)
    plt.close(fig)


def _plot_fields(exposure_a, exposure_b) -> None:
    z_max = max(exposure_a["solution"].z[-1], exposure_b["solution"].z[-1])
    fig, (ax_detail, ax_full) = plt.subplots(
        1, 2, figsize=(11.0, 4.6), gridspec_kw={"width_ratios": [1.0, 1.25]}, sharey=True
    )
    for ax in (ax_detail, ax_full):
        _shade_layers(ax, z_max)
        ax.semilogy(
            exposure_a["solution"].z * 1e3,
            np.abs(exposure_a["solution"].e_field),
            color="C0",
        )
        ax.semilogy(
            exposure_b["solution"].z * 1e3,
            np.abs(exposure_b["solution"].e_field),
            color="C1",
        )
        ax.grid(True, which="both", alpha=0.25)
    ax_detail.set_xlim(0.0, 18.0)
    ax_full.set_xlim(0.0, z_max * 1e3)
    ax_detail.set_xlabel("Profondeur (mm) — détail des tissus")
    ax_full.set_xlabel("Profondeur (mm) — profil complet")
    ax_detail.set_ylabel("|E(z)| (V/m)")
    handles = [
        Line2D([], [], color="C0", label="Scénario A (BTS, 20 W, 50 m)"),
        Line2D([], [], color="C1", label="Scénario B (UE, 0,2 W, 2 cm)"),
    ] + _layer_handles()
    ax_full.legend(handles=handles, loc="lower left", fontsize=7, framealpha=0.9)
    fig.suptitle("Champ électrique dans le modèle de tête à cinq couches")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig02_field_distribution.png", dpi=200)
    plt.close(fig)


def _plot_sar(exposure_a, exposure_b) -> None:
    z_max = max(exposure_a["solution"].z[-1], exposure_b["solution"].z[-1])
    sar_a = np.maximum(sar_profile(exposure_a["solution"]), 1e-12)
    sar_b = np.maximum(sar_profile(exposure_b["solution"]), 1e-12)
    fig, (ax_detail, ax_full) = plt.subplots(
        1, 2, figsize=(11.0, 4.6), gridspec_kw={"width_ratios": [1.0, 1.25]}, sharey=True
    )
    for ax in (ax_detail, ax_full):
        _shade_layers(ax, z_max)
        ax.semilogy(exposure_a["solution"].z * 1e3, sar_a, color="C0")
        ax.semilogy(exposure_b["solution"].z * 1e3, sar_b, color="C1")
        ax.axhline(LIMIT_SAR, color="C3", ls="--", lw=1.2)
        ax.grid(True, which="both", alpha=0.25)
    ax_detail.set_xlim(0.0, 18.0)
    ax_full.set_xlim(0.0, z_max * 1e3)
    ax_detail.set_xlabel("Profondeur (mm) — détail des tissus")
    ax_full.set_xlabel("Profondeur (mm) — profil complet")
    ax_detail.set_ylabel("SAR(z) (W/kg)")
    handles = [
        Line2D([], [], color="C0", label=f"Scénario A (crête {exposure_a['peak_sar']:.2e} W/kg)"),
        Line2D([], [], color="C1", label=f"Scénario B (crête {exposure_b['peak_sar']:.2f} W/kg)"),
        Line2D([], [], color="C3", ls="--", label="Limite ponctuelle 2 W/kg"),
    ] + _layer_handles()
    ax_full.legend(handles=handles, loc="lower left", fontsize=7, framealpha=0.9)
    fig.suptitle("SAR local dans le modèle de tête à cinq couches")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig03_sar_distribution.png", dpi=200)
    plt.close(fig)


def _plot_pattern() -> None:
    n = REFERENCE.n_elements
    theta = np.deg2rad(np.linspace(-90.0, 90.0, 2001))
    amplitudes = np.ones(n)
    broadside = normalized_array_factor(theta, amplitudes, np.zeros(n))
    steered = normalized_array_factor(theta, amplitudes, steering_phases(n, np.deg2rad(30.0)))
    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    ax.plot(np.rad2deg(theta), 20.0 * np.log10(np.maximum(broadside, 1e-6)), label="Axe du réseau")
    ax.plot(np.rad2deg(theta), 20.0 * np.log10(np.maximum(steered, 1e-6)), label="Pointé à 30°")
    ax.set_xlabel("Angle par rapport à l'axe (deg)")
    ax.set_ylabel("Facteur de réseau normalisé (dB)")
    ax.set_ylim(-40.0, 2.0)
    ax.set_title(f"Diagramme du réseau, N = {n}, HPBW = {np.rad2deg(hpbw_rad(n)):.2f}°")
    ax.legend(loc="lower center", fontsize=8)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig04_array_pattern.png", dpi=200)
    plt.close(fig)


def run() -> None:
    values = _reference_values()

    print("=" * 68)
    print("M1 BASELINE -- reference configuration X_ref")
    print("=" * 68)
    print(f"lambda                = {values['wavelength_m'] * 1e2:.4f} cm")
    print(f"lambda/2              = {values['spacing_min_m'] * 1e2:.4f} cm")
    print(f"lambda/2pi            = {values['near_field_m'] * 1e2:.4f} cm")
    print(f"S(50 m, 20 W, 15 dBi)= {values['power_density_a_w_m2']:.6f} W/m^2")
    print(f"E0 (peak)             = {values['incident_field_a_v_m']:.4f} V/m")
    print(f"P_r                   = {values['received_power_a_w'] * 1e6:.3f} uW")
    print(f"EIRP                  = {values['eirp_a_w']:.2f} W")
    print(f"P_N (F=7 dB)          = {values['noise_power_w']:.4e} W")
    print(f"P_I (fixed)           = {values['interference_power_w']:.4e} W")
    print(f"SINR_ref              = {values['sinr_ref_db']:.2f} dB")
    print(f"R_b,ref               = {values['rate_ref_bps'] / 1e6:.1f} Mbit/s")
    print(f"SINR_min (100 Mbit/s) = {values['sinr_min_linear']:.1f} "
          f"({values['sinr_min_db']:.2f} dB)")
    print(f"R_b with 3 dB margin  = {values['rate_with_margin_bps'] / 1e6:.1f} Mbit/s")

    exposure_a = _scenario_exposure(SCENARIO_A, REFERENCE.g_tx_dbi)
    exposure_b = _scenario_exposure(SCENARIO_B, SCENARIO_B.g_element_dbi)

    print("-" * 68)
    for exposure in (exposure_a, exposure_b):
        scenario = exposure["scenario"]
        print(
            f"{scenario.name}: S = {exposure['power_density']:.4g} W/m^2, "
            f"E0 = {exposure['e0']:.3f} V/m"
        )
        print(
            f"    peak point SAR = {exposure['peak_sar']:.4e} W/kg | "
            f"10-g proxy = {exposure['avg10g_sar']:.4e} W/kg"
        )
    print("=" * 68)

    _write_reference_csv(values)
    _write_profiles_csv(exposure_a, exposure_b)
    _plot_array_geometry()
    _plot_fields(exposure_a, exposure_b)
    _plot_sar(exposure_a, exposure_b)
    _plot_pattern()

    print(f"CSV   -> {CSV_DIR}")
    print(f"Plots -> {FIGURES_DIR}")


if __name__ == "__main__":
    run()
