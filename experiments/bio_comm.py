"""M2 experiment: bioheat, membrane, communication, energy and cost.

Produces the temperature profile (fig05) and the throughput/power trade-off
(fig06), plus the CSV tables that feed the report.

Run from the project root::

    python main.py bio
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
    G_ELEMENT_DBI,
    P_INTERFERENCE_W,
    RB_MIN_BPS,
    REFERENCE,
    SCENARIO_A,
    SCENARIO_B,
    WAVELENGTH,
)
from experiments.common import reference_values, scenario_exposure
from models.communication import (
    dbm,
    required_eirp,
    required_received_power,
    shannon_rate,
    sinr,
    sinr_min_for_rate,
    thermal_noise_power,
)
from models.energy_cost import antenna_cost, energy_consumption
from models.head_model import brain_surface_field
from models.membrane import delta_vm
from models.sar import sar_profile
from models.thermal import (
    build_grid,
    delta_t_max,
    pennes_steady_state,
    pennes_transient,
)

LAYER_COLORS = ["#f4a6a6", "#f7d08a", "#b8c9a3", "#9ecae1", "#c9b3d9"]
DURATION_S = 3600.0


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


def _sar_on_grid(grid, solution) -> np.ndarray:
    return np.interp(grid.z, solution.z, sar_profile(solution), left=0.0, right=0.0)


def _thermal_summary(grid, solution):
    sar = _sar_on_grid(grid, solution)
    baseline = pennes_steady_state(grid, np.zeros_like(sar))
    steady = pennes_steady_state(grid, sar)
    transient = pennes_transient(grid, sar, DURATION_S)
    increment_steady = steady - baseline
    increment_transient = transient - baseline
    return {
        "sar": sar,
        "baseline": baseline,
        "steady": steady,
        "transient": transient,
        "increment_steady": increment_steady,
        "increment_transient": increment_transient,
        "delta_t_max_document": delta_t_max(steady),
        "delta_t_increment_steady": float(np.max(increment_steady)),
        "delta_t_increment_1h": float(np.max(increment_transient)),
    }


def _power_sweep(pn: float):
    eirp_min = required_eirp(
        required_received_power(RB_MIN_BPS, P_INTERFERENCE_W, pn),
        SCENARIO_A.distance_m,
        WAVELENGTH,
    )
    rows = []
    for n in range(1, SCENARIO_A.n_elements_max + 1):
        g_tx_dbi = G_ELEMENT_DBI + 10.0 * np.log10(n)
        p_tx = eirp_min / 10.0 ** (g_tx_dbi / 10.0)
        energy = energy_consumption(p_tx, DURATION_S)
        cost = antenna_cost(n)
        j_energy_cost = (
            0.07 * energy / energy_consumption(REFERENCE.p_tx_w, DURATION_S)
            + 0.10 * cost / antenna_cost(REFERENCE.n_elements)
        )
        rows.append(
            {
                "n": n,
                "g_tx_dbi": g_tx_dbi,
                "p_tx_w": p_tx,
                "energy_j": energy,
                "cost": cost,
                "j_energy_cost": j_energy_cost,
            }
        )
    return eirp_min, rows


def _rate_curve(p_tx_array, g_tx_dbi: float, pn: float) -> np.ndarray:
    pr = (
        p_tx_array
        * 10.0 ** (g_tx_dbi / 10.0)
        * (WAVELENGTH / (4.0 * np.pi * SCENARIO_A.distance_m)) ** 2
    )
    return BANDWIDTH_HZ * np.log2(1.0 + pr / (P_INTERFERENCE_W + pn))


def _write_csv(thermal_a, thermal_b, membrane_a, membrane_b, pn, eirp_min, sweep) -> None:
    grid = build_grid(TISSUES)
    with (CSV_DIR / "m2_thermal.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["z_mm", "layer", "dT_a_k", "dT_b_k"])
        for k in range(grid.z.size):
            writer.writerow(
                [
                    f"{grid.z[k] * 1e3:.6f}",
                    TISSUES[grid.layer_index[k]].name,
                    f"{thermal_a['increment_steady'][k]:.9g}",
                    f"{thermal_b['increment_steady'][k]:.9g}",
                ]
            )

    with (CSV_DIR / "m2_summary.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["quantity", "value", "unit"])
        rows = [
            ("noise_power_w", pn, "W"),
            ("noise_power_dbm", dbm(pn), "dBm"),
            ("required_eirp_w", eirp_min, "W"),
            ("delta_t_a_increment_k", thermal_a["delta_t_increment_steady"], "K"),
            ("delta_t_b_increment_k", thermal_b["delta_t_increment_steady"], "K"),
            ("delta_t_a_1h_k", thermal_a["delta_t_increment_1h"], "K"),
            ("delta_t_b_1h_k", thermal_b["delta_t_increment_1h"], "K"),
            ("delta_vm_a_v", membrane_a, "V"),
            ("delta_vm_b_v", membrane_b, "V"),
        ]
        for name, value, unit in rows:
            writer.writerow([name, f"{value:.12g}", unit])

    with (CSV_DIR / "m2_power_sweep.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["n", "g_tx_dbi", "p_tx_w", "energy_j", "cost", "j_energy_cost"])
        for row in sweep:
            writer.writerow(
                [
                    row["n"],
                    f"{row['g_tx_dbi']:.4f}",
                    f"{row['p_tx_w']:.9g}",
                    f"{row['energy_j']:.9g}",
                    f"{row['cost']:.9g}",
                    f"{row['j_energy_cost']:.9g}",
                ]
            )


def _plot_temperature(thermal_a, thermal_b) -> None:
    grid = build_grid(TISSUES)
    z_max = grid.z[-1]
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    _shade_layers(ax, z_max)
    ax.semilogy(
        grid.z * 1e3,
        np.maximum(thermal_a["increment_steady"], 1e-10),
        color="C0",
    )
    ax.semilogy(
        grid.z * 1e3,
        np.maximum(thermal_b["increment_steady"], 1e-10),
        color="C1",
    )
    ax.axhline(2.0, color="C3", ls="--", lw=1.2)
    ax.set_xlim(0.0, z_max * 1e3)
    ax.set_xlabel("Profondeur depuis la surface de la peau (mm)")
    ax.set_ylabel("Élévation de température induite par le SAR (K)")
    ax.grid(True, which="both", alpha=0.25)
    handles = [
        Line2D([], [], color="C0", label=f"Scénario A (max {thermal_a['delta_t_increment_steady']:.2e} K)"),
        Line2D([], [], color="C1", label=f"Scénario B (max {thermal_b['delta_t_increment_steady']:.2e} K)"),
        Line2D([], [], color="C3", ls="--", label="Contrainte 2 K"),
    ] + _layer_handles()
    ax.legend(handles=handles, loc="lower left", fontsize=7, framealpha=0.9)
    ax.set_title("Élévation de température en régime permanent (Pennes)")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig05_temperature.png", dpi=200)
    plt.close(fig)


def _plot_rate(pn: float, sweep) -> None:
    p_tx = np.logspace(-2, np.log10(40.0), 400)
    fig, ax = plt.subplots(figsize=(8.5, 4.8))
    for n, color in ((1, "C0"), (REFERENCE.n_elements, "C1")):
        g_tx_dbi = G_ELEMENT_DBI + 10.0 * np.log10(n)
        ax.semilogx(p_tx, _rate_curve(p_tx, g_tx_dbi, pn) / 1e6, color=color,
                    label=f"N = {n} ({g_tx_dbi:.1f} dBi)")
        row = next(r for r in sweep if r["n"] == n)
        ax.plot(row["p_tx_w"], RB_MIN_BPS / 1e6, "o", color=color, ms=6)
        ax.annotate(
            f"{row['p_tx_w']:.2f} W",
            (row["p_tx_w"], RB_MIN_BPS / 1e6),
            textcoords="offset points",
            xytext=(6, 6),
            fontsize=8,
            color=color,
        )
    ax.axhline(RB_MIN_BPS / 1e6, color="C3", ls="--", lw=1.2, label="Plancher 100 Mbit/s")
    ax.set_xlabel("Puissance totale d'émission P_t (W)")
    ax.set_ylabel("Débit de Shannon R_b (Mbit/s)")
    ax.set_xlim(1e-2, 40.0)
    ax.set_ylim(0.0, 220.0)
    ax.grid(True, which="both", alpha=0.25)
    ax.legend(loc="lower right", fontsize=8)
    ax.set_title("Débit en fonction de la puissance d'émission (interférence fixe)")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig06_rate_vs_power.png", dpi=200)
    plt.close(fig)


def run() -> None:
    values = reference_values()
    exposure_a = scenario_exposure(SCENARIO_A, REFERENCE.g_tx_dbi)
    exposure_b = scenario_exposure(SCENARIO_B, SCENARIO_B.g_element_dbi)

    grid = build_grid(TISSUES, dz=1e-4, depth=0.05)
    thermal_a = _thermal_summary(grid, exposure_a["solution"])
    thermal_b = _thermal_summary(grid, exposure_b["solution"])

    membrane_a = delta_vm(abs(brain_surface_field(exposure_a["solution"])), TISSUES[-1].sigma_s_m)
    membrane_b = delta_vm(abs(brain_surface_field(exposure_b["solution"])), TISSUES[-1].sigma_s_m)

    pn = thermal_noise_power()
    eirp_min, sweep = _power_sweep(pn)
    best = min(sweep, key=lambda row: row["j_energy_cost"])

    print("=" * 68)
    print("M2 BIO / COMMUNICATION CHAIN")
    print("=" * 68)
    print(f"P_N                    = {pn:.4e} W ({dbm(pn):.2f} dBm)")
    print(f"SINR_min (100 Mbit/s)  = {sinr_min_for_rate(RB_MIN_BPS):.2f}")
    print(f"Required EIRP          = {eirp_min:.2f} W")
    print("-" * 68)
    print("Thermal (Pennes):")
    print(f"  A: steady increment = {thermal_a['delta_t_increment_steady']:.4e} K, "
          f"1 h = {thermal_a['delta_t_increment_1h']:.4e} K")
    print(f"  B: steady increment = {thermal_b['delta_t_increment_steady']:.4e} K, "
          f"1 h = {thermal_b['delta_t_increment_1h']:.4e} K")
    print("Membrane:")
    print(f"  A: |dV_m| = {membrane_a:.4e} V")
    print(f"  B: |dV_m| = {membrane_b:.4e} V")
    print("-" * 68)
    print("Power sweep (minimum EIRP for 100 Mbit/s):")
    print("  N   Gt(dBi)   Pt(W)    E(J)      C     J_ec")
    for row in sweep:
        print(
            f"  {row['n']:2d}  {row['g_tx_dbi']:6.2f}  {row['p_tx_w']:7.3f}  "
            f"{row['energy_j']:8.1f}  {row['cost']:5.1f}  {row['j_energy_cost']:.5f}"
        )
    print(f"  -> best energy/cost compromise: N = {best['n']}, P_t = {best['p_tx_w']:.3f} W")
    print("=" * 68)

    _write_csv(thermal_a, thermal_b, membrane_a, membrane_b, pn, eirp_min, sweep)
    _plot_temperature(thermal_a, thermal_b)
    _plot_rate(pn, sweep)

    print(f"CSV   -> {CSV_DIR}")
    print(f"Plots -> {FIGURES_DIR}")


if __name__ == "__main__":
    run()
