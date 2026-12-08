"""M3/M4 experiment: PSO, GA, before/after comparison and Pareto front.

Run from the project root::

    python main.py optimize
"""
from __future__ import annotations

import csv

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from config.parameters import (
    CSV_DIR,
    FIGURES_DIR,
    G_ELEMENT_DBI,
    RB_MIN_BPS,
    SCENARIO_A,
    WAVELENGTH,
)
from models.communication import required_eirp, required_received_power
from optimization.genetic_algorithm import genetic_algorithm
from optimization.objective import build_context
from optimization.pso import pso

N_LIST = list(range(1, 17))
SEEDS = list(range(10))
N_PARTICLES = 30
N_ITERATIONS = 60
POPULATION_SIZE = 30
N_GENERATIONS = 60
BOUNDS = [(0.01, SCENARIO_A.p_tx_max_w)]


def _run_sweep(context):
    rows = []
    histories = {}
    for n in N_LIST:
        objective = lambda x, n=n: context.evaluate(x[0], n)["objective_penalised"]

        pso_results = [
            pso(objective, BOUNDS, N_PARTICLES, N_ITERATIONS, seed=seed)
            for seed in SEEDS
        ]
        ga_results = [
            genetic_algorithm(
                objective, BOUNDS, POPULATION_SIZE, N_GENERATIONS, seed=seed
            )
            for seed in SEEDS
        ]

        pso_best = min(pso_results, key=lambda r: r.value)
        ga_best = min(ga_results, key=lambda r: r.value)
        best = pso_best if pso_best.value <= ga_best.value else ga_best

        rows.append(
            {
                "n": n,
                "pso_value": pso_best.value,
                "pso_p_tx": float(pso_best.x[0]),
                "ga_value": ga_best.value,
                "ga_p_tx": float(ga_best.x[0]),
                "best_value": best.value,
                "best_p_tx": float(best.x[0]),
                "pso_median": float(np.median([r.value for r in pso_results])),
                "ga_median": float(np.median([r.value for r in ga_results])),
            }
        )
        histories[n] = {
            "pso": [r.history for r in pso_results],
            "ga": [r.history for r in ga_results],
        }
    return rows, histories


def _write_csv(rows, context, optimal, reference, pareto) -> None:
    with (CSV_DIR / "m3_optimization.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["n", "pso_value", "pso_p_tx", "ga_value", "ga_p_tx", "best_value", "best_p_tx"]
        )
        for row in rows:
            writer.writerow(
                [
                    row["n"],
                    f"{row['pso_value']:.9g}",
                    f"{row['pso_p_tx']:.9g}",
                    f"{row['ga_value']:.9g}",
                    f"{row['ga_p_tx']:.9g}",
                    f"{row['best_value']:.9g}",
                    f"{row['best_p_tx']:.9g}",
                ]
            )

    with (CSV_DIR / "m3_before_after.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["criterion", "reference", "optimal"])
        for key in reference["terms"]:
            writer.writerow(
                [
                    key,
                    f"{reference['terms'][key]:.9g}",
                    f"{optimal['terms'][key]:.9g}",
                ]
            )
        writer.writerow(["objective", f"{reference['objective']:.9g}", f"{optimal['objective']:.9g}"])
        writer.writerow(["sar_w_kg", f"{reference['sar_w_kg']:.9g}", f"{optimal['sar_w_kg']:.9g}"])
        writer.writerow(["rate_bps", f"{reference['rate_bps']:.9g}", f"{optimal['rate_bps']:.9g}"])

    with (CSV_DIR / "m3_pareto.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["rb_mbps", "eirp_w", "sar_w_kg", "relative_sar"])
        for point in pareto:
            writer.writerow(
                [
                    f"{point['rb_mbps']:.6g}",
                    f"{point['eirp_w']:.9g}",
                    f"{point['sar_w_kg']:.9g}",
                    f"{point['relative_sar']:.9g}",
                ]
            )


def _plot_convergence(histories, n_best, kind: str, filename: str, title: str) -> None:
    curves = np.vstack(histories[n_best][kind])
    evaluations = POPULATION_SIZE * (np.arange(curves.shape[1]) + 1)
    gap = np.maximum(curves - curves[:, -1:], 1e-12)
    fig, ax = plt.subplots(figsize=(8.0, 4.4))
    for curve in gap:
        ax.semilogy(evaluations, curve, color="C0", alpha=0.18, lw=0.8)
    ax.semilogy(evaluations, gap.mean(axis=0), color="C0", lw=2.0, label="écart moyen")
    ax.set_xlabel("Évaluations de la fonction")
    ax.set_ylabel("Écart à l'objectif final (échelle log)")
    ax.set_title(
        f"{title} (N = {n_best}, {curves.shape[0]} graines, "
        f"J* final = {curves[:, -1].mean():+.5f})"
    )
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / filename, dpi=200)
    plt.close(fig)


def _plot_before_after(reference, optimal) -> None:
    labels = ["SAR", "ΔT", "ΔVm", "Énergie", "Débit", "Coût"]
    keys = ["sar", "delta_t", "delta_vm", "energy", "rate", "cost"]
    reference_values = [reference["terms"][key] for key in keys]
    optimal_values = [optimal["terms"][key] for key in keys]

    x = np.arange(len(keys))
    width = 0.36
    fig, ax = plt.subplots(figsize=(9.0, 4.6))
    ax.bar(x - width / 2, reference_values, width, label="Référence X_ref", color="C7")
    ax.bar(x + width / 2, optimal_values, width, label="Optimum X*", color="C0")
    ax.set_yscale("log")
    ax.set_ylim(1e-2, 2.0)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Valeur normalisée à X_ref")
    ax.axhline(1.0, color="k", lw=0.8, ls=":")
    for i, value in enumerate(optimal_values):
        ax.text(i + width / 2, value * 1.15, f"{value:.2f}", ha="center", fontsize=7)
    ax.set_title(
        f"Avant/après : N {reference['n_elements']} → {optimal['n_elements']}, "
        f"P_t {reference['p_tx_w']:.2f} → {optimal['p_tx_w']:.2f} W"
    )
    ax.legend(fontsize=8)
    ax.grid(True, which="both", axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig09_before_after.png", dpi=200)
    plt.close(fig)


def _plot_pareto(pareto, reference, optimal) -> None:
    rb = np.array([point["rb_mbps"] for point in pareto])
    sar = np.array([point["sar_w_kg"] for point in pareto])
    fig, ax = plt.subplots(figsize=(8.0, 4.6))
    ax.semilogy(rb, sar, color="C0", lw=2.0, label="Frontière exposition–débit")
    ax.plot(reference["rate_bps"] / 1e6, reference["sar_w_kg"], "s", color="C7", ms=8,
            label="Référence X_ref")
    ax.plot(optimal["rate_bps"] / 1e6, optimal["sar_w_kg"], "o", color="C3", ms=8,
            label="Optimum X*")
    ax.set_xlabel("Débit requis R_b,min (Mbit/s)")
    ax.set_ylabel("SAR de crête minimal réalisable (W/kg)")
    ax.set_title("Front de Pareto exposition–débit (champ lointain colocalisé)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig10_pareto.png", dpi=200)
    plt.close(fig)


def run() -> None:
    context = build_context()
    print(context.describe())
    print("Running PSO and GA over N = 1..16, 10 seeds each...")

    rows, histories = _run_sweep(context)
    rows_sorted = sorted(rows, key=lambda row: row["best_value"])
    best_row = rows_sorted[0]
    n_best = best_row["n"]
    p_tx_best = best_row["best_p_tx"]

    # The optimum sits exactly on the QoS floor; clamp to the analytic minimum
    # so that the reported configuration is strictly feasible.
    p_tx_floor = required_eirp(
        required_received_power(RB_MIN_BPS, context.pi_w, context.pn_w),
        context.distance_m,
        WAVELENGTH,
    ) / (context.g_element * n_best)
    p_tx_best = max(p_tx_best, p_tx_floor)

    reference = context.evaluate(20.0, 10)
    optimal = context.evaluate(p_tx_best, n_best)

    rb_grid = np.linspace(50e6, 250e6, 81)
    pareto = []
    for rb_min in rb_grid:
        pr_min = required_received_power(rb_min, context.pi_w, context.pn_w)
        eirp = required_eirp(pr_min, context.distance_m, WAVELENGTH)
        sar = context.sar_per_eirp * eirp
        pareto.append(
            {
                "rb_mbps": rb_min / 1e6,
                "eirp_w": eirp,
                "sar_w_kg": sar,
                "relative_sar": sar / context.sar0_w_kg,
            }
        )

    print("-" * 68)
    print("Top 5 configurations (best penalised objective):")
    for row in rows_sorted[:5]:
        print(
            f"  N={row['n']:2d}  P_t={row['best_p_tx']:6.3f} W  "
            f"J*={row['best_value']:+.6f}  (PSO {row['pso_value']:+.6f}, "
            f"GA {row['ga_value']:+.6f})"
        )
    print("-" * 68)
    print(
        f"Optimal: N={optimal['n_elements']}, P_t={optimal['p_tx_w']:.3f} W, "
        f"EIRP={optimal['eirp_w']:.2f} W"
    )
    print(
        f"  SAR={optimal['sar_w_kg']:.3e} W/kg "
        f"({100 * (1 - optimal['terms']['sar']):.1f}% below reference)"
    )
    print(
        f"  R_b={optimal['rate_bps'] / 1e6:.1f} Mbit/s, "
        f"dT={optimal['delta_t_k']:.3e} K, |dVm|={optimal['delta_vm_v']:.3e} V"
    )
    print(f"  J_ref={reference['objective']:+.6f}  J*={optimal['objective']:+.6f}")
    print(f"  feasible={optimal['feasible']}")
    print("=" * 68)

    _write_csv(rows, context, optimal, reference, pareto)
    _plot_convergence(histories, n_best, "pso", "fig07_pso_convergence.png", "Convergence du PSO")
    _plot_convergence(histories, n_best, "ga", "fig08_ga_convergence.png", "Convergence de l'algorithme génétique")
    _plot_before_after(reference, optimal)
    _plot_pareto(pareto, reference, optimal)

    print(f"CSV   -> {CSV_DIR}")
    print(f"Plots -> {FIGURES_DIR}")


if __name__ == "__main__":
    run()
