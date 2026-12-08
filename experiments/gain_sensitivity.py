"""Gél what-if sensitivity: rerun the PSO/GA sweep for Gél = 4.70, 4.0, 3.56
and 3.0 dBi.

4.70 dBi is the single-patch GUI run; 3.56 dBi is the incident-power effective
element gain of the ADS array (8.33 dBi - 10log10(3)); 4.0 dBi is the ~1 dB
proxy; 3.0 dBi is a finite-ground lower bound.  The default 5 dBi chain is
unchanged.  Run from the project root:

    python main.py gain
"""
from __future__ import annotations

import csv

from config.parameters import CSV_DIR, RB_MIN_BPS, WAVELENGTH
from experiments.optimize import (
    BOUNDS,
    N_GENERATIONS,
    N_ITERATIONS,
    N_LIST,
    N_PARTICLES,
    POPULATION_SIZE,
    SEEDS,
)
from models.communication import required_eirp, required_received_power
from optimization.genetic_algorithm import genetic_algorithm
from optimization.objective import build_context
from optimization.pso import pso


def _sweep(context):
    rows = []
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
                "best_value": best.value,
                "best_p_tx": float(best.x[0]),
            }
        )
    return rows


def run() -> None:
    results = []
    for g_dbi in (4.70, 4.00, 3.56, 3.00):
        context = build_context(g_element_dbi=g_dbi)
        print(f"Running PSO/GA sweep for G_el = {g_dbi:.2f} dBi ...")
        rows = _sweep(context)
        best = min(rows, key=lambda r: r["best_value"])
        p_tx_floor = required_eirp(
            required_received_power(RB_MIN_BPS, context.pi_w, context.pn_w),
            context.distance_m,
            WAVELENGTH,
        ) / (context.g_element * best["n"])
        p_tx = max(best["best_p_tx"], p_tx_floor)
        optimal = context.evaluate(p_tx, best["n"])
        results.append(
            {
                "g_element_dbi": g_dbi,
                "n_star": best["n"],
                "p_t_star_w": p_tx,
                "eirp_w": optimal["eirp_w"],
                "sar_w_kg": optimal["sar_w_kg"],
                "rate_bps": optimal["rate_bps"],
                "objective": optimal["objective"],
            }
        )
        print(
            f"  N*={best['n']}, P_t*={p_tx:.3f} W, "
            f"EIRP={optimal['eirp_w']:.2f} W, "
            f"SAR={optimal['sar_w_kg']:.3e} W/kg, "
            f"R_b={optimal['rate_bps'] / 1e6:.1f} Mbit/s, "
            f"J*={optimal['objective']:+.6f}"
        )

    with (CSV_DIR / "m6_gain_sensitivity.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "g_element_dbi",
                "n_star",
                "p_t_star_w",
                "eirp_w",
                "sar_w_kg",
                "rate_bps",
                "objective",
            ]
        )
        for row in results:
            writer.writerow(
                [
                    f"{row['g_element_dbi']:.2f}",
                    row["n_star"],
                    f"{row['p_t_star_w']:.9g}",
                    f"{row['eirp_w']:.9g}",
                    f"{row['sar_w_kg']:.9g}",
                    f"{row['rate_bps']:.9g}",
                    f"{row['objective']:.9g}",
                ]
            )
    print(f"CSV -> {CSV_DIR / 'm6_gain_sensitivity.csv'}")


if __name__ == "__main__":
    run()
