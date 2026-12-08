"""M4 sensitivity study: how N* and P_t* depend on the weights.

The optimum is nearly flat in N, so this experiment answers the obvious
reviewer question: "is N* = 3 robust, or an artefact of the weights?"

Run from the project root::

    python main.py sensitivity
"""
from __future__ import annotations

import csv
import dataclasses

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from config.parameters import CSV_DIR, FIGURES_DIR
from optimization.objective import build_context

N_MAX = 16
P_MIN = 0.01
P_MAX = 40.0
W4_VALUES = [0.0, 0.035, 0.07, 0.14, 0.28]
W6_VALUES = [0.0, 0.05, 0.10, 0.20, 0.40]
W5_VALUES = np.linspace(0.1, 0.9, 9)


def _brute_force(context, n_points: int = 600):
    """Exhaustive (N, P_t) search on a grid; returns (J, N, P_t)."""
    best_value = np.inf
    best_n = None
    best_p = None
    for n in range(1, N_MAX + 1):
        p_values = np.linspace(P_MIN, P_MAX, n_points)
        values = np.array(
            [context.evaluate(p, n)["objective_penalised"] for p in p_values]
        )
        index = int(np.argmin(values))
        if values[index] < best_value:
            best_value = float(values[index])
            best_n = n
            best_p = float(p_values[index])
    return best_value, best_n, best_p


def _weight_map(context):
    n_star = np.zeros((len(W6_VALUES), len(W4_VALUES)), dtype=int)
    j_star = np.zeros_like(n_star, dtype=float)
    for i, w6 in enumerate(W6_VALUES):
        for j, w4 in enumerate(W4_VALUES):
            weights = context.weights.copy()
            weights[3] = w4
            weights[5] = w6
            variant = dataclasses.replace(context, weights=weights)
            value, n, _ = _brute_force(variant, n_points=400)
            n_star[i, j] = n
            j_star[i, j] = value
    return n_star, j_star


def _rate_weight_sweep(context):
    rows = []
    for w5 in W5_VALUES:
        weights = context.weights.copy()
        weights[4] = w5
        variant = dataclasses.replace(context, weights=weights)
        value, n, p = _brute_force(variant, n_points=1500)
        result = variant.evaluate(p, n)
        rows.append(
            {
                "w5": float(w5),
                "n": n,
                "p_tx_w": p,
                "eirp_w": result["eirp_w"],
                "rate_bps": result["rate_bps"],
                "sar_w_kg": result["sar_w_kg"],
                "relative_sar": result["terms"]["sar"],
                "objective": value,
            }
        )
    return rows


def _write_csv(n_star, rate_rows) -> None:
    with (CSV_DIR / "m4_weight_map.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["w6"] + [f"w4={w4}" for w4 in W4_VALUES])
        for i, w6 in enumerate(W6_VALUES):
            writer.writerow([w6] + [int(n) for n in n_star[i]])

    with (CSV_DIR / "m4_rate_weight.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["w5", "n", "p_tx_w", "eirp_w", "rate_bps", "sar_w_kg", "relative_sar", "objective"]
        )
        for row in rate_rows:
            writer.writerow(
                [
                    f"{row['w5']:.3f}",
                    row["n"],
                    f"{row['p_tx_w']:.9g}",
                    f"{row['eirp_w']:.9g}",
                    f"{row['rate_bps']:.9g}",
                    f"{row['sar_w_kg']:.9g}",
                    f"{row['relative_sar']:.9g}",
                    f"{row['objective']:.9g}",
                ]
            )


def _plot_weight_map(n_star) -> None:
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    image = ax.imshow(n_star, origin="lower", cmap="viridis", aspect="auto")
    ax.set_xticks(range(len(W4_VALUES)))
    ax.set_xticklabels([f"{value:.3f}" for value in W4_VALUES])
    ax.set_yticks(range(len(W6_VALUES)))
    ax.set_yticklabels([f"{value:.2f}" for value in W6_VALUES])
    ax.set_xlabel("Poids énergie w4")
    ax.set_ylabel("Poids coût w6")
    ax.set_title("Taille optimale N* en fonction des poids énergie et coût")
    for i in range(len(W6_VALUES)):
        for j in range(len(W4_VALUES)):
            ax.text(
                j,
                i,
                str(int(n_star[i, j])),
                ha="center",
                va="center",
                color="white",
                fontsize=10,
                fontweight="bold",
            )
    fig.colorbar(image, ax=ax, label="N*")
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig11_sensitivity_n.png", dpi=200)
    plt.close(fig)


def _plot_rate_weight(rate_rows) -> None:
    w5 = np.array([row["w5"] for row in rate_rows])
    rate = np.array([row["rate_bps"] for row in rate_rows]) / 1e6
    relative_sar = np.array([row["relative_sar"] for row in rate_rows])
    n_star = np.array([row["n"] for row in rate_rows])
    p_tx = np.array([row["p_tx_w"] for row in rate_rows])

    fig, (ax_left, ax_right) = plt.subplots(1, 2, figsize=(11.0, 4.4))

    ax_left.plot(w5, rate, "o-", color="C0", label="R_b (Mbit/s)")
    ax_left.set_xlabel("Poids débit w5")
    ax_left.set_ylabel("Débit R_b (Mbit/s)", color="C0")
    ax_left.tick_params(axis="y", labelcolor="C0")
    ax_left.grid(True, alpha=0.3)
    twin = ax_left.twinx()
    twin.semilogy(w5, relative_sar, "s--", color="C3", label="SAR / SAR_ref")
    twin.set_ylabel("SAR / SAR_ref", color="C3")
    twin.tick_params(axis="y", labelcolor="C3")
    ax_left.set_title("Débit et exposition en fonction du poids de débit")

    ax_right.plot(w5, n_star, "o-", color="C0", label="N*")
    ax_right.set_xlabel("Poids débit w5")
    ax_right.set_ylabel("N* optimal", color="C0")
    ax_right.tick_params(axis="y", labelcolor="C0")
    ax_right.grid(True, alpha=0.3)
    twin2 = ax_right.twinx()
    twin2.semilogy(w5, p_tx, "s--", color="C2", label="P_t* (W)")
    twin2.set_ylabel("P_t* optimal (W)", color="C2")
    twin2.tick_params(axis="y", labelcolor="C2")
    ax_right.set_title("N* et P_t* optimaux en fonction du poids de débit")

    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig12_sensitivity_w5.png", dpi=200)
    plt.close(fig)


def run() -> None:
    context = build_context()
    print(context.describe())
    print("Building weight map (5 x 5) and rate-weight sweep (9 points)...")

    n_star, _ = _weight_map(context)
    rate_rows = _rate_weight_sweep(context)

    print("-" * 68)
    print("N* vs (w4, w6):")
    print("      " + "".join(f"  w4={w4:<6.3f}" for w4 in W4_VALUES))
    for i, w6 in enumerate(W6_VALUES):
        print(f"w6={w6:<4.2f} " + "".join(f"  {n:^10d}" for n in n_star[i]))
    print("-" * 68)
    print("Rate-weight sweep:")
    print("  w5    N*   P_t(W)   R_b(Mbit/s)   SAR/SAR_ref")
    for row in rate_rows:
        print(
            f"  {row['w5']:.2f}  {row['n']:2d}  {row['p_tx_w']:7.3f}  "
            f"{row['rate_bps'] / 1e6:10.1f}  {row['relative_sar']:.4f}"
        )
    print("=" * 68)

    _write_csv(n_star, rate_rows)
    _plot_weight_map(n_star)
    _plot_rate_weight(rate_rows)
    print(f"CSV   -> {CSV_DIR}")
    print(f"Plots -> {FIGURES_DIR}")


if __name__ == "__main__":
    run()
