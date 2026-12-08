"""Inset-fed microstrip patch design at 3.7 GHz on Rogers RO4350B.

This module produces the *analytical* starting design that the user will
validate in Keysight ADS.  It does **not** replace the EM simulation: the
inset depth and the patch length must be tuned in ADS (the transmission-line
model is accurate to a few percent).

Reference: Balanis, *Antenna Theory*, ch. 14 (transmission-line model).
"""
from __future__ import annotations

import csv

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from config.parameters import CSV_DIR, FIGURES_DIR

C0 = 2.997_924_58e8
FREQ_HZ = 3.7e9
ER = 3.66
TAN_DELTA = 0.0037
H_M = 0.762e-3
T_CU_M = 35e-6
Z0_TARGET = 50.0
R_EDGE = 250.0          # edge radiation resistance, ohm (typical)
GAP_M = 0.30e-3         # inset gap on each side of the feed line
GROUND_M = 70e-3        # substrate / ground size, m

# ADS 2017 measured results, transcribed from the GUI (not exported).
FINAL_ADS_H_M = 0.635e-3
FINAL_ADS_L_M = 21.16e-3
FINAL_ADS_Y_M = 7.40e-3
FINAL_ADS_F_RES_HZ = 3.702e9
FINAL_ADS_S11_DB = -22.373
FINAL_ADS_BW_MHZ = 33.0
FINAL_ADS_D_DBI = 6.69
FINAL_ADS_G_DBI = 4.70
FINAL_ADS_ETA_PCT = 63.3
FINAL_ADS_THETA_DEG = 8.0
FINAL_ADS_PHI_DEG = 270.0
FINAL_ADS_PIN_W = 2.48e-3
FINAL_ADS_PRAD_W = 1.57e-3


def patch_width(f: float = FREQ_HZ, er: float = ER, c: float = C0) -> float:
    """W = c/(2f) sqrt(2/(er+1))."""
    return c / (2.0 * f) * np.sqrt(2.0 / (er + 1.0))


def effective_permittivity(er: float, h: float, w: float) -> float:
    """Hammerstad effective permittivity."""
    return (er + 1.0) / 2.0 + (er - 1.0) / 2.0 / np.sqrt(1.0 + 12.0 * h / w)


def delta_length(er_eff: float, h: float, w: float) -> float:
    """Fringing-length extension."""
    return (
        0.412
        * h
        * (er_eff + 0.3)
        * (w / h + 0.264)
        / ((er_eff - 0.258) * (w / h + 0.8))
    )


def patch_length(
    f: float, er_eff: float, delta_l: float, c: float = C0
) -> float:
    """L = c/(2f sqrt(er_eff)) - 2 dL."""
    return c / (2.0 * f * np.sqrt(er_eff)) - 2.0 * delta_l


def microstrip_z0(w: float, h: float, er: float) -> float:
    """Hammerstad-Jensen characteristic impedance, ohm."""
    u = w / h
    if u <= 1.0:
        er_eff = (er + 1.0) / 2.0 + (er - 1.0) / 2.0 * (
            1.0 / np.sqrt(1.0 + 12.0 / u) + 0.04 * (1.0 - u) ** 2
        )
        return 60.0 / np.sqrt(er_eff) * np.log(8.0 / u + u / 4.0)
    er_eff = (er + 1.0) / 2.0 + (er - 1.0) / 2.0 / np.sqrt(1.0 + 12.0 / u)
    return 120.0 * np.pi / (
        np.sqrt(er_eff) * (u + 1.393 + 0.667 * np.log(u + 1.444))
    )


def width_for_z0(z0: float = Z0_TARGET, h: float = H_M, er: float = ER) -> float:
    """Bisection for the 50-ohm microstrip width."""
    low, high = 1e-6, 20.0 * h
    for _ in range(120):
        mid = 0.5 * (low + high)
        if microstrip_z0(mid, h, er) > z0:
            low = mid
        else:
            high = mid
    return 0.5 * (low + high)


def inset_depth(length: float, r_edge: float = R_EDGE, r_in: float = Z0_TARGET) -> float:
    """y = (L/pi) arccos(sqrt(R_in/R_edge))."""
    return length / np.pi * np.arccos(np.sqrt(r_in / r_edge))


def design_summary() -> dict[str, float]:
    width = patch_width()
    er_eff = effective_permittivity(ER, H_M, width)
    delta_l = delta_length(er_eff, H_M, width)
    length = patch_length(FREQ_HZ, er_eff, delta_l)
    w50 = width_for_z0()
    depth = inset_depth(length)
    notch = w50 + 2.0 * GAP_M
    feed_length = (GROUND_M / 2.0 - length / 2.0) + depth
    return {
        "frequency_hz": FREQ_HZ,
        "er": ER,
        "tan_delta": TAN_DELTA,
        "substrate_height_m": H_M,
        "copper_thickness_m": T_CU_M,
        "patch_width_m": width,
        "patch_length_m": length,
        "er_eff": er_eff,
        "delta_l_m": delta_l,
        "feed_width_m": w50,
        "feed_z0_ohm": microstrip_z0(w50, H_M, ER),
        "inset_depth_m": depth,
        "notch_width_m": notch,
        "gap_m": GAP_M,
        "feed_length_m": feed_length,
        "ground_size_m": GROUND_M,
    }


def final_geometry(values: dict[str, float]) -> dict[str, float]:
    """Return the final ADS 2017 geometry: L tuned, y and W unchanged."""
    final = dict(values)
    final["substrate_height_m"] = FINAL_ADS_H_M
    final["patch_length_m"] = FINAL_ADS_L_M
    final["inset_depth_m"] = FINAL_ADS_Y_M
    final["feed_length_m"] = (GROUND_M / 2.0 - FINAL_ADS_L_M / 2.0) + FINAL_ADS_Y_M
    return final


def _plot_layout(values: dict[str, float]) -> None:
    w_mm = values["patch_width_m"] * 1e3
    l_mm = values["patch_length_m"] * 1e3
    feed_mm = values["feed_width_m"] * 1e3
    depth_mm = values["inset_depth_m"] * 1e3
    notch_mm = values["notch_width_m"] * 1e3
    ground_mm = values["ground_size_m"] * 1e3

    cx = cy = ground_mm / 2.0
    patch_left = cx - w_mm / 2.0
    patch_bottom = cy - l_mm / 2.0
    feed_top = patch_bottom + depth_mm

    fig, ax = plt.subplots(figsize=(6.4, 6.4))
    ax.add_patch(
        Rectangle((0, 0), ground_mm, ground_mm, facecolor="#eaf1f8", edgecolor="k", lw=1.0)
    )
    ax.add_patch(
        Rectangle(
            (0, 0), ground_mm, ground_mm, fill=False, ls="--", ec="#888888", lw=0.8
        )
    )
    ax.add_patch(
        Rectangle(
            (patch_left, patch_bottom),
            w_mm,
            l_mm,
            facecolor="#b87333",
            edgecolor="k",
            lw=1.0,
            label="Patch",
        )
    )
    ax.add_patch(
        Rectangle(
            (cx - notch_mm / 2.0, patch_bottom),
            notch_mm,
            depth_mm,
            facecolor="#eaf1f8",
            edgecolor="k",
            lw=0.8,
        )
    )
    ax.add_patch(
        Rectangle(
            (cx - feed_mm / 2.0, 0.0),
            feed_mm,
            feed_top,
            facecolor="#b87333",
            edgecolor="k",
            lw=0.8,
            label="Ligne 50 Ω",
        )
    )

    # Dimensions
    # W: horizontal double arrow above the patch.
    ax.annotate(
        "",
        xy=(patch_left, patch_bottom + l_mm + 2.0),
        xytext=(patch_left + w_mm, patch_bottom + l_mm + 2.0),
        arrowprops=dict(arrowstyle="<->", color="C0"),
    )
    ax.text(
        patch_left + w_mm / 2.0,
        patch_bottom + l_mm + 3.5,
        f"W = {w_mm:.2f} mm",
        color="C0",
        fontsize=8,
        ha="center",
    )
    # L: vertical double arrow to the left of the patch.
    ax.annotate(
        "",
        xy=(patch_left - 3.0, patch_bottom),
        xytext=(patch_left - 3.0, patch_bottom + l_mm),
        arrowprops=dict(arrowstyle="<->", color="C0"),
    )
    ax.text(
        patch_left - 4.5,
        patch_bottom + l_mm / 2.0,
        f"L = {l_mm:.2f} mm",
        color="C0",
        fontsize=8,
        ha="right",
        va="center",
        rotation=90,
    )
    # Inset depth: vertical double arrow at the right edge of the notch.
    ax.annotate(
        "",
        xy=(cx + notch_mm / 2.0 + 2.0, patch_bottom),
        xytext=(cx + notch_mm / 2.0 + 2.0, patch_bottom + depth_mm),
        arrowprops=dict(arrowstyle="<->", color="C3"),
    )
    ax.text(
        cx + notch_mm / 2.0 + 3.5,
        patch_bottom + depth_mm / 2.0,
        f"y = {depth_mm:.2f} mm",
        color="C3",
        fontsize=8,
        va="center",
    )
    # Feed width.
    ax.annotate(
        "",
        xy=(cx - feed_mm / 2.0, 10.0),
        xytext=(cx + feed_mm / 2.0, 10.0),
        arrowprops=dict(arrowstyle="<->", color="C2"),
    )
    ax.text(
        cx + feed_mm / 2.0 + 2.0,
        10.0,
        f"w_f = {feed_mm:.2f} mm",
        color="C2",
        fontsize=8,
        va="center",
    )
    ax.set_xlim(-16.0, ground_mm + 4.0)
    ax.set_ylim(-4.0, ground_mm + 4.0)
    ax.set_aspect("equal")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    h_mm = values["substrate_height_m"] * 1e3
    ax.set_title(
        "Patch à alimentation par encoche, 3,7 GHz\n"
        f"Diélectrique générique h = {h_mm:.3f} mm — "
        f"W = {w_mm:.2f} mm, L = {l_mm:.2f} mm, y = {depth_mm:.2f} mm",
        fontsize=9,
    )
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(FIGURES_DIR / "fig13_patch_layout.png", dpi=200)
    plt.close(fig)


def _write_csv(values: dict[str, float], final: dict[str, float]) -> None:
    with (CSV_DIR / "m5_ads_design.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["parameter", "seed_value", "final_ads_value", "unit", "note"])
        units = {
            "frequency_hz": "Hz",
            "er": "-",
            "tan_delta": "-",
            "substrate_height_m": "m",
            "copper_thickness_m": "m",
            "patch_width_m": "m",
            "patch_length_m": "m",
            "er_eff": "-",
            "delta_l_m": "m",
            "feed_width_m": "m",
            "feed_z0_ohm": "ohm",
            "inset_depth_m": "m",
            "notch_width_m": "m",
            "gap_m": "m",
            "feed_length_m": "m",
            "ground_size_m": "m",
        }
        notes = {
            "substrate_height_m": "ADS 2017 used 25 mil; seed 30 mil",
            "patch_length_m": "final ADS tuned",
            "inset_depth_m": "not tuned",
            "er_eff": "analytical seed only",
            "delta_l_m": "analytical seed only",
            "feed_length_m": "derived from final L",
        }
        for key, value in values.items():
            if key in ("er_eff", "delta_l_m"):
                final_str = "--"
            else:
                final_str = f"{final[key]:.12g}"
            writer.writerow(
                [key, f"{value:.12g}", final_str, units[key], notes.get(key, "")]
            )


def run() -> None:
    values = design_summary()
    final = final_geometry(values)
    print("=" * 72)
    print("M5 -- INSET-FED PATCH DESIGN (analytical seed + ADS 2017 final)")
    print("=" * 72)
    print(f"Substrate (seed)     : RO4350B, er = {ER}, tanD = {TAN_DELTA}")
    print(f"ADS substrate        : generic dielectric, er = {ER}, "
          f"h = {final['substrate_height_m'] * 1e3:.3f} mm (tanD not read back)")
    print(f"Seed h / copper      : {values['substrate_height_m'] * 1e3:.3f} mm / {T_CU_M * 1e6:.0f} um")
    print(f"ADS h / copper       : {final['substrate_height_m'] * 1e3:.3f} mm / {T_CU_M * 1e6:.0f} um")
    print(f"Frequency            : {FREQ_HZ / 1e9:.3f} GHz")
    print("-" * 72)
    print(f"Patch width W        : {values['patch_width_m'] * 1e3:.2f} mm")
    print(f"Seed length L        : {values['patch_length_m'] * 1e3:.2f} mm")
    print(f"ADS final length L   : {final['patch_length_m'] * 1e3:.2f} mm")
    print(f"Effective permittivity: {values['er_eff']:.3f} (seed)")
    print(f"Fringing extension dL: {values['delta_l_m'] * 1e3:.3f} mm (seed)")
    print(f"50-ohm feed width    : {values['feed_width_m'] * 1e3:.2f} mm "
          f"(Z0 = {values['feed_z0_ohm']:.1f} ohm, seed)")
    print(f"Inset depth y        : {final['inset_depth_m'] * 1e3:.2f} mm "
          f"(not tuned; R_edge = {R_EDGE:.0f} ohm)")
    print(f"Notch width          : {values['notch_width_m'] * 1e3:.2f} mm "
          f"(gap = {GAP_M * 1e3:.2f} mm)")
    print(f"Ground / substrate   : {GROUND_M * 1e3:.0f} x {GROUND_M * 1e3:.0f} mm")
    print("-" * 72)
    print("ADS 2017 measured results (transcribed from the GUI, not exported):")
    print(f"  Resonance          : {FINAL_ADS_F_RES_HZ / 1e9:.3f} GHz")
    print(f"  S11 at resonance   : {FINAL_ADS_S11_DB:.3f} dB")
    print(f"  VSWR<2 bandwidth   : ~{FINAL_ADS_BW_MHZ:.0f} MHz (~0.9 %)")
    print(f"  Directivity        : {FINAL_ADS_D_DBI:.2f} dBi")
    print(f"  Realised gain      : {FINAL_ADS_G_DBI:.2f} dBi "
          f"(G_el = 5 dBi, A11; tolerance 5 +/- 1.5 dBi)")
    print(f"  Radiation efficiency: {FINAL_ADS_ETA_PCT:.1f} %")
    print(f"  Peak direction     : theta = {FINAL_ADS_THETA_DEG:.0f} deg, "
          f"phi = {FINAL_ADS_PHI_DEG:.0f} deg")
    print(f"  Input / radiated   : {FINAL_ADS_PIN_W:.2e} W / {FINAL_ADS_PRAD_W:.2e} W")
    print("=" * 72)

    _write_csv(values, final)
    _plot_layout(final)
    print(f"CSV   -> {CSV_DIR / 'm5_ads_design.csv'}")
    print(f"Plot  -> {FIGURES_DIR / 'fig13_patch_layout.png'}")
    print(f"Recipe-> ads/ADS_RECIPE.md")


if __name__ == "__main__":
    run()
