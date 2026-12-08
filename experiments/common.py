"""Shared reference/scenario calculations used by the experiments."""
from __future__ import annotations

import numpy as np

from config.parameters import (
    BANDWIDTH_HZ,
    KB,
    NEAR_FIELD_BOUNDARY,
    NOISE_FIGURE_DB,
    P_INTERFERENCE_W,
    REFERENCE,
    SPACING_MIN,
    T0_K,
    WAVELENGTH,
)
from models.head_model import solve_layers
from models.propagation import (
    eirp_w,
    free_space_power_density,
    friis_received_power,
    incident_e_field_peak,
)
from models.sar import averaged_sar_10g, peak_sar


def reference_values() -> dict[str, float]:
    """Reference link-budget values of the specification."""
    s_a = free_space_power_density(REFERENCE.p_tx_w, REFERENCE.g_tx_dbi, REFERENCE.distance_m)
    e0_a = incident_e_field_peak(s_a)
    pr_a = friis_received_power(
        REFERENCE.p_tx_w, REFERENCE.g_tx_dbi, 0.0, REFERENCE.distance_m
    )
    pn = KB * T0_K * BANDWIDTH_HZ * 10.0 ** (NOISE_FIGURE_DB / 10.0)
    sinr_ref = pr_a / (P_INTERFERENCE_W + pn)
    rb_ref = BANDWIDTH_HZ * np.log2(1.0 + sinr_ref)
    sinr_min = 2.0 ** (100e6 / BANDWIDTH_HZ) - 1.0
    sinr_margin = 10.0 ** ((10.0 * np.log10(sinr_min) + 3.0) / 10.0)
    rb_margin = BANDWIDTH_HZ * np.log2(1.0 + sinr_margin)
    return {
        "wavelength_m": WAVELENGTH,
        "spacing_min_m": SPACING_MIN,
        "near_field_m": NEAR_FIELD_BOUNDARY,
        "power_density_a_w_m2": s_a,
        "incident_field_a_v_m": e0_a,
        "received_power_a_w": pr_a,
        "eirp_a_w": eirp_w(REFERENCE.p_tx_w, REFERENCE.g_tx_dbi),
        "noise_power_w": pn,
        "interference_power_w": P_INTERFERENCE_W,
        "sinr_ref_db": 10.0 * np.log10(sinr_ref),
        "rate_ref_bps": rb_ref,
        "sinr_min_linear": sinr_min,
        "sinr_min_db": 10.0 * np.log10(sinr_min),
        "rate_with_margin_bps": rb_margin,
    }


def scenario_exposure(scenario, g_tx_dbi: float):
    """EM + SAR summary for one scenario."""
    s = free_space_power_density(scenario.p_tx_w, g_tx_dbi, scenario.distance_m)
    e0 = incident_e_field_peak(s)
    solution = solve_layers(e0, dz=2e-5)
    return {
        "scenario": scenario,
        "g_tx_dbi": g_tx_dbi,
        "power_density": s,
        "e0": e0,
        "solution": solution,
        "peak_sar": peak_sar(solution),
        "avg10g_sar": float(np.max(averaged_sar_10g(solution))),
    }
