"""Transmembrane potential under EM exposure (document, step 8).

    C_m dV_m/dt + V_m/R_m = I_EM,   I_EM = sigma E_int A_eff
    |dV_m| = R_m |I_EM| / sqrt(1 + (omega tau_m)^2),   tau_m = R_m C_m

At 3.7 GHz, omega tau_m ~ 2.3e8, so the response is ~1e-9 V.
"""
from __future__ import annotations

import numpy as np

from config.materials import (
    CELL_RADIUS_M,
    MEMBRANE_CAPACITANCE_F_M2,
    MEMBRANE_TAU_S,
)
from config.parameters import OMEGA


def membrane_capacitance(
    radius_m: float = CELL_RADIUS_M,
    capacitance_f_m2: float = MEMBRANE_CAPACITANCE_F_M2,
) -> float:
    """Total membrane capacitance of a spherical cell, F."""
    return capacitance_f_m2 * 4.0 * np.pi * radius_m**2


def membrane_resistance(
    tau_s: float = MEMBRANE_TAU_S,
    capacitance_f: float | None = None,
    radius_m: float = CELL_RADIUS_M,
) -> float:
    """R_m = tau_m / C_m, ohm."""
    capacitance_f = membrane_capacitance(radius_m) if capacitance_f is None else capacitance_f
    return tau_s / capacitance_f


def induced_current(
    e_int_v_m: float,
    sigma_s_m: float,
    radius_m: float = CELL_RADIUS_M,
) -> float:
    """I_EM = sigma E_int A_eff, A."""
    return sigma_s_m * e_int_v_m * np.pi * radius_m**2


def delta_vm(
    e_int_v_m: float,
    sigma_s_m: float,
    tau_s: float = MEMBRANE_TAU_S,
    radius_m: float = CELL_RADIUS_M,
    omega: float = OMEGA,
) -> float:
    """|dV_m| in volts."""
    capacitance_f = membrane_capacitance(radius_m)
    resistance = membrane_resistance(tau_s, capacitance_f, radius_m)
    current = induced_current(e_int_v_m, sigma_s_m, radius_m)
    return float(resistance * abs(current) / np.sqrt(1.0 + (omega * tau_s) ** 2))
