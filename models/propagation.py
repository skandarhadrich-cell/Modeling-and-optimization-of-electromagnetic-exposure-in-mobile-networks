"""Free-space propagation and link budget (document, step 3)."""
from __future__ import annotations

import numpy as np

from config.parameters import ETA0, WAVELENGTH


def free_space_power_density(p_tx_w: float, g_tx_dbi: float, distance_m: float) -> float:
    """S = Pt Gt / (4 pi d^2), W/m^2."""
    g_tx = 10.0 ** (g_tx_dbi / 10.0)
    return p_tx_w * g_tx / (4.0 * np.pi * distance_m**2)


def incident_e_field_peak(power_density_w_m2: float, eta: float = ETA0) -> float:
    """Peak incident E-field amplitude, E0 = sqrt(2 eta S), V/m."""
    return float(np.sqrt(2.0 * eta * power_density_w_m2))


def friis_received_power(
    p_tx_w: float,
    g_tx_dbi: float,
    g_rx_dbi: float = 0.0,
    distance_m: float = 50.0,
    wavelength: float = WAVELENGTH,
) -> float:
    """P_r = Pt Gt Gr (lambda / 4 pi d)^2, W."""
    g_tx = 10.0 ** (g_tx_dbi / 10.0)
    g_rx = 10.0 ** (g_rx_dbi / 10.0)
    return p_tx_w * g_tx * g_rx * (wavelength / (4.0 * np.pi * distance_m)) ** 2


def eirp_w(p_tx_w: float, g_tx_dbi: float) -> float:
    """Equivalent isotropically radiated power, W."""
    return p_tx_w * 10.0 ** (g_tx_dbi / 10.0)


def path_loss_db(distance_m: float, wavelength: float = WAVELENGTH) -> float:
    """Free-space path loss, dB."""
    return 20.0 * np.log10(4.0 * np.pi * distance_m / wavelength)


def near_field_boundary(wavelength: float = WAVELENGTH) -> float:
    """lambda / (2 pi), m."""
    return wavelength / (2.0 * np.pi)
