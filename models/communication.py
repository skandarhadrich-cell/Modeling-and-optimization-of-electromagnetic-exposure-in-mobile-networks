"""SINR and Shannon throughput (document, step 9)."""
from __future__ import annotations

import numpy as np

from config.parameters import (
    BANDWIDTH_HZ,
    KB,
    NOISE_FIGURE_DB,
    T0_K,
)


def thermal_noise_power(
    bandwidth_hz: float = BANDWIDTH_HZ,
    temperature_k: float = T0_K,
    noise_figure_db: float = NOISE_FIGURE_DB,
) -> float:
    """P_N = k_B T0 B F, W (F converted from dB to linear)."""
    return KB * temperature_k * bandwidth_hz * 10.0 ** (noise_figure_db / 10.0)


def sinr(received_power_w: float, interference_w: float, noise_w: float) -> float:
    """SINR = P_r / (P_I + P_N)."""
    return received_power_w / (interference_w + noise_w)


def shannon_rate(sinr_linear: float, bandwidth_hz: float = BANDWIDTH_HZ) -> float:
    """R_b = B log2(1 + SINR), bit/s."""
    return bandwidth_hz * np.log2(1.0 + sinr_linear)


def sinr_min_for_rate(rate_bps: float, bandwidth_hz: float = BANDWIDTH_HZ) -> float:
    """SINR_min = 2^(R/B) - 1."""
    return 2.0 ** (rate_bps / bandwidth_hz) - 1.0


def required_received_power(
    rate_bps: float,
    interference_w: float,
    noise_w: float,
    bandwidth_hz: float = BANDWIDTH_HZ,
) -> float:
    """Minimum P_r that sustains ``rate_bps``, W."""
    return sinr_min_for_rate(rate_bps, bandwidth_hz) * (interference_w + noise_w)


def required_eirp(
    received_power_w: float,
    distance_m: float,
    wavelength_m: float,
) -> float:
    """EIRP needed to deliver ``received_power_w`` at ``distance_m``, W."""
    return received_power_w * (4.0 * np.pi * distance_m / wavelength_m) ** 2


def dbm(power_w: float) -> float:
    return 10.0 * np.log10(power_w / 1e-3)


def db(value: float) -> float:
    return 10.0 * np.log10(value)
