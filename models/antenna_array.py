"""Uniform linear array (ULA) factor and gain (document, step 4).

The array lies along x with element spacing ``d``.  ``theta`` is measured
from broadside (the +z axis), so the phase progression across the array is
``k n d sin(theta)``.
"""
from __future__ import annotations

import numpy as np

from config.parameters import K_WAVE, SPACING_MIN, WAVELENGTH


def ula_positions(n_elements: int, spacing: float = SPACING_MIN) -> np.ndarray:
    """Element positions along x, metres."""
    return np.arange(n_elements, dtype=float) * spacing


def steering_phases(
    n_elements: int,
    theta0_rad: float,
    spacing: float = SPACING_MIN,
    k: float = K_WAVE,
) -> np.ndarray:
    """Progressive phases that steer the main beam to ``theta0_rad``."""
    index = np.arange(n_elements, dtype=float)
    return -k * index * spacing * np.sin(theta0_rad)


def array_factor(
    theta_rad,
    amplitudes,
    phases,
    spacing: float = SPACING_MIN,
    k: float = K_WAVE,
) -> np.ndarray:
    """F(theta) = sum_n a_n exp(j (beta_n + k n d sin theta))."""
    theta_rad = np.asarray(theta_rad, dtype=float)
    amplitudes = np.asarray(amplitudes, dtype=float)
    phases = np.asarray(phases, dtype=float)
    index = np.arange(amplitudes.size, dtype=float)
    psi = phases[None, :] + k * index[None, :] * spacing * np.sin(theta_rad)[:, None]
    return np.sum(amplitudes[None, :] * np.exp(1j * psi), axis=1)


def normalized_array_factor(
    theta_rad,
    amplitudes,
    phases,
    spacing: float = SPACING_MIN,
    k: float = K_WAVE,
) -> np.ndarray:
    """|F| normalised to the uniform broadside maximum, so it equals 1 at
    broadside for uniform excitation.  Used to modulate the incident field at
    the head: ``E_head = E0 * normalized_array_factor(theta_head)``.
    """
    amplitudes = np.asarray(amplitudes, dtype=float)
    denominator = float(np.sum(np.abs(amplitudes)))
    if denominator == 0.0:
        raise ValueError("amplitudes must not all be zero")
    return np.abs(array_factor(theta_rad, amplitudes, phases, spacing, k)) / denominator


def array_gain_db(n_elements: int) -> float:
    """Broadside array gain of a uniform ULA, dB (10 log10 N)."""
    return 10.0 * np.log10(n_elements)


def hpbw_rad(n_elements: int, spacing: float = SPACING_MIN, wavelength: float = WAVELENGTH) -> float:
    """Half-power beamwidth of a uniform ULA, rad (0.886 lambda / (N d))."""
    return 0.886 * wavelength / (n_elements * spacing)


def angular_separation_rad(lateral_offset_m: float, distance_m: float) -> float:
    """Small-angle separation of two points seen from the BTS, rad."""
    return float(np.arctan(lateral_offset_m / distance_m))
