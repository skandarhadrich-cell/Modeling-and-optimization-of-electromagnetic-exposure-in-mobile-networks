"""Specific absorption rate (document, step 6).

``SAR(z) = sigma |E(z)|^2 / (2 rho)`` with ``E`` the peak amplitude, so the
result is the local (point) SAR in W/kg.
"""
from __future__ import annotations

import numpy as np

from config.materials import TISSUES, Tissue
from models.head_model import LayerSolution, layer_properties


def point_sar(e_field, sigma_s_m, rho_kg_m3) -> np.ndarray:
    """Local SAR, W/kg."""
    e_field = np.asarray(e_field)
    return sigma_s_m * np.abs(e_field) ** 2 / (2.0 * rho_kg_m3)


def sar_profile(solution: LayerSolution, tissues: list[Tissue] | None = None) -> np.ndarray:
    """SAR along the sampled depth profile, W/kg."""
    tissues = TISSUES if tissues is None else tissues
    sigma, rho = layer_properties(solution, tissues)
    return point_sar(solution.e_field, sigma, rho)


def peak_sar(solution: LayerSolution, tissues: list[Tissue] | None = None) -> float:
    """Maximum point SAR, W/kg."""
    return float(np.max(sar_profile(solution, tissues)))


def averaged_sar_10g(
    solution: LayerSolution,
    tissues: list[Tissue] | None = None,
    mass_g: float = 10.0,
) -> np.ndarray:
    """1-D proxy for 10-g averaged SAR.

    The averaging volume is a cube of tissue whose mass is ``mass_g``; its
    side length is used as a moving window along z.  Lateral uniformity is
    assumed.  This is a proxy, **not** the IEEE/IEC 10-g standard; see
    ``ASSUMPTIONS.md``, item A8.
    """
    tissues = TISSUES if tissues is None else tissues
    sar = sar_profile(solution, tissues)
    _, rho = layer_properties(solution, tissues)
    dz = float(np.median(np.diff(solution.z)))
    side = float(np.mean((mass_g * 1e-3 / rho) ** (1.0 / 3.0)))
    n_window = max(1, int(round(side / dz)))
    kernel = np.ones(n_window) / n_window
    return np.convolve(sar, kernel, mode="same")


def internal_field_limit(sar_max_w_kg: float, sigma_s_m, rho_kg_m3) -> np.ndarray:
    """E_int,max = sqrt(2 rho SAR_max / sigma), V/m."""
    return np.sqrt(2.0 * rho_kg_m3 * sar_max_w_kg / sigma_s_m)
