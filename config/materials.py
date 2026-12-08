"""Tissue dielectric and thermal properties at 3.7 GHz.

Dielectric data (``eps_r``, ``sigma``, ``rho``, thickness) come from the
project specification (Gabriel model, step 5).  The thermal data
(``k_w_mk``, ``c_j_kgk``, ``perfusion_s``) are literature defaults marked
``[ASSUMPTION]`` T1-T5 in ``ASSUMPTIONS.md`` and must be replaced by the
supervisor's preferred source before publication.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from config.parameters import EPS0, MU0, OMEGA


@dataclass(frozen=True)
class Tissue:
    """One homogeneous layer of the planar head model."""

    name: str
    label: str
    eps_r: float
    sigma_s_m: float
    rho_kg_m3: float
    thickness_m: float
    k_w_mk: float
    c_j_kgk: float
    perfusion_s: float

    @property
    def is_semi_infinite(self) -> bool:
        return self.thickness_m == float("inf")

    def complex_permittivity(self, omega: float = OMEGA) -> complex:
        """eps_c = eps0 * eps_r - j sigma / omega  (exp(+jwt) convention)."""
        return EPS0 * self.eps_r - 1j * self.sigma_s_m / omega

    def propagation_constant(self, omega: float = OMEGA) -> complex:
        """gamma = alpha + j beta = j omega sqrt(mu eps_c)."""
        eps_c = self.complex_permittivity(omega)
        return 1j * omega * np.sqrt(MU0 * eps_c)

    def characteristic_impedance(self, omega: float = OMEGA) -> complex:
        """eta = sqrt(mu / eps_c)."""
        eps_c = self.complex_permittivity(omega)
        return np.sqrt(MU0 / eps_c)


# ---------------------------------------------------------------------------
# Document table (step 5).  Thermal columns are [ASSUMPTION] T1-T5.
# ---------------------------------------------------------------------------
TISSUES: list[Tissue] = [
    Tissue(
        name="skin",
        label="Peau",
        eps_r=36.84,
        sigma_s_m=2.15,
        rho_kg_m3=1109.0,
        thickness_m=2e-3,
        k_w_mk=0.37,
        c_j_kgk=3391.0,
        perfusion_s=0.008,
    ),
    Tissue(
        name="fat",
        label="Graisse",
        eps_r=5.15,
        sigma_s_m=0.17,
        rho_kg_m3=911.0,
        thickness_m=5e-3,
        k_w_mk=0.16,
        c_j_kgk=2348.0,
        perfusion_s=0.003,
    ),
    Tissue(
        name="bone",
        label="Os cortical",
        eps_r=10.69,
        sigma_s_m=0.66,
        rho_kg_m3=1908.0,
        thickness_m=7e-3,
        k_w_mk=0.32,
        c_j_kgk=1313.0,
        perfusion_s=0.001,
    ),
    Tissue(
        name="csf",
        label="LCR",
        eps_r=64.24,
        sigma_s_m=4.81,
        rho_kg_m3=1007.0,
        thickness_m=2e-3,
        k_w_mk=0.62,
        c_j_kgk=4000.0,
        perfusion_s=0.0,
    ),
    Tissue(
        name="brain",
        label="Cerveau (mat. grise)",
        eps_r=47.01,
        sigma_s_m=2.81,
        rho_kg_m3=1045.0,
        thickness_m=float("inf"),
        k_w_mk=0.565,
        c_j_kgk=3630.0,
        perfusion_s=0.008,
    ),
]

AIR = Tissue(
    name="air",
    label="Air",
    eps_r=1.0,
    sigma_s_m=0.0,
    rho_kg_m3=1.2,
    thickness_m=float("inf"),
    k_w_mk=0.026,
    c_j_kgk=1005.0,
    perfusion_s=0.0,
)


# ---------------------------------------------------------------------------
# Pennes / membrane constants
# ---------------------------------------------------------------------------
RHO_BLOOD_KG_M3 = 1050.0
C_BLOOD_J_KGK = 3617.0
T_BLOOD_C = 37.0
T_AIR_C = 25.0
H_CONVECTION_W_M2K = 10.0

CELL_RADIUS_M = 10e-6
MEMBRANE_TAU_S = 10e-3
MEMBRANE_CAPACITANCE_F_M2 = 1e-2   # [ASSUMPTION] M1
