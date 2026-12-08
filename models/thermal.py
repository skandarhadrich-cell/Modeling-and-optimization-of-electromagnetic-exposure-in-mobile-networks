"""Pennes bioheat model, 1-D multilayer, finite volume (document, step 7).

    rho c dT/dt = k d2T/dz2 + rho SAR - rho_b c_b w_b (T - T_b)

Boundary conditions: convection at the skin surface (h = 10 W/m2K,
T_air = 25 C) and a Dirichlet condition T = T_b = 37 C at the deep boundary.
Interfaces enforce continuity of T and of the heat flux through harmonic-mean
face conductivities.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from config.materials import (
    C_BLOOD_J_KGK,
    H_CONVECTION_W_M2K,
    RHO_BLOOD_KG_M3,
    T_AIR_C,
    T_BLOOD_C,
    TISSUES,
    Tissue,
)


@dataclass
class ThermalGrid:
    z: np.ndarray          # cell-centre depths, m
    dz: float
    layer_index: np.ndarray
    rho: np.ndarray
    c: np.ndarray
    k: np.ndarray
    w: np.ndarray
    k_face: np.ndarray     # face conductivities, n+1 faces
    h: float
    t_air: float
    t_blood: float


def build_grid(
    tissues: list[Tissue] | None = None,
    dz: float = 1e-4,
    depth: float = 0.05,
) -> ThermalGrid:
    """Build a cell-centred grid over ``[0, depth]``."""
    tissues = TISSUES if tissues is None else tissues
    n_cells = max(2, int(np.ceil(depth / dz)))
    z = (np.arange(n_cells) + 0.5) * dz

    bounds = np.cumsum([0.0] + [t.thickness_m for t in tissues[:-1]])
    layer_index = np.searchsorted(bounds, z, side="right") - 1
    layer_index = np.clip(layer_index, 0, len(tissues) - 1)

    rho = np.array([tissues[i].rho_kg_m3 for i in layer_index], dtype=float)
    c = np.array([tissues[i].c_j_kgk for i in layer_index], dtype=float)
    k = np.array([tissues[i].k_w_mk for i in layer_index], dtype=float)
    w = np.array([tissues[i].perfusion_s for i in layer_index], dtype=float)

    k_face = np.empty(n_cells + 1, dtype=float)
    k_face[0] = k[0]
    k_face[-1] = k[-1]
    k_face[1:-1] = 2.0 * k[:-1] * k[1:] / (k[:-1] + k[1:])

    return ThermalGrid(
        z=z,
        dz=dz,
        layer_index=layer_index,
        rho=rho,
        c=c,
        k=k,
        w=w,
        k_face=k_face,
        h=H_CONVECTION_W_M2K,
        t_air=T_AIR_C,
        t_blood=T_BLOOD_C,
    )


def _solve_tridiagonal(
    lower: np.ndarray, diagonal: np.ndarray, upper: np.ndarray, rhs: np.ndarray
) -> np.ndarray:
    """Thomas algorithm."""
    n = rhs.size
    c_prime = np.zeros(n)
    d_prime = np.zeros(n)
    c_prime[0] = upper[0] / diagonal[0]
    d_prime[0] = rhs[0] / diagonal[0]
    for i in range(1, n):
        m = diagonal[i] - lower[i] * c_prime[i - 1]
        c_prime[i] = upper[i] / m if i < n - 1 else 0.0
        d_prime[i] = (rhs[i] - lower[i] * d_prime[i - 1]) / m
    solution = np.zeros(n)
    solution[-1] = d_prime[-1]
    for i in range(n - 2, -1, -1):
        solution[i] = d_prime[i] - c_prime[i] * solution[i + 1]
    return solution


def pennes_steady_state(grid: ThermalGrid, sar_w_kg: np.ndarray) -> np.ndarray:
    """Steady-state temperature profile, degrees C."""
    n = grid.z.size
    dz = grid.dz
    rho_b_cb_w = RHO_BLOOD_KG_M3 * C_BLOOD_J_KGK * grid.w
    t_b = grid.t_blood

    lower = np.zeros(n)
    diagonal = np.zeros(n)
    upper = np.zeros(n)
    rhs = np.zeros(n)

    # Surface cell (convection at z = 0).
    diagonal[0] = grid.h / dz + grid.k_face[1] / dz**2 + rho_b_cb_w[0]
    upper[0] = -grid.k_face[1] / dz**2
    rhs[0] = grid.h * grid.t_air / dz + rho_b_cb_w[0] * t_b + grid.rho[0] * sar_w_kg[0]

    # Interior cells.
    for i in range(1, n - 1):
        lower[i] = -grid.k_face[i] / dz**2
        diagonal[i] = (grid.k_face[i] + grid.k_face[i + 1]) / dz**2 + rho_b_cb_w[i]
        upper[i] = -grid.k_face[i + 1] / dz**2
        rhs[i] = grid.rho[i] * sar_w_kg[i] + rho_b_cb_w[i] * t_b

    # Deep cell (Dirichlet at z = depth, half a cell away).
    lower[-1] = -grid.k_face[n - 1] / dz**2
    diagonal[-1] = (
        grid.k_face[n - 1] / dz**2
        + 2.0 * grid.k_face[n] / dz**2
        + rho_b_cb_w[-1]
    )
    rhs[-1] = (
        grid.rho[-1] * sar_w_kg[-1]
        + rho_b_cb_w[-1] * t_b
        + 2.0 * grid.k_face[n] * t_b / dz**2
    )

    return _solve_tridiagonal(lower, diagonal, upper, rhs)


def auto_dt(grid: ThermalGrid, safety: float = 0.4) -> float:
    """Stable explicit time step, s."""
    diffusion = (grid.k_face[1:] + grid.k_face[:-1]) / (grid.rho * grid.c * grid.dz**2)
    convection = np.zeros_like(diffusion)
    convection[0] = grid.h / (grid.rho[0] * grid.c[0] * grid.dz)
    perfusion = RHO_BLOOD_KG_M3 * C_BLOOD_J_KGK * grid.w / (grid.rho * grid.c)
    return float(safety * 2.0 / np.max(diffusion + convection + perfusion))


def pennes_transient(
    grid: ThermalGrid,
    sar_w_kg: np.ndarray,
    duration_s: float,
    dt: float | None = None,
) -> np.ndarray:
    """Explicit finite-difference transient, starting from T = T_b."""
    dt = auto_dt(grid) if dt is None else float(dt)
    n_steps = max(1, int(np.ceil(duration_s / dt)))
    dz = grid.dz
    rho_b_cb_w = RHO_BLOOD_KG_M3 * C_BLOOD_J_KGK * grid.w
    storage = grid.rho * grid.c * dz
    t_b = grid.t_blood

    temperature = np.full(grid.z.size, t_b, dtype=float)

    for _ in range(n_steps):
        q_left = np.empty_like(temperature)
        q_right = np.empty_like(temperature)

        q_left[0] = grid.h * (grid.t_air - temperature[0])
        q_left[1:] = grid.k_face[1:-1] * (temperature[:-1] - temperature[1:]) / dz

        q_right[:-1] = grid.k_face[1:-1] * (temperature[1:] - temperature[:-1]) / dz
        q_right[-1] = 2.0 * grid.k_face[-1] * (t_b - temperature[-1]) / dz

        d_t = (
            q_left
            + q_right
            - rho_b_cb_w * (temperature - t_b) * dz
            + grid.rho * sar_w_kg * dz
        ) / storage
        temperature += dt * d_t

    return temperature


def energy_balance(
    grid: ThermalGrid, sar_w_kg: np.ndarray, temperature: np.ndarray
) -> dict[str, float]:
    """Steady-state heat balance: generated = surface + deep + perfusion."""
    dz = grid.dz
    t_b = grid.t_blood
    generated = float(np.sum(grid.rho * sar_w_kg) * dz)
    surface_out = float(grid.h * (temperature[0] - grid.t_air))
    deep_out = float(2.0 * grid.k_face[-1] * (temperature[-1] - t_b) / dz)
    perfusion_out = float(
        np.sum(RHO_BLOOD_KG_M3 * C_BLOOD_J_KGK * grid.w * (temperature - t_b)) * dz
    )
    residual = generated - (surface_out + deep_out + perfusion_out)
    return {
        "generated": generated,
        "surface_out": surface_out,
        "deep_out": deep_out,
        "perfusion_out": perfusion_out,
        "residual": residual,
        "relative_residual": residual / generated if generated else 0.0,
    }


def delta_t_max(temperature: np.ndarray, t_reference: float = T_BLOOD_C) -> float:
    """max(T) - T_b, K (document definition)."""
    return float(np.max(temperature) - t_reference)
