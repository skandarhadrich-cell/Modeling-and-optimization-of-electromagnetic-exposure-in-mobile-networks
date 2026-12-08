"""Objective function J(X) and the linear scaling model (document, step 1).

Because SAR, the SAR-induced temperature rise and the incident field are all
linear in EIRP, the expensive EM and Pennes solves are performed **once** at
the reference point; every objective evaluation then uses exact scaling:

    SAR   = k_sar * EIRP
    dT    = k_dt  * EIRP
    dV_m  = k_vm  * sqrt(EIRP)
    P_r   = k_pr  * EIRP

Only the Shannon rate is nonlinear.  This keeps PSO/GA cheap without
approximating the physics.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from config.materials import TISSUES
from config.parameters import (
    G_ELEMENT_DBI,
    P_INTERFERENCE_W,
    PHASE1_WEIGHTS,
    REFERENCE,
    SCENARIO_A,
    WAVELENGTH,
)
from experiments.common import reference_values, scenario_exposure
from models.communication import shannon_rate, sinr, thermal_noise_power
from models.energy_cost import antenna_cost, energy_consumption
from models.head_model import brain_surface_field
from models.membrane import delta_vm
from models.sar import sar_profile
from models.thermal import build_grid, pennes_steady_state
from optimization.constraints import normalised_constraints, penalty


@dataclass
class ModelContext:
    g_element: float
    distance_m: float
    duration_s: float
    p_tx_max_w: float
    n_ref: int
    p_ref_w: float
    eirp_ref_w: float
    sar0_w_kg: float
    dt0_k: float
    dvm0_v: float
    e0_j: float
    rb0_bps: float
    c0: float
    pn_w: float
    pi_w: float
    pr_per_eirp: float
    sar_per_eirp: float
    dt_per_eirp: float
    dvm_per_sqrt_eirp: float
    weights: np.ndarray
    mu: float = 1e3

    # ------------------------------------------------------------------
    def evaluate(self, p_tx_w: float, n_elements: int) -> dict:
        eirp = p_tx_w * self.g_element * n_elements
        sar = self.sar_per_eirp * eirp
        delta_t = self.dt_per_eirp * eirp
        dvm = self.dvm_per_sqrt_eirp * np.sqrt(max(eirp, 0.0))
        pr = self.pr_per_eirp * eirp
        rate = shannon_rate(sinr(pr, self.pi_w, self.pn_w))
        energy = energy_consumption(p_tx_w, self.duration_s)
        cost = antenna_cost(n_elements)

        terms = {
            "sar": sar / self.sar0_w_kg,
            "delta_t": delta_t / self.dt0_k,
            "delta_vm": abs(dvm) / self.dvm0_v,
            "energy": energy / self.e0_j,
            "rate": rate / self.rb0_bps,
            "cost": cost / self.c0,
        }
        w = self.weights
        objective = (
            w[0] * terms["sar"]
            + w[1] * terms["delta_t"]
            + w[2] * terms["delta_vm"]
            + w[3] * terms["energy"]
            - w[4] * terms["rate"]
            + w[5] * terms["cost"]
        )

        constraints = normalised_constraints(
            sar, delta_t, dvm, rate, p_tx_w, self.p_tx_max_w
        )
        return {
            "p_tx_w": p_tx_w,
            "n_elements": n_elements,
            "eirp_w": eirp,
            "sar_w_kg": sar,
            "delta_t_k": delta_t,
            "delta_vm_v": dvm,
            "received_power_w": pr,
            "rate_bps": rate,
            "energy_j": energy,
            "cost": cost,
            "terms": terms,
            "objective": float(objective),
            "constraints": constraints,
            "feasible": constraints.feasible,
            "penalty": penalty(constraints, self.mu),
            "objective_penalised": float(objective + penalty(constraints, self.mu)),
        }

    # ------------------------------------------------------------------
    def describe(self) -> str:
        return (
            f"ModelContext: EIRP_ref={self.eirp_ref_w:.2f} W, "
            f"SAR0={self.sar0_w_kg:.4e} W/kg, dT0={self.dt0_k:.4e} K, "
            f"dVm0={self.dvm0_v:.4e} V, Rb0={self.rb0_bps / 1e6:.1f} Mbit/s"
        )


def build_context(g_element_dbi: float | None = None) -> ModelContext:
    """Calibrate all reference values and linear scaling coefficients.

    ``g_element_dbi`` is an optional what-if override; the default is
    ``G_ELEMENT_DBI`` (5 dBi), so the standard chain is unchanged.
    """
    if g_element_dbi is None:
        g_element_dbi = G_ELEMENT_DBI
    values = reference_values()
    exposure = scenario_exposure(SCENARIO_A, REFERENCE.g_tx_dbi)

    eirp_ref = values["eirp_a_w"]
    sar0 = exposure["peak_sar"]
    sar_per_eirp = sar0 / eirp_ref

    grid = build_grid(TISSUES, dz=1e-4, depth=0.05)
    sar_ref = np.interp(
        grid.z,
        exposure["solution"].z,
        sar_profile(exposure["solution"]),
        left=0.0,
        right=0.0,
    )
    baseline = pennes_steady_state(grid, np.zeros_like(sar_ref))
    steady = pennes_steady_state(grid, sar_ref)
    dt0 = float(np.max(steady - baseline))
    dt_per_eirp = dt0 / eirp_ref

    dvm0 = delta_vm(
        abs(brain_surface_field(exposure["solution"])), TISSUES[-1].sigma_s_m
    )
    dvm_per_sqrt_eirp = dvm0 / np.sqrt(eirp_ref)

    pn = thermal_noise_power()
    pi = P_INTERFERENCE_W
    rb0 = shannon_rate(values["received_power_a_w"] / (pi + pn))
    e0_j = energy_consumption(REFERENCE.p_tx_w, SCENARIO_A.duration_s)
    c0 = antenna_cost(REFERENCE.n_elements)

    return ModelContext(
        g_element=10.0 ** (g_element_dbi / 10.0),
        distance_m=SCENARIO_A.distance_m,
        duration_s=SCENARIO_A.duration_s,
        p_tx_max_w=SCENARIO_A.p_tx_max_w,
        n_ref=REFERENCE.n_elements,
        p_ref_w=REFERENCE.p_tx_w,
        eirp_ref_w=eirp_ref,
        sar0_w_kg=sar0,
        dt0_k=dt0,
        dvm0_v=dvm0,
        e0_j=e0_j,
        rb0_bps=rb0,
        c0=c0,
        pn_w=pn,
        pi_w=pi,
        pr_per_eirp=(WAVELENGTH / (4.0 * np.pi * SCENARIO_A.distance_m)) ** 2,
        sar_per_eirp=sar_per_eirp,
        dt_per_eirp=dt_per_eirp,
        dvm_per_sqrt_eirp=dvm_per_sqrt_eirp,
        weights=PHASE1_WEIGHTS.copy(),
    )
