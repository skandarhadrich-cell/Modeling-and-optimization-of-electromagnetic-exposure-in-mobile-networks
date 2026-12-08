"""M2 validation tests: Pennes, membrane, communication, energy/cost."""
from __future__ import annotations

import numpy as np
import pytest

from config.materials import (
    C_BLOOD_J_KGK,
    RHO_BLOOD_KG_M3,
    TISSUES,
    Tissue,
)
from config.parameters import (
    P_INTERFERENCE_W,
    RB_MIN_BPS,
    REFERENCE,
    SCENARIO_A,
    WAVELENGTH,
)
from experiments.common import scenario_exposure
from models.communication import (
    required_eirp,
    required_received_power,
    shannon_rate,
    sinr_min_for_rate,
    thermal_noise_power,
)
from models.energy_cost import antenna_cost, energy_consumption
from models.membrane import delta_vm
from models.sar import sar_profile
from models.thermal import (
    build_grid,
    energy_balance,
    pennes_steady_state,
    pennes_transient,
)


def _sar_on_grid(exposure):
    grid = build_grid(TISSUES, dz=1e-4, depth=0.05)
    sar = np.interp(
        grid.z,
        exposure["solution"].z,
        sar_profile(exposure["solution"]),
        left=0.0,
        right=0.0,
    )
    return grid, sar


def test_pennes_homogeneous_limit():
    """With negligible conduction, the steady state must equal
    dT_inf = rho SAR / (rho_b c_b w_b)."""
    tissue = Tissue("h", "h", 1.0, 1.0, 1000.0, float("inf"), 1e-12, 3000.0, 0.01)
    grid = build_grid([tissue], dz=1e-4, depth=0.01)
    temperature = pennes_steady_state(grid, np.ones(grid.z.size))
    expected = 1000.0 / (RHO_BLOOD_KG_M3 * C_BLOOD_J_KGK * 0.01)
    assert temperature[grid.z.size // 2] - 37.0 == pytest.approx(expected, rel=1e-9)


def test_pennes_energy_balance():
    exposure = scenario_exposure(SCENARIO_A, REFERENCE.g_tx_dbi)
    grid, sar = _sar_on_grid(exposure)
    temperature = pennes_steady_state(grid, sar)
    balance = energy_balance(grid, sar, temperature)
    assert abs(balance["relative_residual"]) < 1e-5


def test_transient_matches_steady_state():
    exposure = scenario_exposure(SCENARIO_A, REFERENCE.g_tx_dbi)
    grid, sar = _sar_on_grid(exposure)
    baseline = pennes_steady_state(grid, np.zeros_like(sar))
    steady = pennes_steady_state(grid, sar)
    transient = pennes_transient(grid, sar, 3600.0)
    increment_steady = float(np.max(steady - baseline))
    increment_transient = float(np.max(transient - baseline))
    assert increment_transient == pytest.approx(increment_steady, rel=1e-2)


def test_thermal_constraint_not_binding():
    exposure = scenario_exposure(SCENARIO_A, REFERENCE.g_tx_dbi)
    grid, sar = _sar_on_grid(exposure)
    baseline = pennes_steady_state(grid, np.zeros_like(sar))
    steady = pennes_steady_state(grid, sar)
    assert float(np.max(steady - baseline)) < 2.0


def test_membrane_is_tiny():
    value = delta_vm(0.382, TISSUES[-1].sigma_s_m)
    assert 1e-10 < value < 1e-8


def test_communication_floor():
    pn = thermal_noise_power()
    pr_min = required_received_power(RB_MIN_BPS, P_INTERFERENCE_W, pn)
    assert pr_min == pytest.approx(0.326e-6, rel=1e-2)
    eirp = required_eirp(pr_min, 50.0, WAVELENGTH)
    assert eirp == pytest.approx(19.6, rel=1e-2)


def test_sinr_and_rate():
    assert sinr_min_for_rate(RB_MIN_BPS) == pytest.approx(31.0, rel=1e-6)
    rate = shannon_rate(sinr_min_for_rate(RB_MIN_BPS))
    assert rate == pytest.approx(RB_MIN_BPS, rel=1e-9)


def test_energy_and_cost():
    assert energy_consumption(20.0, 3600.0) == pytest.approx(72000.0)
    assert antenna_cost(10) == pytest.approx(10.0)
