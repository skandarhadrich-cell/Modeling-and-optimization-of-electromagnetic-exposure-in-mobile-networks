"""M1 validation tests for the physical chain.

Run from the project root::

    python -m pytest validation -q
"""
from __future__ import annotations

import numpy as np
import pytest

from config.materials import TISSUES, Tissue
from config.parameters import (
    BANDWIDTH_HZ,
    KB,
    NEAR_FIELD_BOUNDARY,
    NOISE_FIGURE_DB,
    P_INTERFERENCE_W,
    REFERENCE,
    SIR_DB_REF,
    SPACING_MIN,
    T0_K,
    WAVELENGTH,
)
from models.antenna_array import (
    array_gain_db,
    hpbw_rad,
    normalized_array_factor,
    steering_phases,
    ula_positions,
)
from models.head_model import (
    brain_surface_field,
    power_balance,
    simplified_brain_field,
    solve_layers,
)
from models.propagation import (
    eirp_w,
    free_space_power_density,
    friis_received_power,
    incident_e_field_peak,
)
from models.sar import averaged_sar_10g, peak_sar


# ---------------------------------------------------------------------------
# Operating point and reference link budget
# ---------------------------------------------------------------------------
def test_operating_point():
    assert WAVELENGTH == pytest.approx(0.081025, rel=1e-4)
    assert SPACING_MIN == pytest.approx(0.040512, rel=1e-4)
    assert NEAR_FIELD_BOUNDARY == pytest.approx(0.012896, rel=1e-3)


def test_reference_propagation():
    s = free_space_power_density(20.0, 15.0, 50.0)
    e0 = incident_e_field_peak(s)
    pr = friis_received_power(20.0, 15.0, 0.0, 50.0)
    assert s == pytest.approx(0.020132, rel=1e-4)
    assert e0 == pytest.approx(3.8947, rel=1e-4)
    assert pr == pytest.approx(10.517e-6, rel=1e-3)
    assert eirp_w(20.0, 15.0) == pytest.approx(632.46, rel=1e-3)


def test_reference_communication():
    pr = friis_received_power(
        REFERENCE.p_tx_w, REFERENCE.g_tx_dbi, 0.0, REFERENCE.distance_m
    )
    pn = KB * T0_K * BANDWIDTH_HZ * 10.0 ** (NOISE_FIGURE_DB / 10.0)
    assert pn == pytest.approx(4.013e-13, rel=1e-3)
    assert P_INTERFERENCE_W == pytest.approx(1.0517e-8, rel=1e-3)

    sinr_ref = pr / (P_INTERFERENCE_W + pn)
    rb_ref = BANDWIDTH_HZ * np.log2(1.0 + sinr_ref)
    assert 10.0 * np.log10(sinr_ref) == pytest.approx(SIR_DB_REF, abs=0.05)
    assert rb_ref == pytest.approx(199.3e6, rel=1e-3)

    sinr_min = 2.0 ** (100e6 / BANDWIDTH_HZ) - 1.0
    assert sinr_min == pytest.approx(31.0, rel=1e-6)
    rb_margin = BANDWIDTH_HZ * np.log2(1.0 + 10.0 ** ((10.0 * np.log10(sinr_min) + 3.0) / 10.0))
    assert rb_margin == pytest.approx(119.5e6, rel=1e-3)


def test_exposure_link_invariance():
    """In far field, S / Pr = 4 pi / lambda^2, independent of antenna gain."""
    s = free_space_power_density(20.0, 15.0, 50.0)
    pr = friis_received_power(20.0, 15.0, 0.0, 50.0)
    assert s / pr == pytest.approx(4.0 * np.pi / WAVELENGTH**2, rel=1e-9)


# ---------------------------------------------------------------------------
# Layered solver
# ---------------------------------------------------------------------------
def test_zero_field_zero_sar():
    solution = solve_layers(0.0)
    assert peak_sar(solution) == 0.0


def test_homogeneous_limit():
    """A semi-infinite layer identical to air must not reflect and must keep
    |E| constant (only the phase rotates)."""
    air_like = Tissue("test", "test", 1.0, 0.0, 1.2, float("inf"), 0.026, 1005.0, 0.0)
    solution = solve_layers(1.0, tissues=[air_like])
    assert abs(solution.gamma_in) < 1e-12
    assert np.max(np.abs(np.abs(solution.e_field) - 1.0)) < 1e-12


def test_lossless_interface_power_conservation():
    eta1 = np.sqrt(1.0)
    eta2 = np.sqrt(1.0 / 4.0)
    gamma = (eta2 - eta1) / (eta2 + eta1)
    tau = 1.0 + gamma
    assert 1.0 - abs(gamma) ** 2 == pytest.approx(abs(tau) ** 2 * eta1 / eta2, rel=1e-12)


def test_multilayer_power_balance():
    e0 = incident_e_field_peak(free_space_power_density(20.0, 15.0, 50.0))
    solution = solve_layers(e0, dz=2e-5)
    balance = power_balance(solution)
    assert abs(balance["relative_residual"]) < 1e-3
    assert balance["absorbed"] > 0.0
    assert balance["transmitted_away"] < 1e-6 * balance["incident"]


def test_grid_convergence():
    e0 = incident_e_field_peak(free_space_power_density(20.0, 15.0, 50.0))
    coarse = power_balance(solve_layers(e0, dz=1e-4))
    fine = power_balance(solve_layers(e0, dz=1e-5))
    assert abs(fine["relative_residual"]) < abs(coarse["relative_residual"])
    assert abs(fine["relative_residual"]) < 1e-3


def test_recursive_vs_simplified():
    """The specification formula neglects multiple reflections; the exact
    solver should be within ~10 % of it for this stack."""
    e0 = incident_e_field_peak(free_space_power_density(20.0, 15.0, 50.0))
    solution = solve_layers(e0)
    exact = abs(brain_surface_field(solution))
    simplified = abs(simplified_brain_field(e0))
    ratio = exact / simplified
    assert 0.85 < ratio < 1.05


# ---------------------------------------------------------------------------
# Exposure levels
# ---------------------------------------------------------------------------
def test_scenario_a_below_point_sar_limit():
    e0 = incident_e_field_peak(free_space_power_density(20.0, 15.0, 50.0))
    solution = solve_layers(e0, dz=2e-5)
    assert peak_sar(solution) < 2.0


def test_scenario_b_point_sar_exceeds_limit():
    """0.2 W at 2 cm exceeds the 2 W/kg *point* limit, but not the 10-g proxy.
    This is exactly the averaging caveat documented in ASSUMPTIONS.md."""
    e0 = incident_e_field_peak(free_space_power_density(0.2, 0.0, 0.02))
    solution = solve_layers(e0, dz=2e-5)
    assert peak_sar(solution) > 2.0
    assert np.max(averaged_sar_10g(solution)) < 2.0


# ---------------------------------------------------------------------------
# Antenna array
# ---------------------------------------------------------------------------
def test_array_broadside_and_steering():
    n = 10
    amplitudes = np.ones(n)
    phases = np.zeros(n)
    af = normalized_array_factor(np.array([0.0]), amplitudes, phases)
    assert af[0] == pytest.approx(1.0, rel=1e-12)

    theta0 = np.deg2rad(30.0)
    steered = steering_phases(n, theta0)
    af_steered = normalized_array_factor(np.array([theta0]), amplitudes, steered)
    assert af_steered[0] == pytest.approx(1.0, rel=1e-12)


def test_array_gain_and_hpbw():
    assert array_gain_db(10) == pytest.approx(10.0, rel=1e-12)
    assert hpbw_rad(16) == pytest.approx(1.772 / 16, rel=1e-12)
    assert len(ula_positions(10)) == 10
