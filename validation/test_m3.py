"""M3 validation tests: objective context, constraints, PSO/GA agreement."""
from __future__ import annotations

import numpy as np
import pytest

from config.parameters import RB_MIN_BPS, WAVELENGTH
from models.communication import required_eirp, required_received_power
from optimization.genetic_algorithm import genetic_algorithm
from optimization.objective import build_context
from optimization.pso import pso


@pytest.fixture(scope="module")
def context():
    return build_context()


def test_reference_terms_are_unity(context):
    reference = context.evaluate(20.0, 10)
    for key, value in reference["terms"].items():
        assert value == pytest.approx(1.0, rel=1e-9), key
    assert reference["objective"] == pytest.approx(-0.03, abs=1e-9)
    assert reference["feasible"]


def test_low_power_is_penalised(context):
    result = context.evaluate(0.01, 1)
    assert not result["feasible"]
    assert result["penalty"] > 0.0
    assert result["objective_penalised"] > result["objective"]


def test_pareto_is_monotonic(context):
    sar_values = []
    for rb_min in (50e6, 100e6, 200e6):
        pr_min = required_received_power(rb_min, context.pi_w, context.pn_w)
        eirp = required_eirp(pr_min, context.distance_m, WAVELENGTH)
        sar_values.append(context.sar_per_eirp * eirp)
    assert sar_values[0] < sar_values[1] < sar_values[2]


def test_pso_and_ga_agree(context):
    n = 3
    objective = lambda x: context.evaluate(x[0], n)["objective_penalised"]
    bounds = [(0.01, 40.0)]

    pso_result = pso(objective, bounds, n_particles=20, n_iterations=50, seed=0)
    ga_result = genetic_algorithm(
        objective, bounds, population_size=20, n_generations=50, seed=0
    )

    assert pso_result.value == pytest.approx(ga_result.value, abs=1e-3)
    assert pso_result.value < -0.252
    assert abs(pso_result.x[0] - 8.98) < 0.5
