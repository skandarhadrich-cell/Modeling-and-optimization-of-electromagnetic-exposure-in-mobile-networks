"""Particle Swarm Optimisation (document, step 12)."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class OptimisationResult:
    x: np.ndarray
    value: float
    history: np.ndarray
    evaluations: int
    seed: int


def pso(
    objective,
    bounds,
    n_particles: int = 30,
    n_iterations: int = 60,
    seed: int = 0,
    inertia: float = 0.7,
    cognitive: float = 1.5,
    social: float = 1.5,
) -> OptimisationResult:
    """Standard global-best PSO with box bounds."""
    rng = np.random.default_rng(seed)
    lower = np.array([b[0] for b in bounds], dtype=float)
    upper = np.array([b[1] for b in bounds], dtype=float)
    dimension = lower.size

    position = lower + (upper - lower) * rng.random((n_particles, dimension))
    velocity = np.zeros_like(position)

    personal_best = position.copy()
    personal_value = np.array([objective(x) for x in position])
    evaluations = n_particles

    best_index = int(np.argmin(personal_value))
    global_best = personal_best[best_index].copy()
    global_value = float(personal_value[best_index])
    history = [global_value]

    for _ in range(n_iterations):
        r1 = rng.random((n_particles, dimension))
        r2 = rng.random((n_particles, dimension))
        velocity = (
            inertia * velocity
            + cognitive * r1 * (personal_best - position)
            + social * r2 * (global_best - position)
        )
        position = np.clip(position + velocity, lower, upper)

        values = np.array([objective(x) for x in position])
        evaluations += n_particles

        improved = values < personal_value
        personal_best[improved] = position[improved]
        personal_value[improved] = values[improved]

        best_index = int(np.argmin(personal_value))
        if personal_value[best_index] < global_value:
            global_value = float(personal_value[best_index])
            global_best = personal_best[best_index].copy()

        history.append(global_value)

    return OptimisationResult(
        x=global_best,
        value=global_value,
        history=np.asarray(history),
        evaluations=evaluations,
        seed=seed,
    )
