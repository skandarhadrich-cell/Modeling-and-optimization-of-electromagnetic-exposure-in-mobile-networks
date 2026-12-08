"""Real-coded Genetic Algorithm (document, step 12)."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from optimization.pso import OptimisationResult


def genetic_algorithm(
    objective,
    bounds,
    population_size: int = 30,
    n_generations: int = 60,
    seed: int = 0,
    crossover_probability: float = 0.9,
    mutation_sigma: float = 0.12,
    elitism: int = 2,
) -> OptimisationResult:
    """Tournament selection, blend crossover, Gaussian mutation, elitism."""
    rng = np.random.default_rng(seed)
    lower = np.array([b[0] for b in bounds], dtype=float)
    upper = np.array([b[1] for b in bounds], dtype=float)
    dimension = lower.size

    population = lower + (upper - lower) * rng.random((population_size, dimension))
    values = np.array([objective(x) for x in population])
    evaluations = population_size

    history = [float(np.min(values))]

    for _ in range(n_generations):
        order = np.argsort(values)
        new_population = [population[order[i]].copy() for i in range(elitism)]

        while len(new_population) < population_size:
            i, j = rng.integers(0, population_size, 2)
            parent_a = population[i] if values[i] < values[j] else population[j]
            i, j = rng.integers(0, population_size, 2)
            parent_b = population[i] if values[i] < values[j] else population[j]

            if rng.random() < crossover_probability:
                alpha = rng.random(dimension)
                child = alpha * parent_a + (1.0 - alpha) * parent_b
            else:
                child = parent_a.copy()

            child = child + rng.normal(0.0, mutation_sigma * (upper - lower), dimension)
            new_population.append(np.clip(child, lower, upper))

        population = np.asarray(new_population)
        values = np.array([objective(x) for x in population])
        evaluations += population_size
        history.append(float(np.min(values)))

    best_index = int(np.argmin(values))
    return OptimisationResult(
        x=population[best_index].copy(),
        value=float(values[best_index]),
        history=np.asarray(history),
        evaluations=evaluations,
        seed=seed,
    )
