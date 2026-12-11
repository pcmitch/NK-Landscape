"""Exhaustive metrics for NK landscapes."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .landscape import NKLandscape


@dataclass(frozen=True)
class LandscapeAnalysis:
    genotype_count: int
    mean_fitness: float
    fitness_std: float
    minimum_fitness: float
    maximum_fitness: float
    global_optimum: str
    global_optimum_fitness: float
    local_optima: tuple[str, ...]
    local_optima_count: int
    ruggedness: float


def analyse_exhaustive(
    landscape: NKLandscape, max_n: int = 20
) -> LandscapeAnalysis:
    """Enumerate the landscape and calculate basic fitness/ruggedness metrics.

    Ruggedness is reported as the fraction of genotypes that are strict
    one-bit-flip local optima. A genotype tied with a neighbour is not
    considered a strict local optimum.
    """
    genotypes, fitnesses = landscape.enumerate_fitness(max_n=max_n)
    n = landscape.n
    local_optima: list[str] = []

    for index, genotype in enumerate(genotypes):
        value = fitnesses[index]
        is_local = True
        for bit in range(n):
            neighbour_index = index ^ (1 << (n - bit - 1))
            if fitnesses[neighbour_index] >= value:
                is_local = False
                break
        if is_local:
            local_optima.append(genotype)

    best_index = int(np.argmax(fitnesses))
    count = len(genotypes)
    return LandscapeAnalysis(
        genotype_count=count,
        mean_fitness=float(np.mean(fitnesses)),
        fitness_std=float(np.std(fitnesses)),
        minimum_fitness=float(np.min(fitnesses)),
        maximum_fitness=float(np.max(fitnesses)),
        global_optimum=genotypes[best_index],
        global_optimum_fitness=float(fitnesses[best_index]),
        local_optima=tuple(local_optima),
        local_optima_count=len(local_optima),
        ruggedness=len(local_optima) / count,
    )
