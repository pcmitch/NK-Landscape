"""Generation and evaluation of binary NK fitness landscapes."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
from typing import Iterable

import numpy as np


@dataclass
class NKLandscape:
    """A fixed binary NK landscape.

    Parameters
    ----------
    n:
        Number of loci.
    k:
        Number of other loci influencing each locus (0 <= k < n).
    seed:
        Optional seed for reproducible generation.
    interactions:
        Either "random" (default) or "adjacent" (circular neighbours).
    """

    n: int
    k: int
    seed: int | None = None
    interactions: str = "random"

    def __post_init__(self) -> None:
        if not isinstance(self.n, int) or self.n < 2:
            raise ValueError("n must be an integer >= 2")
        if not isinstance(self.k, int) or not 0 <= self.k < self.n:
            raise ValueError("k must be an integer satisfying 0 <= k < n")
        if self.interactions not in {"random", "adjacent"}:
            raise ValueError("interactions must be 'random' or 'adjacent'")

        self._rng = np.random.default_rng(self.seed)
        self.neighbours = self._make_neighbours()
        self.contribution_tables = self._rng.random((self.n, 2 ** (self.k + 1)))

    def _make_neighbours(self) -> tuple[tuple[int, ...], ...]:
        result: list[tuple[int, ...]] = []
        for locus in range(self.n):
            if self.k == 0:
                result.append(())
            elif self.interactions == "adjacent":
                result.append(tuple((locus + offset) % self.n
                                    for offset in range(1, self.k + 1)))
            else:
                choices = [j for j in range(self.n) if j != locus]
                result.append(tuple(sorted(
                    self._rng.choice(choices, size=self.k, replace=False).tolist()
                )))
        return tuple(result)

    @staticmethod
    def _bits(genotype: str | Iterable[int] | np.ndarray, n: int) -> np.ndarray:
        if isinstance(genotype, str):
            if len(genotype) != n or any(bit not in "01" for bit in genotype):
                raise ValueError(f"genotype must be a binary string of length {n}")
            bits = np.fromiter((int(bit) for bit in genotype), dtype=np.int8)
        else:
            bits = np.asarray(list(genotype), dtype=np.int8)
            if bits.shape != (n,) or not np.isin(bits, (0, 1)).all():
                raise ValueError(f"genotype must contain exactly {n} binary values")
        return bits

    def contributions(self, genotype: str | Iterable[int] | np.ndarray) -> np.ndarray:
        """Return the N locus-level contributions for a genotype."""
        bits = self._bits(genotype, self.n)
        values = np.empty(self.n, dtype=float)
        for locus, neighbours in enumerate(self.neighbours):
            indices = (locus,) + neighbours
            table_index = 0
            for index in indices:
                table_index = (table_index << 1) | int(bits[index])
            values[locus] = self.contribution_tables[locus, table_index]
        return values

    def fitness(self, genotype: str | Iterable[int] | np.ndarray) -> float:
        """Return mean fitness in [0, 1]."""
        return float(self.contributions(genotype).mean())

    def genotype_from_index(self, index: int) -> str:
        """Convert an integer in [0, 2**N) to an N-bit genotype."""
        if not isinstance(index, int) or not 0 <= index < 2 ** self.n:
            raise ValueError(f"index must be in [0, {2 ** self.n - 1}]")
        return format(index, f"0{self.n}b")

    def enumerate_fitness(self, max_n: int = 20) -> tuple[list[str], np.ndarray]:
        """Enumerate all genotypes and their fitness values."""
        if self.n > max_n:
            raise ValueError(f"exhaustive enumeration is limited to n <= {max_n}")
        genotypes = [self.genotype_from_index(i) for i in range(2 ** self.n)]
        fitnesses = np.fromiter((self.fitness(g) for g in genotypes),
                                dtype=float, count=len(genotypes))
        return genotypes, fitnesses
