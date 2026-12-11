"""Visualisation helpers for binary NK fitness landscapes.

The 2D map uses a Gray-code ordering on two groups of loci. Adjacent cells
horizontally or vertically therefore differ by exactly one bit, making the
map a useful topology-preserving view of the hypercube (with wrap-around
edges omitted).
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from .analysis import LandscapeAnalysis
from .landscape import NKLandscape


def fitness_distribution(fitnesses: np.ndarray):
    values = np.asarray(fitnesses, dtype=float)
    fig, ax = plt.subplots()
    ax.hist(values, bins=min(40, max(10, int(np.sqrt(len(values))))),
            edgecolor="black")
    ax.set_xlabel("Fitness")
    ax.set_ylabel("Number of genotypes")
    ax.set_title("Fitness distribution")
    fig.tight_layout()
    return fig


def fitness_rank_plot(fitnesses: np.ndarray):
    ordered = np.sort(np.asarray(fitnesses, dtype=float))[::-1]
    fig, ax = plt.subplots()
    ax.plot(np.arange(1, len(ordered) + 1), ordered)
    ax.set_xlabel("Genotype rank")
    ax.set_ylabel("Fitness")
    ax.set_title("Ranked fitness landscape")
    fig.tight_layout()
    return fig


def _gray_code(value: int) -> int:
    """Return the binary-reflected Gray code for a non-negative integer."""
    return value ^ (value >> 1)


def _landscape_grid(
    landscape: NKLandscape, fitnesses: np.ndarray | None, max_n: int
) -> tuple[np.ndarray, list[list[str]]]:
    if landscape.n > max_n:
        raise ValueError(f"landscape visualisation is limited to n <= {max_n}")
    if fitnesses is None:
        _, fitnesses = landscape.enumerate_fitness(max_n=max_n)
    values = np.asarray(fitnesses, dtype=float)
    expected = 2 ** landscape.n
    if values.shape != (expected,):
        raise ValueError(f"fitnesses must contain exactly {expected} values")

    row_bits = landscape.n // 2
    col_bits = landscape.n - row_bits
    rows, cols = 2 ** row_bits, 2 ** col_bits
    grid = np.empty((rows, cols), dtype=float)
    genotypes: list[list[str]] = []

    for row in range(rows):
        row_code = format(_gray_code(row), f"0{row_bits}b")
        genotype_row = []
        for col in range(cols):
            col_code = format(_gray_code(col), f"0{col_bits}b")
            genotype = row_code + col_code
            genotype_row.append(genotype)
            grid[row, col] = values[int(genotype, 2)]
        genotypes.append(genotype_row)
    return grid, genotypes


def fitness_landscape_map(
    landscape: NKLandscape,
    fitnesses: np.ndarray | None = None,
    analysis: LandscapeAnalysis | None = None,
    max_n: int = 16,
):
    """Plot all genotype fitnesses as a 2D Gray-code heatmap.

    The genotype bits are split into row and column groups. Gray-code
    ordering ensures that neighbouring cells along either grid axis differ
    at one locus. If an exhaustive analysis is supplied, local and global
    optima are marked on the map.
    """
    grid, genotypes = _landscape_grid(landscape, fitnesses, max_n)
    fig, ax = plt.subplots(figsize=(max(7, grid.shape[1] * 0.34),
                                    max(5, grid.shape[0] * 0.34)))
    image = ax.imshow(grid, origin="lower", aspect="auto", interpolation="nearest")
    colorbar = fig.colorbar(image, ax=ax)
    colorbar.set_label("Fitness")

    if analysis is not None:
        local_optimum_set = set(analysis.local_optima)
        local_positions = {
            genotype: (col, row)
            for row, genotype_row in enumerate(genotypes)
            for col, genotype in enumerate(genotype_row)
            if genotype in local_optimum_set
        }
        if local_positions:
            xs, ys = zip(*local_positions.values())
            ax.scatter(xs, ys, marker="o", s=24, facecolors="none",
                       edgecolors="white", linewidths=0.9,
                       label="Strict local optimum")
        best = analysis.global_optimum
        for row, genotype_row in enumerate(genotypes):
            if best in genotype_row:
                col = genotype_row.index(best)
                ax.scatter([col], [row], marker="*", s=180, color="red",
                           edgecolors="white", linewidths=0.7,
                           label="Global optimum", zorder=5)
                break
        if local_positions or analysis.global_optimum:
            ax.legend(loc="upper right", fontsize="small")

    row_bits = landscape.n // 2
    col_bits = landscape.n - row_bits
    ax.set_title("NK fitness landscape (Gray-code 2D map)")
    ax.set_xlabel(f"Column genotype bits ({col_bits} loci; Gray-code order)")
    ax.set_ylabel(f"Row genotype bits ({row_bits} loci; Gray-code order)")
    ax.set_xticks([])
    ax.set_yticks([])
    fig.tight_layout()
    return fig


def fitness_landscape_surface(
    landscape: NKLandscape,
    fitnesses: np.ndarray | None = None,
    max_n: int = 12,
):
    """Plot the 2D Gray-code fitness map as a 3D surface."""
    grid, _ = _landscape_grid(landscape, fitnesses, max_n)
    rows, cols = grid.shape
    x, y = np.meshgrid(np.arange(cols), np.arange(rows))
    fig = plt.figure(figsize=(10, 7))
    ax = fig.add_subplot(111, projection="3d")
    surface = ax.plot_surface(x, y, grid, cmap="viridis",
                              linewidth=0, antialiased=True)
    fig.colorbar(surface, ax=ax, shrink=0.65, pad=0.1, label="Fitness")
    ax.set_title("NK fitness landscape (3D surface)")
    ax.set_xlabel("Column genotype (Gray-code order)")
    ax.set_ylabel("Row genotype (Gray-code order)")
    ax.set_zlabel("Fitness")
    fig.tight_layout()
    return fig
