"""Plotting helpers for NK landscape results."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np


def fitness_distribution(fitnesses: np.ndarray):
    fig, ax = plt.subplots()
    ax.hist(fitnesses, bins=min(40, max(10, int(np.sqrt(len(fitnesses))))),
            edgecolor="black")
    ax.set_xlabel("Fitness")
    ax.set_ylabel("Number of genotypes")
    ax.set_title("Fitness distribution")
    fig.tight_layout()
    return fig


def fitness_rank_plot(fitnesses: np.ndarray):
    ordered = np.sort(np.asarray(fitnesses))[::-1]
    fig, ax = plt.subplots()
    ax.plot(np.arange(1, len(ordered) + 1), ordered)
    ax.set_xlabel("Genotype rank")
    ax.set_ylabel("Fitness")
    ax.set_title("Ranked fitness landscape")
    fig.tight_layout()
    return fig
