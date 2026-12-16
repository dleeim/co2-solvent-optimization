"""Exact multiset screening and independent verification of the GAMS design model."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from itertools import combinations_with_replacement
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent
TARGET = np.array([15.7, 5.2, 5.8])
LOW = np.array([0.0716, 427.6, 3.8956])
HIGH = np.array([1.0, 721.75, 6.5317])
RADIUS = 3.3
SIZE_LIMIT = 10


@dataclass(frozen=True)
class Screen:
    names: tuple[str, ...]
    counts: np.ndarray  # integer counts, one row per candidate
    properties: np.ndarray  # RED, heat capacity, molar density, boiling K, melting K
    costs: np.ndarray  # three signed and scaled objectives, lower is better

    @property
    def score(self):
        return self.costs.sum(axis=1)

    def pareto(self):
        """Indices of all nondominated rows. Equal scores alone do not imply dominance."""
        front = []
        for i, point in enumerate(self.costs):
            # The input is sorted by a sum with strictly positive weights.
            if front:
                delta = self.costs[front] - point
                if np.any((delta <= 0).all(axis=1) & (delta < 0).any(axis=1)):
                    continue
            front.append(i)
        return np.asarray(front, dtype=int)


def inputs(mode):
    with (ROOT / "data/groups.csv").open(newline="") as source:
        reader = csv.reader(source)
        next(reader)
        rows = list(reader)
    names = tuple(row[0] for row in rows)
    # valence, dispersion, polar, hydrogen bonding, Cp, volume, Tb, Tm
    coef = np.array([row[1:] for row in rows], dtype=float)
    if mode == "paper":
        return names, coef, np.array([2, 1, 1]) / RADIUS, 0.0
    if mode == "replay":
        coef[names.index("C=C"), 5] = -0.0021
        return names, coef, np.array([2, 2, 2]) / RADIUS, LOW[1]
    raise ValueError("Choose 'paper' or 'replay'.")


def joined_halves(coef, metric, limit):
    """Generate each valence-balanced multiset inside the RED ball once.

    Split a sorted tuple at its midpoint. Its last left index must not exceed
    its first right index. One extra coordinate at spacing 2 enforces exact
    integer valence equality inside a unit-radius spatial search.
    """
    halves = {}
    for length in range(1, (limit + 1) // 2 + 1):
        choices = combinations_with_replacement(range(len(coef)), length)
        indices = np.array(list(choices), dtype=np.int16)
        halves[length] = indices, coef[indices, :4].sum(axis=1)

    for size in range(2, limit + 1):
        left, x = halves[size // 2]
        right, y = halves[size - size // 2]
        target = np.column_stack((2 * (2 * size - 2 - x[:, 0]), (TARGET - x[:, 1:]) * metric))
        points = np.column_stack((2 * y[:, 0], y[:, 1:] * metric))
        for pivot in range(len(coef)):
            li = np.flatnonzero(left[:, -1] == pivot)
            ri = np.flatnonzero(right[:, 0] >= pivot)
            pairs = cKDTree(target[li]).sparse_distance_matrix(
                cKDTree(points[ri]), 1 + 1e-10, output_type="ndarray"
            )
            if pairs.size:
                yield np.hstack((left[li[pairs["i"]]], right[ri[pairs["j"]]]))


def screen(mode="replay", limit=SIZE_LIMIT):
    """Apply the property and bonding constraints, then rank by equal weights."""
    if not 2 <= limit <= SIZE_LIMIT:
        raise ValueError("Group limit must be between 2 and 10.")
    names, coef, metric, cp_floor = inputs(mode)
    rows = [
        np.bincount(item, minlength=len(names))
        for batch in joined_halves(coef, metric, limit)
        for item in batch
    ]
    if not rows:
        raise ValueError("No feasible candidates.")
    n = np.array(rows)
    total = n.sum(axis=1)
    # Restore the decimal precision of the table before bound checks.
    prop = np.round(n @ coef, 4)
    valence, _, _, _, cp, vm, tb, tm = prop.T
    red = np.linalg.norm((prop[:, 1:4] - TARGET) * metric, axis=1)
    volume = 0.0123 + vm
    valid = (
        (valence == 2 * total - 2)
        & ((n * (coef[:, 0] - 1)).max(axis=1) <= total - 2)
        & (red <= 1 + 1e-12)
        & (cp >= cp_floor)
        & (volume > 0)
        & (tm > 1)
        & (tm < np.exp(313 / 144.0977))
        & (tb > np.exp(393 / 244.7889))
    )
    if not valid.any():
        raise ValueError("No feasible candidates.")
    values = np.column_stack(
        (
            red[valid],
            cp[valid],
            1 / volume[valid],
            244.7889 * np.log(tb[valid]),
            144.0977 * np.log(tm[valid]),
        )
    )
    costs = (values[:, :3] - LOW) / (HIGH - LOW) * [1, 1, -1]
    # Lexicographic group counts break numerical ties independently of tree order.
    counts = n[valid]
    order = np.lexsort((*counts.T[::-1], costs.sum(axis=1)))
    return Screen(names, counts[order], values[order], costs[order])
