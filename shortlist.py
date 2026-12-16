"""Select a fixed number of candidates when the operating priority is uncertain."""

from __future__ import annotations

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

from screen import Screen

# Density is already negated in Screen.costs. Row sums are normalised here
# so a scenario with more objectives does not automatically carry more weight.
PRIORITIES = {
    "Balanced": (1, 1, 1),
    "Affinity": (1, 0, 0),
    "Heat capacity": (0, 1, 0),
    "Density": (0, 0, 1),
    "Affinity + heat capacity": (1, 1, 0),
    "Heat capacity + density": (0, 1, 1),
}


def regret(pool: Screen):
    """For each scenario, measure the penalty relative to its unrestricted best."""
    weights = np.array(list(PRIORITIES.values()), dtype=float)
    weights /= weights.sum(axis=1, keepdims=True)
    scores = weights @ pool.costs.T
    return scores - scores.min(axis=1, keepdims=True)


def select(loss, budget):
    """Minimise worst regret, then minimise mean regret among tied portfolios.

    loss[s, i] is the penalty for assigning scenario s to candidate i.
    x[i] selects a candidate, y[s, i] assigns the scenario, and t bounds
    the worst penalty. Fractional assignments cannot improve on choosing
    the best selected candidate in each scenario, so only x is binary.
    """
    loss = np.asarray(loss, dtype=float)
    scenarios, count = loss.shape
    if not 1 <= budget <= count or int(budget) != budget:
        raise ValueError(f"Choose an integer budget from 1 to {count}.")
    if not np.isfinite(loss).all() or (loss < 0).any():
        raise ValueError("Regret values must be finite and nonnegative.")

    x = np.arange(count)
    y = np.arange(count, count + loss.size).reshape(loss.shape)
    t = count + loss.size
    dim = t + 1
    # One budget row, one assignment per scenario, y <= x, and regret <= t.
    budget_row = np.zeros(dim)
    budget_row[x] = 1
    assignment = np.zeros((scenarios, dim))
    links = np.zeros((loss.size, dim))
    worst = np.zeros((scenarios, dim))
    for s in range(scenarios):
        assignment[s, y[s]] = 1
        links[y[s] - count, y[s]] = 1
        links[y[s] - count, x] = -1
        worst[s, y[s]] = loss[s]
        worst[s, t] = -1
    constraints = [
        LinearConstraint(budget_row, budget, budget),
        LinearConstraint(assignment, 1, 1),
        LinearConstraint(links, -np.inf, 0),
        LinearConstraint(worst, -np.inf, 0),
    ]

    def solve(objective, cap):
        result = milp(
            objective,
            integrality=(np.arange(dim) < count).astype(int),
            bounds=Bounds(np.zeros(dim), np.r_[np.ones(t), cap]),
            constraints=constraints,
            options={"mip_rel_gap": 0.0},
        )
        if not result.success:
            raise RuntimeError(result.message)
        return result

    first = solve(np.r_[np.zeros(t), 1.0], np.inf)
    second = solve(np.r_[np.zeros(count), loss.ravel() / scenarios, 0.0], first.fun + 1e-8)
    chosen = np.flatnonzero(second.x[x] > 0.5)
    actual = loss[:, chosen].min(axis=1)
    if len(chosen) != budget or abs(actual.max() - first.fun) > 1e-6:
        raise RuntimeError("The returned shortlist failed the budget or regret check.")
    return chosen
