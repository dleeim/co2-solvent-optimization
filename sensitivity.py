"""Re-rank every feasible group-count vector for each weight vector in the report."""

import csv

import numpy as np
from scipy.stats import rankdata

from screen import ROOT, Screen


def read_weights():
    with (ROOT / "data/weights.csv").open(newline="") as source:
        rows = list(csv.DictReader(source))
    return {row["scenario"]: tuple(float(row[k]) for k in ("red", "cp", "rho")) for row in rows}


WEIGHTS = read_weights()


def evaluate(pool: Screen, weights):
    """Return scores and competition ranks. Matrix rows follow the balanced ranking."""
    signed = np.asarray(weights, dtype=float)
    if signed.shape != (3,) or not np.all(np.isfinite(signed)) or not signed.any():
        raise ValueError("Supply three finite weights, at least one nonzero.")
    if signed[0] < 0 or signed[1] < 0 or signed[2] > 0:
        raise ValueError("Minimise RED and Cp, maximise density.")
    # Screen.costs already reverses density. Apply each magnitude once.
    scores = pool.costs @ np.abs(signed)
    # Ignore floating-point noise when two designs have the same property.
    ranks = rankdata(scores.round(12), method="min")
    return scores, ranks


def analyse(pool):
    scores, ranks = zip(*(evaluate(pool, w) for w in WEIGHTS.values()))
    return np.column_stack(scores), np.column_stack(ranks)


def write_analysis(pool, scores, ranks, directory, mode):
    directory.mkdir(exist_ok=True, parents=True)
    with (directory / f"{mode}-winners.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            [
                "scenario",
                "w_red",
                "w_cp",
                "w_rho",
                "balanced_rank",
                "score",
                "red",
                "cp",
                "rho",
                "tb",
                "tm",
                *pool.names,
            ]
        )
        for j, (name, weights) in enumerate(WEIGHTS.items()):
            for i in np.flatnonzero(ranks[:, j] == 1):
                writer.writerow(
                    [
                        name,
                        *map(int, weights),
                        i + 1,
                        f"{scores[i, j]:.9f}",
                        *(f"{v:.9f}" for v in pool.properties[i]),
                        *pool.counts[i],
                    ]
                )

    with (directory / f"{mode}-ranks.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["balanced_rank", "red", "cp", "rho", *list(WEIGHTS)[1:]])
        for i in range(len(ranks)):
            writer.writerow([i + 1, *(f"{v:.9f}" for v in pool.properties[i, :3]), *ranks[i, 1:]])
