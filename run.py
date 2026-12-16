"""Run the independent screening workflow without a GAMS installation."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

from screen import screen
from sensitivity import WEIGHTS, analyse, evaluate, write_analysis


def export(pool, indices, path):
    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["rank", "score", "red", "cp", "rho", "tb", "tm", *pool.names])
        for i in indices:
            values = [pool.score[i], *pool.properties[i]]
            writer.writerow([i + 1, *(f"{v:.9f}" for v in values), *pool.counts[i]])


def verify(pool, path, scenario="balanced"):
    """Compare a top-k GAMS export against the independently ordered designs."""
    with path.open(newline="") as source:
        rows = list(csv.DictReader(source))
    if not rows or len(rows) > len(pool.counts):
        raise ValueError("Expected a nonempty top-k export.")
    scores, ranks = evaluate(pool, WEIGHTS[scenario])
    seen = set()
    ordered = np.sort(ranks)
    for pos, row in enumerate(rows):
        if int(row["rank"]) != pos + 1:
            raise ValueError("Expected consecutive ranks starting at 1.")
        counts = [int(row[name]) for name in pool.names]
        metrics = [float(row[name]) for name in ("score", "red", "cp", "rho", "tb", "tm")]
        ids = np.flatnonzero((pool.counts == counts).all(axis=1))
        if len(ids) != 1:
            raise ValueError("Solver returned a design outside the feasible pool.")
        i = ids[0]
        if i in seen or ranks[i] != ordered[pos]:
            raise ValueError("Solver and independent rankings disagree.")
        seen.add(i)
        np.testing.assert_allclose(metrics, [scores[i], *pool.properties[i]], rtol=0, atol=2e-5)
    return len(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["replay", "paper"], default="replay")
    parser.add_argument(
        "--scenario", choices=WEIGHTS, default="balanced", help="weights for --check"
    )
    parser.add_argument("--check", type=Path, help="compare a GAMS CSV against Python")
    parser.add_argument(
        "--output", type=Path, help="export the frontier, winners and complete rankings"
    )
    args = parser.parse_args()
    pool = screen(args.mode)
    scores, ranks = analyse(pool)
    front = pool.pareto()
    print(f"{args.mode} | {len(ranks):,} feasible combinations | {len(front)} Pareto-efficient")
    print("Scenario          Balanced rank      RED       Cp       Density")
    for j, name in enumerate(WEIGHTS):
        for i in np.flatnonzero(ranks[:, j] == 1):
            red, cp, density = pool.properties[i, :3]
            print(f"{name:17} {i + 1:13}  {red:8.4f}  {cp:7.2f}    {density:8.4f}")
    print(f"{np.count_nonzero((ranks == 1).any(axis=1))} distinct winners")
    if args.check:
        count = verify(pool, args.check, args.scenario)
        print(f"Verified {count} solver rows for {args.scenario}.")
    if args.output:
        write_analysis(pool, scores, ranks, args.output, args.mode)
        export(pool, front, args.output / f"{args.mode}-frontier.csv")


if __name__ == "__main__":
    main()
