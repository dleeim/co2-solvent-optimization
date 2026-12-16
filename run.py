"""Run the independent screening workflow without a GAMS installation."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import numpy as np

from screen import screen
from shortlist import PRIORITIES, regret, select


def export(pool, indices, path):
    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["rank", "score", "red", "cp", "rho", "tb", "tm", *pool.names])
        for i in indices:
            values = [pool.score[i], *pool.properties[i]]
            writer.writerow([i + 1, *(f"{v:.9f}" for v in values), *pool.counts[i]])


def verify(pool, path):
    """Compare a top-k GAMS export against the independently ordered designs."""
    with path.open(newline="") as source:
        rows = list(csv.DictReader(source))
    if not rows or len(rows) > len(pool.counts):
        raise ValueError("Expected a nonempty top-k export.")
    for i, row in enumerate(rows):
        if int(row["rank"]) != i + 1:
            raise ValueError("Expected consecutive ranks starting at 1.")
        counts = [int(row[name]) for name in pool.names]
        metrics = [float(row[name]) for name in ("score", "red", "cp", "rho", "tb", "tm")]
        np.testing.assert_array_equal(counts, pool.counts[i])
        np.testing.assert_allclose(metrics, [pool.score[i], *pool.properties[i]], rtol=0, atol=2e-5)
    return len(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["replay", "paper"], default="replay")
    parser.add_argument("--budget", type=int, default=3, help="number of candidates to test")
    parser.add_argument("--check", type=Path, help="check a fresh GAMS export")
    parser.add_argument("--output", type=Path, help="optional CSV output directory")
    args = parser.parse_args()

    pool = screen(args.mode)
    front = pool.pareto()
    loss = regret(pool)
    if not 1 <= args.budget <= len(front):
        parser.error(f"Choose a budget from 1 to {len(front)} on this frontier.")
    chosen = front[select(loss[:, front], args.budget)]
    penalty = loss[:, chosen].min(axis=1)
    print(f"{args.mode} | {len(pool.counts):,} feasible vectors | {len(front)} nondominated")
    print("Rank     RED       Cp      Density    Tb (K)   Tm (K)    Group counts")
    for i in chosen:
        red, cp, rho, tb, tm = pool.properties[i]
        groups = "  ".join(f"{name} x{n}" for name, n in zip(pool.names, pool.counts[i]) if n)
        print(
            f"{i + 1:4}   {red:6.4f}   {cp:6.2f}    {rho:7.4f}   {tb:7.2f}  {tm:7.2f}    {groups}"
        )
    print(f"Worst regret {penalty.max():.6f} | Mean regret {penalty.mean():.6f}")
    if args.check:
        verified = verify(pool, args.check)
        print(f"Verified {verified} solver rows.")
    if args.output:
        args.output.mkdir(exist_ok=True, parents=True)
        export(pool, front, args.output / f"{args.mode}-frontier.csv")
        with (args.output / f"{args.mode}-budget{args.budget}.csv").open("w", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(["scenario", "unrestricted_rank", "shortlist_rank", "regret"])
            for s, label in enumerate(PRIORITIES):
                winner = chosen[loss[s, chosen].argmin()]
                writer.writerow([label, loss[s].argmin() + 1, winner + 1, f"{penalty[s]:.9f}"])


if __name__ == "__main__":
    main()
