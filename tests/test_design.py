"""Verify molecular screening, original tables, solver output and sensitivity rankings."""

import csv
import itertools
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from plot_ranks import render
from run import verify
from screen import ROOT, TARGET, inputs, joined_halves, screen
from sensitivity import WEIGHTS, analyse, evaluate, write_analysis


class DesignTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.replay = screen("replay")
        cls.paper = screen("paper")

    def test_published_figure(self):
        self.assertEqual(render(), (ROOT / "docs/rankings.svg").read_text(encoding="utf-8"))

    def test_spatial_join_matches_small_brute_force(self):
        # Exhaustively check an independent 7-group subset up to six occurrences.
        _, coef, metric, _ = inputs("replay")
        coef = coef[[0, 1, 2, 3, 4, 13, 14]]
        expected = set()
        for size in range(2, 7):
            for row in itertools.combinations_with_replacement(range(len(coef)), size):
                totals = coef[list(row)].sum(axis=0)
                if (
                    totals[0] == 2 * size - 2
                    and np.linalg.norm((totals[1:4] - TARGET) * metric) <= 1
                ):
                    expected.add(row)
        found = [tuple(row) for batch in joined_halves(coef, metric, 6) for row in batch]
        self.assertTrue(expected)
        self.assertEqual(set(found), expected)
        self.assertEqual(len(found), len(expected))

    def test_screen_constraints(self):
        for mode, pool, size, frontier in (
            ("replay", self.replay, 1403, 17),
            ("paper", self.paper, 7165, 22),
        ):
            with self.subTest(mode=mode):
                _, coef, _, floor = inputs(mode)
                n = pool.counts
                self.assertEqual(n.shape, (size, 29))
                self.assertEqual(len(np.unique(n, axis=0)), size)
                self.assertEqual(len(pool.pareto()), frontier)
                self.assertTrue(np.all(n.sum(axis=1) <= 10))
                self.assertTrue(np.all(n @ (2 - coef[:, 0]) == 2))
                self.assertTrue(np.all(n * (coef[:, 0] - 1) <= n.sum(axis=1)[:, None] - 2))
                red, cp, rho, tb, tm = pool.properties.T
                self.assertTrue(np.all((red <= 1) & (cp >= floor) & (rho > 0)))
                self.assertTrue(np.all((tb > 393) & (tm > 0) & (tm < 313)))
                self.assertTrue(np.all(np.diff(pool.score) >= 0))

    def test_original_table(self):
        with (ROOT / "data/reported.csv").open() as source:
            records = list(csv.DictReader(source))
        self.assertEqual(len(records), 10)
        for i, row in enumerate(records):
            reported = [float(row[key]) for key in ("red", "cp", "rho", "tb", "tm")]
            np.testing.assert_allclose(self.replay.properties[i], reported, rtol=0, atol=0.0005)
            changes = {
                name: (int(row[name]), int(actual))
                for name, actual in zip(self.replay.names, self.replay.counts[i])
                if int(row[name]) != actual
            }
            # The source counts for row eight fail the valence balance as printed.
            expected = {"CHCOO": (1, 0), "CH3O": (0, 1)} if i == 7 else {}
            self.assertEqual(changes, expected)

    def test_gams_exports(self):
        for mode, pool in (("replay", self.replay), ("paper", self.paper)):
            for solver, size in (("baron", 1), ("scip", 10)):
                path = ROOT / "results" / f"{solver}-{mode}.csv"
                self.assertEqual(verify(pool, path), size)

    def test_weighted_baron_solutions(self):
        for mode, pool in (("replay", self.replay), ("paper", self.paper)):
            for scenario in WEIGHTS:
                suffix = "" if scenario == "balanced" else f"-{scenario}"
                with self.subTest(mode=mode, scenario=scenario):
                    path = ROOT / "results" / f"baron-{mode}{suffix}.csv"
                    self.assertEqual(verify(pool, path, scenario), 1)

    def test_reported_weighted_designs(self):
        with (ROOT / "data/reported-weights.csv").open() as source:
            rows = list(csv.DictReader(source))
        self.assertEqual([row["scenario"] for row in rows], list(WEIGHTS))
        pool = self.replay
        _, ranks = analyse(pool)
        for j, row in enumerate(rows):
            (i,) = np.flatnonzero(ranks[:, j] == 1)
            np.testing.assert_array_equal(pool.counts[i], [int(row[g]) for g in pool.names])
            props = [float(row[k]) for k in ("red", "cp", "rho")]
            if row["scenario"] == "cp_only":
                self.assertEqual(props[1], 427.5)
                props[1] = 427.6  # Workbook and sum of the group coefficients.
            np.testing.assert_allclose(pool.properties[i, :3], props, atol=0.0005, rtol=0)

    def test_all_ranks(self):
        for pool, expected in (
            (self.replay, [1, 20, 74, 2, 1, 2]),
            (self.paper, [1, 636, 2, 2, 11, 2]),
        ):
            scores, ranks = analyse(pool)
            np.testing.assert_allclose(scores[:, 0], pool.score)
            np.testing.assert_array_equal(ranks.argmin(axis=0) + 1, expected)
            np.testing.assert_array_equal((ranks == 1).sum(axis=0), np.ones(6))
            self.assertTrue(set(np.array(expected) - 1).issubset(pool.pareto()))
            for j in range(6):
                col = scores[:, j].round(12)
                np.testing.assert_array_equal(ranks[:, j], 1 + np.searchsorted(np.sort(col), col))

    def test_weights(self):
        pool = self.replay
        for invalid in [(0, 0, 0), (1, 1, 1), (-1, 1, -1), (1, 1), (np.nan, 1, -1)]:
            with self.assertRaises(ValueError):
                evaluate(pool, invalid)
        self.assertEqual(evaluate(pool, (0, 0, -1))[0].argmin(), pool.properties[:, 2].argmax())
        np.testing.assert_array_equal(evaluate(pool, (2, 2, -2))[1], evaluate(pool, (1, 1, -1))[1])

    def test_exports(self):
        for mode, pool in (("replay", self.replay), ("paper", self.paper)):
            with TemporaryDirectory() as tmp:
                write_analysis(pool, *analyse(pool), Path(tmp), mode)
                for key in ["winners", "ranks"]:
                    name = f"{mode}-{key}.csv"
                    self.assertEqual(
                        (Path(tmp) / name).read_text(), (ROOT / "results" / name).read_text()
                    )


if __name__ == "__main__":
    unittest.main()
