"""Cross-check the search, the archived numerical results and the MILP."""

import csv
import itertools
import unittest

import numpy as np

from run import verify
from screen import ROOT, TARGET, inputs, joined_halves, screen
from shortlist import regret, select


class DesignTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.replay = screen("replay")
        cls.paper = screen("paper")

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

    def test_scenario_winners(self):
        ranks = regret(self.replay).argmin(axis=1) + 1
        np.testing.assert_array_equal(ranks, [1, 20, 74, 2, 1, 2])

    def test_milp_against_every_three_candidate_subset(self):
        for pool in (self.replay, self.paper):
            front = pool.pareto()
            loss = regret(pool)[:, front]

            def objective(indices, loss=loss):
                best = loss[:, list(indices)].min(axis=1)
                return best.max(), best.mean()

            expected = min(objective(c) for c in itertools.combinations(range(len(front)), 3))
            chosen = select(loss, 3)
            np.testing.assert_allclose(objective(chosen), expected, atol=1e-7)
            if pool is self.replay:
                np.testing.assert_array_equal(front[chosen] + 1, [1, 2, 74])

    def test_budget_limits(self):
        front = self.replay.pareto()
        loss = regret(self.replay)[:, front]
        for budget in (0, -1, 18):
            with self.assertRaises(ValueError):
                select(loss, budget)
        self.assertEqual(loss[:, select(loss, 4)].min(axis=1).max(), 0)


if __name__ == "__main__":
    unittest.main()
