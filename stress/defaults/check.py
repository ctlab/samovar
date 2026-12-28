"""Lightweight invariants for the defaults study. Run with python check.py."""
from itertools import combinations
from math import comb
import unittest

import numpy as np
import pandas as pd

from design import screening, joint, budgets, AXES
from diagnostics import scaling, dependence, error_transfer
from plan import layers, PRE
from pilot import support, allocation


class Checks(unittest.TestCase):
    def test_smoothed_prediction_excludes_test_and_host(self):
        frame = pd.DataFrame(dict(sample=[1, 2, 1, 1], true=[7, 7, 8, 9606],
                                  rows=[9, 5, 6, 100], taxID_a=[7, 0, 0, 9606]))
        first, second = list(error_transfer(frame))
        self.assertEqual(first["observed"], 0)
        self.assertEqual(first["smoothed"], 5.5/6)
        self.assertEqual(second["smoothed"], .5/10)
        self.assertEqual(second["pooled"], 6.5/16)

    def test_exact_support(self):
        for b in range(1,7):
            draws = list(combinations([0,0,0,1,1,2], b))
            truth = [sum(i in d for d in draws)/comb(6,b) for i in range(4)]
            np.testing.assert_allclose(support(np.array([3,2,1,0]), 6, b), truth)
        with self.assertRaises(ValueError):
            support(np.array([3,2,1]), 6, 7)

    def test_duplicate_is_not_independent(self):
        a = pd.DataFrame(dict(sample=[1,1], true=[1,1], rows=[1,1],
                              taxID_a=[1,0], taxID_b=[1,0]))
        last = list(dependence(a))[-1]
        self.assertEqual(last["any_hit"], .5)
        self.assertEqual(last["independent"], .75)

    def test_replay_weights(self):
        frame = pd.DataFrame(dict(sample=[1,1], rows=[3,1], a=[1,2], b=[1,2]))
        weights = allocation(frame, ["a", "b"], 2, 100, True)
        self.assertEqual(weights.to_dict(), {1:75, 2:25})
        self.assertEqual(allocation(frame, ["a"], 1, 100, True).to_dict(), {1:100})
        self.assertEqual(allocation(frame, ["a"], 2, 100, False).to_dict(), {1:50,2:50})

    def test_scaling_diagnostic(self):
        cases = list(scaling())
        self.assertEqual(len(cases), 35)
        for row in cases:
            if row["valid"]:
                self.assertEqual(row["target"], row["exported"])
                self.assertGreaterEqual(row["minimum"], 0)
            else:
                self.assertTrue(row["minimum"] < 0 or row["target"] != row["exported"])

    def test_design(self):
        for block in (screening, joint, budgets):
            rows = pd.DataFrame(block())
            self.assertFalse(rows.duplicated().any())
            self.assertTrue((rows.groupby("block").factor.nunique() == 1).all())
            self.assertTrue((rows.groupby("block")["level"].nunique() >= 2).all())
            self.assertTrue((rows.loc[rows.databases == 1, "db_overlap"] == "na").all())
        self.assertTrue(all(x["level"] <= x["depth"] for x in budgets()))
        self.assertEqual({x["factor"] for x in screening()}, {v[0] for v in AXES.values()})

    def test_plan(self):
        level = {task:n for n, task in layers()}
        for task, req in PRE.items():
            for parent in req.split():
                self.assertLess(level[parent], level[task])
        self.assertLess(level["1337"], level["1326"])
        self.assertLess(level["1337"], level["1339"])


if __name__ == "__main__":
    unittest.main()
