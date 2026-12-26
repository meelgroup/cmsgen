"""Usage: python python/tests/test_weights.py"""
import math
import unittest

import pycmsgen

N = 4000


class Weights(unittest.TestCase):
    def share(self, solver, var):
        num = 0
        for _ in range(N):
            sat, model = solver.solve()
            self.assertTrue(sat)
            num += model[var]
        return num / N

    def test_free_variables_follow_their_weight(self):
        for w in (0, 0.005, 0.05, 0.1, 0.5, 0.95, 1.0):
            with self.subTest(w):
                s = pycmsgen.Solver(seed=1)
                s.set_var_weight(2, w)
                self.assertLessEqual(abs(self.share(s, 2) - w), 6 * math.sqrt(w * (1 - w) / N))

    def test_clauses_beat_weights(self):
        s = pycmsgen.Solver()
        s.set_var_weight(1, 0)
        s.add_clause([1])
        self.assertEqual(self.share(s, 1), 1)

    def test_bad_arguments(self):
        s = pycmsgen.Solver()
        for var, w in ((1, -0.1), (1, 1.1), (1, float("nan")), (1, float("inf")), (0, 0.5), (-1, 0.5)):
            with self.subTest((var, w)), self.assertRaises(ValueError):
                s.set_var_weight(var, w)


if __name__ == "__main__":
    unittest.main()
