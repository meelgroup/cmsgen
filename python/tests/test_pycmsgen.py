"""Usage: python python/tests/test_pycmsgen.py"""
import itertools
import os
import subprocess
import sys
import time
import unittest
from array import array

import pycmsgen
from pycmsgen import Solver

HERE = os.path.dirname(os.path.realpath(__file__))

SAT = [[1, -5, 4], [-1, 5, 3, 4], [-3, -4]]
UNSAT = [[1, 2], [1, -2], [-1, 2], [-1, -2]]


def satisfies(clauses, solution):
    return all(any(solution[abs(l)] == (l > 0) for l in c) for c in clauses)


def read_cnf(name):
    with open(os.path.join(HERE, name)) as f:
        return [[int(x) for x in line.split()[:-1]] for line in f if line.strip() and line[0] not in "pc"]


class Init(unittest.TestCase):
    def test_bad_arguments(self):
        for name in ("verbose", "time_limit", "confl_limit"):
            with self.subTest(name):
                self.assertRaises(ValueError, Solver, **{name: -1})
                self.assertRaises(TypeError, Solver, **{name: "fail"})
        self.assertRaises(TypeError, Solver, threads=2)

    def test_version(self):
        if sys.platform != "win32":
            self.assertRegex(pycmsgen.__version__, r"^\d+\.\d+")
            self.assertEqual(pycmsgen.VERSION, pycmsgen.__version__)


class Clauses(unittest.TestCase):
    def setUp(self):
        self.solver = Solver()

    def test_bad_arguments(self):
        for bad in (1, 1.0, None, object(), "A", ["a"], [1.5], [None], [[1, 2], [3]]):
            with self.subTest(bad):
                self.assertRaises(TypeError, self.solver.add_clause, bad)
        for bad in ([1, 0], [2**40], [-2**40]):
            with self.subTest(bad):
                self.assertRaises(ValueError, self.solver.add_clause, bad)
        self.assertRaises(OverflowError, self.solver.add_clause, [2**100])
        self.assertEqual(self.solver.solve()[0], True)

    def test_bad_iterator(self):
        class Liar:
            def __iter__(self):
                return None
        self.assertRaises(TypeError, self.solver.add_clause, Liar())
        self.assertRaises(TypeError, self.solver.add_clauses, Liar())

    def test_error_in_an_iterator(self):
        def gen():
            yield 1
            raise RuntimeError("mine")
        self.assertRaisesRegex(RuntimeError, "mine", self.solver.add_clause, gen())

    def test_add_clauses_stops_at_a_bad_one(self):
        seen = []

        def gen():
            for c in ([1], [0], [-1]):
                seen.append(c)
                yield c
        self.assertRaises(ValueError, self.solver.add_clauses, gen())
        self.assertEqual(seen, [[1], [0]])
        self.assertEqual(self.solver.solve(), (True, (None, True)))

    def test_iterables(self):
        self.solver.add_clause((1, 2))
        self.solver.add_clause(iter([-1]))
        self.solver.add_clauses(c for c in ([3], [-4]))
        self.assertEqual(self.solver.solve(), (True, (None, False, True, True, False)))

    def test_empty_clause(self):
        self.solver.add_clause([])
        self.assertEqual(self.solver.solve(), (False, None))

    def test_repeated_and_tautological_literals(self):
        self.solver.add_clauses([[1, 1], [2, -2], [-3, -3, -1]])
        for _ in range(20):
            sat, m = self.solver.solve()
            self.assertEqual((sat, m[1], m[3]), (True, True, False))

    def test_arrays(self):
        for kind in "ilq":
            for data, sat in (([1, 2, 0, -1, 0], True), ([-1, 0, 1, 0], False), ([], True)):
                with self.subTest((kind, data)):
                    s = Solver()
                    s.add_clauses(array(kind, data))
                    self.assertEqual(s.solve()[0], sat)

    def test_bad_arrays(self):
        for bad in (array("i", [1, 2, 0, 1, 2]), array("q", [2**40, 0]), array("h", [1, 0]), array("d", [1.0, 0.0]),
                    memoryview(array("i", [1, 0, 2, 0])).cast("B").cast("i", (2, 2))):
            with self.subTest(bad):
                self.assertRaises(ValueError, self.solver.add_clauses, bad)

    def test_nb_vars(self):
        self.assertEqual(self.solver.nb_vars(), 0)
        self.solver.add_clause([1, -7])
        self.assertEqual(self.solver.nb_vars(), 7)
        self.solver.add_xor_clause([9], True)
        self.assertEqual(self.solver.nb_vars(), 9)
        self.solver.set_var_weight(11, 0.1)
        self.assertEqual(self.solver.nb_vars(), 11)


class Xors(unittest.TestCase):
    def setUp(self):
        self.solver = Solver()

    def test_bad_arguments(self):
        self.assertRaises(TypeError, self.solver.add_xor_clause, [1, 2])
        self.assertRaises(TypeError, self.solver.add_xor_clause, [1, 2], 1)
        self.assertRaises(TypeError, self.solver.add_xor_clause, 1, True)
        self.assertRaises(ValueError, self.solver.add_xor_clause, [1, 0], True)
        self.assertRaises(ValueError, self.solver.add_xor_clause, [-1, 2], True)

    def test_every_length(self):
        for n, rhs in itertools.product(range(1, 30), (False, True)):
            with self.subTest((n, rhs)):
                s = Solver(seed=n)
                s.add_xor_clause(range(1, n + 1), rhs)
                for _ in range(5):
                    sat, m = s.solve()
                    self.assertTrue(sat)
                    self.assertEqual(sum(m[1:]) % 2, rhs)
                sat, m = s.solve([-v for v in range(1, n)])
                self.assertEqual((sat, m), (True, (None,) + (False,) * (n - 1) + (rhs,)))

    def test_contradiction(self):
        self.solver.add_xor_clause([1, 2, 3], True)
        self.solver.add_xor_clause([3, 4, 5], True)
        self.solver.add_xor_clause([1, 2, 4, 5], True)
        self.assertEqual(self.solver.solve(), (False, None))

    def test_all_solutions_are_found(self):
        self.solver.add_xor_clause([1, 2, 3], True)
        self.solver.add_xor_clause([2, 3, 4], False)
        want = {m for m in itertools.product((False, True), repeat=4)
                if (m[0] ^ m[1] ^ m[2]) and not m[1] ^ m[2] ^ m[3]}
        self.assertEqual({self.solver.solve()[1][1:] for _ in range(300)}, want)


class Solve(unittest.TestCase):
    def setUp(self):
        self.solver = Solver()

    def test_no_clauses(self):
        for _ in range(7):
            self.assertEqual(self.solver.solve(), (True, (None,)))
            self.assertEqual(self.solver.solve([]), (True, (None,)))

    def test_exactly_the_solutions_are_sampled(self):
        self.solver.add_clauses(SAT)
        seen = set()
        for _ in range(2000):
            sat, m = self.solver.solve()
            self.assertIs(sat, True)
            self.assertIs(m[0], None)
            seen.add(m)
        want = {(None,) + m for m in itertools.product((False, True), repeat=5) if satisfies(SAT, (None,) + m)}
        self.assertEqual(seen, want)

    def test_unsatisfiable(self):
        self.solver.add_clauses(UNSAT)
        self.assertEqual(self.solver.solve(), (False, None))
        self.assertEqual(self.solver.solve(), (False, None))
        self.assertIs(self.solver.is_satisfiable(), False)
        self.assertRaises(SystemError, self.solver.get_model)

    def test_is_satisfiable(self):
        self.solver.add_clauses(SAT)
        self.assertIs(self.solver.is_satisfiable(), True)

    def test_limits_of_is_satisfiable(self):
        clauses = read_cnf("f400-r425-x000.cnf")
        for kwargs in ({"time_limit": 0.5}, {"confl_limit": 100}):
            with self.subTest(kwargs):
                s = Solver(**kwargs)
                s.add_clauses(clauses)
                for _ in range(3):
                    self.assertIs(s.is_satisfiable(), None)

    def test_get_model(self):
        self.solver.add_clauses(SAT)
        for _ in range(20):
            m = self.solver.solve()[1]
            self.assertEqual(self.solver.get_model(), [v if m[v] else -v for v in range(1, 6)])

    def test_get_model_without_a_model(self):
        # in another process, because it may crash
        for code in ("s.add_clause([1, 2])", "s.add_clause([1]); s.solve(); s.add_clause([5000])",
                     "s.add_clause([1, 2]); s.solve([-1, -2])"):
            with self.subTest(code):
                r = subprocess.run([sys.executable, "-c", f"""
import pycmsgen
s = pycmsgen.Solver()
{code}
try: s.get_model()
except SystemError as e: print(e)
"""], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
                self.assertEqual(r.returncode, 0, r.stdout)
                self.assertIn("no model", r.stdout)

    def test_incremental(self):
        clauses = []
        for new in ([[-1, -2, 3]], [[-5, 1], [4, -3], [2, 3, 5]], [[-4]], [[1, 2]]):
            clauses += new
            self.solver.add_clauses(new)
            for _ in range(20):
                sat, m = self.solver.solve()
                self.assertTrue(sat)
                self.assertTrue(satisfies(clauses, m))
        self.solver.add_clauses([[-1], [-2]])
        self.assertEqual(self.solver.solve(), (False, None))

    def test_assumptions(self):
        self.solver.add_clauses([[-1, 2], [-2, 3]])
        for _ in range(20):
            self.assertEqual(self.solver.solve([1]), (True, (None, True, True, True)))
            self.assertEqual(self.solver.solve(assumptions=(-3,)), (True, (None, False, False, False)))
            self.assertEqual(self.solver.solve([1, -3]), (False, None))
        self.assertEqual({self.solver.solve()[1][1] for _ in range(200)}, {False, True})

    def test_bad_assumptions(self):
        self.solver.add_clause([1, 2])
        for bad, error in ((1, TypeError), (["a"], TypeError), ([0], ValueError), ([3], ValueError)):
            with self.subTest(bad):
                self.assertRaises(error, self.solver.solve, bad)
        for name in ("verbose", "time_limit", "confl_limit"):
            self.assertRaises(ValueError, self.solver.solve, **{name: -1})
        self.assertTrue(self.solver.solve()[0])

    def test_seed(self):
        def run(**kwargs):
            s = Solver(**kwargs)
            s.add_clause(list(range(1, 31)))
            return [s.solve()[1] for _ in range(20)]
        self.assertEqual(run(seed=1), run(seed=1))
        self.assertEqual(run(), run(seed=0))
        self.assertNotEqual(run(seed=1), run(seed=2))

    def test_bigger_cnf(self):
        clauses = read_cnf("test.cnf")
        self.solver.add_clauses(clauses)
        for _ in range(20):
            sat, m = self.solver.solve()
            self.assertTrue(sat)
            self.assertTrue(satisfies(clauses, m))

    def test_limits(self):
        clauses = read_cnf("f400-r425-x000.cnf")
        for kwargs in ({"time_limit": 0.5}, {"confl_limit": 100}):
            for where in ("constructor", "solve"):
                with self.subTest((kwargs, where)):
                    s = Solver(**(kwargs if where == "constructor" else {}))
                    s.add_clauses(clauses)
                    start = time.time()
                    res = s.solve(**(kwargs if where == "solve" else {}))
                    self.assertEqual(res, (None, None))
                    self.assertLess(time.time() - start, 30)

    def test_uniform(self):
        s = Solver(seed=5)
        s.add_xor_clause([1, 2, 3], True)
        n = 8000
        counts = {}
        for _ in range(n):
            m = s.solve()[1]
            counts[m] = counts.get(m, 0) + 1
        self.assertEqual(len(counts), 4)
        for c in counts.values():
            self.assertLess(abs(c - n / 4), 6 * (n * 3 / 16) ** 0.5)


if __name__ == "__main__":
    unittest.main()
