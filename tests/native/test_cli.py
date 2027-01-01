#!/usr/bin/env python3
"""Usage: test_cli.py path/to/cmsgen"""
import gzip
import math
import os
import subprocess
import sys
import tempfile
import unittest

BIN = os.path.abspath(sys.argv.pop(1))
N = 4000


class CLI(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = tmp.name

    def cmsgen(self, cnf, n=N, seed=1, stdin=False, args=(), raw=None):
        out = os.path.join(self.dir, "out")
        cmd = [BIN, "--samples", str(n), "--seed", str(seed), "--samplefile", out, *args]
        data = cnf.encode() if raw is None else raw
        if not stdin:
            path = os.path.join(self.dir, "in.cnf")
            with open(path, "wb") as f:
                f.write(data)
            cmd.append(path)
        r = subprocess.run(cmd, input=data if stdin else None, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=100)
        with open(out) as f:
            samples = [[int(x) for x in line.split()] for line in f]
        for s in samples:
            self.assertEqual(s.pop(), 0)
        return r.returncode, r.stdout.decode(), samples

    def share(self, cnf, var=1, **kwargs):
        code, log, samples = self.cmsgen(cnf, **kwargs)
        self.assertEqual(code, 10, log)
        self.assertEqual(len(samples), N)
        return sum(var in s for s in samples) / N

    def assert_near(self, got, weight):
        self.assertLessEqual(abs(got - weight), 6 * math.sqrt(weight * (1 - weight) / N))

    def assert_error(self, cnf, message, **kwargs):
        code, log, samples = self.cmsgen(cnf, n=5, **kwargs)
        self.assertIn(code, (255, 0xFFFFFFFF), log)
        self.assertRegex(log, message)
        self.assertEqual(samples, [])

    def test_weight_formats(self):
        for text, weight in [
            ("0", 0), ("0.0", 0), ("0.000", 0), ("1", 1), ("1.0", 1), ("1.000", 1), ("+0.25", .25),
            ("0.1", .1), ("0.10", .1), ("0.05", .05), ("0.050", .05), ("0.005", .005), ("0.0625", .0625),
            ("0.5", .5), ("0.505", .505), ("0.95", .95), ("0.999", .999), (".05", .05), ("00.05", .05),
            ("5e-2", .05), ("5E-2", .05), ("0.5e-1", .05), ("50.0e-3", .05), ("0.01e1", .1),
            ("0.05000000000000000000000000000000000001", .05), ("0.0000000000000000000000000001", 0),
        ]:
            with self.subTest(text):
                self.assert_near(self.share(f"p cnf 2 0\nw 1 {text}\n"), weight)

    def test_weight_line_layout(self):
        for name, cnf in [
            ("crlf", "p cnf 2 1\r\nw 1 0.05\r\n2 0\r\n"), ("no newline at the end", "p cnf 1 0\nw 1 0.05"),
            ("spaces", "p cnf 1 0\nw   1 \t 0.05  \n"), ("trailing 0", "p cnf 1 0\nw 1 0.05 0\n"),
            ("after a clause", "p cnf 2 1\n2 0\nw 1 0.05\n"), ("last one wins", "p cnf 1 0\nw 1 0.9\nw 1 0.05\n"),
        ]:
            with self.subTest(name):
                self.assert_near(self.share(cnf), .05)

    def test_weight_from_stdin(self):
        self.assert_near(self.share("p cnf 1 0\nw 1 0.05\n", stdin=True), .05)
        self.assert_near(self.share("w 3 0.05\n1 2 0\n", var=3, stdin=True), .05)

    def test_weight_across_buffer_boundary(self):
        for pad in range(148570, 148590):  # StreamBuffer reads 148576 bytes at a time
            head = "p cnf 1 0\nc "
            cnf = head + "x" * (pad - len(head) - 5) + "\nw 1 0.05\n"
            with self.subTest(pad):
                self.assert_near(self.share(cnf), .05)

    def test_independent_weights(self):
        weights = [0.05, 0.5, 0.95, 0.2, 0.01]
        cnf = "p cnf 5 0\n" + "".join(f"w {i + 1} {w}\n" for i, w in enumerate(weights))
        _, _, samples = self.cmsgen(cnf)
        for i, w in enumerate(weights):
            self.assert_near(sum(i + 1 in s for s in samples) / N, w)
        self.assert_near(sum({3, 4} <= set(s) for s in samples) / N, .95 * .2)

    def test_clauses_beat_weights(self):
        self.assertEqual(self.share("p cnf 1 1\nw 1 0\n1 0\n"), 1)
        self.assertEqual(self.share("p cnf 1 1\nw 1 1\n-1 0\n"), 0)

    def test_bad_weights(self):
        for text in ["0.1x", "x", "-", ".", "", "1e", "1e-", "0.1.2", "1/2", "nan", "inf", "0x1", "0,5", "1-2"]:
            with self.subTest(text):
                self.assert_error(f"p cnf 1 0\nw 1 {text}\n", "weight is incorrect on line 2")
        for text in ["-0.5", "-1", "1.0001", "2", "1e3", "-1e-9"]:
            with self.subTest(text):
                self.assert_error(f"p cnf 1 0\nw 1 {text}\n", "must be between 0 and 1")

    def test_bad_weight_variables(self):
        self.assert_error("p cnf 1 0\nw 0 0.1\n", "literal 0")
        self.assert_error("p cnf 1 0\nw -1 0.1\n", "only positive literals")
        self.assert_error("p cnf 1 0\nw 2 0.1\n", "only 1 variables")
        self.assert_error("p cnf 1 0\nw 2000000000 0.1\n", "only 1 variables")
        self.assert_error("w 1 0.1\np cnf 1 0\n", "must come after the 'p cnf' header")
        self.assert_error("w 2000000000 0.1\n", "variable 2000000000", stdin=True)
        self.assert_error("p cnf 1 0\nwx 1 0.1\n", "weight is not given")

    def test_samples_satisfy_the_formula(self):
        clauses = [[1, 2], [-1, -2, -3], [3, 4, -5], [-4, 5]]
        cnf = "p cnf 5 4\n" + "".join(" ".join(map(str, c)) + " 0\n" for c in clauses)
        code, log, samples = self.cmsgen(cnf, n=500)
        self.assertEqual(code, 10, log)
        for s in samples:
            self.assertEqual([abs(x) for x in s], [1, 2, 3, 4, 5])
            for c in clauses:
                self.assertTrue(set(c) & set(s))

    def test_gzip(self):
        code, log, samples = self.cmsgen("", n=5, raw=gzip.compress(b"p cnf 2 2\n1 0\n-2 0\n"))
        if "PARSE ERROR" in log or code != 10:
            self.skipTest("built without zlib")
        self.assertEqual(samples, [[1, -2]] * 5)

    def test_seed(self):
        cnf = "p cnf 20 1\n1 2 3 0\n"
        runs = [self.cmsgen(cnf, n=20, seed=s)[2] for s in (1, 1, 2)]
        self.assertEqual(runs[0], runs[1])
        self.assertNotEqual(runs[0], runs[2])

    def test_options_after_the_file(self):
        path, out = (os.path.join(self.dir, f) for f in ("in.cnf", "out"))
        with open(path, "w") as f:
            f.write("p cnf 1 1\n1 0\n")
        r = subprocess.run([BIN, path, "--samples", "3", "--samplefile", out], stdout=subprocess.PIPE, timeout=100)
        self.assertEqual(r.returncode, 10, r.stdout)
        with open(out) as f:
            self.assertEqual(f.read().splitlines(), ["1 0"] * 3)
        r = subprocess.run([BIN, path, path], stdout=subprocess.PIPE, timeout=100)
        self.assertNotIn(r.returncode, (0, 10))

    def test_unsatisfiable(self):
        code, log, samples = self.cmsgen("p cnf 1 2\n1 0\n-1 0\n")
        self.assertEqual((code, samples), (20, []), log)

    def test_bad_input(self):
        self.assert_error("1 2 0\n", "header .* never found")
        self.assert_error("p cnf 1 1\n5 0\n", "larger than the header")
        self.assert_error("p cnf 1 1\nhello\n", "expected a number")


if __name__ == "__main__":
    unittest.main()
