#!/usr/bin/env python3
"""Runs CMSGen and checks every sample against the CNF. Usage: run.py BIN FILE.cnf [--code 20] [--samples 50] ..."""
import argparse
import os
import re
import subprocess
import sys
import tempfile

p = argparse.ArgumentParser()
p.add_argument("bin")
p.add_argument("cnf")
p.add_argument("--code", type=int, default=10)
p.add_argument("--samples", type=int, default=50)
p.add_argument("--seed", default="1")
p.add_argument("--output", help="regex that the output must match")
p.add_argument("--solutions", type=int, help="the number of different samples that must be seen")
p.add_argument("--vars", type=int, help="the number of variables in each sample")
p.add_argument("--share", nargs=3, action="append", default=[], metavar=("LIT", "MIN", "MAX"),
               help="how often the literal must be true")
p.add_argument("--args", default="")
a = p.parse_args()

with tempfile.TemporaryDirectory() as tmp:
    out = os.path.join(tmp, "samples")
    r = subprocess.run([a.bin, "--seed", a.seed, "--samples", str(a.samples), "--samplefile", out, *a.args.split(), a.cnf],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)
    log = r.stdout.decode(errors="replace")
    samples = []
    if os.path.exists(out):
        with open(out) as f:
            samples = [[int(x) for x in line.split()] for line in f]


def check(ok, message):
    if not ok:
        sys.exit(f"{log}\nFAILED: {message}")


check(r.returncode == a.code, f"exit code {r.returncode} instead of {a.code}")
check(not a.output or re.search(a.output, log), f"output does not match {a.output}")
if a.code != 10:
    check(not samples, "there are samples")
    sys.exit(0)

clauses, xors, nvars = [], [], 0
with open(a.cnf) as f:
    for line in f:
        words = line.split()
        if not words or words[0] in ("c", "w"):
            continue
        if words[0] == "p":
            nvars = int(words[2])
            continue
        is_xor = line.startswith("x")
        lits = [int(x) for x in line.lstrip("x").split()]
        (xors if is_xor else clauses).append(lits[:-1])

check(len(samples) == a.samples, f"{len(samples)} samples instead of {a.samples}")
for s in samples:
    check([abs(x) for x in s[:-1]] == list(range(1, (a.vars or nvars) + 1)) and s[-1] == 0, f"bad line: {s}")
    true = set(s)
    for c in clauses:
        check(any(x in true for x in c), f"clause {c} is false in {s}")
    for x in xors:
        check(sum(y in true for y in x) % 2 == 1, f"XOR {x} is false in {s}")
seen = len(set(map(tuple, samples)))
check(a.solutions is None or seen == a.solutions, f"{seen} different samples instead of {a.solutions}")
for lit, low, high in a.share:
    share = sum(int(lit) in s for s in samples) / len(samples)
    check(float(low) <= share <= float(high), f"{lit} is true in {share:.3f} of the samples")
