#!/usr/bin/env python3
"""Fuzzes weights. Usage: fuzz_weights.py --bin build/cmsgen [--iters N] [--seed S] [--jobs J]"""
import argparse
import itertools
import math
import os
import random
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from decimal import Decimal

N = 1000


def spellings(rng, digits, places):
    """Ways to write digits / 10^places"""
    plain = f"{Decimal(digits).scaleb(-places):f}"
    dotted = plain if "." in plain else plain + ".0"
    shift = rng.randint(0, 6)
    ways = [plain, dotted + "0" * rng.randint(1, 25), "0" + dotted, "+" + plain,
            f"{digits}e-{places}", f"{digits}E-0{places}", f"{digits}.0e-{places}",
            f"{Decimal(digits).scaleb(-places - shift):f}e{shift}"]
    if dotted.startswith("0."):
        ways.append(dotted[1:])
    return ways


def random_weight(rng):
    if rng.random() < 0.15:
        return rng.choice([(0, 0), (1, 0), (0, 3), (1000, 3)])
    places = rng.randint(1, 9)
    return rng.randint(0, 10 ** rng.randint(1, places)), places


def random_clauses(rng, nvars):
    out = []
    for _ in range(rng.randint(0, 3 * nvars)):
        vs = rng.sample(range(1, nvars + 1), min(nvars, rng.randint(1, 4)))
        out.append((rng.random() < 0.15, [v if rng.random() < 0.5 else -v for v in vs]))
    return out


def holds(clause, sample):
    is_xor, lits = clause
    num = sum(lit in sample for lit in lits)
    return num % 2 == 1 if is_xor else num > 0


def satisfiable(clauses, nvars):
    return any(all(holds(c, s) for c in clauses) for s in
               (set(m) for m in itertools.product(*((v, -v) for v in range(1, nvars + 1)))))


def corrupt(rng, text):
    return rng.choice([text + rng.choice("xf,/%_"), "-0.25", "1.01", "-" + str(rng.randint(1, 9)),
                       text + ".5.", "e-3", "nan", "inf", "0x1p-3", text + "e"])


class Failure(Exception):
    pass


def run(binary, directory, name, cnf, seed):
    path, out = (os.path.join(directory, name + ext) for ext in (".cnf", ".out"))
    with open(path, "w", newline="") as f:
        f.write(cnf)
    r = subprocess.run([binary, "--samples", str(N), "--seed", str(seed), "--samplefile", out, path],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=60)
    with open(out) as f:
        samples = f.read()
    return r.returncode, r.stdout.decode(errors="replace"), samples


def check(binary, seed):
    rng = random.Random(seed)
    nvars = rng.randint(1, 8)
    nfree = rng.randint(1, 4)  # in no clause, so they must follow their weight
    total = nvars + nfree
    clauses = random_clauses(rng, nvars)
    weights = {v: random_weight(rng) for v in range(1, total + 1) if rng.random() < 0.8}

    def cnf(spell):
        lines = [("x" if x else "") + " ".join(map(str, lits)) + " 0" for x, lits in clauses]
        eol = spell_rng.choice(["\n", "\n", "\r\n"])
        ws = [f"w {v}{spell_rng.choice([' ', '  ', chr(9)])}{spell(v)}{spell_rng.choice(['', ' ', ' 0'])}" for v in weights]
        at = spell_rng.randint(0, len(ws))
        return eol.join([f"p cnf {total} {len(clauses)}"] + ws[:at] + lines + ws[at:]) + eol

    with tempfile.TemporaryDirectory() as d:
        spell_rng = random.Random(seed + 1)
        files = [cnf(lambda v: f"{Decimal(weights[v][0]).scaleb(-weights[v][1]):f}")]
        files += [cnf(lambda v: spell_rng.choice(spellings(spell_rng, *weights[v]))) for _ in range(3)]

        def fail(what, text, log=""):
            raise Failure(f"seed {seed}: {what}\n--- input\n{text}\n--- output\n{log[-1500:]}")

        # weights come before or after the clauses, which must not matter
        results = []
        for i, text in enumerate(files):
            code, log, samples = run(binary, d, str(i), text, seed)
            if code != (10 if satisfiable(clauses, nvars) else 20):
                fail(f"exit code {code}", text, log)
            results.append(samples)
            if samples != results[0]:
                fail("the same weights written differently give different samples; compare with\n" + files[0], text)

        parsed = [set(map(int, line.split()[:-1])) for line in results[0].splitlines()]
        if parsed and len(parsed) != N:
            fail(f"{len(parsed)} samples", files[0])
        for s in parsed:
            if sorted(map(abs, s)) != list(range(1, total + 1)) or not all(holds(c, s) for c in clauses):
                fail(f"wrong sample {sorted(s, key=abs)}", files[0])
        for v in range(nvars + 1, total + 1) if parsed else ():
            digits, places = weights.get(v, (5, 1))
            p = digits / 10 ** places
            got = sum(v in s for s in parsed)
            # Bernstein's inequality: a correct sampler fails this with probability < 1e-9
            t = 21.5
            if abs(got - N * p) > math.sqrt(2 * N * p * (1 - p) * t) + 2 * t / 3 or (p in (0, 1) and got != N * p):
                fail(f"variable {v} is true in {got} of {N} samples, its weight is {p}", files[0])

        if weights:
            bad = rng.choice(list(weights))
            text = cnf(lambda v: corrupt(rng, "0.25") if v == bad else "0.5")
            code, log, samples = run(binary, d, "bad", text, seed)
            if code not in (255, 0xFFFFFFFF) or "ERROR" not in log or samples:
                fail(f"a bad weight for variable {bad} gave exit code {code}", text, log)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bin", default="build/cmsgen")
    p.add_argument("--iters", type=int, default=1000)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--jobs", type=int, default=os.cpu_count())
    a = p.parse_args()
    binary = os.path.abspath(a.bin)

    def one(seed):
        try:
            check(binary, seed)
        except (Failure, subprocess.TimeoutExpired) as e:
            return str(e)

    with ThreadPoolExecutor(a.jobs) as pool:
        failures = [f for f in pool.map(one, range(a.seed, a.seed + a.iters)) if f]
    for f in failures[:5]:
        print(f, "\n")
    print(f"{a.iters} iterations, {len(failures)} failures")
    sys.exit(bool(failures))


if __name__ == "__main__":
    main()
