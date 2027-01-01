#!/usr/bin/env python3
"""One variable picks between a reduced SHA-1 preimage and about as many trivial solutions: is it sampled fairly? Usage: sha_switch.py"""
import argparse
import math
import os
import random
import subprocess
import sys
import tempfile
import time
from multiprocessing.pool import ThreadPool

import fuzz

SHA1 = os.path.join(fuzz.HERE, "related", "sha1-sat")
GEN = os.path.join(SHA1, "build", "sha1-gen")
MESSAGE = range(1, 513)  # they decide all the other variables


def build():
    if not os.path.exists(GEN):
        if not os.path.exists(SHA1):
            sys.exit("no sha1-sat, run related/fetch.sh")
        for cmd in (["cmake", "-S", SHA1, "-B", os.path.dirname(GEN)], ["cmake", "--build", os.path.dirname(GEN), "-j"]):
            subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)


def read_cnf(path):
    with open(path) as f:
        lines = [line.split() for line in f if line[0] not in "c\n"]
    return int(lines[0][2]), [[int(x) for x in line[:-1]] for line in lines[1:]]


def count(a, cnf):
    """None if there are too many solutions, or if it takes too long"""
    r = subprocess.run([a.cms, "--verb", "0", "--maxsol", str(a.maxsol), "--printsol", "0",
                        "--sampling", ",".join(map(str, MESSAGE)), cnf], stdout=subprocess.PIPE, timeout=a.tout)
    return r.stdout.decode().count("s SATISFIABLE") if r.returncode == 20 else None


def switch_cnf(nvars, clauses, easy_bits):
    """Variable nvars+1 is false: the clauses, true: easy_bits free variables. The other side is always fixed."""
    switch = nvars + 1
    bits = range(switch + 1, switch + easy_bits + 1)
    out = [[switch] + c for c in clauses] + [[switch, -b] for b in bits] + [[-switch, -v] for v in range(1, nvars + 1)]
    return switch, switch + easy_bits, out


def verdict(a, counts, num):
    easy, want, var = (sum(c[i] for c in counts) for i in range(3))
    z = (easy - want) / math.sqrt(var)
    return (f"easy side {easy / num:.3f}, want {want / num:.3f}, z = {z:+.1f}, {num} samples: "
            f"{'ok' if abs(z) < a.maxz else 'FAILED, biased'}")


def one(job):
    a, rounds, free, seed = job
    name = f"rounds {rounds}, {free} free message bits, seed {seed}"
    with tempfile.TemporaryDirectory() as tmp:
        sha, cnf, out = (os.path.join(tmp, x) for x in ("sha", "cnf", "out"))
        with open(sha, "w") as f:
            subprocess.run([GEN, "--attack", "preimage", "--rounds", str(rounds), "--message-bits", str(512 - free),
                            "--hash-bits", str(free - a.logsols), "--seed", str(seed)], stdout=f, check=True, timeout=a.tout)
        try:
            hard = count(a, sha)
        except subprocess.TimeoutExpired:
            return name, "skipped, counting timeout", None
        if not hard:
            return name, "skipped, none or too many solutions", None
        nvars, clauses = read_cnf(sha)
        easy_bits = round(math.log2(hard))
        switch, total, clauses = switch_cnf(nvars, clauses, easy_bits)
        fuzz.write_cnf(cnf, total, clauses, [], {})
        want = 2 ** easy_bits / (2 ** easy_bits + hard)
        name += f": {hard} hard, {2 ** easy_bits} easy"

        start = time.monotonic()
        cmd = [a.bin, *(["--resample", str(a.resample)] if a.resample else []), "--seed", str(seed),
               "--samples", str(a.samples), "--samplefile", out, cnf]
        try:
            r = subprocess.run(cmd, stdout=subprocess.DEVNULL, timeout=a.tout)
            if r.returncode != 10:
                return name, f"FAILED, exit code {r.returncode}", None
        except subprocess.TimeoutExpired:
            pass  # use the samples that we have
        took = time.monotonic() - start
        if not os.path.exists(out):
            return name, f"skipped, no samples in {took:.1f} s", None
        with open(out) as f:
            samples = [set(map(int, line.split())) for line in f if line.endswith(" 0\n")]
        for s in random.Random(seed).sample(samples, min(5, len(samples))):
            if any(s.isdisjoint(c) for c in clauses):
                return name, "FAILED, a sample is not a solution", None
    num = len(samples)
    if num < 5:
        return name, f"skipped, only {num} samples in {took:.1f} s", None
    counts = (sum(switch in s for s in samples), want * num, want * (1 - want) * num)
    return name, f"{verdict(a, [counts], num)}, {took:.1f} s", (*counts, num)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bin", default=os.path.join(fuzz.HERE, "../build/cmsgen"))
    p.add_argument("--cms", default=os.path.join(fuzz.HERE, "../../cryptominisat/build/cryptominisat5"))
    p.add_argument("--resample", type=int, help="the --resample of CMSGen")
    p.add_argument("--rounds", default="16,17,18", help="of SHA-1, more is harder")
    p.add_argument("--free", default="10,12", help="free message bits, more is harder")
    p.add_argument("--logsols", type=int, default=8, help="log2 of the wanted number of SHA-1 solutions")
    p.add_argument("--maxsol", type=int, default=2000)
    p.add_argument("--samples", type=int, default=500)
    p.add_argument("--seeds", type=int, default=5)
    p.add_argument("--tout", type=float, default=10, help="limit for each call, in seconds")
    p.add_argument("--maxz", type=float, default=4, help="standard deviations from the right share")
    p.add_argument("--jobs", type=int, default=(os.cpu_count() + 1) // 2)
    a = p.parse_args()
    a.bin = os.path.abspath(a.bin)
    build()
    jobs = [(a, r, f, s) for r in map(int, a.rounds.split(",")) for f in map(int, a.free.split(","))
            for s in range(1, a.seeds + 1)]
    failed, tested = 0, []
    with ThreadPool(a.jobs) as pool:
        for name, result, counts in pool.imap(one, jobs):
            print(f"{name}\n    {result}", flush=True)
            failed += "FAILED" in result
            tested += [counts] if counts else []
    print(f"{len(jobs)} CNFs, {len(tested)} tested, {failed} failed")
    if not tested:
        sys.exit("nothing could be tested")
    total = verdict(a, tested, sum(c[3] for c in tested))
    print(f"all together: {total}")
    sys.exit(failed > 0 or "FAILED" in total)


if __name__ == "__main__":
    main()
