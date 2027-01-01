#!/usr/bin/env python3
"""Table of the quality and speed of samplers. Usage: compare.py [--bin ../build/cmsgen] [--samplers spur,unigen,smarch,cmsgen:1,cmsgen:16]"""
import argparse
import os
import statistics
import subprocess
import sys
import tempfile
import time
from multiprocessing.pool import Pool, ThreadPool

import fuzz
import sha_switch
import urs
from scipy.stats import binomtest

from uniformity import TESTS, combine

OMEGA = os.path.join(fuzz.HERE, "related", "urs_test", "datasets", "omega")


def attempt(job):
    """Counts as not finished if the sampler fails, but says so"""
    run, args = job
    try:
        return run(args)
    except RuntimeError as e:
        print(e, file=sys.stderr, flush=True)
        return None


def barbarik(job):
    a, name, seed = job
    with tempfile.TemporaryDirectory() as tmp:
        cnf = os.path.join(tmp, "cnf")
        nvars, clauses = fuzz.generate(name, seed, False, 10)
        sols = fuzz.enumerate_solutions(nvars, clauses)
        if not sols or len(sols) < 10:
            return None
        fuzz.write_cnf(cnf, nvars, clauses, [], {})
        cmd = [sys.executable, fuzz.BARBARIK, "--bin", a.wrapper, "--seed", str(seed), "--maxpairs", "10", "--shamix", "0",
               "--timeout", str(a.tout), cnf]
        try:
            code = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=4 * a.tout).returncode
        except subprocess.TimeoutExpired:
            code = 3
    return {0: "accept", 1: "reject", 3: "timeout"}.get(code, "error")


def speed(job):
    a, path = job
    with tempfile.TemporaryDirectory() as tmp:
        start = time.monotonic()
        try:
            r = subprocess.run([a.wrapper, "--samples", "500", "--samplefile", os.path.join(tmp, "out"), path],
                               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=a.tout)
        except subprocess.TimeoutExpired:
            return None
        return time.monotonic() - start if r.returncode == 10 else None


def rejected(rs, test):
    """Rejected/tested, * if they are rejected together"""
    p, ps = combine(rs, test)
    return f"{sum(q <= 0.01 for q in ps)}/{len(ps)}{'*' if p <= 0.01 else ''}" if ps else "-"


def tests(rs, total):
    rs = [r for r in rs if r]
    return [f"{len(rs)}/{total}"] + [rejected(rs, t) for t in TESTS]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bin", default=os.path.join(fuzz.HERE, "../build/cmsgen"))
    p.add_argument("--samplers", default="spur,unigen,smarch,cmsgen:1,cmsgen:4,cmsgen:16,cmsgen:64")
    p.add_argument("--tout", type=float, default=10, help="limit for each call of a sampler, in seconds")
    p.add_argument("--seeds", type=int, default=30, help="small CNFs for each generator")
    p.add_argument("--real", type=int, default=3, help="use each Nth of the real CNFs")
    p.add_argument("--parts", default="small,real,barbarik,sha,speed", help="which columns to fill")
    p.add_argument("--jobs", type=int, default=(os.cpu_count() + 1) // 2)
    a = p.parse_args()
    a.bin = os.path.abspath(a.bin)
    a.batch, a.percell, a.maxsamples = 1000, 10, 10000
    parts = a.parts.split(",")
    fuzz.build_biere()
    sha_switch.build()
    real = sorted(os.path.join(d, f) for d, _, fs in os.walk(OMEGA) for f in fs if f.endswith((".cnf", ".dimacs")))[::a.real]
    sha = argparse.Namespace(**vars(a), cms=os.path.join(fuzz.HERE, "../../cryptominisat/build/cryptominisat5"),
                             logsols=6, maxsol=2000, samples=200, maxz=4, resample=None)

    names = ["sampler", "small CNFs", *TESTS, "real CNFs", *TESTS, "ScalBarbarik", "SHA-1", "500 samples, median over the real CNFs"]
    print("| " + " | ".join(names) + " |\n|" + "---|" * len(names), flush=True)
    for name in a.samplers.split(","):
        with tempfile.TemporaryDirectory() as tmp, Pool(a.jobs) as pool, ThreadPool(a.jobs) as threads:
            base, _, k = name.partition(":")
            a.sampler = "cmsgen"
            a.wrapper = a.bin
            if base != "cmsgen":
                a.wrapper = os.path.join(fuzz.HERE, "samplers", base)
            elif k:
                a.wrapper = os.path.join(tmp, "cmsgen")
                with open(a.wrapper, "w") as f:
                    f.write(f'#!/bin/sh\nexec "{a.bin}" --resample {k} "$@"\n')
                os.chmod(a.wrapper, 0o755)
            b = argparse.Namespace(**{**vars(a), "bin": a.wrapper})
            sha.bin = a.wrapper
            small = [(b, g, s) for g in fuzz.GENERATORS for s in range(1, a.seeds + 1)] if "small" in parts else []
            possible = sum(len(fuzz.enumerate_solutions(*fuzz.generate(g, s, False, 10)) or []) > 1 for _, g, s in small)
            row = [name] + tests(pool.map(attempt, [(urs.one, x) for x in small], chunksize=1), possible)
            row += tests(pool.map(attempt, [(urs.one_file, (b, None, f)) for f in real if "real" in parts], chunksize=1), len(real))
            codes = [c for c in threads.map(barbarik, [(b, "brummayer", s) for s in range(1, 31) if "barbarik" in parts], chunksize=1) if c]
            row.append(", ".join(f"{codes.count(c)} {c}" for c in ("accept", "reject", "timeout", "error") if c in codes))
            counts = [c for _, _, c in threads.map(sha_switch.one, [(sha, r, 8, s) for r in (16, 18) for s in range(1, 11) if "sha" in parts],
                                                   chunksize=1) if c]
            row.append(rejected([{"SHA-1": binomtest(easy, num, want / num).pvalue} for easy, want, _, num in counts], "SHA-1"))
            print(f"{name}: SHA-1 CNFs tested {len(counts)}, samples for each {sorted(c[3] for c in counts)}", file=sys.stderr)
            times = threads.map(speed, [(b, f) for f in real if "speed" in parts], chunksize=1)
            done = [t for t in times if t is not None]
            median = statistics.median(t if t is not None else a.tout for t in times) if times else 0
            row.append("-" if not times else f"{'>' if median >= a.tout else ''}{median:.2f} s, {len(done)}/{len(times)} finished")
        print("| " + " | ".join(row) + " |", flush=True)


if __name__ == "__main__":
    main()
