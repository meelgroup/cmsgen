#!/usr/bin/env python3
"""The 5 uniformity tests of Zeyen et al. (arXiv 2503.14079). Usage: urs.py [--bin ../build/cmsgen] [--history F] [--dir CNFS]"""
import argparse
import collections
import datetime
import json
import math
import os
import random
import subprocess
import sys
import tempfile
from multiprocessing import Pool

import numpy as np

import fuzz
from uniformity import TESTS, Seen, birthday_samples, combine, p_values, p_values_against

def spur(cnf, tmp, seed, num, timeout=None):
    """Samples as rows of a boolean matrix, and the number of solutions"""
    out = os.path.join(tmp, "spur")
    subprocess.run([os.path.join(os.path.dirname(fuzz.BARBARIK), "samplers", "spur"), "-q", "-seed", str(seed),
                    "-s", str(num), "-out", out, "-cnf", cnf], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                   check=True, timeout=timeout)
    with open(out) as f:
        text = f.read()
    rng, rows = np.random.default_rng(seed), []
    for line in text[text.index("#START_SAMPLES"):text.index("#END_SAMPLES")].splitlines()[1:]:
        times, _, values = line.partition(",")
        if times == "UNSAT":
            return None, 0
        values = np.frombuffer(values.encode(), dtype=np.uint8)
        rows += [np.where(values == ord("*"), rng.integers(0, 2, len(values)), values == ord("1")) for _ in range(int(times))]
    # SPUR prints similar samples next to each other, the birthday test uses only the first ones
    rng.shuffle(rows)
    return np.array(rows, dtype=bool), next(int(x.split(",")[1]) for x in text.splitlines() if x.startswith("tot_num_models"))


def cmsgen(a, cnf, tmp, seed, num, timeout=None):
    out = os.path.join(tmp, "cmsgen")
    resample = ["--resample", a.sampler.split(":")[1]] if ":" in a.sampler else []
    r = subprocess.run([a.bin, *resample, "--seed", str(seed), "--samples", str(num), "--samplefile", out, cnf],
                       stdout=subprocess.DEVNULL, timeout=timeout)
    if r.returncode != 10:
        raise RuntimeError(f"cmsgen exit code {r.returncode}: {cnf}")
    with open(out) as f:
        return np.array([np.array(line.split()[:-1], dtype=np.int32) > 0 for line in f])


def sample(a, rng, tmp, nvars, clauses, solutions, num):
    if a.sampler == "ideal":
        return rng.choices(solutions, k=num)
    cnf = os.path.join(tmp, "cnf")
    fuzz.write_cnf(cnf, nvars, clauses, [], {})
    ret = []
    while len(ret) < num:
        seed, batch = rng.randrange(1 << 31), min(a.batch, num - len(ret))
        rows = spur(cnf, tmp, seed, batch)[0] if a.sampler == "spur" else cmsgen(a, cnf, tmp, seed, batch, a.tout)
        ret += [sum(1 << v for v, x in enumerate(r, 1) if x) for r in rows.tolist()]
    return ret


def one_file(job):
    """For CNFs with too many solutions to list, None if it times out"""
    a, _, path = job
    with tempfile.TemporaryDirectory() as tmp:
        try:
            rows, total = spur(path, tmp, 1, a.batch, a.tout)
            if total < 2:
                return None
            reference, seen = Seen(), Seen()
            reference.add(rows)
            # enough for birthday and GOF, if that is not too many
            num = max([a.batch] + [n for n in (birthday_samples(total), a.percell * total) if n <= a.maxsamples])
            while seen.num < num:
                seed = 2 + seen.num // a.batch
                seen.add(spur(path, tmp, seed, a.batch, a.tout)[0] if a.sampler == "spur"
                         else cmsgen(a, path, tmp, seed, a.batch, a.tout))
        except (subprocess.TimeoutExpired, subprocess.CalledProcessError, ValueError):
            return None
    ps, gap = p_values_against(reference, seen, total)
    return {**ps, "tv": gap, "ideal": 0.0}


def one(job):
    a, name, seed = job
    rng = random.Random(f"{name} {seed}")
    gen, _, planted = name.partition("+")
    nvars, clauses = fuzz.generate(gen, seed, False, 10)
    if planted:
        fuzz.plant(rng, nvars, clauses, 2, True)
    solutions = fuzz.enumerate_solutions(nvars, clauses)
    if not solutions or len(solutions) < 2:
        return None
    num = max(1000, a.percell * len(solutions))
    with tempfile.TemporaryDirectory() as tmp:
        try:
            samples = sample(a, rng, tmp, nvars, clauses, solutions, num)
        except subprocess.TimeoutExpired:
            return None
    if not set(samples) <= set(solutions):
        raise RuntimeError(f"wrong sample: {name}, seed {seed}")
    ps = p_values(solutions, samples)
    ps["tv"], ps["ideal"] = fuzz.distance(solutions, {}, collections.Counter(samples), num)
    return ps


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bin", default=os.path.join(fuzz.HERE, "../build/cmsgen"))
    p.add_argument("--samplers", default="cmsgen,spur,ideal",
                   help="'cmsgen:16' is with --resample 16. 'ideal' picks from the list of all solutions: "
                   "if it is rejected, the tests are wrong")
    p.add_argument("--cnfs", type=int, default=200, help="seeds for each dataset")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--batch", type=int, default=1000, help="samples per call of the sampler")
    p.add_argument("--percell", type=int, default=10, help="samples per solution")
    p.add_argument("--dir", help="instead of generated CNFs, use the ones in this directory, such as "
                   "related/urs_test/datasets/omega. Compares with SPUR, and distance is that of the worst variable")
    p.add_argument("--maxsamples", type=int, default=10000,
                   help="with --dir: skip birthday and GOF on CNFs for which they need more samples")
    p.add_argument("--tout", type=float, default=20, help="skip a CNF if a call takes longer")
    p.add_argument("--alpha", type=float, default=0.01)
    p.add_argument("--history", help="append the results to this file, as JSON lines, and compare with its last ones")
    p.add_argument("--jobs", type=int, default=os.cpu_count())
    a = p.parse_args()
    a.bin = os.path.abspath(a.bin)
    if not a.dir:
        fuzz.build_biere()

    last = {}
    if a.history and os.path.exists(a.history):
        with open(a.history) as f:
            for line in f:
                old = json.loads(line)
                last[old["dataset"], old["sampler"]] = old
    sha = subprocess.run(["git", "-C", fuzz.HERE, "describe", "--always", "--dirty"], stdout=subprocess.PIPE).stdout.decode().strip()
    print(f"p <= {a.alpha}: not uniform (*). #F: CNFs tested, rej: rejected on their own. distance: 0..1, median over the CNFs")
    bad = False
    datasets = [*fuzz.GENERATORS, *(g + "+planted" for g in fuzz.GENERATORS)]
    todo, run = range(a.seed, a.seed + a.cnfs), one
    if a.dir:
        datasets = [os.path.basename(os.path.abspath(a.dir))]
        todo, run = sorted(os.path.join(d, f) for d, _, fs in os.walk(a.dir) for f in fs if f.endswith((".cnf", ".dimacs"))), one_file
        a.samplers = ",".join(s for s in a.samplers.split(",") if s != "ideal")
    with Pool(a.jobs) as pool:
        for dataset in datasets:
            print(f"\n{dataset}\n  {'':<10}" + "".join(f"{t:^21}" for t in TESTS) + "  distance  ideal  before")
            print(f"  {'sampler':<10}" + f"{'#F':>5}{'p-value':>10}{'rej':>6}" * len(TESTS))
            for sampler in a.samplers.split(","):
                a.sampler = sampler
                rs = [r for r in pool.map(run, [(a, dataset, x) for x in todo], chunksize=1) if r]
                if not rs:
                    sys.exit(f"no CNF of {dataset} could be used")
                res = {"date": datetime.date.today().isoformat(), "version": sha, "dataset": dataset, "sampler": sampler,
                       "cnfs": len(rs), "seed": a.seed}
                row = f"  {sampler:<10}"
                for t in TESTS:
                    hmp, ps = combine(rs, t)
                    rejected = sum(q <= a.alpha for q in ps)
                    bad |= sampler == "ideal" and hmp <= a.alpha / 100
                    res[t] = {"p": hmp, "rejected": rejected, "cnfs": len(ps)}
                    row += f"{len(ps):>5}{hmp:>9.1e}{'*' if hmp <= a.alpha else ' '}{rejected:>6}"
                res["distance"], res["ideal"] = (sorted(r[k] for r in rs)[len(rs) // 2] for k in ("tv", "ideal"))
                before = last.get((dataset, sampler))
                print(f"{row}  {res['distance']:>8.3f}{res['ideal']:>7.3f}  "
                      + (f"{before['distance']:.3f} ({before['date']}, {before['version']})" if before else "-"), flush=True)
                if a.history:
                    with open(a.history, "a") as f:
                        f.write(json.dumps(res) + "\n")
    if bad:
        print("\nERROR: the ideal sampler was rejected, do not trust this run")
    sys.exit(bad)


if __name__ == "__main__":
    main()
