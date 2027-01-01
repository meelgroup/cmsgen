#!/usr/bin/env python3
"""The 5 uniformity tests of Zeyen et al. (arXiv 2503.14079), on small CNFs. Usage: urs.py [--bin ../build/cmsgen] [--history F]"""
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

import fuzz
from uniformity import TESTS, combine, p_values

def sample(a, rng, tmp, nvars, clauses, solutions, num):
    if a.sampler == "ideal":
        return rng.choices(solutions, k=num)
    cnf, out = os.path.join(tmp, "cnf"), os.path.join(tmp, "out")
    fuzz.write_cnf(cnf, nvars, clauses, [], {})
    lines = []
    while len(lines) < num:
        seed, batch = str(rng.randrange(1 << 31)), str(min(a.batch, num - len(lines)))
        if a.sampler == "spur":
            subprocess.run([os.path.join(os.path.dirname(fuzz.BARBARIK), "samplers", "spur"), "-q", "-seed", seed,
                            "-s", batch, "-out", out, "-cnf", cnf], stdout=subprocess.DEVNULL, check=True)
            with open(out) as f:
                text = f.read()
            new = []
            for line in text[text.index("#START_SAMPLES"):text.index("#END_SAMPLES")].splitlines()[1:]:
                times, values = line.split(",")
                new += [[v if x == "1" or x == "*" and rng.random() < 0.5 else -v for v, x in enumerate(values, 1)]
                        for _ in range(int(times))]
            # SPUR prints similar samples next to each other, the birthday test uses only the first ones
            rng.shuffle(new)
            lines += new
        else:
            resample = ["--resample", a.sampler.split(":")[1]] if ":" in a.sampler else []
            r = subprocess.run([a.bin, *resample, "--seed", seed, "--samples", batch, "--samplefile", out, cnf],
                               stdout=subprocess.DEVNULL)
            if r.returncode != 10:
                raise RuntimeError(f"cmsgen exit code {r.returncode}")
            with open(out) as f:
                lines += [[int(x) for x in line.split()] for line in f]
    return [sum(1 << l for l in s if l > 0) for s in lines]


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
        samples = sample(a, rng, tmp, nvars, clauses, solutions, num)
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
    p.add_argument("--alpha", type=float, default=0.01)
    p.add_argument("--history", help="append the results to this file, as JSON lines, and compare with its last ones")
    p.add_argument("--jobs", type=int, default=os.cpu_count())
    a = p.parse_args()
    a.bin = os.path.abspath(a.bin)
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
    with Pool(a.jobs) as pool:
        for dataset in [*fuzz.GENERATORS, *(g + "+planted" for g in fuzz.GENERATORS)]:
            print(f"\n{dataset}\n  {'':<10}" + "".join(f"{t:^21}" for t in TESTS) + "  distance  ideal  before")
            print(f"  {'sampler':<10}" + f"{'#F':>5}{'p-value':>10}{'rej':>6}" * len(TESTS))
            for sampler in a.samplers.split(","):
                a.sampler = sampler
                seeds = range(a.seed, a.seed + a.cnfs)
                rs = [r for r in pool.map(one, [(a, dataset, s) for s in seeds], chunksize=1) if r]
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
