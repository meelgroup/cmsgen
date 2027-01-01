#!/usr/bin/env python3
"""Checks that samples are solutions, and roughly uniform. Usage: fuzz.py [--bin ../build/cmsgen] [--only N] [--seed S]"""
import argparse
import collections
import itertools
import json
import math
import os
import random
import signal
import statistics
import subprocess
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait

try:
    import uniformity
except ImportError:
    uniformity = None  # no scipy

HERE = os.path.dirname(os.path.abspath(__file__))
GEN = os.path.join(HERE, "generators")
BARBARIK = os.path.join(HERE, "scalbarbarik", "barbarik.py")
BIERE = os.path.join(HERE, "biere-fuzz")
MAX_SOLUTIONS = 300
MAX_WORK = 2000000

# generator -> arguments for (small, big)
GENERATORS = {
    "biere": (["5", "12", "1"], ["20", "50", "2"]),
    "brummayer": (["-i", "3", "-I", "12"], ["-i", "15", "-I", "50"]),
    "csp": (["-n", "3", "-N", "10"], ["-n", "10", "-N", "60"]),
}


class Failure(Exception):
    pass


def unique_file(directory, prefix, suffix):
    """Creates the file, so that fuzzers running at the same time do not share one"""
    for i in itertools.count(1):
        path = os.path.join(directory, f"{prefix}_{i}{suffix}")
        try:
            os.close(os.open(path, os.O_CREAT | os.O_EXCL, 0o644))
            return path
        except FileExistsError:
            pass


def build_biere():
    if not os.path.exists(BIERE):
        tmp = f"{BIERE}.{os.getpid()}"
        subprocess.run(["g++", "-O2", "-w", "-o", tmp, os.path.join(GEN, "cnf-fuzz-biere.c")], check=True)
        os.replace(tmp, BIERE)


def generate(name, seed, big, tout):
    args = GENERATORS[name][big]
    if name == "biere":
        cmd = [BIERE, str(seed), "0"] + args
    else:
        cmd = [sys.executable, os.path.join(GEN, f"cnf-fuzz-{name}.py"), "-s", str(seed)] + args
    text = subprocess.run(cmd, stdout=subprocess.PIPE, check=True, timeout=tout).stdout.decode()
    nvars, clauses = 0, []
    for line in text.splitlines():
        if line.startswith("p"):
            nvars = int(line.split()[2])
        elif line and line[0] != "c":
            clauses.append([int(x) for x in line.split()[:-1]])
    return nvars, clauses


def plant(rng, nvars, clauses, num, neighbours):
    """Flips literals so that num random assignments, and maybe all that differ from them in one variable, are solutions"""
    for _ in range(num):
        base = [rng.random() < 0.5 for _ in range(nvars + 1)]
        for flip in range(nvars + 1 if neighbours else 1):
            true = list(base)
            true[flip] = not true[flip]  # variable 0 does not exist
            for c in clauses:
                if c and not any(true[abs(l)] == (l > 0) for l in c):
                    i = rng.randrange(len(c))
                    c[i] = -c[i]


def xor_to_cnf(lits):
    """The XOR of lits is true: forbid every assignment with an even number of true literals"""
    for bits in range(1 << len(lits)):
        if bin(bits).count("1") % 2 == 0:
            yield [-l if bits >> i & 1 else l for i, l in enumerate(lits)]


def enumerate_solutions(nvars, clauses):
    """All solutions as sets of true variables in a bitmask, or None if there are too many"""
    out, work = [], 0
    start = [(sum(1 << l for l in set(c) if l > 0), sum(1 << -l for l in set(c) if l < 0)) for c in clauses]
    stack = [(start, 0, 0)]
    while stack:
        cls, true, false = stack.pop()
        while True:
            work += len(cls)
            if work > MAX_WORK:
                return None
            left, unit = [], False
            for pos, neg in cls:
                if pos & true or neg & false:
                    continue
                pos &= ~false
                neg &= ~true
                if not pos | neg:
                    break
                if not pos & (pos - 1) and not neg or not neg & (neg - 1) and not pos:
                    true |= pos
                    false |= neg
                    unit = True
                else:
                    left.append((pos, neg))
            else:
                cls = left
                if unit:
                    continue
                if cls:
                    var = cls[0][0] | cls[0][1]
                else:
                    var = ~(true | false) & ((1 << nvars + 1) - 2)
                var &= -var
                if var:
                    stack += [(cls, true | var, false), (cls, true, false | var)]
                else:
                    out.append(true)
                    if len(out) > MAX_SOLUTIONS:
                        return None
            break
    return out


def write_cnf(path, nvars, clauses, xors, weights):
    with open(path, "w") as f:
        f.write(f"p cnf {nvars} {len(clauses) + len(xors)}\n")
        f.writelines(f"w {v} {w}\n" for v, w in weights.items())
        f.writelines(" ".join(map(str, c)) + " 0\n" for c in clauses)
        f.writelines("x" + " ".join(map(str, x)) + " 0\n" for x in xors)


def distance(solutions, weights, counts, num):
    """Total variation distance from the right distribution, and what an ideal sampler would be expected to get"""
    probs = [math.prod(w if s >> v & 1 else 1 - w for v, w in weights.items()) for s in solutions]
    total = sum(probs)
    probs = [p / total for p in probs]
    tv = sum(abs(counts[s] / num - p) for s, p in zip(solutions, probs)) / 2
    return tv, sum(math.sqrt(p * (1 - p) / num) for p in probs) / math.sqrt(2 * math.pi)


def check_samples(path, num, nvars, clauses, xors, fail):
    """Returns how many times each solution was seen"""
    with open(path) as f:
        lines = f.read().splitlines()
    if len(lines) != num:
        fail(f"{len(lines)} samples instead of {num}")
    seen = {}
    for line, count in collections.Counter(lines).items():
        lits = [int(x) for x in line.split()]
        sample = set(lits)
        if lits[-1] != 0 or sorted(map(abs, lits[:-1])) != list(range(1, nvars + 1)):
            fail(f"not a full assignment: {line}")
        for c in clauses:
            if sample.isdisjoint(c):
                fail(f"clause {c} is false in sample {line}")
        for x in xors:
            if sum(l in sample for l in x) % 2 == 0:
                fail(f"XOR {x} is false in sample {line}")
        seen[sum(1 << l for l in lits if l > 0)] = count
    return seen


def run_barbarik(a, rng, cnf, st, fail):
    sha = rng.random() < 0.1
    cmd = [sys.executable, BARBARIK, "--bin", a.bin, "--seed", str(rng.randrange(1 << 30)), "--maxpairs", "5",
           "--shamix", str(int(sha)), "--timeout", str(a.tout), cnf]
    try:
        r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=5 * a.tout)
        code, log = r.returncode, r.stdout.decode(errors="replace")
    except subprocess.TimeoutExpired:
        code, log = 3, ""
    if code not in (0, 3):
        fail(f"barbarik: {log}", cmd)
    st["barbarik"] = ("SHA " if sha else "plain ") + ("accepted" if code == 0 else "timeout")


def fuzz_one(a, seed, st, files):
    rng = random.Random(seed)
    st["generator"] = name = rng.choice(list(GENERATORS))
    st["size"] = "big" if (big := rng.random() < 0.3) else "small"
    try:
        nvars, clauses = generate(name, seed % (1 << 31), big, a.tout)
    except subprocess.TimeoutExpired:
        st["result"] = "skipped, generator timeout"
        return
    st["planted"] = "no"
    if rng.random() < 0.2:
        neighbours = rng.random() < 0.5
        st["planted"] = "with neighbours" if neighbours else "yes"
        plant(rng, nvars, clauses, rng.randint(1, 3 if neighbours else 50), neighbours and nvars < 200)
    xors = []
    if rng.random() < 0.3:
        xors = [[v * rng.choice([1, -1]) for v in rng.sample(range(1, nvars + 1), rng.randint(2, min(5, nvars)))]
                for _ in range(rng.randint(1, 4))]
    weights = {}
    if rng.random() < 0.3:
        weights = {v: rng.randint(1, 9) / 10 for v in range(1, nvars + 1) if rng.random() < 0.5}
    st.update(vars=nvars, clauses=len(clauses), xors=bool(xors), weights=bool(weights))

    solutions = enumerate_solutions(nvars, clauses + [c for x in xors for c in xor_to_cnf(x)])
    st["enumerated"] = solutions is not None
    num = 50 if solutions is None else max(1000, 100 * len(solutions))

    cnf, out = unique_file(a.out, "fuzz", ".cnf"), unique_file(a.out, "fuzz", ".samples")
    files += [cnf, out]
    write_cnf(cnf, nvars, clauses, xors, weights)
    cmd = [a.bin, "--seed", str(seed), "--samples", str(num), "--samplefile", out, cnf]
    if a.resample:
        cmd[1:1] = ["--resample", str(a.resample)]

    def fail(what, cmd=cmd):
        raise Failure(f"seed {seed} ({name}): {what}\n  {' '.join(cmd)}")

    start = time.monotonic()
    try:
        r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=a.tout)
    except subprocess.TimeoutExpired:
        st["result"] = "skipped, cmsgen timeout"
        return
    st["cmsgen_time"] = time.monotonic() - start
    if r.returncode not in (10, 20):
        fail(f"exit code {r.returncode}: {r.stdout.decode(errors='replace')[-500:]}")
    if r.returncode == 20:
        if solutions:
            fail("says UNSAT, but there is a solution")
        st["result"] = "UNSAT" if solutions == [] else "UNSAT, not verified"
        return
    if solutions == []:
        fail("says SAT, but there is no solution")
    st["result"] = "SAT"
    st["samples"] = num
    seen = check_samples(out, num, nvars, clauses, xors, fail)

    if solutions is not None:
        st["solutions"] = len(solutions)
        if len(solutions) > 1:
            tv, ideal = distance(solutions, weights, collections.Counter(seen), num)
            st["tv_weighted" if weights else "tv_uniform"] = tv
            st["tv_ideal"] = ideal
            if uniformity and not weights:
                samples = list(collections.Counter(seen).elements())
                rng.shuffle(samples)
                st["p_values"] = {t: None if p is None else float(p)
                                  for t, p in uniformity.p_values(solutions, samples).items()}
            st["bias_weighted" if weights else "bias_uniform"] = bias = tv - ideal
            if bias > (a.maxbiasw if weights else a.maxbias):
                fail(f"biased: distance is {tv:.3f}, an ideal sampler has {ideal:.3f}, over {len(solutions)} solutions")
    if not xors and not weights and (solutions is None or len(solutions) > 10) and rng.random() < a.barbperc / 100:
        run_barbarik(a, rng, cnf, st, fail)


def run(a, seed):
    st, files, start = {"seed": seed}, [], time.monotonic()
    try:
        fuzz_one(a, seed, st, files)
    except Failure as e:
        st["result"], st["failure"] = "FAILED", str(e)
    else:
        for f in files:
            os.unlink(f)
    st["time"] = time.monotonic() - start
    return st


def quantiles(xs):
    xs = sorted(xs)
    return "  ".join(f"{n} {xs[min(len(xs) - 1, int(q * len(xs)))]:.4g}"
                     for n, q in (("min", 0), ("p50", .5), ("p90", .9), ("p99", .99), ("max", 1)))


def print_stats(stats, elapsed):
    n = len(stats)
    print(f"=== {n} CNFs in {elapsed:.0f} s, {n / elapsed:.1f}/s, {sum(s.get('samples', 0) for s in stats)} samples checked")
    for key in ("result", "generator", "size", "planted", "xors", "weights", "enumerated", "barbarik"):
        vals = collections.Counter(str(s[key]) for s in stats if key in s)
        print(f"  {key:<12} " + "  ".join(f"{v}: {c} ({100 * c / n:.1f}%)" for v, c in vals.most_common()))
    for key in ("vars", "clauses", "samples", "solutions", "cmsgen_time", "tv_uniform", "tv_weighted", "tv_ideal", "bias_uniform", "bias_weighted"):
        xs = [s[key] for s in stats if key in s]
        if xs:
            print(f"  {key:<12} {quantiles(xs)}  ({len(xs)} CNFs)")
    rs = [s["p_values"] for s in stats if "p_values" in s]
    if rs:
        print("  uniformity   CNFs   p-value   CNFs rejected (p <= 0.01)")
        for t in uniformity.TESTS:
            p, ps = uniformity.combine(rs, t)
            print(f"    {t:<10} {len(ps):>4} {p:>9.1e}   {sum(q <= 0.01 for q in ps)}{'   NOT UNIFORM' if p <= 0.01 else ''}")
    sys.stdout.flush()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bin", default=os.path.join(HERE, "../build/cmsgen"))
    p.add_argument("--only", type=int, help="number of CNFs, default: run until Ctrl-C")
    p.add_argument("--seed", type=int, help="first seed, default: random")
    p.add_argument("--resample", type=int, help="the --resample of CMSGen")
    p.add_argument("--jobs", type=int, default=os.cpu_count())
    p.add_argument("--tout", type=float, default=4, help="skip a CNF if it takes longer than this many seconds")
    p.add_argument("--barbperc", type=float, default=5, help="run ScalBarbarik on this percentage of the plain CNFs")
    p.add_argument("--maxbias", type=float, default=0.06,
                   help="fail if the distance from uniform (0..1) is larger than an ideal sampler's by this much on a CNF")
    p.add_argument("--maxbiasw", type=float, default=0.35, help="the same for CNFs with weights")
    p.add_argument("--maxmedian", type=float, default=0.01, help="the same for the median over the CNFs, if 40 or more")
    p.add_argument("--maxmedianw", type=float, default=0.03, help="the same for CNFs with weights, if 40 or more")
    p.add_argument("--stats", help="append the stats of each CNF to this file, as JSON lines")
    p.add_argument("--every", type=float, default=30, help="print the stats every this many seconds")
    p.add_argument("--out", default=os.path.join(HERE, "out"))
    a = p.parse_args()
    a.bin = os.path.abspath(a.bin)
    if a.barbperc and not os.path.exists(BARBARIK):
        p.error("no scalbarbarik, run 'git submodule update --init' or use --barbperc 0")
    if a.seed is None:
        a.seed = random.SystemRandom().randrange(1 << 30)
    os.makedirs(a.out, exist_ok=True)
    build_biere()
    print(f"first seed: {a.seed}", flush=True)

    seeds = iter(range(a.seed, a.seed + a.only) if a.only else itertools.count(a.seed))
    stats, start = [], time.monotonic()
    printed = start
    pool = ProcessPoolExecutor(a.jobs, initializer=signal.signal, initargs=(signal.SIGINT, signal.SIG_IGN))
    try:
        todo = {pool.submit(run, a, s) for s in itertools.islice(seeds, 2 * a.jobs)}
        while todo:
            done, todo = wait(todo, return_when=FIRST_COMPLETED)
            todo |= {pool.submit(run, a, s) for s in itertools.islice(seeds, len(done))}
            new = [f.result() for f in done]
            stats += new
            for s in new:
                if "failure" in s:
                    print("FAILED", s["failure"], flush=True)
            if a.stats:
                with open(a.stats, "a") as f:
                    f.writelines(json.dumps(s) + "\n" for s in new)
            if time.monotonic() - printed > a.every:
                printed = time.monotonic()
                print_stats(stats, printed - start)
    except KeyboardInterrupt:
        pool.shutdown(cancel_futures=True)
    print_stats(stats, time.monotonic() - start)

    failed = any("failure" in s for s in stats)
    for key, limit in (("bias_uniform", a.maxmedian), ("bias_weighted", a.maxmedianw)):
        bias = [s[key] for s in stats if key in s]
        if len(bias) >= 40 and statistics.median(bias) > limit:
            print(f"FAILED the median {key} is {statistics.median(bias):.3f}, limit {limit}")
            failed = True
    sys.exit(failed)


if __name__ == "__main__":
    main()
