#!/usr/bin/env python3
"""Gives other samplers the command line of CMSGen. Usage: spur|unigen|smarch --seed S --samples N --samplefile F in.cnf"""
import argparse
import contextlib
import ctypes
import io
import os
import random
import re
import signal
import subprocess
import sys
import tempfile
import types

HERE = os.path.dirname(os.path.abspath(__file__))
FUZZER = os.path.dirname(HERE)
RELATED = os.path.join(FUZZER, "related")
UNIGEN = os.environ.get("UNIGEN", os.path.join(FUZZER, "../../unigen/build/unigen"))


def run(cmd):
    # if we are killed because of a timeout, so is the sampler
    die_with_us = ctypes.CDLL(None).prctl
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       preexec_fn=lambda: die_with_us(1, signal.SIGKILL))
    return r.returncode, r.stdout.decode(errors="replace")


def spur(a, nvars, tmp, rng):
    sys.path.insert(0, os.path.join(FUZZER, "scalbarbarik"))
    import barbarik
    a.timeout = None
    return barbarik.Spur(a, rng, tmp).sample(a.cnf, a.samples, a.seed)


def unigen(a, nvars, tmp, rng):
    out = os.path.join(tmp, "out")
    code, log = run([UNIGEN, "--seed", str(a.seed), "--samples", str(a.samples), "--fullsol", "1", "--verb", "0",
                     "--sampleout", out, a.cnf])
    if not os.path.exists(out):
        sys.exit(f"unigen exit code {code}: {log[-1000:]}")
    with open(out) as f:
        samples = [sorted((int(x) for x in line.split()[:-1]), key=abs) for line in f]
    rng.shuffle(samples)
    return samples[:a.samples]


def smarch(a, nvars, tmp, rng):
    """The one used by the paper, with sharpSAT for counting"""
    path = os.path.join(RELATED, "urs_test", "chi2", "samplers")
    sys.path.insert(0, path)
    # only needed for its cache, which we do not use
    sys.modules["anytree"] = types.SimpleNamespace(AnyNode=types.SimpleNamespace)
    sys.modules["anytree.exporter"] = types.SimpleNamespace(JsonExporter=None)
    sys.modules["anytree.importer"] = types.SimpleNamespace(JsonImporter=None)
    import smarch
    smarch.MARCH = os.path.join(path, "march_cu")

    def count(cnf):
        log = run([os.path.join(path, "sharpsat-smarch", "sharpSAT"), "-q", cnf])[1]
        return 0 if "FOUND UNSAT" in log else int(log)
    smarch.get_mc = count
    smarch.getoutput = lambda cmd: run(cmd.split())[1]
    # it never picks the last solution
    smarch.random = types.SimpleNamespace(randrange=lambda low, high, step: rng.randint(low, high))
    with open(a.cnf) as f:
        clauses = [[int(x) for x in line.split()[:-1]] for line in f if line.strip() and line[0] not in "cp"]
    out = os.path.join(tmp, "out")
    with contextlib.redirect_stdout(io.StringIO()):
        # it deletes its working directory
        smarch.sample(str(nvars), clauses, a.samples, os.path.join(tmp, "work"), [], quiet_=True, samplefile_=out)
    with open(out) as f:
        samples = [set(int(x) for x in re.findall(r"-?\d+", line)) for line in f]
    return [[v if v in s or -v not in s and rng.random() < 0.5 else -v for v in range(1, nvars + 1)] for s in samples]


p = argparse.ArgumentParser(description=__doc__)
p.add_argument("--seed", type=int, default=0)
p.add_argument("--samples", type=int, default=100)
p.add_argument("--samplefile", required=True)
p.add_argument("cnf")
args = p.parse_args()
args.cnf = os.path.abspath(args.cnf)
with open(args.cnf) as cnf_file:
    num_vars = next(int(x.split()[2]) for x in cnf_file if x.startswith("p cnf"))
with tempfile.TemporaryDirectory() as directory:
    result = globals()[os.path.basename(sys.argv[0])](args, num_vars, directory, random.Random(args.seed))
if len(result) != args.samples:
    sys.exit(f"{len(result)} samples instead of {args.samples}")
with open(args.samplefile, "w") as out_file:
    out_file.writelines(" ".join(map(str, s)) + " 0\n" for s in result)
sys.exit(10)
