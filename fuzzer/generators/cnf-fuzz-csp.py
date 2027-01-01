#!/usr/bin/env python3
# Random sparse CSP as CNF (multi-valued nodes in bits, forbidden value pairs on
# graph edges); usage: ./cnf-fuzz-csp.py -s SEED [-T TYPE] [-n MIN] [-N MAX]
import argparse
import random

ap = argparse.ArgumentParser()
ap.add_argument("-s", type=int, default=0)
ap.add_argument("-T", type=int, default=0)
ap.add_argument("-n", type=int, default=10)
ap.add_argument("-N", type=int, default=60)
a = ap.parse_args()
rnd = random.Random(a.s)

n = rnd.randint(a.n, max(a.n, a.N))
bits = rnd.choice([1, 2, 2, 3, 3])
dom = 1 << bits


def var(node, b):
    return node + b * n + 1


edges = set()
shape = rnd.choice(["tree", "grid", "sparse"])
if shape == "tree":
    for i in range(1, n):
        edges.add((rnd.randrange(i), i))
    for _ in range(rnd.randint(0, max(1, n // 4))):
        u, w = rnd.sample(range(n), 2)
        edges.add((min(u, w), max(u, w)))
elif shape == "grid":
    wd = rnd.randint(2, max(2, int(n ** 0.5)))
    for i in range(n):
        if (i + 1) % wd and i + 1 < n and rnd.random() < 0.85:
            edges.add((i, i + 1))
        if i + wd < n and rnd.random() < 0.85:
            edges.add((i, i + wd))
else:
    for _ in range(int(n * rnd.uniform(1.0, 2.0))):
        u, w = rnd.sample(range(n), 2)
        edges.add((min(u, w), max(u, w)))


def neq(node, val):
    return [-var(node, b) if (val >> b) & 1 else var(node, b) for b in range(bits)]


cls = []
maxforb = max(1, int(dom * dom * rnd.uniform(0.1, 0.6)))
for u, w in sorted(edges):
    pairs = [(x, y) for x in range(dom) for y in range(dom)]
    for x, y in rnd.sample(pairs, rnd.randint(1, maxforb)):
        cls.append(neq(u, x) + neq(w, y))
for i in range(n):
    if rnd.random() < 0.15:
        cls.append(neq(i, rnd.randrange(dom)))
rnd.shuffle(cls)

print(["c t mc", "c t pmc", "c t wmc", "c t pwmc"][a.T])
print(f"p cnf {n * bits} {len(cls)}")
for c in cls:
    print(" ".join(map(str, c)) + " 0")
