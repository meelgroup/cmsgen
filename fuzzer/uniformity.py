"""The 5 uniformity tests of Zeyen et al., arXiv 2503.14079"""
import collections
import math

import numpy as np
from scipy.stats import chi2, chi2_contingency, chisquare, poisson

TESTS = ("monobit", "VF", "birthday", "SFpC", "GOF")


def harmonic_mean(ps):
    return len(ps) / sum(1 / max(p, 1e-300) for p in ps)


def birthday_samples(total):
    """Gives about 10 repeats"""
    return math.ceil(math.sqrt(2 * 10 * total))


def birthday(samples, total):
    used = samples[:birthday_samples(total)]
    expected = math.comb(len(used), 2) / total
    repeats = sum(math.comb(c, 2) for c in collections.Counter(used).values())
    return min(1, 2 * min(poisson.sf(repeats - 1, expected), poisson.cdf(repeats, expected)))


def p_values(solutions, samples):
    """p-value of each test; samples and solutions are bitmasks of the true variables"""
    num, total = len(samples), len(solutions)

    def compare(key):
        want, got = collections.Counter(map(key, solutions)), collections.Counter(map(key, samples))
        if len(want) < 2:
            return None
        return chisquare([got[k] for k in want], [c * num / total for c in want.values()]).pvalue

    both = [v for v in range(max(solutions).bit_length())
            if 0 < sum(s >> v & 1 for s in solutions) < total]
    return {
        "monobit": compare(lambda s: bin(s).count("1") % 2),
        "VF": harmonic_mean([compare(lambda s: s >> v & 1) for v in both]),
        "birthday": birthday(samples, total),
        "SFpC": compare(lambda s: bin(s).count("1")),
        "GOF": compare(lambda s: s),
    }


class Seen:
    """What the tests need of the samples, which are rows of a boolean matrix"""
    def __init__(self):
        self.num, self.true, self.sizes, self.keys = 0, 0, [], []

    def add(self, rows):
        self.num += len(rows)
        self.true = self.true + rows.sum(0)
        self.sizes += rows.sum(1).tolist()
        self.keys += [r.tobytes() for r in np.packbits(rows, axis=1)]


def p_values_against(reference, seen, total):
    """As p_values, but for CNFs with too many solutions to list: compares with the samples of a uniform sampler"""
    def compare(a, b):
        # cells with few samples are merged
        cells, cell = [], [0, 0]
        for k in sorted(set(a) | set(b)):
            cell = [cell[0] + a[k], cell[1] + b[k]]
            if min(cell) >= 5:
                cells.append(cell)
                cell = [0, 0]
        if len(cells) < 2:
            return None
        cells[-1] = [cells[-1][0] + cell[0], cells[-1][1] + cell[1]]
        return chi2_contingency(cells, correction=False).pvalue

    n, m = reference.num, seen.num
    p, q, both = reference.true / n, seen.true / m, (reference.true + seen.true) / (n + m)
    use = (both > 0.01) & (both < 0.99)
    vf, gap = None, 0.0
    if use.any():
        p, q, both = p[use], q[use], both[use]
        vf = harmonic_mean(chi2.sf((p - q) ** 2 / (both * (1 - both) * (1 / n + 1 / m)), 1))
        gap = float(abs(p - q).max())
    gof = None
    if 1 < total <= m / 10:
        counts = list(collections.Counter(seen.keys).values())
        gof = chisquare(counts + [0] * (total - len(counts))).pvalue
    return {
        "monobit": compare(*(collections.Counter(s % 2 for s in x.sizes) for x in (reference, seen))),
        "VF": vf,
        "birthday": birthday(seen.keys, total) if birthday_samples(total) <= m and total > 1 else None,
        "SFpC": compare(*(collections.Counter(x.sizes) for x in (reference, seen))),
        "GOF": gof,
    }, gap


def combine(results, test):
    """p-value over all CNFs, and those of each CNF"""
    ps = [float(r[test]) for r in results if r[test] is not None]
    return (harmonic_mean(ps) if ps else 1.0), ps
