"""The 5 uniformity tests of Zeyen et al., arXiv 2503.14079"""
import collections
import math

from scipy.stats import chisquare, poisson

TESTS = ("monobit", "VF", "birthday", "SFpC", "GOF")


def harmonic_mean(ps):
    return len(ps) / sum(1 / max(p, 1e-300) for p in ps)


def p_values(solutions, samples):
    """p-value of each test; samples and solutions are bitmasks of the true variables"""
    num, total = len(samples), len(solutions)

    def chi2(key):
        want, got = collections.Counter(map(key, solutions)), collections.Counter(map(key, samples))
        if len(want) < 2:
            return None
        return chisquare([got[k] for k in want], [c * num / total for c in want.values()]).pvalue

    both = [v for v in range(max(solutions).bit_length())
            if 0 < sum(s >> v & 1 for s in solutions) < total]
    used = samples[:math.ceil(math.sqrt(2 * 10 * total))]
    expected = math.comb(len(used), 2) / total
    repeats = sum(math.comb(c, 2) for c in collections.Counter(used).values())
    return {
        "monobit": chi2(lambda s: bin(s).count("1") % 2),
        "VF": harmonic_mean([chi2(lambda s: s >> v & 1) for v in both]),
        "birthday": min(1, 2 * min(poisson.sf(repeats - 1, expected), poisson.cdf(repeats, expected))),
        "SFpC": chi2(lambda s: bin(s).count("1")),
        "GOF": chi2(lambda s: s),
    }


def combine(results, test):
    """p-value over all CNFs, and those of each CNF"""
    ps = [float(r[test]) for r in results if r[test] is not None]
    return (harmonic_mean(ps) if ps else 1.0), ps
