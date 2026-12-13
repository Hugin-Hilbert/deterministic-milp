"""Exact checks of the threshold simulation and small Schur block tests."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from random import Random

import numpy as np


def make_oracle(lines, left, right):
    """Optimize y subject to y <= a*x + b on a continuous interval."""
    breaks = [(b2 - b1) / (a1 - a2)
              for (a1, b1), (a2, b2) in combinations(lines, 2) if a1 != a2]

    def value(x):
        return min(a * x + b for a, b in lines)

    @lru_cache(None)
    def oracle(lo, hi):
        lo, hi = max(lo, left), min(hi, right)
        if lo > hi:
            return None
        candidates = [lo, hi] + [x for x in breaks if lo <= x <= hi]
        return max(map(value, candidates))

    return value, oracle


def decision(ask, lo=-8, hi=8):
    """Adaptive Boolean search. Each query returns one bit."""
    if not ask(lo, hi):
        return False
    if lo == hi:
        return True
    mid = (lo + hi) // 2
    return decision(ask, lo, mid) or decision(ask, mid + 1, hi)


def recover(oracle):
    def feasible(threshold):
        def ask(lo, hi):
            optimum = oracle(lo, hi)
            return optimum is not None and optimum >= threshold
        return decision(ask)

    records = []

    def right_limit(lo, hi):
        beta = oracle(lo, hi)
        if beta is None:
            return False
        if feasible(beta):
            records.append(beta)
            return False
        return True

    assert not decision(right_limit)
    return max(records, default=None)


def thresholds():
    rng = Random(1347)
    cases = [
        ([(F(0), F(3))], F(-8), F(8)),    # tied optima
        ([(F(1), F(0))], F(1, 4), F(3, 4)),  # continuous feasibility only
        ([(F(1), F(2))], F(-2), F(-2)),  # singleton
    ]
    for bits in (1, 37, 257, 1024):
        tiny = F(1, 2**bits)
        cases.append(([(tiny, F(0)), (-tiny, tiny)], F(-1), F(2)))
        for _ in range(20):
            lines = [(F(rng.randrange(-6, 7), rng.randrange(1, 9)),
                      F(rng.randrange(-6, 7)) + rng.randrange(-4, 5)*tiny)
                     for _ in range(6)]
            left, right = sorted(F(rng.randrange(-30, 31), 4) for _ in range(2))
            cases.append((lines, left, right))
    for lines, left, right in cases:
        value, oracle = make_oracle(lines, left, right)
        expected = max((value(x) for x in range(-8, 9) if left <= x <= right),
                       default=None)
        assert recover(oracle) == expected
    print(len(cases), "exact threshold simulations")


def blocks():
    rng = np.random.default_rng(380)
    for _ in range(100):
        a = rng.normal(size=(7, 7))
        h = a.T @ a + 0.1*np.eye(7)
        k = 1 + np.max(np.sum(abs(h), axis=1))
        l = rng.normal(size=(7, 3))
        l *= np.sqrt(17/np.linalg.eigvalsh(l.T @ h @ l)[-1])
        s = 8*k*np.block([[25*np.eye(3), l.T], [l, np.linalg.inv(h)]])
        assert np.linalg.eigvalsh(s)[0] >= 1
    print("100 Schur witness margins")


if __name__ == "__main__":
    thresholds()
    blocks()
