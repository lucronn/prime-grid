"""Forecast the next confirmed Mersenne exponent from hazard-clock gaps."""

import resource
from itertools import pairwise
from math import exp, expm1, fsum, isqrt, log, log1p
from time import process_time

import numpy as np

from grid_exponent_curves import records

DENSITY = exp(0.5772156649015329) / log(2)


def gaps():
    known = records()[:-1]
    assert len(known) == 42 and known[0] == 89 and known[-1] == 82589933
    keep = np.ones(known[-1] // 2 + 1, dtype=bool)
    keep[0] = False
    for d in range(3, isqrt(known[-1]) + 1, 2):
        if keep[d // 2]:
            keep[d * d // 2 :: d] = False
    total = 0
    out = []
    for last, hit in pairwise(known):
        first = (last + 1) // 2
        q = 2 * np.flatnonzero(keep[first : hit // 2 + 1]) + 2 * first + 1
        assert q[-1] == hit
        h = -np.log1p(-DENSITY * np.log(q * np.where(q % 4 == 3, 2, 6)) / q)
        a = float(h[:-1].sum())
        b = a + float(h[-1])
        total += len(q)
        out.append((a, b, float(h[-1])))
    print("prime slots", total, "split", known[20])
    return out


def log_prob(rows, k, r):
    return fsum(
        -r * a**k + log(-expm1(-r * a**k * expm1(k * log1p(h / a)))) for a, b, h in rows
    )


def profile(rows, k):
    n = len(rows)
    logx = fsum(log(b if k >= 1 else a) for a, b, h in rows)
    A = fsum(a**k for a, b, h in rows)
    dA = fsum(a**k * log(a) for a, b, h in rows)
    r = n / A
    l = fsum(log(h) for a, b, h in rows) + n * (log(r * k) - 1) + (k - 1) * logx
    return l, n * (1 / k - dA / A) + logx, r


def rate(rows, k):
    lo, hi = 0.0, 16.0
    lengths = [a**k * expm1(k * log1p(h / a)) for a, b, h in rows]
    censored = fsum(a**k for a, b, h in rows)
    for _ in range(65):
        x = (lo + hi) / 2
        if fsum(d / expm1(x * d) for d in lengths) > censored:
            lo = x
        else:
            hi = x
    return (lo + hi) / 2


def fit(rows):
    def objective(k):
        return log_prob(rows, k, rate(rows, k))

    lo, hi = 0.1, 3.0
    for _ in range(42):
        x = (2 * lo + hi) / 3
        y = (lo + 2 * hi) / 3
        if objective(x) > objective(y):
            hi = y
        else:
            lo = x
    k = (lo + hi) / 2
    return k, rate(rows, k)


def envelope(rows, reference):
    for k, direction in ((0.56, 1), (1.45, -1)):
        level, slope, _ = profile(rows, k)
        print(
            "shape endpoint, relative log upper bound, slope",
            k,
            level - reference,
            slope,
        )
        assert level - reference < -log(20) and direction * slope > 0
    # Bound the maximum likelihood subject to excessive marginal gain.
    n = len(rows)
    constant = fsum(log(h) for a, b, h in rows)
    worst = -1e9
    steps = 2048
    for j in range(steps):
        x = 0.56 + 0.89 * j / steps
        y = 0.56 + 0.89 * (j + 1) / steps
        # Cover both shape regimes in the interval containing one.
        needed = []
        if x < 1:
            b = (1 - x) / (2 * x - 1)
            c = 9.98 / 2 ** (1 - x)
            needed.append(2 * c / (1 + (1 + 4 * b * c) ** 0.5))
        if y >= 1:
            needed.append(9.98 / (y * 8 ** (y - 1)))
        power = fsum(min(a**x, a**y) for a, _, _ in rows)
        rho = max(min(needed), n / power)
        log_term = fsum(
            max((u - 1) * log(t) for u in (x, y) for t in (a, b)) for a, b, _ in rows
        )
        upper = constant + n * log(y * rho) + log_term - rho * power
        worst = max(worst, upper - reference)
    print("largest log upper bound at gain >=9.98", worst)
    assert worst < -log(20)


def transfer(k, rho):
    first = 332192831
    last = 10**9
    known = 136279841
    ceiling = DENSITY * log(6 * last)
    assert ceiling / (1 - ceiling / known) < 58
    max_age = 58 * (
        1.25506 / log(last) - 1 / log(known) + 1.25506 * log(log(last) / log(known))
    )
    prior = DENSITY * (
        1 - 1.25506 * 0.6 * log(first) / log(0.6 * first) - log(first) / first
    )
    ratio = log(3.6 * first) / (0.6 * log(2 * first)) / (1 - 58 / known)
    assert max_age < 8 and prior > 0.5 and ratio < 2
    print("maximum age, last interval, slot ratio", max_age, prior, ratio)
    assert k > 1
    fitted = rho * k * 8 ** (k - 1)
    print("fitted maximal odds multiplier", fitted / (1 - fitted * 58 / first))
    assert 9.98 / (1 - 9.98 * 58 / first) < 10
    minimum = 14 * (first - 19575) * 0.0066899 / (365 * 86400)
    upper = -log1p(-0.00000624)
    print(
        "minimum baseline years, 1 year % bound, 50% years floor",
        minimum,
        1000 * upper / minimum,
        0.5 * minimum / (10 * upper),
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (3, 4))
    start = process_time()
    rows = gaps()
    train, test = rows[:20], rows[20:]
    base = rate(train, 1)
    k, rho = fit(train)
    reference = log_prob(test, 1, base)
    for shape, scale in [(1, 1), (1, base), (k, rho)]:
        print(
            "shape, rate, train, test, relative held-out likelihood",
            shape,
            scale,
            log_prob(train, shape, scale),
            log_prob(test, shape, scale),
            exp(log_prob(test, shape, scale) - reference),
        )
    envelope(test, reference)
    transfer(k, rho)
    print("CPU seconds", process_time() - start)
