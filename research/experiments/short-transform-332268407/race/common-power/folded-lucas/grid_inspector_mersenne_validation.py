"""Frozen classifier requirements for a finite, very rare prime search."""

import resource
from gzip import decompress
from math import ceil, comb, exp, expm1, fsum, isqrt, log, log1p

from grid_knownresidual import exponents
from grid_select_conditional import LIST

# Published December 20 group cohort, rounded to the displayed digits.
N = 2_328_329
EXPECTED = 0.77998879
ANY = 0.541588909816
ERROR = 6e-7
STEP = 27.401922131 / 4096
BUDGET = 365 * 86400 - 27 * 3600
ALPHA = 0.05


def chance(k, recall, fpr, n=N, rate=EXPECTED / N):
    """Exact binomial-model success when testing flags in random order."""
    hit = rate * recall
    flag = hit + (1 - rate) * fpr
    if hit == 0:
        return 0.0
    if flag == 1:
        return 1 - (1 - hit) ** min(k, n)
    # P(first true positive is flag j) times P(at least j flags).
    miss = (flag - hit) / flag
    mass = exp(n * log1p(-flag))
    tail = 1.0
    terms = []
    for j in range(1, min(k, n) + 1):
        tail -= mass
        terms.append(max(0, tail) * miss ** (j - 1))
        mass *= (n - j + 1) * flag / (j * (1 - flag))
    return hit / flag * fsum(terms)


def cutoff(k, recall, target):
    """Largest tolerable false-positive rate at fixed recall."""
    lo, hi = 0.0, 1e-4
    assert chance(k, recall, lo) > target > chance(k, recall, hi)
    for _ in range(60):
        mid = (lo + hi) / 2
        if chance(k, recall, mid) >= target:
            lo = mid
        else:
            hi = mid
    return lo


def order_free(k, recall, fpr, n=N, rate=EXPECTED / N):
    """Probability of a true flag and fewer than k false flags."""
    false = (1 - rate) * fpr
    hit_if_not_false = rate * recall / (1 - false)
    mass = exp(n * log1p(-false))
    terms = []
    for b in range(min(k, n)):
        terms.append(mass * -expm1((n - b) * log1p(-hit_if_not_false)))
        mass *= (n - b) * false / ((b + 1) * (1 - false))
    return fsum(terms)


def error_tail(n, error_rate, limit):
    """P(errors <= limit), for a prespecified binomial error rate."""
    term = exp(n * log1p(-error_rate))
    total = term
    for i in range(limit):
        term *= (n - i) * error_rate / ((i + 1) * (1 - error_rate))
        total += term
    return total


def controls(rate, limit=0, alpha=ALPHA):
    n = ceil(log(alpha) / log1p(-rate))
    if limit:
        lo, hi = n - 1, n
        while error_tail(hi, rate, limit) > alpha:
            hi *= 2
        while hi - lo > 1:
            mid = (hi + lo) // 2
            if error_tail(mid, rate, limit) <= alpha:
                hi = mid
            else:
                lo = mid
        n = hi
    assert error_tail(n, rate, limit) <= alpha < error_tail(n - 1, rate, limit)
    return n


def prime_pi(n):
    """Prime count by sieving the distinct floor quotients of n."""
    root = isqrt(n)
    values = [n // i for i in range(1, root + 1)]
    values.extend(range(values[-1] - 1, 0, -1))
    counts = {v: v - 1 for v in values}
    for p in range(2, root + 1):
        before = counts[p - 1]
        if counts[p] == before:
            continue
        for v in values:
            if v < p * p:
                break
            counts[v] -= counts[v // p] - before
    return counts[n]


def history():
    known = exponents()
    control = decompress(LIST.read_bytes()).decode()
    assert 'name="M51"></a>51</td>' in control
    assert 'name="M52"></a>52<span title="Provisional ranking' in control
    assert known[50] == 82_589_933 and known[51] == 136_279_841
    last = known[50]
    count = prime_pi(last)
    assert prime_pi(10_000_000) == 664579
    for lower in (5, 10_000_000, 40_000_000):
        hits = sum(lower <= p <= last for p in known)
        negatives = count - prime_pi(lower - 1) - hits
        print(
            "Historical lower, hits, other prime exponents, perfect lower recall",
            lower,
            hits,
            negatives,
            ALPHA ** (1 / hits),
        )
    print("At least prize threshold", sum(p >= 332192807 for p in known))


def check_small():
    # Condition on the exact numbers of true and false flags, then draw
    # without replacement. This is independent of the first-hit formula.
    checked = 0
    for n in range(1, 12):
        for k in range(1, n + 1):
            for rate, recall, fpr in ((0.4, 0.9, 0.8), (0.03, 1, 0), (0.2, 0.3, 0.4)):
                x = rate * recall
                y = (1 - rate) * fpr
                total = 0.0
                guaranteed = 0.0
                for a in range(1, n + 1):
                    for b in range(n - a + 1):
                        mass = (
                            comb(n, a)
                            * comb(n - a, b)
                            * x**a
                            * y**b
                            * (1 - x - y) ** (n - a - b)
                        )
                        draws = min(k, a + b)
                        total += mass * (1 - comb(b, draws) / comb(a + b, draws))
                        if b < k:
                            guaranteed += mass
                assert abs(total - chance(k, recall, fpr, n, rate)) < 2e-14
                assert abs(guaranteed - order_free(k, recall, fpr, n, rate)) < 2e-14
                checked += 1
    print("Small multinomial checks", checked)


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (3, 4))
    check_small()
    history()
    hazard = -log1p(-ANY)
    bound = 2 * (-log1p(-ANY - 1e-12) - EXPECTED + 1e-8) + 1e-8 + EXPECTED**2 / N
    assert bound < ERROR
    print(
        "Le Cam error, recall floor, nonempty and singleton-panel floors",
        bound,
        log(2) / hazard,
        0.5 / ANY,
        1 - (ANY - 0.5) / ((1 - ANY) * EXPECTED),
    )
    print("Minimum perfect positives if fpr is zero", controls(1 - log(2) / hazard))
    for k in (1, 3, 5, 7, 9, 13, 14):
        seconds = [
            (BUDGET - (k + 1) * p * STEP) / N for p in (449_999_947, 332_237_683)
        ]
        print(
            "K, seconds at high/low p, final ppm, flag ppm at .90, .95, 1",
            k,
            seconds,
            1e6 * (k - 0.5) / (N - EXPECTED),
            [round(1e6 * cutoff(k, r, 0.5 + ERROR), 6) for r in (0.9, 0.95, 1)],
        )
    for r in (0.90, 0.95, 0.99, 1.0):
        print(
            "K=9 FPR cutoff interval at recall",
            r,
            [1e6 * cutoff(9, r, s) for s in (0.5 + ERROR, 0.5 - ERROR)],
        )
    for r, ppm in ((0.9, 1), (0.95, 1.5), (0.95, 2), (0.95, 3), (0.98, 2.5)):
        f = ppm * 1e-6
        print(
            "Plan, random and arbitrary order lower bounds, 0/1 misses and 0/1 false alarms",
            r,
            ppm,
            chance(9, r, f) - ERROR,
            order_free(9, r, f) - ERROR,
            [controls(1 - r, j) for j in (0, 1)],
            [controls(f, j) for j in (0, 1)],
        )
    print(
        "100 models at .95, 2 ppm",
        controls(0.05, alpha=ALPHA / 100),
        controls(2e-6, alpha=ALPHA / 100),
    )


if __name__ == "__main__":
    main()
