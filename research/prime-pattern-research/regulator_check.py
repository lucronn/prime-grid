"""Small independent class counts, Euler factors and character-moment controls."""

from collections import Counter
from itertools import combinations_with_replacement
from math import comb, factorial, gcd, isqrt, log, log1p, prod, sqrt
from random import Random

import numpy as np

from binary_rank import label, timed
from character import jacobi
from overlap_check import factor
from structure import primes_through


def pell_period(n):
    """Primitive regular period of sqrt(n), ending in twice the integer part."""
    root = isqrt(n)
    p, q = root, n - root*root
    x0, x = 1, root
    y0, y = 0, 1
    digits = []
    while True:
        digit = (root+p)//q
        digits.append(digit)
        if q == 1:
            break
        p = digit*q-p
        q = (n-p*p)//q
        x0, x = x, digit*x+x0
        y0, y = y, digit*y+y0
    negative = len(digits) % 2
    assert digits[-1] == 2*root and x*x-n*y*y == 1-2*negative
    regulator = (1+negative)*(log(x)+log1p((y/x)*sqrt(n)))
    return regulator, digits


def log_period(n):
    """Accumulate the log distance along the period using small integers."""
    root = isqrt(n)
    real_root = sqrt(n)
    p, q = root, n - root*root
    length = 0
    distance = 0
    while True:
        length += 1
        distance += log((real_root+p)/q)
        if q == 1:
            return distance*(1+length % 2), length
        p = ((root+p)//q)*q-p
        q = (n-p*p)//q


def reduced_cycles(n, regulator, negative):
    """Enumerate forms of discriminant n, independently of the Pell period."""
    root = isqrt(n)
    successor = {}
    for p in range(1, root+1, 2):
        for q in range(root-p+1+(root-p+1) % 2, root+p+1, 2):
            c, remainder = divmod(p*p-n, 2*q)
            if remainder or gcd(q//2, p, c) != 1:
                continue
            new_p = ((root+p)//q)*q-p
            successor[p, q] = new_p, (n-new_p*new_p)//q
    assert set(successor.values()) == successor.keys()
    assert (root - (root+1) % 2, 2) in successor
    unseen = set(successor)
    narrow = 0
    while unseen:
        start = current = next(iter(unseen))
        distance = 0
        steps = 0
        while current in unseen:
            unseen.remove(current)
            for _ in range(2):
                p, q = current
                distance += log((p+sqrt(n))/q)
                current = successor[current]
                steps += 1
        assert current == start and abs(distance-regulator) < 1e-9
        middle = start
        for _ in range(steps//2):
            middle = successor[middle]
        assert (middle == start) == bool(negative)
        narrow += 1
    return narrow, len(successor)


def log_sine(parts):
    """Use a residue bitmap for the primitive character and correct the conductor."""
    primitive = [p for p, e in parts if e % 2]
    d = prod(primitive)
    assert d > 1 and d % 8 == 1
    a = np.arange(1, (d+1)//2)
    values = np.ones_like(a, dtype=np.int8)
    for p in primitive:
        signs = -np.ones(p, dtype=np.int8)
        signs[0] = 0
        signs[np.arange(1, (p+1)//2)**2 % p] = 1
        values *= signs[a % p]
    result = -2*np.sum(values * np.log(2*np.sin(np.pi*a/d))) / sqrt(d)
    return float(result) * prod(1-jacobi(p, d)/p for p, e in parts if e >= 2)


def strike_data(first, step, primes):
    return [(p, -first*pow(step, -1, p) % p, jacobi(step, p)) for p in primes if p > 2]


def euler(index, offsets):
    return 2 * prod(p/(p-orientation*jacobi(index-offset, p))
                    for p, offset, orientation in offsets)


def verify(n, m, index, offsets, primes, estimate, period, parts, counts):
    regulator, digits = period
    replay, period_length = log_period(n)
    assert abs(replay-regulator) < 1e-9 and period_length == len(digits)
    narrow, states = reduced_cycles(n, regulator, len(digits) % 2)
    actual = log_sine(parts)
    assert abs(narrow*regulator - sqrt(n)*actual) < 1e-8
    assert narrow % 2 == (len(parts) == 1)
    assert narrow % 2**(len(parts)-1) == 0
    for p, offset, orientation in offsets:
        residue = pow(n, (p-1)//2, p)
        assert orientation*jacobi(index-offset, p) == (residue if residue < 2 else -1)
    assert abs(estimate - prod(p/(p-jacobi(p, n)) for p in primes)) < 1e-11
    length = 4*m+10
    repeat = digits * (2 + length//len(digits))
    words = {tuple(repeat[i:i+length]) for i in range(len(digits))}
    assert len(words) == len(digits)
    counts["inputs"] += 1
    counts["nonmaximal"] += any(e > 1 for _, e in parts)
    counts["forms"] += states
    counts["words"] += len(words)
    counts["offsets"] += len(offsets)
    counts["miss_15pct"] += abs(actual/estimate - 1) >= .15
    counts["score_mismatch"] += (sqrt(n)*estimate/regulator < sqrt(2)) != (narrow == 1)
    return narrow, abs(actual/estimate - 1)


def population():
    counts, cost, statistics = Counter(), Counter(), Counter()
    with timed(cost, "common"):
        trial = primes_through(17)
    with timed(cost, "extension"):
        deeper = [p for p in primes_through(97) if p > 17]
    with timed(cost, "Euler"):
        primes = primes_through(4096)
    for m in range(5, 9):
        with timed(cost, "common"):
            step = 2**(m+1)
            first = 2**(2*m-1) + 2**m + 1
            raw = [first + step*j for j in range(2**(m-2))]
            pool = [n for n in raw if all(n % p for p in trial)]
        with timed(cost, "extension"):
            extended = [n for n in pool if all(n % p for p in deeper)]
        with timed(cost, "Euler"):
            offsets = strike_data(first, step, primes)
            estimates = {n: euler((n-first)//step, offsets) for n in pool}
        with timed(cost, "regulator"):
            periods = {n: pell_period(n) for n in pool}
            selected = [n for n in pool if sqrt(n)*estimates[n]/periods[n][0] < sqrt(2)]
        with timed(cost, "short Euler"):
            short_offsets = strike_data(first, step, trial)
            short_estimates = {n: euler((n-first)//step, short_offsets) for n in pool}
            short = [n for n in pool if sqrt(n)*short_estimates[n]/periods[n][0] < sqrt(2)]
        with timed(cost, "controls"):
            parts = {n: factor(n, primes) for n in raw}
            positives = {n for n in raw if parts[n] == [(n, 1)]}
            for i, n in enumerate(raw):
                if n not in estimates:
                    estimates[n] = euler(i, offsets)
                    periods[n] = pell_period(n)
                h, error = verify(n, m, i, offsets, primes, estimates[n], periods[n],
                                  parts[n], counts)
                assert (h % 2 == 1) == (n in positives)
                counts["max_error"] = max(counts["max_error"], float(error))
                counts["class_one"] += h == 1
                if n in short_estimates:
                    counts["short_score_mismatch"] += (n in short) != (h == 1)
                    ratio = h*periods[n][0] / (sqrt(n)*short_estimates[n])
                    counts["short_miss_15pct"] += abs(ratio-1) >= .15
        for name, inputs in (("uniform", pool), ("extension", extended),
                             ("score", selected), ("short", short)):
            with timed(cost, name + " tests"):
                evidence = label(inputs, 1, m, Counter())
            hits = {n for n, witness in zip(inputs, evidence) if witness < 0}
            assert hits == positives.intersection(inputs)
            statistics[name, "selected"] += len(inputs)
            statistics[name, "prime"] += len(hits)
        print("m, raw, TF17, prime, score, score prime, TF97", m, len(raw), len(pool),
              len(positives), len(selected), len(positives.intersection(selected)), len(extended))
    print("identity checks", dict(counts))
    for name, phases in (("uniform", []), ("extension", ["extension"]),
                         ("score", ["Euler", "regulator"]),
                         ("short", ["short Euler", "regulator"])):
        elapsed = cost["common"] + cost[name+" tests"] + sum(cost[t] for t in phases)
        print(name, "selected, primes, seconds through replay", statistics[name, "selected"],
              statistics[name, "prime"], round(elapsed, 7))
    print("phase seconds", {key: round(value, 7) for key, value in cost.items()})


def matched_sieve():
    m = 15
    cost = Counter()
    with timed(cost, "common"):
        first = 2**(2*m-1) + 2**m + 1
        step = 2**(m+1)
        indices = Random(20261216).sample(range(2**(m-2)), 512)
        raw = [first+i*step for i in indices]
        primes = primes_through(4096)
        pool = [n for n in raw if all(n % p for p in primes)]
    with timed(cost, "extension"):
        more = [p for p in primes_through(8192) if p > 4096]
        extended = [n for n in pool if all(n % p for p in more)]
    with timed(cost, "score"):
        offsets = strike_data(first, step, primes)
        estimates = {n: euler((n-first)//step, offsets) for n in pool}
        periods = {n: log_period(n) for n in pool}
        selected = [n for n in pool if sqrt(n)*estimates[n]/periods[n][0] < sqrt(2)]
    with timed(cost, "trial labels"):
        divisors = primes_through(2**m)
        positives = {n for n in raw if factor(n, divisors) == [(n, 1)]}
        assert positives.issubset(extended)
    for name, inputs in (("uniform", pool), ("extension", extended), ("score", selected)):
        with timed(cost, name+" tests"):
            evidence = label(inputs, 1, m, Counter())
        hits = {n for n, witness in zip(inputs, evidence) if witness < 0}
        assert hits == positives.intersection(inputs)
        elapsed = cost["common"] + cost[name] + cost[name+" tests"]
        print("matched", name, "selected, primes, seconds", len(inputs), len(hits),
              round(elapsed, 7))
    print("matched period digits, longest", sum(t for _, t in periods.values()),
          max(t for _, t in periods.values()))


def shift_controls():
    counts = Counter()
    for n in (17, 33, 105, 425, 561, 833):
        parts = factor(n, primes_through(32))
        values = [jacobi(i, n) for i in range(n)]
        b = 6
        direct = sum(sum(values[(r+j) % n] for j in range(1, b+1))**4 for r in range(n))
        expanded = 0
        for shifts in combinations_with_replacement(range(1, b+1), 4):
            multiplicities = Counter(shifts)
            weight = 24//prod(factorial(v) for v in multiplicities.values())
            term = sum(prod(values[(r+j) % n] for j in shifts) for r in range(n))
            expanded += weight*term
            if 1 not in multiplicities.values():
                continue
            i = next(j for j in shifts if multiplicities[j] == 1)
            differences = prod(j-i for j in shifts if j != i)
            local = prod(p**e if e % 2 == 0 or differences % p == 0
                         else p**(e-1)*(2*sqrt(p)+1) for p, e in parts)
            assert abs(term) <= local
            counts["singleton terms"] += weight
        assert expanded == direct
        unpaired = prod((p**(e//2))*sqrt(p**e) * (2+1/sqrt(p))*(1+1/sqrt(p))**3
                        for p, e in parts)
        assert direct <= 3*b*b*n + 4*b**4*unpaired
        for a in (1, 2, 4, 8):
            length = (n-1)//a
            inverses = [pow(j, -1, n) for j in range(1, a+1) if gcd(j, n) == 1]
            nu = Counter(i*t % n for t in inverses for i in range(1, length+1))
            assert sum(v*v for v in nu.values()) <= 2*a*length*(1+log(a))
            counts["multiplicities"] += 1
    print("shift controls", dict(counts))


def prime_moments():
    primes = (3, 5, 7, 11)
    step = 128
    period = prod(primes)
    weights = [period//p for p in primes]
    values = [sum(w*jacobi(1+step*j, p) for p, w in zip(primes, weights))
              for j in range(period)]
    for h in range(1, 6):
        exact = sum(v**(2*h) for v in values)
        pairs = prod(range(1, 2*h, 2))
        assert exact <= period * pairs * sum(w*w for w in weights)**h
        # Direct independent local model includes the zeros at the strike offsets.
        moments = [1] + [0]*h
        for p, w in zip(primes, weights):
            local = [p] + [(p-1)*w**(2*i) for i in range(1, h+1)]
            moments = [sum(comb(2*j, 2*i)*moments[i]*local[j-i] for i in range(j+1))
                       for j in range(h+1)]
        assert moments[h] == exact
    print("full-period Euler moments", 5)


if __name__ == "__main__":
    population()
    matched_sieve()
    shift_controls()
    prime_moments()
