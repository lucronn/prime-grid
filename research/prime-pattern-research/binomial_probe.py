"""Exact signed coefficients and comparisons on the reused TF64 mask."""

from collections import Counter
from math import comb, gcd, isqrt
from random import Random

from binary_rank import timed
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


def exact(top, r):
    value = comb(top-1, r)
    return -value if r % 2 else value


def coefficient(n, t, r):
    """Keep only nonunit fractions, then clear common integer factors."""
    if t < 1 or not 0 <= r < n:
        raise ValueError("Expected positive multiplier and index below the modulus")
    numerator = denominator = 1
    for j in range(1, r+1):
        if gcd(n, j) > 1:
            numerator *= j-t*n
            denominator *= j
    cancel = gcd(numerator, denominator)
    return (numerator//cancel)*pow(denominator//cancel, -1, n) % n


def local_coefficient(n, t, r, parts):
    """Independent diagnostic using known prime powers and CRT."""
    total = 0
    for p, e in parts:
        power = p**e
        other = n//power
        reduced = exact(t*(n//p), r//p) % power
        total += reduced*other*pow(other, -1, power)
    return total % n


def compare():
    costs = Counter()
    with timed(costs, "shared"):
        candidates = {}
        base = primes_through(64)
        for n in range(7, 24, 2):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        pool = [v for v in candidates if all(v % p for p in base)]
    with timed(costs, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        deeper = [v for v in pool if all(v == p or v % p for p in extra)]
    with timed(costs, "draw"):
        rng = Random(20261216)
        words = [rng.getrandbits(17) for _ in range(5)]
        multiplier = rng.randint(1, 1 << 16)
        indices = {}
        for v in pool:
            bits = v.bit_length()
            shift = 17-min(bits-1, (bits+1)//2+2)
            indices[v] = [word >> shift for word in words]
    with timed(costs, "labels"):
        primes = primes_through(isqrt(max(pool)))
        parts = {v: factor(v, primes) for v in pool}
        positive = [v for v in pool if parts[v] == [(v, 1)]]
    print("grid, TF64, positive, draw, multiplier",
          len(candidates), len(pool), len(positive), words, multiplier)
    lengths = Counter()
    kept = {"uniform": pool, "TF997": deeper}
    for name, tests in (("four", [(1, i) for i in range(4)]),
                        ("one", [(multiplier, 4)])):
        selected = []
        trace = []
        with timed(costs, name):
            for n in pool:
                for t, i in tests:
                    r = indices[n][i]
                    value = coefficient(n, t, r)
                    trace.append((n, t, r, value))
                    lengths[name+" work"] += r
                    if value != 1:
                        break
                else:
                    selected.append(n)
        with timed(costs, "CRT replay"):
            for n, t, r, value in trace:
                assert value == local_coefficient(n, t, r, parts[n])
        print(name, "calls, visited denominators, false passes",
              len(trace), lengths[name+" work"], sorted(set(selected)-set(positive)))
        kept[name] = selected
        tag = name+" prefix gcd"
        with timed(costs, tag):
            kept[tag] = []
            for n in pool:
                # All the covered factorials are units iff the longest is.
                end = max(indices[n][i] for _, i in tests)
                if all(gcd(j, n) == 1 for j in range(1, end+1)):
                    kept[tag].append(n)
        assert set(kept[tag]) <= set(selected)
    for name, selected in kept.items():
        with timed(costs, name):
            passed = [v for v in selected if prove(*candidates[v])]
            assert all(replay(*candidates[v]) for v in passed)
        assert passed == positive
        seconds = costs["shared"]+costs[name]
        if name not in ("uniform", "TF997"):
            seconds += costs["draw"]
        print(name, "tested, primes, lift, seconds", len(selected), len(passed),
              len(pool)/len(selected), seconds)
    with timed(costs, "short direct"):
        checks = {(n, t, min(r, 512)): exact(t*n, min(r, 512)) % n
                  for n in pool for t, r in ((1, indices[n][0]), (multiplier, indices[n][4]))}
    with timed(costs, "short scan"):
        for (n, t, r), value in checks.items():
            assert coefficient(n, t, r) == value
    print("short comparisons", len(checks), "phase seconds", dict(costs))


if __name__ == "__main__":
    compare()
