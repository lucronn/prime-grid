"""Exact orbit distributions, independent CRT checks and selection controls."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, prod
from random import Random

import numpy as np

from binary_rank import timed
from character import jacobi
from conic_orbit_bounds import orbit_rows
from dyadic import prove
from dyadic_check import replay
from overlap_check import factor
from structure import primes_through


M = 8
ROWS = list(orbit_rows(M))
SEED = 20261216


def trajectory(n, t):
    r, s = t, 1
    for _ in range(M):
        yield r, s
        r, s = (3*r+s) % n, 3*(r+s) % n


def literal(n, t):
    return tuple(jacobi(r*s, n) for r, s in trajectory(n, t))


def local_distribution(p, e):
    """Closed forms and Euler's criterion on a single field, with exact lifts."""
    result = Counter()
    for t in range(p):
        word = []
        for a, b in ROWS:
            x = (a*t+b)*(3*b*t+a)
            symbol = pow(x, (p-1)//2, p)
            word.append((-1 if symbol == p-1 else symbol)**e)
        result[tuple(word)] += p**(e-1)
    return result


def join(first, second):
    result = Counter()
    for x, a in first.items():
        for y, b in second.items():
            result[tuple(s*t for s, t in zip(x, y))] += a*b
    return result


def moments(histogram):
    """Unnormalized conditional moments. The first component counts valid seeds."""
    table = np.zeros(1 << M, dtype=np.int64)
    for word, count in histogram.items():
        if 0 not in word:
            mask = sum((s < 0) << j for j, s in enumerate(word))
            table[mask] += count
    for j in range(M):
        half = 1 << j
        pairs = table.reshape(-1, 2*half)
        x = pairs[:, :half].copy()
        y = pairs[:, half:]
        pairs[:, :half] = x+y
        pairs[:, half:] = x-y
    return table


def geometry():
    primes = primes_through(255)
    counts = Counter()
    for n in range(5, 256):
        if gcd(n, 6) != 1:
            continue
        parts = factor(n, primes)
        exact = Counter()
        for t in range(n):
            path = list(trajectory(n, t))
            signs = literal(n, t)
            exact[signs] += 1
            for i, j in combinations(range(M), 2):
                r, s = path[i]
                u, v = path[j]
                b = ROWS[j-i][1]*6**((j-i)//2)
                assert (r*v-s*u-6**i*b*(3*t*t-1)) % n == 0
                counts["brackets"] += 1
            if 0 in signs:
                counts["zeros"] += 1
                continue
            inverse = pow(3*t, -1, n)
            assert literal(n, inverse) == tuple(jacobi(3, n)*y for y in signs)
            r, s = path[-1]
            reverse = -r*pow(s, -1, n) % n
            assert literal(n, reverse) == tuple(jacobi(-1, n)*y for y in reversed(signs))
            counts["nonzeros"] += 1

        joint = Counter({(1,)*M: 1})
        predicted = np.ones(1 << M, dtype=np.int64)
        for p, e in parts:
            local = local_distribution(p, e)
            joint = join(joint, local)
            predicted *= moments(local)
            rows = [row for a, b in ROWS for row in ((a, b), (3*b, a))]
            collision = any((a*d-b*c) % p == 0
                            for (a, b), (c, d) in combinations(rows, 2))
            assert collision == any(a*b % p == 0 for a, b in ROWS[1:])
            counts["colliding components"] += collision
            if not collision and e == 1:
                numerators = moments(local)
                assert numerators[0] == p+1-2*M
                for mask, value in enumerate(numerators[1:], 1):
                    weight = mask.bit_count()
                    excess = max(0, abs(int(value))-2*(M-weight))
                    assert excess**2 <= (2*weight-2)**2*p
                    counts["Weil checks"] += 1
        assert joint == exact
        actual = moments(exact)
        assert np.array_equal(actual, predicted)
        if jacobi(3, n) == -1:
            assert all(x == 0 for mask, x in enumerate(actual) if mask.bit_count() % 2)
        counts["moment comparisons"] += len(actual)
        counts["empty domains"] += int(actual[0] == 0)
        counts["rings"] += 1
        counts["seeds"] += n
    print("independent CRT", dict(counts))


def distributions(n, parts):
    """All seeds by field square tables. Distinguish proper gcd from a zero mod n."""
    values = np.arange(n, dtype=np.int64)
    symbols = np.ones(n, dtype=np.int8)
    for p, e in parts:
        table = np.full(p, -1 if e % 2 else 1, dtype=np.int8)
        squares = np.arange(1, p, dtype=np.int64)
        table[squares*squares % p] = 1
        table[0] = 0
        symbols *= table[values % p]
    literal_counts = Counter()
    with_gcd = Counter()
    for start in range(0, n, 8192):
        r = values[start:start+8192]
        s = np.ones_like(r)
        codes = np.zeros(len(r), dtype=np.int32)
        hit = np.zeros(len(r), dtype=bool)
        for j in range(M):
            left, right = symbols[r], symbols[s]
            hit |= ((left == 0) & (r != 0)) | ((right == 0) & (s != 0))
            # Ternary digits 0, 1, 2 encode -1, 0, +1.
            codes = 3*codes+1+left*right
            r, s = (3*r+s) % n, 3*(r+s) % n
        for results, data in ((literal_counts, codes), (with_gcd, codes[~hit])):
            frequencies = np.bincount(data)
            results.update({int(i): int(frequencies[i]) for i in np.flatnonzero(frequencies)})
        with_gcd[-1] += int(hit.sum())
    assert sum(literal_counts.values()) == sum(with_gcd.values()) == n
    return literal_counts, with_gcd


def code(word):
    return sum((1+s)*3**j for j, s in enumerate(reversed(word)))


def has_zero(key):
    return any(key//3**j % 3 == 1 for j in range(M))


def optimal(primes, composites, prevalence):
    """Neyman-Pearson rule at exactly 75% recall, randomizing on the boundary."""
    assert sum(primes.values()) == sum(composites.values()) == 1
    order = sorted((x for x in primes if primes[x]), key=lambda x: composites[x]/primes[x])
    recall = Q(3, 4)
    remaining = recall
    cost = Q(0)
    for x in order:
        share = min(primes[x], remaining)
        cost += composites[x]*share/primes[x]
        remaining -= share
        if not remaining:
            break
    assert remaining == 0
    lift = recall/(prevalence*recall+(1-prevalence)*cost)
    return float(cost), float(lift)


def exact_comparison(pool, parts, positive, costs):
    modes = ("signs", "proper gcd", "perfect zeros", "random gcd")
    laws = {name: [Counter(), Counter()] for name in modes}
    zero = [Q(0), Q(0)]
    with timed(costs, "all seed laws"):
        for n in pool:
            is_composite = int(n not in positive)
            size = len(pool)-len(positive) if is_composite else len(positive)
            hist, proper = distributions(n, parts[n])
            if n < 1000:
                assert hist == Counter(code(literal(n, t)) for t in range(n))
            perfect = Counter()
            for key, count in hist.items():
                if has_zero(key):
                    perfect[-1-is_composite] += count
                    zero[is_composite] += Q(count, n*size)
                else:
                    perfect[key] += count
            for name, distribution in zip(modes, (hist, proper, perfect)):
                for key, count in distribution.items():
                    laws[name][is_composite][key] += Q(count, n*size)
            phi = prod((p-1)*p**(e-1) for p, e in parts[n])
            clear = Q(phi+1, n)**(2*M-1)
            laws["random gcd"][is_composite][0] += clear/size
            laws["random gcd"][is_composite][1] += (1-clear)/size
    print("all seeds, zero rates prime/composite", sum(pool), *map(float, zero))
    print("proper orbit and independent gcd rejection rates",
          float(laws["proper gcd"][1][-1]), float(laws["random gcd"][1][1]))
    with timed(costs, "oracle sorting"):
        for name in modes:
            result = optimal(*laws[name], Q(len(positive), len(pool)))
            print(name, "FPR, lift at .75", *result)


def orbit_clear(n, rng, length):
    r, s = rng.randrange(n), 1
    for _ in range(length):
        if jacobi(r*s, n) == 0 and (1 < gcd(r, n) < n or 1 < gcd(s, n) < n):
            return False
        r, s = (3*r+s) % n, 3*(r+s) % n
    return True


def compare():
    costs = Counter()
    with timed(costs, "common"):
        candidates = {}
        base = primes_through(64)
        for n in range(7, 12, 2):
            for k in range(1, 65, 3):
                candidates.setdefault((k << n)-1, (n, k))
        pool = [v for v in candidates if all(v % p for p in base)]
    with timed(costs, "labels"):
        trial = primes_through(isqrt(max(pool)))
        parts = {v: factor(v, trial) for v in pool}
        positive = [v for v in pool if parts[v] == [(v, 1)]]
    print("grid, pool, primes", len(candidates), len(pool), len(positive))
    exact_comparison(pool, parts, positive, costs)
    kept = {"uniform": pool}
    with timed(costs, "TF997"):
        extra = [p for p in primes_through(997) if p > 64]
        kept["TF997"] = [v for v in pool if all(v == p or v % p for p in extra)]
    for length in (8, 24):
        name = f"orbit {length}"
        with timed(costs, name):
            rng = Random(SEED)
            kept[name] = [n for n in pool if orbit_clear(n, rng, length)]
        name = f"random gcd {2*length-1}"
        with timed(costs, name):
            rng = Random(SEED)
            kept[name] = [n for n in pool if all(gcd(rng.randrange(n), n) in (1, n)
                                                for _ in range(2*length-1))]
    for name, selected in kept.items():
        screen = costs[name]+costs["common"]
        with timed(costs, name):
            hits = [v for v in selected if prove(*candidates[v])]
            assert all(replay(*candidates[v]) for v in hits)
        assert hits == positive
        print(name, "tests, hits, screen s, total s", len(selected), len(hits),
              screen, costs[name]+costs["common"])
    print("phase seconds", dict(costs))


if __name__ == "__main__":
    geometry()
    compare()

