"""Exact high/low completion on Gaussian norms with small-prime witnesses."""

from collections import Counter, defaultdict
from cmath import exp
from functools import lru_cache
from itertools import product
from math import isqrt, log, pi, sqrt
from random import Random
from time import process_time

from flint import ctx, fmpz

from quadratic_line_radius_rotation import reference
from quadratic_line_radius_strip_difference import signed


@lru_cache(None)
def shifts(X, p):
    axis = (X-1)**2 % p
    support = {(axis-X*w*w) % p for w in range(p)}
    assert 0 not in support
    directions = {axis}
    directions.update(d for d in support if d < p-d and p-d in support
                      and axis not in (d, p-d))
    C = set(range((p-1)//2))
    E = {2*t for t in C}
    choices = {}
    for w in range(p*p):
        n = ((X-1)**2-X*w*w) % (p*p)
        if n in choices:
            continue
        if n % p in directions:
            d = n % p
            a = (n-d)//p
            c = next(i for i in sorted(C) if (i+a) % p in E)
            choices[n] = (d, 0, p*c)
        elif -n % p in directions:
            d = -n % p
            b = (n+d)//p
            e = next(i for i in range(p) if i not in E and (i+b) % p not in C)
            choices[n] = (d, 1, d+p*e)
        else:
            choices[n] = (0, 0, 0)
    return choices


def local(X, p, N, V, naive=False):
    d, bit, delta = shifts(X, p)[N % (p*p)]
    if not d:
        return (0, 0), 0
    return (d, (V-delta) % (p if naive else p*p)), bit


def classes(X, p):
    keys = defaultdict(lambda: [set(), set()])
    weights = Counter()
    for w in range(p*p):
        n = ((X-1)**2-X*w*w) % (p*p)
        d, bit, _ = shifts(X, p)[n]
        weights[d, bit] += 1
        for v in range(p*p):
            key, s = local(X, p, n, v)
            keys[key][s].add((n, v))
    checks = 0
    for first, second in keys.values():
        for (n, v), (m, w) in product(first, second):
            assert (n+v-w) % p == (m+w-v) % p == 0
            assert (n+v-w) % (p*p) and (m+w-v) % (p*p)
            checks += 1
    print("Prime, keys, weights, local checks", p, len(keys), dict(weights), checks)


def fourier():
    count = 0
    for m in (2, 4, 8, 16, 32):
        for d in (1, 3, 11, 1089):
            for h in range(1, m, 2):
                total = 0j
                for i in range(2*m):
                    j = 1+d*i
                    total += exp(2j*pi*(h*(j*(j+1)//2) % m)/m)
                    assert abs(total) <= 4*sqrt(m*(1+log(2*m)))
                    count += 1
                assert abs(total) < 1e-10
    print("Complete and truncated tests", count)


def rectangles(X, taps, primes, naive=False):
    buckets = defaultdict(lambda: defaultdict(list))
    for row, col, V, N in taps:
        key, bits = zip(*(local(X, p, N, V, naive) for p in primes))
        buckets[key][bits].append((row, col))
    for cells in buckets.values():
        for index in range(max(map(len, cells.values()))):
            yield [items[index] for items in cells.values() if index < len(items)]


def run(a, ys, rng):
    X = 1 << a
    period = 1 << ((a-3)//2)
    J = X//8-1
    if ys is None:
        bound = isqrt(X-2)
        Q = next(n for n in range(bound+1, bound+1000) if fmpz(n).is_prime())
        step = rng.randrange(Q)
        starts = [rng.randrange(Q) for _ in range(2)]
        ys = [signed(start+step*i, Q) for start in starts for i in range(16384)]
    start = process_time()
    taps = []
    for y in ys:
        T = (y*y-1)//8
        if T <= J:
            row, col = divmod(T, period)
            taps.append((row, col, 8*X*period*row, (X-1)**2-X*y*y))
    setup = process_time()-start
    if a < 20:
        gaussian = reference(X, 16)
        other = reference(X, 8)
        assert all(gaussian[J-r*period-c] == other[J-r*period-c] for r, c, _, _ in taps)
    for primes, naive in [((3,), False), ((3, 11), False), ((3,), True)]:
        start = process_time()
        groups = list(rectangles(X, taps, primes, naive))
        seconds = process_time()-start
        sizes = Counter(map(len, groups))
        assert sum(map(len, groups)) == len(taps)
        stats = Counter()
        for group in groups:
            for i, (row, _) in enumerate(group):
                for j, (_, col) in enumerate(group):
                    if i == j:
                        continue
                    t = row*period+col
                    N = (X-1)**2-X*(1+8*t)
                    valid = any(N % p == 0 and N % (p*p) for p in primes)
                    stats["crosses"] += 1
                    stats["bad lifts"] += not valid
                    if a < 20:
                        stats["nonzero"] += gaussian[J-t]
        if not naive:
            assert not stats["bad lifts"] and not stats["nonzero"]
        elif a == 19:
            assert stats["bad lifts"] and stats["nonzero"]
        print("a, primes, naive, taps, rectangles, sizes, crosses, setup/group ms",
              a, primes, naive, len(taps), len(groups), dict(sizes), dict(stats),
              round(1000*setup, 3), round(1000*seconds, 3))


if __name__ == "__main__":
    ctx.threads = 1
    for p in (3, 11):
        classes(pow(2, 166096417, p*p), p)
    fourier()
    for M in (2**20, 2**21, 2**22):
        cap = 16*M/33+4091+sqrt(66*M)
        assert cap < .497*M
        print("Width and upper ratio", M, cap/M)
    rng = Random(3111089)
    for a in (13, 19, 127):
        run(a, range(1, isqrt(2**a-2)+1, 2) if a < 20 else None, rng)
