"""Classify rational endpoint rotations and verify one physical obstruction."""

from collections import Counter, defaultdict
from itertools import combinations
from math import gcd, isqrt


def label(x, d):
    return d, min(x % d, -x % d)


def rotation(x, a, b):
    n = x * x + 1
    u, v = a + b * x, b - a * x
    g = gcd(n, gcd(u, v))
    result = n // g, abs(u // g), abs(v // g)
    d, real, imag = result
    assert real * real + imag * imag == d * d
    assert real % 2 == 1 and imag % 2 == 0
    return result


def points(x):
    n = 1 + x * x
    divisors = [d for d in range(1, x + 1) if n % d == 0]
    seen = {}
    for a in range(1, x + 1, 2):
        b = isqrt(n - a * a)
        if a * a + b * b != n:
            continue
        small, large = sorted((rotation(x, a, b), rotation(x, a, -b)))
        d = small[0]
        assert d not in seen and d * large[0] == n
        seen[d] = small, large
    assert sorted(seen) == divisors
    return seen


def odd_keys(items):
    return {key for key, count in Counter(items).items() if count % 2}


def small_board(s, j, upper):
    xs = [d**j << s for d in range(1, upper + 1, 2)]
    threshold = 1 << (upper**j).bit_length()
    assert min(xs)**2 + 1 > threshold**4
    data = {x: points(x) for x in xs}
    checks = 0
    for x, y in combinations(xs, 2):
        for d, pair in data[x].items():
            for e, other in data[y].items():
                common = set(pair) & set(other)
                assert bool(common) == (label(x, d) == label(y, e))
                if common:
                    assert common == {pair[0]} and d < threshold
                checks += 1
    subsets = 0
    for mask in range(1 << len(xs)):
        active = [x for i, x in enumerate(xs) if mask >> i & 1]
        interior = [pair[0] for x in active for d, pair in data[x].items() if d > 1]
        largest = [(x, max(data[x])) for x in active if len(data[x]) > 1]
        packets = [label(x, m) for x, m in largest]
        predicted = all(m < threshold for x, m in largest) and not odd_keys(packets)
        assert predicted == (not odd_keys(interior))
        for x, m in largest:
            if m < threshold:
                p = (1 + x * x) // m
                assert p > x and all(p % i for i in range(2, isqrt(p) + 1))
                assert set(data[x]) == {d for d in range(1, m + 1) if m % d == 0}
        subsets += 1
    print("board, points, pair comparisons, subsets:",
          (s, j), sum(map(len, data.values())), checks, subsets)


def controls():
    data = {x: points(x) for x in (8, 12, 18, 122, 138, 148)}
    assert data[8][5][0] == data[12][5][0] and 8 % 5 != 12 % 5
    assert data[122][65][0] == data[138][65][0] != data[148][65][0]
    assert data[18][5][1] == data[148][65][0]
    print("global sign, mixed signs and heavy denominator controls passed")


def local_involution():
    tests = endpoints = nontrivial_squares = 0
    for x in range(2, 257, 2):
        n = 1 + x * x
        divisors = {d for d in range(1, x + 1) if n % d == 0}
        for q in divisors | {n // d for d in divisors}:
            if q <= 1 or n % (q * q) == 0 or any(q % p == 0 for p in range(2, isqrt(q) + 1)):
                continue
            m = n // q
            mates = {}
            for d in divisors:
                e = d // q if d % q == 0 else q * d
                mates[d] = min(e, n // e)
            assert all(mates[mates[d]] == d for d in divisors)
            square = isqrt(m)**2 == m
            assert sum(mates[d] == d for d in divisors) == int(square)
            tests += 1
            endpoints += mates[1] != 1
            nontrivial_squares += square and m > 1
    assert endpoints and nontrivial_squares
    print("simple strikes, endpoint pairs, nontrivial squares:", tests, endpoints, nontrivial_squares)


def explicit_rotation(q, b):
    r = pow(b, 1 << 21, q)
    previous, a = q, min(r, q - r)
    while a * a > q:
        previous, a = a, previous % a
    c = isqrt(q - a * a)
    if a % 2 == 0:
        a, c = c, a
    if (a + r * c) % q:
        c = -c
    assert a * a + c * c == q and (a + r * c) % q == 0
    u, v = a * a - c * c, -2 * a * c
    assert u * u + v * v == q * q and gcd(u, v) == 1
    assert (u - r * v) % q == (v + r * u) % q == 0
    assert q % 3 == 1 and b % 3
    print("X residue, Gaussian coordinates, rotation numerators:", r, a, c, u, v)


def physical_axes():
    primes = bytearray(b"\x01") * 444558
    for p in range(2, isqrt(len(primes)) + 1):
        if primes[p]:
            size = len(range(p * p, len(primes), p))
            primes[p * p::p] = bytes(size)
    left = [x for x in range(409237, len(primes)) if primes[x]]
    right = [y for y in range(96509, 104804) if gcd(y, 6) == 1]
    assert len(left) == len(right) == 2766
    return left, right


def certified():
    for t in range(1 << 22, 1 << 23):
        q = 1 + (t << 23)
        if any(q % p == 0 for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)):
            continue
        for base in range(2, 21):
            if pow(base, (q - 1) // 2, q) == q - 1:
                yield q, base
                break


def physical():
    left, right = physical_axes()
    length = 1 << 22
    attempted = []
    for q, base in certified():
        buckets = defaultdict(list)
        for y in right:
            buckets[pow(y, length, q)].append(y)
        hits = []
        for x in left:
            key = -pow(pow(x << 44, length, q), -1, q) % q
            hits.extend((x, y) for y in buckets.get(key, ()))
        attempted.append(len(hits))
        if len(hits) == 1:
            x, y = hits[0]
            b = x * y << 44
            lift = pow(b, length, q * q) + 1
            if lift % (q * q) and all(pow(b, length, m) != m - 1
                                      for m in (1 + (i << 23) for i in range(1, 512))):
                assert lift % q == 0
                first = sorted(pow(x, length, q) for x in left)
                second = sorted(-pow(y << 44, q - 1 - length, q) % q for y in right)
                counts = Counter(second)
                assert sum(counts.get(a, 0) for a in first) == 1
                print("counts:", attempted)
                print("q, witness base, x, y, D, lift quotient:", q, base, x, y, x * y, lift // q)
                explicit_rotation(q, b)
                return
        if len(attempted) == 24:
            break
    raise AssertionError(attempted)


if __name__ == "__main__":
    small_board(9, 1, 15)
    small_board(12, 2, 7)
    controls()
    local_involution()
    physical()
