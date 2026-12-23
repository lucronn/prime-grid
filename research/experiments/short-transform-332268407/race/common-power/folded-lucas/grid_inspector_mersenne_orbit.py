"""Exact Mersenne fixed-point counts from three blocks of the ternary walk."""

import resource
from math import isqrt
from time import process_time


def prefixes(alpha):
    points = [(2, -3, 1)]
    for _ in range(alpha):
        points = [
            (2 * y, 3 * z + e * x, e * x - z) for x, y, z in points for e in (1, -1)
        ]
    return points


def suffixes(beta):
    vectors = [(1, -1, 0), (-1, -1, 0)]
    for _ in range(beta - 1):
        vectors = [
            (e * (v + 3 * w), 2 * u, v - w) for u, v, w in vectors for e in (1, -1)
        ]
    return vectors


def maps(gamma):
    """Compose one dual move at a time on the left."""
    if gamma == 0:
        yield ((1, 0, 0), (0, 1, 0), (0, 0, 1))
        return
    for first, second, third in maps(gamma - 1):
        row1 = tuple(v + 3 * w for v, w in zip(second, third))
        row2 = tuple(2 * u for u in first)
        row3 = tuple(v - w for v, w in zip(second, third))
        yield row1, row2, row3
        yield tuple(-j for j in row1), row2, row3


def split(p):
    assert p % 2 == 1 and p >= 15
    width = p // 2 - 1
    alpha = width // 3
    beta = (width + 1) // 3
    gamma = (width + 2) // 3
    return alpha, beta, gamma


def join(p, check=False):
    alpha, beta, gamma = split(p)
    mod = 1 << (gamma + 1)
    points = prefixes(alpha)
    seeds = suffixes(beta)
    seen = set()
    hits = survivors = 0
    inverses = [pow(i, -1, mod) if i % 2 else 0 for i in range(mod)]
    for (a, b, c), (d, e, f), (g, h, i) in maps(gamma):
        bins = {}
        slope = None
        for x, y, z in seeds:
            u = a * x + b * y + c * z
            v = d * x + e * y + f * z
            w = g * x + h * y + i * z
            key = inverses[w % mod]
            if slope is None:
                slope = (u * key % mod, v * key % mod)
            if check:
                assert w % 4 == 3 and u % 2 == 1 and v % 4 == 2
                assert slope == (u * key % mod, v * key % mod)
                assert u * u + v * v + 3 * w * w == 2 * 4 ** (beta - 1 + gamma)
            bins.setdefault(key, []).append((u, v, 3 * w))
        if check:
            assert slope not in seen
            seen.add(slope)
        r, s = slope
        for x, y, z in points:
            key = (x * r + y * s + 3 * z) % mod
            for u, v, t in bins.get(key, ()):
                exact = x * u + y * v + z * t
                if check:
                    assert exact % mod == 1
                survivors += 1
                hits += exact == 1
    if check:
        assert len(seen) == 1 << gamma
    return survivors, hits


def direct(p):
    m = (1 << p) - 1
    count = 0
    for z in range(1, isqrt(m // 6) + 1, 2):
        d = m - 6 * z * z
        count += isqrt(d) ** 2 == d
    return count


def verify():
    total = 0
    for p in range(15, 38, 2):
        alpha, beta, gamma = split(p)
        mod = 1 << (gamma + 1)
        assert alpha + beta + gamma == p // 2 - 1
        actual = join(p, True)
        xs = [sign * x - y for x, y, _ in prefixes(p // 2 - 2) for sign in (1, -1)]
        assert len(xs) == 1 << (p // 2 - 1)
        expected = (sum(v % mod == 1 for v in xs), xs.count(1))
        assert actual == expected and actual[1] == direct(p)
        total += len(xs)
    print("full pairs independently compared", total)


def verify_large(p, count):
    if p <= 47:
        assert count == direct(p)
        return
    n = (1 << p) - 1
    if p in (53, 59):
        q = {53: 69431, 59: 179951}[p]
        assert all(q % i for i in range(2, isqrt(q) + 1))
        assert n % q == 0 and n % (q * q) != 0 and pow(-6, (q - 1) // 2, q) == q - 1
        assert count == 0
        return
    assert p == 61
    s = 4
    for _ in range(p - 2):
        s = (s * s - 2) % n
    assert s == 0 and count == 1


def scaling():
    for p in (332192831, 332237683, 334424399):
        alpha, beta, gamma = split(p)
        width = alpha + beta + gamma
        power = width - gamma + 2
        assert 3 * power >= p
        # log(2)<7/10 bounds the harmonic sum.
        log_bound = (1 + (7 * power + 9) // 10).bit_length()
        print(
            "p, block bits, suffix bits, probe bits, pair upper exponent",
            p,
            (alpha, beta, gamma),
            beta + gamma,
            alpha + gamma,
            power + 2 + 64 * log_bound,
        )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (5, 6))
    start = process_time()
    verify()
    scaling()
    for p in (37, 41, 43, 47, 53, 59, 61):
        then = process_time()
        surviving, exact = join(p)
        print(
            "p, total, retained, exact, CPU s",
            p,
            1 << (p // 2 - 1),
            surviving,
            exact,
            round(process_time() - then, 5),
        )
        verify_large(p, exact)
    print("total CPU seconds", process_time() - start)
