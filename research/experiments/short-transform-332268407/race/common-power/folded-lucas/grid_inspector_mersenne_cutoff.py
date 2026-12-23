"""Independent parity checks and elementary cutoff certificates for 2^p-1."""

import resource
from collections import Counter
from itertools import product
from math import isqrt
from time import process_time

from flint import fmpz


def depth(a):
    assert a > 1 and a % 8 in (1, 7)
    delta = a - 1 if a % 8 == 1 else a + 1
    return (delta & -delta).bit_length() - 1


def check_pair(p, d, e):
    t = 1 << depth(d)
    j = t.bit_length() - 1
    assert d % 8 == 1 and e % 8 == 7 and d * e + 1 == 1 << p and depth(e) == j
    u, v = (d - 1) // t, (e + 1) // t
    assert u != v and u % 2 == v % 2 == 1 and (u - v) % t == 0
    a, h = min(u, v), abs(u - v) // t
    sign = 1 if u > v else -1
    assert (1 << (p - 2 * j)) == a * a + (t * a - sign) * h
    assert p >= 3 * j and h % 2 == 1
    if p == 3 * j:
        assert (d, e) == (t * t + t + 1, t - 1)
    else:
        k = (a * a - sign * h) // t
        b = 1 << (p - 3 * j)
        assert k % 2 == 1 and a * h + k == b
        if p <= 4 * j:
            z = t // b
            ell = k * (2 + z * h * h) - b
            assert ell * b == k * k - sign * h**3
            assert (ell**2 - sign * h**3 * (2 + z * h * h) ** 2) % b == 0
        assert 15 * j <= 4 * p or (p, j) == (11, 3)
    return j


def mersenne_controls():
    exceptions = []
    cube_cases = []
    total = 0
    for p in range(3, 42, 2):
        n = (1 << p) - 1
        pairs = [(a, n // a) for a in range(3, isqrt(n) + 1, 2) if n % a == 0]
        bins = Counter()
        for pair in pairs:
            d, e = pair if pair[0] % 8 == 1 else reversed(pair)
            j = check_pair(p, d, e)
            bins[j] += 1
            if p == 3 * j:
                cube_cases.append(p)
                assert bins[j] == 1
            elif 15 * j > 4 * p:
                exceptions.append((p, j, d, e))
        prime = bool(fmpz(n).is_prime())
        assert prime == all(count % 2 == 0 for count in bins.values())
        if p == 15:
            assert bins == {3: 2, 5: 1}
        total += len(pairs)
    assert exceptions == [(11, 3, 89, 23)]
    assert cube_cases == list(range(9, 42, 6))
    print(
        "Mersenne inputs, pairs, exceptions, cube equalities",
        20,
        total,
        exceptions,
        cube_cases,
    )


def central_small():
    checks = 0
    for j in range(3, 9):
        t = 1 << j
        for p in range(3, (11 * j - 4) // 2 + 1, 2):
            n = (1 << p) - 1
            cap = isqrt(n // (2 * t - 1))
            for sign in (-1, 1):
                for a in range(1, (cap - sign) // t + 1, 2):
                    s = t * a + sign
                    assert n % (s * s) != 0
                    checks += 1
    assert checks == 882
    print("Small central candidates eliminated", checks)


def odd_controls():
    # Mersenne composites need not exercise the odd-count branch at small p.
    # These explicit products have enough low-bit alignment to check that branch.
    cases = 0
    for a, b, c, d in product(range(5), range(4), range(3), range(3)):
        s = 7**a * 17**b * 31**c * 127 ** (2 * d)
        if s == 1 or depth(s) >= 7:
            continue
        n = 127 * s * s
        j = depth(s)
        assert (n + 1) % (1 << (j + 1)) == 0
        representatives = [
            7**i * 17**k * 31**h * 127**l
            for i, k, h, l in product(
                range(2 * a + 1),
                range(2 * b + 1),
                range(2 * c + 1),
                range(0, 4 * d + 1, 2),
            )
        ]
        assert len(set(representatives)) == len(representatives)
        assert len(representatives) % 2 == 1
        bins = Counter(depth(u) for u in representatives if u != 1)
        assert bins[j] % 2 == 1 and all(bins[k] % 2 == 0 for k in range(3, j))
        for u in representatives:
            partner = s * s // u
            assert partner * u == s * s and (partner == u) == (u == s)
            if u != 1 and depth(u) <= j:
                assert depth(partner) == depth(u) == depth(n // u)
        cases += 1
    print("Odd-count model products", cases)


def constants():
    # Rational comparisons used uniformly for z >= 8 and t >= 512.
    assert 8**3 < 2 * 7**3
    assert 4 * (8 + 1) * 4 < 3 * 8**2 and 4 * 4 < 3 * 27
    t = 512
    # r*s² > (7/4)b*t³*A².
    assert 4 * 15 * 47**2 > 7 * 8 * 48**2
    assert 7 * 9 > 16 * 3 and 7 * 25 > 16 * 3
    # (1/2-1/(t² h))(1-1/t)² > 3/8 already at t=8, h=5.
    assert 8 * (5 * 8**2 - 2) * 7**2 > 3 * 10 * 8**4
    assert (3**6) * t > 8**6
    assert (375 * 4) ** 2 * t > 32768**2
    # Lower factor when |A|<ht/64 and t>=512.
    assert 25 * (31 * 5 * t * t - 32) * (t - 1) ** 2 > 24 * 32 * 5 * t**4
    assert 6 * (4 * 64 * t + 9 * t + 3 * 64) < 25 * 64 * t
    assert 4 * 24**2 * 6**2 * 5 > 25**4
    first = next(i for i in range(332_192_807, 332_192_900) if fmpz(i).is_prime())
    assert first == 332_192_831
    for p in (first, 334_424_399):
        assert fmpz(p).is_prime()
        print("Prize exponent and depths", p, (4 * p - 1) // 15, (2 * p + 3) // 11)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (4, 5))
    start = process_time()
    constants()
    central_small()
    mersenne_controls()
    odd_controls()
    print("CPU seconds", process_time() - start)
