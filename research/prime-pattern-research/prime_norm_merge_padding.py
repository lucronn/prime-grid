"""Test holes inside the requested interval with unrestricted outside values."""

from collections import Counter
from fractions import Fraction as F
from math import gcd, isqrt

from flint import fmpz
import numpy as np

from prime_norm_fan import direct
from prime_norm_wheel import progression


def high_guard():
    for p in range(74183633 + 6, 1 << 27, 6):
        prime = all(p % i for i in range(3, isqrt(p) + 1, 2))
        assert prime == bool(fmpz(p).is_prime())
        if prime:
            assert p % 3 == 2 and p > 2**26
            return p
    raise AssertionError("inert prime not found")


def projected_coordinate(q, n, modulus):
    first = -31 * pow(24**2, -1, modulus) % modulus
    size = len(range(first, n, modulus))
    coordinate = ((np.arange(q) - first) * pow(modulus, -1, q)) % q
    return coordinate, size


def tent(x, center, width, q):
    distance = abs((x - center + q//2) % q - q//2)
    return np.maximum(0, width - distance) / width


def holes(q, n, p, occupied, stats):
    label = 31 + 24**2 * np.arange(q)
    u, count = projected_coordinate(q, n, p)
    v, doubles = projected_coordinate(q, n, p*p)
    inside = np.arange(q) < n
    assert np.array_equal(u < count, inside & (label % p == 0))
    assert np.array_equal(v < doubles, inside & (label % (p*p) == 0))
    forbidden = (u < count) & (v >= doubles)
    assert not occupied[forbidden].any()
    # A single forbidden progression after excluding p^2 divisibility.
    first = (p - 31) * pow(24**2, -1, p*p) % (p*p)
    scaled = ((np.arange(q) - first) * pow(p*p, -1, q)) % q
    missing = scaled < len(range(first, n, p*p))
    assert np.array_equal(missing, inside & (label % (p*p) == p))
    assert not occupied[missing].any()
    width = 1 << ((count//2).bit_length() - 1)
    width2 = 1 << (max(doubles, 1) - 1).bit_length()
    main = tent(u, width - 1, width, q)
    excess = tent(v, doubles//2, width2, q)
    signed = main - 2*excess
    assert np.all(signed[occupied | ~inside] <= 0)
    assert np.all(forbidden[signed > 0])
    assert signed.sum() == width - 2*width2
    stats["signed tests"] += q
    stats["excess positives"] += int(np.sum((main > 0) & (v < doubles)))
    stats["single holes"] += int(missing.sum())
    stats["signed holes"] += int(np.sum(signed > 0))


def longest(order, allowed, real):
    """Maximum number of real entries in an allowed cyclic run, ignoring padding."""
    stops = np.flatnonzero(~allowed[order])
    if not len(stops):
        return int(real[order].sum())
    totals = np.cumsum(real[order])
    ends = totals[stops]
    return int(np.diff(ends, append=ends[0] + totals[-1]).max())


def runs(q, n, occupied, stats):
    inside = np.arange(q) < n
    relaxed = occupied | ~inside
    strides = range(1, q) if q <= 4096 else (1, 5, 7, 13, 25, 127)
    max_plain, max_relaxed = 0, 0
    ticks = np.arange(1, 129)
    for stride in strides:
        diff = (ticks*stride + q//2) % q - q//2
        k = int(np.argmin(abs(diff))) + 1
        delta = int(diff[k-1])
        assert abs(delta)*129 <= q
        if delta:
            p = next(p for p in (5, 11, 17, 23) if delta % p)
            assert n // abs(delta) >= 2*p and q - n > abs(delta)
            limit = 4*p*k
        else:
            limit = k
        divisor = gcd(stride, q)
        # Starts in the same coset give rotations of the same cyclic order.
        for start in {x % divisor for x in (0, 1, 7)}:
            order = (start + stride * np.arange(q//divisor)) % q
            plain = longest(order, occupied, occupied)
            padded = longest(order, relaxed, occupied)
            assert plain <= padded <= limit
            stats["orders"] += 1
            stats["constant extracted"] += delta == 0
            stats["padding gains"] += plain < padded
            max_plain = max(max_plain, plain)
            max_relaxed = max(max_relaxed, padded)
    print("circle, longest exact, padded", q, max_plain, max_relaxed)


def physical():
    p = high_guard()
    assert 74183633 < p < 2**27
    assert F(1, 2*p) > F(1, 2**28)
    assert F(1, p*p) + F(1, 2**100) < F(1, 2**34)
    assert F(1, 2**29) - F(2, 2**34) > F(3, 2**31)
    assert 100 - 33 >= 2*31 + 1
    e = 111070929
    window_bits = (e-1)//2 + 31
    assert window_bits == 55535495
    assert 100 + 38 + 37 < window_bits
    print("guard, log bounds for count runs and parity run allowance", p,
          e - 1 - 146 - (window_bits+1), e - 1 - 25 - (window_bits+1))


def replay():
    stats = Counter()
    counts = progression(31, 24**2, 11*(1 << 18)//16)
    for j in range(11*4096//16):
        assert counts[j] == len(list(direct(31 + 24**2*j)))
    for e in (8, 10, 12, 18):
        q = 1 << e
        n = 11*q//16
        occupied = np.zeros(q, dtype=bool)
        occupied[:n] = counts[:n]
        for p in (5, 11) if e < 18 else (5,):
            holes(q, n, p, occupied, stats)
        runs(q, n, occupied, stats)
    assert stats["excess positives"] and stats["padding gains"]
    print("padding tests", dict(stats))


if __name__ == "__main__":
    physical()
    replay()

