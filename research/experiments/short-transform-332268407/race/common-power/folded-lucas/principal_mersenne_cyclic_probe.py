"""Verify the two-sum Mersenne test and its alternating-run special case."""

from itertools import product
from math import gcd, prod
from time import process_time

import numpy as np
from flint import fmpz

from principal_mersenne_quarter import character, divisors, h, sine_signs
from principal_mersenne_runs import factors, lucas, prime_table
from principal_mersenne_triples import batches


def alternating(y, p):
    """Compute all first-repeat parities in parallel by doubling."""
    m = (1 << p)-1

    def rot(word, shift):
        return ((word << shift) & m) | (word >> (p-shift))

    alternating_edges = y ^ rot(y, 1)
    odd = np.full_like(y, m)
    length = 1
    while length < p:
        odd ^= alternating_edges & rot(odd, length)
        alternating_edges &= rot(alternating_edges, length)
        length *= 2
    assert not alternating_edges.any()
    return np.bitwise_count(odd).astype(np.int32)-2*np.bitwise_count(y & rot(odd, 1))


def cyclic(p):
    """One representative under rotation and complement, for prime p."""
    m = (1 << p)-1
    total = h1 = items = 0
    for x in batches(p):
        y = x*x % m
        y = y[y != 0]
        items += len(y)
        weight = np.bitwise_count(y).astype(np.int32)
        ordinary = p-weight-np.bitwise_count(3*y % m)
        value = alternating(y, p)
        assert np.array_equal(ordinary, value)
        total += int(value.sum())
        h1 += int((p-2*weight).sum())
    return items, h1, total


def literal(m):
    one = three = 0
    for start in range(1, m//2+1, 1 << 16):
        x = np.arange(start, min(start+(1 << 16), m//2+1), dtype=np.int64)
        y = x*x % m
        one += sine_signs(y, m)
        three += sine_signs(3*y % m, m)
    return one, (one+three)//2


def sign_tables(m):
    """Choose an actual CRT lift of every pattern of local Legendre signs."""
    parts = factors(m)
    selected = [d for d in divisors(m) if d % 8 == 7]
    if m % 3 == 1:
        half_score = sum(h(d) for d in selected if d % 3 == 2)
        first_bit = sum((e+1)//2 for q, e in parts if q % 24 == 23) % 2
        assert half_score % 2 == first_bit
        if m < 200_000:
            assert literal(m)[1] == half_score
    coordinates = []
    for q, e in parts:
        cofactor = m//q**e
        projection = cofactor*pow(cofactor, -1, q**e)
        nonsquare = next(a for a in range(2, q) if character(a, q) == -1)
        coordinates.append((projection, nonsquare*projection))
    passing = 0
    for signs in product((1, -1), repeat=len(parts)):
        u = sum(pair[sign < 0] for sign, pair in zip(signs, coordinates)) % m
        assert [character(u, q) for q, _ in parts] == list(signs)
        score = sum((1-character(u, m//d))*h(d) for d in selected)
        predicted = (all(s == 1 for s in signs) or
                     all(s == (-1 if q % 8 == 7 else 1)
                         for s, (q, _) in zip(signs, parts)))
        assert (score == 0) == predicted
        passing += score == 0
        if m < 200_000:
            x = np.arange(1, m//2+1, dtype=np.int64)
            y = x*x % m
            assert gcd(u, m) == 1
            assert score == sine_signs(y, m)-character(u, m)*sine_signs(u*y % m, m)
    assert passing == 2
    return 1 << len(parts)


def shifted_identity(p):
    """Check the zero endpoint in the shifted H1 expression for the quarter score."""
    m = (1 << p)-1
    x = np.arange(m, dtype=np.int64)
    y = x*x % m
    shifted = (y+(1 << (p-2))) % m
    assert not np.any(shifted == 0)
    assert np.array_equal(2*shifted < m, np.minimum(y, m-y) <= m//4)


def controls():
    lifts = 0
    for p in range(3, 18, 2):
        shifted_identity(p)
    for p in prime_table(43):
        if p < 5:
            continue
        m = (1 << p)-1
        parts = factors(m)
        ds = [d for d in divisors(m) if d < m and d % 8 == 7]
        correction = sum(h(d) for d in ds)
        ternary = sum(h(d) for d in ds if d % 3 == 2)
        assert (ternary > 0) == any(q % 3 == 2 for q, _ in parts)
        assert (not correction) == lucas(p)
        if p <= 31:
            assert h(m) % (p-2) == 0
            lifts += sign_tables(m)
        if p <= 23:
            items, h1, probe = cyclic(p)
            zero_roots = prod(q**(e//2) for q, e in parts)
            assert items*2*p == m-zero_roots
            assert h1 == h(m)+correction and probe == ternary
            assert (h1, probe) == literal(m)
            print("p, words, H1, ternary half-score", p, items, h1, probe)
        if correction:
            print("p, H1 residue mod p−2, ternary half-score", p, correction % (p-2), ternary)
    for m in (7**3, 7**2*23, 7*31**2, 7*23*31, 23*73, 23*73**2, 7*23**2, 23**3*17):
        lifts += sign_tables(m)
    print("CRT sign patterns", lifts)


def large_witnesses():
    lower = 26*335_544_235+1
    points = [(a, b) for a in range(-16, 17) for b in range(-10, 11)
              if 4*4**abs(a)*9**abs(b) < lower]
    assert len(points) == 305
    maximum = max(2**abs(a-c)*3**abs(b-d) for a, b in points for c, d in points)
    assert 4*maximum < lower
    for p in (335_546_531, 335_550_647, 335_564_927):
        q = 26*p+1
        assert fmpz(p).is_prime() and fmpz(q).is_prime()
        assert q >= lower and q % 24 == 23 and pow(2, p, q) == 1
    print("distinct ideal classes guaranteed, maximum norm for differences", len(points), maximum)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    start = process_time()
    controls()
    large_witnesses()
    print("CPU seconds", round(process_time()-start, 4))
