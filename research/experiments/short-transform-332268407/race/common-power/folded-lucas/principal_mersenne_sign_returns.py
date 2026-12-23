"""Count negative returns of the Mersenne sign probe at V=-3."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, lcm, prod
from statistics import median
from time import process_time

from flint import fmpz
import numpy as np

from principal_factor_trace import records
from principal_mersenne_power_sign import bit, factors, lucas, orbit_score, prime_table
from principal_mersenne_sign_dual import best_mask, collect, quotient_order, recover, sparse_cycles

V = -3


def return_divisor(p, j):
    m = (1 << p)-1
    return gcd(m, pow(V, p*j, m)+1)


def odd_lcm(limit):
    value = lcm(*range(1, limit+1))
    return value//(value & -value)


def simultaneous(p, length, levels):
    """Every requested half-return divides length times a tracked power of two."""
    assert length % 2 and levels > 0
    m = (1 << p)-1
    y = pow(V, p*length, m)
    before = gcd(m, y-1)
    after = gcd(m, pow(y, 1 << levels, m)-1)
    assert after % before == 0
    return after//before


def size_ceiling(p, j):
    """Strict upper bound in bits on each prime power in this Mersenne return."""
    return 2+isqrt((4*158497*p*j)//300000)


def unpaired(known, p, j):
    """Recover the number at exact half-return j from the divisors of odd index."""
    if j in known:
        return known[j]
    total = return_divisor(p, j)-1
    for t in range(1, j):
        if j % t == 0 and (j//t) % 2:
            total -= t*unpaired(known, p, t)
    assert total >= 0 and total % j == 0
    known[j] = total//j
    return known[j]


def literal_cycles(p):
    """Count negative cycles independently on the linear domain with V^p steps."""
    m = (1 << p)-1
    seen = bytearray(m//2+1)
    scale = pow(V, p, m)
    counts = Counter()
    for start in range(1, m//2+1):
        if seen[start]:
            continue
        y = start
        length = 0
        while not seen[min(y, m-y)]:
            seen[min(y, m-y)] = 1
            y = y*scale % m
            length += 1
        assert y in (start, m-start)
        if y != start:
            counts[length] += 2
    return counts


def reconstruct(p):
    """Recognize two prime components, each consisting of one negative cycle."""
    m = (1 << p)-1
    q = return_divisor(p, 1)
    if q in (1, m):
        return None
    r = m//q
    if q == r or not (fmpz(q).is_prime() and fmpz(r).is_prime()):
        return None
    for d in (q, r):
        if quotient_order(p, d, V) != (d-1)//p:
            return None
    # One component is 7 mod 8 and one 1 mod 8. No common negative half-return.
    assert {q % 8, r % 8} == {1, 7}
    pairs = []
    for d in (q, r):
        y = m//d
        for _ in range(p):
            pairs.append(min(y, m-y))
            y = 2*y % m
    return pairs


def controls():
    lengths = simultaneous_count = 0
    assert 3**100000 < 1 << 158497
    print("size ceiling at p <= 500 million, j=1,16,128",
          *(size_ceiling(500_000_000, j) for j in (1, 16, 128)))
    for p in prime_table(127):
        if p < 5:
            continue
        m = (1 << p)-1
        parts = factors(m)
        assert bit(V, m) == 0 and all(e == 1 for _, e in parts)
        expected = Counter()
        for i in range(1, 1 << len(parts)):
            subset = [q for k, (q, _) in enumerate(parts) if (i >> k) & 1]
            orders = [quotient_order(p, q, V) for q in subset]
            valuations = {n & -n for n in orders}
            if 1 not in valuations and len(valuations) == 1:
                t = lcm(*orders)//2
                assert all(q.bit_length() <= size_ceiling(p, t) for q in subset)
                expected[t] += prod(q-1 for q in subset)//t
        if p <= 19:
            assert literal_cycles(p) == expected
        known = {}
        for j in range(1, 129):
            assert unpaired(known, p, j) == expected[j]
            lengths += 1
        for limit in (1, 9, 32, 128, 512):
            ell = odd_lcm(limit)
            terms = [return_divisor(p, ell << i) for i in range(12)]
            covered = simultaneous(p, ell, 12)
            assert covered == prod(terms)
            assert all(gcd(x, y) == 1 for i, x in enumerate(terms) for y in terms[:i])
            if lucas(p):
                assert covered == 1
            simultaneous_count += 1
        if p in (11, 23):
            pairs = reconstruct(p)
            assert pairs is not None
            radical, sizes, _, _ = collect(p)
            counts, cycles = sparse_cycles(p, radical, sizes, V)
            assert len(pairs) == len(set(pairs)) == sum(counts.values())
            assert all(m//gcd(m, k) in counts for k in pairs)
            assert Counter(m//gcd(m, k) for k in pairs) == counts
            for u in (3, 5, 7, 11):
                assert sum(bit(u, m//gcd(m, k)) for k in pairs) % 2 == recover(counts, u)
            if p == 11:
                coeff, _, _ = best_mask(m, p, V)
                k = np.arange(1, m//2+1)
                active = k[coeff[k] != coeff[k*pow(V, -1, m) % m]]
                assert set(active) == set(pairs)
            print("p, first return, negative cycle lengths, pairs", p, return_divisor(p, 1),
                  sorted(cycles), len(pairs))
    print("fixed length, simultaneous comparisons", lengths, simultaneous_count)


def returns_at(p, q, odd, levels):
    """Project the V=-3 Mersenne probe onto a published divisor."""
    value = pow(V, p*odd, q)
    first = None
    for s in range(levels):
        if value == q-1:
            assert first is None
            first = s
        value = value*value % q
    assert (first is not None) == (value == 1 and pow(V, p*odd, q) != 1)
    if first is not None:
        assert pow(V, (p*odd) << first, q) == q-1
    return first


def independent_sign(p, q):
    """Verify that the other Mersenne component has a nontrivial sign character."""
    assert pow(2, p, q*q) != 1
    for ell in prime_table(251)[1:]:
        residue = (pow(2, p, ell)-1)*pow(q, -1, ell) % ell
        if fmpz(residue).jacobi(ell) < 0:
            return ell
    raise AssertionError("Need more small nonsquare witnesses")


def archive():
    rows = records()
    pairs = [(p, q) for p, qs in rows.items() for q in qs]
    assert all(fmpz(q).is_prime() for _, q in pairs)
    high = [(p, q) for p, q in pairs if q.bit_length() >= 80]
    largest = max(independent_sign(p, q) for p, q in high)
    assert len(high) == 39
    print("archive labels, 80+ bit labels, largest witness", len(pairs), len(high), largest)
    for limit, expected_hits in ((1, 1), (128, 2), (512, 3), (1280, 4), (2048, 8)):
        odd = odd_lcm(limit)
        stages = 65
        cost = max((p*odd).bit_length()-1+stages for p in rows)
        binary = max((p*odd).bit_length()+(p*odd).bit_count()-2+stages for p in rows)
        assert cost <= 3047
        hits = []
        for p, q in pairs:
            level = returns_at(p, q, odd, stages)
            if level is not None:
                hits.append((q.bit_length(), level))
        expected = Fraction()
        for p, q in high:
            n = (q-1)//p
            two = n & -n
            expected += Fraction((min(two, 1 << stages)-1)*gcd(n, odd), n)
        assert len(hits) == expected_hits and all(size < 80 for size, _ in hits)
        assert expected < Fraction(207, 10**10)
        print("limit, squarings, binary products, hits by (bits, level), high null mean",
              limit, cost, binary, sorted(hits), float(expected))


def comparison():
    p = 23
    m = (1 << p)-1
    runs = []
    for _ in range(7):
        start = process_time()
        shape, sizes, _, _ = collect(p)
        counts, _ = sparse_cycles(p, shape, sizes, V)
        assert recover(counts, 3) == 1
        previous = process_time()
        assert orbit_score(p, [(3, m-3)])[1] == [1]
        original = process_time()
        for _ in range(100):
            pairs = reconstruct(p)
            assert len(pairs) == 46
            assert sum(bit(3, m//gcd(m, k)) for k in pairs) % 2 == 1
        recovered = process_time()
        for _ in range(5000):
            assert return_divisor(p, 1) == 47
        first = process_time()
        for _ in range(5000):
            assert not lucas(p)
        last = process_time()
        runs.append(((previous-start)*1e6, (original-previous)*1e6,
                     (recovered-original)*1e4, (first-recovered)*200, (last-first)*200))
    print("median CPU us: full scan, powered, reconstructed, first return, Lucas",
          *(round(median(column), 4) for column in zip(*runs)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    controls()
    archive()
    comparison()
