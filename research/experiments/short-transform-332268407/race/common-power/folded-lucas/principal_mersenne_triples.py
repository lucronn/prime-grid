"""Direct three-position probes, using centered binary necklaces and pair correlations."""

from collections import Counter
from math import gcd
from time import process_time

import numpy as np
from flint import fmpz

from principal_mersenne_runs import (
    factors, lucas, prime_table, quarter_bit, rank, representatives, triple_formula, triples,
)


def buckets(p, first, past):
    """Partition short blocks by weight parity and sum of occupied positions modulo p."""
    words = np.arange(1 << (past-first), dtype=np.uint64) << first
    index = np.zeros(len(words), dtype=np.int32)
    for j in range(first, past):
        index += j*((words >> j) & 1).astype(np.int32)
    index %= p
    index += p*(np.bitwise_count(words).astype(np.int32) & 1)
    order = np.argsort(index, kind="stable")
    return np.split(words[order], np.searchsorted(index[order], np.arange(1, 2*p)))


def batches(p):
    """One odd-weight representative per nonconstant orbit under rotation and complement."""
    assert 5 <= p <= 31 and p in prime_table(31)
    low = buckets(p, 0, p//2)
    high = buckets(p, p//2, p)
    mask = (1 << p)-1
    for i, left in enumerate(low):
        right = high[(-i) % p + (p if i < p else 0)]
        for start in range(0, len(left), 128):
            group = (left[start:start+128, None] | right).ravel()
            if len(group) and group[-1] == mask:
                group = group[:-1]
            if len(group):
                yield group


def correlations(p):
    """Accumulate all lags for u = -1 with no supplied divisors."""
    mask = (1 << p)-1
    result = [0]*p
    count = nonzero = 0
    for x in batches(p):
        y = x*x % mask
        count += len(x)
        nonzero += np.count_nonzero(y)
        result[0] ^= int(np.bitwise_xor.reduce(y)).bit_count() & 1
        for j in range(1, p//2+1):
            z = y & ((y << j) | (y >> (p-j)))
            result[j] ^= int(np.bitwise_xor.reduce(z)).bit_count() & 1
            result[p-j] = result[j]
    assert count*2*p == mask-1
    return count, int(nonzero & 1) ^ result[0], result


def from_pairs(constant, corr, i, j):
    return constant ^ corr[i] ^ corr[j] ^ corr[j-i]


def all_triples(p):
    count, constant, corr = correlations(p)
    return count, sum(from_pairs(constant, corr, 1, j) << j for j in range(2, p))


def local_word(p, d):
    """Use first two coincident positions for j=0,1."""
    baseline = (d//4) & 1
    return [baseline]*2+[quarter_bit(d, j) for j in range(2, p)]


def from_adjacent(f, i, j):
    total = f[3]
    for h in range(i):
        total ^= f[(j-h) % len(f)] ^ f[-h]
    return total


def controls():
    checked = units = 0
    for p in prime_table(19):
        if p < 5:
            continue
        n = (1 << p)-1
        centered = np.concatenate(list(batches(p)))
        assert np.all(np.bitwise_count(centered) % 2)
        assert np.all(sum(i*((centered >> i) & 1) for i in range(p)) % p == 0)
        def minimum_rotation(x):
            return min(((x << j) & n) | (x >> (p-j)) for j in range(p))
        assert sorted(map(minimum_rotation, map(int, centered))) == sorted(representatives(p))
        _, constant, corr = correlations(p)
        y = centered**2 % n
        for u in (3, 5, 11, n-1):
            if gcd(u, n) != 1:
                continue
            z = u*y % n
            adjacent = triples(y, p) ^ triples(z, p)
            f = [adjacent >> j & 1 for j in range(p)]
            f[0] = f[1] = f[3]
            for i in range(1, p-1):
                for j in range(i+1, p):
                    direct = 0
                    for a in (y, z):
                        b = (a << i) | (a >> (p-i))
                        c = (a << j) | (a >> (p-j))
                        direct ^= int(np.bitwise_xor.reduce(a & b & c)).bit_count() & 1
                    assert direct == from_adjacent(f, i, j)
                    if u == n-1:
                        assert direct == from_pairs(constant, corr, i, j)
                    checked += 1
            units += 1
    print("units, direct triples", units, checked)


def rotation_unit(p, parts):
    """Check the shift-and-add multiplier by independent local and direct arithmetic."""
    n = (1 << p)-1
    shift = (p+1)//2
    v = (1 << shift)+1
    assert v*((1 << shift)-1) % n == 1 and fmpz(v).jacobi(n) == 1
    a = b = c = 0
    for q, e in parts:
        assert int(fmpz(v).jacobi(q) < 0) == int(q % 16 in (7, 9))
        weight = (e+1)//2 % 2
        if q % 16 == 15:
            a ^= weight
        if q % 16 == 7:
            b ^= weight
        if q % 16 == 9:
            c ^= weight
    predicted = (a, a ^ b, c, b)
    if p <= 23:
        word = changed = 0
        for x in batches(p):
            y = x*x % n
            z = (y+((y << shift) & n)+(y >> (p-shift))) % n
            assert np.array_equal(z, y*v % n)
            plain = triples(y, p)
            word ^= plain ^ triples(n-y, p)
            changed ^= plain ^ triples(z, p)
        assert predicted == (word >> 2 & 1, word >> 3 & 1, changed >> 2 & 1, changed >> 3 & 1)
    return b, c


def probability_controls():
    ranks = Counter()
    positives = 0
    shift_rejections = 0
    for p in prime_table(127):
        if p < 5:
            continue
        n = (1 << p)-1
        parts = factors(n)
        target = (1 << p)-4
        columns = []
        for q, e in parts:
            column = target if e % 2 else 0
            for a in range(1, e+1):
                d = q**a
                f = local_word(p, d)
                assert f[0] == f[3]
                assert all(f[j] == f[(1-j) % p] for j in range(p))
                dual = local_word(p, n//d)
                assert all(x != y for x, y in zip(f, dual))
                column ^= sum(f[j] << j for j in range(2, p))
            columns.append(column)
        dim = rank(columns)
        b, c = rotation_unit(p, parts)
        assert b == c  # All these control Mersenne numbers are squarefree.
        shift_rejections += b
        observed = triple_formula(parts, n-1, p)
        assert (observed == target) == (dim == 0) == lucas(p)
        if dim:
            ranks[dim] += 1
        else:
            positives += 1
        if p <= 29:
            began = process_time()
            count, answer = all_triples(p)
            elapsed = process_time()-began
            assert answer == observed
            print("p, orbits, offset of first miss, CPU s", p, count,
                  ((answer ^ target) & -(answer ^ target)).bit_length()-1, round(elapsed, 6))
    print("prime controls and composite ranks", positives, sorted(ranks.items()))
    print("offset 3 rejections with shift-and-add unit", shift_rejections)


def comparison():
    p = 23
    n = (1 << p)-1
    began = process_time()
    reps = np.fromiter(representatives(p), dtype=np.uint64)
    y = reps*reps % n
    reference = triples(y, p) ^ triples(n-y, p)
    old = process_time()-began
    began = process_time()
    for _ in range(10):
        assert all_triples(p) == (len(reps), reference)
    new = (process_time()-began)/10
    began = process_time()
    for _ in range(10000):
        assert not lucas(p)
    ll = (process_time()-began)/10000
    print("p=23 necklace triples, centered pairs, Lucas CPU s", old, new, ll)
    print("speedup over necklace, ratio to Lucas", round(old/new, 2), round(new/ll, 2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    controls()
    probability_controls()
    comparison()
