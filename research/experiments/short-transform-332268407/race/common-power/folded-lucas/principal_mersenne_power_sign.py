"""Check the lifted two-sign Mersenne criterion, including repeated prime powers."""

from collections import Counter
from fractions import Fraction
from hashlib import shake_256
from itertools import product
from math import gcd
from time import process_time

import numpy as np

from principal_mersenne_runs import factors, lucas, prime_table, rank
from principal_mersenne_seven_low import bit, downward_flip
from principal_mersenne_triples import batches


def orientation(m, kind):
    residues = np.arange(m, dtype=np.int64)
    if kind == "top":
        signs = residues > m//2
    elif kind == "odd":
        signs = residues % 2 == 1
    elif kind == "hash":
        # Choose one of each opposite pair without any arithmetic pattern.
        stream = shake_256(str(m).encode()).digest(m//16+1)
        picks = np.unpackbits(np.frombuffer(stream, dtype=np.uint8))
        signs = np.zeros(m, dtype=bool)
        signs[1:m//2+1] = picks[:m//2]
        signs[m//2+1:] = ~signs[1:m//2+1][::-1]
    else:
        raise ValueError(kind)
    assert np.all(signs[1:] != signs[:0:-1])
    return signs


def literal(m, t, units):
    """Sum directly on every opposite pair, without supplied prime divisors."""
    assert m < 1 << 24 and t % 2 and all(gcd(m, u) == 1 for u in units)
    y = np.fromiter((pow(i, 2*t, m) for i in range(1, m//2+1)), dtype=np.int64)
    powers = [pow(u, t, m) for u in units]
    result = {}
    for kind in ("top", "odd", "hash"):
        signs = orientation(m, kind)
        rows = []
        for v in powers:
            flips = signs & ~signs[(np.arange(m, dtype=np.int64)*v) % m]
            first = flips[y]
            rows.append([int(np.count_nonzero(first ^ flips[(y*u) % m])) % 2
                         for u in powers])
        assert rows == [list(col) for col in zip(*rows)]
        result[kind] = rows
    assert result["top"] == result["odd"] == result["hash"]
    return result["top"]


def prediction(parts, t, u, v):
    return sum(((e+2*t-1)//(2*t))*bit(u, q)*bit(v, q) for q, e in parts) % 2


def controls():
    tested = 0
    for m, exponents in (
        (31, (1, 5)), (127, (1, 7)), (2047, (1, 11)),
        (511, (1, 3, 9)), (8191, (1, 13)), (32767, (1, 3, 15)),
        (7**4*31, (1, 3, 7)), (7**6, (1, 3, 7)),
        (7**7, (1, 3, 5, 7)), (17**4*7, (1, 3, 5)),
        (23**3*7, (1, 5)), (7*23*31, (1, 3, 11)),
    ):
        units = (1, 2, 3, 5, 11, m-1)
        parts = factors(m)
        for t in exponents:
            actual = literal(m, t, units)
            expected = [[prediction(parts, t, u, v) for u in units] for v in units]
            assert actual == expected
            tested += len(units)**2*3
            if m == 7**4*31:
                hits = [(u, v) for i, v in enumerate(units) for j, u in enumerate(units)
                        if actual[i][j] != bit(u, m)*bit(v, m)]
                assert bool(hits) == (t > 1)
                print("repeated-factor control, t, hits, first", m, t, len(hits), hits[:1])
    print("direct orientation and pair checks", tested)


def power_array(x, p, m):
    """Compute x^(2p) mod m on a batch. m < 2^31 keeps all products in range."""
    y = x
    for digit in bin(p)[3:]:
        y = y*y % m
        if digit == "1":
            y = y*x % m
    return y*y % m


def orbit_score(p, pairs):
    """All nonconstant rotations have size p. One x supplies p identical terms."""
    m = (1 << p)-1
    assert 5 <= p <= 31 and all(gcd(u*v, m) == 1 for u, v in pairs)
    scales = [(pow(u, p, m), pow(v, p, m)) for u, v in pairs]
    parity = [0]*len(scales)
    count = 0
    for x in batches(p):
        count += len(x)
        y = power_array(x, p, m)
        for j, (u, v) in enumerate(scales):
            first = downward_flip(y, v, m)
            second = downward_flip(y*u % m, v, m)
            parity[j] ^= int(np.count_nonzero(first ^ second)) % 2
    assert count*2*p == m-1
    return count, parity


def orbit_checks():
    pairs = [(u, v) for u in (3, 5, 7) for v in (3, 5, 7, 11)]
    for p in (5, 7, 11, 13, 17, 19, 23):
        m = (1 << p)-1
        start = process_time()
        count, raw = orbit_score(p, pairs)
        elapsed = process_time()-start
        parts = factors(m)
        assert raw == [prediction(parts, p, u, v) for u, v in pairs]
        mismatches = sum(measured != bit(u, m)*bit(v, m)
                         for measured, (u, v) in zip(raw, pairs))
        before = process_time()
        for _ in range(5000):
            prime = lucas(p)
        per_lucas = (process_time()-before)/5000
        assert prime == (len(parts) == 1)
        if prime:
            assert not mismatches
        print("p, representatives, rejections of 12, CPU ms, LL us", p, count, mismatches,
              round(elapsed*1000, 4), round(per_lucas*1e6, 4))


def matrix_rank(parts):
    a = sum((e % 2) << i for i, (_, e) in enumerate(parts))
    return rank([(1 << i) ^ (a if e % 2 else 0) for i, (_, e) in enumerate(parts)])


def rank_checks():
    histogram = Counter()
    for p in prime_table(127):
        if p < 3:
            continue
        parts = factors((1 << p)-1)
        dimension = matrix_rank(parts)
        assert (dimension == 0) == lucas(p)
        histogram[dimension] += 1
    print("observed discrepancy ranks", sorted(histogram.items()))
    checked = 0
    for k in range(2, 7):
        for a in range(1, 1 << k):
            parts = [(None, 2-((a >> i) & 1)) for i in range(k)]
            dimension = matrix_rank(parts)
            assert dimension == k-(a.bit_count() % 2)
            counts = Counter()
            for x, y in product(range(1 << k), repeat=2):
                expected = ((a & x).bit_count() & (a & y).bit_count()) % 2
                direct = (x & y).bit_count() % 2
                counts["pair"] += expected ^ direct
                counts["self"] += (x.bit_count() ^ (a & x).bit_count()) % 2
            assert counts["pair"] == (1 << (2*k-1))-(1 << (2*k-dimension-1))
            assert (4*counts["pair"]+counts["self"])*2 >= 3*(1 << (2*k))
            checked += 1
    print("exponent parity patterns", checked)
    size = 7_410_663
    # For the odd-multiplicity case all diagonal probes pass, and rank is at least 2.
    # When some multiplicity is even, each independent diagonal fails half the time.
    assert size*(1 << 64)*5**129 < 8**129
    assert size*(1 << 64)*3**129 < 4**129*(1 << 34)
    assert size*(1 << 64)*5**128 >= 8**128
    assert size*(1 << 64)*3**129 >= 4**129*(1 << 33)
    for fail, denom in ((3, 4), (7, 10), (5, 8)):
        trials = 0
        while size*(1 << 64)*fail**trials >= denom**trials:
            trials += 1
        print("failure fraction, trials", fail, denom, trials)


def schedule_checks():
    # Stop on the first discrepancy. The diagonal probe uses a fresh independent unit.
    rules = ["pair", "diagonal"] + ["pair"]*128 + ["diagonal"]*33
    for pair_pass, self_pass, upper in ((Fraction(3, 4), Fraction(1, 2), Fraction(13, 4)),
                                        (Fraction(5, 8), Fraction(1), Fraction(79, 24)+Fraction(1, 1 << 80))):
        expected = 0
        left = 1
        for rule in rules:
            expected += left
            left *= pair_pass if rule == "pair" else self_pass
        assert expected < upper
        assert left*7_410_663*(1 << 64) < 1
        print("pair pass, mean probes, list failure bound", pair_pass,
              round(float(expected), 8), float(left*7_410_663))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    controls()
    orbit_checks()
    rank_checks()
    schedule_checks()
