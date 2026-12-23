"""Linear sign changes on Mersenne words, with and without supplied group orders."""

from collections import Counter
from math import gcd
from time import process_time

from flint import fmpz
import numpy as np

from principal_mersenne_power_sign import bit, factors, lucas, orbit_score, prediction
from principal_mersenne_triples import batches


def weight(d, u):
    """Choose b_q(U) at a prime q, zero on higher powers. Mixed orders are free."""
    return 0 if fmpz(d).is_perfect_power() else bit(u, d)


def score(m, counts, u, v):
    """counts[d] records flips on opposite pairs of additive order d."""
    raw = sum((count % 2)*weight(d, u) for d, count in counts.items()) % 2
    centered = sum((count % 2)*(weight(d, u) ^ bit(u, m))
                   for d, count in counts.items() if d != m) % 2
    assert not fmpz(m).is_perfect_power()
    assert raw ^ centered == bit(u, m)*bit(v, m)
    return raw


def ordinary(m, v, sign):
    result = Counter()
    for x in range(1, m//2+1):
        if sign[x] != sign[v*x % m]:
            result[m//gcd(m, x)] += 1
    return result


def checks():
    moduli = (31, 127, 511, 2047, 8191, 32767, 7**4*31, 7*23**2, 7**2*23**2, 23*31*47)
    tested = 0
    for m in moduli:
        # Skip squares for the centered formula. Raw values also work on squares.
        parts = factors(m)
        values = np.arange(m)
        orientations = (values > m//2, values % 2 == 1)
        units = [u for u in (2, 3, 5, 7, 11, 13, m-1) if gcd(u, m) == 1]
        for v in units:
            for sign in orientations:
                counts = ordinary(m, v, sign)
                for u in units:
                    expected = prediction(parts, m.bit_length() | 1, u, v)
                    if fmpz(m).is_perfect_power():
                        raw = sum(weight(d, u)*n for d, n in counts.items()) % 2
                    else:
                        raw = score(m, counts, u, v)
                    assert raw == expected
                    tested += 1
                assert sum(counts.values()) % 2 == bit(v, m)
                assert counts[m] % 2 == (bit(v, parts[0][0]) if len(parts) == 1 else 0)
    print("linear formula and class parity checks", tested)


def rotation_counts(p, multipliers):
    """Use odd popcount to orient each pair and the original necklace enumerator."""
    m = (1 << p)-1
    tallies = {v: Counter() for v in multipliers}
    seen = 0
    for x in batches(p):
        seen += len(x)
        for v, counts in tallies.items():
            flips = np.bitwise_count((x*v) % m) % 2 == 0
            active = x[flips]
            g = np.gcd(active, m)
            counts[m] += int(np.count_nonzero(g == 1))
            remaining = g[g != 1]
            if len(remaining):
                orders, hits = np.unique(m//remaining, return_counts=True)
                counts.update(dict(zip(map(int, orders), map(int, hits))))
    assert seen == (m-1)//(2*p)
    return tallies


def deterministic(p):
    """Term order is fixed by batches. Exit at the first certified nonunit."""
    m = (1 << p)-1
    seen = tested = 0
    for x in batches(p):
        seen += len(x)
        selected = x[np.bitwise_count(x*3 % m) % 2 == 0]
        tested += len(selected)
        g = np.gcd(selected, m)
        if np.any(g != 1):
            witness = int(g[g != 1][0])
            assert 1 < witness < m and pow(2, p, witness) == 1
            return False, seen, tested, witness
    return True, seen, tested, None


def compare(p):
    m = (1 << p)-1
    pairs = [(u, v) for u in (3, 5, 7, 11) for v in (3, 5, 7)]
    start = process_time()
    counts = rotation_counts(p, (3, 5, 7))
    result = [score(m, counts[v], u, v) for u, v in pairs]
    linear = process_time()-start
    start = process_time()
    n, powers = orbit_score(p, pairs)
    lifted = process_time()-start
    assert powers == result
    assert bit(3, m) == 1
    nonunits = sum(nhits for d, nhits in counts[3].items() if d != m)
    start = process_time()
    prime, seen, tested, witness = deterministic(p)
    first = process_time()-start
    assert (nonunits % 2 == 0) == prime == lucas(p)
    assert sum(counts[3].values()) % 2 == 1
    print("p, orbits, V=3 flips, nonunits, until first batch, gcds, factor",
          p, n, sum(counts[3].values()), nonunits, seen, tested, witness)
    print("CPU ms for 12 linear, 12 powered, deterministic",
          *(round(t*1000, 4) for t in (linear, lifted, first)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    checks()
    for exponent in (5, 7, 11, 13, 17, 19, 23):
        compare(exponent)
