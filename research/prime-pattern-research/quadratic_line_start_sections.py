"""Finite orientation minors for parity queries as a function of start."""

from collections import Counter
from itertools import product
from math import isqrt
from time import process_time

import numpy as np
from flint import fmpz

from cubic_orientation import crt
from quadratic_line_cartier import ideal_points, prime_counts
from quadratic_line_cubes import INDEX_BITS, first_term
from quadratic_line_start import K_BITS
from smooth import row_rank
from structure import primes_through


Z = 56
FIRST = first_term(Z)


def label(a, i):
    return a*a-2*(Z*(FIRST+18*i))**2


def direct(n, stats):
    """Check positive odd y using the necessary two signed classes mod 18."""
    assert n % 9 == 2 and n < 2**52
    result = set()
    for r in (5, 13):
        limit = isqrt((n-1)//8)+1
        for start in range(r, limit, 18*2**16):
            y = np.arange(start, min(start+18*2**16, limit), 18, dtype=np.int64)
            rhs = n-8*y*y
            x = np.rint(np.sqrt(rhs)).astype(np.int64)
            result.update((int(x[j]), int(y[j])) for j in np.flatnonzero(x*x == rhs))
            stats["direct probes"] += len(y)
    return result


def rank(bits, side):
    columns = [sum(v << j for j, v in enumerate(bits[start:start+side]))
               for start in range(0, len(bits), side)]
    return row_rank(columns)


def shift_tests(bits, stats):
    period = len(bits)
    side = isqrt(period)
    for step in range(1, period, 2):
        low = step % side
        high = step//side
        query = [0]*period
        for length in range(1, 17):
            shift = length*step % period
            for i in range(period):
                query[i] ^= bits[(i+shift-step) % period]
            translated = query[step:]+query[:step]
            gap = [a ^ b for a, b in zip(query, translated)]
            assert gap == [bits[i] ^ bits[(i+shift) % period] for i in range(period)]
            ignored = [query[((i//side+high) % side)*side+(i+low) % side] for i in range(period)]
            original_rank = rank(query, side)
            shifted_rank = rank(translated, side)
            assert shifted_rank <= 2*original_rank
            assert rank(gap, side) <= 3*original_rank
            stats["translation raised rank"] += shifted_rank > original_rank
            stats["query starts"] += period
            stats["rank comparisons"] += 1
            stats["carry errors"] += ignored != translated
            stats["wrap errors"] += any(bits[i+shift-period] for i in range(period-shift, period))
            if any(bits):
                assert sum(gap)*period >= sum(bits)
    assert stats["wrap errors"] and stats["carry errors"] and stats["translation raised rank"]


def lines():
    stats = Counter()
    for k, period in ((9, 64), (12, 256)):
        a = 2*4**k-1
        primes, marks = [], []
        for i in range(period):
            n = label(a, i)
            assert n > 0 and n % 9 == 2
            prime = int(fmpz(n).is_prime())
            points = {(x, y) for x, y in ideal_points(n) if y % 2}
            if i < 5 or i >= period-5:
                assert points == direct(n, stats)
                stats["direct labels"] += 1
            primes.append(prime)
            marks.append(len(points) % 2)
            assert marks[-1] >= prime
        print("Toy k, period, primes and odd marks", k, period, sum(primes), sum(marks))
        for bits in (primes, marks):
            shift_tests(bits, stats)
    print("Two exact start arrays", dict(stats))


def root(a, q):
    """An index residue with q dividing the norm to exponent exactly one."""
    i = next(j for j in range(q) if label(a, j) % q == 0)
    return next(j for j in (i, i+q) if label(a, j) % (q*q))


def exact_one(a, i, q):
    n = label(a, i)
    return n % q == 0 and n % (q*q) != 0


def steps():
    # The tiny shift ring uses a small q and a much shorter approximation.
    stats = Counter()
    a = 2**19-1
    for bits in range(1, 9):
        period = 1 << bits
        cutoff = min(16, period-1)
        for shift in range(1, period):
            i = next(j for j in range(1, cutoff+1)
                     if min(j*shift % period, -j*shift % period)*(cutoff+1) <= period)
            d = (i*shift+period//2) % period-period//2
            stats["approximations"] += 1
            if not d:
                assert i*shift % period == 0
                stats["short order"] += 1
                continue
            q = next(p for p in (23, 31, 47) if (a*d) % p)
            for start in range(8):
                j = (root(a, q)-start)*pow(d, -1, q) % q
                j = j or q
                assert exact_one(a, start+j*d, q) or exact_one(a, start+(j+q)*d, q)
                stats["two visits"] += 1
        if period > 2:
            periodic = [i % 2 for i in range(period)]
            assert periodic == periodic[2:]+periodic[:2] and any(periodic)
            stats["periodic failures"] += 1
    print("Signed step controls", dict(stats))


def combine(residues, moduli):
    value, modulus = 0, 1
    for r, m in zip(residues, moduli):
        value = crt(value, modulus, r, m)
        modulus *= m
    return value


def templates():
    stats = Counter()
    a = 2**19-1
    primes = [q for q in primes_through(150) if q % 8 == 7 and q > 7 and a % q][:6]
    pairs = list(zip(primes[::2], primes[1::2]))
    moduli = [(p*q)**2 for p, q in pairs]
    for q in primes:
        beta = root(a, q)
        assert exact_one(a, beta, q)
        bad = [beta+q*j for j in range(q) if not exact_one(a, beta+q*j, q)]
        assert len(bad) == 1
        stats["bad lifts"] += 1
    for delta in (37, 37-256):
        roots = [crt(root(a, p), p*p, root(a, q)-delta, q*q) for p, q in pairs]
        for low, high in ((1, 2), (11, 17), (123, 98)):
            signatures = []
            for orientation in product((0, 1), repeat=len(pairs)):
                rows = [b-high if swapped else low for b, swapped in zip(roots, orientation)]
                cols = [b-low if swapped else high for b, swapped in zip(roots, orientation)]
                signatures.append((combine(rows, moduli), combine(cols, moduli), orientation))
            for (r, c, u), (s, d, v) in product(signatures, repeat=2):
                if u == v:
                    continue
                assert r != s and c != d
                for j, (p, q) in enumerate(pairs):
                    if u[j] == v[j]:
                        continue
                    for cross in (r+d, s+c):
                        assert exact_one(a, cross, p)
                        assert exact_one(a, cross+delta, q)
                        stats["paired endpoints"] += 1
                        stats["wrong wrap lift"] += not exact_one(a, cross+delta+256, q)
            for p, q in pairs:
                # Without the second CRT constraint this particular crossing can survive q.
                beta = root(a, p)
                stats["missed second root"] += not exact_one(a, beta+delta, q)
    assert stats["missed second root"] and stats["wrong wrap lift"]
    print("CRT swap checks", dict(stats))


def target():
    table = prime_counts(30)
    supply = table[2**30][3]-table[2**26][3]
    assert table[2**26][3] == 494_894+494_856
    height_bits = 2*K_BITS+1
    needed = (height_bits+INDEX_BITS)//26
    coordinates = 347_000
    assert supply > needed
    assert supply-height_bits//26 >= 2*coordinates
    assert INDEX_BITS-23 > 33
    assert 2*2**30*2 < 2**33
    side_bits = INDEX_BITS//2
    product_bits = 120*coordinates
    assert product_bits < side_bits
    # A factor 2^65 for transition charging, 4 for wrap and boundary,
    # 4 for CRT fiber rounding, and 3 for the query translation.
    loss_bits = 24+65+2+2+2
    assert coordinates-loss_bits > 300_000
    print("Inert supply, crude combined divisor count, side and product bit ceilings",
          supply, needed, side_bits, product_bits)
    print("Strict lower exponent on query rank", coordinates-loss_bits)


if __name__ == "__main__":
    start = process_time()
    steps()
    templates()
    target()
    lines()
    print("Process CPU beyond imports", process_time()-start)
