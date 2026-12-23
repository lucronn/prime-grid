"""Common-period folding, winding jets and independent local square filters."""

from collections import Counter
from itertools import product
from math import gcd, isqrt, prod
from random import Random
from time import process_time

import numpy as np

from cf_sieve import prime_quotients
from primitive import divide
from quadratic_line_affine_moments import gray
from quadratic_line_bch import linear
from quadratic_line_cubes import INDEX_BITS, W, first_term
from quadratic_line_fourth import even_lines
from quadratic_line_start import K_BITS
from quadratic_theta_block import theta
from structure import primes_through


SMALL = (5, 7, 11, 13, 17, 19, 23)


def half_periods():
    stats = Counter()
    moduli = sorted(set(range(3, 128, 2)) | {2**n-1 for n in range(2, 12)})
    for m in moduli:
        squares = np.arange(1, m, 2, dtype=np.int64)**2 % m
        half = np.bincount(squares, minlength=m) % 2
        complete = np.bincount(np.arange(m)**2 % m, minlength=m) % 2
        assert complete[0] == 1 and not np.any(complete[1:])
        double = np.bincount(2*squares % m, minlength=m) % 2
        terms = (squares[:, None]+8*squares) % m
        ninth = np.bincount(terms.ravel(), minlength=m) % 2
        if 2 in squares:
            assert np.array_equal(half, double) and np.array_equal(half, ninth)
        else:
            stats["ninth failures"] += int(not np.array_equal(half, ninth))
        n = m.bit_length()
        if m == 2**n-1 and n % 2:
            assert 2**(n+1) % m == 2
            for d in range(1, m):
                if gcd(d, m) == 1:
                    assert not ninth[-2*d*d % m]
                    stats["unit slopes"] += 1
        stats["periods"] += 1
        stats["residues"] += m
    assert stats["ninth failures"]
    print("Cyclic checks", dict(stats))


def square_mask(m, t):
    """Binary square filter and the number of nonzero cyclic Fourier values."""
    squares = {i*i % m for i in range(m)}
    values = [(t*t+72*j) % m in squares for j in range(m)]
    a = (1 << m)+1
    b = sum(int(hit) << i for i, hit in enumerate(values))
    while b:
        a, b = b, divide(a, b)[1]
    return values, m-(a.bit_length()-1)


def filter_checks():
    stats = Counter()
    for p in primes_through(127):
        if p <= 3:
            continue
        squares = {z*z % p for z in range(p)}
        for shift in range(p):
            count = sum((x*x+shift) % p in squares for x in range(p))
            predicted = p if not shift else (p-1)//2+int(-shift % p in squares)
            assert count == predicted
            stats["local shifts"] += 1
            stats["exceptional shifts"] += count > (p+1)//2
        values, support = square_mask(p, 11)
        assert sum(values) == (p+1)//2 and support >= (p-1)//2
        stats["prime spectra"] += 1
    for primes in ((5, 7), (5, 11), (7, 11), (11, 13), (5, 7, 11)):
        m = prod(primes)
        values, support = square_mask(m, 11)
        assert support == prod(square_mask(p, 11)[1] for p in primes)
        assert sum(values) == prod((p+1)//2 for p in primes)
        squares = {j*j % m for j in range(m)}
        for k in range(m):
            shift = 72*127*k
            count = sum(((11+18*i)**2+shift) % m in squares for i in range(m))
            cap = prod(p if shift % p == 0 else (p+1)//2 for p in primes)
            assert count <= cap
            stats["CRT shifts"] += 1
        stats["product spectra"] += 1
    print("Square filters", dict(stats))


def index(t, i):
    return i*(t+9*i)//2


def lines():
    yield from even_lines()
    t = first_term(1)
    for a in (31, 127, 511, 2047, 8191):
        size = 1+((a-1)//2-t)//18
        yield a, 1, t, 1 << (size.bit_length()-1)
    for a, z in ((2047, 2), (8191, 2), (8191, 4)):
        t = first_term(z)
        size = 1+(isqrt((a*a-1)//2)//z-t)//18
        yield a, z, t, 1 << (size.bit_length()-1)


def annulus(a, z, t, period, stats):
    n0 = a*a-2*(z*t)**2
    step = 144*z*z
    upper = index(t, period-1)
    table = np.zeros(upper+1, dtype=np.uint8)
    xs = np.arange(1, a, 2, dtype=np.int64)**2
    # One cyclic product before any annulus filter, used as a negative control.
    folded = np.bincount(xs % a, minlength=a) % 2
    for y in range(1, isqrt((n0-1)//8)+1, 2):
        gap = n0-8*y*y-xs
        valid = gap[(gap >= 0) & (gap <= step*upper)]
        positions = valid[valid % step == 0]//step
        table[positions] ^= 1  # Distinct x at one y give distinct indices.
        stats["coordinate probes"] += len(xs)
        stats["annulus points"] += len(positions)
    actual = []
    for i in range(period):
        n = a*a-2*(z*(t+18*i))**2
        assert n == n0-step*index(t, i)
        bit = sum(y % 2 for _, y in theta(n)) % 2
        assert bit == table[index(t, i)]
        stats["missed before projection"] += int(folded[n % a] != bit)
        actual.append(bit)
    stats["labels"] += period
    stats["annulus entries"] += len(table)
    return table, actual


def jets(table, a, width):
    """A ring of odd residues with a truncated (1+T)-winding coordinate."""
    rows = np.zeros((a, width), dtype=np.uint8)
    for j in np.flatnonzero(table):
        wind, residue = divmod(int(j), a)
        field = wind % width
        for order in range(field+1):
            if not order & ~field:
                rows[residue, order] ^= 1
    return rows


def recover(rows, j):
    a, width = rows.shape
    wind, residue = divmod(j, a)
    # Multiply by (1+T)^(-wind-1), then read degree width-1.
    exponent = (-wind-1) % width
    return sum(int(rows[residue, width-1-i]) for i in range(width)
               if not i & ~exponent) % 2


def replay():
    stats = Counter()
    failures, aliases = [0]*8, [0]*8
    rng = Random(20261218)
    for a, z, t, period in lines():
        table, actual = annulus(a, z, t, period, stats)
        if z == 1:
            assert not table.any()
        if z == 4:
            assert table.any()
        targets = [index(t, i) for i in range(period)]
        width = 1 << ((len(table)-1)//a).bit_length()
        full = jets(table, a, width)
        labels = [recover(full, j) for j in targets]
        assert labels == actual
        if width > 1:
            short = jets(table, a, width//2)
            stats["short errors"] += sum(recover(short, j) != bit
                                          for j, bit in zip(targets, labels))
        mask = np.ones(len(table), dtype=bool)
        prefix_aliases = []
        for choice in range(8):
            if choice:
                p = SMALL[choice-1]
                squares = np.zeros(p, dtype=bool)
                squares[np.arange(p)**2 % p] = True
                mask &= squares[(t*t+72*np.arange(len(table))) % p]
            assert np.all(mask[targets])
            live = np.bincount(np.flatnonzero(mask) % a, minlength=a)
            parities = np.bincount(np.flatnonzero(mask & (table != 0)) % a, minlength=a) % 2
            errors = sum(int(parities[j % a] != bit) for j, bit in zip(targets, labels))
            extra = sum(int(live[j % a])-1 for j in targets)
            failures[choice] += errors
            aliases[choice] += extra
            prefix_aliases.append((extra, errors))
        print("Line A,Z,t,period,rows,width, raw/final aliases and errors",
              a, z, t, period, len(table), width, prefix_aliases[0], prefix_aliases[-1])
        if period <= 4:
            seeds = product(range(period), repeat=4)
        else:
            seeds = [tuple(rng.randrange(period) for _ in range(4)) for _ in range(12)]
        for offset, *cols in seeds:
            direct = 0
            request = np.zeros_like(full)
            for v in range(8):
                i = offset ^ linear(cols, gray(v))
                direct ^= actual[i]
                wind, residue = divmod(targets[i], a)
                request[residue, wind] ^= 1
                bit = 0
                for r, w in zip(*np.nonzero(request)):
                    bit ^= recover(full, int(r+w*a))
                assert bit == direct
                stats["joint queries"] += 1
    assert failures[0] and stats["missed before projection"] and stats["short errors"]
    assert all(before >= after for before, after in zip(aliases, aliases[1:]))
    for width in (1, 2, 4, 8):
        table = np.zeros(31*width+1, dtype=np.uint8)
        table[0] = table[-1] = 1
        assert not jets(table, 31, width).any()
        assert recover(jets(table, 31, 2*width), 0) == 1
    print("All alias totals", aliases, "parity errors", failures)
    print("Joint replay", dict(stats))


def target():
    counts, _ = prime_quotients(24)
    primes = 750_000
    supply = counts[2**24]-counts[2**20]
    assert supply >= primes and 24*primes < INDEX_BITS
    # 4 R² ≤ H < 4.5 R² and 3·2^(n-2) < A < 2^n.
    n = 2*K_BITS+1
    gap = 2*INDEX_BITS-n
    width_bits = gap+3
    assert width_bits == 680_802
    short_bits = gap+1-(W.bit_length()-1)
    assert short_bits == 680_777
    exceptions = width_bits//20
    # The small relative loss is at most exp(750000/2^20)<4.
    assert primes < 2**20
    exponent = width_bits+1+23+1+2-(primes-exceptions)
    assert exponent < -35_000
    live_bits = 2*INDEX_BITS+2-primes-1
    modes_bits = 19*primes
    print("Prime supply, mask primes, exceptional cap, alias log2 upper",
          supply, primes, exceptions, exponent)
    print("Jet width, generic short failure, masked rows, spectral support exponents",
          width_bits, short_bits, live_bits, modes_bits)


if __name__ == "__main__":
    start = process_time()
    half_periods()
    filter_checks()
    replay()
    target()
    print("Process seconds", process_time()-start)
