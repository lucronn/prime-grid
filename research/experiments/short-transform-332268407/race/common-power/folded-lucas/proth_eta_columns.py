"""Replay paired dyadic columns for the large-divisor parity tables."""

from math import isqrt
from random import Random
from statistics import median
from time import process_time

from flint import fmpz

from proth_eta_histogram import (COUNT, EXPONENT, MODULI, LocalBins, combine,
                                 direct, pack)


def floor_sum(n, modulus, slope, intercept):
    """Sum floor((slope*t+intercept)/modulus) for 0 <= t < n."""
    total = 0
    while True:
        linear, slope = divmod(slope, modulus)
        constant, intercept = divmod(intercept, modulus)
        total += n*(n-1)//2*linear + n*constant
        n, intercept = divmod(n*slope+intercept, modulus)
        if not n:
            return total
        modulus, slope = slope, modulus


def positions(limit, alpha, beta, shift, width, upper):
    """Screen i=1..limit by a short cyclic arc, then enumerate flagged indices."""
    slope = alpha >> shift
    offset = beta >> shift
    lower = -limit if shift else 0
    if upper-lower >= width:
        yield from range(1, limit+1)
        return
    hits = (floor_sum(limit, width, slope, slope+offset-lower)
            - floor_sum(limit, width, slope, slope+offset-upper))
    if hits:
        for i in range(1, limit+1):
            if (slope*i+offset-lower) % width < upper-lower:
                yield i


def grouped(m, size, seeds=None, word_bits=64):
    """Emit (smaller divisor, label) pairs from both signs of each seed."""
    power = m//2
    q = 1 << power
    d = 2*q
    cut = 3*size
    assert m % 2 == 1 and 1 < cut < q
    bound = 2*cut
    limit = isqrt(bound)
    shift = max(0, power+1-word_bits)
    width = d >> shift
    upper = ((bound-1) >> shift)+1
    gate = (cut*d).bit_length()+2
    if seeds is None:
        seeds = range(1, q//2, 2)
    for x in seeds:
        z = pow(x, -1, q)
        k = (x*z-1) >> power
        alpha = (q-z*z) % d
        beta = (q*(k & 1)-k*z) % d
        for residue, inverse, carry, start in (
                (x, z, k, beta),
                (q-x, q-z, q-x-z+k, (alpha-beta-1) % d)):
            # The i=0 case admits larger j. Drop it cheaply if residue*j
            # alone already exceeds the product budget after division by q.
            if (residue > cut and (start or inverse > residue)
                    and residue.bit_length()+start.bit_length() < gate):
                h = (carry+residue*start) >> (power+1)
                if h < cut and h % 3 == 2:
                    yield residue, h//3
            for i in positions(limit, alpha, start, shift, width, upper):
                j = (alpha*i+start) % d
                if j >= bound or j < i or (j == i and inverse <= residue):
                    continue
                h = (carry+residue*j+inverse*i+q*i*j) >> (power+1)
                if h < cut and h % 3 == 2:
                    yield residue+q*i, h//3


def direct_pairs(m, size, seeds=None):
    """One inverse of W modulo each candidate smaller divisor coprime to 6."""
    w = 1 << m
    cut = 3*size
    stop = isqrt(1+w*(cut-1))
    if seeds is None:
        candidates = (a for r in (1, 5)
                      for a in range(cut+1+(r-cut-1) % 6, stop+1, 6))
    else:
        q = 1 << (m//2)
        candidates = (a for x in seeds for y in (x, q-x)
                      for a in range(y, stop+1, q) if a > cut and a % 3)
    for a in candidates:
        h = a-pow(w, -1, a)
        if h < cut and h % 3 == 2 and a*a < 1+w*h:
            yield a, h//3


def factor_pairs(m, size):
    """Independent unordered factor pairs, including the small side."""
    for t in range(size):
        n = 1+((2+3*t) << m)
        divisors = [1]
        for prime, exponent in fmpz(n).factor():
            powers = [int(prime)**j for j in range(int(exponent)+1)]
            divisors = [a*b for a in divisors for b in powers]
        for a in divisors:
            if a*a < n:
                yield a, t


def complete(m, bits):
    size = 1 << bits
    all_pairs = list(factor_pairs(m, size))
    large = sorted((a, t) for a, t in all_pairs if a > 3*size)
    small = [t for a, t in all_pairs if a < 3*size]
    assert sorted(direct_pairs(m, size)) == large
    assert sorted(grouped(m, size, word_bits=8)) == large
    pairs = list(grouped(m, size))
    assert sorted(pairs) == large
    bins = [LocalBins(m, q) for q in MODULI]
    for a, t in pairs:
        b, remainder = divmod(1+((2+3*t) << m), a)
        assert not remainder and 3*size < a < b
        for table in bins:
            table.add(a, b)
    rows = tuple(table.row(len(pairs) % 2) for table in bins)
    assert rows == direct(t for _, t in large)
    full = combine(direct(small), rows)
    assert full == direct(t for _, t in all_pairs)
    print("Complete", m, bits, "tail pairs", len(large), "packed", pack(full).hex())


def check_arcs():
    rng = Random(2285)
    for _ in range(2000):
        d = 1 << rng.randrange(4, 100)
        shift = max(0, d.bit_length()-1-rng.randrange(4, 65))
        width = d >> shift
        alpha, beta = rng.randrange(d), rng.randrange(d)
        bound = rng.randrange(1, d)
        limit = rng.randrange(1, 102)
        upper = ((bound-1) >> shift)+1
        found = set(positions(limit, alpha, beta, shift, width, upper))
        exact = {i for i in range(1, limit+1) if (alpha*i+beta) % d < bound}
        assert exact <= found
        if not shift:
            assert exact == found


def check_budget():
    u = isqrt(6*COUNT)
    assert u == 20_066 and 2*COUNT*3 < 1 << 29
    assert EXPONENT//2-2 == 166_096_401
    # Three odd classes and pi²/4 < 5/2. Absorb the Weyl error into 2^-60.
    assert (u+2)*2**49 < 2**64
    assert 3*5*u*(2**12+1) < 2*2**30
    assert 3*5*u*u*(2**12+1) < 2*2**44


def planted():
    # 4v^4+1 with the same m mod 4 as the prize and i = 19599.
    m = 259
    v = 70 << ((m+1)//4)
    a = 2*v*v-2*v+1
    t = (8*70**4-2)//3
    assert a*(2*v*v+2*v+1) == 1+((2+3*t) << m)
    seeds = [2*v-1]
    expected = sorted(direct_pairs(m, COUNT, seeds))
    assert (a, t) in expected and sorted(grouped(m, COUNT, seeds)) == expected
    print("Planted", m, "label", t, "index", a >> (m//2))


def timed(method, m, size, seeds, repeats):
    samples = []
    for _ in range(3):
        start = process_time()
        for _ in range(repeats):
            rows = direct(t for _, t in method(m, size, seeds))
        samples.append((process_time()-start)/repeats)
    return median(samples), rows


def benchmark():
    rng = Random(100_000_000)
    seeds = [rng.randrange(1, 1 << 128, 2) for _ in range(2)]
    for m, size, selection in ((29, 512, None), (259, COUNT, seeds)):
        plain, baseline = timed(direct_pairs, m, size, selection, 1)
        shared, result = timed(grouped, m, size, selection, 1 if selection is None else 500)
        assert baseline == result
        print("Timing", m, "direct", round(plain, 6), "grouped", round(shared, 8),
              "CPU seconds, ratio", round(plain/shared, 2))


if __name__ == "__main__":
    check_arcs()
    check_budget()
    for case in ((13, 3), (17, 4), (21, 6), (25, 7), (27, 8), (29, 9)):
        complete(*case)
    planted()
    benchmark()
