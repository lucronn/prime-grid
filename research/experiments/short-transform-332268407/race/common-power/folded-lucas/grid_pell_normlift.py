"""Real cyclotomic norms, inverted on an entire Pell candidate grid."""
from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import ceil, comb, exp, expm1, factorial, fsum, log, log1p
from time import process_time

import numpy as np
from flint import ctx, fmpz_mod_poly_ctx, fmpz_poly

from grid_norm_twopair import graeffe
from grid_pell_six import FIRST, S, WIDTH, forms, prime_pixels, scan

LEVEL = 2*S-1
BITS = 71
U64 = fmpz_mod_poly_ctx(1 << 64)
EXPECTED = "d407ea9469e910631d4e1d38de4be378966bbdb5cba42e451b156b6327e17c2d"


def log_term(n, d, precision, residue=0, interval=None):
    """One polynomial in x, j=3x+residue, within a fixed interval."""
    total = fmpz_poly()
    for k in range(n+1):
        slope = n-2*k
        for a in range(n+1):
            offset = n+a+slope*residue
            # The interval gives ceil(E/L), with L=2^(m-1) = 1 mod 3.
            if interval is None:
                ceiling = int(slope >= 0)
            else:
                j, width = interval
                ceiling = -((-(n+a+slope*j))//width)
            t = ceiling+(offset-ceiling) % 3
            weight = (-1)**((t+a) % 2)*comb(n, k)*comb(n, a)
            part = fmpz_poly([weight])
            for r in range(1, n):
                part *= fmpz_poly([3*r-offset, -3*slope])
            total += part
    denominator = 8*factorial(n)*3**(n-1)
    power = denominator & -denominator
    numerator = -(-16*d)**n
    assert numerator % power == 0
    scale = numerator//power * pow(denominator//power, -1, 1 << precision)
    return total*scale


def normalized(d, precision):
    """Polynomial for the shifted signed norm, valid for precision < m."""
    assert d % 2 and precision >= 8
    modulus = 1 << precision
    first, second = (log_term(n, d, precision) for n in [1, 2])
    assert (int(first[0])+8*d) % modulus == 0 and first.degree() == 0
    assert (int(second[0])*3+128*d*d) % modulus == 0
    assert (int(second[1])-128*d*d) % modulus == 0
    total = first+second
    for n in range(3, (precision+1)//3+1):
        term = log_term(n, d, precision)
        assert all(c % 256 == 0 for c in term.coeffs())
        total += term
    return fmpz_poly([int(c) % modulus for c in total.coeffs()])


def maps(d):
    """Invert F=(normalized+8d)/128 over the entire 64-bit coefficient ring."""
    shifted = normalized(d, BITS)+8*d
    assert all(c % 128 == 0 for c in shifted.coeffs())
    forward = U64([int(c)//128 for c in shifted.coeffs()])
    x = U64([0, 1])
    inverse = x-forward[0]
    # Lift modulo 2, 4, 16, ..., 2^64. Check the *untruncated* identities below.
    length = 65
    cutoff = x**length
    derivative = forward.derivative()
    for _ in range(6):
        residual = forward.compose_mod(inverse, cutoff)-x
        linear = derivative.compose_mod(inverse, cutoff)
        inverse = (inverse-residual*linear.inverse_series_trunc(length)).truncate(length)
    assert forward.compose(inverse) == inverse.compose(forward) == x
    return [list(map(int, p.coeffs())) for p in (forward, inverse)]


def vector_eval(coefficients, values):
    result = np.full_like(values, coefficients[-1])
    for c in reversed(coefficients[:-1]):
        result *= values
        result += np.uint64(c)
    return result


def direct_checks():
    half = Fraction(1, 2)
    checks = 0
    for d in (3, 11):
        polynomial = normalized(d, BITS)
        for m in (11, 13, 17, 23, 31, 51, 73, 97):
            precision = min(BITS, m-1)
            degree = (precision+1)//3
            for x in (degree+1, degree+2, 2*degree+5):
                j = 3*x
                assert 2*degree < j and degree*(j+2) < 1 << (m-1)
                predicted = 1+(int(polynomial(x)) << m)
                actual = -graeffe(m, precision, j, half, 8*d)
                assert (actual-predicted) % (1 << (m+precision)) == 0
                checks += 1
    print("Separate modular norm checks", checks)


def all_intervals():
    """Check every exponent at reduced level, including changes of sign."""
    m = 11
    precision = m-1
    width = 1 << precision
    degree = (precision+1)//3
    pieces = {}
    counts = Counter()
    for j in range(2, width//2):
        residue = j % 3
        near = any(min((q*j) % width, (-q*j) % width) <= 2*degree
                   for q in range(1, degree+1))
        for d in (3, 11):
            key = d, residue, tuple(-((-(n+a+(n-2*k)*j))//width)
                                    for n in range(1, degree+1)
                                    for k in range(n+1) for a in range(n+1))
            if key not in pieces:
                pieces[key] = sum(log_term(n, d, precision, residue, (j, width))
                                  for n in range(1, degree+1))
            polynomial = pieces[key]
            predicted = 1+(int(polynomial(j//3)) << m)
            actual = -graeffe(m, precision, j, Fraction(1, 2), 8*d)
            assert (actual-predicted) % (1 << (m+precision)) == 0
            counts[near] += 1
            if near:
                continue
            if residue:
                # Neither residue matches -8h, which is 40 modulo 64.
                assert polynomial[0] % 64 == (8*d if residue == 1 else 0) % 64
                assert polynomial[0] % 64 != (-8*11) % 64
                assert all(c % 64 == 0 for c in polynomial.coeffs()[1:])
            else:
                assert polynomial[1] % 256 == 128
                assert all(c % 256 == 0 for c in polynomial.coeffs()[2:])
    print("All exponents, interior and near a boundary", counts[False], counts[True])


@cache
def totient_sum(n):
    """Count reduced Farey intervals, grouping indices by floor(n/i)."""
    total = n*(n+1)//2
    start = 2
    while start <= n:
        quotient = n//start
        stop = n//quotient
        total -= (stop-start+1)*totient_sum(quotient)
        start = stop+1
    return total


def bounds():
    # The first interval has space for one full cycle, even at this precision.
    precision = LEVEL-21
    cutoff = (precision+1)//3
    assert 3*cutoff+1 < 1 << (LEVEL+6-precision)
    assert (cutoff*(3*cutoff+2)).bit_length() < precision-7
    print("Guaranteed local match bits", LEVEL+precision)
    # For a smaller lift, the two-logarithm estimate rules out equality.
    short = 11_073_000
    assert 10*short+90 < LEVEL-4
    assert 13*8_500_000+100 < LEVEL
    assert LEVEL < 1 << 27
    print("Guaranteed false full match with this many matching low bits", LEVEL+short)
    cutoff = LEVEL//3
    assert 3*cutoff > 128
    assert totient_sum(100) == 3044
    assert 3*cutoff < 1 << 27
    print("Farey intervals per target", totient_sum(cutoff)//2)
    assert (12*(88*(FIRST+10*(WIDTH-1))**2)**6).bit_length() < LEVEL


def grid():
    limit = 1 << 22
    primes = prime_pixels(limit)
    points = forms(limit)
    flags = scan(primes, points, S, FIRST, WIDTH, limit)
    assert sha256(flags).hexdigest() == EXPECTED
    live = np.frombuffer(flags, dtype=np.uint8)
    print("Viewer primes, labels, survivors", len(primes), len(live), int(live.sum()))
    survival = exp(fsum(log1p(-6/p) for p in primes if p in points))
    for constant in (6.76698265, 6.76702005):
        rate = constant/survival/(100_000_001*log(10))
        trials = ceil(log(0.5)/log1p(-rate))
        print("Modeled trials, seconds, batch probability", trials, 365*86400/trials,
              -expm1(int(live.sum())*log1p(-rate)))
    del points
    start = process_time()
    polynomials = {d: maps(d) for d in (3, 11)}
    for d, (forward, inverse) in polynomials.items():
        print("d, forward and inverse degree", d, len(forward)-1, len(inverse)-1)
    prepared = process_time()
    # x is the returned word plus 2^64. This puts j=3x inside the first interval.
    cutoff = (BITS+1)//3
    assert LEVEL % 2 and LEVEL > BITS and 2*cutoff < 3 << 64
    assert (cutoff*((3 << 65)+2)).bit_length() < LEVEL
    count = np.zeros((2, 2), dtype=np.int64)
    digest = sha256()
    examples = {}
    chunk = 1 << 16
    for start_index in range(0, WIDTH, chunk):
        stop = start_index+chunk
        u = FIRST+10*np.arange(start_index, stop, dtype=np.uint64)
        square = u*u
        # 11*u² is up to 65 bits. Extract its two digits without overflow.
        low = 11*(square % 16)
        high = 11*(square >> 4)+(low >> 4)
        d_values = low % 16
        seen = live[start_index:stop]
        words = np.empty_like(u)
        for row, (d, (direct, inverse)) in enumerate(polynomials.items()):
            choose = d_values == d
            subsample = seen[choose]
            count[row] += np.bincount(subsample, minlength=2)
            # The target is (d-h)/16 modulo 2^64.
            query = np.negative(high[choose])
            roots = vector_eval(inverse, query)
            assert np.array_equal(vector_eval(direct, roots), query)
            words[choose] = roots
        for state in (0, 1):
            if state not in examples:
                idx = int(np.flatnonzero(seen == state)[0])
                examples[state] = start_index+idx, int(d_values[idx]), int(words[idx])
        digest.update(words.astype("<u8", copy=False).tobytes())
    assert count.sum() == WIDTH and count[:, 1].sum() == 8_357_520
    print("d rows 3,11, columns composite and survivor", count.tolist())
    assert digest.hexdigest() == "2212181c9c7cb80340f6e41c3702b7b05e7a179581592eb1744de66e839a7dfb"
    print("Shifted exponent words SHA-256", digest.hexdigest())
    print("Prepare and apply with verification, CPU s", prepared-start, process_time()-prepared)
    for state, (i, d, word) in examples.items():
        u = FIRST+10*i
        x = (1 << 64)+word
        h = 11*u*u
        assert (int(normalized(d, BITS)(x))+8*h) % (1 << BITS) == 0
        print("survives, index, d, j", state, i, d, 3*x)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    bounds()
    direct_checks()
    all_intervals()
    grid()
