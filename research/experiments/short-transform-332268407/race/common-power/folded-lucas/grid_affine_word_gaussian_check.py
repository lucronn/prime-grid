"""Recheck the EFF digit boundary, trial division and the cost of a shared test."""
from itertools import combinations
from math import exp, expm1, gcd, isqrt, log, log1p, prod
from statistics import median
from time import process_time

import numpy as np
from flint import ctx, fmpz
from gmpy2 import mpz, powmod

from grid_affine_word_gaussian import FIRST, LAST, digit_count
from grid_affine_word_gaussian_orbit import A, B, P, label, prime_product
from grid_strip_holdout import small_primes


LIMIT = 1 << 28
CASES = ((FIRST, B), (FIRST, A), (FIRST+3, B), (FIRST+3, A), (LAST, A))


def boundary():
    """Check the two shifts omitted when requiring strictly over 100M digits."""
    assert A == 1 + ((1 + (5 << 9)) << 45) and B == 1 << 55
    for offset, digits in enumerate((99_999_999, 100_000_000, 100_000_000,
                                     100_000_001, 100_000_002)):
        h = FIRST-1+offset
        assert digit_count(P-1, h) == digit_count(P, h) == digits
    assert digit_count(P, LAST) == 100_000_043
    # Known exclusions across all signs and both orientations at the boundary.
    controls = ((5, 5, None, None), (3709, 41, 5, 5),
                (13, 7, 5, 5), (5, 5, None, None))
    for h, row in enumerate(controls, FIRST):
        for r, p in zip((-A, -B, B, A), row, strict=True):
            if p is None:
                assert (h, r) in CASES
            else:
                assert fmpz(p).is_prime()
                assert (1+2*r*pow(2, h, p)+P*pow(2, 2*h, p)) % p == 0
    print("Screened (shift, real coefficient, digits)",
          [(h, r, digit_count(P, h)) for h, r in CASES])


def prime_blocks():
    """Segmented sieve in bounded memory, independent of the rotation masks."""
    width = 1 << 20
    base = list(small_primes(isqrt(LIMIT)))
    for start in range(0, LIMIT, width):
        flags = np.ones(width, dtype=bool)
        if start == 0:
            flags[:2] = False
        for p in base:
            if p*p >= start+width:
                break
            first = max(p*p-start, -start % p)
            flags[first::p] = False
        yield start + np.flatnonzero(flags)


def trial_check():
    count = 0
    log_correction = 0.0
    for primes in prime_blocks():
        count += len(primes)
        log_correction -= float(np.log1p(-1.0/primes).sum())
        x = np.ones_like(primes)
        for bit in bin(FIRST)[2:]:
            x = x*x % primes
            if bit == "1":
                x = 2*x % primes
        # All products of reduced coordinates and their sum fit in int64.
        a, b = A % primes, B % primes
        current = FIRST
        for h, r in CASES:
            while current < h:
                width = min(24, h-current)
                x = (x << width) % primes
                current += width
            real, imag = (a, b) if r == A else (b, a)
            u = (1+real*x) % primes
            v = imag*x % primes
            hits = primes[(u*u+v*v) % primes == 0]
            assert not hits.size, (h, r, hits)
    assert count == 14_630_843
    print("Trial primes per candidate, cutoff", count, LIMIT)
    return exp(log_correction)


def reference_odds(correction):
    """Apply the rotation grid's independent model at this deeper cutoff."""
    rates = [correction/(log(P)+2*h*log(2)) for h, _ in CASES]
    at_least_one = -expm1(sum(log1p(-p) for p in rates))
    print("Generic model only, correction, chance, reciprocal",
          correction, at_least_one, 1/at_least_one)


def pair_check():
    """A common divisor must divide the elimination constant as well."""
    for (h, r), (j, s) in combinations(CASES, 2):
        k = 1 << (j-h)
        # k² times the first norm minus the second is u*2^h + v.
        u, v = 2*k*(k*r-s), k*k-1
        bound = u*u-2*r*u*v+P*v*v
        assert bound > 0
        x = pow(2, h, bound)
        assert gcd(bound, 1+2*r*x+P*x*x, 1+2*s*k*x+P*(k*x)**2) == 1
    print("All ten candidate pairs coprime")


def timings():
    """Rotate execution order and check each answer before taking medians."""
    for a, b, shifts in ((90_923, 128, (79, 115)), (A, B, (531, 603)),
                         (A, B, (2059, 2131)), (A, B, (4027, 4099))):
        numbers = [mpz(label(h, a, b)) for h in shifts]
        truth = prod(n for n in numbers if fmpz(int(n)).is_prime())

        def euler():
            return prod(n for n in numbers if powmod(3, n//2, n) == n-1)

        def separate():
            return prod(prime_product([h], a, b) for h in shifts)

        def together():
            return prime_product(shifts, a, b)

        methods = (euler, separate, together)
        times = {method: [] for method in methods}
        for i in range(3):
            for method in methods[i:]+methods[:i]:
                started = process_time()
                result = method()
                times[method].append(process_time()-started)
                assert result == truth
        print("Shifts, prime product bits, median CPU milliseconds", shifts,
              truth.bit_length(), {m.__name__: round(1000*median(times[m]), 4) for m in methods})


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    boundary()
    correction = trial_check()
    pair_check()
    reference_odds(correction)
    timings()
