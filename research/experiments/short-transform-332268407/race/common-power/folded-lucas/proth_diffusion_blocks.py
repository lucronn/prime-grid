"""Exact finite controls and integer budget checks for structured signed sampling."""

import os

for setting in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
                "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[setting] = "1"

from fractions import Fraction
from math import comb, isqrt
from random import Random
from time import process_time

import numpy as np


PRIMES = (353, 641, 11777, 40961, 59393, 163841)
BLOCK = 127
SQRT_P_BITS = 166_096_376


def krawtchouk(x, n, degree):
    """K_j at signed sum x from the elementary symmetric polynomial recurrence."""
    values = [Fraction(1), Fraction(x)]
    for j in range(1, degree):
        values.append((x*values[j]-(n-j+1)*values[j-1])/(j+1))
    return values


def kernel_check(n, m):
    degree = 2*m
    zeros = krawtchouk(0, n, degree)
    weights = [zeros[j]/comb(n, j) for j in range(degree+1)]
    normalizer = sum(x*y for x, y in zip(zeros, weights))
    # Verify Q(x²) has unit constant and xQ(x²) is proportional to K_{2m+1}.
    ratio = None
    second = Fraction(0)
    for k in range(n+1):
        x = 2*k-n
        values = krawtchouk(x, n, degree+1)
        q = sum(a*b for a, b in zip(values, weights))/normalizer
        if ratio is None:
            ratio = x*q/values[-1]
        assert x*q == ratio*values[-1]
        second += comb(n, k)*q*q
    assert second*normalizer == 2**n
    lower = Fraction((2*m+1)*comb(2*m, m), 4**m)
    assert normalizer >= lower
    return n+1


def budget_checks():
    for m, bits in ((8, 10_000_000), (9, 9_000_000), (20, 4_000_000), (1_000_000, 72)):
        d = 4*m
        # (T+1)^(2m) * (1+2*3^(2m)) * (4d+2) / sqrt(p)
        log_error = 2*m*(bits+1) + 4*m+2 + (4*d+2).bit_length() - SQRT_P_BITS
        assert log_error < -4_000_001 and bits+3-2*SQRT_P_BITS < -4_000_001
        if m == 1_000_000:
            assert isqrt(m)**2 == m
            error = Fraction(2*isqrt(m), 2*m+1)
        else:
            error = Fraction(4**m, (2*m+1)*comb(2*m, m))
        print("m, log2 address cap, error exponent, alignment before tiny error",
              m, bits, log_error, float((1+error)/2))
    queries = 330_000_000
    assert queries//2 + (4*queries+2).bit_length()-SQRT_P_BITS < -1_000_001
    tests = sum(kernel_check(n, m) for n, m in
                ((17, 8), (18, 8), (19, 9), (50, 9), (127, 9), (128, 9), (127, 20)))
    print("Rational kernel checks", tests)


def characters(p):
    assert p % 24 == 17 and all(p % j for j in range(2, isqrt(p)+1))
    chi = np.full(p, -1, dtype=np.int8)
    x = np.arange(1, (p+1)//2, dtype=np.int64)
    chi[x*x % p] = 1
    chi[0] = 0
    return chi


def orbit_checks(p):
    chi = characters(p)
    imaginary = next(i for i in range(p) if i*i % p == p-1)
    assert chi[imaginary] == 1
    checks = 0
    for c in (1, 3):
        for t in range(1, (p+1)//2):
            z = c*t*t % p
            votes = [int(chi[s])*int(chi[(z*s*s-1) % p]) for s in range(p)]
            special = imaginary*pow(t, -1, p) % p
            assert z*special*special % p == p-c and votes[special] == chi[t]
            orbits = set()
            for s in range(1, p):
                r = pow(z*s, -1, p)
                assert votes[s] == votes[p-s] == votes[r] == votes[p-r]
                if votes[s]:
                    orbits.add(min(s, p-s, r, p-r))
                checks += 1
            assert len(orbits) == (p-1)//4
    return checks


def paired_block(p):
    used = {1}
    for s in range(2, (p+1)//2):
        r = pow(s, -1, p)
        r = min(r, p-r)
        if r != s and s not in used and r not in used:
            used.update((s, r))
        if len(used) == BLOCK:
            return sorted(used)
    raise AssertionError("Too few reciprocal pairs")


def alignment(p, chi, addresses):
    assert len(set(addresses)) == BLOCK and max(addresses) <= (p-1)//2
    t = np.arange(1, (p+1)//2, dtype=np.int64)
    target = chi[t]
    rates = []
    for c in (1, 3):
        labels = c*t*t % p
        score = np.zeros(len(t), dtype=np.int16)
        for s in addresses:
            score += chi[s]*chi[((s*s % p)*labels-1) % p]
        # Ties earn half a correct answer. Grant the better orientation on each coset.
        total = int(np.sum(target*np.sign(score)))
        rates.append((1+abs(total)/len(t))/2)
    return rates


def run():
    start = process_time()
    budget_checks()
    print("Inverse checks", sum(orbit_checks(p) for p in (17, 41, 89, 113, 137)))
    rng = Random(20261222)
    for p in PRIMES:
        chi = characters(p)
        blocks = (range(1, BLOCK+1), paired_block(p), rng.sample(range(1, (p+1)//2), BLOCK))
        scores = [alignment(p, chi, block) for block in blocks]
        print(p, [[round(rate, 7) for rate in row] for row in scores], flush=True)
    print("CPU seconds", process_time()-start)


if __name__ == "__main__":
    run()
