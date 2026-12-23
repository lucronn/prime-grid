"""Measure a Fourier coefficient of multiplication diffusion and a shared finite window."""

from collections import Counter
from functools import lru_cache
from math import comb, gcd, prod
from statistics import median
from time import process_time

from flint import arb, ctx, fmpz, fmpz_poly

from proth_cm58wrapbitlength import D, recover
from proth_cm58wrapchirp import WITNESSES
from proth_cm58wrapmoment import GROUPS, HIGH, M, N, multiplier, parts, proth, short_pools


def logbits(x):
    return arb(x).log() / arb(2).log()


def rounded(x):
    return int((x + arb(1)/2).floor().unique_fmpz())


def residues():
    """Direct cosine sum, and two polynomial averages checked as integer identities."""
    tested = 0
    for n in [*range(3, 128, 2), 135, 169, 225, 243, 315]:
        factors = parts(n)
        spectrum = arb(0)
        moments = [Counter(), Counter()]
        for x in range((n+1)//2):
            g = gcd(n, x)
            if g == 1:
                continue
            copies = 1 if x == 0 else 2
            spectrum += copies * logbits(g) * (arb.pi() * (2*x) / n).cos()
            # Track exponents of each prime to avoid roundoff in the checks.
            a = x*(n-x)
            for p, e in parts(g):
                moments[0][p] += copies * e * (n*n - 6*a)
                moments[1][p] += copies * e * (n**4 - 30*a*a)
        expected = logbits(factors[0][0]) if len(factors) == 1 else arb(0)
        assert abs(spectrum-expected) < arb(2)**-110
        for r, coeff in enumerate(moments, start=1):
            assert coeff == {p: n*sum(p**(j*(2*r-1)) for j in range(1, e+1))
                             for p, e in factors}
        tested += 1
    print("Cosine projections, exact moment checks", tested, 2*tested)


def weight(m, j):
    """Coefficient at j of (2-z-1/z) |1+z+...+z^(m-1)|^16 on the unit circle."""
    j = abs(j)
    if j > 8*m-7:
        return 0
    # Extract the coefficient at -j using palindromic symmetry.
    return sum((-1)**(a+1) * comb(16, a) * comb((8-a)*m+6-j, 13)
               for a in range((8*m-7-j)//m + 1))


def alias(r, q):
    """Sum the window over multiples of q, using only its width modulo q."""
    r = min(r, q-r)
    return weight(r, 0) + 2*sum(weight(r, j*q) for j in range(1, 4))


def windows():
    comparisons = 0
    for m in range(1, 33):
        literal = fmpz_poly([-1, 2, -1]) * fmpz_poly([1]*m)**16
        radius = 8*m - 7
        entries = [int(c) for c in literal.coeffs()]
        assert entries == [weight(m, j) for j in range(-radius, radius+1)]
        assert sum(entries) == 0 and 128*weight(m, 0) > 3*m**13
        for q in range(3, 2*radius+10, 2):
            total = sum(entries[radius % q::q])
            assert total == alias(m % q, q)
            assert 0 <= 1024*total < q**13
            comparisons += 1
    print("Literal windows, alias checks", 32, comparisons)


def sweep(pool, m):
    """One pass over odd positions of the common window. No input factor tables."""
    product = prod(pool)
    center = weight(m, 0)
    radius = 8*m - 7
    masses = Counter()
    for j in range(1, radius+1, 2):
        divisor = gcd(product, j)
        if divisor == 1:
            continue
        x = j
        while x <= radius:
            masses[divisor] += 2*weight(m, x)
            x *= 2
    # Reading only the aggregate needs one logarithm per distinct nontrivial GCD.
    total = logbits(product) + sum(mass*logbits(g) for g, mass in masses.items()) / center
    # Also read the separate components from the same observations.
    hits = []
    for n in pool:
        terms = (mass * logbits(gcd(g, n)) for g, mass in masses.items())
        projected = logbits(n) + sum(terms, arb(0)) / center
        if projected > 1:
            hits.append(n)
    return total, hits, len(masses)


def timed():
    exponent, pool = short_pools()[0]
    m = 1 << (exponent+6-3)
    assert all(8*m < n < 32*m and n % 24 == 17 for n in pool)
    assert all(gcd(n, prod(pool[:j])) == 1 for j, n in enumerate(pool))
    assert sum(max(logbits(n)-18, 0) for n in pool) < 8
    assert sum(max(18-logbits(n), 0) for n in pool) < 8
    runs = []
    for _ in range(5):
        start = process_time()
        signal, hits, distinct = sweep(pool, m)
        count = rounded(signal / 18)
        mid = process_time()
        truth = [n for n in pool if proth(n)]
        runs.append((mid-start, process_time()-mid))
        assert hits == truth and count == len(truth)
        assert truth == [n for n in pool if fmpz(n).is_prime()]
        error = signal - sum(logbits(n) for n in truth)
        assert 0 <= error < arb("0.002")
    print("Without supplied factors: pool, hits, odd positions, distinct GCDs, absolute error",
          len(pool), len(hits), 4*m-3, distinct, float(error))
    print("Median CPU ms, folded sweep and Proth", *(1000*median(x) for x in zip(*runs)))


def recover_controls():
    exponent = 67
    tests = readings = 0
    for lo, group in GROUPS.items():
        m = 1 << (exponent+lo-3)
        center = weight(m, 0)
        signals = {}
        expected = {}
        for i in group:
            n = 1 + (multiplier(i) << exponent)
            factors = parts(n)
            assert all(p > HIGH for p, _ in factors)
            expected[i] = proth(n)
            value = arb(0)
            for p, a in factors:
                for power in range(1, a+1):
                    q = p**power
                    value += logbits(p) * alias(m % q, q) / center
            signals[i] = value
            assert abs(value - expected[i]*logbits(n)) < arb(2)**-95
        for mask in range(1, 1 << len(group)):
            block = [i for j, i in enumerate(group) if mask >> j & 1]
            truth = [i for i in block if expected[i]]
            for noise in (-9, 9):
                @lru_cache(maxsize=None)
                def estimate(labels):
                    return rounded(D * sum(signals[i] for i in labels)) + noise

                def read(labels, t):
                    # Both thresholds use the same observed sum.
                    raw = estimate(tuple(labels))
                    scale = D*(exponent+lo+9)
                    count = (raw + scale//2)//scale
                    return raw - t*count

                result, calls = recover(block, lo, exponent, read)
                assert result == (len(truth), truth)
                assert 2*estimate.cache_info().misses == calls
                readings += estimate.cache_info().misses
                tests += 1
    print("Known-component noisy recoveries and distinct readings", tests, readings)


def projection():
    widths = []
    for i, p in WITNESSES:
        k = multiplier(i)
        lo = 28 if k < 2**46 else 46
        assert fmpz(p).is_prime() and (k * pow(2, M, p) + 1) % p == 0
        r = pow(2, M+lo-3, p)
        mass = alias(r, p)
        assert 0 < 1024*mass < p**13
        widths.append(mass.bit_length())
    print("Previously known divisors at actual exponent, alias bit lengths",
          len(widths), min(widths), max(widths))


def bounds():
    assert HIGH > 2**29 and 9*N < (M+28)*arb("0.304")
    assert N*(M+64)*D < HIGH**3
    assert (N*(M+64) << 55) < 24*256**13
    print("Normalized Bernoulli errors, unnormalized order-four and shared errors",
          N/HIGH, N/HIGH**3, N*(M+64)/HIGH**3, N*(M+64)/(24*256**13))
    for lo in GROUPS:
        print("Band, folded sweep size 2^b - 3, universal query bound exponent",
              lo, M+lo-1, M+lo-42)


if __name__ == "__main__":
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    residues()
    windows()
    timed()
    recover_controls()
    projection()
    bounds()
    print("CPU seconds", round(process_time()-start, 4))
