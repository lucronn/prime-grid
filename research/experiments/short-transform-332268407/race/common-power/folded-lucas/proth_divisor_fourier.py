"""Exact cyclic power histograms, Fourier decision and projection thresholds."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, prod
from time import process_time

import numpy as np
from flint import fmpz, fmpz_poly

from proth_divisor_band import LIMIT
from proth_divisor_order import M, Q, family, products


BLOCK = 2_950_000
DEPTH = 46


def histogram(n, exponent):
    counts = [0]*n
    for x in range(n):
        counts[pow(x, exponent, n)] += 1
    return counts


def spectrum(n, b, anchor):
    first = histogram(n, b*anchor)
    second = histogram(n, b)
    coefficients = [x-y for x, y in zip(first, second)]
    c_first = sum(x*x for x in first)
    c_second = sum(y*y for y in second)
    assert sum(x*x for x in coefficients) == c_first-c_second
    return coefficients, c_first, c_second


def collision_count(n, exponent):
    """CRT calculation independent of the two histograms."""
    total = 1
    for prime, power in fmpz(n).factor():
        r = int(prime)
        assert exponent >= power
        total *= r**(2*power-2)+r**(power-1)*(r-1)*gcd(exponent, r**(power-1)*(r-1))
    return total


def moments(coefficients, n, limit):
    """Evaluate at the element with every coordinate one in the divided-power ring."""
    values = [0]*(limit+1)
    for index, weight in enumerate(coefficients):
        if not weight:
            continue
        value = weight
        for j in range(limit+1):
            values[j] += value
            value = value*index % n
    return [value % n for value in values]


def conjugate_count(coefficients, r):
    """Count distinct exact conjugates under changes of only the r-coordinate."""
    n = len(coefficients)
    cofactor = n//r
    projector = cofactor*pow(cofactor, -1, r)
    cyclotomic = fmpz_poly.cyclotomic(n)
    values = set()
    for unit in range(1, r):
        a = (1+(unit-1)*projector) % n
        conjugate = fmpz_poly([coefficients[(j*a) % n] for j in range(n)])
        values.add(tuple(int(x) for x in (conjugate % cyclotomic).coeffs()))
    return len(values)


def toy_cases():
    stats = Counter()
    for m in range(2, 8):
        for factors in ((3, 5, 7), (7, 13, 19)):
            anchor = factors[0]
            w = prod(factors)
            entries = [1+(h << m) for h in products(factors) if h % anchor == 0]
            for size in (1, 2, 3):
                for chosen in combinations(entries, size):
                    n = prod(chosen)
                    if n > 12_000:
                        continue
                    hits = [a for a in chosen if fmpz(a).is_prime()]
                    components = [(int(r), k) for r, k in fmpz(n).factor()]
                    if any(n//r % r == 0 for r in hits):
                        continue
                    clean = all(r in hits or (r-1) % anchor for r, k in components)
                    for s in range(1, m+1):
                        for c in (1, w//anchor):
                            b = c << s
                            if any(k > b for r, k in components):
                                continue
                            f, ce, cb = spectrum(n, b, anchor)
                            assert ce == collision_count(n, anchor*b)
                            assert cb == collision_count(n, b)
                            split = any((r-1) % anchor == 0 for r, k in components)
                            assert bool(f[1] % anchor) == split
                            assert bool(any(f)) == split
                            value = fmpz_poly(f) % fmpz_poly.cyclotomic(n)
                            if gcd(b, n) != 1:
                                # A coefficient divisible by the repeated prime breaks unit cancellation.
                                if (n, b, anchor) == (49, 70, 3):
                                    assert value.degree() == 30
                                    stats["ramified control"] += 1
                                continue
                            expected = any((r-1) % anchor == 0 and k == 1 for r, k in components)
                            assert bool(value) == expected
                            stats["spectra"] += 1
                            stats["repeated"] += any(k > 1 for r, k in components)
                            if not clean:
                                stats["interference"] += 1
                                continue
                            if c == 1:
                                ratio = prod(Fraction(1+(r-1)*anchor*b, 1+(r-1)*b) for r in hits)
                                assert Fraction(ce, cb) == ratio
                            else:
                                length = 1 << (m-s)
                                jet = moments(f, n, length)
                                assert not any(jet[:-1])
                                assert jet[-1] == -sum(n//r for r in hits) % n
                                assert n//gcd(n, jet[-1]) == prod(hits)
                                stats["jets"] += 1
                                stats["multiple hits"] += len(hits) >= 2
                            if n <= 800 and s == 1:
                                for r in hits:
                                    assert conjugate_count(f, r) == gcd(b*anchor, r-1)
                                    stats["orbits"] += 1
    print("Toy checks:", dict(stats))
    assert stats == {"spectra": 344, "repeated": 91, "orbits": 26, "jets": 121,
                     "multiple hits": 4, "interference": 74, "ramified control": 1}


def sampling_checks():
    """All nontrivial Fourier frequencies for two toy primes, with paired inputs."""
    for r, anchor, s in ((769, 3, 1), (12_289, 3, 3)):
        b = 1 << s
        e = anchor*b
        assert fmpz(r).is_prime() and (r-1) % e == 0
        f, ce, cb = spectrum(r, b, anchor)
        difference = [(pow(x, e, r)-pow(x, b, r)) % r for x in range(r)]
        cross = np.fft.fft(np.bincount(difference, minlength=r))[1:]/r
        mean = np.fft.fft(f)[1:]/r
        squared = np.abs(mean)**2
        variance = 2-2*cross.real-squared
        assert abs(sum(squared)-(ce-cb)/r) < 1e-10
        assert np.max(squared) <= (e+b)**2/r
        assert np.max(np.abs(cross)) <= (e-1)/r**0.5
        assert np.min(variance) > 1
        print("Prime, frequencies, peak squared signal, minimum variance:",
              r, len(mean), float(max(squared)), float(min(variance)))


def lift_checks():
    """Exhaust all 2x2 matrices over Z/25 reducing to a fifth root of I mod 5."""
    def multiply(x, y, modulus):
        a, b, c, d = x
        e, f, g, h = y
        return ((a*e+b*g) % modulus, (a*f+b*h) % modulus,
                (c*e+d*g) % modulus, (c*f+d*h) % modulus)

    def fifth(x, modulus):
        square = multiply(x, x, modulus)
        return multiply(multiply(square, square, modulus), x, modulus)

    identity = (1, 0, 0, 1)
    checked = roots = 0
    for base in product(range(5), repeat=4):
        if fifth(base, 5) != identity:
            continue
        for digits in product(range(5), repeat=4):
            x = tuple(a+5*b for a, b in zip(base, digits))
            checked += 1
            if fifth(x, 25) == identity:
                roots += 1
                assert base == identity
                delta = tuple(a-b for a, b in zip(x, identity))
                assert multiply(delta, delta, 25) == (0, 0, 0, 0)
    assert (checked, roots) == (15_625, 625)
    print("Matrix lifts, surviving fifth roots:", checked, roots)


def bounds():
    factors = family()
    w = prod(factors)
    # The full multiplier has a verified divisor, so h contains at most 25 factors.
    assert (1+pow(2, M, 1009)*w) % 1009 == 0
    assert (w//min(factors)).bit_length() == 3101
    assert (BLOCK*(M+3225))//22 < 1 << DEPTH
    assert 2*BLOCK < 1 << 23
    for p in factors[:2]:
        print("Anchor, squarings, additional products:", p, DEPTH+p.bit_length()-1, p.bit_count()-1)
        assert (p+1)**2 < (1 << 125)*p
    assert M-2*DEPTH-125 == 332_192_599
    assert (M-125-64)//2+1 == 166_096_314
    # Binary field escape. 2^(2^45) would be +1 or -1 at a smaller order.
    a, b = divmod(1 << 45, M)
    assert 0 < b < M and a*3101 < M
    for field in (3, 5, 7, 11, Q):
        assert all(p % field == 1 for p in factors)
        assert pow(1+pow(2, M, field), (field-1)//2, field) == field-1
    # Cross-characteristic obstruction, including the coset packing refinement.
    power = 1 << 16
    # Remove the common anchor from the two multipliers before comparing sizes.
    assert (w//prod(sorted(factors)[:2])).bit_length() == 2977
    small_bits = 2091
    assert (small_bits+2977)*power+1 < M
    threshold_bits = M//power
    assert threshold_bits == 5068
    upper = (M+3225+1)//2
    assert upper < M
    small_weight = 1+Fraction(threshold_bits//22, LIMIT)
    large_weight = 1+Fraction(upper//22, LIMIT)
    risk = 2*BLOCK**2*(small_weight/Fraction(1 << small_bits)
                       +large_weight*Fraction(1 << 18, 1 << threshold_bits))
    assert risk < Fraction(1, 1 << 2047)
    print("Cross-component risk times 2^2047:", float(risk*(1 << 2047)))
    print("Minimum binary dimension:", 1 << 47)
    print("First-block dense coefficients (bytes) at threshold:",
          BLOCK*M*(1 << 18)//8)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable verification assertions")
    start = process_time()
    toy_cases()
    sampling_checks()
    lift_checks()
    bounds()
    print("CPU seconds:", round(process_time()-start, 3))
