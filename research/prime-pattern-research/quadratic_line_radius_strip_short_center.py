"""Short CRT representative for a forced sixth-power sum at the TF24 step."""

from fractions import Fraction as F
from math import gcd, isqrt, prod

import numpy as np

from cf_sieve import prime_quotients
from quadratic_line_radius_strip_anchored import symbol
from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_odd_sieve import residues
from quadratic_line_radius_strip_ternary_line import median
from structure import primes_through


def large_local():
    checks = singular = 0
    minimum = F(1)
    for q in primes_through(101)[6:] + [257, 263, 269, 271]:
        chi = [symbol(t, q) for t in range(q)]
        for p in range(1, q):
            a = 3*p % q
            b = (a-3*pow(p, -6, q)) % q
            good = 0
            cross = 0
            for v in range(q):
                x = chi[(9*v*v+a) % q]
                y = chi[(9*v*v+b) % q]
                cross += x*y
                if x == -1 and y == 1:
                    total = pow(p, 6, q)*(p+3*v*v)
                    assert chi[3*total % q] == -1
                    assert chi[3*(total-1) % q] == 1
                    good += 1
            assert cross**2 <= 9*q and good > 0
            if q > 251:
                assert 16*good > 3*q
            minimum = min(minimum, F(good, q))
            singular += b == 0
            checks += 1
    print("High local constraints, singular second polynomials, min fraction",
          checks, singular, minimum)


def middle():
    coeffs = correlations = 0
    for q in primes_through(401):
        if q <= 251:
            continue
        chi = [symbol(9*v*v+3, q) for v in range(q)]
        for h in range(1, q):
            overlap = sum(a*b for a, b in zip(chi, chi[h:]+chi[:h]))
            assert overlap**2 <= 9*q
            correlations += 1
        allowed = set(residues(q))
        assert q-3 <= 2*len(allowed) <= q+1
        raw = np.fft.fft([int(x in allowed) for x in range(q)])
        assert abs(raw[0]-len(allowed)) < 1e-8
        assert max(abs(raw[1:])) < q**.75
        coeffs += q-1
    print("Middle Fourier coefficients and exact correlations", coeffs, correlations)


def crt():
    frequencies = prefixes = 0
    for primes in ((11, 13), (17, 19), (11, 17, 23), (13, 19, 31)):
        modulus = prod(primes)
        allowed = {q: set(residues(q)) for q in primes}
        density = F(prod(len(r) for r in allowed.values()), modulus)
        local = {q: np.fft.fft([int(v in allowed[q]) for v in range(q)])
                 for q in primes}
        for origin, step in ((0, 1), (2, 5), (17, 24)):
            assert gcd(step, modulus) == 1
            mask = [int(all((origin+i*step) % q in allowed[q] for q in primes))
                    for i in range(modulus)]
            spectrum = np.fft.fft(mask)
            assert sum(mask) == modulus*density
            for h in range(1, modulus):
                expected = prod(abs(local[q][h*pow(step*(modulus//q), -1, q) % q])
                                for q in primes)
                assert abs(expected-abs(spectrum[h])) < 1e-8
                frequencies += 1
            # Compare with the exact interval discrepancy, normalized by density.
            cap = (1+np.log(modulus))*prod(1+3*q**.75 for q in primes)
            total = 0
            for length, bit in enumerate(mask, 1):
                total += bit
                assert abs(total/density-length) < cap
                prefixes += 1
    print("CRT frequencies and prefixes", frequencies, prefixes)


def bounds():
    counts, _ = prime_quotients(24)
    top23 = sum(j*(counts[2**j]-counts[2**(j-1)]) for j in range(3, 24))
    high = 24*(counts[2**24]-counts[2**23])
    w = counts[2**23]-counts[256]
    small = prod(primes_through(251)[2:]).bit_length()
    assert (top23, high, w, small) == (12_349_271, 12_328_992, 564_109, 333)
    fixed = 5+small+high
    assert 332_192_810 > 7*47_456_115
    assert 97**2*2 > 100**2
    assert 4*97**7 > 3*100**7 and 101*98**7 < 100**8
    assert top23+8+8+2*26-23_728_057 < -11_000_000
    length = 23_728_052-fixed-1
    error = 25+2*w+F(3*top23, 4)
    assert length-error > 850_000
    assert 30**4 < 2**20 and 30 < 2**5
    assert length-w-21 > 10_830_000
    print("Fixed bits, middle primes, log length floor, log error cap",
          fixed, w, length, float(error))
    lo2, hi2 = log_bounds(F(2))
    correction = 1/(2*(23*lo2)**2)
    rho_min = 7*F("1.781")*23*(1-correction)*(1-F(1, 2**120))/332_192_811
    rho_max = 7*F("1.782")*23*(1+correction)*(1+F(1, 10**7))/332_192_810
    assert 23*hi2 < 16
    tests = median(rho_max), median(rho_min)
    seconds = F(47_456_000**2, 4*320_000_000_000)
    print("Auxiliary half odds, seconds per test, minimum streaming years",
          tests, float(seconds), float(seconds*tests[0]/31_557_600))


if __name__ == "__main__":
    large_local()
    middle()
    crt()
    bounds()
