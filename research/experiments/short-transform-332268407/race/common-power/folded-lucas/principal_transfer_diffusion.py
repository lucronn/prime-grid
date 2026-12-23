"""Measure Fourier sampling noise after exact local smoothing of the trace count."""
from math import comb, gcd, prod, sqrt

import numpy as np
from flint import fmpz

from principal_transfer_projection import odd_projection
from principal_window import FIRST, direct


def kernels(radius):
    """Point, triangular average and symmetric random walk with central weight one."""
    yield "point", [1.0]
    yield "triangle", [1-abs(k)/(radius+1) for k in range(-radius, radius+1)]
    center = comb(2*radius, radius)
    yield "walk", [comb(2*radius, k)/center for k in range(2*radius+1)]


def experiment(a, t, factors):
    modulus = prod(factors)
    assert all(fmpz(q).is_prime() and (q-1) % (1 << a) == 0 for q in factors)
    assert odd_projection(a, t, fmpz(modulus)) == 0
    hits = direct(range(a, t+1, 2))
    assert all(modulus % (1+(5 << m)) == 0 for m in hits)
    radius = (1 << (a-4))-1
    # Fourier coefficients of gcd(x,M)-1, via the integer function itself.
    x = np.arange(modulus, dtype=np.int64)
    f = np.gcd(x, modulus)-1
    coeff = np.fft.fft(f).real/modulus
    phi = prod(q-1 for q in factors)
    assert np.min(coeff) >= phi/modulus-1e-10
    # Independent divisor expansion for all frequencies of these squarefree M.
    # The term for d|M occurs when the frequency is a multiple of M/d.
    alternate = np.ones(modulus)
    for q in factors:
        alternate *= (q-1)/q+(x % q == 0)
    alternate[0] -= 1
    assert np.max(np.abs(coeff-alternate)) < 1e-10
    print("A, T, projected M, primes", a, t, modulus, hits)
    for name, weights in kernels(radius):
        response = np.zeros(modulus)
        for m in range(a, t+1, 2):
            b = 5 << m
            for k, weight in enumerate(weights, start=-(len(weights)//2)):
                pos = (b+1+2*k) % modulus
                assert gcd(pos, modulus) == (b+1 if m in hits and k == 0 else 1)
                response[pos] += weight/b
        spectrum = np.fft.fft(response).real
        terms = coeff*spectrum
        assert abs(terms.sum()-len(hits)) < 1e-10
        assert abs(float(np.dot(f, response))-len(hits)) < 1e-10
        variation = np.abs(terms).sum()
        rms = sqrt(max(0, variation**2-len(hits)**2))
        if 2*((5 << t)+1+2*radius) < modulus:
            assert variation >= phi/(10 << a)
        print(name, "absolute mass, best one-sample RMS", round(variation, 5), round(rms, 5))
        if modulus > (5 << t)+1+2*radius:
            # The d=M group sums to zero on this support, so remove it analytically.
            residual = (coeff-phi/modulus)*spectrum
            assert abs(residual.sum()-len(hits)) < 1e-10
            remaining = np.abs(residual).sum()
            remaining_rms = sqrt(max(0, remaining**2-len(hits)**2))
            print("after removing d=M, RMS", round(remaining_rms, 5))


def full_groups(a):
    """Enumerate every potentially relevant divisor using size and congruence only."""
    t = 2*a-1
    b = 1 << a
    radius = (b >> 4)-1
    limit = (5 << t)+1+2*radius
    modulus = prod((fmpz(3)**(5 << (j-1))+1)//2 for j in range(a, t+1))
    # Each factor separates into two coprime, nontrivial factors without factoring.
    previous = fmpz(1)
    for j in range(a, t+1):
        z = fmpz(3)**(1 << (j-1))
        part = (z+1)//2
        other = (z**5+1)//(z+1)
        assert part > 1 and other > 1 and part.gcd(other) == 1
        assert previous.gcd(part*other) == 1
        previous *= part*other
    assert previous == modulus
    small = [d for d in range(1+b, limit+1, b) if modulus % d == 0]
    surviving = []
    for d in small:
        assert fmpz(d).is_prime()
        for m in range(a, t+1, 2):
            n = 1+(5 << m)
            for k in range(-radius, radius+1):
                if (n+2*k) % d == 0:
                    assert k == 0 and n == d
                    surviving.append(m)
    assert sorted(surviving) == direct(range(a, t+1, 2))
    print("full M, A, bits, small groups, retained m", a, modulus.bit_length(), small, surviving)


if __name__ == "__main__":
    for a in (5, 7, 9):
        full_groups(a)
    print("target divisor group lower bound, two to the power", 2*FIRST, "minus one")
    experiment(7, 11, [257, 641])
    experiment(9, 11, [59393])
    # Artificially retaining just the winning prime can eliminate the noise.
    experiment(13, 13, [40961])
