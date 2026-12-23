"""Finite checks for removing high square layers in the random Proth block."""

from fractions import Fraction as F
from math import isqrt, prod, sqrt

import numpy as np

from quadratic_theta_block import E, LIVE, M, progression
from structure import primes_through


def error_bits():
    cutoff = 128
    g = 3+2*cutoff
    prime_count = 2_063_688
    wheel_bits = 49_323_715
    q_bits = M+1-g+wheel_bits
    starts = E+23-wheel_bits
    assert M-E == 52 and LIVE > 2**23+1 and 2*LIVE < 2**25
    assert 2**(M-E) > 5*((2*LIVE)**2+LIVE)
    assert 25*((2*LIVE)**2+LIVE) < 4*2**(M-E)
    assert M-g > 100 and E+23 > 2*wheel_bits
    # H <= 2^(m-g), V <= 2^(m-k-2) and W > 2^(m-53) R/L.
    # Per-sign main term <= 32 D/(8 L 2^k).
    main = 1+5-3+53-cutoff
    assert q_bits+1 < 2**28 and M+2-g < 2**28
    # 3*2^omega sqrt(Q) times tau(Q) times (2Harmonic+Harmonic^2).
    error = 2+prime_count+(q_bits+1)//2+prime_count+28+57
    after_union = error+25-starts
    assert main == -72 and after_union < -4_900_000
    print("Q bits, per-rectangle error exponent, union error, main exponent",
          q_bits, error, after_union, main)


def annulus():
    # Pay for the change of both endpoints and the rightward/upward lattice cells.
    assert M-E == 52 and 2*LIVE > 2**24
    assert 2*F(1, 256)+F(1, 1024) < F(1, 64)
    # The inverse product through B is below 32 including the factor 2.
    local = 16*prod(F(p-1, p)*F(p-(1 if p % 8 in (1, 3) else -1), p)
                    for p in primes_through(4096)[1:])
    assert local < F(194, 100)
    # pi < 22/7 and sqrt(8) > 14/5.
    constant = LIVE*local*F(65, 64)*F(100, 99)*F(22, 7)*F(5, 14)
    assert constant < 2**25
    # w <= B^2 is itself prime. Bound each dyadic prime count by a binomial.
    false = LIVE*(F(8, 10**7)*(F(4, 25*2**25)+F(1, 2**50))
                  + F(1, 2**100)+F(5, 2**500))
    assert false < F(51, 10**9)
    print("Zero-mode bound, annulus constant, sharper false-hit risk",
          float(local), float(constant), float(false))
    for cutoff in (96, 64, 56, 48, 47, 36):
        g = 3+2*cutoff
        assert M-g > 100 and g < 259
        assert E+23-49_323_715 > 1000
        # At most 2^36 rectangles per sign, Q grows by less than 2^259.
        assert -4_935_250+36+130 < -4_900_000
        loss = constant/2**cutoff + F(1, 2**500)
        if cutoff >= 47:
            assert loss+false < F(1, 3_000_000)
        else:
            assert loss+false < F(1, 2000)
        print("Layers, missing-representation risk, combined", cutoff,
              float(loss), float(loss+false))


def graph(power, g, target):
    """The unique h(v) at 2^power, by binary lifting from the first bit."""
    modulus = 1 << power
    scale = 1 << (g-2)
    values = []
    for v in range(modulus):
        h = 0
        for bit in range(power):
            delta = target-h-scale*h*h-v*v
            h += ((delta >> bit) & 1) << bit
        assert (h+scale*h*h+v*v-target) % modulus == 0
        values.append(h)
    return values


def two_power_checks():
    transforms = shifts = 0
    for power in range(2, 9):
        modulus = 1 << power
        low = 1 << (power//2)
        step = modulus//low
        for g in (3, 5, 9):
            for target in (0, 1, modulus//2, modulus-1):
                values = graph(power, g, target)
                ratios = [v*pow(1+(h << (g-1)), -1, modulus) % modulus
                          for v, h in enumerate(values)]
                assert len(set(ratios)) == modulus
                for v, h in enumerate(values):
                    assert (values[(v+step) % modulus]-h+2*step*ratios[v]) % modulus == 0
                    shifts += 1
                matrix = np.zeros((modulus, modulus))
                matrix[values, np.arange(modulus)] = 1
                spectrum = np.abs(np.fft.fft2(matrix))
                indices = np.arange(modulus)
                common = np.gcd(np.gcd.outer(indices, indices), modulus)
                assert np.all(spectrum <= 3*np.sqrt(modulus*common)+1e-7)
                transforms += 1
    print("Two-power spectra, lift translations", transforms, shifts)


def odd_checks():
    transforms = 0
    for p in primes_through(31)[1:]:
        for g in (3, 9):
            h = np.arange(p)[:, None]
            v = np.arange(p)[None, :]
            equation = (h+(1 << (g-2))*h*h+v*v) % p
            for target in range(p):
                if (1+(1 << g)*target) % p == 0:
                    continue
                spectrum = np.abs(np.fft.fft2(equation == target))
                assert abs(spectrum[0, 0]-p) <= 1+1e-7
                spectrum[0, 0] = 0
                assert spectrum.max() <= 2*sqrt(p)+1e-7
                transforms += 1
    print("Odd-prime spectra", transforms)


def count_rectangle(m, count, cutoff):
    c, primes, starts = progression(m, count)
    if not starts:
        return 0, 0
    d, wheel = 1 << m, prod(primes)
    g = 3+2*cutoff
    assert g < m
    modulus = 2*d*wheel >> g
    # A common rectangle for all labels, large enough for all sampled starts.
    t_max = 1+d*starts[-1]
    xmax = isqrt(t_max)
    vmax = isqrt(t_max >> g)
    step = 1 << (g-1)
    scale = step//2
    checks = hits = 0
    for s in range(1, 2*count, 2):
        target = (d*(starts[0]-c*s*s) >> g) % modulus
        for sign in (-1, 1):
            # 1 <= sign*(1+step*h) <= xmax
            h_range = (range(0, (xmax-1)//step+1) if sign == 1
                       else range(-((xmax+1)//step), 0))
            possible = {(h, v) for h in h_range for v in range(1, vmax+1)
                        if (h+scale*h*h+v*v-target) % modulus == 0}
            actual = set()
            for k in starts:
                n = 1+d*(k-c*s*s)
                for v in range(1, isqrt(n >> g)+1):
                    x = isqrt(n-(v*v << g))
                    if x*x+(v*v << g) != n or (sign*x-1) % step:
                        continue
                    h = (sign*x-1)//step
                    assert (h, v) not in actual
                    actual.add((h, v))
            inside = {(h, v) for h, v in possible
                      if (1+step*h)**2+(v*v << g)+d*c*s*s >= 1+d*starts[0]
                      and (1+step*h)**2+(v*v << g)+d*c*s*s <= t_max}
            assert actual == inside
            checks += 1
            hits += len(actual)
    return checks, hits


if __name__ == "__main__":
    error_bits()
    annulus()
    two_power_checks()
    odd_checks()
    cases = [count_rectangle(m, count, cutoff) for m in (10, 12)
             for count in (3, 4, 5) for cutoff in (0, 1, 2)]
    print("Signed rectangles, actual representations", *map(sum, zip(*cases)))
