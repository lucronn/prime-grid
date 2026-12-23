"""Audit the prime bitmap from a root average and two sampling schemes."""

from fractions import Fraction
from math import asin, gcd, lcm, pi
from random import Random

import numpy as np
from flint import acb, arb, ctx, fmpq, fmpz

from proth_binary_interval import COUNT, LIMIT, offset


def exact_mean(y, size, points, grid=1):
    """Sum geometric tails by rational arithmetic on the small controls."""
    total = Fraction()
    for j in range(size):
        a = offset(j)
        d = y + a
        assert y % a == 0 and gcd(d, points * grid) == 1
        v = -pow(points * grid, -1, d // a) % (d // a)
        total += Fraction(1 << (7*j + 5 + grid*(d-a*v)), (1 << (grid*d)) - 1)
    return total


def point(y, size, z):
    return z**y * sum((1 << (7*j+5)) / (1 - z**(y + offset(j))) for j in range(size))


def certified_grids():
    """Use Arb complex balls on every root of each scaled grid."""
    with ctx.workprec(180):
        for y in (80, 320, 1280):
            d = y + 5
            actual = 3**(y//2)
            points = d + actual % d
            radius = (-arb(2).log() / points).exp()
            truth = int(fmpz(d//5).is_prime())
            means = []
            for grid in (1, 2):
                count = points * grid
                total = acb(0)
                for u in range(count):
                    z = radius * acb(fmpq(2*u, count)).exp_pi_i()
                    total += point(y, 1, z)
                mean = total / count
                expected = exact_mean(y, 1, actual, grid)
                assert expected == exact_mean(y, 1, points, grid)
                assert mean.contains(fmpq(expected.numerator, expected.denominator))
                assert mean.real.rad() < arb(2)**-120 and mean.imag.rad() < arb(2)**-120
                means.append(mean.real)
            assert abs(means[0] - truth) < arb(1)/30
            assert abs(means[1]) < arb(1)/30
            assert abs(means[0] - means[1] - truth) < arb(1)/30
            print("Certified Y, grid, prime bit", y, points, truth)


def quadrature(y, size, points, grid):
    """Direct floating-point integration in bounded-size blocks."""
    total = 0.0
    count = grid * points
    for start in range(0, count, 32768):
        u = np.arange(start, min(count, start + 32768))
        log_z = (-np.log(2) + 2j*np.pi*u/grid) / points
        values = sum((1 << (7*j+5)) / -np.expm1((y + offset(j)) * log_z)
                     for j in range(size))
        total += np.real(np.exp(y * log_z) * values).sum()
    return float(total / count)


def two_labels():
    y = 7040
    moduli = [1 + y // offset(j) for j in range(2)]
    assert moduli == [1409, 641] and all(fmpz(n).is_prime() for n in moduli)
    actual = 3**(y//2)
    reduced = actual % (moduli[0]*moduli[1])
    assert reduced == 903168
    for expected, points in enumerate((8192, 8453, 7691, reduced)):
        bitmap = sum(1 << j for j, n in enumerate(moduli) if (points+1) % n == 0)
        assert bitmap == expected
        means = []
        for grid in (1, 2):
            mean = quadrature(y, 2, points, grid)
            exact = exact_mean(y, 2, points, grid)
            if points == reduced:
                assert exact == exact_mean(y, 2, actual, grid)
            assert abs(mean - float(exact)) < 1e-7
            means.append(mean)
        assert round(means[0]) == round(means[0] - means[1]) == bitmap
        print("Two labels, grid, ordinary and doubled means", points, *means)


def pole_check():
    """Numerically sum the partial fractions, using the true B modulo each order."""
    cases = ((80, 1), (320, 1), (1280, 1), (7040, 2))
    checks = 0
    for y, size in cases:
        points = 3**(y//2)
        for j in range(size):
            a = offset(j)
            d = y + a
            n = d // a
            k = np.arange(d)
            numerator = np.exp((2j*np.pi/d) * ((k*y) % d))
            denominator = 1 - .5*np.exp((-2j*np.pi/d) * ((k * (points % d)) % d))
            original = np.mean(numerator / denominator)
            k = np.arange(n)
            phase = np.exp((-2j*np.pi/n) * ((k * ((points+1) % n)) % n))
            grouped = np.mean(phase / (2**a - np.exp((-2j*np.pi/n) * ((k * (points % n)) % n))))
            assert abs(original - grouped) < 1e-12
            assert abs(np.mean(phase) - int(fmpz(n).is_prime())) < 1e-12
            checks += 1
    print("Pole checks", checks)


def clipped_bitmap(y, size):
    """Bound the mean in units of 2^(-size.bit_length()-12), clipping tiny tails."""
    bits = size.bit_length() + 12
    base = 1 << bits
    lower = 0
    for j in range(size):
        a = offset(j)
        n = 1 + y//a
        v = -pow(3, -(y//2), n) % n
        exponent = 7*j + 5 - a*v + bits
        if exponent >= 0:
            lower += 1 << exponent
    # Losing <1 unit per clipped term, then <1 unit for all periodic tails.
    assert y > size + 1 + bits
    lo, hi = lower, lower + size + 1
    nearest = (lo + base//2)//base
    assert hi < nearest * base + base//2
    return nearest


def batches():
    cases = ((1, 4), (1, 6), (1, 8), (2, 7), (2, 13), (4, 25),
             (8, 44), (16, 79), (32, 175), (64, 315))
    counts = []
    for size, m in cases:
        h = lcm(*(offset(j) for j in range(size)))
        y = h << m
        assert y % 6 == 2 and h < (1 << m)
        expected = sum(1 << j for j in range(size) if fmpz(1 + y//offset(j)).is_prime())
        assert clipped_bitmap(y, size) == expected
        counts.append(expected.bit_count())
    assert set(counts) == {0, 1, 2, 3}
    print("Independent FLINT checks, primes per batch", sum(k for k, _ in cases), counts)


def sparse_samples():
    """Test random paired samples at the actual B for the first prime control."""
    y = 80
    points = 3**(y//2)
    draws = 4096
    rng = Random(20261218)
    with ctx.workprec(160):
        radius = (-arb(2).log()/points).exp()
        half_step = acb(fmpq(1, points)).exp_pi_i()
        total = arb(0)
        for _ in range(draws):
            u = rng.randrange(points)
            z = radius * acb(fmpq(2*u, points)).exp_pi_i()
            total += (point(y, 1, z) - point(y, 1, z * half_step)).real / 2
        estimate = total / draws
        assert abs(estimate) < arb(1)/100
        print("Paired sample, B, draws, estimate", points, draws, float(estimate))
    exact = exact_mean(y, 1, points) - exact_mean(y, 1, points, 2)
    assert abs(exact-1) < Fraction(1, 30)


def constants():
    assert LIMIT == 6 * COUNT - 1
    assert 7*COUNT - 2 == 58_720_254
    # The elementary arc estimates used for one unpaired sample.
    remainder = 11 / (3 * .99 * 117)
    assert remainder < .032 and 2 * np.sin(3/22) * .999 > .99 * 3/11
    removed = 2 * asin(.38)/pi + .001/pi
    assert removed < .251
    retained = (.001 + .064 + .0002) * 4 / (.379 * 2*pi)
    assert retained < .110 and 3/(10*pi) + .251 + .110 < .46
    assert Fraction(1, 31) + Fraction(1, 1024) < Fraction(1, 30)
    print("Remainder, removed arcs, retained interval", remainder, removed, retained)


if __name__ == "__main__":
    constants()
    certified_grids()
    two_labels()
    pole_check()
    batches()
    sparse_samples()
