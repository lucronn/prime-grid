"""Bound prime events after sieving a contiguous strip of affine offsets."""
from fractions import Fraction
from math import comb, gcd, prod

from flint import arb, ctx, fmpz
import numpy as np

from grid_reciprocal_flat import (
    N, PERIOD, SMALL_Y, T, TRIALS, certification_loss, moments,
)


M = 1 << 28
ANY_ROWS = 958
ROWS = 1100
COUNT = ROWS*T
SIDE_PERIOD = 5_525_003


def spectral_bound():
    """At most ten odd prime factors, or at least eleven."""
    odd = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    assert odd == tuple(p for p in range(3, 38) if fmpz(p).is_prime())
    short = prod(arb(p)/(p-1) for p in odd[:10])
    long = 1 + arb(M)*2**12/prod(p-1 for p in odd)
    assert long < arb("1.997") < short < arb("3.272")
    print("Bounds on strip length times squared multiplier, few and many primes", short, long)
    return arb("3.272")


def separation(period, size):
    """Check the old complex decoder, including the side cases with more ranks."""
    assert size < period and gcd(period, 6) == 1
    two = arb(2)
    angle = arb.pi()/period
    error = two.sqrt()*two**-42 + size*(1/arb(SMALL_Y)**3 + two**(-3*N//2))
    rotations = 4*(angle/2).sin()*angle.sin()
    radii = 4*(angle/2).sin()*(3*angle/2).sin()
    assert 2*error < rotations < radii < 2*(angle/6).sin() < 2*(angle/2).sin()
    print("Period, maximum complex error and half-separation", period, error, rotations/2)


def estimate(rows, locator, rate, mean, upper, factorial):
    """Bound the linear and second-order errors under a common random strip."""
    hit = mean-factorial/2
    single = mean-factorial
    others = rows-1
    zero_upper = (1-hit)**others
    if locator:
        zero_lower = (1-upper)**others
        one_lower = others*single*(1-upper)**(others-1)
        two_upper = (others*factorial + others*(others-1)*upper**2)/2
        assert two_upper < zero_lower and two_upper < 2*one_lower
        assert max(zero_upper, two_upper) < arb("0.46")
        independent = (rows*hit*(1-hit)**others
                       + comb(rows, 2)*single**2*(1-hit)**(others-1))
        slope = arb("0.46")*upper.sqrt() + factorial.sqrt()
        curvature = upper + 2*(upper*factorial).sqrt()
    else:
        assert zero_upper < arb("0.51")
        independent = 1-(1-hit)**rows
        slope = arb("0.51")*upper.sqrt()
        curvature = upper
    fraction = arb("0.87")
    bad = rate/(1-fraction)**2
    linear = rows*rate*slope/(fraction*(1-fraction))
    quadratic = comb(rows, 2)*rate*curvature/fraction**2
    result = independent - bad - linear - quadratic - arb(2)**-37

    # If the full survivor set is available, sample directly. This further
    # deduction is for the alternative with a cap on raw random draws.
    expected = TRIALS*fraction/arb("33.575")
    assert expected > rows
    capped = result - (-(expected-rows)**2/(2*expected)).exp()
    assert capped > arb("0.5")
    print("Accepted rows, locator, bad, linear, quadratic, direct, capped",
          rows, locator, bad, linear, quadratic, result, capped)
    return result, capped


def campaign():
    assert (M, ANY_ROWS, ROWS, COUNT, PERIOD) == (2**28, 958, 1100, 5_500_000, 5_500_001)
    mean, upper, factorial = moments()
    assert upper < arb("0.00073") and factorial < arb("9.589e-6")
    # Include the order screen and verification even on all M*T possible labels.
    certification_loss()
    two = arb(2)
    assert M < TRIALS*2**13
    assert two**-38 + 2**13*(two**-465 + two**-456) < two**-37
    separation(PERIOD, COUNT)
    separation(SIDE_PERIOD, 1105*T)
    coefficient = spectral_bound()
    for size, prefix, full, any_target, locator_target in (
        (M, ANY_ROWS, ROWS, "0.5001464069", "0.5001056537"),
        (M//2, 959, 1102, "0.5002546607", "0.5001655187"),
        (M//4, 960, 1105, "0.5001082853", "0.5000573397"),
    ):
        rate = arb("33.575")*coefficient/size
        print("Strip length and relative variance factor", size, rate)
        first, first_cap = estimate(prefix, False, rate, mean, upper, factorial)
        both, both_cap = estimate(full, True, rate, mean, upper, factorial)
        assert first > arb(any_target) and both > arb(locator_target)
        if size == M:
            assert first_cap > arb("0.50014640") and both_cap > arb("0.50010526")


def character_checks():
    """Exact divisor expansion versus every reduced frequency, even and odd."""
    wheel = 2*3*5*7*11
    cases = 0
    for s in range(2, wheel+1):
        if wheel % s:
            continue
        divisors = [d for d in range(1, s+1) if s % d == 0]
        units = np.gcd(np.arange(s), s) == 1
        for length in (1, 2, 7, 16, 37, s-1, s, s+1, 2*s+13):
            exact = 0
            for d in divisors:
                remainder = length % d
                exact += int(fmpz(s//d).moebius_mu())*(length**2 + remainder*(d-remainder))
            r = length % s
            kernel = np.zeros(s)
            kernel[:r] = 1
            power = abs(np.fft.fft(kernel))**2
            assert abs(float(power[units].sum())-exact) < 1e-7
            assert exact <= r*s
            if s % 2 == 0:
                even = (s//2)*(r+2*max(0, r-s//2))
                assert abs(float(power[::2].sum())-even) < 1e-7
                assert 2*float(power[1::2].sum()) <= s*r + 1e-7
                assert 2*exact <= s*r
            assert 1000*exact <= 3272*length*int(units.sum())
            cases += 1
    print("Divisor and Fourier checks", cases)


def taylor_check(reference, trial):
    """Three accepted rows. Check the quadratic lower bounds with exact fractions."""
    p0, p1, p2, p3 = reference
    x0, x1, x2, x3 = trial
    change = p0-x0
    second = x2-p2
    many = x3-p3
    assert 1-x0**3 >= 1-p0**3 + 3*p0**2*change - 3*change**2
    a0, a1, a2 = p0**2, 2*p0*p1, 2*p0*p2+p1**2
    linear = (a0-a2)*change - a1*second - (a0+a1)*many
    bound = change**2 + 2*abs(change)*(abs(second)+abs(many))
    old = 3*(p1+p2)*p0**2 + 3*p1**2*p0
    new = 3*(x1+x2)*x0**2 + 3*x1**2*x0
    assert new >= old + 3*linear - 3*bound


def control():
    """Exhaust all starting points and unit directions of a small primorial."""
    q, width = 29*31, 4
    primes = (2, 3, 5, 7)
    wheel = prod(primes)
    assert q*wheel//primes[-1] < 2**17 < q*wheel
    labels = [[1+q*(c+wheel*d) for d in range(1, width+1)] for c in range(wheel)]
    counts = np.array([min(3, sum(fmpz(n).is_prime() for n in row)) for row in labels])
    accepted = np.gcd(1+q*np.arange(wheel), wheel) == 1
    assert not counts[~accepted].any()
    population = np.bincount(counts[accepted], minlength=4)
    reference = [Fraction(n, int(accepted.sum())) for n in population.tolist()]
    # At R=0 the length-eight mask is the same for every unit step.
    # Both sampled offsets equal 1, so both rows share the same prime count.
    assert [t for t in range(8) if gcd(t, wheel) == 1] == [1]
    units = [u for u in range(wheel) if gcd(u, wheel) == 1]
    shifts_at_one = [(u-pow(q, -1, wheel)) % wheel for u in units]
    assert (len(units), np.count_nonzero(counts[shifts_at_one])) == (48, 39)
    distinct = set()
    cases = empty = 0
    for step in range(1, wheel):
        if gcd(step, wheel) != 1:
            continue
        for length in (8, 32):
            ticks = np.arange(length)
            starts = np.arange(wheel)[:, None]
            shifts = (starts+step*ticks) % wheel
            mask = np.ones_like(shifts, dtype=bool)
            for p in primes:
                root = (-(1+q*starts)*pow(q*step, -1, p)) % p
                mask &= ticks % p != root
            assert np.array_equal(mask, accepted[shifts])
            categories = np.where(mask, counts[shifts], 4)
            histogram = np.stack([(categories == j).sum(axis=1) for j in range(4)], axis=1)
            for row in histogram.tolist():
                if sum(row):
                    distinct.add(tuple(row))
                else:
                    empty += 1
            cases += wheel
    for law in distinct:
        taylor_check(reference, [Fraction(n, sum(law)) for n in law])
    assert (cases, empty, len(distinct)) == (20160, 192, 305)
    print("Control population, affine strips, empty strips, distinct count vectors",
          population.tolist(), cases, empty, len(distinct))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 180
    character_checks()
    control()
    campaign()
