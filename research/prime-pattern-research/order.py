"""Finite rational bounds for power and trace screens in order.md."""

from fractions import Fraction as Q
from math import ceil, exp, factorial, log, log1p, prod

from probe import (DAYS, EULER, HI, LO, M, SIEVE_BITS, YEAR, check_constants,
                   exp_upper, inverse_product, log_error)
from structure import primes_through


U = 2**72
ERROR = Q(1, 2**80)
SERIES = 64


def round_up(x, scale=10**18):
    return Q(ceil(x * scale), scale)


def series(x, integrated=False):
    """Upper bound for exp(x), or the integral of (exp(t)-1)/t from 0 to x."""
    assert 0 < x < SERIES
    term = Q(1)
    total = Q(0 if integrated else 1)
    for j in range(1, SERIES + 1):
        term *= x / j
        total += term / j if integrated else term
    # First omitted term and geometric bound. Dropping 1/j also works.
    total += term * x / (SERIES + 1) / (1 - x / (SERIES + 2))
    return round_up(total)


def root_upper(x, degree):
    """Enclose a fractional power by integer bisection, with relative precision."""
    assert 0 < x < 1
    shift = 64 + (x.denominator.bit_length() - x.numerator.bit_length()) // degree
    scaled = x.numerator << (degree * shift)
    low, high = 0, 2**66
    while high - low > 1:
        mid = (low + high) // 2
        if mid**degree * x.denominator < scaled:
            low = mid
        else:
            high = mid
    assert low**degree * x.denominator < scaled <= high**degree * x.denominator
    return Q(high, 1 << shift)


def endpoint_error(limit, t_hi):
    """J(limit) - log(limit) by a 30-periodic factorial inequality."""
    period = [j - j//2 - j//3 - j//5 + j//30 for j in range(30)]
    assert set(period) == {0, 1} and sum(period[1:6]) == 5
    log3, log5 = Q(1099, 1000), Q(161, 100)
    for base, upper in ((3, log3), (5, log5)):
        assert sum(upper**i / factorial(i) for i in range(12)) > base
    rate = Q(7, 15)*HI + Q(3, 10)*log3 + log5/6
    steps = limit.bit_length()
    error = Q(6, 5)*rate - 1 + (5*steps + 1)*(1+t_hi)/limit
    assert error < Q(11, 100)
    return Q(11, 100)


def divisor_bound(degree, support_bits=32, refined=False):
    """Upper bound on sum of r^(-1+2/degree) over divisors of the exponent lcm."""
    assert degree >= 12 and support_bits >= 32 and support_bits % 2 == 0
    side = 2**(support_bits // 2) + support_bits
    limit = side**2
    assert limit.bit_length() == support_bits + 1
    assert limit - (support_bits+1)*(side+1) > 2**support_bits
    t_lo = support_bits * LO
    t_hi = support_bits * HI + Q(2*support_bits, side - support_bits)
    tilt = Q(2, degree)
    z = t_hi * tilt
    tail = Q(3, 1024)
    endpoint = endpoint_error(limit, t_hi) if refined else Q(41, 100)
    correction = series(z, integrated=True) + (1+endpoint)*series(z)/t_lo - tilt + tail
    return round_up(EULER * t_hi * series(correction))


def tail_mass(bits, degree, sigma):
    c = Q(2001, 1000)
    start = Q(U, bits * 2**bits)
    first = c * root_upper(start / c, degree)
    return start + sigma * first / (1 - root_upper(Q(1, 2), degree))


def euler_inflation():
    # Replacing 1/r by 1/phi(r) on the small-order range.
    small = prod(1 + root_upper(Q(1, p**7), 8)/(p-1) for p in primes_through(256))
    rest = Q(257, 256) * Q(8, 7) / 2**7
    assert small * exp_upper(rest) < Q(215, 100)
    return Q(215, 100)


def cumulative(bits, degree, gap, support_bits):
    assert degree >= 16 and 100 <= gap < bits
    sigma = divisor_bound(degree, support_bits, refined=True)
    start = Q(U, bits * 2**bits)
    power = gap - 14
    gram = 1 + (1 + power*HI) / 2**14
    c = Q(4001, 1000) * gram / (power * LO)
    alpha = Q(1, degree)
    scale = degree / sum((1-alpha)**i / factorial(i) for i in range(12))
    small = scale * c * root_upper(start/c, degree) * sigma * euler_inflation()
    large = Q(2001, 1000) * sigma * root_upper(Q(1, 2**(2*(bits-gap))), degree)
    large /= 2*alpha
    print(f"support=2^{support_bits} b={bits}, alpha={alpha}, gap={gap}, "
          f"sigma bound={float(sigma):.10g}, c={float(c):.10g}, "
          f"small={float(small):.10g}, large={float(large):.10g}")
    return small + large + start


def bounds(free, bits, mass):
    assert 2**18 <= free <= M-2 and SIEVE_BITS <= bits <= 1024
    assert 0 < mass < 1 - ERROR
    inverse = inverse_product(bits)
    assert inverse < 640 < sum(Q(7**i, factorial(i)) for i in range(14))
    # Upper and lower Bonferroni errors including the union over tail primes.
    assert 2 * 640 * (Q(7**63, factorial(63)) + Q(1, 2**128)) < ERROR
    assert 63 * bits + 128 <= 100_000 - 72
    survival = (1 - mass - ERROR) / inverse
    gain = Q(bits, SIEVE_BITS) * exp_upper(log_error(SIEVE_BITS))
    gain *= (1 + ERROR) / (1 - mass - ERROR)
    prime = 4 * (1 + Q(1, 2**36)) / ((free - 64) * LO * survival)
    return survival, gain, prime


def scenario(gain, cap):
    ordinary = exp(0.5772156649015329) * SIEVE_BITS / (2*M)
    for lift in (1, float(gain)):
        p = ordinary * lift
        tests = ceil(log(0.5) / log1p(-p))
        print(f"lift={lift:.9g}, p={p:.10g}, tests={tests}, "
              f"T4-years with replay={float((tests+1)*DAYS/YEAR):.4f}")
    minimum = ceil(Q(1, 2) / cap)
    assert minimum * cap >= Q(1, 2)
    print("union-bound minimum tests and T4-years with replay", minimum,
          float((minimum+1)*DAYS/YEAR))


def main():
    check_constants()
    for stage in (2_500_000, 1_201_276_440):
        psi_bits = 2 * stage + stage.bit_length()
        print(f"lcm through {stage}: log2 <= {psi_bits}")
        assert psi_bits + 2 < 2**32
    assert 5_000_000 + 22 + 31 + 2 <= M-2 - 160_000_000 - 100_000
    for degree in (16, 12, 20, 24, 32):
        sigma = divisor_bound(degree)
        mass = tail_mass(600, degree, sigma)
        gain = bounds(M-2, 600, mass)[1] if mass < 1 - ERROR else None
        print(f"alpha=1/{degree} sigma bound={float(sigma):.8g}, "
              f"tail bound(600)={float(mass):.8g}, gain={float(gain) if gain else 'open'}")
    initial = tail_mass(488, 16, divisor_bound(16))
    print("dyadic gain bound at 488 bits", float(bounds(M-2, 488, initial)[1]))
    for bits, degree, gap, support, target in ((380, 17, 152, 32, 5), (764, 34, 264, 68, 10)):
        mass = cumulative(bits, degree, gap, support)
        for free in (2**18, 2**20, M-2-160_000_000, M-2):
            survival, gain, prime = bounds(free, bits, mass)
            assert gain < target and prime < Q(1, 24)
            print(f"bounds b={bits}, n={free}, mass={float(mass):.10g}, "
                  f"survival={float(survival):.10g}, gain={float(gain):.10g}, "
                  f"prime={float(prime):.10g}, 12p={float(12*prime):.10g}")
        scenario(gain, prime)


if __name__ == "__main__":
    main()
