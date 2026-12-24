"""Exact conditional bounds for dyadic zero signs on the fourth-power grid."""

from fractions import Fraction
from math import factorial


POWER = 1 << 21
PROGRESSION = 8 * POWER
WINDOW = 1 << 46
CUTOFF = 356_472_542_425 * WINDOW
QUOTA = 1_548_532
LOG_2_UPPER = Fraction(7, 10)
LOG_10_UPPER = Fraction(2303, 1000)


def exp_lower(x):
    """The first 13 positive terms suffice for both logarithm bounds."""
    assert x > 0
    return sum(x**i / factorial(i) for i in range(13))


def check_constants():
    assert PROGRESSION == 1 << 24
    assert (CUTOFF - WINDOW) ** 8 < 1 << 675 <= CUTOFF**8
    assert CUTOFF >= 5 * (1 << 82)
    assert 82**5 < 1 << 32
    assert Fraction(8, 5 * 84) < Fraction(1, 52)
    assert exp_lower(LOG_2_UPPER) > 2
    assert exp_lower(LOG_10_UPPER) > 10


def closed_bound():
    # Sum 2^(k-1) for k <= 44, rounding up to 2^44.
    low = Fraction(4, 5) * Fraction(PROGRESSION * (1 << 44), 52 * (1 << 84))

    # k = 45 + r. The initial ratio bounds 3 J_k / h at r = 0.
    ratio = Fraction(3 * (1 << 44), 52) * Fraction(4, 5 * (1 << 39))
    assert ratio < Fraction(3, 2)
    endpoints = Fraction(2 * (84 - 45 + 1) + 2, 1 << 60)
    logs = Fraction(PROGRESSION, 3 * (1 << 45)) * 2 * LOG_10_UPPER
    return low + endpoints + logs


def log_upper(x):
    """Bound ln(x) by either adjacent tangent using ln(2) < 7/10."""
    assert x >= 1
    index = (x.numerator // x.denominator).bit_length() - 1
    return min(j * LOG_2_UPPER + x / (1 << j) - 1 for j in (index, index + 1))


def finite_bound(first_omitted=97):
    # Keep the physical cutoff, integer order counts and the better of two
    # harmonic charges for each order. The remaining tail ignores reciprocity.
    assert first_omitted > 24
    total = Fraction(0)
    for k in range(3, first_omitted):
        stride = max(PROGRESSION, 1 << k)
        start = (CUTOFF + stride - 1) // stride
        count = (1 << k) // 105
        direct = Fraction(count, start)
        harmonic = Fraction(2, start) + log_upper(1 + 3 * direct) / 3
        total += Fraction(PROGRESSION, stride) * min(direct, harmonic)

    tail = Fraction(2 * PROGRESSION, 1 << first_omitted)
    return total + tail * (1 + (first_omitted + 1) * LOG_2_UPPER)


def main():
    check_constants()
    closed = closed_bound()
    finite = finite_bound()
    limit = Fraction(967, 10**9)
    assert closed < limit
    assert finite < Fraction(889, 10**9)
    assert QUOTA * limit < Fraction(3, 2)
    assert 10_341 * limit < Fraction(1, 100)
    # Only the displayed approximations below use floating point.
    for name, bound in (("closed", closed), ("finite", finite)):
        print(f"{name} bound in ppm, rounded {float(10**6 * bound):.9f}")
        print(f"{name} expected flags over {QUOTA:,}, rounded {float(QUOTA * bound):.9f}")


if __name__ == "__main__":
    main()
