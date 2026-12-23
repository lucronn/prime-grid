"""Exact rational upper bounds from polynomial.md and a Gaussian integer check."""

from fractions import Fraction
from math import ceil, exp, fsum, isqrt, log, log1p, pi


def tail(bits, degree, log_disc, exceptional, *, rational_only=False):
    """Round positive terms up with 0.69 < log(2) < 0.70 and pi > 3."""
    assert bits % 2 == 0 and bits >= 8
    bound = 1 << bits
    assert degree < bound
    lower = Fraction(69 * bits, 100)
    upper = Fraction(70 * bits, 100)
    c = (Fraction(1, 6) + 2 / lower) * log_disc + degree
    fields = degree if rational_only else degree + 1
    e = fields * (Fraction(1, 24) + 2 / lower**2)
    integral = 2 * (1 + 1 / lower) * (c + e * (upper + 2))
    remainder = (c + e * upper + integral) / isqrt(bound)
    if rational_only:
        return remainder
    bad_primes = degree * exceptional / (bound * lower)
    log_terms = Fraction(degree**2, 2 * (bound - degree))
    return remainder + bad_primes + log_terms


def ceiling(bits, cut, degree, log_disc, exceptional):
    assert bits <= cut
    error = tail(cut, degree, log_disc, exceptional)
    if bits != cut:
        for end in (bits, cut):
            error += tail(end, 1, 0, 0, rational_only=True)
        error += Fraction(1, 2 * (2**bits - 1))
    assert 0 < error < 1
    # exp(error) <= 1/(1-error)
    return Fraction(cut, bits) / (1 - error)


def wide_sieve_ratio(start, stop):
    """Bound S(2^start)/S(2^stop) for the full wide interval in structure.md."""
    assert 38 <= start < stop <= 1024
    d = 1 << 11
    # |S-P| < 10^-20 and S > 1/18000 at both endpoints.
    error = Fraction(4 * 18000, 10**20)
    for end in (start, stop):
        error += tail(end, d, d * 11 * Fraction(7, 10), 0)
        error += tail(end, 1, 0, 0, rational_only=True)
    error += Fraction(1, 2 * (2**start - 1))
    assert error < 1
    ratio = Fraction(stop, start)
    return ratio * (1 - error), ratio / (1 - error)


def print_upper(name, value):
    whole, decimals = divmod(ceil(value * 10**9), 10**9)
    print(f"{name}: <= {whole}.{decimals:09d}")


def gaussian_check():
    """Check roots by enumeration, then compare to L(1,chi_4) = pi/4."""
    maximum = 1 << 16
    flags = bytearray([1]) * (maximum + 1)
    for p in range(2, isqrt(maximum) + 1):
        if flags[p]:
            flags[p*p::p] = bytes((maximum - p*p) // p + 1)
    odd = [q for q in range(3, maximum, 2) if flags[q]]
    cutoff = 1 << 10
    initial = []
    correction = []
    finite = []
    for q in odd:
        character = 1 if q % 4 == 1 else -1
        if q <= cutoff:
            roots = sum((x*x + 1) % q == 0 for x in range(q))
            assert roots == 1 + character
            initial.append(log1p(-character / q))
        else:
            correction.append(log1p(-character / ((q-1) * (q-character))))
            finite.append(log1p(-character / (q-1)))
    accelerated = log(4 / pi) - fsum(initial) + fsum(correction)
    # Each omitted log correction is bounded by 1/((q-1)^2 - 1).
    error = 1 / (maximum - 2)
    for bits, estimate in ((10, accelerated), (16, accelerated - fsum(finite))):
        bound = tail(bits, 2, Fraction(14, 10), 0)
        assert abs(estimate) + error < bound
        print(f"x^2+1 after 2^{bits}: C ~= {exp(estimate):.9f}, "
              f"log truncation error <= {error:.8f}, GRH log bound ~= {float(bound):.6f}")


if __name__ == "__main__":
    gaussian_check()
    maximum_degree = 1 << 22
    # d(d+1) < 2^45. Use the maximum permitted height and degree together.
    disc = (2 * maximum_degree - 1) * (340_000_000 + 45) * Fraction(7, 10)
    for bits in (38, 84):
        general = ceiling(bits, 112, maximum_degree, disc, disc)
        print_upper(f"General after 2^{bits}", general)
        assert general < 10
        for m, minimum in ((22, 64), (11, 38)):
            d = 1 << m
            result = ceiling(bits, max(minimum, bits), d, d*m*Fraction(7, 10), 0)
            print_upper(f"Cyclotomic degree 2^{m} after 2^{bits}", result)
    for start, stop in ((40, 84), (84, 1024)):
        lower, upper = wide_sieve_ratio(start, stop)
        print(f"Wide {start} to {stop}: {float(lower):.12f} .. {float(upper):.12f} (approx)")
