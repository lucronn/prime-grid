"""Independent exact-arithmetic checks of mirror.md's local and global constants."""

from fractions import Fraction as Q
from itertools import product
from math import ceil, factorial, gcd

from digit_check import product_upper


def local_checks():
    norms = set()
    for a, b, c in product((-1, 1), repeat=3):
        first, second = 4 - a*b, 4 - b*c
        divisor = gcd(first, second)
        raw = (-2*second*a*b, 4*second + first*b*c, -2*first)
        assert all(v % divisor == 0 for v in raw)
        row = tuple(v // divisor for v in raw)
        # Coefficients of the unreflected and reflected powers, scaled by four.
        assert sum(u*v for u, v in zip(row, (4, 8, 16))) == 0
        assert sum(u*v for u, v in zip(row, (4*a, 2*b, c))) == 0
        norms.add(sum(v*v for v in row))
    assert norms == {17, 33, 425}

    # After seven known suffix digits, at most one leading bit permits a
    # nonflag. Enlarge the half-open input cylinders to closed intervals.
    for multiplier, suffix in product((3, 5), range(128)):
        possibilities = 0
        for lead in (0, 1):
            left = Q(multiplier * (128*lead + suffix), 256)
            right = left + Q(multiplier, 256)
            possibilities += any(left - Q(6, 25) <= integer <= right + Q(6, 25)
                                 for integer in range(multiplier + 1))
        assert possibilities <= 1

    # All reflected powers differ by odd exponents. A negative sign gives a
    # unit mod 3, and both signs give units mod 5. Bound cos(pi/5) by 81/100.
    for shift, sign in product((1, 3), (-1, 1)):
        assert (1 + sign*2**shift) % 5
        assert ((1 + sign*2**shift) % 3 == 0) == (sign == 1)
    assert (4*Q(81, 100) - 1)**2 > 5
    assert Q(1, 5) + Q(4, 5)*Q(81, 100)**14 < Q(1, 4)


def decay(x):
    """Upper bound exp(-x) using the reciprocal of a positive partial sum."""
    pieces = ceil(x)
    y = x / pieces
    lower = sum(y**j / factorial(j) for j in range(17))
    scale = 10**15
    return Q(scale, int(lower * scale))**pieces


def conditioned_mass(bits):
    # Machin's identity, with a lower partial sum at 1/5 and upper at 1/239.
    pi_lower = 16*sum(Q((-1)**j, (2*j + 1)*5**(2*j + 1)) for j in range(8)) - Q(4, 239)
    assert pi_lower**2 > Q(98696, 10000)
    width = 2*(bits + 8)
    count = 83_048_201 // width
    assert 5*15 < 2**7 and 15**2 < 2**(width - 2*bits)
    rate = count * Q(98696, 20000)
    zero_flags = decay(rate * Q(2, 425))
    first_term = 4*(width - 1) * decay(rate * Q(6, 25)**2 / 5)
    assert 0 < first_term < 1
    # The h-th binomial term is at most first_term**h. Conditioning costs
    # (8/15)/(1/4), since distinct shifted frequencies never coincide.
    return 128 * Q(32, 15) * (zero_flags + first_term / (1 - first_term))


def check():
    local_checks()
    main = conditioned_mass(100000)
    sieve = conditioned_mass(5292)
    assert main < Q(30216, 10**6) and sieve < Q(1, 2**254)
    # Product over primes >= 7. The elementary prime-power estimate includes 2.
    survival = Q(15, 4) / product_upper() - Q(5**64, factorial(64)) - 5293*sieve
    gram = Q(8, 30) * 50000 * Q(69314, 100000)
    cap = (1 + main) / (gram * survival)
    assert survival > Q(313, 10000) and cap < Q(356, 100000)
    print("Conditioned mass upper bounds", float(main), float(sieve))
    print("Further survival lower bound", float(survival))
    print("Conditional prime fraction upper bound", float(cap))


if __name__ == "__main__":
    check()
