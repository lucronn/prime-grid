"""Independent rational bounds for digit_sieve.md. No target integers are built."""

from fractions import Fraction as Q
from math import factorial, isqrt


M = 166_096_404


def log_lower(value):
    """Five terms of 2 atanh((x-1)/(x+1)), after removing powers of two."""
    shift = value.bit_length() - 1
    ratio = Q(value - 2**shift, value + 2**shift)
    return shift * Q(69314, 100000) + sum(
        2 * ratio**j / j for j in range(1, 10, 2)
    )


def exp_upper(x):
    # Bound the positive series tail by a geometric progression.
    assert 0 < x < 6
    return sum(x**j / factorial(j) for j in range(16)) + (
        x**16 / factorial(16) / (1 - x / 17)
    )


def product_upper():
    """Upper bound on prod_{p<=2^84} (1-1/p)^-1, including p=2.

    Put A(t) = sum log(p)/p^a and F(t) = sum 1/(a p^a) over powers <= t.
    For n >= 1024, n A(n) <= log(n!) + psi(n) by rounding the floor sums.
    The central binomial gives psi(n) - psi(ceil(n/2)) <= n log 2,
    hence psi(n) <= (2n + ceil(log2 n)) log 2. Integrating log x gives
    log(n!) <= n log n - n + 1 + log n. Thus A(t) <= log t + 0.41:
    2 log 2 - 1 + (1 + 2 log t + log 2)/t < 0.41 at 1024 and decreases.

    Partial summation from T=1024 to X=2^84 gives
    F(X) <= F(T) + log(84/10) + 1 + (0.41 - A(T))/log T.
    The missing higher powers cost <=3/sqrt(X) in the log product:
    <=2/X per prime through sqrt(X), then sum 1/[n(n-1)] above sqrt(X).
    """
    a_lower, f_value = Q(0), Q(0)
    for p in range(2, 1025):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            continue
        power, exponent = p, 1
        while power <= 1024:
            a_lower += log_lower(p) / power
            f_value += Q(1, exponent * power)
            power *= p
            exponent += 1
    assert a_lower > Q(635, 100) and f_value < Q(2514, 1000)
    exponent_upper = (Q(2514, 1000) + 1 + (Q(41, 100) - Q(635, 100)) /
                      (10 * Q(69315, 100000)) + Q(3, 2**42))
    return Q(84, 10) * exp_upper(exponent_upper)


def check_mass(bits, joint, bound):
    """Certify mass <= bound by (1+x)^L - 1 <= Lx/(1-Lx)."""
    length = 2 * bits
    spacing = 12 if joint else 2
    available = M//2 - 60 if joint else M - 2
    blocks = (available + spacing) // (length + spacing)
    inverse_atom = 2**200 if joint else M - 1
    cos_bound = Q(707106782, 10**9)
    assert 2 * cos_bound**2 > 1
    mismatch = Q(1, 2) if joint else Q(18, 100)
    contraction = 1 - mismatch * (1 - cos_bound)
    # Compare by cross-multiplication to avoid normalizing giant fractions.
    top = length * 2**(spacing - 1) * contraction.numerator**blocks
    bottom = contraction.denominator**blocks
    assert 2 * inverse_atom * top * bound.denominator < (bottom - top) * bound.numerator
    return blocks


def check():
    lower = sum(Q(2, j * 3**j) for j in range(1, 16, 2))
    assert Q(69314, 100000) < lower < lower + Q(9, 4 * 17 * 3**17) < Q(69315, 100000)
    product = product_upper()
    assert product < 122 < sum(Q(5**j, factorial(j)) for j in range(12))
    # Sum 1/p <= log(product) < 5. The Bonferroni gap is at most e_64.
    cutoff = 63 * 84
    sieve_error = (1 + cutoff) * Q(1, 2**1100)
    survival = 2 / product - Q(5**64, factorial(64)) - sieve_error
    assert survival > Q(163, 10000)
    print("Odd survival lower bound", float(survival))
    for joint, bits, mass in ((True, 38000, Q(401, 10**9)), (False, 100000, Q(3983, 10**9))):
        blocks = check_mass(bits, joint, mass)
        small_blocks = check_mass(cutoff, joint, Q(1, 2**1100))
        cap = 4 * (1 + mass) / (bits * Q(69314, 100000) * survival)
        assert cap < (Q(1, 100) if joint else Q(1, 250))
        print("joint" if joint else "weight", "windows", blocks, small_blocks,
              "conditional cap", float(cap))
    # McDiarmid on five 2-Lipschitz statistics. The mask weight has 15 choices.
    # 10 exp(-169/2) < 10 / 2^121. Integer interval lengths cost at most one extra.
    assert 121 * Q(69315, 100000) < Q(169, 2)
    typical = (M.bit_count() + 1) * (26 * (isqrt(M) + 1) + 1)**5
    rare = 2**40 * (Q(10, 2**121) + Q(typical, 2**200))
    assert rare < Q(1, 2**64)
    print("Rare tuple encounter upper bound", float(rare))


if __name__ == "__main__":
    check()
