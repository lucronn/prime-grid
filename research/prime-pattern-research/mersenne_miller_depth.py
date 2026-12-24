"""Count Miller and Lucas–Lehmer steps without constructing the target."""

from collections import Counter
from decimal import Decimal, localcontext
from math import gcd, isqrt


def primes_through(limit):
    for candidate in range(2, limit + 1):
        if all(candidate % k for k in range(2, isqrt(candidate) + 1)):
            yield candidate


def lucas_lehmer(p, n):
    state = 4
    for _ in range(p - 2):
        state = (state * state - 2) % n
    return state


def shifted_miller(base, p, n):
    if gcd(base, n) != 1:
        return False, 0
    value = base
    for _ in range(p - 1):
        value = value * value % n
    return value in (base, n - base), p - 1


def expected_sign(base, p):
    """Evaluate the Jacobi symbol (base / M_p) for a prime base and odd p >= 3."""
    if base == 2:
        return 1  # M_p is 7 modulo 8.
    residue = (pow(2, p, base) - 1) % base
    if residue == 0:
        return 0
    legendre = pow(residue, (base - 1) // 2, base)
    assert legendre in (1, base - 1)
    sign = 1 if legendre == 1 else -1
    return sign if base % 4 == 1 else -sign


def check_small():
    first_witnesses = Counter()
    signs = Counter()
    nonunit_cases = set()
    total_checks = 0
    print("p  LL_steps  Miller_steps_per_unit  prime_bases  first_witness")
    for p in primes_through(127):
        if p == 2:
            continue
        n = (1 << p) - 1
        d = (n - 1) // 2
        assert d % 2 == 1 and d % p == 0
        assert pow(2, d, n) == 1
        limit = min(n - 2, int(2 * Decimal(n).ln() ** 2))
        first = None
        count = 0
        for base in primes_through(limit):
            passed, steps = shifted_miller(base, p, n)
            direct = pow(base, d, n)
            assert passed == (direct in (1, n - 1))
            sign = expected_sign(base, p)
            assert (sign == 0) == (steps == 0)
            assert passed == (sign != 0 and direct == sign % n)
            signs[sign, passed] += 1
            if sign == 0:
                nonunit_cases.add(p)
            if base == 3:
                assert sign == -1
            if steps:
                assert steps == p - 1
            if not passed and first is None:
                first = base
            count += 1
        residue = lucas_lehmer(p, n)
        assert (residue == 0) == (first is None)
        if p == 11:
            assert n == 23 * 89 and residue == 1736 and first == 3
            assert limit == 116 and shifted_miller(3, p, n) == (False, 10)
            assert pow(3, d, n) == 1565 and pow(3, d + 1, n) == 601
            # Multiplication by a nonunit can mask a failed Miller test.
            assert pow(89, d + 1, n) == n - 89
            assert shifted_miller(89, p, n) == (False, 0)
        if p == 31:
            assert residue == 0 and first is None
        print(p, p - 2, p - 1, count, first)
        first_witnesses[first] += 1
        total_checks += count
    print("Checked", total_checks, "base/exponent pairs")
    print("First witnesses (None for primes)", dict(first_witnesses))
    print("Jacobi sign and Miller verdict", dict(signs))
    print("Exponents with nonunit bases in range", sorted(nonunit_cases))


def base_three_at_divisor(p, k):
    """Reduce the Miller power modulo an already known small divisor of M_p."""
    assert p > 2 and all(p % i for i in range(2, isqrt(p) + 1))
    q = 2 * k * p + 1
    assert 3 < q < p * p and q.bit_length() < p
    assert pow(2, p, q) == 1 and pow(2, p, q + 2) != 1
    # For every prime divisor r of q, 2 has order p modulo r.
    # Thus r >= p+1, so q < p^2 proves q prime.
    exponent = (pow(2, p - 1, q - 1) - 1) % (q - 1)
    assert exponent % p == 0 and pow(2, exponent, q) == 1
    residue = pow(3, exponent, q)
    shifted = pow(3, exponent + 1, q)
    assert shifted == 3 * residue % q
    assert (residue in (1, q - 1)) == (shifted in (3, q - 3))
    return q, exponent, residue, shifted


def target_counts():
    p = 334_424_399
    assert expected_sign(3, p) == -1
    with localcontext() as context:
        context.prec = 60
        log_ten = Decimal(10).ln()
        log_two = Decimal(2).ln()
        for digits in (99_999_999, 100_000_000):
            print("Cutoff at 10^", digits, int(2 * (digits * log_ten) ** 2))
        # The gap between p ln 2 and ln(2^p - 1) is less than 2^(1-p).
        # Enclose it and the 60-digit rounding errors with a wider margin.
        center = p * log_two
        margin = Decimal("1e-25")
        bounds = (center - margin, center + margin)
        sizes = {int(x / log_ten) + 1 for x in bounds}
        cutoffs = {int(2 * x * x) for x in bounds}
        assert len(sizes) == len(cutoffs) == 1
        print("Target p, digits, cutoff", p, sizes.pop(), cutoffs.pop())
        print("LL steps and shifted Miller steps per unit", p - 2, p - 1)

    for k, q in ((1, 23), (4, 89)):
        small = base_three_at_divisor(11, k)
        assert small == (q, 1023 % (q - 1), 1565 % q, 601 % q)
        assert (small[2] in (1, q - 1)) == (q == 23)
    result = base_three_at_divisor(p, 25_500)
    assert result[2] not in (1, result[0] - 1)
    print("Known divisor, d mod (q-1), direct and shifted base 3 mod q", *result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the arithmetic checks")
    check_small()
    target_counts()
