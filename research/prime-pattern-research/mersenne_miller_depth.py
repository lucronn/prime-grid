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


def check_small():
    first_witnesses = Counter()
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
            if steps:
                assert steps == p - 1
            if not passed and first is None:
                first = base
            count += 1
        residue = lucas_lehmer(p, n)
        assert (residue == 0) == (first is None)
        if p == 11:
            assert n == 23 * 89 and residue == 1736 and first == 3
            assert pow(3, d, n) == 1565
        if p == 31:
            assert residue == 0 and first is None
        print(p, p - 2, p - 1, count, first)
        first_witnesses[first] += 1
        total_checks += count
    print("Checked", total_checks, "base/exponent pairs")
    print("First witnesses (None for primes)", dict(first_witnesses))


def target_counts():
    p = 334_424_399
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


if __name__ == "__main__":
    check_small()
    target_counts()
