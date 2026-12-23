"""Limits on combining cyclic sums and prime-divisor certificates."""

import resource
from collections import Counter
from fractions import Fraction
from math import ceil, gcd, isqrt, prod
from time import process_time

from flint import arb, ctx

from grid_inspector_mersenne_support import class_counts
from grid_inspector_prune import prime_list
from grid_reciprocal_conic_bounds import prime_count

P = 332_192_831
GROUPS = 12
PERIOD_LIMIT = 1 << 30
STAGE_BITS = 29_000_000
BANDS = [2**i for i in range(1, 8)]


def sieve_bounds():
    """Verify the uniform inequalities without rounding the products."""
    for b in BANDS:
        mass = sum(Fraction(2, i) for i in range(b, 2 * b))
        assert mass <= Fraction(5, 3)
    assert sum(2 * b for b in BANDS) * 8 == 4064
    assert (5 * arb(1).exp() / 24) ** 8 < arb(2) ** -6
    assert 40**3 < 2**16
    assert len(BANDS) * Fraction(10, 3) < 24
    assert 1 - Fraction(7, 40) - Fraction(1, 2**116) - Fraction(
        8 + 2**140, 2**150
    ) > Fraction(1, 2)
    for d in (2, 1 << GROUPS):
        minimum = (4064 + 24) * d + 150
        print(
            "Roots per prime, log2 minimum length, density exponent",
            d,
            minimum,
            24 * d + 1,
        )
    assert (P - 3) // 2 - (4088 * 2 + 150 + 3) == 166_088_085


def period_budget():
    """Cross-check the ordinary and residue-refined prime counts."""
    count = prime_count(PERIOD_LIMIT)
    assert count == sum(class_counts(PERIOD_LIMIT)) + 2 == 54_400_028
    log_step = 30 * (isqrt(PERIOD_LIMIT) + ceil(count / GROUPS))
    assert log_step == 136_983_120
    span_bits = log_step + STAGE_BITS + GROUPS.bit_length()
    assert span_bits <= P // 2 - 3
    roots = 1 << GROUPS
    assert 4088 * roots + 150 <= STAGE_BITS
    lower_bits = STAGE_BITS - 24 * roots - 1 - GROUPS
    assert lower_bits == 28_901_683
    print(
        "Primes, log2 step bound, sum span, other positions exponent",
        count,
        log_step,
        span_bits,
        lower_bits,
    )


def common_steps(limit, groups):
    """Cover all periods by grouped multiples, reduced-sized construction."""
    primes = prime_list(limit)
    cutoff = max(isqrt(limit), 2 << groups)
    small = 1
    for q in prime_list(cutoff):
        power = q
        while power * q <= limit:
            power *= q
        small *= power
    large = [q for q in primes if q > cutoff]
    steps = [small * prod(large[i::groups]) for i in range(groups)]
    assert all(any(step % m == 0 for step in steps) for m in range(1, limit + 1))
    return steps


def build_cube(p, steps, tests):
    """Add a step only if every new subset passes all the divisibility checks."""
    powers = {q: pow(2, p, q) for q in tests}
    assert all(power != 1 for power in powers.values())
    sums = [0]
    factors = []
    for step in steps:
        for a in range(1, 10_001):
            new = [s + a * step for s in sums]
            if all(
                (power - (1 + 4 * t) ** 2) % q
                for q, power in powers.items()
                for t in new
            ):
                sums += new
                factors.append(a)
                break
        else:
            raise AssertionError("Reduced search bound exceeded")
    assert len(sums) == len(set(sums)) == 1 << len(steps)
    return sums, factors


def cube_check(p, limit, groups, cutoff):
    """Check that two formal inputs differ at zero yet have identical histograms."""
    tests = prime_list(cutoff)
    steps = common_steps(limit, groups)
    sums, factors = build_cube(p, steps, tests)
    assert (1 + 4 * max(sums)).bit_length() <= p // 2
    for t in sums:
        x = 1 + 4 * t
        assert x % 3
        assert all(pow(2, p, q) != pow(x, 2, q) for q in tests)
    for m in range(1, limit + 1):
        even = Counter(s % m for i, s in enumerate(sums) if i.bit_count() % 2 == 0)
        odd = Counter(s % m for i, s in enumerate(sums) if i.bit_count() % 2 == 1)
        assert even == odd
    # The zero position occurs on just one side.
    assert sums[0] == 0 and min(sums[1:]) > 0
    if p < 2000:
        modulus = prod(tests)
        assert all(gcd((1 << p) - (1 + 4 * t) ** 2, modulus) == 1 for t in sums)
    print(
        "Exponent, periods, primes, positions, multipliers, upper bit length",
        p,
        limit,
        len(tests),
        len(sums),
        factors,
        max(sums).bit_length(),
    )


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (6, 7))
    ctx.threads = 1
    start = process_time()
    sieve_bounds()
    period_budget()
    cube_check(1279, 256, 4, 4096)
    cube_check(P, 1024, 4, 4096)
    print("CPU seconds", process_time() - start)
