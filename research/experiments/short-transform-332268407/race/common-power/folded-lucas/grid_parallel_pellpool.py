"""Check a pooled Pell order test at reduced size. Bound full sizes without forming A or Q."""

from math import isqrt, lcm, log2, prod
from statistics import median
from time import process_time

import gmpy2
import numpy as np
from flint import arb, ctx, fmpz, fmpz_mpoly_ctx

from grid_parallel_pelldiagonal import COEFFS, diagonal
from grid_strip_holdout import small_primes

EXPONENT = 13_466_917  # https://www.mersenne.org/primes/?press=M13466917
WHEEL_BITS = 748_920
SMOOTH = 1 << 14
LIMIT = 1 << 26
COUNT = 1 << 23


def identity():
    """Verify the pooled split equation including the cleared c^7 denominator."""
    c, p, h, m, u = fmpz_mpoly_ctx.get(("c", "p", "h", "m", "u")).gens()
    r, t, order = c**4, c * p**2, p**8
    d = 9 * t**4 + 216 * t**3 + 1902 * t**2 + 6744 * t + 5009
    e = -12288 * t**3 + 3068 * t**2 + 1360 * t - 516
    four_v = m * order + h * r * e - 4 * u
    residual = u * four_v - h * r**2 * d + m
    four_n = 4 + h * t**4 * (t**4 * d + e)
    assert (1 + u * order) * (4 + order * four_v) - four_n == order**2 * residual
    scaled = m * p**2 * u - c**7 * h * (12288 * u + r * (9 * t + 216))
    tail = (
        h * r * ((1902 * r - 3068 * u) * t**2 + (6744 * r - 1360 * u) * t + 5009 * r + 516 * u)
        + 4 * u**2
        - m
    )
    assert r * t**3 * scaled == c**7 * (tail + residual)


def pooled(base, step, prime, multipliers):
    """One common exponent, with cancellation at nonunits and at x = 1."""
    modulus = prod(1 + h * step for h in multipliers)
    exponent = lcm(*multipliers) * (step // prime)
    x = gmpy2.powmod(base, exponent, modulus)
    numerator = gmpy2.gcd(modulus, gmpy2.powmod(x, prime + 1, modulus) - x)
    denominator = gmpy2.gcd(modulus, x * x - x)
    return gmpy2.divexact(numerator, denominator)


def individual(base, step, prime, multipliers):
    """Run the same order check separately at each label."""
    answer = gmpy2.mpz(1)
    for h in multipliers:
        n = 1 + h * step
        x = gmpy2.powmod(base, (n - 1) // prime, n)
        if gmpy2.powmod(x, prime + 1, n) == x and gmpy2.gcd(x * x - x, n) == 1:
            answer *= n
    return answer


def reduced():
    prime = (1 << 61) - 1
    c = 5
    t = c * prime**2
    step = gmpy2.mpz(diagonal(t) - 1)
    multipliers = [*range(1, 28, 2), 181, 1005]
    assert fmpz(prime).is_prime() and t >= 4096
    assert prime**2 > (1 << 24) * max(multipliers) ** 2 * c**18
    assert step % prime**8 == 0 and step % prime**9 != 0
    assert sum(v * t**i for i, v in enumerate(reversed(COEFFS))) == 4 * (step + 1)
    labels = {h: 1 + h * step for h in multipliers}
    assert gmpy2.gcd(labels[3], labels[25]) == 11
    assert gmpy2.gcd(labels[9], labels[23]) == 7
    hits = [h for h, n in labels.items() if fmpz(int(n)).is_prime()]
    assert hits == [181, 1005]
    print("Reduced h, FLINT prime h", multipliers, hits)

    # Decode at most two hits from the first two coefficients after extraction.
    answer = pooled(2, step, prime, multipliers)
    product_h, sum_h = divmod((answer % step**3 - 1) // step, step)
    delta = isqrt(sum_h**2 - 4 * product_h)
    assert [(sum_h - delta) // 2, (sum_h + delta) // 2] == hits

    # Test both kinds of cancellations on a small subset including a shared factor.
    subset = [3, 25, *hits]
    for base in (1, 11, labels[181], labels[181] + 1):
        expected = prod(
            labels[h]
            for h in hits
            if pow(int(base), int((labels[h] - 1) // prime), int(labels[h])) not in (0, 1)
        )
        assert pooled(base, step, prime, subset) == expected
        assert individual(base, step, prime, subset) == expected

    # Include the product, lcm and gcds in timings. FLINT classification is separate.
    for sample in (multipliers[:8], multipliers):
        expected = prod(labels[h] for h in hits if h in sample)
        times = []
        for test in (pooled, individual):
            elapsed = []
            for _ in range(3):
                start = process_time()
                result = test(2, step, prime, sample)
                elapsed.append(process_time() - start)
                assert result == expected
            times.append(1_000 * median(elapsed))
        print(
            "Reduced count, Q bits, pooled and individual median CPU ms",
            len(sample),
            prod(labels[h] for h in sample).bit_length(),
            *times,
        )


def wheel():
    """Locate the crossing with logs, then verify both sides with exact primorials."""
    estimate = 0.0
    reciprocal = arb(2)
    for count, p in enumerate(small_primes(550_000)):
        if p == 2:
            continue
        estimate += log2(p)
        reciprocal *= arb(p) / (p - 1)
        if estimate >= WHEEL_BITS:
            w = fmpz.primorial_ui(p) // 2
            assert (w // p).bit_length() <= WHEEL_BITS < w.bit_length()
            assert w == int(gmpy2.primorial(p) // 2)
            factor = next(k for k in range(1, 8, 2) if k * w % 8 == 5)
            print("B, odd prime count, W bits, c/W", p, count, w.bit_length(), factor)
            return w * factor, reciprocal
    raise AssertionError("wheel threshold not reached")


def smooth_pool():
    """Count odd smooth h by excluding the unique large prime of each other h."""
    assert SMOOTH**2 > LIMIT
    flags = np.ones(LIMIT // 2, dtype=bool)
    flags[0] = False
    for p in range(3, isqrt(LIMIT) + 1, 2):
        if flags[p // 2]:
            flags[p * p // 2 :: p] = False
    flags[: SMOOTH // 2] = False
    large = np.flatnonzero(flags)
    del flags
    large *= 2
    large += 1

    def count(bound):
        # Each rejected h is r*p, r odd and p > SMOOTH, in exactly one way.
        r = np.arange(1, bound // SMOOTH + 1, 2)
        rejected = np.searchsorted(large, bound // r, side="right").sum()
        return (bound + 1) // 2 - int(rejected)

    low, high = 0, LIMIT
    assert count(high) >= COUNT
    while high - low > 1:
        mid = (high + low) // 2
        if count(mid) < COUNT:
            low = mid
        else:
            high = mid
    assert count(high) == COUNT and count(low) == COUNT - 1
    # Every odd prime power through high with prime <= SMOOTH is itself selected.
    # Multiples of p^e in the pool correspond bijectively to smooth h <= high/p^e.
    common = 1
    log_product = arb(0)
    for p in small_primes(SMOOTH):
        if p == 2:
            continue
        power = 1
        valuation = 0
        while power * p <= high:
            power *= p
            valuation += count(high // power)
        common *= power
        log_product += valuation * arb(p).log()
    assert common % high == 0
    check_limit = 4 * SMOOTH
    assert count(check_limit) == sum(common % h == 0 for h in range(1, check_limit, 2))
    print(
        "Smooth count to limit, selected count, last h, L bits",
        count(LIMIT),
        COUNT,
        high,
        common.bit_length(),
    )
    return high, common, log_product


def length(log_value, radix=2):
    return 1 + int((log_value / arb(radix).log()).floor().unique_fmpz())


def full_sizes():
    c, reciprocal = wheel()
    high, common, log_h_product = smooth_pool()
    # P > 2^(EXPONENT-1). The bit bounds certify the split exclusion even at high.
    assert 2 * (EXPONENT - 1) > 24 + 2 * high.bit_length() + 18 * c.bit_length()
    assert max(c.bit_length(), common.bit_length(), high.bit_length()) < EXPONENT
    # 4A = t^4(-516 + O(t)), so P divides A exactly eight times.
    assert COEFFS[-5:] == (-516, 0, 0, 0, 4) and EXPONENT > 10
    # P² = 1 mod 8. Evaluate 4n at the actual residue of t to check 2 | A.
    assert c % 8 == 5
    assert sum(v * 5**i for i, v in enumerate(reversed(COEFFS))) % 8 == 4
    log_p = (arb(2) ** EXPONENT - 1).log()
    log_t = arb(c).log() + 2 * log_p
    assert log_t > arb(4096).log()
    # Evaluate 4A/t^12 by Horner in 1/t, with directed interval arithmetic.
    inv_t = (-log_t).exp()
    normalized = arb(0)
    for coefficient in reversed(COEFFS[:-1]):
        normalized = normalized * inv_t + coefficient
    log_a = 12 * log_t + (normalized / 4).log()
    log_exponent = arb(common).log() + log_a - log_p
    # log(1+hA) - log(hA) lies between 0 and 1/A for every selected h.
    error = arb(0, (-log_a).exp())
    first = log_a + error
    last = log_a + arb(high).log() + error
    log_q = COUNT * first + log_h_product
    assert length(first, 10) > 100_000_000
    assert 26 * COUNT < length(log_a) - 1 and high + 1 <= 1 << 26
    assert length(last) <= 333_000_000
    width = 4480
    bound = 23 + arb(333_000_000 * arb(2).log()).log() / arb(2).log()
    bound -= arb(width) * (EXPONENT - 1 - width) / 333_000_000
    assert bound < -130
    print("Shared prime base, width and log2 union bound", width, bound.str(13))
    print("Endpoints, decimal digits and bits", [(length(x, 10), length(x)) for x in (first, last)])
    for name, value in (("A", log_a), ("L A/P", log_exponent), ("Q", log_q)):
        print(name, "log2, bits", (value / arb(2).log()).str(26), length(value))
    # Charge one full-width residue write per squaring, with no reads or other work.
    squares = length(log_exponent) - 1 + EXPONENT
    byte_count = (length(log_q) + 7) // 8
    annual_bytes = 320 * 10**9 * 365 * 86400
    years = byte_count * squares / annual_bytes
    print("Q bytes, squarings, write-only years at 320 GB/s", byte_count, squares, years)
    # L >= 1 in any subpool. P < 2^EXPONENT and every label exceeds A.
    floor_bits = length(log_a) - 1
    max_labels = (8 * annual_bytes) // (floor_bits * floor_bits)
    assert max_labels == 731
    print("Maximum labels even with subpools, write model", max_labels)
    # Generic rough-integer model only. It does not establish a prime in the pool.
    print("Reciprocal wheel density", reciprocal.str(18))
    for log_n in (first, last):
        rate = reciprocal / log_n
        chance = 1 - (1 - rate) ** COUNT
        print(
            "Heuristic rate, expected primes, independent hit probability",
            rate.str(13),
            (COUNT * rate).str(13),
            chance.str(13),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    started = process_time()
    identity()
    full_sizes()
    reduced()
    print("Total CPU seconds", process_time() - started)
