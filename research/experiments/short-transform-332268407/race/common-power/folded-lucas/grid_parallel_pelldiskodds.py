"""Conditional one-proof probability after decoding the shifted disk sums."""

from fractions import Fraction
from math import comb, factorial, isqrt

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pelldisk import M, T
from sieve import prime_stats

CLEAN = 8_334_407
SQUARE_PART = 8_774_195
LOW = Fraction(110, 10**9)
HIGH = Fraction(180, 10**9)
DEGREE = 8


def large_square_tail():
    """Sum the per-label model caps 1/(p(p-1)) using four secants and a dyadic tail."""
    x = T
    count, total = prime_stats(x)
    bound = Fraction(0)
    for _ in range(4):
        next_count, next_total = prime_stats(2 * x)
        left = Fraction(1, x * (x + 1))
        right = Fraction(1, 2 * x * (2 * x - 1))
        slope = (right - left) / (x - 1)
        size = next_count - count
        bound += left * size + slope * (next_total - total - (x + 1) * size)
        x *= 2
        count, total = next_count, next_total
    # Each subsequent (x, 2x] contains at most 2x/30 primes by the central binomial.
    assert x > 2**30
    return SQUARE_PART * (bound + Fraction(4, 30 * x))


def translate(coefficients, start, width):
    """Coefficients after substituting start + width*t."""
    return [
        sum(
            coefficients[k] * comb(k, j) * start ** (k - j) * width**j for k in range(j, DEGREE + 1)
        )
        for j in range(DEGREE + 1)
    ]


def moment_bound(tolerance):
    """Minorize P(X>=1) - P(Z>=4) on the whole allowed interval for E[X]."""
    lower = [0, 1]
    upper = [0] * 4
    for k in range(2, DEGREE + 1):
        sign = (-1) ** k
        term = sign * (1 + sign * tolerance) / factorial(k)
        lower.append(-term)
        if k >= 4:
            upper.append(comb(k - 1, 3) * term)
    start = LOW * CLEAN
    width = (HIGH - LOW) * CLEAN
    extra = HIGH * (SQUARE_PART - CLEAN)
    success = translate(lower, start, width)
    overflow = translate(upper, start + extra, width)
    # The Bernstein basis is nonnegative and sums to one on [0, 1].
    bernstein = [
        sum(
            (success[j] - overflow[j]) * Fraction(comb(i, j), comb(DEGREE, j)) for j in range(i + 1)
        )
        for i in range(DEGREE + 1)
    ]
    assert min(bernstein) in (bernstein[0], bernstein[-1])
    return min(bernstein)


def reduced():
    """Directly count lattice points on a small translated disk and compare prime flags."""
    q = 1 << 20
    k = 1 + (15 << 16)
    count = 1 << 19
    step = 15 * q
    first = k + q
    top = first + (count - 1) * step
    radius = isqrt(top)
    # For each possible odd square mod q, pick the unique root between 0 and q/4.
    roots = np.zeros(q // 8, dtype=np.int64)
    odd = np.arange(1, q // 4, 2, dtype=np.int64)
    roots[(odd * odd % q) // 8] = odd
    assert np.all(roots)
    y = np.arange(4, radius + 1, 4, dtype=np.int64)
    y = y[y * y % 15 == 1]
    root = roots[((k - y * y) % q) // 8]
    marks = np.zeros(count, dtype=np.bool_)
    for base in range(0, radius + q // 2, q // 2):
        for sign in (-1, 1):
            x = base + sign * root
            n = x * x + y * y
            keep = (x > 0) & (n <= top) & (x * x % 15 == 1)
            assert np.all(n[keep] % step == first)
            indices = (n[keep] - first) // step
            np.logical_xor.at(marks, indices, True)
    labels = first + step * np.arange(count, dtype=np.int64)
    primes = np.fromiter((fmpz(int(n)).is_prime() for n in labels), dtype=np.bool_, count=count)
    assert not np.any(primes & ~marks)
    assert (primes.sum(), marks.sum()) == (68_644, 73_093)
    print(
        "Reduced labels, primes and marked composites", count, primes.sum(), (marks & ~primes).sum()
    )

    width = 9
    groups = count // width
    true = primes[: groups * width].reshape(groups, width).sum(axis=1)
    total = marks[: groups * width].reshape(groups, width).sum(axis=1)
    clean = int((true > 0).sum())
    over = int((total >= 4).sum())
    success = int(((true > 0) & (total <= 3)).sum())
    assert (groups, clean, over, success) == (58_254, 42_257, 1_304, 40_953)
    assert clean - over <= success
    print("Groups, any prime, overflow, decodable with a prime", groups, clean, over, success)
    ratio = groups * int((true * (true - 1)).sum()) / int(true.sum()) ** 2
    print("Reduced second factorial moment / mean squared", ratio)


def main():
    assert T == 71_582_789 and M == 332_192_808
    ctx.threads = 1
    ctx.prec = 128
    reference = arb.const_euler().exp() * arb(T).log() / (M * arb(2).log())
    print(
        "Rough prime probability, expected clean and extra",
        *(float(x) for x in (reference, CLEAN * reference, (SQUARE_PART - CLEAN) * reference)),
    )
    print(
        "Expected clean interval and extra cap",
        *(float(x) for x in (CLEAN * LOW, CLEAN * HIGH, (SQUARE_PART - CLEAN) * HIGH)),
    )
    square = large_square_tail()
    print("Large-square allowance", float(square))
    for percentage in (3, 5, 6, 7):
        before = moment_bound(Fraction(percentage, 100))
        final = before - square
        if percentage == 5:
            assert final > Fraction(53, 100)
        print("Tolerance %, before squares, final", percentage, float(before), float(final))
    reduced()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to check the disk model")
    main()
