"""Check the sparse terminal coefficient on the geometric ternary prime grid."""

from math import prod
from time import process_time

from flint import arb, ctx, fmpz

from grid_parallel_pellseed import BASE, H, labels, shared
from grid_parallel_pellternary import CHECKPOINTS, RADIX, S, T

WORD = 1 << 50


def weight(j):
    return 1 + RADIX * j


def target():
    assert S >= 28 and S % 24 == 4 and 2 * T <= S
    assert CHECKPOINTS[262139][2] < RADIX and T < WORD // RADIX
    assert BASE % 8 == 3 and BASE % 9 == 7
    # 2*3^T + T < 3^(T+1) < 2^S. Keep these large powers symbolic.
    log_three = arb(3).log() / arb(2).log()
    assert (T + 1) * log_three < S
    log_index = S + T * log_three
    assert 438_557_963.25 < log_index < 438_557_963.5
    assert 2 * 7**4 > 8**4
    assert BASE > 2**11 and S + 1 + T * log_three < 2**30

    # Published LCM bound from grid_parallel_pellseed.md, with the six extra strikes removed.
    max_label_bits = 438_557_964
    log_floor = 1_115_484_110_583_536 - 4_752 * max_label_bits
    assert H == 52_258_292 and log_floor == 1_113_400_083_138_608
    print("log2(R*3^T)", log_index)
    print(
        "Mixed and one/two-prime terminal fraction bounds in TB",
        log_floor / 16e12,
        (log_floor - 2 * max_label_bits) / 8e12,
    )


def lookup(power, s, first, last, skip):
    """Return denominator and numerator coefficients at one ordinary nonnegative exponent."""
    high, low = divmod(power, 1 << s)
    digits = fmpz(high).str(3)[::-1]
    if len(digits) > last + 1 or "2" in digits or "1" in digits[:first]:
        return 0, 0
    size = digits.count("1")
    sign = (-1) ** size
    shift = low - size
    if not shift:
        return sign, 0
    if shift < 0 or shift % 2:
        return 0, 0
    tag = fmpz(shift // 2).str(3)
    j = len(tag) - 1 + skip
    if not first <= j <= last or tag != "1" + "0" * (j - skip):
        return 0, 0
    if j < len(digits) and digits[j] == "1":
        return 0, 0
    return 0, sign * weight(j)


def add_shift(destination, source, shift, scale):
    for power, coefficient in source.items():
        index = power + shift
        destination[index] = destination.get(index, 0) + scale * coefficient


def sparse_control(first, last, skip):
    """Expand two short polynomials independently by ordinary sparse multiplication."""
    s = 28
    denominator, numerator = {0: 1}, {}
    for j in range(first, last + 1):
        label = 1 + (3**j << s)
        new_den = denominator.copy()
        new_num = numerator.copy()
        add_shift(new_den, denominator, label, -1)
        add_shift(new_num, numerator, label, -1)
        add_shift(new_num, denominator, 2 * 3 ** (j - skip), weight(j))
        denominator, numerator = new_den, new_num

    length = last - first + 1
    assert len(denominator) == 2**length
    assert len(numerator) == length * 2 ** (length - 1)
    assert denominator.keys().isdisjoint(numerator)
    support = denominator.keys() | numerator.keys()
    probes = support | {power + 1 for power in support}
    # A forbidden ternary digit, two positions out of range and a repeated index.
    probes.update(
        {
            2 * 3**first << s,
            3 ** (first - 1) << s,
            3 ** (last + 1) << s,
            (3**first << s) + 1 + 2 * 3 ** (first - skip),
        }
    )
    for i in probes:
        expected = denominator.get(i, 0), numerator.get(i, 0)
        assert lookup(i, s, first, last, skip) == expected
    print(
        "First, last, ternary sections, denominator and numerator terms, probes",
        first,
        last,
        skip,
        len(denominator),
        len(numerator),
        len(probes),
    )


def row_control(s):
    radix = 1 << s
    h = s // 2
    exponent = (radix // 4) * 3**h
    row = [(j, int(n)) for j, n in labels(s)]
    assert 2 * 3**h + h < radix
    hits = [j for j, n in row if fmpz(n).is_prime()]
    expected = prod(n for j, n in row if j in hits)
    assert shared(prod(n for _, n in row), exponent) == expected

    word = 0
    for j, n in row:
        # The extra factor permits exact division by 2R and any 3^k with k <= h.
        y = pow(BASE, exponent, 2 * radix * 3**h * n)
        value = (y + 1) * (y * y + 1)
        index, remainder = divmod(value - 4, 2 * radix)
        assert remainder == 0 and index % 2 == 1 and index % 3**h == 0
        hit = index % n == 2 * 3**j
        assert hit == (value % n == 0) == (j in hits)
        for k in {j // 2, j}:
            assert hit == (index // 3**k % n == 2 * 3 ** (j - k))
        if hit:
            word += weight(j)
    word %= WORD
    assert word % RADIX == len(hits)
    assert word // RADIX == sum(hits) % (WORD // RADIX)
    print("s, positions, prime indices, word", s, len(row), hits, word)
    return len(row)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    ctx.prec = 100
    ctx.threads = 1
    start = process_time()
    target()
    sparse_control(1, 10, 0)
    sparse_control(5, 10, 5)
    assert sum(row_control(s) for s in range(28, 173, 24)) == 350
    print("CPU seconds", process_time() - start)
