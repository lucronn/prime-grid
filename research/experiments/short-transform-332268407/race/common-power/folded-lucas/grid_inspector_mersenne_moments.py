"""Binary moments of the correctly folded Mersenne subset row."""

import resource
from functools import cache
from time import process_time

from flint import fmpz

from grid_inspector_mersenne_dyadic import depth, fold_bins, prefix_mask
from grid_inspector_mersenne_subset import square_row


@cache
def stages(h):
    """Bit masks with bit i set at each address where coordinate i is zero."""
    full = (1 << (1 << h)) - 1
    result = []
    for i in range(h):
        stride = 1 << i
        result.append((stride, full // ((1 << stride) + 1)))
    return result


def moments(bits, h):
    """Substitute X=1+Y on a binary row of width 2**h."""
    for stride, low in stages(h):
        bits ^= (bits >> stride) & low
    return bits


def column(g, h):
    """Literal formal column for step g and the corresponding odd length."""
    width = 1 << h
    count = -pow(g, -1, 2 * width) % (2 * width)
    bits = 0
    for i in range(count):
        bits ^= 1 << (g * i % width)
    return bits


@cache
def build_mask(h):
    """Build the sharp single linear functional by triangular substitution."""
    width = 1 << h
    rows = [moments(column(1 + 8 * t, h), h) for t in range(width // 8)]
    # Boolean subset sums give pivot row j = XOR of all submasks of j.
    for bit in range(h - 3):
        step = 1 << bit
        for j in range(len(rows)):
            if j & step:
                rows[j] ^= rows[j - step]
    if h >= 5:
        assert rows[-1] == sum(1 << (width - gap) for gap in (9, 3, 1))
    mask = 0
    for j in reversed(range(1, len(rows))):
        pivot = 1 << (8 * j - 1)
        assert rows[j] & -rows[j] == pivot
        # Each subset sum includes t = 0 once. The target is one in every row.
        if (rows[j] & mask).bit_count() % 2 == 0:
            mask |= pivot
    # Pair every selected positive moment with moment one to remove signs.
    mask |= (mask.bit_count() & 1) << 1
    mask |= 1
    assert all((row & mask).bit_count() % 2 == 1 for row in rows)
    return mask


def aggregate(row, p, h):
    """Combine equal low-bit addresses before extracting their moments."""
    bits = fold_bins(row, p, h)
    return (moments(bits, h) & build_mask(h)).bit_count() & 1


def check_columns():
    checks = 0
    for h in range(3, 13):
        width = 1 << h
        start = process_time()
        mask = build_mask(h)
        elapsed = process_time() - start
        endpoints, turns = prefix_mask(h)
        for g in range(1, 2 * width, 2):
            if g % 8 not in (1, 7):
                continue
            bits = column(g, h)
            transformed = moments(bits, h)
            assert moments(transformed, h) == bits
            result = (mask & transformed).bit_count() % 2
            predicted = int(g % width in (1, width - 1))
            d = -pow(g, -1, 2 * width) % (2 * width)
            prefixes = sum((a * d + width - 1) // width for a in endpoints)
            assert result == predicted == (turns ^ (prefixes & 1))
            checks += 1
        if h >= 5:
            degree = max(i.bit_count() for i in range(width) if mask >> i & 1)
            assert degree == h - 1 and mask.bit_length() - 1 == width - 9
            print(
                "h, moments, top index, degree, setup ms",
                h,
                mask.bit_count(),
                width - 9,
                degree,
                round(elapsed * 1000, 3),
            )
    print("Formal comparisons", checks)


def small():
    checks = 0
    for p in range(5, 18, 2):
        m = (1 << p) - 1
        row = square_row(m)
        prime = int(fmpz(m).is_prime())
        # The derivation uses h < p. For p = 3 the sign class is constant.
        for h in range(depth(p), min(p, 13)):
            assert aggregate(row, p, h) == prime
            checks += 1
    print("Prime decision checks", checks)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (6, 7))
    start = process_time()
    check_columns()
    small()
    print("CPU seconds", process_time() - start)
