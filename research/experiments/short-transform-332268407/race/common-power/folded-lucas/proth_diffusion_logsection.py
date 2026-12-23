"""Logarithmic sections of the unrestricted mark-and-edge product."""

from fractions import Fraction
from math import gcd, isqrt
from time import process_time

from proth_eta import EXPONENT


DEPTH = EXPONENT - 6
FULL_I = 1 << 26
RANK_I = 110_730_869
FULL_BITS = (FULL_I >> 1) - 2
CONTACT_DEGREE = 1 << 24
CONTACT_HEIGHT_BITS = 16_777_150


def mark_bit(depth, u):
    """Read the mark-only coefficient at u·2^depth using the weight of u-1."""
    q = depth - 1 + (u - 1).bit_count()
    width = (depth + u.bit_length() + 3).bit_length()
    assert width <= depth - 1
    return sum(r + ((r + 1) // 2).bit_count() == q
               for r in range(q - width, q + 1) if r % 2) % 2


def product_checks():
    height = 8191
    mask = (1 << (height + 1)) - 1
    singles = 1
    pairs = 1
    lambert = 0
    for j in range(1, height.bit_length()):
        d = (1 << j) + 1
        singles ^= singles << d
        for i in range(d, height + 1, d):
            lambert ^= 1 << i
        for i in range(1, j):
            pairs ^= pairs << (d + (1 << i))

    raw = singles << 3
    product = raw
    for j in range(5, height.bit_length()):
        for i in range(4, j):
            product ^= product << (8 + (1 << i) + (1 << j))
            product &= mask
    convolution = 0
    for i in range(height + 1):
        if (lambert >> i) & 1:
            convolution ^= product << i
        if i % 2 == 0:
            assert (lambert >> i) & 1 == (lambert >> (i // 2)) & 1
    even = int("01" * ((height + 1) // 2), 2)
    assert convolution & mask == product & even

    compressed = 0
    for n in range(height // 8 + 1):
        quotient, residue = divmod(n.bit_count(), 8)
        if residue in (0, 2, 5):
            compressed ^= pairs << (n + quotient + 1)
        if residue == 5:
            compressed ^= pairs << (n + quotient + 2)
    for i in range(height // 8 + 1):
        assert (compressed >> i) & 1 == (product >> (8 * i)) & 1

    marks = 0
    for depth in range(6, height.bit_length()):
        for u in range(1, (height >> depth) + 1):
            assert mark_bit(depth, u) == (raw >> (u << depth)) & 1
            marks += 1
    print("Log derivative, third section and mark-only checks",
          height + 1, height // 8 + 1, marks)
    labels = (5, 21, 29)
    print("Derivative and mark-only bits at 5, 21, 29",
          [(lambert >> u) & 1 for u in labels], [mark_bit(DEPTH, u) for u in labels])
    print("Set mark-only weight classes",
          [w for w in range(28) if mark_bit(DEPTH, 1 << w)])


def row(stride, offset, period, length):
    """Bit n-1 indicates period | stride*n+offset, 1 <= n <= length."""
    start = (-offset * pow(stride, -1, period) - 1) % period
    if start >= length:
        return 0
    bits = 1 << start
    step = period
    while start + step < length:
        bits |= bits << step
        step *= 2
    return bits & ((1 << length) - 1)


def rank(rows):
    pivots = {}
    for vector in rows:
        while vector:
            first = vector.bit_length()
            if first not in pivots:
                pivots[first] = vector
                break
            vector ^= pivots[first]
    return len(pivots)


def small_sections(i, j):
    """Apply every difference explicitly on a short table of section rows."""
    stride = 1 << (i - 1)
    d = (1 << i) + 1
    shifts = []
    for t in range(1, j // 2 + 1):
        shift = 1
        for k in (t, j + 1 - t):
            if k != i:
                shift *= (1 << k) + 1
        assert gcd(shift, d) in (1, 3)
        shifts.append(shift)
    blocks = 128
    samples = blocks * d
    length = samples + sum(shifts)
    stop = (stride * (length + 1)).bit_length()
    mask = (1 << samples) - 1
    low_rows = []
    full_rows = []
    for offset in range(stride):
        full = low = chosen = 0
        for k in range(1, stop + 1):
            term = row(stride, offset, (1 << k) + 1, length)
            full ^= term
            if k <= j:
                low ^= term
            if k == i:
                chosen = term
        for shift in shifts:
            full ^= full >> shift
            low ^= low >> shift
            chosen ^= chosen >> shift
        assert (low ^ chosen) & mask == 0
        low_rows.append(low & mask)
        full_rows.append(full & mask)
    cells = sum((u ^ v).bit_count() for u, v in zip(low_rows, full_rows))
    assert cells <= stride * (1 << len(shifts)) * (samples // (1 << j) + stop)
    for position in range(0, samples, d):
        block_mask = (1 << d) - 1
        assert rank((w >> position) & block_mask for w in low_rows) == stride
    assert rank(full_rows) == stride
    print("i, cutoff, independent rows, blocks, changed cells",
          i, j, stride, blocks, cells)


def bounds():
    """Only exponents are needed at the large scales."""
    assert DEPTH == 332_192_801 and DEPTH < 1 << 29
    assert all(RANK_I % n for n in range(2, isqrt(RANK_I) + 1))
    assert FULL_I.bit_count() == 1
    for i, j, s in ((FULL_I, 3 * FULL_I - 2, FULL_I),
                    (RANK_I, 2 * RANK_I + 64, RANK_I - 1)):
        g = j // 2
        assert j % 2 == 0 and i < j < 3 * i
        assert g < 1 << 27 and s + j + 40 <= DEPTH
        assert i >= 7 and 1 + Fraction(1, 128) + Fraction(DEPTH, 1 << 36) < 2
        if i == FULL_I:
            assert FULL_BITS + i - g + 1 == 0
            assert s + j + 40 == 268_435_494
        else:
            assert i - g + 1 == -31
        print("i, cutoff, section depth, prefix exponent, error exponent",
              i, j, s, s + j + 40, i - g + 1)
    d = CONTACT_DEGREE
    h = CONTACT_HEIGHT_BITS
    contact = DEPTH - h - 1
    loss = 1 + (d.bit_length() - 1) + h + d
    degree_bound = (d * (d + 1)).bit_length() + d + h
    assert d < 1 << h and contact > 268_435_495 and contact > loss + 1
    assert degree_bound < FULL_BITS
    print("Factor contact exponent, loss exponent, relation degree exponent",
          contact, loss, degree_bound)


if __name__ == "__main__":
    start = process_time()
    product_checks()
    small_sections(4, 6)
    small_sections(5, 12)
    bounds()
    print("CPU seconds", round(process_time() - start, 4))
