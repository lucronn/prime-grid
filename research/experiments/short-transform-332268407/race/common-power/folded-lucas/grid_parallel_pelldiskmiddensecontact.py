"""Direct bilinear Hecke reading of the dense grid and anchor tests."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import gcd, isqrt

import numpy as np
from flint import ctx, nmod_poly

from grid_parallel_pelldisklog import square_series, triangular_series
from grid_parallel_pelldiskmiddense import SIZE, Q, field_and_filter
from grid_parallel_pelldiskmiddensecheck import literal
from grid_parallel_pelldiskmidweight import transpose
from grid_parallel_pellproject import word


def compose_delta(bits, width):
    """Reverse the transposed triangular shifts to compose with Delta."""
    levels = []
    step = 1
    while 9 * step < width:
        mask = ((1 << step) - 1) << step
        period = 2 * step
        while period < width:
            mask |= mask << period
            period *= 2
        levels.append((step, mask))
        step *= 2
    keep = (1 << width) - 1
    for step, mask in reversed(levels):
        part = bits & mask
        for a in range(3, isqrt((width - 1) // step) + 1, 2):
            bits ^= part << (step * (a * a - 1))
        bits &= keep
    values = np.unpackbits(
        np.frombuffer(bits.to_bytes((width + 7) // 8, "little"), dtype=np.uint8),
        bitorder="little",
    )
    return nmod_poly(values[:width].tolist(), 2)


def positive_faber(n, limit):
    """Return [z^(8i−1)] F_n(J), 1<=i<=limit, with the pole removed."""
    power = (n - 1) // 8
    assert n == 8 * power + 1
    width = power + limit + 1
    rhs = np.zeros(n + 1, dtype=np.uint8)
    rhs[n] = 1
    coeff = transpose(rhs)[n::-8]
    source = int.from_bytes(np.packbits(coeff, bitorder="little").tobytes(), "little")
    lifted = compose_delta(source, width)
    inverse = triangular_series(width).inverse_series_trunc(width)
    expansion = lifted.mul_low(inverse.pow_trunc(n, width), width)
    assert expansion.truncate(power + 1) == 1
    return (expansion - 1).right_shift(power)


@cache
def divisors(n):
    small = [d for d in range(1, isqrt(n) + 1, 2) if n % d == 0]
    return small + [n // d for d in reversed(small) if d * d != n]


def hecke_terms(n, m):
    return [n * m // (d * d) for d in divisors(gcd(n, m))]


def correction_coefficient(w, e, short):
    while w % 2 == e % 2 == 0:
        w //= 2
        e //= 2
    if w % 2 != e % 2:
        return 0
    return (
        sum(
            int(short[(index + 1) // 8])
            for index in hecke_terms(w, e)
            if index % 8 == 7
        )
        % 2
    )


def check_anchors():
    """All offsets on three labels, including cross-checks by divisor reindexing."""
    period = 1 << 8
    size = 3
    largest = 1 + 30 * (size - 1)
    cap = period * largest // 8
    gamma = triangular_series(cap + 1).mul_low(square_series(cap + 1), cap + 1)
    tests = individual = legal = 0
    exceptions = Counter()
    short = triangular_series(1 << 20).inverse_series_trunc(1 << 20)
    for a in range(largest):
        n = 1 + a * period
        limit = (largest - a) * (period // 8)
        positive = positive_faber(n, limit)
        if a <= 2:
            for i in range(1, limit + 1):
                indices = hecke_terms(n, 8 * i - 1)
                assert all(
                    index % 8 == 7 and (index + 1) // 8 < 1 << 20 for index in indices
                )
                assert sum(
                    int(short[(index + 1) // 8]) for index in indices
                ) % 2 == int(positive[i])
                individual += 1
        convolution = gamma.mul_low(positive, limit + 1)
        for j in range(size):
            k = 1 + 30 * j
            if a < k:
                e = k - a
                correction = 0
                for w in range(1, a + 1):
                    if correction_coefficient(w, e, short):
                        assert (w + e) % 8 == 0
                        correction ^= int(gamma[(a - w) * period // 8])
                if a < (e & -e):
                    assert correction == 0
                    legal += 1
                if correction:
                    exceptions[k] += 1
                assert int(convolution[e * period // 8]) ^ correction == literal(
                    1 + period * k
                )
                tests += 1
    assert exceptions == {61: 22}
    print(
        "Anchors, legal, corrections, individual Hecke coefficients",
        tests,
        legal,
        exceptions,
        individual,
    )


def layout(width, u):
    """Pairs carry the exponent of the root and the anchor or extraction index."""
    assert width % u == 0 and u & (u - 1) == 0
    groups = defaultdict(list)
    for r in range(u):
        b, a = divmod(1 + 30 * r, 2 * u)
        groups[b].append((r, a))
    for b, rows in groups.items():
        columns = [(u * t, 2 * u * (b + 15 * t)) for t in range(width // u) if b or t]
        if columns:
            yield rows, columns
    yield [(0, 0)], groups[0]


def pack(poly):
    bits = np.asarray(poly.coeffs(), dtype=np.uint8)
    return int.from_bytes(np.packbits(bits, bitorder="little").tobytes(), "little")


def combine(root, terms):
    masks = [0] * 27
    for exponent, bits in terms:
        weight = word(root**exponent)
        for bit in range(27):
            if weight >> bit & 1:
                masks[bit] ^= bits
    return masks


def rectangle(field, q, blocks, step=30):
    """Contract the row and column series first, then compare to the mark vector."""
    scale = 1 << (q - 3)
    limit = max(scale * e for _, columns in blocks for _, e in columns)
    gamma = triangular_series(limit + 1).mul_low(square_series(limit + 1), limit + 1)
    expected = {}
    packed = []
    for rows, columns in blocks:
        left = [(r, pack(positive_faber(1 + (a << q), limit))) for r, a in rows]
        right = [
            (s, pack(gamma.truncate(scale * e).reverse(scale * e))) for s, e in columns
        ]
        for (r, a), (_, faber) in zip(rows, left):
            for (s, e), (_, shifted) in zip(columns, right):
                k = 1 + step * (r + s)
                assert a + e == k and a < (e & -e) and k < (1 << (q - 2)) - 1
                assert (1 + (k << q)) % 120 in (17, 113)
                assert r + s not in expected
                expected[r + s] = literal(1 + (k << q))
                assert (faber & shifted).bit_count() % 2 == expected[r + s]
        packed.append((left, right))
    for odd in range(1, 16, 2):
        root = field.gen() ** odd
        total = field.zero()
        for left, right in packed:
            one = combine(root, left)
            two = combine(root, right)
            for a, mask in enumerate(one):
                for b, other in enumerate(two):
                    if (mask & other).bit_count() % 2:
                        total += field.gen() ** (a + b)
        assert total == sum(
            (root**i for i, flag in expected.items() if flag), field.zero()
        )
    print(
        "Rectangle q, blocks, labels, marks",
        q,
        len(blocks),
        len(expected),
        sum(expected.values()),
    )
    return set(expected)


def formal_collisions():
    """Count proper-divisor and duplicate cancellations before evaluating c."""
    period = 1 << 8
    K = 61
    support = []
    for i in range(1, isqrt(period * K) + 1, 2):
        for j in range(1, isqrt((period * K - i * i) // 8) + 1):
            support.append(i * i + 8 * j * j)
    marks = [n for n, count in Counter(support).items() if count % 2]
    count = Counter()
    raw = 0
    for a in range(K):
        for n in marks:
            m = period * (K - a) - n
            if m <= 0:
                continue
            terms = hecke_terms(period * a + 1, m)
            count.update(terms)
            raw += len(terms)
    odd = sum(value % 2 for value in count.values())
    assert (raw, len(count), odd) == (24450, 23729, 23134)
    print("All anchors on k=61, total, distinct, odd", raw, len(count), odd)


def bounds():
    """Check constants in the prime count and dimensions of the block layout."""
    assert Q % 4 == 0 and Q < 1 << 29
    largest = 1 + 30 * (SIZE - 1)
    assert largest < 1 << 32
    assert 10 + Q * 7 < 10 << 28
    for signs in ((1, -1, 1, -1), (1, -1, -1, 1), (1, 1, -1, -1)):
        partial = sum(Fraction(s, 2 * i + 1) for i, s in enumerate(signs))
        assert Fraction(1, 2) < partial < Fraction(7, 4)
    assert 401 * (1 << 14) < 1 << 23
    assert (Q - 1) // 4 > 54 + 10
    cutoff = 176
    small_error = Fraction(1 << 31, 1 << (cutoff // 4))
    large_term = (8 << cutoff) + (1 << (23 + 3 * cutoff // 4))
    assert (large_term << 30) < 1 << 210
    assert (Fraction(1, 1 << 10) - small_error) / (1 << 210) > Fraction(1, 1 << 221)
    assert (Q - 1) // 2 > 29 + 222 + 1
    assert 2 * largest**2 * (1 + 4 * largest**3) < 1 << 166
    assert Q - 224 > 166
    blocks = list(layout(SIZE, 1 << 15))
    entries = sum(len(rows) * len(columns) for rows, columns in blocks)
    assert entries == SIZE and len(blocks) == 16
    kernels = sum(len(rows) + len(columns) for rows, columns in blocks)
    assert kernels == 96393
    print("Full-size blocks, labels and kernels", len(blocks), entries, kernels)
    print("Strict lower exponent for surviving indices", Q - 224)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    bounds()
    check_anchors()
    field = field_and_filter()
    for rows in (2, 4):
        assert rectangle(field, 12, list(layout(8, rows))) == set(range(8))
    # A second permitted norm residue gives a short, nonzero 2-by-2 block.
    block = ([(0, 1), (1, 7)], [(20, 120), (60, 360)])
    assert rectangle(field, 12, [block], step=6) == {20, 21, 60, 61}
    formal_collisions()
