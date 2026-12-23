"""Direct projected section pairs, finite rank bounds and residue grouping tests."""

from math import isqrt
from tempfile import TemporaryDirectory

import numpy as np
from flint import ctx

from grid_parallel_pelldiskendpoint import polynomial
from grid_parallel_pelldiskmiddense import (
    SIZE,
    Q,
    R,
    dense_sweep,
    tail_from_remainder,
    word_from_poly,
)
from grid_parallel_pelldiskmiddensetransfer import add
from grid_scalar_double import compile_native


def bounds():
    """Check the exponents used in the quartic sums and projected minor."""
    d = Q // 2 + 20
    n = d - 3
    step = (n + 4) // 5
    span = d // 3
    length = span - step - 6
    # Reduced denominator after three differences and a harmonic of order <100.
    smallest = n - 4 * step - 8 - 3 - 99
    largest = n - 4 * step - 6 - 3
    assert 5 * step >= n and largest < 3 * length
    assert min(length, smallest) > 20_000_000
    assert 3 * n + 1 < 2**29 and n + 1 < 2**28
    assert span * 3 <= d and span + 50 < d
    assert 5 * (1 + 30 * (SIZE - 1)) * 49 + 49 < 2**40
    assert 5 * (1 + 30 * (SIZE - 1)) < 4 * 2**34
    assert 10 * 2**20 // 2**18 == 40 and 8**3 < 13 * 40
    assert 4 * 2**24 + 3 < 5 * 2**24 - 1
    assert pow(2, d - 2, 10) == 6
    assert 3 * 64 > 160 and 1 + 5 * 2**20 // 40 < 2**20
    print(
        "Cut, log interval, subsequence log lower, log denominator range",
        d,
        span,
        length,
        smallest,
        largest,
    )
    print("Rank lower exponent", span - 25 - 20)


def implicit_root(t, left, right, slope, other, modulus):
    w = 0
    for _ in range(5):
        f = left * t * t + slope * t + 22 + right * w * w + other * w
        w = (w - f * pow(other + 2 * right * w, -1, modulus)) % modulus
    assert (left * t * t + slope * t + 22 + right * w * w + other * w) % modulus == 0
    return w


def check_quartics():
    """Recover both implicit polynomials and compare to direct lifting."""
    modulus = 1 << 25
    cases = 0
    for left, right, slope, other, expected in (
        (80, 20, 81, 11, 6),
        (20, 80, 11, 81, 8),
    ):
        parameters = left, right, slope, other, modulus
        for t in range(32):
            w = implicit_root(t, *parameters)
            scale = -pow(other + 2 * right * w, -1, modulus)
            a = scale * (slope + 2 * left * t) % modulus
            b = scale * (left + right * a * a) % modulus
            c = scale * 2 * right * a * b % modulus
            e = scale * right * (b * b + 2 * a * c) % modulus
            assert e & -e == 1 << expected
            for shift in range(-15, 17):
                u = shift << 5
                predicted = w + u * (a + u * (b + u * (c + u * e)))
                assert implicit_root(t + u, *parameters) == predicted % modulus
                cases += 1
    print("Quartic evaluations", cases)


def matched(q, width):
    """Keep only indices with both monomials and a diagonal in the size range."""
    d = q // 2 + 8
    cut = 1 << d
    scale = 1 << (q - 3 - d)
    upper = scale * (1 + 30 * (width - 1))
    limit = isqrt(40 * cut * upper + 1)
    assert limit < cut
    high = 1 << (q // 4 + 4)
    first = {}
    for base in (1, 31, 49, 79):
        for x in range(base, limit + 1, 80):
            u = (x * x - 1) // 40
            a, r = divmod(u, cut)
            assert not r % 4 and r not in first
            first[r] = a, u % high == 0
    dropped = 0
    pairs = []
    for base in (1, 9):
        for y in range(base, limit // 2 + 1, 10):
            v = (y * y - 1) // 40
            b, s = divmod(v, cut // 4)
            r = -4 * s % cut
            if r not in first:
                continue
            a, removed = first.pop(r)
            level = a + b + int(s != 0)
            if not scale <= level <= upper:
                continue
            if removed or v % high == 0:
                j, rem = divmod(level - scale, 30 * scale)
                if not rem:
                    dropped ^= 1 << j
            else:
                assert s
                pairs.append((s, a, b))
    return d, scale, dropped, np.array(pairs, dtype=np.int64).T


def grouped(d, scale, width, pairs):
    """Measure all truncated equality tests by the first differing residue bit."""
    s, a, b = pairs
    step = 30 * scale
    hist = np.zeros((d - 1, width), dtype=np.uint8)
    tested = 0
    for i in range(step):
        rows = np.where(a % step == i)[0]
        cols = np.where(b % step == (scale - 1 - i) % step)[0]
        for start in range(0, len(rows), 128):
            block = rows[start : start + 128, None]
            j = (a[block] + b[cols] + 1 - scale) // step
            keep = (j >= 0) & (j < width)
            diff = (s[block] ^ s[cols])[keep]
            lsb = diff & -diff
            lsb[diff == 0] = 1 << (d - 2)
            bits = np.frexp(lsb)[1] - 1
            counts = np.bincount(
                bits.astype(np.int64) * width + j[keep], minlength=hist.size
            )
            hist ^= (counts.reshape(hist.shape) & 1).astype(np.uint8)
            tested += len(diff)
    words = np.bitwise_xor.accumulate(hist[::-1], axis=0)[::-1]
    print("Active sections, cross pairs in readout", len(s), tested)
    return [
        int.from_bytes(row, "little")
        for row in np.packbits(words, axis=1, bitorder="little")
    ]


def scalar_ranks(scale, width, pairs):
    """Rank after projection to three different tail bits, deduplicating monomials."""
    step = 30 * scale
    weights = [
        word_from_poly(tail_from_remainder(polynomial(1 << j, width) % R, width))
        for j in range(width)
    ]
    _, a, b = pairs
    left, right = [sorted(set(column.tolist())) for column in (a, b)]
    ranks = [0, 0, 0]
    for i in range(step):
        rows = [x for x in left if x % step == i]
        cols = [y for y in right if (y + 1 + i) % step == scale]
        bases = [{} for _ in ranks]
        for x in rows:
            indices = ((x + y + 1 - scale) // step for y in cols)
            values = [weights[j] if 0 <= j < width else 0 for j in indices]
            for bit, basis in zip((0, 107, 215), bases, strict=True):
                add(basis, sum(((v >> bit) & 1) << k for k, v in enumerate(values)))
        for k, basis in enumerate(bases):
            ranks[k] += len(basis)
    print("Distinct rows, columns, ranks at 0, 107, 215", len(left), len(right), ranks)


def reduced(exe, q, width):
    d, scale, dropped, pairs = matched(q, width)
    reference = int.from_bytes(dense_sweep(exe, q, width), "little")
    words = grouped(d, scale, width, pairs)
    assert words[-1] ^ dropped == reference
    if q >= 28:
        assert dropped == sum(
            1 << j for j in range(width) if isqrt(1 + 30 * j) ** 2 == 1 + 30 * j
        )
    matches = [
        bits
        for bits, word in enumerate(words)
        if not (polynomial(word ^ words[-1], width) % R)
    ]
    assert matches == list(range(d - 4, d - 1))
    print("Exact grouping widths", matches, "of", d - 2)
    scalar_ranks(scale, width, pairs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    bounds()
    check_quartics()
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pelldiskmiddense")
        for case in ((24, 256), (28, 256), (28, 320)):
            reduced(exe, *case)
