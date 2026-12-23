"""Quantify sparse order filters and check two false positives on the prize grid."""

from functools import partial
from itertools import combinations, product
from math import prod
from statistics import median
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_poly
from gmpy2 import gcd, mpz, powmod

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B, direct, expected
from grid_parallel_pelldiskmiddenserectbin import endpoints, long_run
from grid_parallel_pelldiskmiddenserectclass import build, digest, strike
from grid_parallel_pelldiskmiddenserectdeep import DEEP, all_short_periods, trial

SCALE = 10**12
TRIT = 1_584_962_500_721


def check_scale():
    log3 = arb(3).log() / arb(2).log()
    assert TRIT < SCALE * log3 < TRIT + 1
    for v in range(1, SIDE + 1):
        assert v * TRIT // SCALE == v * (TRIT + 1) // SCALE


def bound(mask):
    """Evaluate the support bound by antidiagonals, with exact comparisons."""
    height, width = mask.shape
    values = np.zeros(width + 1, dtype=np.int64)
    columns = np.arange(width)
    for diagonal in range(width + height - 2, -1, -1):
        start = max(0, diagonal - height + 1)
        end = min(width, diagonal + 1)
        cols = columns[start:end]
        edge = mask[diagonal - cols, cols]
        right = values[start + 1 : end + 1]
        down = values[start:end]
        continuation = np.maximum(right, down)
        split = np.minimum(right + SCALE, down + TRIT)
        values[start:end] = np.where(
            edge, np.maximum(continuation, split), continuation
        )
    score = int(values[0])
    [(u, v)] = [
        ((score - v * TRIT) // SCALE, v)
        for v in range(height + 1)
        if score >= v * TRIT and (score - v * TRIT) % SCALE == 0
    ]
    return u, v


def grid():
    _, rows = trial(False)
    prior, _ = build()
    strike(rows, [line for line in prior if line[0] > DEEP])
    old = {p for p, *_ in prior}
    strike(rows, [line for line in all_short_periods() if line[0] not in old])
    assert (
        digest(rows)
        == "9f4c1e6debb1f74068754bfd21e3d6c72ae7e49a4af75e1bb48dfacf13cb7263"
    )
    return rows


def smooth_hits(rows, p):
    """Compare both orientations of the power tables at the specified prime."""
    assert fmpz(p).is_prime()
    assert (p - 1) in ((1 << 18) * 3, (1 << 6) * 3**13)
    assert (pow(2, A - 1, p - 1) * pow(3, B - 1, p - 1)) % (p - 1) == 0
    original = []
    for reverse in (False, True):
        columns = {}
        step = pow(16, -1 if reverse else 1, p)
        x = 1
        for i in range(SIDE):
            columns[x] = columns.get(x, 0) | (1 << i)
            x = (x * step) % p
        sign = 1 if reverse else -1
        y = -pow(2, sign * A, p) * pow(3, sign * B, p) % p
        step = pow(81, sign, p)
        hits = []
        for j, row in enumerate(rows):
            bits = row & columns.get(y, 0)
            hits.append(bits)
            while bits:
                bit = bits & -bits
                i = bit.bit_length() - 1
                assert (pow(2, A + 4 * i, p) * pow(3, B + 4 * j, p) + 1) % p == 0
                bits ^= bit
            y = (y * step) % p
        if reverse:
            assert hits == original
        else:
            original = hits
    return original


def show_bound(rows):
    data = b"".join(r.to_bytes(SIDE // 8, "little") for r in rows)
    mask = np.unpackbits(
        np.frombuffer(data, dtype=np.uint8), bitorder="little"
    ).reshape(SIDE, SIDE)
    u, v = bound(mask)
    print(
        "Population, exponents, support bits",
        sum(r.bit_count() for r in rows),
        u,
        v,
        (2**u * 3**v).bit_length(),
    )
    return u, v


def survivors():
    rows = grid()
    old = show_bound(rows)
    one = smooth_hits(rows, 786433)
    two = smooth_hits(rows, 102036673)
    assert sum(r.bit_count() for r in one) == 203
    assert sum(r.bit_count() for r in two) == 142
    assert all(a & b == 0 for a, b in zip(one, two))
    print("Independent exclusions", 203, 142)
    rest = [r & ~(a | b) for r, a, b in zip(rows, one, two)]
    assert sum(r.bit_count() for r in rest) == 8_881_216
    assert (
        digest(rest)
        == "eac089324ff591f6ed2049610bc302d0e3a812d32f13436854cedc7d9b32fe7e"
    )
    assert show_bound(rest) == old == (3936, 712)
    for start in (A, B):
        assert sum((start + 4 * j) % 3 == 0 for j in range(SIDE)) == 2731
    print("Updated mask digest", digest(rest))
    return rest


def certify_both():
    """Apply the same fractional prefix argument at 2^A and 3^B."""
    precision = 11 * (SIDE - 1) + 48
    width = 4 * (SIDE - 1) + 40
    q = mpz(3) ** B
    scales = [mpz(1) << A, q]
    top_bits = A + q.bit_length() + 11 * (SIDE - 1)
    mask = (1 << precision) - 1
    for u, other in zip(scales, reversed(scales)):
        assert 1296 < 2**11 and u > 2**48
        assert 3 * (u.bit_length() - 1) > top_bits + 48
        prefix = int(((other << precision) // u) & mask)
        for _ in range(SIDE):
            assert not long_run(prefix >> (precision - width), width)
            prefix = 81 * prefix & mask
    print("Both cutoffs verified", SIDE**2, precision)


def cover(a, b, width, height, labels):
    modulus = prod(labels, start=mpz(1))
    x = powmod(5, (mpz(3) ** (b - 1)) << (a - 1), modulus)
    binary = powmod(x, 3 ** (4 * height - 3), modulus)
    ternary = powmod(x, 2 ** (4 * width - 3), modulus)
    result = mpz(1)
    for i in range(width):
        if (a + 4 * i) % 3 == 0:
            result = result * (1 + binary) % modulus
        if i + 1 < width:
            binary = powmod(binary, 16, modulus)
    for j in range(height):
        if (b + 4 * j) % 3 == 0:
            result = result * (1 + ternary + ternary * ternary) % modulus
        if j + 1 < height:
            ternary = powmod(ternary, 81, modulus)
    return gcd(result, modulus)


def valid_cutoffs(a, b, labels):
    return all(
        (n - 1) // u % u > (n - 1) // (u * u) + 1
        for u in (1 << a, 3**b)
        for n in labels
    )


def reduced():
    grids = entries = hits = multiple = 0
    for a in range(10, 94, 4):
        for b in range(5, 61, 4):
            for w, h in [(1, 1), (3, 2), (2, 3), (4, 4)]:
                high = 1 + (3 ** (b + 4 * (h - 1)) << (a + 4 * (w - 1)))
                if min(1 << a, 3**b) ** 3 < high:
                    continue
                labels = [
                    1 + (3 ** (b + 4 * j) << (a + 4 * i))
                    for i in range(w)
                    for j in range(h)
                ]
                if not valid_cutoffs(a, b, labels):
                    continue
                _, answer, count = expected(a, b, w, h)
                assert direct(labels) == answer == cover(a, b, w, h, labels)
                grids += 1
                entries += len(labels)
                hits += count
                multiple += count > 1
    assert (grids, entries, hits, multiple) == (464, 2719, 136, 5)
    print("Controls, entries, primes, multi", grids, entries, hits, multiple)


def timing():
    for side in (4, 8, 12):
        args = (162, 105, side, side)
        labels, answer, count = expected(*args)
        assert count == 1 and valid_cutoffs(162, 105, labels)
        probes = [
            partial(cover, *args, labels),
            partial(endpoints, *args, labels, 95),
            partial(direct, labels),
        ]
        assert all((n - 1) // 3**95 % 3**95 > (n - 1) // 3**190 + 1 for n in labels)
        times = [[], [], []]
        for rotation in range(6):
            for index in range(3):
                slot = (rotation + index) % 3
                begin = process_time()
                assert probes[slot]() == answer
                times[slot].append((process_time() - begin) * 1000)
        print(
            "Side, hits, cover, endpoints, direct",
            side,
            count,
            *(round(median(t), 3) for t in times),
        )


def exact_bound(mask):
    height, width = mask.shape
    values = [1] * (width + 1)
    for j in reversed(range(height)):
        for i in reversed(range(width)):
            down, right = values[i], values[i + 1]
            values[i] = max(down, right)
            if mask[j, i]:
                values[i] = max(values[i], min(3 * down, 2 * right))
    return values[0]


def support_checks():
    rng = np.random.default_rng(332192807)
    for height in range(1, 10):
        for width in range(1, 10):
            for _ in range(4):
                mask = rng.integers(0, 2, (height, width), dtype=np.uint8)
                u, v = bound(mask)
                assert 2**u * 3**v == exact_bound(mask)
    # In F5[X]/(X^36-1), normalize one term to 1 by translation and scaling.
    x = nmod_poly([0, 1], 5)
    orders = [x ** (2 * d) - x**d + 1 for d in (1, 2, 3, 6)]
    tested = 0
    for size in range(1, 4):
        for exponents in combinations(range(1, 36), size - 1):
            for weights in product(range(1, 5), repeat=size - 1):
                if (sum(weights) + 1) % 5 == 0:
                    continue
                polynomial = 1 + sum(
                    (c * x**e for e, c in zip(exponents, weights)), x * 0
                )
                mask = np.array([not polynomial % phi for phi in orders]).reshape(2, 2)
                assert exact_bound(mask) <= size
                tested += 1
    assert tested == 7841
    print("Independent mask comparisons, normalized polynomials", 324, tested)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for this replay")
    ctx.threads = 1
    ctx.prec = 128
    check_scale()
    support_checks()
    reduced()
    timing()
    certify_both()
    survivors()
