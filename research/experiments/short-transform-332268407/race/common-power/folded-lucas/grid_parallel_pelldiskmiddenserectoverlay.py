"""Compare shared Jacobi signs on the actual rectangle and fixed mixed-power scores."""

from collections import Counter
from itertools import combinations
from math import comb, factorial, gcd, isqrt, lcm, prod
from pathlib import Path
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, fmpz_poly
from gmpy2 import jacobi, powmod, primorial

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserectbalance import NEW, PRIOR, read_mask
from grid_parallel_pelldiskmiddenserectclass import digest
from grid_parallel_pelldiskmiddenserectforecast import (
    EXCEPTIONS,
    frozen_quartile,
    labels,
    panel,
    size_weights,
)
from grid_parallel_pelldiskmiddenserectpatches import block_counts
from grid_parallel_pelldiskmiddenserectspot import survivors

MIN_BITS = 332_192_812


def capacity(width, height, distinct_columns=False):
    """Number of arbitrary labels covered by the square-product argument."""
    bits = (16 ** (width - 1) * 81 ** (height - 1)).bit_length()
    # D > 2^MIN_BITS, U < 2^bits. Require D > 8*16^m*U^(2m-1).
    if distinct_columns:
        pairs = (MIN_BITS - 3) // (bits + 2)
    else:
        pairs = (MIN_BITS + bits - 3) // (2 * bits + 4)
    return 2 * pairs + 1


def full_grid():
    assert A + B * arb(3).log() / arb(2).log() > MIN_BITS
    assert (1 + pow(2, A, 5) * pow(3, B, 5)) % 5 == 3
    rows = survivors()
    row_counts = [r.bit_count() for r in rows]
    data = b"".join(r.to_bytes(SIDE // 8, "little") for r in rows)
    packed = np.frombuffer(data, np.uint8).reshape(SIDE, -1)
    columns = np.zeros(SIDE, dtype=np.int64)
    for block in np.array_split(packed, 32):
        columns += np.unpackbits(block, axis=1, bitorder="little").sum(
            axis=0, dtype=np.int64
        )
    assert columns.sum() == sum(row_counts)
    assert capacity(SIDE, SIDE) == 3923
    assert capacity(SIDE, SIDE, distinct_columns=True) == 7845
    assert (2 * SIDE + 2) // 3 < 7845
    # Exactly one exponent must be divisible by three at every live cell.
    third = sum(1 << i for i in range(SIDE) if (A + 4 * i) % 3 == 0)
    assert all(
        r & (third if (B + 4 * j) % 3 == 0 else ~third) == 0 for j, r in enumerate(rows)
    )
    assert capacity(SIDE, 1) >= SIDE and capacity(1, SIDE) >= columns.max()
    print(
        "Whole, row and column capacities",
        capacity(SIDE, SIDE),
        capacity(SIDE, 1),
        capacity(1, SIDE),
    )
    print("Largest live row and column", max(row_counts), columns.max())
    for side in (300, 700):
        counts = []
        mask = (1 << side) - 1
        for y in range(0, SIDE, side):
            for x in range(0, SIDE, side):
                counts.append(
                    sum(((r >> x) & mask).bit_count() for r in rows[y : y + side])
                )
        assert sum(counts) == sum(row_counts)
        assert max(counts) <= capacity(side, side)
        print(
            "Tile side, capacity, largest live count",
            side,
            capacity(side, side),
            max(counts),
        )
    assert capacity(300, 300) >= 300**2

    # Axis-aligned boxes, or bands in either diagonal direction, translated without wrapping.
    intervals = SIDE * (SIDE + 1) // 2
    shapes = intervals**2 + 2 * (2 * SIDE - 1) * SIDE
    scans = shapes * ((2 * SIDE - 1) ** 2 - 1)
    assert scans < 2**82
    assert 4 * scans * factorial(100) * 2**55 < 100**100
    print("Number of scans, union bound", scans, 4 * scans * factorial(100) / 100**100)


def formal_check():
    """Verify the polynomial argument on every even subset of a 3 by 3 tile."""
    x = fmpz_poly([0, 1])
    unit = 16**2 * 81**2
    shifts = [unit // (16**i * 81**j) for i in range(3) for j in range(3)]
    tested = odd = 0
    for m in range(1, 5):
        for group in combinations(shifts, 2 * m):
            f = prod(x + r for r in group)
            scale = 4**m
            # Integral part of 4^m sqrt(F) by triangular coefficient matching.
            approx = scale * x**m
            for j in range(1, m + 1):
                diff = (scale**2 * f - approx**2)[2 * m - j]
                assert diff % (2 * scale) == 0
                approx += diff // (2 * scale) * x ** (m - j)
            remainder = scale**2 * f - approx**2
            if sum(r % 2 for r in group) % 2:
                constant = int(approx[0])
                assert constant % scale != 0
                assert (constant & -constant) == 1 << m.bit_count()
                odd += 1
            assert 0 <= remainder.degree() < m
            limit = scale**2 * unit ** (2 * m)
            assert sum(abs(c) for c in remainder.coeffs()) < 7 * limit
            point = 8 * limit + 1
            value = int(f(point))
            assert 0 < abs(remainder(point)) < point**m
            assert isqrt(value) ** 2 != value
            tested += 1
    print("Checked polynomial remainders, odd right edge", tested, odd)


def small_signs():
    """Enumerate a shared unit exactly, including two labels sharing 7."""
    values = (7, 13, 7 * 19, 37)
    modulus = lcm(*values)
    assert gcd(values[0], values[2]) == 7
    counts = Counter(
        tuple(int(jacobi(u, n)) for n in values)
        for u in range(modulus)
        if gcd(u, modulus) == 1
    )
    assert len(counts) == 16 and len(set(counts.values())) == 1
    print("Sign classes, units per class", len(counts), next(iter(counts.values())))


def features(records):
    """Twelve fixed mixed powers and their 66 pairwise sign products."""
    signs = []
    for index, (_, _, n) in enumerate(records):
        start = powmod(5, 1 << 11, n)
        row = []
        for t in range(3):
            current = start
            for s in range(4):
                if index % 97 == 0:
                    assert current == pow(5, (1 << (11 + s)) * 3**t, int(n))
                row.append(int(jacobi(current - 1, n)))
                if s < 3:
                    current = current**2 % n
            if t < 2:
                start = start**3 % n
        signs.append(row)
    values = np.array(signs, dtype=float)
    a, b = np.triu_indices(12, 1)
    return np.column_stack((values, values[:, a] * values[:, b]))


def overlapping(rows, dx, dy):
    """Return the source cells that have a live partner at the given shift."""
    for source, target in zip(rows, rows[dy:]):
        yield source & (target >> dx if dx >= 0 else target << -dx)


def best_shifts():
    """Fix each direction using the old mask before looking at the new survivors."""
    here = Path(__file__).parent
    old = read_mask(here / "grid_parallel_pelldiskmiddenserectwheel.bits")
    assert digest(old) == PRIOR
    shifts = []
    for x, y in ((1, 0), (0, 1), (1, 1), (-1, 1)):
        counts = [
            sum(r.bit_count() for r in overlapping(old, x * d, y * d))
            for d in range(1, 33)
        ]
        d = counts.index(max(counts)) + 1
        shifts.append((x * d, y * d))
    new = read_mask(here / "grid_parallel_pelldiskmiddenserectbalance.bits")
    assert digest(new) == NEW
    for dx, dy in shifts:
        origins = list(overlapping(old, dx, dy))
        pairs = sum(r.bit_count() for r in origins)
        kept = sum((r & n).bit_count() for r, n in zip(origins, new))
        both = sum(r.bit_count() for r in overlapping(new, dx, dy))
        print(
            "Shift, pairs, sources kept, rate, both kept",
            dx,
            dy,
            pairs,
            kept,
            kept / pairs,
            both,
        )
    return shifts


def shift_primes(dx, dy):
    u = 2 ** max(0, dx) * 3**dy
    v = 2 ** max(0, -dx)
    primes = set()
    for part in (abs(u - v), u + v, u * u + v * v):
        factors = fmpz(part).factor()
        assert prod(int(p) ** e for p, e in factors) == part
        for p, _ in factors:
            assert p.is_prime()
            if p > 2**26 and p % 6 == 1:
                primes.add(int(p))
    return primes


def pair_controls(shifts):
    candidates = set()
    for dx, dy in ((1, 0), (0, 1), (1, 1), (-1, 1)):
        for d in range(1, 33):
            primes = shift_primes(dx * d, dy * d)
            candidates.update(primes)
            if (dx * d, dy * d) in shifts:
                print(
                    "Shared candidates for winning shift",
                    dx * d,
                    dy * d,
                    sorted(primes),
                )
    raw = {}
    for p in sorted(candidates):
        columns = block_counts(pow(2, A, p), 16, p)
        rows = block_counts(-pow(3, -B, p), pow(81, -1, p), p)
        count = sum(columns[x] * rows[x] for x in columns.keys() & rows.keys())
        if count:
            raw[p] = count
        reciprocal_columns = block_counts(pow(2, -A, p), pow(16, -1, p), p)
        reciprocal_rows = block_counts(-pow(3, B, p), 81, p)
        common = reciprocal_columns.keys() & reciprocal_rows.keys()
        assert sum(reciprocal_columns[x] * reciprocal_rows[x] for x in common) == count
    assert len(candidates) == 65 and not raw
    print("All larger candidates and raw hits", len(candidates), raw)


def neighbor_scores(cases, shifts):
    locations = {(a, b) for a, b, _ in cases}
    return [
        sum(
            (a + 4 * dx * sign, b + 4 * dy * sign) in locations
            for dx, dy in shifts
            for sign in (1, -1)
        )
        for a, b, _ in cases
    ]


def ranking(shifts):
    material = primorial(1 << 24) * prod(EXCEPTIONS)
    train = panel(22, 13, 192, 192, material)
    y = np.array(labels(train), dtype=bool)
    assert (len(train), y.sum()) == (3546, 182)
    x = features(train)
    beta = (x[y].mean(axis=0) - np.average(x, axis=0, weights=size_weights(train))) / 2
    print(
        "Training features and zero-symbol labels",
        x.shape,
        np.any(x == 0, axis=1).sum(),
    )
    selected = []
    for origin in (22, 534):
        cases = panel(origin, 781, 128, 96, material)
        test = features(cases)
        scores = test @ beta
        assert all(n < 5**2048 for _, _, n in cases)
        top = sorted(frozen_quartile(scores))
        print(
            "Holdout, positions and zero-symbol labels",
            origin,
            len(cases),
            np.any(test == 0, axis=1).sum(),
        )
        neighbors = neighbor_scores(cases, shifts)
        selected.append((cases, scores, top, sorted(frozen_quartile(neighbors))))
    reference = np.array([1.0])
    observed = expected = total = 0
    for cases, scores, top, grouped in selected:
        outcomes = np.array(labels(cases), dtype=bool)
        weights = np.array(size_weights(cases))
        share = weights[top].sum() / weights.sum()
        hits = int(outcomes.sum())
        print(
            "Overlap top primes, expected",
            int(outcomes[grouped].sum()),
            hits * weights[grouped].sum() / weights.sum(),
        )
        kept = int(outcomes[top].sum())
        total += hits
        expected += hits * share
        observed += kept
        reference = np.convolve(
            reference,
            [
                comb(hits, j) * share**j * (1 - share) ** (hits - j)
                for j in range(hits + 1)
            ],
        )
        ratios = np.exp(scores)
        change = scores[outcomes].sum() - hits * np.log(
            np.average(ratios, weights=weights)
        )
        print(
            "Selected, primes, kept, expected, log-score change",
            len(top),
            hits,
            kept,
            hits * share,
            change,
        )
    assert abs(reference.sum() - 1) < 1e-12
    print(
        "Pooled primes, observed, expected, lift, upper tail",
        total,
        observed,
        expected,
        observed / expected,
        reference[observed:].sum(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    ctx.prec = 128
    begin = process_time()
    full_grid()
    formal_check()
    small_signs()
    shifts = best_shifts()
    pair_controls(shifts)
    ranking(shifts)
    print("CPU seconds", process_time() - begin)
