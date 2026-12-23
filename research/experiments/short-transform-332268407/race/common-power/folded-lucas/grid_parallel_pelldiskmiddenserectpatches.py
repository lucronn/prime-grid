"""Find the largest patches with distinct forbidden residues after the complete screen."""

from collections import Counter
from math import prod
from pathlib import Path
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserectwheel import NEW, digest, read_mask


def prime_support(a, b):
    u, v = (2**a * 3**b, 1) if b >= 0 else (2**a, 3 ** (-b))
    primes = set()
    for small in (abs(u - v), u + v, u * u + v * v):
        assert 0 < small < 2**64
        factors = fmpz(small).factor()
        assert prod(int(p) ** e for p, e in factors) == small
        for p, _ in factors:
            assert p.is_prime()
            primes.add(int(p))
    return primes


def block_counts(value, stride, p):
    """Generate the reciprocal pass by a table of 64 by 128 products."""
    small = [pow(stride, k, p) for k in range(128)]
    large = [value * pow(stride, k, p) % p for k in range(0, SIDE, 128)]
    return Counter(a * b % p for a in large for b in small)


def extended_shifts(rows):
    """For the fixed grid, check all short gaps against both entire axes."""
    primes = set()
    shifts = 0
    for a in range(32):
        for b in range(-20, 21):
            if a == 0 and b <= 0:
                continue
            if b >= 0 and 2**a * 3**b >= 2**32:
                continue
            shifts += 1
            primes.update(p for p in prime_support(a, b) if p > 2**26)
    assert len(primes) == 501
    raw = {}
    for p in primes:
        if p % 3 != 1:
            continue
        x = pow(2, A, p)
        columns = {}
        for i in range(SIDE):
            columns.setdefault(x, []).append(i)
            x = x * 16 % p
        y = -pow(3, -B, p) % p
        step = pow(81, -1, p)
        for j in range(SIDE):
            if y in columns:
                # Check all repeated copies when the column period is short.
                for i in columns[y]:
                    assert (pow(2, A + 4 * i, p) * pow(3, B + 4 * j, p) + 1) % p == 0
                    assert not (rows[j] >> i & 1)
                raw[p] = raw.get(p, 0) + len(columns[y])
            y = y * step % p
        inverse = block_counts(pow(2, -A, p), pow(16, -1, p), p)
        direct = block_counts(-pow(3, B, p), 81, p)
        common = inverse.keys() & direct.keys()
        assert sum(inverse[r] * direct[r] for r in common) == raw.get(p, 0)
    assert raw == {102_036_673: 630}
    print(
        "Short shifts, primes, eligible, raw hits",
        shifts,
        len(primes),
        sum(p % 3 == 1 for p in primes),
        raw,
    )
    areas = [
        (w * h, w, h)
        for w in range(1, 33)
        for h in range(1, 22)
        if 2 ** (w - 1) * 3 ** (h - 1) < 2**32
    ]
    assert max(areas) == (187, 17, 11)


def check_gaps():
    # A new prime repeats a forbidden residue precisely when it divides
    # a signed fourth-power difference after cancelling powers of 2 and 3.
    allowed_shapes = [(1, 13), (2, 11), (4, 9), (10, 7), (13, 4), (14, 3), (20, 1)]
    shifts = {
        (a, b)
        for w, h in allowed_shapes
        for a in range(w)
        for b in range(1 - h, h)
        if a > 0 or b > 0
    }
    maximum = 0
    for a, b in shifts:
        maximum = max(maximum, max(prime_support(a, b)))
    assert maximum == 42_521_761
    print("Verified shifts, largest prime", len(shifts), maximum)
    return allowed_shapes


def check_boundaries(rows, shapes):
    # (column shift, row shift, witness prime, first live column, first live row)
    witnesses = [
        (0, 13, 4_795_973_261, 25, 2),
        (1, -11, 31_381_059_613, 349, 12),
        (2, 9, 247_949_113, 225, 1),
        (4, 7, 244_888_013, 280, 0),
        (10, 4, 6_879_707_137, 67, 0),
        (13, -3, 67_109_593, 38, 4),
        (14, 1, 483_183_821, 145, 0),
        (20, 0, 4_278_255_361, 129, 1),
    ]
    for a, b, p, i, j in witnesses:
        assert p > 2**26 and fmpz(p).is_prime()
        assert pow(16, a, p) * pow(81, b, p) % p == 1
        assert rows[j] >> i & 1 and rows[j + b] >> (i + a) & 1
    # An axis witness excludes every still wider or taller rectangle.
    assert any(a == 20 and b == 0 for a, b, *_ in witnesses)
    assert any(a == 0 and b == 13 for a, b, *_ in witnesses)
    for w in range(1, 22):
        for h in range(1, 15):
            inside = any(w <= x and h <= y for x, y in shapes)
            collision = any(abs(a) < w and abs(b) < h for a, b, *_ in witnesses)
            assert inside != collision


def patch_counts(rows, shapes):
    mask = np.frombuffer(
        b"".join(row.to_bytes(SIDE // 8, "little") for row in rows), dtype=np.uint8
    ).reshape(SIDE, SIDE // 8)
    best = dict.fromkeys(shapes, 0)
    origins = {}
    valid = dict.fromkeys(shapes, 0)
    placements = dict.fromkeys(shapes, 0)
    step = 384
    overlap = max(h for w, h in shapes) - 1
    for j in range(0, SIDE, step):
        block = mask[j : j + step + overlap]
        # Summing modulo 256 is exact since every patch has area below 256.
        counts = np.zeros((1 + len(block), SIDE + 1), dtype=np.uint8)
        inside = counts[1:, 1:]
        inside[:] = np.unpackbits(block, axis=1, bitorder="little")
        np.cumsum(inside, 1, dtype=np.uint8, out=inside)
        np.cumsum(inside, 0, dtype=np.uint8, out=inside)
        for w, h in shapes:
            nrows = min(step, len(counts) - h)
            top = counts[:nrows]
            bottom = counts[h : h + nrows]
            grid = bottom[:, w:] - bottom[:, :-w] - top[:, w:] + top[:, :-w]
            placements[w, h] += grid.size
            hi = int(grid.max())
            valid[w, h] += int(np.count_nonzero(grid >= 15))
            if hi > best[w, h]:
                best[w, h] = hi
                row, col = divmod(int(grid.argmax()), grid.shape[1])
                origins[w, h] = col, row + j
    for w, h in shapes:
        assert placements[w, h] == (SIDE - w + 1) * (SIDE - h + 1)
        i, j = origins[w, h]
        assert (
            sum(((row >> i) & ((1 << w) - 1)).bit_count() for row in rows[j : j + h])
            == best[w, h]
        )
        print(
            "Patch, maximum, origin, >=15 positions",
            w,
            h,
            best[w, h],
            i,
            j,
            valid[w, h],
        )
    assert list(best.values()) == [9, 11, 13, 20, 17, 14, 10, 38]
    assert valid[10, 7] == 15_353 and valid[13, 4] == 110
    assert origins[10, 7] == (1144, 5392)
    assert origins[17, 11] == (2901, 1506)
    assert sum(placements.values()) == 535_855_414
    print("Total placements", sum(placements.values()))


def main():
    start = process_time()
    ctx.prec = 100
    ctx.threads = 1
    rows = read_mask(
        Path(__file__).with_name("grid_parallel_pelldiskmiddenserectwheel.bits")
    )
    assert digest(rows) == NEW
    shapes = check_gaps()
    check_boundaries(rows, shapes)
    extended_shifts(rows)
    patch_counts(rows, shapes + [(17, 11)])
    z = 2**26
    cap = (14 * 4 * (SIDE - 1) * arb(6).log() / ((z - 14) * arb(z).log())).exp()
    assert cap < arb("1.00068")
    print("Fourteen-report survival ceiling, CPU s", cap, process_time() - start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
