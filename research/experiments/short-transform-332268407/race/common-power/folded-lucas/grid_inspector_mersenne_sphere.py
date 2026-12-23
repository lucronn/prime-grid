"""Filtered binary walk for the Mersenne screen at a single shifted coordinate."""

import resource
from collections import Counter
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_census import parse
from grid_exponent_curves import records
from grid_inspector_effort import refreshed


def direct_heights(top):
    """One representative per independent sign choice, no modular reductions."""
    points = [(2, -3, 1)]
    for k in range(2, top + 1):
        for x, y, z in points:
            assert x % 8 == 2 and y % 4 == z % 4 == 1
            assert x * x + y * y + 3 * z * z == 4**k
        assert len(set(points)) == len(points) == 2 ** (k - 2)
        yield k, [u for x, y, _ in points for u in (x - y, -x - y)]
        if k < top:
            points = [
                (2 * y, 3 * z + sign * x, sign * x - z)
                for x, y, z in points
                for sign in (1, -1)
            ]


def positive_count(n):
    count = 0
    for z in range(1, isqrt(n // 6) + 1, 2):
        y2 = n - 6 * z * z
        count += isqrt(y2) ** 2 == y2
    return count


def shifted(poly):
    """Coefficients of a binary polynomial at 1+t, packed low degree first."""
    bits = poly.copy()
    for i in range((len(poly) - 1).bit_length()):
        half = 1 << i
        view = bits.reshape(-1, 2 * half)
        view[:, :half] ^= view[:, half:]
    return int.from_bytes(np.packbits(bits, bitorder="little").tobytes(), "little")


def parity_image(index, values, size):
    return np.bincount(index, weights=values, minlength=size).astype(np.uint8) & 1


def layers(m):
    """Push the two branches through an m by m table. The norm fixes coordinate c."""
    assert m >= 4 and not (m & (m - 1))
    r = np.arange(m, dtype=np.int64)
    f = (r + 2 * r * r) % m
    inverse = np.empty_like(f)
    inverse[(3 * f) % m] = r
    assert (3 * f[inverse] % m == r).all()
    a, b = np.indices((m, m), dtype=np.int64).reshape(2, -1)
    state = np.zeros(m * m, dtype=np.uint8)
    state[m - 1] = 1
    left = (2 * a - b) % m
    right = (-1 - 2 * a - b) % m
    rows = {}
    high = None
    height = 2
    for k in range(2, m + 1):
        row = parity_image(left, state, m) ^ parity_image(right, state, m)
        poly = shifted(row)
        assert (poly & -poly) == 1 << (k - 1)
        rows[k] = (poly >> (k - 1), int(row[0]))
        if height or high is None:
            c = inverse[(height - 1 - 4 * f[a] - f[b]) % m]
            moves = (m * b + (3 * c + 1 + 2 * a) % m, m * b + (3 * c - 2 * a) % m)
            if not height:
                high = moves
        else:
            moves = high
        state = parity_image(moves[0], state, m * m) ^ parity_image(
            moves[1], state, m * m
        )
        height = (height * 4) % m
    return rows


def band(rows, k, width):
    period = 1 << (width - 1).bit_length()
    threshold = 2 * width + 2
    if k >= threshold:
        k = threshold + (k - threshold) % period
    assert k + width - 1 <= max(rows)
    return rows[k][0] & ((1 << width) - 1)


def check_small(rows):
    cases = cells = 0
    for k, outputs in direct_heights(17):
        assert all(v % 4 == 1 for v in outputs)
        n = 2 ** (2 * k + 1) - 1
        hits = positive_count(n)
        assert outputs.count(1) == hits
        half = sum(n % d == 0 for d in range(1, isqrt(n) + 1, 2))
        assert hits % 2 == half % 2
        if k <= 10:
            exact = Counter(outputs)
            bound = isqrt(n)
            for u in range(-((bound + 1) // 4), (bound - 1) // 4 + 1):
                coordinate = 4 * u + 1
                label = n + 1 - coordinate * coordinate
                parity = 0
                if coordinate % 3:
                    parity = (
                        sum(label % d == 0 for d in range(1, isqrt(label) + 1, 2)) % 2
                    )
                assert exact[coordinate] % 2 == parity
                cells += 1
        for power in range(2, min(k + 2, 9)):
            m = 2**power
            counts = Counter((x - 1) // 4 % m for x in outputs)
            poly = 0
            for offset, num in counts.items():
                if num % 2:
                    sub = offset
                    while True:
                        poly ^= 1 << sub
                        if not sub:
                            break
                        sub = (sub - 1) & offset
            assert poly == ((rows[k][0] << (k - 1)) & ((1 << m) - 1))
            if m >= 2 ** (k - 1):
                assert (counts[0] - hits) % 2 == 0
            cases += 1
    print("Integer walks, modular controls, all-coordinate checks", 16, cases, cells)


def stability(rows):
    samples = 0
    for width in range(1, 65):
        for k in range(2 * width + 2, len(rows) + 3 - width):
            assert band(rows, k, width) == rows[k][0] & ((1 << width) - 1)
            samples += 1
    # A full period determines every binomial-basis coefficient.
    for d in range(64):
        begin = 2 * d + 4
        values = [(rows[i][0] >> d) & 1 for i in range(begin, begin + 64)]
        for i in range(6):
            for j in range(64):
                if j & (1 << i):
                    values[j] ^= values[j ^ (1 << i)]
        assert max((i for i, v in enumerate(values) if v), default=-1) <= d
        assert values[d] == int(d % 2 == 0)
    print("Band comparisons, binomial degrees", samples, 64)


def prize(rows):
    for p in (332192831, 332237683, 334424399, 500000117):
        k = p // 2
        print("p, k, normalized 64-bit block", p, k, hex(band(rows, k, 64)))
    # At k=2^28-d, all coefficients needed for the 30-bit coordinate fit
    # the row at k=256-d if k0>=2d+4.
    answers = []
    for d in range(85):
        k = (1 << 28) - d
        p = 2 * k + 1
        if fmpz(p).is_prime():
            parity = band(rows, k, d + 1).bit_count() % 2
            assert 256 - d >= 2 * d + 4 and parity == rows[256 - d][1]
            answers.append((p, parity))
    print("Thirty-bit coordinate parities", answers)
    short = parse(refreshed("short.csv").decode(), 334_199_999, 1, 95)
    frequency = Counter(band(rows, p // 2, 64) for p in short)
    known = [p for p in records() if p >= 261]
    marks = Counter(band(rows, p // 2, 64) for p in known)
    print(
        "Candidates, distinct blocks, min and max size",
        len(short),
        len(frequency),
        min(frequency.values()),
        max(frequency.values()),
    )
    print(
        "Known primes, blocks, candidates matching",
        len(known),
        len(marks),
        sum(frequency[x] for x in marks),
    )
    # Lucas-Lehmer can check both members without referring to the record list.
    for p in (89, 103, 521, 1033):
        assert fmpz(p).is_prime()
        residue = 4
        for _ in range(p - 2):
            residue = (residue * residue - 2) % ((1 << p) - 1)
        assert (residue == 0) == (p in (89, 521))
        if p < 128:
            partial = band(rows, p // 2, 65 - p // 2).bit_count() % 2
            assert partial != (residue == 0)
            print("Six-bit index control", p, not residue, partial)
        else:
            assert band(rows, p // 2, 64) == band(rows, 260, 64)
            print("Control", p, not residue, hex(band(rows, p // 2, 64)))


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (8, 9))
    ctx.threads = 1
    start = process_time()
    rows = layers(256)
    print("Table CPU ms", 1000 * (process_time() - start))
    smaller = layers(128)
    for k, (shifted_poly, _) in smaller.items():
        assert shifted_poly == rows[k][0] & ((1 << (129 - k)) - 1)
    check_small(rows)
    stability(rows)
    prize(rows)
    print("Total CPU seconds", process_time() - start)
