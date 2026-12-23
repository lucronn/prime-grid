"""Count distinct coefficients after two reverse steps and screen the new corrections."""

from time import process_time

import numpy as np
from flint import ctx

from grid_parallel_pelldisk import SHIFT, H, M, T, build_z, sieve
from grid_parallel_pelldisklead import (
    first_offset,
    grouped,
    start_at,
    strikes,
    zero_branches,
)
from grid_parallel_pelldisklowlog import direct_masks
from grid_parallel_pelldisklowrank import gray
from grid_parallel_pelldiskmix import coefficients, intervals


def lower_groups(eligible, residues, width):
    """Expand the primary branch when its index is below the fold."""
    assert len(eligible) == start_at(width)
    totals = np.zeros(10, dtype=np.int64)
    for v in range(1, width.bit_length()):
        if first_offset((1 << v) - 1, width) >= len(eligible):
            break
        totals += grouped(v, eligible, residues, width=width)
    return totals[:2], totals[-2:]


def reflected(eligible, residues):
    """All upper corrections together are a single reflected mark per label."""
    middle = start_at(H // 2)
    raw = np.zeros(2, dtype=np.int64)
    for v in range(H.bit_length()):
        e = 1 << v
        limit = start_at((e * H + 2 * e - 2) // (2 * e - 1))
        if limit == middle:
            break
        raw += (limit - middle, int(eligible[middle:limit].sum()))
    requests = np.array([T - middle, int(eligible[middle:].sum())])
    zeros = zero_branches(-1, middle, T, residues, width=H // 2)
    for i in np.linspace(0, len(zeros) - 1, 53, dtype=int):
        label = 1 + 15 * (middle + int(i))
        for p, shift, step in residues:
            value = 1 - shift + step * (H - label)
            if value % p or value % (p * p) == 0:
                continue
            if p % 8 != 1 or 4 * p % 15 not in (1, 4):
                break
        else:
            assert not zeros[i]
            continue
        assert zeros[i]
    removed = np.array([int(zeros.sum()), np.count_nonzero(eligible[middle:] & zeros)])
    return raw, requests, removed


def predecessors(size, row, cost):
    """Literal reverse rule, with no assumptions about trailing zeros."""
    half = size // 2
    folded = min(row, size - 1 - row)
    target = gray(row) & (half - 1)
    assert target == gray(folded)
    for index in range(folded, half):
        offset = index - folded
        remaining = cost - offset * (size - 1 - index - folded)
        if remaining <= 0:
            break
        free, required = intervals(gray(index))
        if target & ~free == required:
            yield offset, index, remaining


def check_shapes():
    """Exhaust the reduced grids and compare the interval counts with the literal rule."""
    labels = paths = 0
    for bits in range(3, 13):
        width = 1 << bits
        unit = 1 << (3 * bits + 10)
        half = width * unit
        seen = set()
        for label in range(1, width):
            if label == width // 2:
                continue
            k = label * unit + (1 << (2 * bits + 7))
            assert k**2 % (4 * half) == 0
            upper = 2 * label > width
            predicted = {(0, 0)}
            for v in range(bits + 1):
                d = (1 << v) - 1
                if d and (2 * d + 1) * label >= 2 * width * d:
                    predicted.add((d, 0))
                if upper:
                    e = 1 << v
                    if (2 * e - 1) * label < width * e:
                        predicted.add((0, e))
                elif d and (2 * d + 1) * label >= width * d:
                    predicted.add((0, d))
            actual = set()
            for d, row, cost in predecessors(2 * half, k, k):
                for e, index, remaining in predecessors(half, row, cost):
                    assert (index, remaining) not in seen
                    seen.add((index, remaining))
                    actual.add((d, e))
                    if e:
                        signed = -e if upper else e
                        c = 1 + 2 * signed
                        assert 1 + 4 * remaining == c * (4 * k + c) - 4 * signed * half
            if upper:
                j = half - k - 1
                for a in range(1, width):
                    if k - a * (half - 1 - 2 * j - a) <= 0:
                        break
                    free, _ = intervals(gray(j + a))
                    assert gray(j) & ~free == gray(j + 1) & ~free
            assert actual == predicted
            paths += len(actual)
            labels += 1
    print("Reduced labels and distinct paths", labels, paths)


def check_coefficients():
    """Read the second predecessors from actual polynomials and check their XOR."""
    count = hits = inversions = reflections = 0
    for h in range(4, 15):
        size = 1 << h
        quarter = size // 4
        cutoff = h // 2
        table = coefficients(h - 2, cutoff)
        if h % 2 == 0:
            table[0] ^= 2  # Last scale, still delayed at this depth.
        marks = direct_masks(quarter)
        for k in range(1, size // 2):
            cost = k * (k + 1) % (2 * size)
            if not 0 < cost <= k:
                continue
            value = 0
            corrections = 0
            for d, row, b in predecessors(size, k, cost):
                j = min(row, size // 2 - 1 - row)
                for e, index, remaining in predecessors(size // 2, row, b):
                    mask = gray(index)
                    weight, rem = divmod(
                        remaining + index * (quarter - 1 - index), quarter
                    )
                    assert not rem and (weight - mask.bit_count()) % 2 == 0
                    degree = (weight - mask.bit_count()) // 2
                    bit = 0 if degree < 0 else (table[mask] >> degree) & 1
                    value ^= bit
                    if d == 0 and e:
                        corrections ^= bit
                    if d or not e or remaining > index:
                        continue
                    inverse = 0
                    for i in range(index, quarter):
                        other = b - (i - j) * (2 * quarter - 1 - i - j)
                        if other <= 0:
                            break
                        if (gray(i) ^ mask) & index == 0:
                            inverse ^= marks[other // 2].bit_count() % 2
                    assert inverse == bit
                    inversions += 1
            assert value == marks[cost // 2].bit_count() % 2
            if k > quarter and cost == k:
                assert corrections == marks[(size // 2 - k) // 2].bit_count() % 2
                reflections += 1
            count += 1
            hits += value
    print("Reduced coefficient readings, hits and inversions", count, hits, inversions)
    print("Reflections compared with direct parity", reflections)


def prize():
    z = build_z()
    assert z.bit_length() + 64 < M - SHIFT and SHIFT > 128
    assert (H // 2) % 15 == 2 and H % 15 == 4
    packed, _ = sieve(z)
    eligible = np.unpackbits(
        np.frombuffer(packed, np.uint8), bitorder="little", count=T
    )
    residues = list(strikes(z))
    initial = np.array([T, int(eligible.sum())])
    extra, zeros = lower_groups(eligible, residues, H)
    first = initial + extra - zeros
    assert tuple(first) == (91_811_351, 10_697_251)
    print("First step after screen, all and eligible", *first)
    lower, lower_zeros = lower_groups(eligible[: start_at(H // 2)], residues, H // 2)
    upper, mirrors, mirror_zeros = reflected(eligible, residues)
    assert tuple(lower) == (21_714_482, 2_530_428)
    assert tuple(lower_zeros) == (11_423_765, 1_326_335)
    assert tuple(upper) == (57_505_850, 6_697_830)
    assert tuple(mirrors) == (35_791_394, 4_167_927)
    assert tuple(mirror_zeros) == (28_330_480, 3_346_637)
    print("Lower extras and zeros", *lower, *lower_zeros)
    print("Upper extras, reflections and zeros", *upper, *mirrors, *mirror_zeros)
    print("Before second screen", *(first + lower + upper))
    print("After reflection", *(first + lower + mirrors))
    final = first + lower + mirrors - lower_zeros - mirror_zeros
    assert tuple(final) == (109_562_982, 12_722_634)
    print("After second screen", *final)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    check_shapes()
    check_coefficients()
    prize()
    print("CPU seconds", process_time() - start)
