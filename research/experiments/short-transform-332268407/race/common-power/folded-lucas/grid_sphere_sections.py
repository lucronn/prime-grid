"""Exact low binomial moments on power-of-two spheres by a short periodic transfer."""
from math import isqrt
from time import process_time

from flint import ctx
import numpy as np

from grid_run_theta import odd_pairs
from grid_sphere_tree import tree
from grid_translate_family import E

TARGET = (E-3)//2
PRECISION = 1024


def sources(size, phase):
    """Recover Y from the norm, then invert the two child permutations."""
    half = size//2
    coord = np.arange(size, dtype=np.int32)
    quadratic = (coord+2*coord*coord) % size
    inverse = np.empty_like(coord)
    inverse[quadratic] = coord
    assert np.array_equal(inverse[quadratic], coord)
    z = coord[:half, None]
    u = coord[None, :half]
    norm = (phase-1-4*quadratic[u]-quadratic[z]) % size
    y = inverse[norm*pow(3, -1, size) % size]
    origin = np.full((half, size), -1, dtype=np.int32)
    for sign in (0, 1):
        dest = (3*y-2*u+(1+4*u)*sign) % size
        origin[z, dest] = z*half+u
    assert origin.min() >= 0
    return origin


def residues(size, depths):
    """Return Z histograms modulo two for the specified depths."""
    half = size//2
    quarter = size//4
    assert size >= 4 and size & (size-1) == 0
    # The state axes are U mod half and Z mod size.
    state = np.zeros((half, size), dtype=np.uint8)
    state[0, 0] = 1
    fold = np.empty((half, half), dtype=np.uint8)
    phase = 1
    previous = None
    last = max(depths)
    for depth in range(last+1):
        if depth in depths:
            yield depth, np.bitwise_xor.reduce(state, axis=0)
        if depth == last:
            break
        if phase != previous:
            permutation = sources(size, phase)
            previous = phase
        # The two parent halves agree after translating U by one quarter.
        left, right = state[:, :half].T, state[:, half:].T
        np.bitwise_xor(left[:, :quarter], right[:, quarter:], out=fold[:, :quarter])
        np.bitwise_xor(left[:, quarter:], right[:, :quarter], out=fold[:, quarter:])
        state = fold.ravel()[permutation]
        phase = 4*phase % size


def transform(values, axis=0):
    """Subset sums on binary masks. In characteristic two this also inverts them."""
    result = np.moveaxis(values, axis, 0).copy()
    step = 1
    while step < len(result):
        blocks = result.reshape(-1, 2, step, *result.shape[1:])
        blocks[:, 0] ^= blocks[:, 1]
        step *= 2
    return np.moveaxis(result, 0, axis)


def packed(values):
    return int.from_bytes(np.packbits(values, bitorder="little"), "little")


def normalized(depth, row):
    raw = packed(transform(row))
    assert raw & ((2 << depth)-1) == 1 << depth
    return raw >> depth


def auxiliary_control():
    """Expand all three binomial factors from literal tree words."""
    size = 32
    history = []
    for depth in range(16):
        words = np.array(list(tree(depth)), dtype=np.int64)
        u, y, z = ((words-1)//4).T
        hist = np.zeros((size, size, size), np.uint8)
        np.bitwise_xor.at(hist, (u % size, y % size, (z-y) % size), 1)
        for axis in range(3):
            hist = transform(hist, axis)
        # The monomial in A^i C^k coming from Y-index j has x-degree 2i+j+k.
        series = np.zeros_like(hist)
        i, j, k = np.nonzero(hist)
        power = 2*i+j+k
        valid = power < size
        series[power[valid], i[valid], k[valid]] = 1
        assert not series[:depth].any()
        assert series[depth].sum() == series[depth, 0, 0] == 1
        history.append(series[depth:])
    checked = 0
    for precision in (1, 2, 4, 8):
        for depth in range(precision//2, len(history)-precision):
            assert np.array_equal(history[depth][:precision], history[depth+precision][:precision])
            checked += 1
    print("Full three-variable period comparisons", checked)


def control():
    """Factor the complements directly, with no sphere transitions."""
    size = 256
    history = {}
    comparisons = 0
    for depth, row in residues(size, range(192)):
        history[depth] = normalized(depth, row)
        if depth > 14:
            continue
        direct = np.zeros(size, dtype=np.uint8)
        limit = 1 << (2*depth+3)
        for z in range(1, isqrt(limit)+1, 2):
            if z % 3 and odd_pairs(limit-z*z):
                oriented = z if z % 4 == 1 else -z
                direct[(oriented-1)//4 % size] ^= 1
        assert np.array_equal(row, direct)
        comparisons += size
    periods = 0
    for precision in (1, 2, 4, 8, 16, 32, 64):
        mask = (1 << precision)-1
        for depth in range(precision//2, len(history)-precision):
            assert (history[depth] ^ history[depth+precision]) & mask == 0
            periods += 1
        if precision >= 8:
            before = precision//2-1
            assert (history[before] ^ history[before+precision]) & mask
    print("Direct residue comparisons and independent period checks", comparisons, periods)


def reduced(depth, precision):
    """The period theorem applies from depth precision//2."""
    start = precision//2
    return depth if depth < start else start+(depth-start) % precision


def prize():
    depth = reduced(TARGET, PRECISION)
    size = 1 << (depth+PRECISION-1).bit_length()
    assert (depth, size) == (547, 2048)
    _, row = next(residues(size, [depth]))
    moments = normalized(depth, row) & ((1 << PRECISION)-1)
    print("Depth, precision, reduced depth, modulus", TARGET, PRECISION, depth, size)
    print("Normalized coefficients in increasing order from bit zero", hex(moments))

    # All submasks of either mask below TARGET give zero. The surviving
    # intervals are indexed by the low nine bits with the higher bits fixed.
    high = TARGET & ~8191
    mask_a, mask_b = high | 4095, high | 4096 | 511
    assert (mask_a, mask_b) == (0x9e66fff, 0x9e671ff)
    assert mask_b < TARGET+PRECISION

    def low_parities(mask):
        first = mask & ~511
        entries = [0 if k < TARGET else moments >> (k-TARGET) & 1
                   for k in range(first, first+512)]
        return packed(transform(np.array(entries, dtype=np.uint8)))

    rows = low_parities(mask_a)
    columns = low_parities(mask_b)
    extra = columns & ~rows
    assert (rows.bit_count(), columns.bit_count(), extra.bit_count()) == (254, 243, 125)
    total = (8*rows.bit_count()+2*extra.bit_count()) << high.bit_count()
    assert total == 1_168_384
    print("Low residues in A and additional low residues in B", hex(rows), hex(extra))
    print("Disjoint parity-one aggregates", total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    auxiliary_control()
    control()
    prize()
    print("CPU seconds", round(process_time()-start, 3))
