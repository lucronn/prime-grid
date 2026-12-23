"""One weighted mask read with aggregate or conditional local count bounds."""

import ctypes
from fractions import Fraction
from functools import cache
from math import comb
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx

from grid_parallel_pelldiskmiddense import SIZE, Z, dense_product, dense_sweep
from grid_parallel_pelldiskmiddensecontrol import control
from grid_parallel_pelldiskmiddensereuse import replay
from grid_scalar_double import compile_native

CANDIDATES = 15_202_085
PREFIX = 5 * (SIZE // 8)
LOW = Fraction(110, 10**9)
HIGH = Fraction(180, 10**9)
PAIR = Fraction(13, 10)
SQUARE = Fraction(7644, 10**13)
HALF = Fraction(1, 2)


@cache
def first_singleton(groups, total):
    """Probability the first odd bucket holds one item, before check bits."""
    if not total or not groups:
        return Fraction(0)
    ways = Fraction(0)
    for k in range(total + 1):
        multiplicity = comb(total, k) * (groups - 1) ** (total - k)
        if k == 1:
            ways += multiplicity
        elif k % 2 == 0:
            ways += multiplicity * first_singleton(groups - 1, total - k)
    return ways / groups**total


def aggregate_bound():
    lower = [first_singleton(6, t) for t in range(10)]
    # Four marked ranks, with a triple preceding the remaining singleton.
    lower[4] += Fraction(4 * comb(6, 2), 6**4) * Fraction(23, 24)
    means = (CANDIDATES * LOW, CANDIDATES * HIGH)
    ratio = PAIR * sum(means)
    b = lower[4] / (4 * (ratio - 3))
    a = b * ratio
    assert 0 < a < 6 * b and 12 * b >= 1
    for x in range(1, 7):
        h = a * x - b * x * (x - 1)
        assert h <= 1
        for f in range(4):
            assert h - 3 * b * f <= lower[x + f] * x / (x + f)
    bounds = [a * mu - b * PAIR * mu * mu - 3 * b * CANDIDATES * SQUARE for mu in means]
    assert bounds[0] == bounds[1] > HALF
    print("First odd singleton lower bounds", *lower[:7])
    print("a, b, aggregate bound", float(a), float(b), float(bounds[0]))


def prefix_bound(clean, possible):
    """Backward conditioning on reaching a residue class without a proposal."""
    limit = PREFIX // 8
    extras = possible[:limit] & ~clean[:limit]
    value = Fraction(0)
    for group in reversed(range(4)):
        mask = 0x11 << group
        c = int(np.bitwise_count(clean[:limit] & mask).sum())
        e = int(np.bitwise_count(extras & mask).sum())
        f_cap = SQUARE * c
        g_cap = (HIGH + SQUARE) * e
        gain = min(mu * (1 - PAIR * (mu + f_cap + g_cap)) for mu in (LOW * c, HIGH * c))
        assert 0 <= value <= HALF
        value += (1 - value) * gain - value * (f_cap + g_cap / 3)
        print(
            "Class, eligible, extras, gain, bound",
            group,
            c,
            e,
            float(gain),
            float(value),
        )
    assert value > HALF


def selected_label(rank, clean):
    """Invert a public eligible rank by counting set bits in blocks."""
    blocks = clean.reshape(-1, 4096)
    cumulative = np.bitwise_count(blocks).sum(axis=1).cumsum()
    i = int(cumulative.searchsorted(rank + 1))
    prior = int(cumulative[i - 1]) if i else 0
    labels = np.flatnonzero(np.unpackbits(blocks[i], bitorder="little"))
    return i * 32768 + int(labels[rank - prior])


def aggregate_label(words, tickets, clean):
    for group, word in enumerate(map(int, words)):
        if word >> 26 == 0:
            continue
        rank = word & ((1 << 24) - 1)
        expected = 4 * group + ((word >> 24) & 3)
        if rank < len(tickets) and tickets[rank] == expected:
            return selected_label(rank, clean)
    return None


def prefix_label(words, clean):
    for group, word in enumerate(map(int, words)):
        if word >> 25 == 0:
            continue
        j = 4 * (word & ((1 << 25) - 1)) + group
        if j < PREFIX and clean[j >> 3] & (1 << (j & 7)):
            return j
    return None


def reducers(folder):
    path = compile_native(
        folder, "grid_parallel_pelldiskmiddenseprobe", "-shared", "-fPIC"
    )
    native = ctypes.CDLL(path)
    byte = np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS")
    word = np.ctypeslib.ndpointer(dtype=np.uint32, ndim=1, flags="C_CONTIGUOUS")
    width = ctypes.c_uint32
    native.aggregate.argtypes = [byte, byte, byte, word, width, width]
    native.prefix.argtypes = [byte, word, width]
    native.aggregate.restype = native.prefix.restype = None
    return native


def reference(marks, clean, tickets):
    """Verify both packed summaries independently, one small block at a time."""
    full = np.zeros(6, dtype=np.uint32)
    part = np.zeros(4, dtype=np.uint32)
    base = 0
    block = 1 << 17
    assert PREFIX % (8 * block) == 0
    for start in range(0, len(marks), block):
        section = slice(start, start + block)
        live = np.unpackbits(clean[section], bitorder="little").view(np.bool_)
        active = np.unpackbits(marks[section], bitorder="little")
        ranks = np.flatnonzero(active[live]).astype(np.uint32) + base
        values = tickets[ranks].astype(np.uint32)
        codes = ranks | ((4 + values % 4) << 24)
        np.bitwise_xor.at(full, values // 4, codes)
        base += int(live.sum())
        if 8 * start < PREFIX:
            indices = np.flatnonzero(active).astype(np.uint32) + 8 * start
            np.bitwise_xor.at(part, indices % 4, (indices // 4) | (1 << 25))
    assert base == len(tickets)
    return full, part


def synthetic(native, clean, tickets):
    marks = np.zeros_like(clean)
    for label in (10, 24):
        marks[label // 8] |= 1 << (label % 8)
    full = np.zeros(6, dtype=np.uint32)
    part = np.zeros(4, dtype=np.uint32)
    native.aggregate(marks, clean, tickets, full, SIZE, CANDIDATES)
    native.prefix(marks, part, PREFIX)
    assert aggregate_label(full, tickets, clean) == prefix_label(part, clean) == 24
    # A triple with XOR rank 3 precedes rank 4 in bucket one.
    mock = np.array([0, 1, 2, 0, 5], dtype=np.uint8)
    live = np.array([31] + [0] * 4095, dtype=np.uint8)
    sample = np.array([23] + [0] * 4095, dtype=np.uint8)
    full.fill(0)
    native.aggregate(sample, live, mock, full, 32768, len(mock))
    assert aggregate_label(full, mock, live) == 4
    mock[3] = 3
    assert aggregate_label(full, mock, live) == 3
    print("Synthetic proposals and triple rejection or alias checked")


def kernel_check(native):
    """Compare the power-of-two kernel with a direct read at three depths."""
    first, last = 64, 16
    width = 4 * (first + last)
    unit = 1 + Z**4

    def segment(size, bit):
        if bit == 25:
            return unit ** (size - 1)
        if 1 << bit >= size:
            return 0 * Z
        return unit ** (size - 1 - (1 << bit))

    for q in (4, 8, 12):
        marks, _ = dense_product(q, width)
        flags = np.array([int(marks[j]) for j in range(width)], dtype=np.uint8)
        actual = np.zeros(4, dtype=np.uint32)
        native.prefix(np.packbits(flags, bitorder="little"), actual, width)
        expected = np.zeros(4, dtype=np.uint32)
        for bit in range(26):
            kernel = segment(first, bit) * Z ** (4 * last) + segment(last, bit)
            if (1 << bit) == first:
                kernel += segment(last, 25)
            product = marks * kernel
            for group in range(4):
                expected[group] |= int(product[width - 4 + group]) << bit
        assert np.array_equal(actual, expected)
        print("Kernel exponent, labels and marks", q, width, int(flags.sum()))


def benchmark(clean):
    with TemporaryDirectory() as folder:
        native = reducers(folder)
        kernel_check(native)
        sieve = compile_native(folder, "grid_parallel_pelldiskmiddensecontrol")
        sweep = compile_native(folder, "grid_parallel_pelldiskmiddense")
        baseline, tail = control(sieve, 27)
        assert tail == 0xD1947BE118B490D1B90F8BB9355DA738C15729501D377747DB8359
        marks = np.frombuffer(baseline, dtype=np.uint8)
        assert dense_sweep(sweep, 4, SIZE) == baseline
        assert dense_sweep(sweep, 4, PREFIX) == baseline[: PREFIX // 8]
        start = process_time()
        tickets = np.random.default_rng(20261219).integers(
            24, size=CANDIDATES, dtype=np.uint8
        )
        ready = process_time()
        full = np.zeros(6, dtype=np.uint32)
        part = np.zeros(4, dtype=np.uint32)
        native.aggregate(marks, clean, tickets, full, SIZE, CANDIDATES)
        split = process_time()
        native.prefix(marks, part, PREFIX)
        end = process_time()
        print(
            "CPU seconds, tickets, full, prefix",
            ready - start,
            split - ready,
            end - split,
        )
        ref_full, ref_part = reference(marks, clean, tickets)
        assert np.array_equal(full, ref_full) and np.array_equal(part, ref_part)
        print("Six 27-bit words", *full)
        print("Four 26-bit words", *part)
        synthetic(native, clean, tickets)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    aggregate_bound()
    clean, possible = replay()
    prefix_bound(clean, possible)
    benchmark(clean)
