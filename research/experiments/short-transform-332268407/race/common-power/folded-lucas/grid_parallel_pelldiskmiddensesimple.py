"""A degree-ten label weight with a 2,048-state product and no input screen."""

import ctypes
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import ctx

from grid_parallel_pelldiskmiddense import SIZE, dense_product
from grid_parallel_pelldiskmiddensecontrol import control
from grid_parallel_pelldiskmiddenseprobe import CANDIDATES, HIGH, LOW, PAIR, SQUARE
from grid_scalar_double import compile_native

STATES = 1 << 11
FLAG = 1 << 24
EXTRAS = 806_582


@cache
def ordinary(groups, eligible, extra):
    """Credit the first eligible singleton. Charge every earlier odd collision."""
    if not groups or not eligible:
        return F(0)
    total = eligible + extra
    score = F(0)
    for i in range(eligible + 1):
        for j in range(extra + 1):
            n = i + j
            ways = comb(eligible, i) * comb(extra, j) * (groups - 1) ** (total - n)
            if i == 1 and j == 0:
                score += ways
            elif n % 2 == 0 or n == 1:
                score += ways * ordinary(groups - 1, eligible - i, extra - j)
    return score / groups**total


def occupancy_check():
    """Check the four-label recurrence and count triple-first assignments."""
    for eligible in range(1, 5):
        successes = triples = 0
        for buckets in product(range(8), repeat=4):
            for bucket in range(8):
                count = buckets.count(bucket)
                if count == 3:
                    triples += sum(b > bucket for b in buckets)
                    break
                if count == 1 and buckets.index(bucket) < eligible:
                    successes += 1
                    break
        assert successes == 8**4 * ordinary(8, eligible, 4 - eligible)
        assert triples == 4 * comb(8, 2)


def credit(x, f, g):
    total = x + f + g
    if total > 15:
        return F(0)
    score = ordinary(8, x + f, g) * x / (x + f)
    bad = comb(total, 2)
    if total == 4:
        bad += 1
        score += F(x * comb(8, 2), 8**4) * F(3, 4)
    return max(F(0), score - bad * (F(1, FLAG) + F(1, STATES)))


def model():
    occupancy_check()
    assert FLAG * 8 == SIZE and CANDIDATES < SIZE // 8
    assert F(1, 8) + F(CANDIDATES, SIZE) < F(1, 4)
    assert F(CANDIDATES, 7 * FLAG) < F(1, 4)
    means = (CANDIDATES * LOW, CANDIDATES * HIGH)
    b = F(8665, 100_000)
    a = b * PAIR * sum(means)
    d, e = F(262, 1000), F(8, 100)
    assert a <= 6 * b and 4 * d >= 1 and 13 * e >= 1
    checks = 0
    for x in range(1, 7):
        h = a * x - b * x * (x - 1)
        assert h <= 1
        for f in range(4):
            for g in range(13):
                assert h - d * f - e * g <= credit(x, f, g), (x, f, g)
                checks += 1
    loss = d * CANDIDATES * SQUARE + e * EXTRAS * (HIGH + SQUARE)
    bounds = [a * mu - b * PAIR * mu**2 - loss for mu in means]
    assert bounds[0] == bounds[1] > F(1, 2)
    print("Pointwise checks, lower bound", checks, float(bounds[0]))


def linear_table(columns):
    values = np.zeros(1 << len(columns), dtype=columns.dtype)
    for i, column in enumerate(columns):
        step = 1 << i
        values[step : 2 * step] = values[:step] ^ column
    return values


@dataclass
class Weight:
    offsets: np.ndarray
    columns: np.ndarray
    projection: np.ndarray
    cubic: np.ndarray

    @classmethod
    def draw(cls, rng):
        offsets = linear_table(rng.integers(FLAG, size=3, dtype=np.uint32))
        columns = rng.integers(STATES, size=24, dtype=np.uint16)
        table = np.concatenate([linear_table(block) for block in columns.reshape(3, 8)])
        # Each 3-bit coefficient supplies independent bits to all three outputs.
        masks = [m for m in range(STATES) if m.bit_count() <= 3]
        cubic = np.zeros(STATES, dtype=np.uint8)
        cubic[masks] = rng.integers(8, size=len(masks), dtype=np.uint8)
        for i in range(11):
            slices = cubic.reshape(-1, 2, 1 << i)
            slices[:, 1] ^= slices[:, 0]
        return cls(offsets, columns, table, cubic)

    def project(self, x):
        value = 0
        while x:
            bit = x & -x
            value ^= int(self.columns[bit.bit_length() - 1])
            x -= bit
        return value

    def bucket(self, u, v):
        return v ^ int(self.cubic[self.project(u)])

    def proposal(self, words, eligible):
        for group, word in enumerate(map(int, words)):
            if word & FLAG:
                u = word ^ FLAG
                v = self.bucket(u, group)
                j = (u ^ int(self.offsets[v])) * 8 + v
                if eligible(j):
                    return j
        return None

    def read(self, native, marks):
        answer = np.zeros(8, dtype=np.uint32)
        native(marks, len(marks), self.offsets, self.projection, self.cubic, answer)
        return answer


def reducer(folder):
    library = compile_native(
        folder, "grid_parallel_pelldiskmiddensesimple", "-shared", "-fPIC"
    )
    function = ctypes.CDLL(library).weighted
    byte = np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS")
    half = np.ctypeslib.ndpointer(dtype=np.uint16, ndim=1, flags="C_CONTIGUOUS")
    word = np.ctypeslib.ndpointer(dtype=np.uint32, ndim=1, flags="C_CONTIGUOUS")
    function.argtypes = [byte, ctypes.c_uint, word, half, byte, word]
    function.restype = None
    return function


def kernel(weight, bits):
    """Expand the state product, storing terms by (exponent, state) at small width."""
    terms = {(0, 0): FLAG}
    for i in range(bits):
        column = int(weight.columns[i])
        updated = {}
        for (power, state), tag in terms.items():
            updated[power + (8 << i), state] = tag
            updated[power, state ^ column] = tag ^ (1 << i)
        terms = updated
    width = 8 << bits
    matrix = np.zeros((width, 8), dtype=np.uint32)
    for v, offset in enumerate(map(int, weight.offsets)):
        shift = weight.project(offset)
        for (power, state), tag in terms.items():
            group = v ^ int(weight.cubic[state ^ shift])
            matrix[power + 7 - v, group] ^= tag ^ offset
    return matrix


def reduced(native, weight):
    bits = 6
    width = 8 << bits
    matrix = kernel(weight, bits)
    for q in (4, 8, 12):
        series, _ = dense_product(q, width)
        flags = np.array([int(series[j]) for j in range(width)], dtype=np.uint8)
        words = weight.read(native, np.packbits(flags, bitorder="little"))
        answer = np.bitwise_xor.reduce(matrix[flags[::-1] != 0], axis=0)
        assert np.array_equal(words, answer)
        print("Kernel exponent, width, marks", q, width, int(flags.sum()))
    for j, response in enumerate(matrix[::-1]):
        assert weight.proposal(response, lambda _: True) == j

    # The 11-variable cubic composition has Boolean degree at most ten.
    slab = kernel(weight, 8)[::-1].copy()
    for i in range(11):
        rows = slab.reshape(-1, 2, 1 << i, 8)
        rows[:, 1] ^= rows[:, 0]
    assert not slab[-1].any()
    print("Single labels decoded", width)


def full_check(native, weight, folder, rng):
    exe = compile_native(folder, "grid_parallel_pelldiskmiddensecontrol")
    mask, tail = control(exe, 27)
    assert tail == 0xD1947BE118B490D1B90F8BB9355DA738C15729501D377747DB8359
    marks = np.frombuffer(mask, dtype=np.uint8)
    start = process_time()
    actual = weight.read(native, marks)
    print("Weighted read CPU seconds", process_time() - start)
    print("Eight 25-bit words", *actual)
    expected = np.zeros(8, dtype=np.uint32)
    chunk = 1 << 17
    for start in range(0, len(marks), chunk):
        flags = np.unpackbits(marks[start : start + chunk], bitorder="little")
        labels = np.flatnonzero(flags).astype(np.uint32) + 8 * start
        v = labels % 8
        u = (labels >> 3) ^ weight.offsets[v]
        states = np.zeros(len(u), dtype=np.uint16)
        for i, column in enumerate(weight.columns):
            states ^= (((u >> i) & 1) * column).astype(np.uint16)
        groups = v ^ weight.cubic[states]
        np.bitwise_xor.at(expected, groups, u | FLAG)
    assert np.array_equal(expected, actual)

    packed = np.zeros_like(marks)
    for count in range(1, 16):
        labels = (
            {SIZE - 1}
            if count == 1
            else set(map(int, rng.choice(SIZE, count, replace=False)))
        )
        packed.fill(0)
        sparse = np.zeros(8, dtype=np.uint32)
        occupancy = [0] * 8
        for j in labels:
            packed[j >> 3] |= 1 << (j & 7)
            x, v = divmod(j, 8)
            u = x ^ int(weight.offsets[v])
            group = weight.bucket(u, v)
            sparse[group] ^= FLAG | u
            occupancy[group] += 1
        assert np.array_equal(weight.read(native, packed), sparse)
        if 1 in occupancy:
            assert weight.proposal(sparse, labels.__contains__) in labels
    print("Independent full-width weighted read passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    model()
    rng = np.random.default_rng(20261220)
    weight = Weight.draw(rng)
    with TemporaryDirectory() as folder:
        native = reducer(folder)
        reduced(native, weight)
        full_check(native, weight, folder, rng)
