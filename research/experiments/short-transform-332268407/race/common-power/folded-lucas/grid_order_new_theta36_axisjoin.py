"""Check both grid replies using one progression shared by every start."""
from ctypes import c_uint8, c_uint32
from math import gcd
from random import Random
from tempfile import TemporaryDirectory

from flint import ctx, fmpz
import numpy as np

import grid_order_new_theta36_axisperiod as period
import grid_order_new_theta36_axisrounds as rounds
from grid_order_new_theta36_axissparse import timed
from grid_order_new_theta36_screenyield import linked, prove


# Multiples of the other polynomial, equal to one in the requested register.
LEFT_UNIT = rounds.Q * rounds.Q.pow_mod(len(rounds.LEFT)-1, rounds.P)
RIGHT_UNIT = rounds.P * rounds.P.pow_mod(len(rounds.RIGHT)-1, rounds.Q)
LEFT_TAGS = np.array(list(rounds.LEFT), dtype=np.uint32)
RIGHT_TAGS = np.array(list(rounds.RIGHT), dtype=np.uint32)


def register(bits, tags):
    """Fold by the register period before weighting any positions."""
    rows, tail = divmod(len(bits), len(tags))
    folded = np.bitwise_xor.reduce(bits[:rows*len(tags)].reshape(rows, len(tags)), axis=0)
    if tail:
        folded[:tail] ^= bits[-tail:]
    return int(np.bitwise_xor.reduce(tags[folded != 0]))


def word(bits):
    left = rounds.unpack(register(bits, LEFT_TAGS))
    right = rounds.unpack(register(bits, RIGHT_TAGS))
    return rounds.pack((left*LEFT_UNIT + right*RIGHT_UNIT) % (rounds.P*rounds.Q))


def matrix_for(lib, q, stride, width):
    """Invert one packed prefix at spacing q into individual marks."""
    count = stride*width
    prefix = period.sweep(lib, (q-1)//2, q, count)
    packed = np.ctypeslib.as_array(prefix)
    previous = packed << 1
    previous[1:] |= packed[:-1] >> 63
    packed ^= previous
    little = packed.astype("<u8", copy=False).view(np.uint8)
    return np.unpackbits(little, count=count, bitorder="little").reshape(width, stride)


def shared(lib, q, stride, width, offsets):
    matrix = matrix_for(lib, q, stride, width)
    selected = matrix.T[offsets].reshape(2, -1)
    pilot = int(np.bitwise_xor.reduce(selected[0]))
    return matrix, pilot, [word(bits) for bits in selected]


def inputs(q, rows):
    if q == 28_001:
        # Keep this control free of duplicates within and across groups.
        k = ((1 << 29)+24*q-1)//(24*q)
        stride = 1750
        assert 2*k <= stride < 3*k and stride % 35 == 0
        eligible = [a for a in range(k, 2*k) if gcd(1+12*q+24*q*a, 35) == 1]
        sample = Random(2310).sample(eligible, 2*rows)
        starts = [(q-1)//2+q*a for a in sample]
        return [starts[:rows], starts[rows:]], q*stride
    return rounds.reduced_draw(Random(2310), q, 26 if rows == 48 else 25, 35, rows)


def verify(lib, q, matrix, offsets, pilot, words):
    """Check every bit, including skipped rows, by an independent divisor sieve."""
    counts = (c_uint32*2)()
    flags = (c_uint8*matrix.size)()
    lib.check_marks(12*q+1, 24*q, matrix.size, counts, flags)
    reference = np.ctypeslib.as_array(flags).reshape(matrix.shape)
    assert np.array_equal(reference, matrix)
    for i, group in enumerate(offsets):
        hits = np.flatnonzero(reference.T[group])
        if i == 0:
            assert pilot == len(hits) % 2
        for tags, poly in ((LEFT_TAGS, rounds.P), (RIGHT_TAGS, rounds.Q)):
            value = np.bitwise_xor.reduce(tags[hits % len(tags)])
            assert int(value) == rounds.pack(rounds.unpack(words[i]) % poly)
        print("Group, distinct rows, marked positions", i, len(set(group)), len(hits))
    print("All checked positions, primes, marks", matrix.size, *counts)


def benchmark(lib, old, q, rows):
    groups, d = inputs(q, rows)
    width = rounds.SIZE//rows
    stride = d//q
    offsets = np.asarray(groups)//q
    assert np.all(np.asarray(groups) == (q-1)//2+q*offsets)
    assert d == q*stride and offsets.min() >= 0 and offsets.max() < stride
    assert fmpz(q).is_prime() and 24*d*width+13 < q**3
    print("q, B, w, distinct labels", q, stride, width, width*len(np.unique(offsets)))

    def pooled():
        matrix, pilot, words = shared(lib, q, stride, width, offsets)
        chosen = 1-pilot
        index, n = rounds.locate(groups[chosen], d, width, words[chosen])
        return matrix, pilot, words, index, n, n is not None and prove(n, [q], 0, 2)

    def first_proof(start, marks=None, *, single_factor=False):
        for j in range(width):
            if marks is not None and not marks[j]:
                continue
            label = 24*(start+j*d)+13
            ok = linked(label, q, 2) if single_factor else prove(label, [q], 0, 2)
            if ok:
                return j+1, label
        raise AssertionError("No proof on this row")

    def first_marked_proof():
        flags = matrix_for(lib, q, stride, width)
        return first_proof(groups[0][0], flags[:, offsets[0, 0]])

    (matrix, pilot, words, index, n, proof), elapsed = timed(pooled, 3)
    (attempts, prime), direct_ms = timed(lambda: first_proof(groups[0][0]), 21)
    first, first_ms = timed(first_marked_proof, 3)
    assert first == (attempts, prime)
    assert fmpz(prime).is_prime()
    assert n is not None and not proof and not fmpz(n).is_prime()
    print("Pilot, words, index, nomination, proof, CPU ms", pilot, *map(hex, words),
          index, n, proof, elapsed)
    print("First proof, attempts, direct ms, shared table ms", prime, attempts,
          direct_ms, first_ms)
    if q == 28_001:
        starts = groups[0]+groups[1]
        assert len(set(starts)) == 512
        direct, total_ms = timed(lambda: [first_proof(c) for c in starts], 5)
        for c, offset, result in zip(starts, offsets.flat, direct, strict=True):
            assert first_proof(c, matrix[:, offset]) == result
            assert fmpz(result[1]).is_prime()
        print("All 512 starting rows, attempts, mean direct ms",
              sum(result[0] for result in direct), total_ms/len(starts))

        def all_rows(use_grid):
            # All labels here have the same one-factor certificate. Use
            # the specialized verifier on both sides of this comparison.
            grid = matrix_for(lib, q, stride, width) if use_grid else None
            return [first_proof(c, grid[:, a] if use_grid else None, single_factor=True)
                    for c, a in zip(starts, offsets.flat, strict=True)]

        sequential, sequential_ms = timed(lambda: all_rows(False), 7)
        filtered, filtered_ms = timed(lambda: all_rows(True), 7)
        assert sequential == filtered == direct
        print("512 proofs, single-factor direct ms, shared table ms", sequential_ms, filtered_ms)
    if d <= 1 << 23:
        seeds = rounds.row_seeds(rows, width)

        def prior():
            reply = rounds.select(old, groups, d, width, seeds)
            return reply, reply[-1] is not None and prove(reply[-1], [q], 0, 2)

        (reply, ok), old_ms = timed(prior, 3)
        assert reply == (pilot, words[1-pilot], index, n) and proof == ok
        print("Previous two reads, CPU ms", old_ms)
    verify(lib, q, matrix, offsets, pilot, words)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        lib = period.compile_reader(folder)
        old = rounds.compile_reader(folder)
        for q, rows in ((32_749, 48), (16_381, 256), (28_001, 256)):
            benchmark(lib, old, q, rows)
