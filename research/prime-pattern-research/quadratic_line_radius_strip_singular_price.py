"""Early signed-mask circuits and small exact packed multiplication controls."""

from ctypes import CDLL, c_long, c_void_p
from functools import cache
from math import ceil
from random import Random
from sys import byteorder
from time import perf_counter

import numpy as np

from primitive import multiply
from quadratic_line_radius_strip_singular_descent import normalized_child


J = 34_359_806_586
GMP = CDLL("/opt/homebrew/opt/gmp/lib/libgmp.dylib")
MUL = GMP.__gmpn_mul_n
MUL.argtypes = (c_void_p, c_void_p, c_void_p, c_long)
MUL.restype = None


@cache
def action(count, mask, prefix):
    """Squarefree terms of C_count or W_(count+1) times the indicated monomial."""
    if count == 0:
        return ((0, 0),)
    flag = 1 << (count-1)
    low = mask & (flag-1)
    terms = []
    if not mask & flag or prefix:
        for m, e in action(count-1, low, True):
            terms.append((m | flag, e))
            if not prefix:
                terms.append((m, e))
    if mask & flag:
        terms.extend((m, e+flag) for m, e in action(count-1, low, False))
    return tuple(terms)


def action_counts():
    for i in range(9):
        for prefix in (False, True):
            total = 0
            for s in range(1 << i):
                items = action(i, s, prefix)
                assert len(set(items)) == len(items)
                total += len(items)
            assert total == 3**i


def shifted(poly, choices, size, seed=False):
    """Apply Z_(len(choices)+1), or return the final C and W monomials."""
    limit = (1 << size)-1
    dim = 1 << len(choices)
    high_bits = sum(b << i for i, b in enumerate(choices))
    v = [0 if mask & high_bits else poly for mask in range(dim)]
    result = 0
    for j in reversed(range((size-1).bit_length())):
        step = 1 << j
        if not seed:
            high = v[-1] if dim == 1 else v[-1] ^ v[dim//2-1]
            result ^= (high << step) & limit
        if j == 0 and not seed:
            break
        for i in reversed(range(len(choices))):
            flag = 1 << i
            for group in range(0, dim, 2*flag):
                for s in range(flag):
                    for source, exponent in action(i, s, False):
                        offset = (2*exponent+1)*step
                        if offset < size:
                            v[group+flag+s] ^= (v[group+source] << offset) & limit
    if seed:
        return v[-1], v[dim//2-1] ^ v[-1]
    return result


def pair(choices, size, r):
    """Recover the next ratio and inverse after any number of decisions."""
    slack = 2**len(choices)-1
    prefix, other = shifted(1, choices, size+slack, True)
    a = (r-1)//2
    mask = (1 << size)-1
    return (other >> (slack-a)) & mask, (prefix >> a) & mask


def circuits():
    rng = Random(20261219)
    paths = products = correlations = 0
    for size in (1, 3, 7, 8, 9, 15, 16, 17, 31, 32, 33, 127, 128, 129, 255, 513):
        mask = (1 << size)-1
        cases = [(i, 4) for i in range(16)]
        # Fresh paths at the proposed switchover, with both extreme branch histories.
        if size in (3, 33, 255, 513):
            cases.extend((p, 8) for p in (0, 255, rng.randrange(256), rng.randrange(256)))
        for path, depth in cases:
            choices = [(path >> i) & 1 for i in range(depth)]
            r, ratio, inverse = 1, 1, 1
            for j, bit in enumerate(choices):
                t = (2 << j)-r
                U = normalized_child(ratio, t, size-1)
                Z = (U << t) & mask
                for poly in (rng.getrandbits(size), mask, 1, 1 << (size-1)):
                    computed = shifted(poly, choices[:j], size)
                    assert computed == multiply(Z, poly) & mask
                    products += 1
                    ref = int(f"{poly:0{size}b}"[::-1], 2)
                    for a in range(0, size, 2):
                        answer = ((ref >> a) & Z).bit_count() % 2
                        assert answer == (computed >> (size-1-a)) & 1
                        correlations += 1
                new = multiply(U, inverse) & mask
                reverse = (inverse ^ (new << t)) & mask
                ratio, inverse = (reverse, new) if bit else (new, reverse)
                if bit:
                    r = (4 << j)-r
            assert pair(choices, size, r) == (ratio, inverse)
            paths += 1
    print("Paths, shifted products, selected bits", paths, products, correlations)


def packed(a, b):
    """Each unsigned 32-bit limb half stores one coefficient, least degree first."""
    assert byteorder == "little"
    assert len(a) == len(b) and 8*len(a) < 2**32
    left = np.unpackbits(a, bitorder="little").astype(np.uint32)
    right = np.unpackbits(b, bitorder="little").astype(np.uint32)
    out = np.empty(2*len(left), dtype=np.uint32)
    MUL(out.ctypes.data, left.ctypes.data, right.ctypes.data, len(left)//2)
    return np.packbits(out.view(np.uint8)[::4] & 1, bitorder="little")


def tiled(left, right, size, block):
    """Accumulate the requested low bits by byte-aligned blocks."""
    n = ceil(size/8)
    count = ceil(n/block)
    x = np.pad(left[:n], (0, count*block-n)).reshape(count, block)
    y = np.pad(right[:n], (0, count*block-n)).reshape(count, block)
    out = np.zeros(n, dtype=np.uint8)
    for i in range(count):
        for j in range(count-i):
            start = (i+j)*block
            take = min(n-start, 2*block)
            out[start:start+take] ^= packed(x[i], y[j])[:take]
    if size % 8:
        out[-1] &= (1 << (size % 8))-1
    return out


def blocks():
    rng = np.random.default_rng(20261219)
    checks = 0
    for block in (1, 3, 8, 16):
        for width in (1, 8*block-1, 8*block, 8*block+1, 24*block+7, 35*block):
            n = ceil(width/8)
            ones = np.full(n, 255, dtype=np.uint8)
            a, b = (rng.integers(0, 256, n, dtype=np.uint8) for _ in range(2))
            for x, y in ((a, b), (ones, ones), (ones, b)):
                answer = tiled(x, y, width, block)
                ref = multiply(int.from_bytes(x, "little"), int.from_bytes(y, "little"))
                assert int.from_bytes(answer, "little") == ref & ((1 << width)-1)
                checks += 1
    row = rng.integers(0, 256, 2**20, dtype=np.uint8).view(np.uint64)
    dest, scratch = row.copy(), np.empty_like(row)
    start = perf_counter()
    for _ in range(16):
        np.left_shift(row, 17, out=scratch)
        np.bitwise_xor(dest, scratch, out=dest)
        np.right_shift(row[:-1], 47, out=scratch[1:])
        np.bitwise_xor(dest[1:], scratch[1:], out=dest[1:])
    elapsed = perf_counter()-start
    assert np.array_equal(row, dest)
    print("Tiled checks, 16 cached unaligned shift-XORs, seconds and logical GiB/s",
          checks, elapsed, 16/1024/elapsed)


def timer():
    rng = np.random.default_rng(20261219)
    for n in (1, 2, 3, 7, 8, 17, 34, 65):
        for _ in range(5):
            a, b = (rng.integers(0, 256, n, dtype=np.uint8) for _ in range(2))
            expect = multiply(int.from_bytes(a, "little"), int.from_bytes(b, "little"))
            assert int.from_bytes(packed(a, b), "little") == expect
    row = rng.integers(0, 256, 2**20, dtype=np.uint8)
    target = row.copy()
    start = perf_counter()
    for _ in range(32):
        np.bitwise_xor(target[64:], row[:-64], out=target[64:])
    elapsed = perf_counter()-start
    assert np.array_equal(row, target)
    print("32 cached XORs, seconds and logical GiB/s", elapsed, 32/1024/elapsed)
    timings = []
    for exponent in (12, 14, 16):
        n = 2**exponent
        a, b = (rng.integers(0, 256, n, dtype=np.uint8) for _ in range(2))
        start = perf_counter()
        result = packed(a, b)
        seconds = perf_counter()-start
        lo = multiply(int.from_bytes(a[:32], "little"), int.from_bytes(b[:32], "little"))
        hi = multiply(int.from_bytes(a[-32:], "little"), int.from_bytes(b[-32:], "little"))
        assert int.from_bytes(result[:32], "little") == lo % 2**256
        assert int.from_bytes(result[-32:], "little") == hi >> 256
        print("Binary input bytes, packed seconds", n, seconds)
        timings.append(seconds)
    return timings[-1]


def charges(splits):
    """Logical full-width shift/add traffic, including constants and initialization."""
    traffic = peak = 0
    for i in range(splits):
        size = (J >> i)+1
        width = ceil(size/8)
        h = (size-1).bit_length()
        d = 2**i
        terms = (3**i-d)*(h-1)+(1 if i == 0 else 2)*h
        # State initialization, accumulator zero, reversal, optional low correction,
        # and extracting alternate bits are counted as additional width passes.
        traffic += (terms+d+4)*width
        peak = max(peak, (d+1)*width)
    seed = (J >> (splits+1))+2**splits
    h = (seed-1).bit_length()
    traffic += (h*(3**splits-2**splits)+2**splits+3)*ceil(seed/8)
    widths = [w for i in range(splits, 17) for w in ((J >> i)+1, (J >> (i+1))+1)]
    assert len(widths) == 2*(17-splits)
    pairs = 0
    for width in widths:
        count = ceil(width/2**19)
        pairs += count*(count+1)//2
    return traffic, peak, pairs


def schedule(sample):
    for splits in (6, 7, 8, 9):
        traffic, peak, pairs = charges(splits)
        stress = traffic/2**28 + pairs/4 + 6*3600
        print("Splits, logical GiB, state bytes, pairs, sample-rate seconds, stress seconds",
              splits, traffic/2**30, peak, pairs, sample*pairs, stress)
        if splits == 8:
            assert stress < 86400
            print("Required logical GiB/s if .25 sec per pair and six hours other work",
                  traffic/2**30/(64800-pairs/4))


if __name__ == "__main__":
    action_counts()
    circuits()
    blocks()
    schedule(timer())
