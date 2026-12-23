"""An exact butterfly for the endpoint histogram of the signed sphere tree."""

import ctypes
from itertools import combinations
from math import isqrt
from statistics import median
from tempfile import TemporaryDirectory
from time import process_time

from flint import ctx, fmpz

from grid_record_level7_predict import LAST, WIDTH, pixels
from grid_scalar_double import compile_native
from grid_sphere_lucas import certify
from grid_sphere_rare import dot, image, middles, normals
from grid_sphere_tree import tree
from grid_translate_family import E, R, locate


def phases(width):
    """Represent residues 1 mod 4 by positions in a cycle of the given width."""
    result = [-1] * width
    value = 1
    for i in range(width):
        result[value >> 2] = i
        value = (5 * value) % (4 * width)
    assert value == 1 and min(result) == 0
    return result


def packed(left, right, phase):
    """One fixed middle block, normalized to the first column at every stage."""
    size = len(left)
    width = len(phase)
    mask = (1 << width) - 1

    def at(i, j):
        return phase[(dot(left[i], right[j]) // 4) % width]

    def rotate(row, shift):
        shift %= width
        return ((row << shift) & mask) ^ (row >> (width - shift))

    state = [1] * size
    step = size // 2
    while step:
        updated = [0] * size
        for i in range(size // (2 * step)):
            for j in range(step):
                offset = i * 2 * step + j
                a = state[offset]
                b = rotate(state[offset + step], at(i, j + step) - at(i, j))
                updated[i * step + j] = a ^ b
                updated[i * step + j + size // 2] = a ^ rotate(b, width // 2)
        state = updated
        step //= 2
    total = 0
    for i, row in enumerate(state):
        total ^= rotate(row, at(i, 0))
    return total


def histogram(depth, bits):
    """Return the parity of all classes of (z−1)/4 for reduced examples."""
    h = depth + 4 - bits
    gap = depth - 2 * h
    assert h >= 1 and gap >= 0
    phase = phases(1 << (bits - 2))
    prefix = [(2 * u, y, z) for u, y, z in tree(h)]
    suffix = list(normals(h))
    total = 0
    for matrix in middles(gap):
        total ^= packed([image(matrix, p) for p in prefix], suffix, phase)
    return bytes((total >> i) & 1 for i in phase)


def valuation(x):
    assert x
    return (x & -x).bit_length() - 1


def minors():
    count = 0
    for h, gap in ((2, 0), (3, 1), (3, 3), (4, 0), (4, 2)):
        size = 1 << h
        width = 1 << (h + gap + 2)
        phase = phases(width)
        left = [(2 * u, y, z) for u, y, z in tree(h)]
        right = list(normals(h))
        for matrix in middles(gap):
            grid = [[dot(image(matrix, p), l) for l in right] for p in left]
            for i, ii in combinations(range(size), 2):
                for j, jj in combinations(range(size), 2):
                    det = grid[i][j] * grid[ii][jj] - grid[i][jj] * grid[ii][j]
                    assert valuation(det) == gap + 4 + valuation(i - ii) + valuation(
                        j - jj
                    )
                    count += 1
            # Explicit orthogonality in a small odd field at the maximal frequency.
            prime = 998244353
            root = pow(3, (prime - 1) // width, prime)
            assert pow(root, width // 2, prime) == prime - 1
            exponents = [[phase[(z // 4) % width] for z in row] for row in grid]
            for i, ii in combinations(range(size), 2):
                assert (
                    sum(
                        pow(root, (x - y) % width, prime)
                        for x, y in zip(exponents[i], exponents[ii], strict=True)
                    )
                    % prime
                    == 0
                )
    print("Exact mixed determinants", count)


def binary_rank(matrix, length):
    """Binary dimension of the image of multiplication modulo X^length."""
    pivots = {}
    mask = (1 << length) - 1
    for row in matrix:
        for bit in range(length):
            word = 0
            for poly in row:
                word = (word << length) | ((poly << bit) & mask)
            while word:
                top = word.bit_length()
                if top not in pivots:
                    pivots[top] = word
                    break
                word ^= pivots[top]
    return len(pivots)


def rank_checks():
    for s in (1, 2, 3):
        width = 1 << (2 * s + 1)
        phase = phases(width)
        left = [(2 * u, y, z) for u, y, z in tree(2 * s - 1)]
        right = list(normals(s))
        powers = [1]
        for _ in range(1, width):
            powers.append(powers[-1] ^ (powers[-1] << 1))
        rows = []
        for i in range(1 << s):
            slot = sum(((i >> j) & 1) << (2 * j) for j in range(s))
            rows.append(
                [powers[phase[(dot(left[slot], l) // 4) % width]] for l in right]
            )
        bound = 2 ** (2 * s + 1) - 2 ** (s + 1)
        high = binary_rank(rows, bound + 1)
        low = binary_rank(rows, bound)
        assert high - low == 1 << s
        print(
            "Gapped signs, precision, binary ranks before/after",
            s,
            bound + 1,
            low,
            high,
        )


def select(r, b, visible):
    depth = r + b - 1
    histograms = {}

    def read(residue, modulus):
        bits = r + modulus.bit_length() - 1
        if bits not in histograms:
            histograms[bits] = histogram(depth, bits)
        return histograms[bits][residue << (r - 2)]

    start = process_time()
    j = locate(read, b)
    confirmed = j is not None and certify(r, b, j)
    elapsed = process_time() - start

    # Time the ordinary search including cases without a prime.
    bound = isqrt(2 << (2 * b))
    indices = [u for u in range(-bound, bound + 1) if u % 2 and (1 + (u << r)) % 3]
    start = process_time()
    first = next((u for u in indices if certify(r, b, u)), None)
    sequential = process_time() - start

    raw = [z for _, _, z in tree(depth)]
    for actual in histograms.values():
        expected = bytearray(len(actual))
        for z in raw:
            expected[(z // 4) % len(expected)] ^= 1
        assert actual == expected
    labels = {u: (1 << (2 * depth + 3)) - (1 + (u << r)) ** 2 for u in indices}
    primes = [u for u, n in labels.items() if fmpz(n).is_prime()]
    visible.update({n: u in primes for u, n in labels.items() if n <= LAST})
    if j is not None and not confirmed:
        print("Rejected composite proposal", r, b, j, labels[j])
    assert first == next(iter(primes), None)
    assert confirmed == (j in primes)
    return (
        j,
        labels[j] if confirmed else None,
        bool(primes),
        len(histograms),
        elapsed,
        sequential,
    )


def selections():
    visible = {}
    for b in range(1, 5):
        trials = [select(r, b, visible) for r in range(2 * b + 2, 16 - b)]
        offsets, selected, available, levels, elapsed, direct = zip(
            *trials, strict=True
        )
        print(
            "b,grids,nonempty,proposals,successful,levels,ms search/direct",
            b,
            len(trials),
            sum(available),
            sum(x is not None for x in offsets),
            sum(x is not None for x in selected),
            sum(levels),
            round(sum(elapsed) * 1000, 3),
            round(sum(direct) * 1000, 3),
        )
        if b == 4:
            print("Last two grids, indices and confirmed primes", offsets, selected)
    assert pixels(visible) == visible
    y, x = divmod(LAST - selected[0], WIDTH)
    print(
        "Visible labels, primes, first b=4 selection pixel",
        len(visible),
        sum(visible.values()),
        x,
        y,
    )


def benchmark():
    with TemporaryDirectory() as folder:
        lib = ctypes.CDLL(
            compile_native(folder, "grid_sphere_butterfly", "-shared", "-fPIC")
        )
        methods = [lib.packed_histogram, lib.direct_histogram]
        for method in methods:
            method.argtypes = [ctypes.c_int, ctypes.POINTER(ctypes.c_uint8)]
            method.restype = None
        for h in (5, 7, 9, 10, 11, 12, 13):
            results = [(ctypes.c_uint8 * (4 << h))() for _ in methods]
            times = [[], []]
            for iteration in range(3):
                for i in [0, 1] if iteration % 2 else [1, 0]:
                    start = process_time()
                    methods[i](h, results[i])
                    times[i].append(1000 * (process_time() - start))
            assert bytes(results[0]) == bytes(results[1])
            if h <= 10:
                assert bytes(results[0]) == histogram(2 * h, h + 4)
            packed_ms, direct_ms = map(median, times)
            print(
                "depth, bins, odd, packed/direct ms, ratio",
                2 * h,
                4 << h,
                sum(results[0]),
                round(packed_ms, 4),
                round(direct_ms, 4),
                round(direct_ms / packed_ms, 2),
            )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    m = (E - 3) // 2
    full = R + 2
    s = (m + 1) // 3
    assert 3 * s - 1 <= m and 2 * s + 1 <= full - 2
    print(
        "Prize depth, first precision, butterfly bits, middle gap, binary rank exponent",
        m,
        full,
        m + 4 - full,
        2 * full - m - 8,
        s,
    )
    minors()
    rank_checks()
    selections()
    benchmark()
