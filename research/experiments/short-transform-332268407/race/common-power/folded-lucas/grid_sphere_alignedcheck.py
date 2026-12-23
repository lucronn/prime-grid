"""Check the 48-bit readout on complete progressions at reduced digit lengths."""

from collections import Counter
from ctypes import CDLL, POINTER, byref, c_uint8, c_uint32, c_uint64
from math import isqrt
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as gp
import numpy as np
from flint import fmpz, nmod_mat

from grid_inspector_mersenne_arcscan import floor_sum
from grid_sphere_aligned import FIELD, WIDTH, bases, draw, locations, marks, word
from proth_diffusion_pascalrank import packed
from proth_diffusion_pascalwheel import certificate


def independent(n):
    """The other signed quadratic representation, using both residues modulo three."""
    k = (n - 17) // 24
    total = 0
    radius = isqrt(k // 6) + 2
    for y in range(-radius, radius + 1):
        diff = 24 * (k - 2 * y * (3 * y + 2)) + 1
        if diff > 0 and isqrt(diff) ** 2 == diff:
            total += 1
    return total


def small():
    rng = Random(1657)
    words = []
    expected = []
    hist = Counter()
    length = 7
    total = primes = extra = visits = valid = 0
    grids = []
    for s in range(7, 12):
        for h in range(s - 3, s + 2):
            for _ in range(4):
                first, step = draw(1, s, h, 2, rng.randrange)
                assert 0 < first < step
                bits, nodes, matched = marks(first, step, length, h)
                visits += nodes
                raw = FIELD.zero()
                truth = []
                counts = 0
                for i in range(length):
                    n = first + i * step
                    count = independent(n)
                    counts += count
                    bit = count % 2
                    assert bit == bits[i]
                    prime = bool(fmpz(n).is_prime())
                    assert n < 1 << (3 * s - 1)
                    assert certificate(n, s) == prime and (bit or not prime)
                    if bit:
                        raw += FIELD.gen() ** (length - 1 - i)
                        truth.append(i)
                        extra += not prime
                    primes += prime
                    total += 1
                assert raw == word(bits, length) and matched == counts
                hist[min(len(truth), 3)] += 1
                valid += matched
                words.append(raw)
                expected.append(tuple(truth))
                grids.append((first, step, s))
    decoded = locations(words, length)
    for truth, recovered in zip(expected, decoded, strict=True):
        if len(truth) <= 2:
            assert truth == recovered
    verified = [
        first + step * answer[0]
        for (first, step, s), answer in zip(grids, decoded, strict=True)
        if answer and certificate(first + step * answer[0], s)
    ]
    print(
        "Proposals, prime confirmations, example",
        sum(map(bool, decoded)),
        len(verified),
        max(verified),
    )
    print("Grids by 0,1,2,3+ marks", [hist[i] for i in range(4)])
    print(
        "Positions, prime, extra, low pairs, full pairs",
        total,
        primes,
        extra,
        visits,
        valid,
    )


def ranks():
    """Explicit binary matrix ranks after either unary multiplication."""
    tests = 0
    for h in (8, 10, 11, 12, 13):
        size = 1 << h
        for top in (17,) if h == 8 else (10, 17, 29):
            # Coefficients of 1/(1+z^(3P)) and of its two unary multiples.
            length = size * top
            inputs = (
                [0],
                [j * (j + 1) // 2 for j in range(isqrt(2 * length) + 1)],
                [2 * j * j for j in range(1, isqrt(length // 2) + 1)],
            )
            for number, exponents in enumerate(inputs):
                rows = [0] * top
                for exponent in exponents:
                    row, column = divmod(exponent, size)
                    for r in range(row, top, 3):
                        rows[r] ^= 1 << column
                # Remove identical columns, retaining one copy of each.
                columns = set()
                for c in range(size):
                    columns.add(tuple((row >> c) & 1 for row in rows))
                rank = nmod_mat(list(map(list, columns)), 2).rank()
                # At h=8 the odd-square residues can collide across the window.
                if h == 8 and number == 2:
                    assert rank == 16
                else:
                    assert rank == (1 if number == 0 else top), (h, top, number, rank)
                tests += 1
    print("Exact matrix ranks", tests)


def paired_ranks():
    """Compare the lifted count with a direct matching of unary supports."""
    tests = entries = 0
    for h in (12, 14, 16, 18, 20):
        side = 1 << ((h + 4) // 2)
        period = (1 << (h + 2)) // side
        edge = 1 << (h - 3)
        assert edge % side == 0
        for wheel in (1, 5, 35):
            odd = 3 * wheel
            modulus = odd << (h + 3)
            first, _ = draw(wheel, h - 2, h, 2, Random(503 + h).randrange)
            xs = {x * x % modulus for x in range(edge + 1, 2 * edge, 4)}
            ys = {(first - y * y) % modulus for y in range(edge + 4, 2 * edge, 8)}
            assert len(xs) == edge // 4 and len(ys) == edge // 8
            residue_pairs = [
                (a, c)
                for a in range(odd)
                for c in range(odd)
                if (a * a + c * c - first) % odd == 0
            ]
            assert len(residue_pairs) == {1: 4, 5: 16, 35: 128}[wheel]
            inverse = pow(side, -1, odd)
            unscale = pow(odd, -1, period)
            slopes = Counter()
            matched = 0
            for b, root, slope in bases(first, h):
                slopes[slope] += 1
                if b % 8 != 4:
                    continue
                for a, c in residue_pairs:
                    # x=root+side*j, y=b+side*t. Restrict both steps modulo odd.
                    j0 = (edge - root + side - 1) // side
                    j0 += ((a - root) * inverse - j0) % odd
                    t0 = edge // side
                    t0 += ((c - b) * inverse - t0) % odd
                    width = (2 * edge - 1 - root - side * j0) // (side * odd) + 1
                    height = (2 * edge - 1 - b - side * t0) // (side * odd) + 1
                    shift = (slope * t0 - j0) * unscale % period
                    matched += floor_sum(height, period, slope, shift) - floor_sum(
                        height, period, slope, shift - width
                    )
            assert len(slopes) == period // 4 and set(slopes.values()) == {
                side // period
            }
            assert matched == len(xs & ys)
            tests += 1
            entries += matched
    print("Pair matrix ranks and total matches", tests, entries)


def native(folder):
    file = Path(__file__).with_name("grid_sphere_aligned.cpp")
    binary = Path(folder) / "aligned.so"
    run(
        [
            "rtk",
            "proxy",
            "clang++",
            "-O3",
            "-std=c++17",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-shared",
            "-fPIC",
            str(file),
            "-o",
            str(binary),
        ],
        check=True,
    )
    lib = CDLL(str(binary))
    lib.check_marks.argtypes = (
        c_uint64,
        c_uint64,
        c_uint32,
        POINTER(c_uint32),
        POINTER(c_uint8),
    )
    lib.check_marks.restype = c_uint64
    lib.dyadic_marks.argtypes = (
        c_uint64,
        c_uint64,
        c_uint32,
        c_uint32,
        c_uint32,
        POINTER(c_uint64),
        POINTER(c_uint64),
        POINTER(c_uint8),
        POINTER(c_uint64),
    )
    lib.dyadic_marks.restype = c_uint64
    lib.weighted.argtypes = (POINTER(c_uint8), c_uint32, c_uint64)
    lib.weighted.restype = c_uint64
    return lib


def benchmark(lib):
    """Use all positions but only 51-bit inputs. The reduced wheel is one."""
    h = 23
    first = (1 << (h + 3)) + 1
    step = 3 * (first - 1)
    last = first + (WIDTH - 1) * step
    side = 1 << ((h + 4) // 2)
    modulus = (1 << (h + 2)) // side
    assert 2 * (isqrt(last) + side) ** 2 < 1 << 63
    expected = (c_uint8 * WIDTH)()
    counts = (c_uint32 * 2)()
    reference = []
    values = (c_uint8 * WIDTH)()
    visits = c_uint64()
    poly = packed(map(int, FIELD.modulus()))
    times = []
    for _ in range(5):
        start = process_time()
        lib.check_marks(first, step, WIDTH, counts, expected)
        reference.append(process_time() - start)
        start = process_time()
        data = list(bases(first, h))
        roots = (c_uint64 * len(data))(*(r for _, r, _ in data))
        slopes = (c_uint64 * len(data))(*(a for _, _, a in data))
        hits = lib.dyadic_marks(
            first, step, WIDTH, side, modulus, roots, slopes, values, byref(visits)
        )
        result = lib.weighted(values, WIDTH, poly)
        times.append(process_time() - start)
        assert bytes(values) == bytes(expected)
    array = np.ctypeslib.as_array(expected)
    block = gp.mpz.from_bytes(np.packbits(array, bitorder="little").tobytes(), "little")
    start = process_time()
    computed = word(block, WIDTH)
    reduction = process_time() - start
    assert result == packed(computed.to_list())
    assert gp.popcount(block) == counts[1]
    planted = [(0,), (WIDTH - 1,), (0, WIDTH - 1), (456, WIDTH - 123), (3, 4)]
    supplied = [word(gp.mpz(sum(1 << i for i in pair)), WIDTH) for pair in planted]
    answers = locations([computed, *supplied], WIDTH)
    assert answers[1:] == planted
    assert answers[0] == (4570730, 7441174)
    for i in answers[0]:
        assert not certificate(first + i * step, h + 3)
        assert not fmpz(first + i * step).is_prime()
    print(
        "Last bits, visits, representations, primes, marks",
        last.bit_length(),
        visits.value,
        hits,
        *counts,
    )
    print("Word, decoded, planted checks", hex(result), answers[0], len(planted))
    print(
        "Median lift and Horner, sieve, independent reduction CPU",
        median(times),
        median(reference),
        reduction,
    )
    begin = process_time()
    for i in range(WIDTH):
        if certificate(first + step * i, h + 3):
            assert fmpz(first + step * i).is_prime()
            print("First direct proof at index, CPU", i, process_time() - begin)
            break


if __name__ == "__main__":
    small()
    ranks()
    paired_ranks()
    with TemporaryDirectory() as folder:
        benchmark(native(folder))
