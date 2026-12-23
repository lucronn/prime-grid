"""Independent controls for the full-stride positive norm intersection."""

from ctypes import CDLL, POINTER, c_uint8, c_uint32, c_uint64
from math import gcd, isqrt
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

from flint import fmpz

from grid_sphere_aligned import FIELD, draw, marks, word
from grid_sphere_overlap import FORMS, ODD, select
from proth_diffusion_pascalwheel import certificate


def native(folder):
    source = Path(__file__).with_name("grid_sphere_overlap.cpp")
    binary = Path(folder) / "overlap.so"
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
            str(source),
            "-o",
            str(binary),
        ],
        check=True,
    )
    lib = CDLL(str(binary))
    lib.overlap.argtypes = (
        c_uint64,
        c_uint64,
        c_uint32,
        POINTER(c_uint32),
        POINTER(c_uint8),
        POINTER(c_uint8),
        POINTER(c_uint64),
    )
    lib.overlap.restype = c_uint64
    return lib


def read(lib, first, step, width):
    assert 0 < first < step and 0 < width < 1 << 31
    assert 4 * (first + width * step) < 1 << 61
    forms = (c_uint32 * len(FORMS))(*FORMS)
    masks = (c_uint8 * width)()
    parity = (c_uint8 * width)()
    counts = (c_uint64 * 9)()
    terms = lib.overlap(first, step, width, forms, masks, parity, counts)
    return list(masks), list(counts), list(parity), terms


def reference(n):
    """Direct positive points on one circle or ellipse, including repeated points."""
    counts = []
    mask = 0
    original = 0
    for j, d in enumerate(FORMS):
        total = 0
        for y in range(1, isqrt((4 * n - 1) // d) + 1):
            square = 4 * n - d * y * y
            x = isqrt(square)
            if x * x == square:
                total += gcd(x, y) <= 2
                original += d == 1 and x % 4 == 2
        if total:
            mask |= 1 << j
        counts.append(total)
    return mask, [*counts, original]


def controls(lib):
    rng = Random(937)
    total = hits = 0
    for s, h, w, j in [(6, 4, 1, 4), (7, 5, 1, 8), (8, 6, 7, 4), (10, 8, 77, 8)]:
        for _ in range(4):
            first, step = draw(w, s, h, j, rng.randrange)
            width = 11
            masks, counts, parity, _ = read(lib, first, step, width)
            expected = [0] * 9
            bits = 0
            for i in range(width):
                mask, row = reference(first + i * step)
                assert mask == masks[i]
                expected = [a + b for a, b in zip(expected, row, strict=True)]
                bits |= (row[-1] % 2) << i
            assert counts == expected
            block, _, matched = marks(first, step, width, h)
            assert matched == counts[-1] and bits == block
            assert bits == sum(v << i for i, v in enumerate(parity))
            value = FIELD.zero()
            for bit in parity:
                value = value * FIELD.gen() + bit
            assert value == word(block, width)
            hits += matched
            total += width
    print("Direct mask, multiplicity and aligned checks, original pairs", total, hits)


def planted(lib):
    # The composite has a primitive representation in every field.
    seeds = [(2753, 6), (6689, 5), (12_329 * 242_713, 11)]
    pools = []
    for n, s in seeds:
        assert n % 24 == 17
        mask, _, _, _ = read(lib, n, (n // 24 + 1) * 24, 1)
        assert mask == [255]
        pools.append([0])
        assert certificate(n, s) == bool(fmpz(n).is_prime())
    chosen = select(pools, 3, Random(521).sample)
    assert sorted(chosen) == [(0, 0), (1, 0), (2, 0)]
    assert sum(certificate(*seeds[j]) for j, _ in chosen) == 2
    assert select([[], []], 4, Random(12).sample) == []
    crowded = [[0, 1], [0, 1], [0, 1]]
    selected = select(crowded, 3, Random(16).sample)
    assert len(set(selected)) == 3 and all(i in crowded[j] for j, i in selected)
    print("All eight masks set, proofs passed for two of three", seeds)


def benchmark(lib):
    # Reduced wheel enforces the first four fields. Restrict the remaining fields
    # to the positions with the same splitting requirement as the full wheel.
    rng = Random(16573)
    sampling = Random(982)
    s, h, wheel, width = 11, 8, 77, 13
    for size in (4, 32, 128):
        lines = [draw(wheel, s, h, size, rng.randrange) for _ in range(24)]
        assert max(a + (width - 1) * b for a, b in lines) < 1 << (3 * s - 1)
        start = process_time()
        result = [read(lib, a, b, width) for a, b in lines]
        elapsed = process_time() - start
        numbers = [a + b * i for a, b in lines for i in range(width)]
        start = process_time()
        primality = [certificate(n, s) for n in numbers]
        proof_time = process_time() - start
        assert primality == [bool(fmpz(n).is_prime()) for n in numbers]
        totals = [0] * 8
        eligible = primes = passed = 0
        pools = []
        for j, (masks, _, _, _) in enumerate(result):
            candidates = []
            for i, mask in enumerate(masks):
                n = numbers[j * width + i]
                prime = primality[j * width + i]
                expected = 3
                for bit, p in enumerate(ODD, 2):
                    if pow(n, (p - 1) // 2, p) == 1:
                        expected |= 1 << bit
                if prime:
                    assert mask == expected
                for k in range(8):
                    goal = (1 << (k + 1)) - 1
                    totals[k] += mask & goal == goal
                if expected == 255:
                    eligible += 1
                    primes += prime
                    if mask == 255:
                        candidates.append(i)
                        passed += 1
            pools.append(candidates)
        for count, tests in ((3, 3), (2, 4)):
            proposals = confirmed = 0
            for base in range(0, len(lines), count):
                selected = select(pools[base : base + count], tests, sampling.sample)
                for j, i in selected:
                    n = numbers[(base + j) * width + i]
                    confirmed += certificate(n, s)
                    proposals += 1
            print(
                "Lines, tests, proposed, confirmed", count, tests, proposals, confirmed
            )
        terms = sum(row[-1] for row in result)
        print(
            "J, positions, primes, cumulative intersections",
            size,
            len(numbers),
            sum(primality),
            totals,
        )
        print(
            "Eligible, eligible prime, passed",
            eligible,
            primes,
            passed,
        )
        print("Terms, merge CPU, all proofs CPU", terms, elapsed, proof_time)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        library = native(folder)
        controls(library)
        planted(library)
        benchmark(library)
