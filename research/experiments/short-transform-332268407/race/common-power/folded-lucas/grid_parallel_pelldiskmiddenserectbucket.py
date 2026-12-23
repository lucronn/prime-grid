"""Check projected power steps on smooth prime-search grids."""

from collections import Counter
from math import gcd
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserecttwist import roots


def large_bounds():
    """Bound relative errors by interval arithmetic for all screened positions."""
    log_two = arb(2).log()
    first = A + B * arb(3).log() / log_two
    last = first + 4 * (SIDE - 1) * (1 + arb(3).log() / log_two)
    lower, upper = 332_192_809, 332_277_508
    assert first > lower and last + 1 < upper
    factors = 11_867_054
    assert upper < 28 * factors
    assert 2 + upper * log_two < 2**28
    assert factors * (2**-28 + 2**-64) < 0.05
    assert lower - 83_047_000 - 1 > 64
    penalty = -factors * (1 - arb(2) ** -14).log() / log_two
    assert penalty < 1046
    for degree, bits in (
        (2, 83_047_000),
        (3, 77_113_000),
        (6, 69_270_000),
        (16, 59_865_000),
        (81, 45_536_000),
        (729, 26_632_000),
        (4096, 11_847_000),
        (8192, 5_912_000),
        (15552, 424_000),
    ):
        local = factors * (degree - 1 + arb(2) ** -14).log() / log_two
        margin = arb(lower) / 2 - 3 - 56 - 1046 - local
        assert margin - 2 * bits > 250
        if degree == 3:
            assert margin - 128 > 154_227_000
        if degree == 15552:
            assert margin - 128 > 849_000
        print(
            "D, bits, error exponent, 64-bit exponent",
            degree,
            bits,
            (margin - 2 * bits).floor().unique_fmpz(),
            (margin - 128).floor().unique_fmpz(),
        )


def complete_sums():
    """Cross-check the local bounds for units, including imprimitive frequencies."""
    checks = 0
    for p, exponent in ((7, 1), (7, 2), (7, 3), (7, 4), (17, 2), (19, 2)):
        n = p**exponent
        for degree in (2, 3, 6, 16):
            if degree >= p:
                continue
            values = np.array([pow(i, degree, n) for i in range(n)])
            for h in sorted({0, 1, 2, n - 1, *(p**j for j in range(1, exponent))}):
                phase = np.exp((2j * np.pi / n) * (h * values % n))
                phase[::p] = 0
                norms = np.abs(np.fft.fft(phase))
                limit = (degree - 1 + p**-0.5) * (n * gcd(h, n)) ** 0.5
                assert norms.max() <= limit + 1e-8
                checks += n
    print("Complete sums checked", checks)


def bucket(x, n, half):
    return (x * half // n) * half + x % half


def walk(n, a, b, target, units, squares, cubes, bits):
    """Retain the full support allowed by each successive pair of bucket IDs."""
    side = 1 << (bits // 2)
    size = side**2
    starts = bucket(units, n, side) * size
    live = np.zeros(size, dtype=bool)
    live[bucket(5, n, side)] = True
    covered = []
    for image, steps in ((squares, a - 1), (cubes, b - 1)):
        counts = np.bincount(starts + bucket(image, n, side), minlength=size**2)
        edges = counts.reshape(size, size) > 0
        covered.append(int(edges.sum()))
        for _ in range(steps):
            following = edges[live].any(axis=0)
            if np.array_equal(live, following):
                break
            live = following
    return bool(live[bucket(target, n, side)]), covered


def panels():
    controls = [
        (4, 3),
        (8, 3),
        (6, 5),
        (4, 7),
        (12, 3),
        (10, 5),
        (8, 7),
        (6, 9),
        (16, 3),
    ]
    bits_to_check = (4, 6, 8, 10)
    counts = Counter()
    start = process_time()
    for a, b in controls:
        assert a >= 4 and b >= 3 and a % 2 == 0 and b % 2 == 1
        assert (a // 2 + b // 2) % 2 == 1
        n, _, target = roots(a, b)
        prime = bool(fmpz(n).is_prime())
        assert (pow(5, (n - 1) // 6, n) == target) == prime
        assert n**3 < 1 << 63
        counts["prime"] += prime
        x = np.arange(1, n, dtype=np.int64)
        units = x[np.gcd(x, n) == 1]
        squares = units**2 % n
        cubes = squares * units % n
        for bits in bits_to_check:
            accepted, coverage = walk(n, a, b, target, units, squares, cubes, bits)
            assert accepted or not prime
            counts[bits, "unresolved"] += accepted and not prime
            counts[bits, "square"] += coverage[0] == 1 << (2 * bits)
            counts[bits, "cube"] += coverage[1] == 1 << (2 * bits)
            if n == 15553:
                print(
                    "15553, bits, square and cube edges, target live",
                    bits,
                    coverage,
                    accepted,
                )
    assert counts["prime"] == 2
    assert all(counts[k, "unresolved"] == 7 for k in bits_to_check)
    print(
        "Controls, primes, CPU s",
        len(controls),
        counts["prime"],
        round(process_time() - start, 4),
    )
    for bits in bits_to_check:
        print(
            "Bits, full square, full cube, composites retained",
            bits,
            counts[bits, "square"],
            counts[bits, "cube"],
            counts[bits, "unresolved"],
        )


def backward_check():
    """Propagate the target back to the start by direct enumeration."""
    n = 15553
    units = [x for x in range(n) if gcd(x, n) == 1]
    for bits in range(4, 17, 2):
        side = 1 << (bits // 2)

        def state(x, width=side):
            return x * width // n, x % width

        live = {state(7669)}
        for degree in [3] * 4 + [2] * 5:
            live = {state(x) for x in units if state(pow(x, degree, n)) in live}
        assert (state(5) in live) == (bits < 14)
        assert len(live) == (1 << bits if bits < 14 else 0)
    print("15553, first exclusion in the reverse walk at 14 bits")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 128
    large_bounds()
    complete_sums()
    panels()
    backward_check()
