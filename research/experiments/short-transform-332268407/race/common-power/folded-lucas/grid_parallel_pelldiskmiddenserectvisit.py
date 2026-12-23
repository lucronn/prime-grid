"""Synchronous base-five run tests for the smooth rectangle."""

from bisect import bisect_left
from collections import Counter
from math import log10
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz, nmod_mat

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserecttwist import roots


def full_grid():
    """Count all four possible run sizes by rotating two sorted column lists."""
    unit = 1 << 96

    def scale(value):
        return int((unit * value).floor().unique_fmpz())

    def log5(x):
        return arb(x).log() / arb(5).log()

    origin = scale((A // 2) * log5(2) + (B // 2 + 1) * log5(3))
    step = scale(log5(4))
    rise = scale(log5(9))
    thresholds = [scale(log5(i)) for i in range(1, 5)]
    base_t = pow(2, A // 2, 5) * pow(3, B // 2, 5) % 5
    counts = Counter()
    margin = unit
    for parity in (0, 1):
        xs = sorted(step * i % unit for i in range(parity, SIDE, 2))
        for j in range(SIDE):
            y = (origin + rise * j) % unit
            split = []
            for z in thresholds:
                target = (z - y) % unit
                k = bisect_left(xs, target)
                margin = min(
                    margin,
                    (target - xs[k - 1]) % unit,
                    (xs[k % len(xs)] - target) % unit,
                )
                split.append(k)
            split.append(split[0])
            t5 = base_t if j % 2 == parity else 5 - base_t
            for f in range(1, 5):
                counts[t5, f] += (split[f] - split[f - 1]) % len(xs)
    assert margin > 2 * SIDE + 2
    assert sum(counts.values()) == SIDE**2
    print(
        "Grid run lengths",
        origin // unit,
        (origin + (SIDE - 1) * (step + rise)) // unit,
    )
    print("Boundary distance in 2^-96 units", margin)
    for t5 in (2, 3):
        print("t mod 5, bucket counts", t5, [counts[t5, f] for f in range(1, 5)])
    print("Combined", [counts[2, f] + counts[3, f] for f in range(1, 5)])


def occurrences(word, pattern):
    """Allow overlapping patterns and windows crossing the end of the period."""
    wrapped = word + word[: len(pattern) - 1]
    found = []
    start = 0
    while (at := wrapped.find(pattern, start)) != -1:
        found.append(at)
        start = at + 1
    return found


def ranks(word, n, marker, h):
    # Integer ranks over F_1009 give certified lower bounds over the reals.
    width = 1
    while (2 * width) ** 3 <= n:
        width *= 2
    height = (n - 1) // (6 * width)
    length = width * height
    stream = np.frombuffer(word, dtype=np.uint8)
    active = stream[:length] == marker
    results = []
    for r in range(h + 1):
        if r:
            active &= stream[r : length + r] == 0
        matrix = nmod_mat(height, width, active.astype(np.uint8).tolist(), 1009)
        results.append(matrix.rank())
    print("Prime, rows, width, ranks", n, height, width, results)


def walk(a, b):
    n, _, w = roots(a, b)
    t = 3 ** (b // 2) << (a // 2)
    h = 0
    power = 1
    while 5 * power < 3 * t:
        power *= 5
        h += 1
    f = 3 * t // power
    marker = 5 * 3 + (-2 * t) % 5
    q = 1 - w + n
    assert w * q % n == 1
    x, y = q, t * q % n
    pairs = bytearray()
    single = bytearray()
    while True:
        dx, x = divmod(5 * x, n)
        dy, y = divmod(5 * y, n)
        single.append(dx)
        pairs.append(5 * dx + dy)
        if x == q:
            break
    target = occurrences(pairs, bytes([marker]) + bytes(h))
    runs = occurrences(pairs, bytes(h))
    first = occurrences(single, bytes([3]) + bytes(h))
    prime = bool(fmpz(n).is_prime())
    assert target == ([(n - 1) // 6 - 1] if prime else [])
    assert len(pairs) == n - 1 if prime else len(pairs) < n - 1
    possible = set(range(1, f + 1))
    if f >= 3:
        possible.update(3 * t + d for d in range(1, f + 1))
    observed = {q * pow(5, j, n) % n for j in runs}
    assert observed <= possible
    if prime:
        assert observed == possible
        ranks(pairs, n, marker, h)
    print(
        "n, period, h, f, first/zero/full",
        n,
        len(pairs),
        h,
        f,
        len(first),
        len(runs),
        len(target),
    )


def aliases():
    checked = 0
    seen = set()
    for i in range(12):
        for j in range(12):
            t = 2 ** (3 + 2 * i) * 3 ** (2 + 2 * j)
            n = 1 + 3 * t * t
            base = 1
            while 5 * base < 3 * t:
                base *= 5
            f = 3 * t // base
            candidates = [d + 3 * t * c for c in range(2) for d in range(1, 5)]
            short = {x for x in candidates if base * x < n and base * (x * t % n) < n}
            assert len(short) == f * (1 + (f >= 3))
            marker = {x for x in short if x % 5 == 1 and (t * x % n) % 5 == t % 5}
            assert marker == {1}
            seen.add((t % 5, f))
            checked += 1
    assert len(seen) == 8
    print("Reduced alias checks, buckets", checked, len(seen))


def bounds():
    # These logarithms summarize conservative analytic bounds at target scale.
    j = 231_000_000
    for r in (0, 1_000_000, 10_000_000):
        log_d = (r + 1) * log10(5)
        log_error = log10(7) + 5 * log10(j) - 100_000_000 / 6 + 2 * log_d
        log_rank = 100_000_000 / 3 - log10(6 * 1600) - 4 * log_d - 10 * log10(j)
        assert log_error < -2
        print(
            "r, log10 scaled error and rank term",
            r,
            round(log_error, 3),
            round(log_rank, 3),
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.prec = 192
    ctx.threads = 1
    start = process_time()
    full_grid()
    print("Grid CPU s", round(process_time() - start, 4))
    aliases()
    for pair in [
        (4, 3),
        (4, 7),
        (6, 5),
        (6, 9),
        (8, 3),
        (8, 7),
        (10, 5),
        (12, 3),
        (16, 3),
    ]:
        walk(*pair)
    bounds()
    print("Total CPU s", round(process_time() - start, 4))
