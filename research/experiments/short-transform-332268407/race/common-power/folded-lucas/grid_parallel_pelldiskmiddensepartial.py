"""Shortened dyadic bands, translated clips and held-out dense-grid controls."""

from collections import Counter, defaultdict
from math import isqrt
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_parallel_pelldiskmiddense import SIZE, Q
from grid_strip_holdout import small_primes

WIDTH = 4096
TRAIN = (20, 24, 28)
HOLDOUT = (32, 36, 40)


def norm(q, j):
    return 1 + ((1 + 30 * j) << q)


def word(j):
    return ((1 << 25) + (j >> 2)) << (26 * (j % 4))


def constants():
    assert 2 + 30 * SIZE < 1 << 32
    assert 5 + 12 < 5**2 and 10 * (1 << 32) + 25 < 11 * (1 << 32)
    assert 7 * 15**16 > 16**16
    divisor_bits = (Q + 32 + 15) // 16 + 4 * (1 << 16)
    assert divisor_bits == 21_024_197
    print("Divisor exponent", divisor_bits)
    for b in (Q // 2, Q // 4):
        print(
            "Band bits and negative probability exponent", b, b - divisor_bits - 28 - 80
        )


def translated():
    """Enumerate signed points in independently shifted and padded ellipses."""
    q, width = 20, 16
    last = norm(q, width - 1)
    spacing = 30 << q
    expected = None
    cases = 0
    for gap in (11, 15, 19):
        limit = last + (gap << q)
        ymax = isqrt(limit // 12)
        for dx in (-30, 0, 30):
            for dy in (-30, 0, 30):
                found = []
                for y in range(1 - 10 * ((ymax + 1) // 10), ymax + 1, 10):
                    xmax = isqrt((limit - 12 * y**2) // 5)
                    x = np.arange(1 - 6 * ((xmax + 1) // 6), xmax + 1, 6)
                    delta = 5 * (x + dx) ** 2 + 12 * (y + dy) ** 2 - norm(q, 0)
                    for i in np.flatnonzero(delta % spacing == 0):
                        found.append((int(delta[i]) // spacing, int(x[i]) + dx, y + dy))
                assert all(0 <= j < width for j, _, _ in found)
                if expected is None:
                    expected = found
                assert found == expected
                cases += 1
    print("Translated clips and identical signed points", cases, len(expected))


def points(q, removed):
    """Solve the single signed y progression by lifting two possible x classes."""
    modulus = 1 << (q - removed)
    step = 30 * modulus
    upper = norm(q, WIDTH) - 1
    ymax = isqrt((upper - 5) // 12)
    xmax = isqrt(upper // 5)
    assert xmax < modulus // 2 and upper < 1 << 62
    first = -((ymax + 1) // 10)
    stop = (ymax - 1) // 10 + 1
    inverse = np.uint64(pow(5, -1, 1 << 64))
    batch = 1 << 16
    for base in range(first, stop, batch):
        v = np.arange(base, min(stop, base + batch))
        vertical = 12 * (1 + 10 * v) ** 2
        a = (norm(q, 0) - vertical).astype(np.uint64) * inverse
        reciprocal = np.ones_like(a)
        bits = 2
        while bits < q - removed:
            reciprocal *= (3 - a * reciprocal * reciprocal) >> 1
            bits = 2 * bits - 1
        root = (a * reciprocal) & (modulus - 1)
        x = np.minimum(root, modulus - root)
        indices = np.flatnonzero(x <= xmax)
        for i in indices:
            u = int(x[i])
            n = 5 * u**2 + int(vertical[i])
            if u % 3 == 0 or n > upper or n < norm(q, 0):
                continue
            t, residual = divmod(n - norm(q, 0), step)
            assert not residual
            yield t, int(v[i])


def labels(q):
    """Check the unsampled parity independently by the prime-times-square rule."""
    primes, marked, eligible = set(), set(), set()
    small = list(small_primes(97))
    for j in range(WIDTH):
        n = norm(q, j)
        if all(n % p for p in small):
            eligible.add(j)
        if fmpz(n).is_prime():
            primes.add(j)
        factors = fmpz(n).factor()
        odd = [e for _, e in factors if e % 2]
        if len(odd) == 1 and odd[0] % 4 == 1:
            marked.add(j)
    assert primes <= marked and primes <= eligible
    return primes, marked, eligible


def read(q):
    rows = list(points(q, 0))
    primes, marked, eligible = labels(q)
    counts = Counter(j for j, _ in rows)
    assert {j for j, n in counts.items() if n % 2} == marked
    assert all(counts[j] == 1 for j in primes)
    return rows, primes, marked, eligible


def holdout(q, selected):
    rows, primes, marked, eligible = read(q)
    bands = 1 << (q // 2)
    partial = defaultdict(int)
    full = 0
    for j, v in rows:
        partial[v % bands] ^= word(j)
        full ^= word(j)
    expected = 0
    for j in marked:
        expected ^= word(j)
    assert full == expected != 0
    correct = sum(value == full for value in partial.values())
    captured = sum(j in primes and v % 256 in selected for j, v in rows)
    print(
        "Held-out q, points, marks, primes, trained capture",
        q,
        len(rows),
        len(marked),
        len(primes),
        captured,
    )
    print("Occupied, bands, correct 104-bit reads", len(partial), bands, correct)
    coarse = list(points(q, 4))
    assert [(t // 16, v) for t, v in coarse if t % 16 == 0] == rows
    frequencies = Counter(t // 16 for t, v in coarse)
    predicted = {j for j, n in frequencies.items() if n % 2}
    rest = eligible - primes
    print(
        "Four-bit cut, points, prime positives, others positive, other eligible",
        len(coarse),
        len(predicted & primes),
        len(predicted & rest),
        len(rest),
    )


def run():
    constants()
    translated()
    hits = Counter()
    for q in TRAIN:
        rows, primes, _, _ = read(q)
        hits.update(v % 256 for j, v in rows if j in primes)
    selected = sorted(range(256), key=lambda a: (-hits[a], a))[:16]
    print(
        "Trained residues, hits, primes",
        selected,
        sum(hits[a] for a in selected),
        sum(hits.values()),
    )
    for q in HOLDOUT:
        holdout(q, selected)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    start = process_time()
    ctx.threads = 1
    run()
    print("CPU seconds", process_time() - start)
