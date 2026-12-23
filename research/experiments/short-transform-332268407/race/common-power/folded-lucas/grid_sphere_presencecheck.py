"""Reduced positive-pair search and independent controls for the one-bit screen."""

from bisect import bisect_left
from collections import Counter, defaultdict
from math import isqrt, log2
from random import Random
from statistics import median
from tempfile import TemporaryDirectory
from time import process_time

from flint import fmpz

from grid_sphere_aligned import draw
from grid_sphere_overlapcheck import native, read
from grid_sphere_presence import BLOCKS, SIZE, WORD, locate, select
from proth_diffusion_pascalwheel import certificate


def reader(first, step, width):
    """Reduced solver. Index signed x once, then scan allowed positive j as needed."""
    assert first % 56 == 1 and step % 56 == 0
    base = (first - 1) // 56
    stride = step // 56
    maximum = base + (width - 1) * stride
    table = defaultdict(list)
    # In this order the signed x values 1, -13, 15, ... have increasing squares.
    for index in range(isqrt(56 * maximum + 1) // 7 + 2):
        r = (index + 1) // 2
        if index % 2:
            r = -r
        value = r * (7 * r + 1) // 2
        if value > maximum:
            break
        table[value % stride].append(value)

    def exists(start, stop, slope, shift, low, high):
        assert 0 <= start < stop <= width and 0 <= low < high <= WORD
        bottom = base + start * stride
        top = base + (stop - 1) * stride
        full = low == 0 and high == WORD
        for j in range(1, isqrt(top // 2) + 1):
            if not full and not low <= (slope * j + shift) % WORD < high:
                continue
            term = 2 * j * j
            row = table.get((base - term) % stride)
            if row:
                pos = bisect_left(row, bottom - term)
                if pos < len(row) and row[pos] <= top - term:
                    return True
        return False

    return exists


def direct(n):
    """Enumerate all positive y without any residue table, sign choice or gcd test."""
    result = []
    for y in range(1, isqrt((n - 1) // 7) + 1):
        square = n - 7 * y * y
        if isqrt(square) ** 2 == square:
            assert y % 4 == 0
            result.append(y // 4)
    return result


def explicit(rows):
    def exists(start, stop, slope, shift, low, high):
        return any(
            low <= (slope * j + shift) % WORD < high
            for row in rows[start:stop]
            for j in row
        )

    return exists


def hash_control():
    # The shift makes the first image uniform. Check every difference and prefix.
    for bits in range(1, 8):
        modulus = 1 << bits
        for delta in range(1, modulus):
            valuation = (delta & -delta).bit_length() - 1
            for k in range(1, bits + 1):
                length = modulus >> k
                mass = 0
                for slope in range(1, modulus, 2):
                    gap = (slope * delta) % modulus
                    mass += max(0, length - gap) + max(0, length + gap - modulus)
                assert mass == (length**2 // 2 if k < bits - valuation else 0)

    rng = Random(39631)
    # Exhaust the budget, force a word collision, and separate two extreme words.
    assert select([explicit([[7]])], rng.randrange, 1, 1, 1) == (None, 1)
    assert select([explicit([[1, WORD + 1]])], rng.randrange, 1, 1)[0] == (0, 0)
    assert select([explicit([[1, WORD // 2 + 1]])], rng.randrange, 1, 1) == (None, 3)
    assert select([explicit([[], []])], rng.randrange, 1, 2) == (None, 2)
    assert locate(explicit([[], [1], []]), 0, 3, rng.randrange) == 1


def arithmetic_controls():
    """Check small harmonic identities, dyadic conic sums and the low-word condition."""
    import numpy as np

    cutoff = 1 << 15
    supported = np.ones(cutoff + 1, dtype=bool)
    supported[0] = False
    powers = []
    for p in range(2, cutoff + 1):
        if not fmpz(p).is_prime():
            continue
        if p <= 7 or p % 7 not in (1, 2, 4):
            supported[p::p] = False
            continue
        q = p
        while q <= cutoff:
            powers.append((q, log2(p) / q))
            q *= p
    terms = np.flatnonzero(supported)
    harmonic = np.cumsum(supported / np.maximum(1, np.arange(cutoff + 1)))
    for bits in range(1, 16):
        top = 1 << bits
        left = sum(log2(n) / n for n in terms if n <= top)
        right = sum(weight * harmonic[top // q] for q, weight in powers if q <= top)
        assert abs(left - right) < 1e-11

    cases = 0
    for bits in (4, 6, 8):
        modulus = 1 << bits
        axis = np.arange(modulus)
        norms = (axis[:, None] ** 2 + 7 * axis**2) % modulus
        gcd = np.gcd(np.gcd(axis[:, None], axis), modulus)
        for value in range(1, modulus, 2):
            mask = norms == value
            assert mask.sum() == modulus
            assert mask[::8].sum() + mask[:, ::8].sum() <= 4 * modulus // 8
            # Summing the lifted linear phase forces a stationary direction.
            fourier = np.abs(np.fft.fft2(mask))
            assert np.all(fourier <= 32 * isqrt(modulus) * gcd + 1e-8)
            assert np.max(fourier[1::2]) < 1e-8 and np.max(fourier[:, 1::2]) < 1e-8
            cases += 1
    seen = 0
    for a in range(1, 41):
        for b in range(1, 41):
            left = a * a + 7 * b * b
            if left % 2 == 0:
                continue
            for c in range(1, 41):
                for d in range(1, 41):
                    if left * (c * c + 7 * d * d) % 8 != 1:
                        continue
                    gap = abs(abs(a * d + b * c) - abs(a * d - b * c))
                    assert gap % 4 == 0
                    if gap % 64 == 0:
                        assert any(x % 32 == 0 for x in (a, b, c, d))
                        seen += 1
    assert seen > 0
    print("Conic levels and four-bit coincidences", cases, seen)


def controls():
    rng = Random(47902)
    counts = Counter()
    checks = primes = extras = duplicates = proposals = accepted = 0
    for s, h, size, trials in [(9, 6, 4, 16), (13, 10, 8, 4), (18, 19, 4, 1)]:
        width = size * BLOCKS
        for _ in range(trials):
            first, step = draw(7, s, h, 4, rng.randrange)
            numbers = [first + step * i for i in range(width)]
            assert numbers[-1] < 1 << (3 * s - 1)
            rows = [direct(n) for n in numbers]
            counts.update(map(len, rows))
            flat = [j for row in rows for j in row]
            duplicates += len(flat) - len(set(flat))
            if h == 19:
                assert len(flat) == len(set(flat))
            reference = explicit(rows)
            query = reader(first, step, width)

            def checked(*args, query=query, reference=reference):
                nonlocal checks
                checks += 1
                reply = query(*args)
                assert reply == reference(*args)
                return reply

            for i, (n, row) in enumerate(zip(numbers, rows, strict=True)):
                prime = bool(fmpz(n).is_prime())
                assert certificate(n, s) == prime
                assert not prime or len(row) == 1
                primes += prime
                extras += len(row) == 1 and not prime
                assert checked(i, i + 1, 1, 0, 0, WORD) == bool(row)
                for j in row:
                    assert checked(i, i + 1, 1, 0, j, j + 1)
            for _ in range(50):
                start = rng.randrange(width)
                stop = rng.randrange(start + 1, width + 1)
                low, high = sorted(rng.sample(range(1000000), 2))
                checked(
                    start,
                    stop,
                    rng.getrandbits(64) | 1,
                    rng.getrandbits(64),
                    low * WORD // 1000000,
                    high * WORD // 1000000,
                )
            answer, _ = select([checked], rng.randrange, size, BLOCKS)
            if answer is not None:
                proposals += 1
                index = answer[1]
                assert len(rows[index]) == 1
                accepted += certificate(numbers[index], s)
    assert extras and counts[0] and counts[2] and max(counts) >= 3 and accepted
    print(
        "Queries, pair histogram, primes, extras, repeated j",
        checks,
        sorted(counts.items()),
        primes,
        extras,
        duplicates,
    )
    print("Proposed and confirmed on small lines", proposals, accepted)


def benchmark(lib, size):
    rng = Random(7805)
    first, step = draw(7, 13, 10, 4, rng.randrange)
    width = size * BLOCKS
    assert first + (width - 1) * step < 1 << 38
    labels = [first + i * step for i in range(width)]
    times = []
    for _ in range(5):
        source = Random(185)
        start = process_time()
        ask = reader(first, step, width)
        answer, calls = select([ask], source.randrange, size)
        result = answer is not None and certificate(labels[answer[1]], 13)
        middle = process_time()
        masks, _, _, _ = read(lib, first, step, width)
        last = process_time()
        primes = [i for i, n in enumerate(labels) if certificate(n, 13)]
        finish = process_time()
        first_prime = next(i for i, n in enumerate(labels) if certificate(n, 13))
        times.append(
            [middle - start, last - middle, finish - last, process_time() - finish]
        )
    assert primes == [i for i, n in enumerate(labels) if fmpz(n).is_prime()]
    assert first_prime == primes[0]
    assert result == (answer is not None and answer[1] in primes)
    print(
        "Line, step, width, calls, selection, confirmed",
        first,
        step,
        width,
        calls,
        answer,
        result,
    )
    print(
        "Primes, first prime index, eight primitive matches",
        len(primes),
        first_prime,
        masks.count(255),
    )
    print(
        "Median ms: presence, eight masks, direct all, direct first",
        [round(1000 * median(row), 6) for row in zip(*times, strict=True)],
    )


if __name__ == "__main__":
    arithmetic_controls()
    hash_control()
    controls()
    with TemporaryDirectory() as folder:
        lib = native(folder)
        benchmark(lib, 4)
        benchmark(lib, SIZE)
