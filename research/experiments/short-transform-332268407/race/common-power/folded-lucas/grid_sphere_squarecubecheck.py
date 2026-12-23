"""Independent Euler-series, field arithmetic, energy and prime-selection checks."""

from collections import Counter
from math import isqrt
from random import Random
from statistics import median
from time import process_time

import gmpy2 as gp
import numpy as np
from flint import fmpz

from grid_sphere_square import decision
from grid_sphere_squarecheck import direct
from grid_sphere_squarecube import (
    BITS,
    SIZE,
    coefficients,
    decode,
    energy,
    field_context,
    powers,
    read,
)


def euler(limit, triangular):
    """Use two independent lacunary products for E^9 modulo two."""
    if triangular:
        left = [j * (j + 1) // 2 for j in range(isqrt(2 * limit) + 1)]
        dilation = 2
    else:
        bound = isqrt(2 * limit // 3) + 2
        left = [j * (3 * j - 1) // 2 for j in range(-bound, bound + 1)]
        dilation = 8
    bits = gp.xmpz()
    for j in left:
        if j <= limit:
            bits[j] = 1
    left_bits = gp.mpz(bits)
    output = gp.xmpz()
    for j in left:
        if dilation * j <= limit:
            output ^= left_bits << (dilation * j)
    return gp.mpz(output) & ((1 << (limit + 1)) - 1)


def small_grids(series):
    """Compute each mark by direct positive pairs as well as the shared series."""
    q = 3**6
    m = 27 * 7
    length = 8
    rng = Random(20261222)
    histogram = Counter()
    tested = primes = extras = proposed = confirmed = repeated = 0
    for e in range(49):
        b = 4 * q - 1 + 8 * q * e
        if b % 7 != 2:
            continue
        for last in (5, 7, 10, 13, 15, 19, 23, 29, 31):
            origin = length + rng.randrange(length)
            shifts = [rng.randrange(length) for _ in range(last.bit_length())]
            start = (b - 3) // 8 + m**2 * origin
            assert start + m**2 * sum(shifts) <= SIZE
            section = sum(
                int(series[start + m**2 * j]) << j for j in range(sum(shifts) + 1)
            )
            word = read(section, shifts, last)
            expected = 0
            marked = []
            values = {}
            for label in range(1, last + 1):
                offset = sum(h for j, h in enumerate(shifts) if label & (1 << j))
                n = b + 8 * m**2 * (origin + offset)
                values[label] = n
                bit = direct(n) % 2
                assert bit == section >> offset & 1
                prime = bool(fmpz(n).is_prime())
                assert prime == decision(n, 6) and (bit or not prime)
                tested += 1
                primes += prime
                if bit:
                    expected ^= powers(label)
                    marked.append(label)
                    extras += not prime
            repeated += last - len(set(values.values()))
            assert word == expected
            answer = decode(word, last)
            histogram[min(5, len(marked))] += 1
            if len(marked) <= 4:
                assert answer == tuple(marked)
            if answer:
                proposed += 1
                confirmed += decision(values[answer[0]], 6)
    print("Hits in 0,1,2,3,4,5+ bins", [histogram[i] for i in range(6)])
    print(
        "Positions, repeated values, primes, false marks, proposed, confirmed",
        tested,
        repeated,
        primes,
        extras,
        proposed,
        confirmed,
    )


def controls():
    """Check equal-pair counts and the field decoder without using the bit folds."""
    for last in range(64):
        counts = Counter(
            (a ^ b, a & b) for a in range(last + 1) for b in range(last + 1)
        )
        assert energy(last) == sum(v * v for v in counts.values())
    field, _ = field_context()
    rng = Random(8464)
    checked = 0
    for count in range(5):
        for _ in range(64):
            chosen = sorted(rng.sample(range(1, SIZE + 1), count))
            word = 0
            for label in chosen:
                x = field([(label >> j) & 1 for j in range(BITS)])
                for j in range(4):
                    value = sum(
                        int(v) << k for k, v in enumerate((x ** (2 * j + 1)).to_list())
                    )
                    word ^= value << (j * BITS)
            assert decode(word) == tuple(chosen)
            checked += 1
    for _ in range(128):
        width = rng.randrange(1, 10)
        shifts = [rng.randrange(24) for _ in range(width)]
        last = rng.randrange(1, 1 << width)
        section = rng.getrandbits(sum(shifts) + 1)
        check = 0
        for label in range(1, last + 1):
            offset = sum(d for j, d in enumerate(shifts) if label & (1 << j))
            if section >> offset & 1:
                check ^= powers(label)
        assert read(section, shifts, last) == check
    print("Energy, decoder and irregular shift controls", 64, checked, 128)


def vector_word(section):
    """Reference via direct packed binary polynomial products, then long division."""
    data = np.frombuffer(section.to_bytes((SIZE + 8) // 8, "little"), dtype=np.uint8)
    labels = np.flatnonzero(np.unpackbits(data, bitorder="little")).astype(np.uint64)
    labels = labels[labels != 0]

    def times(a, b):
        result = np.zeros_like(a)
        for j in range(BITS):
            result ^= ((a >> j) & 1) * (b << j)
        for j in range(2 * BITS - 2, BITS - 1, -1):
            result ^= ((result >> j) & 1) * (
                (1 << j) | (1 << (j - 18)) | (1 << (j - 23))
            )
        return result

    square = times(labels, labels)
    word = int(np.bitwise_xor.reduce(labels))
    term = labels
    for j in range(1, 4):
        term = times(term, square)
        word |= int(np.bitwise_xor.reduce(term)) << (j * BITS)
    return len(labels), word


def spacing():
    """Certify distinct low and high parts in a reduced 128-bit draw."""
    rng = Random(20261223)
    shifts = [rng.getrandbits(128) for _ in range(BITS)]
    sums = np.zeros(SIZE + 1, dtype=np.uint64)
    gaps = []
    for offset in (0, 64):
        # Intentional uint64 wrap. The upper sum still needs the low-part carry.
        for j, shift in enumerate(shifts):
            start = 1 << j
            count = min(start, SIZE + 1 - start)
            part = (shift >> offset) % (1 << 64)
            np.add(sums[:count], part, out=sums[start : start + count])
        sums.sort()
        gap = (1 << 64) - int(sums[-1]) + int(sums[0])
        for begin in range(0, SIZE, 1 << 16):
            part = sums[begin : begin + (1 << 16) + 1]
            gap = min(gap, int(np.diff(part).min()))
        gaps.append(gap)
    assert gaps[0] and gaps[1] > BITS
    print("Low and high gaps before carry", *gaps)


def dense():
    """Full label count, small consecutive exponents 8i+3."""
    start = process_time()
    series = euler(SIZE, False)
    built = process_time() - start
    assert series == euler(SIZE, True)
    shifts = [1 << j for j in range(BITS)]
    start = process_time()
    weights = coefficients(BITS)
    assert len(weights) == 2047 and all(weights.values())
    setup = process_time() - start
    times = []
    for _ in range(7):
        start = process_time()
        word = read(series, shifts)
        times.append(process_time() - start)
    start = process_time()
    count, check = vector_word(series)
    runtime = process_time() - start
    assert word == check
    print("Full label count, marks and word", SIZE, count, word)
    print(
        "Pentagonal series, setup, fold median, direct vector CPU",
        built,
        setup,
        median(times),
        runtime,
    )
    indices = (1, 1 << 16, (1 << 22) + 13, SIZE)
    sparse = gp.xmpz()
    for label in indices:
        sparse[label] = 1
    assert decode(read(gp.mpz(sparse), shifts)) == indices
    return series


if __name__ == "__main__":
    controls()
    small_grids(dense())
    spacing()
