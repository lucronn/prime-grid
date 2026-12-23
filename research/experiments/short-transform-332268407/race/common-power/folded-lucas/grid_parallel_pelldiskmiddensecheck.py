"""Independent trial mask and ordinary parity exclusions for a dense Proth row."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np

from grid_parallel_pelldiskmid import WIDTH, square_rate
from grid_parallel_pelldiskmidextra import (
    count,
    positions,
    progressions,
    squarefree_divisors,
)
from grid_parallel_pelldiskodds import HIGH, LOW
from grid_scalar_double import compile_native
from grid_strip_holdout import small_primes

Q = 332_192_812


def powers(q, width, p, root):
    """Each successive root reduces to the previous one. Stop on leaving the row."""
    modulus = p * p
    assert 0 <= root < modulus
    assert (1 + pow(2, q, modulus) * (1 + 30 * root)) % modulus == 0
    while root < width:
        yield modulus, root
        higher = modulus * p
        # Solve 1 + 30j = -2^(-q) independently of the native slope.
        following = -(1 + pow(2, -q, higher)) * pow(30, -1, higher) % higher
        assert following % modulus == root
        modulus, root = higher, following


def classify(q, width, initial, roots):
    """Separate the trial survivors and exact even valuations at every prime."""
    squares = np.zeros_like(initial)
    possible = initial.copy()
    histogram = Counter()
    even_powers = []
    for p, root in roots:
        chain = list(powers(q, width, p, root))
        previous = 0
        for index in reversed(range(len(chain))):
            exponent = index + 2
            modulus, first = chain[index]
            hits = (width - 1 - first) // modulus + 1
            histogram[exponent] += hits - previous
            previous = hits
            if exponent % 2 == 0:
                even_powers.append((p, modulus, first))
                if exponent == 2:
                    for j in progressions(modulus, first, width):
                        squares[j >> 3] |= (1 << (j & 7)).astype(np.uint8)
                continue
            for j in progressions(modulus, first, width):
                if index + 1 < len(chain):
                    higher, skip = chain[index + 1]
                    j = j[j != skip] if higher >= width else j[j % higher != skip]
                possible[j >> 3] &= ~(1 << (j & 7)).astype(np.uint8)
    trial = initial & ~squares
    extras = possible & squares
    assert np.array_equal(trial | extras, possible)
    labels = positions(extras)
    factors = np.ones(len(labels), np.uint64)
    for p, modulus, first in even_powers:
        for j in progressions(modulus, first, width):
            active = j[((extras[j >> 3] >> (j & 7)) & 1) != 0]
            if not len(active):
                continue
            idx = np.searchsorted(labels, active)
            assert np.array_equal(labels[idx], active)
            assert int(factors[idx].max()) < (1 << 64) // p
            factors[idx] *= p
    assert np.all(factors > 1)
    return trial, possible, labels, factors, histogram, count(squares)


def check_factors(q, labels, factors):
    """Independently check s^2 divides N and the residual cofactor is coprime to s."""
    values = np.unique(factors).tolist()
    units = {s: pow(2, q, s**3) for s in values}
    for j, s in zip(labels.tolist(), factors.tolist(), strict=True):
        quotient, rem = divmod(1 + units[s] * (1 + 30 * j), s * s)
        assert not rem and gcd(quotient, s) == 1
    return values


def dilations(values):
    """The squarefree divisors of each observed s all occur in this union."""
    divisors = {s: squarefree_divisors(s) for s in values}
    result = {1}.union(*divisors.values())
    for s, expected in divisors.items():
        assert len(expected) % 2 == 0
        assert sum(s % d == 0 for d in result) == len(expected)
    return result


def model(candidates, allowed):
    """Conditional composite allowances and one uniform selection among clean hits."""
    rate = square_rate()
    extras = allowed - candidates
    trial_cap = candidates * rate
    all_cap = allowed * rate + extras * HIGH
    assert trial_cap < Fraction(15_359_293, 10**9)
    assert all_cap < Fraction(164_470_659, 10**9)
    print("Conditional per-label square allowance", float(rate))
    print(
        "Trial, extra, all expected composite mark caps",
        float(trial_cap),
        float(all_cap - trial_cap),
        float(all_cap),
    )
    mean, second = LOW * candidates, Fraction(13, 10)
    assert 2 < second * mean < 3
    lower = mean * (6 - second * mean) / 12 - trial_cap / 4
    assert lower > Fraction(535_502, 10**6)
    print(
        "Conditional lower estimate from uniform selection among trial hits",
        float(lower),
    )


def literal(n):
    hits = 0
    for y in range(1, isqrt(n // 12) + 1, 2):
        x2, rem = divmod(n - 12 * y * y, 5)
        if not rem and x2 % 2 and isqrt(x2) ** 2 == x2:
            hits += 1
    return hits % 2


def reduced():
    """Check the power screen and parity correction by direct enumeration."""
    q, width = 12, 256
    primes = list(small_primes(43))[3:]
    numbers = [1 + ((1 + 30 * j) << q) for j in range(width)]
    initial = np.ones(width, np.uint8)
    clean = np.ones(width, np.uint8)
    keep = np.ones(width, np.uint8)
    roots = set()
    expected = {}
    for j, n in enumerate(numbers):
        s = 1
        for p in primes:
            value, exponent = n, 0
            while value % p == 0:
                exponent += 1
                value //= p
            if exponent:
                clean[j] = 0
                assert isqrt(n * p) ** 2 != n * p
            if exponent == 1:
                initial[j] = 0
            if exponent >= 2:
                roots.add((p, j % (p * p)))
                s *= p ** (exponent // 2)
            if exponent % 2:
                keep[j] = 0
        if keep[j] and s > 1:
            expected[j] = s
    data = classify(q, width, np.packbits(initial, bitorder="little"), roots)
    trial, possible, labels, factors = data[:4]
    assert np.array_equal(np.unpackbits(trial, bitorder="little"), clean)
    assert np.array_equal(np.unpackbits(possible, bitorder="little"), keep)
    assert dict(zip(labels.tolist(), factors.tolist(), strict=True)) == expected
    corrections = dilations(check_factors(q, labels, factors))
    marks = [literal(n) for n in numbers]
    for j, n in enumerate(numbers):
        assert not marks[j] or keep[j]
        corrected = sum(literal(n // (d * d)) for d in corrections if n % (d * d) == 0)
        assert corrected % 2 == marks[j] * clean[j]
    print(
        "Reduced labels, marks, extras, marked extras",
        width,
        sum(marks),
        len(labels),
        sum(marks[j] for j in expected),
    )


def prize():
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pelldiskmiddensecheck")
        run_data = run(["rtk", "proxy", exe], check=True, capture_output=True)
    print(run_data.stderr.decode().strip())
    start = process_time()
    initial = np.frombuffer(run_data.stdout, np.uint8, WIDTH // 8)
    roots = [
        tuple(map(int, row.split()))
        for row in run_data.stdout[WIDTH // 8 :].splitlines()
    ]
    assert len(roots) == len({p for p, _ in roots})
    print("Square progressions, largest prime", len(roots), max(p for p, _ in roots))
    trial, possible, labels, factors, hist, squares = classify(Q, WIDTH, initial, roots)
    first_byte = next(i for i, byte in enumerate(trial) if byte)
    byte = int(trial[first_byte])
    first = 8 * first_byte + (byte & -byte).bit_length() - 1
    candidates, allowed = count(trial), count(possible)
    print(
        "No exact first power, even, trial, extra, first",
        count(initial),
        allowed,
        candidates,
        len(labels),
        first,
    )
    print(
        "Any square, incidences, histogram",
        squares,
        sum(hist.values()),
        dict(sorted(hist.items())),
    )
    print("Trial SHA-256", sha256(trial).hexdigest())
    print("All even SHA-256", sha256(possible).hexdigest())
    print("Extra SHA-256", sha256(possible ^ trial).hexdigest())
    assert (len(roots), squares, sum(hist.values())) == (2577, 6_726_142, 6_863_460)
    assert (count(initial), allowed, candidates, first) == (
        16_526_259,
        16_448_519,
        15_624_622,
        10,
    )
    assert len(labels) == 823_897
    assert (
        sha256(trial).hexdigest()
        == "d4ee64fb6dbcdbb485cffbb11f9af1488fe3f835c14ae026c6ed8f4de6f5541b"
    )
    assert (
        sha256(possible).hexdigest()
        == "41eb01c0338059e94f967befe2aa87baafac6853e306a7254c8ca0ab6129e4f3"
    )
    assert (
        sha256(possible ^ trial).hexdigest()
        == "493857589d82c905317dcaab33d50d8d211227a303d8a1d4fa24956a4402dabb"
    )
    values = check_factors(Q, labels, factors)
    print(
        "Extra square roots, largest, first j and s",
        len(values),
        max(values),
        labels[0],
        factors[0],
    )
    correction = dilations(values)
    assert (len(values), len(correction)) == (1943, 1906)
    print("Dilations, largest", len(correction), max(correction))
    print(
        "Dilation list SHA-256",
        sha256(np.array(sorted(correction), dtype="<u8")).hexdigest(),
    )
    print("Python CPU seconds before model", process_time() - start)
    model(candidates, allowed)
    print("Python CPU seconds including model", process_time() - start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    reduced()
    prize()
