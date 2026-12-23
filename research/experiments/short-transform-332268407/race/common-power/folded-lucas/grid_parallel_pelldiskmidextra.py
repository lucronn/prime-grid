"""Bound the contribution of trial-excluded labels to the quadratic parity."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np

from grid_parallel_pelldiskmidnine import SIZE, Q, label, literal, sparse_pairs
from grid_scalar_double import compile_native
from grid_strip_holdout import small_primes


def residue(q, j, modulus):
    t = pow(2, q // 2, 5 * modulus)
    ell = 1 + 10 * j
    numerator = 5 + t * t * (t * t - 4 * ell * t + 5 * ell**2 - 2)
    assert numerator % 5 == 0
    return numerator // 5 % modulus


def powers(q, width, p, root):
    """Lift a certified square divisor until its entire progression leaves the grid."""
    modulus = p * p
    t = pow(2, q // 2, p)
    derivative = t * t * (20 * (1 + 10 * root) - 8 * t) % p
    inverse = pow(derivative, -1, p)
    assert 0 <= root < modulus and residue(q, root, modulus) == 0
    while root < width:
        yield modulus, root
        value = residue(q, root, p * modulus)
        quotient, rem = divmod(value, modulus)
        assert rem == 0
        root += modulus * (-quotient * inverse % p)
        modulus *= p


def count(mask):
    return int(np.bitwise_count(mask).sum())


def progressions(modulus, root, width):
    if modulus >= width:
        yield np.array([root], np.int64)
        return
    for first in range(root, width, modulus << 16):
        yield np.arange(
            first, min(width, first + (modulus << 16)), modulus, dtype=np.int64
        )


def positions(mask):
    step = 1 << 16
    return np.concatenate(
        [
            8 * i + np.flatnonzero(np.unpackbits(mask[i : i + step], bitorder="little"))
            for i in range(0, len(mask), step)
        ]
    )


def classify(q, width, initial, roots):
    """Keep a bit if all small valuations are even, including exponents above two."""
    squares = np.zeros_like(initial)
    odd = np.zeros_like(initial)
    histogram = Counter()
    even_lifts = []
    for p, root in roots:
        chain = list(powers(q, width, p, root))
        last = 0
        for e in range(len(chain) + 1, 1, -1):
            modulus, start = chain[e - 2]
            hits = 1 + (width - 1 - start) // modulus
            histogram[e] += hits - last
            last = hits
            if e % 2 == 0:
                even_lifts.append((p, modulus, start))
            if e == 2:
                for j in progressions(modulus, start, width):
                    squares[j >> 3] |= (1 << (j & 7)).astype(np.uint8)
            elif e % 2 == 1:
                for j in progressions(modulus, start, width):
                    if e <= len(chain):
                        higher, following = chain[e - 1]
                        if higher >= width:
                            j = j[j != following]
                        else:
                            j = j[j % higher != following]
                    odd[j >> 3] |= (1 << (j & 7)).astype(np.uint8)
    survivors = initial & ~squares
    possible = initial & ~odd
    extra = possible & squares
    assert np.array_equal(possible, survivors | extra)
    labels = positions(extra)
    factors = np.ones(len(labels), np.uint64)
    distinct = np.zeros(len(labels), np.uint8)
    for p, modulus, start in even_lifts:
        for j in progressions(modulus, start, width):
            active = (extra[j >> 3] >> (j & 7)) & 1
            active = j[active != 0]
            if not len(active):
                continue
            idx = np.searchsorted(labels, active)
            assert np.array_equal(labels[idx], active)
            assert int(factors[idx].max()) < (1 << 64) // p
            factors[idx] *= p
            if modulus == p * p:
                distinct[idx] += 1
    assert np.all(factors > 1)
    return survivors, possible, labels, factors, distinct, histogram, count(squares)


def squarefree_divisors(s):
    divisors = [1]
    candidate = 3
    while candidate * candidate <= s:
        if s % candidate == 0:
            divisors += [candidate * d for d in divisors]
            while s % candidate == 0:
                s //= candidate
        candidate += 2
    if s > 1:
        divisors += [s * d for d in divisors]
    return divisors


def dilations(values):
    """Solve the divisor equations on the observed square factors."""
    support = {int(s) for s in values}
    factors = {s: squarefree_divisors(s) for s in support}
    result = set().union(*factors.values())
    assert all(sum(s % d == 0 for d in result) == len(factors[s]) for s in support)
    forced = {
        d for d in result if all(e == 1 or e in support for e in squarefree_divisors(d))
    }
    exceptions = sorted(s for s in support if sum(d in forced for d in factors[s]) % 2)
    # No unfixed divisor can correct two exceptional rows at once.
    for a, b in combinations(exceptions, 2):
        assert 25 % gcd(a, b) == 0 and {5, 25} <= support
    fixes = {}
    for s in exceptions:
        fixes[s] = min(
            d for d in factors[s] + [s] if all(m == s or m % d for m in support)
        )
    answer = forced.union(fixes.values())
    assert len(answer) == len(forced) + len(exceptions)
    assert 1 in answer and all(
        sum(s % d == 0 for d in answer) % 2 == 0 for s in support
    )
    print(
        "All squarefree, forced, minimum, largest",
        len(result),
        len(forced),
        len(answer),
        max(answer),
    )
    print("Exceptional rows and corrections", fixes)
    return answer


def check_factors(q, labels, factors):
    """Re-evaluate the original polynomial modulo s^3 for every extra label."""
    units = {s: pow(2, q // 2, 5 * s**3) for s in np.unique(factors).tolist()}
    for j, s0 in zip(labels, factors, strict=True):
        s = int(s0)
        t = units[s]
        ell = 1 + 10 * int(j)
        numerator = 5 + t * t * (t * t - 4 * ell * t + 5 * ell**2 - 2)
        quotient, rem = divmod(numerator, 5 * s * s)
        assert not rem and gcd(quotient, s) == 1


def reduced():
    q, width = 22, 96
    numbers = [label(1 << (q // 2), j) for j in range(width)]
    raw, primitive = sparse_pairs(q, numbers)
    primes = list(small_primes(23))
    roots = set()
    initial = np.ones(width, np.uint8)
    trial = np.ones_like(initial)
    possible = np.ones_like(initial)
    expected = {}
    for j, n in enumerate(numbers):
        s = 1
        for p in primes:
            v = 0
            value = n
            while value % p == 0:
                value //= p
                v += 1
            if v:
                trial[j] = 0
                assert isqrt(p * n) ** 2 != p * n
            if v == 1:
                initial[j] = 0
            if v >= 2:
                roots.add((p, j % (p * p)))
                s *= p ** (v // 2)
            if v % 2:
                possible[j] = 0
        if possible[j] and s > 1:
            expected[j] = s
    masks = classify(q, width, np.packbits(initial, bitorder="little"), roots)
    clean, maybe, labels, factors = masks[:4]
    assert np.array_equal(np.unpackbits(clean, bitorder="little"), trial)
    assert np.array_equal(np.unpackbits(maybe, bitorder="little"), possible)
    assert dict(zip(labels.tolist(), factors.tolist(), strict=True)) == expected
    check_factors(q, labels, factors)
    dilates = dilations(factors)
    assert (raw.sum(), primitive.sum(), len(labels), raw[labels].sum()) == (
        17,
        14,
        4,
        3,
    )
    for j, n in enumerate(numbers):
        corrected = int(raw[j])
        for d in dilates - {1}:
            cofactor, rem = divmod(n, d * d)
            if not rem:
                corrected ^= literal(cofactor)[0]
        assert corrected == raw[j] * trial[j]
    print(
        "Reduced labels, raw, primitive, retained extras, raw extras",
        width,
        raw.sum(),
        primitive.sum(),
        len(expected),
        raw[labels].sum(),
    )


def prize():
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pelldiskmidextra")
        run_data = run(["rtk", "proxy", exe], check=True, capture_output=True)
    print(run_data.stderr.decode().strip())
    start = process_time()
    initial = np.frombuffer(run_data.stdout, np.uint8, SIZE // 8)
    roots = [
        tuple(map(int, row.split()))
        for row in run_data.stdout[SIZE // 8 :].splitlines()
    ]
    assert len(set(roots)) == len(roots)
    print(
        "Square progressions, distinct primes, largest p",
        len(roots),
        len({p for p, j in roots}),
        max(p for p, j in roots),
    )
    results = classify(Q, SIZE, initial, roots)
    survivors, possible, labels, factors, distinct, histogram, square_count = results
    print(
        "All rows with a square, incidences and histogram",
        square_count,
        sum(histogram.values()),
        dict(sorted(histogram.items())),
    )
    print(
        "No exact first power, even valuations, trial survivors, extra",
        count(initial),
        count(possible),
        count(survivors),
        len(labels),
    )
    assert count(survivors) == 15_252_215
    assert (count(initial), count(possible), len(labels)) == (
        16_518_731,
        16_361_449,
        1_109_234,
    )
    assert (square_count, sum(histogram.values())) == (8_892_262, 9_076_822)
    assert (
        sha256(survivors).hexdigest()
        == "0436d04605a331b718cf9b19e09c04ca849a3f9d6be33ed86c422e178ab111e6"
    )
    assert (
        sha256(possible).hexdigest()
        == "bf6a460b24dacd2a02b30f28496763668a3f3a281ea51aa807dee57f4148d3b2"
    )
    assert (
        sha256(possible ^ survivors).hexdigest()
        == "eda3dcfbe6c7ba5fa1612466793ff72cd7466e8454c64f86d037f9f084d50d1d"
    )
    print("Even valuations SHA-256", sha256(possible).hexdigest())
    print("Extra SHA-256", sha256(possible ^ survivors).hexdigest())
    print("Distinct factors per extra", np.bincount(distinct).tolist())
    print("First extra j and factor", labels[0], factors[0])
    print("Largest factor and its j", factors.max(), labels[factors.argmax()])
    values, counts = np.unique(factors, return_counts=True)
    print(
        "Distinct s and most frequent",
        len(values),
        sorted(zip(counts.tolist(), values.tolist(), strict=True), reverse=True)[:15],
    )
    print("s list SHA-256", sha256(factors.astype("<u8")).hexdigest())
    assert (
        sha256(factors.astype("<u8")).hexdigest()
        == "a7c919ce55800c95d8775f7f8a99d76c90783904c1a61409c4295b17b1faa6d6"
    )
    check_factors(Q, labels, factors)
    selected = dilations(values)
    assert len(selected) == 1090
    print(
        "Sorted dilation SHA-256",
        sha256(np.array(sorted(selected), dtype="<u4")).hexdigest(),
    )
    print("Python CPU seconds", process_time() - start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    reduced()
    prize()
