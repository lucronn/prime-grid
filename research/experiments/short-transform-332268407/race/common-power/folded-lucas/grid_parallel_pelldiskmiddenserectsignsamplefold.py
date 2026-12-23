"""Test a parity series and its ternary projections on paired cubic signs."""

import resource
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np
from flint import fmpz

from grid_parallel_pelldiskmiddenserectsignsample import D, grid

DILATIONS = tuple(i for i in range(1, 46, 2) if i % 9 and i % 25)


def weight(d, ell):
    return pow(d, (ell - 1) // 2, ell) == ell - 1


def exact(n, step):
    # Evaluate only terms of each partial product which can contribute
    # to [n]. Known small divisor lists are used solely as test fixtures.
    divisors = [1]
    for p, e in fmpz(n).factor():
        divisors = [a * int(p) ** b for a in divisors for b in range(e + 1)]
    assert all(d % step == 1 for d in divisors)
    assert weight(n, 5) and n < (1 + step) ** 32
    active = {d for d in divisors if weight(d, 5)}
    for j in range(5):
        powers = [d ** (1 << j) for d in divisors if d ** (1 << j) <= n]
        counts = Counter(a * b for a in active for b in powers if n % (a * b) == 0)
        active = {d for d, count in counts.items() if count % 2}
    return sum(d**j == n for d in active for j in DILATIONS) % 2


def folded_inputs(n, r, b, direct=False):
    """Store both input parities in a two-bit vector for each band."""
    size = 3**r
    bands = 3**b
    length = (n - 1) // (18 * bands)
    assert 18 * bands * length == n - 1 and length % size == 0
    # A block of 2 * 5 * size consecutive indices has both counts even.
    span = length if direct else length % (10 * size)
    tables = []
    for block in range(bands):
        vector = bytearray(size)
        start = block * length
        for k in range(start + 1, start + 1 + span):
            vector[k % size] ^= 1 + 2 * weight(1 + 18 * k, 5)
        tables.append(bytes(vector))
    return tuple(tables)


def controls():
    groups = Counter()
    examples = {}
    signatures = {}
    for base in range(9, 901, 18):
        for orientation in (-1, 1):
            u = orientation * base**3
            n = u * u + u + 1
            if not weight(n, 5):
                continue
            answer = exact(n, 18)
            assert answer == int(fmpz(n).is_prime())
            label = n % 20
            groups[label, answer] += 1
            examples.setdefault((label, answer), n)
            for r in range(5):
                for b in range(5 - r):
                    key = label, r, b
                    tables = folded_inputs(n, r, b)
                    assert signatures.setdefault(key, tables) == tables
                    if n == 530_713:
                        assert folded_inputs(n, r, b, direct=True) == tables
    assert len(groups) == 8 and sum(groups.values()) == 60
    assert sum(count for (_, prime), count in groups.items() if prime) == 9
    assert examples[13, 1] == 530_713 and examples[13, 0] == 387_440_173
    assert exact(7, 6) == 1 and exact(7**3, 6) == 0
    print("Small grid counts by residue and primality", sorted(groups.items()))


def coverage():
    columns, rows = grid()
    packed = (
        Path(__file__)
        .with_name("grid_parallel_pelldiskmiddenserectsignsample.bits")
        .read_bytes()
    )
    assert sha256(packed).hexdigest() == (
        "bf54372b5bc343ce1d2104173a273d5653163abcf1e1f3b9bf182e833a33ca0e"
    )
    bits = np.unpackbits(np.frombuffer(packed, np.uint8), bitorder="little")
    cells, signs = np.nonzero(bits[:-6].reshape(-1, 2))
    products = np.multiply.outer(list(rows), list(columns)).ravel()
    remaining = 3 * products[cells] * (1 - 2 * signs)
    assert len(remaining) == 3_566_711
    classes = []
    used = []
    for ell in range(5, 98, 2):
        if not fmpz(ell).is_prime():
            continue
        period = 4 * ell
        u = np.array([pow(i, D, period) for i in range(period)])
        labels = (u * u + u + 1) % period
        tags = np.array([weight(int(n), ell) for n in labels])
        indices = remaining % period
        match = tags[indices]
        if not match.any():
            continue
        used.append(ell)
        counts = np.bincount(labels[indices[match]])
        classes.extend(int(count) for count in counts if count)
        remaining = remaining[~match]
    assert not len(remaining)
    assert (len(used), used[-1], len(classes), max(classes)) == (22, 97, 261, 586_098)
    print("Characters", used)
    print("Classes, largest, total", len(classes), max(classes), sum(classes))


def bounds():
    assert 3 * 50_000 * 380_000 < 2**36
    assert 72 * D + 1 < 44 * 2**23
    assert 3**18 < 2**29 < 3**19
    assert 3**12 > 2**19
    assert 46 * 19 * (D - 18) > 12 * (72 * D + 1)
    assert len(DILATIONS) == 19
    print("Maximum sum of ternary widths", D - 15)


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (7, 8))
    bounds()
    controls()
    coverage()
