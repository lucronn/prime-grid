"""Exact and binary checks of additive recurrences at the common Proth endpoint."""

import resource
from itertools import pairwise
from math import factorial, gcd, lcm, prod
from time import process_time

from flint import arb, fmpq, fmpq_mat, fmpz
from gmpy2 import powmod


def panel(m, multipliers):
    assert m % 2 == 0 and multipliers[-1] < 2**m
    labels = [1 + (h << m) for h in multipliers]
    exponent = lcm(*multipliers) << (m - 1)
    return labels, exponent


def exact():
    labels, exponent = panel(80, range(1, 6 * 32, 6))
    size = len(labels)
    modulus = lcm(*labels)
    endpoint = int(powmod(3, exponent, modulus))
    private = [
        n // gcd(n, lcm(*labels[:i], *labels[i + 1 :])) for i, n in enumerate(labels)
    ]
    assert min(private) > 2 ** (80 - 2 * size)
    assert prod(private) * factorial(size - 1) * lcm(*range(1, size + 1)) >= prod(
        labels
    )
    phases = [fmpq(endpoint % n, n) for n in labels]
    for order in range(1, size // 2 + 1):
        hankel = fmpq_mat([phases[i : i + order] for i in range(order)])
        assert hankel.det()
    # Build the full forward-difference table, then advance by additions.
    weights = [modulus // n for n in labels]
    initial = []
    while weights:
        initial.append(weights[0] * endpoint % modulus)
        weights = [b - a for a, b in pairwise(weights)]
    for expected in phases:
        assert fmpq(initial[0], modulus) == expected
        for j in range(len(initial) - 1):
            initial[j] = (initial[j] + initial[j + 1]) % modulus
    print(
        "exact panel, minimum private bits, modulus bits",
        size,
        min(private).bit_length(),
        modulus.bit_length(),
    )


def possible(word, order, size):
    """Solve the binary recurrence equations by elimination."""
    pivots = {}
    for i in range(size - order):
        row = (word >> i) & ((1 << (order + 1)) - 1)
        while row:
            pivot = row & -row
            if pivot == 1 << order:
                return False
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    return True


def complexity(bits):
    """Berlekamp-Massey and an independent elimination check."""
    order = 0
    current = previous = 1
    gap = 1
    prefix = 0
    for i, bit in enumerate(bits):
        prefix = (prefix << 1) | bit
        if (prefix & current).bit_count() % 2:
            updated = current ^ (previous << gap)
            if 2 * order <= i:
                previous = current
                order = i + 1 - order
                gap = 0
            current = updated
        gap += 1
    word = sum(bit << i for i, bit in enumerate(bits))
    assert possible(word, order, len(bits))
    assert not possible(word, order - 1, len(bits))
    differences = bits.copy()
    step = 1
    while step < len(bits):
        for j in range(len(bits)):
            if j & step:
                differences[j] ^= differences[j ^ step]
        step *= 2
    degree = max(i for i, bit in enumerate(differences) if bit)
    return order, degree


def pooled_check(m, multipliers):
    labels, exponent = panel(m, multipliers)
    start = process_time()
    direct = [powmod(3, (n - 1) // 2, n) == n - 1 for n in labels]
    mid = process_time()
    residues = []
    for i in range(0, len(labels), 8):
        group = labels[i : i + 8]
        x = int(powmod(3, exponent, prod(group)))
        residues.extend((x + 1) % n for n in group)
    stop = process_time()
    assert direct == [r == 0 for r in residues]
    assert direct == [bool(fmpz(n).is_prime()) for n in labels]
    assert all(r == 0 or gcd(r, n) == 1 for r, n in zip(residues, labels))
    print(
        "m, count, exponent bits, primes, direct and pooled ms",
        m,
        len(labels),
        exponent.bit_length(),
        sum(direct),
        round(1000 * (mid - start), 3),
        round(1000 * (stop - mid), 3),
    )
    return labels, residues


def grid(m):
    rows = range(1, 6 * 2048, 6)
    columns = [n for n in range(rows[-1] + 6, 65536, 6) if fmpz(n).is_prime()][:2048]
    assert len(columns) == 2048
    maximum = rows[-1] * columns[-1]
    multiplier = lcm(*rows) * prod(columns)
    assert maximum < 2**30 and multiplier.bit_length() <= 65536
    print(
        "grid last column, max h, multiplier bits, private log lower",
        columns[-1],
        maximum,
        multiplier.bit_length(),
        m - 30 * (2048**2 - 1),
    )
    pooled_check(1024, [r * c for r in rows[:4] for c in columns[:8]])


if __name__ == "__main__":
    resource.setrlimit(resource.RLIMIT_CPU, (3, 4))
    start = process_time()
    exact()
    for small_m in (20, 42, 96, 160):
        labels, residues = pooled_check(small_m, range(1, 6 * 512, 6))
        high = [(2 * r) // n for r, n in zip(residues, labels)]
        low = [r & 1 for r in residues]
        print("high and low (order, degree)", complexity(high), complexity(low))
    m = 332_192_810
    panel_size = 2**26
    assert m * arb(2).log() > 100_000_000 * arb(10).log()
    grid(m)
    print(
        "private log lower, common coefficient TB",
        m - 2 * panel_size,
        (m * (3_840_000 - 64) - 28 * panel_size) / 8e12,
    )
    print("CPU seconds", process_time() - start)
