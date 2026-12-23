"""Overlapping square and cube windows of a compressed base-five test."""

from itertools import product
from math import gcd
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_pelldiskmiddenserectangle import SIDE, A, B
from grid_parallel_pelldiskmiddenserectbalance import prime_segments


def full_size():
    log_two = arb(2).log()
    first = A + B * arb(3).log() / log_two
    last = first + 4 * (SIDE - 1) * (1 + arb(3).log() / log_two)
    lower, upper = 332_192_809, 332_277_508
    assert first > lower and last + 1 < upper
    assert 2 + upper * log_two < 2**28
    # Only the three largest envelopes require discarding small, single factors.
    small = sum(
        int(np.count_nonzero(primes % 6 == 1))
        for _, primes in prime_segments(1 << 28, 1 << 29)
    )
    assert small == 6_780_428
    assert small * arb(2) ** -28 / log_two < 1
    for points, mirrored, bits in [
        (list(product(range(2), range(2))), True, 4_525_000),
        (list(product(range(3), range(3))), True, 799_000),
        (list(product(range(4), range(3))), True, 428_000),
        (list(product(range(8), range(5))), True, 9_300),
        ([(i, j) for i in range(9) for j in range(9 - i)], True, 20_900),
        ([(i, j) for i in range(10) for j in range(10 - i)], False, 19_900),
        ([(i, 0) for i in range(15)], False, 155_000),
    ]:
        powers = {2**i * 3**j for i, j in points}
        if mirrored:
            powers |= {-k for k in powers}
        m = len(powers)
        d = max(powers) - min(0, min(powers))
        assert d < 2**28
        increase = (arb(d) / (1 - arb(2) ** -14) ** 2).log() / log_two
        discard = d >= 2**14
        residual = lower - (29 * small if discard else 0)
        repeated = (1 - increase / 28) / m
        single = arb(1) / 2 - increase / (29 if discard else 28)
        margin = (
            min(single, repeated) * residual
            - 1
            - m * (bits + 29)
            - arb(m).log() / log_two
        )
        assert margin > 256
        print(
            "Terms, pole order, bits per observation, error exponent",
            m,
            d,
            bits,
            margin.floor().unique_fmpz(),
        )


def local_sums():
    """Check Laurent sums on repeated and single prime powers, including high multiplicity."""
    total = 0
    for p, e in [(5, 5), (7, 4), (11, 3), (13, 2), (23, 1), (257, 1)]:
        q = p**e
        units = np.array([x for x in range(q) if x % p], dtype=np.int64)
        for powers in [(1, -1), (1, 2, -1), (-2, -1, 1, 2), (1, 2, 3), (1, 2, 4)]:
            m = len(powers)
            degree = max(powers) - min(0, min(powers))
            assert degree < p
            columns = np.array([[pow(int(x), d, q) for x in units] for d in powers])
            # The final coefficient choices give a repeated critical point at one.
            coeffs = list(product((-1, 0, 1, 2), repeat=m))
            if powers == (1, 2, 3):
                coeffs.append((3, -3, 1))
            if powers == (-2, -1, 1, 2):
                coeffs.append((1, -4, -4, 1))
            coeffs = [c for c in coeffs if any(v % p for v in c)]
            decay = 0.5 if e == 1 else max(1, e / m)
            bound = degree / (1 - 1 / p) * p**-decay
            phases = np.exp((2j * np.pi / q) * np.arange(q))
            for start in range(0, len(coeffs), 32):
                values = (
                    np.asarray(coeffs[start : start + 32], dtype=np.int64) @ columns % q
                )
                assert np.abs(phases[values].mean(axis=1)).max() <= bound + 1e-10
            total += len(coeffs)
    print("Laurent sums checked", total)


def direct(a, b, n, seed, target, r, s, width):
    """Reference join on explicit tuples of readings, without packed IDs."""
    base = 1 << width

    def code(x):
        return (x * base // n, pow(x, -1, n) % base)

    def window(x):
        return tuple(
            tuple(code(pow(x, 2**i * 3**j, n)) for j in range(s)) for i in range(r)
        )

    blocks = [window(x) for x in range(1, n) if gcd(x, n) == 1]
    grid = {}
    for i, j in product(range(a - r + 1), range(b - s + 1)):
        if (i, j) == (0, 0):
            grid[i, j] = [window(seed)]
            continue
        valid = blocks
        if i:
            left = {item[1:] for item in grid[i - 1, j]}
            valid = [item for item in valid if item[:-1] in left]
        if j:
            up = {tuple(col[1:] for col in item) for item in grid[i, j - 1]}
            valid = [item for item in valid if tuple(col[:-1] for col in item) in up]
        grid[i, j] = valid
    return sum(item[-1][-1] == code(target) for item in grid[a - r, b - s])


def labels():
    """All reduced controls in the stated range with at least four columns."""
    for a in range(4, 16, 2):
        for b in range(3, 13, 2):
            for h in range(1, 25, 2):
                if gcd(h, 6) > 1:
                    continue
                t = (h * 3 ** (b // 2)) << (a // 2)
                n = 1 + 3 * t * t
                if n > 250000 or t % 5 not in (2, 3) or h * h >= (3**b << a):
                    continue
                seed = pow(5, h * h, n)
                sign = 1 if t % 5 == 3 else -1
                target = (1 + sign * 3 * t) * pow(2, -1, n) % n
                prime = bool(fmpz(n).is_prime())
                assert (pow(seed, (3 ** (b - 1)) << (a - 1), n) == target) == prime
                yield a, b, h, n, seed, target, prime


def transitions(n):
    """Index all unit inputs for the small panels and both next steps."""
    values = np.arange(n, dtype=np.int64)
    units = values[np.gcd(values, n) == 1]
    index = np.full(n, -1, dtype=np.int32)
    index[units] = np.arange(len(units))
    square = units**2 % n
    steps = (index[square], index[square * units % n])
    inverse = np.fromiter(
        (pow(int(x), -1, n) for x in units), np.int64, count=len(units)
    )
    assert np.all(units * inverse % n == 1)
    return units, index, steps, inverse


def block_ids(code, steps, rows, cols, bits):
    # The first axis squares, the second cubes. Compress each overlap shape
    # to a dense set of integer IDs shared by all its translates.
    assert rows * cols * bits <= 64
    packed = np.zeros(len(code), np.uint64)
    power = code
    for _ in range(cols):
        line = power
        for _ in range(rows):
            packed = (packed << bits) | line
            line = line[steps[1]]
        power = power[steps[0]]
    _, ids = np.unique(packed, return_inverse=True)
    return ids.astype(np.int32)


def extend(prev, move, ids):
    supported = np.zeros(ids.max() + 1, bool)
    supported[ids[move[prev]]] = True
    return supported[ids]


def project(a, b, start, target, steps, code, r, s, bits):
    horizontal = block_ids(code, steps, s, r - 1, bits)
    vertical = block_ids(code, steps, s - 1, r, bits)
    previous = []
    for j in range(b - s + 1):
        row = []
        for i in range(a - r + 1):
            if i == 0 and j == 0:
                ok = np.zeros(len(code), bool)
                ok[start] = True
            elif j == 0:
                ok = extend(row[-1], steps[0], horizontal)
            elif i == 0:
                ok = extend(previous[i], steps[1], vertical)
            else:
                ok = extend(row[-1], steps[0], horizontal)
                ok &= extend(previous[i], steps[1], vertical)
            row.append(ok)
        previous = row
    terminal = code
    for axis, steps_left in enumerate((r - 1, s - 1)):
        for _ in range(steps_left):
            terminal = terminal[steps[axis]]
    return np.count_nonzero(ok & (terminal == code[target]))


def panels():
    controls = list(labels())
    print("Controls", [(a, b, h, n, p) for a, b, h, n, _, _, p in controls])
    cases = [
        (2, 2, 1),
        (3, 2, 1),
        (3, 3, 1),
        (4, 3, 1),
        (2, 2, 2),
        (3, 2, 2),
        (3, 3, 2),
        (4, 3, 2),
    ]
    counts = {c: [] for c in cases}
    start_time = process_time()
    for a, b, h, n, seed, target, prime in controls:
        units, index, steps, inverse = transitions(n)
        for r, s, width in cases:
            size = 1 << width
            code = (units * size // n * size + inverse % size).astype(np.uint64)
            hits = project(
                a, b, index[seed], index[target], steps, code, r, s, 2 * width
            )
            assert hits or not prime
            counts[r, s, width].append(int(hits))
    assert [hits.count(0) for hits in counts.values()] == [0, 0, 0, 5, 0, 4, 8, 8]
    assert len(controls) == 10 and sum(row[-1] for row in controls) == 2
    print("Seconds excluding reference", process_time() - start_time)
    for pos, (a, b, h, n, seed, target, _) in enumerate(controls):
        if n <= 16000:
            for r, s, width in [(2, 2, 1), (3, 3, 2), (4, 3, 1)]:
                assert (
                    direct(a, b, n, seed, target, r, s, width)
                    == counts[r, s, width][pos]
                )
    for setting, hits in counts.items():
        print(setting, hits, hits.count(0))
    print("Seconds including reference", process_time() - start_time)
    start_time = process_time()
    for _ in range(1000):
        for _, _, _, n, _, target, prime in controls:
            assert (pow(5, (n - 1) // 6, n) == target) == prime
    print("CPU microseconds per direct panel", (process_time() - start_time) * 1000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for replay")
    ctx.prec = 160
    full_size()
    local_sums()
    panels()
