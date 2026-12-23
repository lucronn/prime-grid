"""A sparse ternary family with a predetermined cubic primality decision."""

from functools import cache
from math import isqrt, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_parallel_sqchain import checkpoints, cubic_pair, trace
from grid_record_ternary_witness import expected, noncube, primary
from proth_diffusion_filter import PROOF, SETUP, YEAR

K = 104795184
B = 15
S = K - B
D = 2 * K + 1
F = 2 * K // 3 + 1
TOP = 3 ** (2 * B + 1)
J = isqrt(TOP)
COUNT = 2 * J + 1

NORMS = (37, 73, 7, 163, 199, 97, 313, 373, 367, 211, 103, 241, 307, 13)


def mask(p, k=K, s=S):
    assert p % 3 == 1 and fmpz(p).is_prime()
    term = 12 * pow(9, k, p) % p
    step = 2 * pow(3, s, p) % p
    vals = [(term - (1 + step * i) ** 2) % p for i in range(p)]
    cubes = {pow(a, 3, p) for a in range(p)}
    bad = np.array([v in cubes for v in vals])
    assert np.array_equal(bad, [not noncube(v, p) for v in vals])
    primary(p)
    return bad


def cover(primes):
    masks = [mask(p) for p in primes]
    period = prod(primes[:3])
    initial = np.ones(period, bool)
    tail = (-J + np.arange(COUNT % period)) % period
    counts = []
    for p, flags in zip(primes[:3], masks[:3], strict=True):
        initial &= np.tile(flags, period // p)
        counts.append(int(initial.sum()) * (COUNT // period) + int(initial[tail].sum()))
    offsets = np.flatnonzero(initial).astype(np.int32)
    blocks = np.arange(-J // period, J // period + 1, dtype=np.int32)
    pos = period * blocks[:, None] + offsets
    pos = pos[(pos >= -J) & (pos <= J)]
    assert len(pos) == counts[-1]
    for p, flags in zip(primes[3:], masks[3:], strict=True):
        pos = pos[flags[pos % p]]
        counts.append(len(pos))
        if not len(pos):
            break
    print("Cover", counts)
    assert not len(pos)


def witness(n, ell, f):
    """Prepare and verify the short trace. The bound on f is checked separately."""
    base = primary(ell)[2] * pow(ell, -1, n) % n
    assert (n + 1) % (2 * 3**f) == 0
    v = trace(base, (n + 1) // (2 * 3**f), n)
    for _ in range(f - 1):
        v = v * (v * v % n - 3) % n
    return v == expected(n, ell)


def split(k, b, j, n, ell):
    """Use two checkpoints on one tripling chain for the full decision."""
    base = primary(ell)[2] * pow(ell, -1, n) % n
    early, late = checkpoints((base * base - 2) % n, k - b, n)
    x = trace(late, 3 ** (2 * b + 1) - j * j, n)
    y = trace(early, abs(j), n)
    sign = 1 if expected(n, ell) == n - 1 else -1
    return cubic_pair(x, sign * y, n) == 0


def controls():
    tests = primes = 0
    for b in range(1, 7):
        limit = isqrt(3 ** (2 * b + 1))
        for k in (3 * b + 3, 3 * b + 6):
            s = k - b
            f = 2 * k // 3 + 1
            assert s >= f and 8 * limit < 3 ** (2 * f - s)
            for j in range(-limit, limit + 1):
                n = 12 * 9**k - (1 + 2 * 3**s * j) ** 2
                ell = next(
                    p for p in range(7, 2000, 6) if fmpz(p).is_prime() and noncube(n, p)
                )
                flag = bool(fmpz(n).is_prime())
                assert flag == witness(n, ell, f) == split(k, b, j, n, ell)
                tests += 1
                primes += flag
    print("Full Lucas, short trace and FLINT", tests, primes)


def construction():
    assert K % 3 == 0 and fmpz(D).is_prime() and D == 209590369
    assert S >= F and 3 * F - 2 * K == 3 and 2 * F - S > (8 * J).bit_length()
    assert 2 * S > (4 * J).bit_length() * 2
    assert TOP - J * J > 0 and (J + 1) ** 2 > TOP
    base = 2 * S * arb(3).log() / arb(10).log()
    low = base + arb(4 * (TOP - J * J) - 1).log() / arb(10).log()
    high = base + arb(4 * TOP).log() / arb(10).log()
    assert low > 100000013 and high < 100000021
    print("Grid", K, S, D, F, J, COUNT, low, high)
    print(
        "Verifier and split product upper bounds",
        2 * (F - 1),
        1 + 2 * (2 * S - 1) + 2 * TOP.bit_length() + 2 * J.bit_length() + 2,
    )
    cover(NORMS)


@cache
def cost(n):
    if n <= 1:
        return 0
    if n == 2:
        return 1
    return max(1 + cost((n + 2) // 3), 2 + cost((n + 1) // 3))


def openings(radius):
    labels = range(-radius, radius + 1)
    return [labels[::3], labels[1::3], labels[2::9], labels[5::9], labels[8::9]]


def locate(radius, read):
    """Return the first isolated odd mark using parity queries on progressions."""
    if radius < 4:
        raise ValueError("Use at least nine positions")
    for group in openings(radius):
        if read(group):
            break
    else:
        return None
    while len(group) > 1:
        for i in range(min(3, len(group))):
            child = group[i::3]
            if i + 1 == min(3, len(group)) or read(child):
                group = child
                break
    return group.start


def decoder_checks():
    # Exhaust every binary assignment on a small unequal grid, then try
    # separated and colliding marks throughout the actual address range.
    from random import Random

    rng = Random(209590369)
    maximum = 0
    for case in range(4096):
        if case < 2048:
            radius = 5
            marks = {j - 5 for j in range(11) if case >> j & 1}
        else:
            radius = J
            marks = set(rng.sample(range(-J, J + 1), 1 + case % 5))
        calls = 0

        def read(group, active=marks):
            nonlocal calls
            calls += 1
            return sum(j in group for j in active) % 2

        chosen = locate(radius, read)
        assert calls <= 33
        maximum = max(maximum, calls)
        if chosen is None:
            assert not any(read(block) for block in openings(radius))
        else:
            assert chosen in marks
    print("Decoder checks, maximum observed probes", case + 1, maximum)


def model():
    limit = 65536
    value = (2 + arb(3).sqrt()).log() / arb(3).sqrt()
    constant = 3 / value
    extra = arb(1)
    for p in range(5, limit, 2):
        if not fmpz(p).is_prime():
            continue
        chi = 1 if p % 12 in (1, 11) else -1
        constant *= 1 - arb(chi) / ((p - 1) * (p - chi))
        if chi == 1:
            extra *= 1 + arb(2) / ((p - 2) * (p + 1))
    tail = arb(4) / (limit - 2)
    low = constant * (-tail).exp() * COUNT / (100000021 * arb(10).log())
    high = constant * tail.exp() * COUNT / (100000013 * arb(10).log())
    charge = high * (extra * tail.exp() - 1)
    # Start at j=-J. Read two large classes, then the three children
    # of the remaining large class. Enumerate endpoint lengths exactly.
    sizes = [len(group) for group in openings(J)]
    assert sum(sizes) == COUNT
    no_hit = prod((1 + (-2 * low * length / COUNT).exp()) / 2 for length in sizes)
    success = 1 - no_hit - charge
    probes = max(i + cost(length) for i, length in enumerate(sizes, 1))
    print(
        "Density constant, lower and upper means, square charge",
        constant,
        low,
        high,
        charge,
    )
    print(
        "Opening sizes, costs, selection and probes",
        sizes,
        [cost(n) for n in sizes],
        success,
        probes,
    )
    print(
        "Seconds allowed per answer at 3x and 4x",
        [(YEAR - SETUP - 2 * x * PROOF) // probes for x in (3, 4)],
    )
    assert success > arb(".5093") and probes == 33


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 128
    start = process_time()
    construction()
    print("Construction and deterministic cover CPU", process_time() - start)
    controls()
    decoder_checks()
    model()
    print("Total CPU", process_time() - start)
