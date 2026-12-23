"""Replay the common midpoint sweep and check the adaptive prefix obstruction."""

from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from grid_octic_circle import Work, progression
from grid_parallel_pelldiskmid import WIDTH, M, trial
from grid_parallel_pelldiskpairs import parity
from grid_parallel_pelldiskrootrank import root


def row(y, bits, extra):
    """High-word progression after lifting through 2*bits + extra bits."""
    d = 1 << bits
    modulus = d << extra
    u = root(y, bits + 2) >> 2
    carry, rem = divmod(2 * u * u + u + y * y, d)
    assert rem == 0
    unit = pow(4 * u + 1, -1, modulus)
    step = -(2 * y + extra * d) * unit % modulus
    return u, step, -carry * unit % modulus


def sweep(q, width, radius, bits):
    d = 1 << bits
    length = 1 << (radius - bits - 1)
    assert 2 * bits + 1 <= q - 3 and 2 <= length <= d
    assert radius <= q - 2 and (4 * width - 3) << q < (1 << (2 * radius)) - 1
    work = Work()
    marks = bytearray(2 * (width - 1))
    primes = bytearray(len(marks))
    for y in range(d):
        u, step, offset = row(y, bits, 1)
        work.rows += 1
        for a, b in progression(
            2 * d, step, offset, -length // 2, length // 2 - 1, 0, length - 1, work
        ):
            work.points += 1
            x = 1 + 4 * (u + d * a)
            v = y + d * b
            norm = x * x + 8 * v * v
            k, rem = divmod(norm - 1, 1 << q)
            if rem or k % 2 == 0 or k < 3 or k > 4 * width - 3 or v == 0:
                continue
            j = (k - 3) // 2
            marks[j] ^= 1
            primes[j] ^= gcd(x, v) == 1
    assert work.minima <= work.rows + 2 * work.points
    assert work.points <= d + length * (length - 1) - length // 2 * (
        length.bit_length() - 1
    )
    return marks, primes, work


def compare(q, width, radius):
    bits = 2 * radius // 3 - 1
    start = process_time()
    marks, primes, work = sweep(q, width, radius, bits)
    elapsed = process_time() - start
    values = [1 + ((2 * j + 3) << q) for j in range(len(primes))]
    start = process_time()
    flags = bytearray(fmpz(n).is_prime() for n in values)
    direct = process_time() - start
    assert flags == primes
    assert flags == trial(q, len(flags), isqrt(values[-1])).tobytes()
    assert all(bit <= mark for bit, mark in zip(flags, marks, strict=True))
    if radius <= 15:
        assert marks == bytearray(parity(n) for n in values)
    else:
        # Independent square-residue join. Each signed x is unique modulo the step.
        residues = {
            (1 + 4 * u) ** 2 % (1 << q): (1 + 4 * u) ** 2
            for u in range(-(1 << (radius - 2)), 1 << (radius - 2))
        }
        assert len(residues) == 1 << (radius - 1)
        expected = bytearray(len(flags))
        for y in range(1, 1 << (radius - 1)):
            t = 8 * y * y
            square = residues.get((1 - t) % (1 << q))
            if square is None:
                continue
            k = (t + square - 1) >> q
            if k % 2 and 3 <= k <= 4 * width - 3:
                expected[(k - 3) // 2] ^= 1
        assert marks == expected
    print(
        "q, width, rows, raw points, marks, primes, sweep / FLINT ms",
        q,
        width,
        work.rows,
        work.points,
        sum(marks),
        sum(primes),
        round(elapsed * 1000, 3),
        round(direct * 1000, 3),
    )


def has_short_vector(step, d, short_limit):
    for b in range(1, short_limit + 1):
        x = step * b % d
        if 7 * (b * b + min(x, d - x) ** 2) <= 2 * d:
            return True
    return False


def cover(r):
    """Enumerate the entire critical level, including all odd-y prefixes."""
    bits = 2 * r - 2
    d = 1 << bits
    g = 1 << (3 * r)
    length = g // (2 * d)
    short_limit = isqrt(2 * d // 7)
    good = [0, 0]
    occupied = [0, 0]
    high_slopes = bytearray(d)
    work = Work()
    for y in range(d):
        u, step, offset = row(y, bits, 0)
        _, high_step, _ = row(y, bits, 1)
        assert step == high_step % d and step % 4 == 2 * (y % 2)
        high_slopes[high_step // 2] += 1
        short = has_short_vector(step, d, short_limit)
        good[y % 2] += not short
        has_point = False
        for a, j in progression(
            d, step, offset, -length // 2, length // 2 - 1, 0, length - 1, work
        ):
            x = 1 + 4 * (u + d * a)
            v = y + d * j
            norm = x * x + 8 * v * v
            assert (norm - 1) % (8 * d * d) == 0
            if 40**2 * ((2 * x) ** 2 + (8 * v - g) ** 2) <= 39**2 * g * g:
                assert 0 < v and 12800 * norm >= g * g and 100 * norm < 50 * g * g
                has_point = True
                break
        assert short or has_point
        occupied[y % 2] += has_point
    assert all(n == 1 for n in high_slopes)
    assert min(good) > d // 4
    print("r, prefixes, good even / odd, occupied even / odd", r, d, good, occupied)


def prize():
    assert M == 332_192_808 and WIDTH == 1 << 27
    r = 55_365_473
    assert 6 * r == M + 30 and 3 * r <= M - 2
    bits = 2 * r - 1
    assert 2 * bits + 1 <= M - 3 and bits == 110_730_945
    assert 2 * (3 * r - bits - 1) == bits + 1
    # At the coarser cut h=2r-2 the exceptional-set error is below D/84.
    assert r > 16 and 84 * 16 < 1 << 15
    assert 53 * 40**2 < 56 * 39**2
    assert 3 * 12800 < 1 << 30 and 3 * 4 * 40**2 < (40**2 - 39**2) << 30
    print(
        "Adaptive visits exceed 2^", 2 * r - 3, "all rows and 2^", 2 * r - 4, "odd rows"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    start = process_time()
    prize()
    for r in range(4, 9):
        cover(r)
    for case in ((18, 16, 12), (22, 64, 15), (27, 128, 18), (32, 256, 21)):
        compare(*case)
    print("CPU seconds", process_time() - start)
