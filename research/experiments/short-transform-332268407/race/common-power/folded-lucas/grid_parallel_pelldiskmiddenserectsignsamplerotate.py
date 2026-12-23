"""Paired-sign powering with a cyclic selector and a signed difference."""

import argparse
import resource
import sys
from hashlib import sha256
from math import gcd, prod
from pathlib import Path
from statistics import median
from time import process_time

import numpy as np
from flint import fmpz
from gmpy2 import mpz, popcount, powmod

from grid_parallel_pelldiskmiddenserectsignsample import D, grid, requirement

MASK = Path(__file__).with_name("grid_parallel_pelldiskmiddenserectsignsample.bits")
WIDTH = 8


def rotation(x, y):
    """A lift of Y^3 x, given x in [0,Y^4+Y^2+1)."""
    high, low = divmod(x, y * y)
    b, a = divmod(low, y)
    d, c = divmod(high, y)
    return ((a - c) * y - b) * y**2 - c * y + d - b


def shift(x, digit, y, modulus):
    """Multiply the plus component by 2^digit and leave the minus component alone."""
    t = abs(digit)
    other = rotation(x, y)
    if digit < 0:
        other = -other
    value = (x + other) * (1 << t) + x - other
    if digit < 0:
        # Division by 2^t is modular. Only the low t+1 bits determine the lift.
        divisor = 2 << t
        lift = (-value * pow(modulus, -1, divisor)) % divisor
        return ((value + lift * modulus) // divisor) % modulus
    if value & 1:
        value += modulus
    return (value // 2) % modulus


def signed(delta, width):
    digits = {}
    i = 0
    while delta:
        if delta & 1:
            digit = delta % (1 << width)
            if digit >= 1 << (width - 1):
                digit -= 1 << width
            delta -= digit
            digits[i] = digit
        delta >>= 1
        i += 1
    return digits


def joint(y, p, width):
    plus = y * y + y + 1
    minus = y * y - y + 1
    modulus = plus * minus
    split = signed(2 * (y // p), width)
    exponent = (minus - 1) // p
    x = mpz(1)
    for i in range(max(exponent.bit_length(), max(split) + 1) - 1, -1, -1):
        x = (x * x) % modulus
        if exponent.bit_test(i):
            x += x
            if x >= modulus:
                x -= modulus
        if i in split:
            x = shift(x, split[i], y, modulus)
    return x % plus, x % minus


def right_to_left(y, p):
    plus = y * y + y + 1
    minus = y * y - y + 1
    ep, em = (plus - 1) // p, (minus - 1) // p
    modulus = plus * minus
    z, u, v = mpz(2), mpz(1), mpz(1)
    for i in range(ep.bit_length()):
        if ep.bit_test(i):
            u = u * z % plus
        if em.bit_test(i):
            v = v * z % minus
        if i + 1 < ep.bit_length():
            z = z * z % modulus
    return u, v


def binary(n, p):
    exponent = (n - 1) // p
    x = mpz(2)
    for i in range(exponent.bit_length() - 2, -1, -1):
        x = (x * x) % n
        if exponent.bit_test(i):
            x += x
            if x >= n:
                x -= n
    return x


def combined_reference(y, p):
    plus, minus = y * y + y + 1, y * y - y + 1
    return powmod(2, (plus - 1) // p, plus), powmod(2, (minus - 1) // p, minus)


def status(n, u, p, z, factors):
    if pow(z, p // 3, n) != u % n:
        return 0
    if prod(pow(z, p // q, n) - 1 for q in factors) % n:
        return 1
    for q in factors:
        for a in range(3, 256):
            v = pow(a, (n - 1) // q, n)
            if pow(v, q, n) != 1:
                return 0
            if gcd(v - 1, n) == 1:
                break
        else:
            raise AssertionError("unresolved fallback")
    return 2


def details(cols, rows, s, q):
    extra = requirement(cols[s], q)
    factors = rows[q] if extra == 3 else (*rows[q], extra)
    return 3 * prod(factors), factors


def windows(delta, width):
    """Cover binary transitions by width-bit intervals, streaming 16 bits at once."""
    assert 2 <= width <= 16
    changes = delta ^ (delta << 1)
    raw = changes.to_bytes(2 * ((changes.bit_length() + 15) // 16), "little")
    table = bytearray(65536)
    for word in range(1, 65536):
        rest, end, count = word, 0, 0
        while rest:
            step = width + (rest & -rest).bit_length() - 1
            end += step
            rest >>= step
            count += 1
        table[word] = (count << 4) + max(0, end - 16)
    # Bits still covered by an interval from the previous word are masked out.
    transitions = [
        bytes(table[i >> c << c] for i in range(65536)) for c in range(width)
    ]
    carry = total = 0
    words = (
        memoryview(raw).cast("H")
        if sys.byteorder == "little"
        else np.frombuffer(raw, dtype="<u2")
    )
    for word in words:
        entry = transitions[carry][word]
        carry = entry & 15
        total += entry >> 4
    return total


def rotation_controls():
    for y in (3, 9, 21):
        modulus = y**4 + y**2 + 1
        for x in range(modulus):
            assert (rotation(x, y) - y**3 * x) % modulus == 0
    for width in (2, 3, 5, 8):
        # Isolated 32-bit words allow comparison with a literal expansion.
        cases = [0, 1, 3, 7, *range(2**15 - 500, 2**15 + 500)]
        packed = sum(mpz(x) << (32 * i) for i, x in enumerate(cases))
        assert windows(packed, width) == sum(len(signed(x, width)) for x in cases)
    print("Rotation and interval controls passed")


def controls(cols, rows):
    counts = [0, 0, 0]
    q = min(rows)
    for s in list(cols)[::3]:
        p, factors = details(cols, rows, s, q)
        for d in (3, 9):
            y = mpz(3 * s * q) ** d
            expected = combined_reference(y, p)
            assert joint(y, p, WIDTH) == right_to_left(y, p) == expected
            for u, z in zip((y, -y), expected, strict=True):
                n = u * u + u + 1
                decision = status(n, u, p, z, factors)
                assert bool(decision) == bool(fmpz(int(n)).is_prime())
                counts[decision] += 1
    print("Composite, direct, fallback", counts)


def timing(s, q, p):
    for d in (9, 27, 81):
        y = mpz(3 * s * q) ** d
        plus, minus = y * y + y + 1, y * y - y + 1
        funcs = (
            lambda y=y: combined_reference(y, p),
            lambda plus=plus, minus=minus: (binary(plus, p), binary(minus, p)),
            lambda y=y: joint(y, p, WIDTH),
            lambda y=y: right_to_left(y, p),
        )
        expected = combined_reference(y, p)
        times = [[] for _ in funcs]
        for order in (range(4), reversed(range(4)), range(4)):
            for i in order:
                start = process_time()
                got = funcs[i]()
                times[i].append((process_time() - start) * 1000)
                assert got == expected
        print(
            "Bits, median ms GMP, separate, rotated, right to left",
            plus.bit_length(),
            *(round(median(series), 3) for series in times),
        )


def prefix(cols, rows):
    packed = MASK.read_bytes()
    assert (
        sha256(packed).hexdigest()
        == "bf54372b5bc343ce1d2104173a273d5653163abcf1e1f3b9bf182e833a33ca0e"
    )
    flags = np.unpackbits(np.frombuffer(packed, np.uint8), bitorder="little")
    counts = flags[:-6].reshape(-1, 2).sum(axis=1, dtype=np.int64)
    active = np.multiply.outer(list(rows), list(cols)).ravel() <= 15_884_389_367
    assert np.bincount(counts[active]).tolist() == [1_047_935, 1_755_013, 611_454]
    first = int(np.argmax(counts))
    i, j = divmod(first, len(cols))
    s, q = list(cols)[j], list(rows)[i]
    p, _ = details(cols, rows, s, q)
    assert (s, q, p) == (35_055, 270_811, 33_309_753)
    return s, q, p


def schedule(s, q, p):
    y = mpz(3 * s * q) ** D
    delta = 2 * (y // p)
    assert y % p == 0
    assert (y.bit_length(), delta.bit_length()) == (166_108_792, 166_108_768)
    assert popcount(delta) == 83_059_448
    assert popcount(delta ^ (3 * delta)) == 55_371_016
    for width in (2, 5, 8, 16):
        print("Width, rotations", width, windows(delta, width))


def main():
    resource.setrlimit(resource.RLIMIT_CPU, (12, 13))
    parser = argparse.ArgumentParser()
    parser.add_argument("--timing", action="store_true")
    args = parser.parse_args()
    cols, rows = grid()
    s, q, p = prefix(cols, rows)
    rotation_controls()
    controls(cols, rows)
    if args.timing:
        timing(s, q, p)
    schedule(s, q, p)


if __name__ == "__main__":
    main()
