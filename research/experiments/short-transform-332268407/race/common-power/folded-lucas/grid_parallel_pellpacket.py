"""Compact low words for the first three reductions on the shared exponent grid."""

import ctypes as ct
from hashlib import sha256
from math import isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as gmp
import numpy as np
from flint import arb, ctx

from grid_parallel_pellfirst import B, S, axes, products, small_primes

E = S + B
DIGESTS = (
    "0b379d7602efe819e1f27eacb1e531e354060faf982b31aaaaaaa22dee0f196a",
    "f7d54344cd1531ad66716f9c9812b3fbcac3544173d68c1dc7ad3f87ab3836dc",
    "d759f6a4b37248a944f17990369f53a702d7a58cb9f82790fd8e746f9d4b0d96",
)
DEGREES = (1, 2, 5)
WORD = (1 << 64) - 1


def divide(value, top, shift, modulus):
    """Long division by 2^top + 2^shift using only shifts and subtractions."""
    q = gmp.mpz(0)
    while value >= modulus or value < 0:
        high = value >> top
        if high == -1:
            value += modulus
            q -= 1
        else:
            value = (value & ((gmp.mpz(1) << top) - 1)) - (high << shift)
            q += high
    return q, value


def digits(value, top, shift):
    modulus = (gmp.mpz(1) << top) + (gmp.mpz(1) << shift)
    terms = []
    while value >= modulus:
        value, rem = divide(value, top, shift, modulus)
        terms.append(rem)
    return *terms, value


def pack(value, top, shift):
    """Return low word and the scaled coefficients of a*T/(A+a) in ascending order."""
    terms = digits(value, top, shift)
    depth = len(terms) - 1
    assert depth in (1, 2, 5) and shift >= 64
    assert terms[-1].bit_length() + 64 * (depth + 1) < top - 128
    assert top - shift > 64 * (depth + 1) + 128
    words = [int(value & WORD)]
    for i in range(1, depth + 1):
        bits = 64 * (i + 1)
        head = terms[i - 1] >> (top - bits)
        assert head.bit_length() <= bits
        words.extend(int((head >> (64 * k)) & WORD) for k in range(i + 1))
        words.append(int(terms[i] & WORD))
    return words


def decode(words, depth, a):
    """Evaluate the fixed-point polynomial with integer arithmetic."""
    h = 0
    offset = 1
    for i in range(1, depth + 1):
        window = words[offset : offset + i + 2]
        offset += len(window)
        coefficient = sum(x << (64 * k) for k, x in enumerate(window))
        h += (-1) ** (i - 1) * a**i * coefficient * (1 << (64 * (depth - i)))
    assert offset == len(words)
    frac = (h >> (64 * depth)) & WORD
    assert 16 < frac < (1 << 64) - 16
    return (words[0] - (h >> (64 * (depth + 1)))) & WORD


def decoder(directory):
    library = Path(directory) / "packet.so"
    source = Path(__file__).with_suffix(".cpp")
    run(
        [
            "c++",
            "-O3",
            "-std=c++17",
            "-Wall",
            "-Wextra",
            "-Werror",
            "-fPIC",
            "-shared",
            str(source),
            "-o",
            str(library),
        ],
        check=True,
    )
    func = ct.CDLL(str(library)).low_words
    buffer = np.ctypeslib.ndpointer(dtype=np.uint64, ndim=1, flags="C_CONTIGUOUS")
    func.argtypes = [ct.c_int, buffer, buffer, ct.c_size_t, buffer]
    func.restype = ct.c_uint64
    return func


def evaluate(func, degree, packet, labels):
    assert degree in DEGREES and len(packet) == 1 + degree * (degree + 5) // 2
    words = np.array(packet, dtype=np.uint64)
    out = np.empty_like(labels)
    closest = func(degree, words, labels, labels.size, out)
    assert closest > 2 * degree + 1
    return out, closest


def controls(func):
    b, s = 810, 488
    step = (1 + (1 << b)) << s
    primes = [p for p in small_primes(4096) if p % 4 == 1 and pow(2, b, p) == p - 1]
    labels = np.array([a for a in products(primes, 40) if a % 3 == 2], dtype=np.uint64)
    assert len(labels) == 370
    for j, degree in enumerate(DEGREES, 10):
        t = 3 ** (1 << j)
        packet = pack(gmp.mpz(t), s + b, s)
        out, closest = evaluate(func, degree, packet, labels)
        for a, word in zip(labels.tolist(), out.tolist(), strict=True):
            assert step % a == 0
            assert word == decode(packet, degree, a) == (t % (1 + step // a) & WORD)
        print("Reduced step, checks, minimum guard", j, len(out), closest)
        ambiguity_control(t, packet, degree, step, labels.tolist(), b + s, s)


def ambiguity_control(t, packet, degree, step, labels, top, shift):
    """Keep every current low word fixed while varying the input to the next square."""
    inc = 1 << (top // 2 - 80)
    moduli = [gmp.mpz(1 + step // a) for a in labels]
    for n in moduli:
        assert (t % n & WORD) == ((t + inc) % n & WORD)
        assert (t**2 % n & WORD) != ((t + inc) ** 2 % n & WORD)
    size = 2 * degree - 1
    patterns = set()
    for v in range(1 << 14):
        changed = gmp.mpz(t) + v * inc
        assert pack(changed, top, shift) == packet
        patterns.add(sum(int((changed % n) ** 2 % n & 1) << i for i, n in enumerate(moduli[:size])))
        if len(patterns) == 1 << size:
            break
    assert len(patterns) == 1 << size
    print("Cells, distinct next-bit patterns, inputs", size, len(patterns), v + 1)


def power_packets():
    start = process_time()
    value = gmp.mpz(3) ** (1 << 28)
    packets = []
    for j, depth in enumerate(DEGREES, 28):
        if j > 28:
            value = value * value
        words = pack(value, E, S)
        assert len(words) == 1 + depth * (depth + 5) // 2
        print(
            "Step, bits, payload bytes, cumulative CPU seconds",
            j,
            value.bit_length(),
            8 * len(words),
            process_time() - start,
        )
        packets.append(words)
    return packets


def direct_checks(packets):
    # A separate power and ordinary GMP remainder at one full-size survivor per step.
    numerator = (gmp.mpz(1) << E) + (gmp.mpz(1) << S)
    t = gmp.mpz(3) ** (1 << 28)
    for j, (a, depth, packet) in enumerate(
        zip((65, 113, 9621400971122658401), DEGREES, packets, strict=True), 28
    ):
        if j > 28:
            t = t * t
        n, rem = divmod(numerator, a)
        assert not rem
        word = int((t % (n + 1)) & WORD)
        assert word == decode(packet, depth, a)
        print("Direct step, denominator, low word", j, a, word)


def grids(func, packets):
    support = [p for p in small_primes(1 << 21) if p % 4 == 1 and pow(2, B, p) == p - 1]
    pure = [p for p in support if pow(3, (p - 1) & (1 - p), p) == 1]
    assert pure == [5, 41] and [a for a in products(pure, 64) if a % 3 == 2] == pure
    rows = axes(support[::2], 33, 8192)
    cols = axes(support[1::2], 31, 4096)
    for j, (degree, packet, digest) in enumerate(zip(DEGREES, packets, DIGESTS, strict=True), 28):
        start = process_time()
        stream = sha256()
        minimum = WORD
        count = 0
        for row, col in zip(rows, reversed(cols), strict=True):
            for offset in range(0, len(row), 64):
                labels = np.multiply.outer(
                    row[offset : offset + 64].astype(np.uint64), col.astype(np.uint64)
                ).ravel()
                out, closest = evaluate(func, degree, packet, labels)
                minimum = min(minimum, closest)
                stream.update(out.astype("<u8", copy=False))
                count += len(out)
                for index in (0, len(out) // 2, -1):
                    assert decode(packet, degree, int(labels[index])) == int(out[index])
        print(
            "Step, positions, minimum guard, CPU seconds", j, count, minimum, process_time() - start
        )
        print("SHA-256", stream.hexdigest())
        assert count == 1 << 26 and stream.hexdigest() == digest


def ambiguity_bounds():
    """Integer checks for simultaneous arbitrary next words on up to nine cells."""
    d, r = 5, 9
    width = 4096
    m, h = 1 << width, 1 << 144
    shift = (E + 64 - width) // 2
    assert 2 * shift + width == E + 64 and shift > 64
    assert shift + width < E - 64 * (d + 1) - 1
    assert 1 + 64 + width + 6 + 128 * (d - 1) - B < -128
    max_entry = r * h * (1 << 64) ** (2 * d - 1)
    assert 2 * max_entry < 1 << 726
    assert (1 << d) * (2 * max_entry + 1 + width) * (1 << 3200) < m
    assert (1 << 133) * r + 1 < 1 << 137
    assert 2 * r * (1 << 132) < h
    assert (1 << 138) * h**r < 1 << 1600


def limits():
    ambiguity_bounds()
    ctx.prec = 128
    log_a = E * arb(2).log() + arb(0, arb(2) ** -120)
    for j in (41, 42):
        degree = int(((1 << j) * arb(3).log() / log_a).floor().unique_fmpz())
        print("Step, degree, bytes for one packet", j, degree, 8 * (1 + degree * (degree + 5) // 2))
    assert 9_650_870_109_969_578_429 < 12 * (1 << 60)
    for m in (10_750_340, 20_657_534):
        # e <= (k+1)/2 + e*(e-1)/(2k) at every integer multiplicity e.
        lower = max((2 * k * m * (E - 64) - 60 * m * (m - 1)) // (k * (k + 1)) for k in range(1, 9))
        print("Labels, lower bound on LCM bits, decimal TB", m, lower, lower / 8e12)
        assert m * (E + 1) < 2**53
        forced = (lower - 1) // 3
        windows = (S - 1) // 54
        print(
            "Common height TB, write years on a successful grid and on lifted grid",
            forced / 8e12,
            windows * forced / (8 * 320e9 * 365 * 86400),
            ((B + 1) // 54) * forced / (8 * 320e9 * 365 * 86400),
        )
        print("Polynomial degree lower bound", (forced - 64) // (E + 1))
    print("Largest degree below a dense 64-bit table", (isqrt(8 * ((1 << 26) - 1) + 25) - 5) // 2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    with TemporaryDirectory() as directory:
        func = decoder(directory)
        controls(func)
        packets = power_packets()
        grids(func, packets)
        limits()
        direct_checks(packets)
