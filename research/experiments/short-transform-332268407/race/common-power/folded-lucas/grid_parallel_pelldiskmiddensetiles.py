"""Cross-check the mixed-width Proth square against GMP and a signed recurrence."""

from argparse import ArgumentParser
from ctypes import CDLL, c_int, c_size_t, c_uint64
from pathlib import Path
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as gmp
import numpy as np

from grid_parallel_pelldiskmiddenseproof import Dense, Q, verify
from grid_parallel_pelldiskmiddensetime import GOLD
from grid_scalar_double import compile_native

SIZE = 1 << 24


def build(folder):
    path = compile_native(folder, Path(__file__).stem, "-shared", "-fPIC", "-Werror")
    kernel = CDLL(path).dense_tiles
    kernel.argtypes = [
        c_size_t,
        c_size_t,
        c_uint64,
        np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS"),
        c_size_t,
        np.ctypeslib.ndpointer(
            dtype=np.int32, ndim=1, flags=("C_CONTIGUOUS", "WRITEABLE")
        ),
    ]
    kernel.restype = c_int
    return kernel


def bounds():
    for q in (Q, 199 * SIZE // 10):
        wide = q - 19 * SIZE
        peak = 2 * (wide * (2**19 + 1) ** 2 + (SIZE - wide) * (2**18 + 1) ** 2)
        peak += 2**32 * (2**19 + 1)
        assert peak < GOLD // 2 and 2**96 % GOLD == GOLD - 1
        print(
            "q, maximum raw coefficient and fraction of signed range",
            q,
            peak,
            peak / (GOLD // 2),
        )
    steps = 415_259_278
    length = 2 * SIZE
    # One state read/write, four field-array transfers, one raw round trip.
    for raw in (16, 12):
        # A tile of 64 output digits reads six more raw digits at its left.
        traffic = (
            8 * (SIZE + 1)
            + 4 * 8 * length
            + raw * (2 * SIZE + 6 * (SIZE // 64 - 1) + 6)
        )
        print(
            "Raw bytes, GB/step, GB/s over 365 days",
            raw,
            traffic / 1e9,
            traffic * steps / 31536e12,
        )


def groups(size, q):
    for first in range(0, size, 1 << 17):
        last = min(size, first + (1 << 17))
        edges = (np.arange(first, last + 1, dtype=np.int64) * q + size - 1) // size
        yield slice(first, last), edges[:-1], np.diff(edges)


def pack(digits, q):
    """Read positive and negative pieces as separate little-endian bit fields."""
    size = len(digits) - 1

    def part(sign):
        words = np.zeros((q + 63) // 64 + 1, np.uint64)
        for block, offset, width in groups(size, q):
            unsigned = np.maximum(sign * digits[block], 0).astype(np.uint64)
            assert np.all(unsigned <= (1 << (width - 1)) + 1)
            index = offset // 64
            shift = (offset % 64).astype(np.uint64)
            np.bitwise_or.at(words, index, unsigned << shift)
            np.bitwise_or.at(words, index + 1, unsigned >> (64 - shift))
        return gmp.mpz.from_bytes(words.astype("<u8", copy=False).tobytes(), "little")

    return part(1) - part(-1) + (gmp.mpz(int(digits[-1])) << q)


def encode(value, size, ring):
    """Offset each interval by half its radix before extracting signed digits."""
    q = ring.q
    top = np.zeros((q + 63) // 64 + 1, np.uint64)
    for _, offset, width in groups(size, q):
        at = offset + width - 1
        np.bitwise_or.at(top, at // 64, np.uint64(1) << (at % 64).astype(np.uint64))
    bias = gmp.mpz.from_bytes(top.astype("<u8", copy=False).tobytes(), "little")
    center = (ring.k // 2) << q
    shifted = (value + bias + center) % ring.n - center
    digits = np.empty(size + 1, np.int32)
    # The modulus has one more residue than a nonredundant digit box.
    endpoint = shifted == center + (gmp.mpz(1) << q)
    digits[size] = int(shifted >> q) - int(endpoint)
    data = gmp.f_mod_2exp(shifted, q).to_bytes(8 * len(top), "little")
    words = np.frombuffer(data, dtype="<u8")
    for block, offset, width in groups(size, q):
        index = offset // 64
        shift = (offset % 64).astype(np.uint64)
        low = (words[index] >> shift) | (words[index + 1] << (64 - shift))
        digit = low.astype(np.int64) & ((1 << width) - 1)
        digits[block] = digit - (1 << (width - 1))
    if endpoint:
        digits[size - 1] += 1 << (q // size)
    assert (pack(digits, q) - value) % ring.n == 0
    return digits


def small(kernel):
    rng = np.random.default_rng(20261220)
    count = 0
    for size in (64, 128, 256, 1024, 4096):
        for q in (19 * size, (Q * size) // SIZE, 199 * size // 10):
            limits = np.empty(size, np.int32)
            for block, _, width in groups(size, q):
                limits[block] = (1 << (width - 1)) + 1
            for k in (1, 721, 4_026_531_811, 2**32 - 1):
                modulus = (gmp.mpz(k) << q) + 1
                for case in range(4):
                    digits = np.empty(size + 1, np.int32)
                    digits[-1] = (-1) ** case * (k // 2)
                    if case < 2:
                        digits[:-1] = limits if case == 0 else -limits
                    else:
                        digits[:-1] = rng.integers(-limits, limits + 1)
                    seed = (-k * pack(digits, q)) % modulus
                    factors = np.array(
                        [1, 3, 3, 1] if case >= 2 else [1 + 2 * case], np.uint8
                    )
                    assert kernel(size, q, k, factors, len(factors), digits) == 0
                    for f in factors:
                        seed = (int(f) * seed**2) % modulus
                    assert abs(int(digits[-1])) <= k // 2
                    assert (-k * pack(digits, q)) % modulus == seed
                    count += len(factors)
    invalid = np.zeros(65, np.int32)
    invalid[0] = 2**20
    assert kernel(64, 1250, 721, np.array([1], np.uint8), 1, invalid) == -2
    assert invalid[0] == 2**20 and not np.any(invalid[1:])
    print("Reduced steps", count)


def certificates(kernel):
    """Compute the complete prefix, checkpoint and terminal test at reduced size."""
    for q, first_prime in ((1216, 165), (1252, 286)):
        for j in (0, 24, first_prime):
            ring = Dense(q, j)
            k = int(ring.k)
            digits = encode(ring.scale(gmp.mpz(3)), 64, ring)
            prefix = [3 if bit == "1" else 1 for bit in bin(k)[3:]]
            first = np.array(prefix + [1] * (q - ring.s), np.uint8)
            last = np.ones(ring.s - 1, np.uint8)
            assert kernel(64, q, k, first, len(first), digits) == 0
            witness = (-k * pack(digits, q)) % ring.n
            assert witness == gmp.powmod(3, (ring.n - 1) >> ring.s, ring.n)
            assert kernel(64, q, k, last, len(last), digits) == 0
            final = (-k * pack(digits, q)) % ring.n
            assert final == gmp.powmod(3, (ring.n - 1) // 2, ring.n)
            assert (final == ring.n - 1) == verify(q, j, witness) == (j == first_prime)
            assert bool(gmp.is_prime(ring.n)) == (j == first_prime)

        # Exercise the one additional residue and its neighbors explicitly.
        bias = sum(1 << ((q * i + 63) // 64 - 1) for i in range(1, 65))
        endpoint = ((ring.k // 2 + 1) << q) - bias
        for change in (-1, 0, 1):
            digits = encode(endpoint + change, 64, ring)
            assert kernel(64, q, k, np.array([1], np.uint8), 1, digits) == 0
            assert (-k * pack(digits, q)) % ring.n == (
                -k * (endpoint + change)
            ) ** 2 % ring.n
        print("Certificate controls q, accepted j", q, first_prime)


def full(kernel):
    """Run the producer's steps 19 and 20 on the first post-archive label."""
    ring = Dense(Q, 24)
    seed = gmp.mpz(3) ** (721 << 18)
    digits = encode(ring.scale(seed), SIZE, ring)
    factors = np.array([1], np.uint8)
    for step, low in ((19, 0x7CC20A43A9223BAF), (20, 0xD44CA5B6C858542B)):
        start = process_time()
        assert kernel(SIZE, Q, 721, factors, 1, digits) == 0
        runtime = process_time() - start
        seed = ring.square_run(seed, 1)
        assert (seed % ring.n) & ((1 << 64) - 1) == low
        assert (seed + 721 * pack(digits, Q)) % ring.n == 0
        print("Full step, CPU seconds, low word", step, runtime, hex(low))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help=full.__doc__)
    args = parser.parse_args()
    bounds()
    with TemporaryDirectory() as folder:
        kernel = build(folder)
        small(kernel)
        certificates(kernel)
        if args.full:
            full(kernel)
