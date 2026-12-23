"""Evaluate the paired Proth parity through one ordinary binary series."""

from hashlib import sha256
from math import isqrt
from random import Random
from tempfile import TemporaryDirectory
from time import perf_counter

import gmpy2 as gmp
import numpy as np
from flint import ctx, fmpz, nmod_poly

from grid_parallel_pelldiskendpoint import polynomial, substitute
from grid_parallel_pelldisklog import series
from grid_parallel_pelldisklowlog import direct_masks, scalar_tower
from grid_parallel_pelldiskmid import (
    WIDTH,
    apply_partner_test,
    bases,
    remove_powers,
    trial,
)
from grid_parallel_pelldiskmix import coefficients
from grid_parallel_pelldiskpairs import split
from grid_parallel_pelldiskseries import apply, literal_tests, pack
from grid_scalar_double import compile_native
from grid_strip_holdout import small_primes
from suffix import schedule, verify


def primary(q, width):
    """Generate V directly from the inverse odd-square unit at small exponents."""
    stride = 1 << (q - 3)
    length = 4 * stride * width
    # scalar_tower halves its working precision at each level.
    _, tower = scalar_tower(1 << (length - 1).bit_length())
    psi = tower[0].truncate(length)
    poly = series((4**i for i in range(isqrt(length - 1).bit_length())), length)
    product = poly.mul_low(psi, length)
    first = nmod_poly([int(product[stride * (4 * i + 1)]) for i in range(width)], 2)
    third = nmod_poly([int(product[stride * (4 * i + 3)]) for i in range(width)], 2)
    unit = psi.pow_trunc(2, width)
    last = unit.inverse_series_trunc(width).mul_low(third, width)
    return unit.mul_low(first, width) + last.left_shift(1).truncate(width)


def controls(exe):
    rng = Random(20261220)
    for width in (1, 17, 63, 64, 65, 127, 128, 129, 511, 1024, 1287):
        data = rng.getrandbits(width)
        delta = series((x * x for x in range(1, isqrt(width - 1) + 1, 2)), width)
        expected = substitute(polynomial(data, width), delta, width)
        raw = data.to_bytes((width + 7) // 8, "little")
        decoded = apply(exe, "delta", width, raw)
        assert pack(expected, width) == decoded
        assert apply(exe, "inverse-delta", width, decoded) == raw
    tests = matches = proposals = 0
    dimensions = (
        (3, 31),
        (3, 127),
        (3, 128),
        (4, 63),
        (4, 64),
        (5, 127),
        (7, 32),
        (9, 32),
        (12, 32),
        (14, 32),
    )
    for q, width in dimensions:
        stride = 1 << (q - 3)
        marks = direct_masks(4 * width * stride)
        v = primary(q, width)
        data = pack(v, width)
        decoded = int.from_bytes(apply(exe, "delta", width, data), "little")
        if q == 3:
            assert packed_seed(exe, width) == data
        if q >= 12:
            h = q - 1
            table = coefficients(h, (h + 1) // 2)
            x = split(table, 1 << h, 1 << (h - 1), width)[0]
            assert decoded == int.from_bytes(
                pack((x + x.left_shift(1)).truncate(width), width), "little"
            )
        for label in range(width):
            plus = marks[stride * (4 * label + 1)].bit_count() % 2
            minus = marks[stride * (4 * label - 1)].bit_count() % 2 if label else 0
            assert ((decoded >> label) & 1) == plus ^ minus
            tests += 1
        if q >= 9:
            flags = trial(q, 2 * width - 2, 127)
            apply_partner_test(flags, q, 127)
            remove_powers(flags, q)
            js = np.flatnonzero(flags)
            for j, b in zip(js.tolist(), bases(js, q).tolist(), strict=True):
                k = 2 * j + 3
                n = 1 + (k << q)
                bit = (decoded >> (j // 2 + 1)) & 1
                assert bit == marks[k * stride].bit_count() % 2
                prime = int(fmpz(n).is_prime())
                assert prime <= bit and (pow(b, n // 2, n) == n - 1) == bool(prime)
                matches += 1
                proposals += prime
    print(
        "Pair checks, isolated signs and proven reduced primes",
        tests,
        matches,
        proposals,
    )


def verify_witness():
    """Generate a checkpoint with a small prefix, then verify it by independent squaring."""
    q = 402
    flags = trial(q, 4096, 4093)
    apply_partner_test(flags, q, 4093)
    remove_powers(flags, q)
    js = np.flatnonzero(flags)
    order = schedule(q, 14).order_bits
    passed = 0
    for j, b in zip(js.tolist(), bases(js, q).tolist(), strict=True):
        k = 2 * j + 3
        n = 1 + (k << q)
        assert gmp.jacobi(b, n) == -1
        witness = int(gmp.powmod(b, k << (q - order), n))
        ok = verify(k, q, 1, witness, order)
        assert ok == bool(fmpz(n).is_prime()) == (pow(b, n // 2, n) == n - 1)
        assert not verify(k, q, 1, 0, order)
        passed += ok
    assert passed
    print("Reduced witness and verification checks, primes", len(js), passed)


def triangular(width):
    indices = np.arange(isqrt(8 * width) + 1, dtype=np.int64)
    values = indices * (indices + 1) // 2
    return values[values < width]


def sparse_product(terms, shifts, width):
    """Toggle sorted positions of sparse factors and return packed bits."""
    flags = np.zeros(width, dtype=np.uint8)
    assert np.all(np.diff(terms) > 0)
    for d in shifts:
        stop = np.searchsorted(terms, width - d)
        flags[terms[:stop] + d] ^= 1
    return np.packbits(flags, bitorder="little").tobytes()


def packed_seed(exe, width):
    """Full-width control at q=3 from two unary sections, before pairing."""
    tau = triangular(4 * width)
    even = tau[tau % 2 == 0]
    odd = tau[tau % 2 == 1]
    b = sparse_product((even + 2) // 4, 2 * triangular((width + 1) // 2), width)
    c = sparse_product((odd + 2) // 4, [0], width)
    initial = gmp.mpz.from_bytes(apply(exe, "inverse-delta", width, b), "little")
    factor = gmp.mpz.from_bytes(apply(exe, "inverse-delta", width, c), "little")
    for i in range(isqrt(width - 1).bit_length()):
        initial ^= factor << (4**i)
    return gmp.f_mod_2exp(initial, width).to_bytes((width + 7) // 8, "little")


def compare_sieve(decoded, width):
    """Directly sieve every N=25+16j through its square root, then isolate a sign."""
    count = 2 * width - 2
    flags = bytearray([1]) * count
    limit = isqrt(25 + 16 * (count - 1))
    for p in small_primes(limit):
        if p == 2:
            continue
        first = (-25 * pow(16, -1, p)) % p
        if 25 + 16 * first == p:
            first += p
        flags[first::p] = bytes((count - 1 - first) // p + 1)
    view = np.frombuffer(flags, np.uint8)
    total = int(view.sum())
    apply_partner_test(view, 3, limit)
    pair_flags = np.unpackbits(
        np.frombuffer(decoded, np.uint8), bitorder="little", count=width
    )
    isolated = int(view.sum())
    assert not np.any(view[::2] & view[1::2])
    assert (
        int(np.count_nonzero(view[::2] & pair_flags[1:]))
        + int(np.count_nonzero(view[1::2] & pair_flags[1:]))
        == isolated
    )
    print(
        "Independent sieve, total primes and verified isolated sign bits",
        total,
        isolated,
    )


def wide(exe, width):
    start = perf_counter()
    seed = packed_seed(exe, width)
    built = perf_counter()
    decoded = apply(exe, "delta", width, seed)
    stop = perf_counter()
    print(
        "Full control length, build and decode seconds",
        width,
        built - start,
        stop - built,
    )
    input_hash = sha256(seed).hexdigest()
    output_hash = sha256(decoded).hexdigest()
    print("Input and output hashes", input_hash, output_hash)
    if width == WIDTH:
        assert (
            input_hash
            == "4b7864d9261d5dab4c4f1552e407a5b949b13c7047d86925dcab68506ddfc84a"
        )
        assert (
            output_hash
            == "4560ef07fd7346964c21e9566d9598b941b48bdc5b77e9f9156a9065e3c3ca82"
        )
    compare_sieve(decoded, width)
    tau = triangular(4 * width)
    # Directly sum all positive y in y² + i(i+1)/2 = 4l ± 1.
    expected = 0
    for odd in (0, 1):
        y = np.arange(2 - odd, isqrt(4 * width - 1) + 1, 2, dtype=np.int64)
        offsets = (y * y - odd) // 4
        selected = tau[tau % 2 != odd]
        terms = (selected + odd + 1) // 4
        expected ^= int.from_bytes(sparse_product(terms, offsets, width), "little")
    assert expected == int.from_bytes(decoded, "little")
    print("Direct pair count, odd parities", width, expected.bit_count())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    with TemporaryDirectory() as folder:
        exe = compile_native(folder, "grid_parallel_pelldiskseries")
        literal_tests(exe)
        controls(exe)
        verify_witness()
        wide(exe, WIDTH)
