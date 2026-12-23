"""Near-threshold 64-bit Proth multipliers and a CRT filter on the theta rows."""

import ctypes
from math import isqrt, prod
from tempfile import TemporaryDirectory
from time import process_time

import numpy as np
from flint import arb, ctx

from grid_parallel_pelldiskmiddense import SIZE, Q, dense_sweep
from grid_scalar_double import compile_native
from suffix import schedule

POWER = 332_192_746
LIMIT = (1 << 64) - 1
PRIMES = (7, 11, 17, 19, 23, 31, 47)


def count(p):
    sign = pow(-60, (p - 1) // 2, p)
    assert sign in (1, p - 1)
    return (p - (1 if sign == 1 else -1)) // 2


def primes_below(n):
    return [p for p in range(7, n, 2) if all(p % d for d in range(2, isqrt(p) + 1))]


def stride_bounds(threshold, last):
    """Compare normalized leading row counts for all competing squarefree strides."""
    max_stride = LIMIT // (30 * (SIZE - 1))
    smallest = (7, 11, 13, 17, 19, 23, 29, 31)
    assert prod(smallest) > max_stride
    primes = primes_below(max_stride // prod(smallest[:6]) + 1)
    assert tuple(primes[:8]) == smallest
    w, r = prod(PRIMES), prod(map(count, PRIMES))

    def beats(other_w, other_r, lower):
        return w * w * other_r * other_r * lower > other_w * other_w * r * r * last

    # At most six primes, even giving each prime its more favorable sign.
    assert beats(
        prod(smallest[:6]), prod((p - 1) // 2 for p in smallest[:6]), threshold
    )

    def choices(start, left, factors, modulus):
        if left == 0:
            yield factors, modulus
            return
        for i in range(start, len(primes)):
            p = primes[i]
            if modulus * p**left > max_stride:
                break
            yield from choices(i + 1, left - 1, (*factors, p), modulus * p)

    tested = 0
    for factors, modulus in choices(0, 7, (), 1):
        delta = 30 * modulus * (SIZE - 1)
        shift = 0
        while (LIMIT - delta) << shift < threshold:
            shift += 1
        density_num = prod(map(count, factors))
        if factors == PRIMES:
            assert shift == 0
            assert beats(w, r + 1, threshold + delta)
            assert beats(w, r, threshold + 2 * delta)
        else:
            assert beats(modulus, density_num, threshold + (delta << shift))
        tested += 1
    print("Competing seven-prime sets including winner", tested)


def start(q, minimum, primes):
    """Choose the first odd multiplier with the desired norm and residue counts."""
    base = next(a for a in range(1, 30, 2) if (1 + a * pow(2, q, 120)) % 120 == 17)
    k = minimum + (base - minimum) % 30
    tests = [(p, pow(2, q, p), pow(12, -1, p)) for p in primes]
    while not all(
        pow((1 + c * k) * inverse, (p - 1) // 2, p) == p - 1 for p, c, inverse in tests
    ):
        k += 30
    return k


def allowed(q, k, primes):
    """List residues of v, where the signed y is 1+10v."""
    tables = {}
    for p in primes:
        n = (1 + k * pow(2, q, p)) % p
        targets = {(5 * x * x) % p for x in range(p)}
        values = np.array(
            [(n - 12 * (1 + 10 * v) ** 2) % p in targets for v in range(p)],
            dtype=np.bool_,
        )
        assert n and int(values.sum()) == count(p)
        assert pow(n * pow(12, -1, p), (p - 1) // 2, p) == p - 1
        tables[p] = values
    return tables


def blocks(tables):
    """Build the CRT classes one last-prime block at a time."""
    modulus = 1
    residues = np.zeros(1, dtype=np.uint32)
    for p, table in tables.items():
        inverse = pow(modulus, -1, p)
        fixed = residues + ((p - residues % p) * inverse % p) * modulus
        additions = [modulus * ((int(i) * inverse) % p) for i in np.flatnonzero(table)]
        modulus *= p
        assert 2 * modulus < 1 << 32
        if p == next(reversed(tables)):
            for add in additions:
                yield (fixed + add) % modulus
            return
        residues = np.concatenate([(fixed + add) % modulus for add in additions])
    yield residues


def actual():
    threshold = (arb(10).log() * 100_000_000 - POWER * arb(2).log()).exp()
    minimum = int(threshold.floor().unique_fmpz()) + 1
    assert minimum > 1 << 63 and threshold > minimum - 1 + arb(1) / 10
    k = start(POWER, minimum, PRIMES)
    tables = allowed(POWER, k, PRIMES)
    w, r = prod(PRIMES), prod(map(count, PRIMES))
    stride = 30 * w
    last = k + stride * (SIZE - 1)
    assert last <= LIMIT and POWER % 3 and (1 + k * pow(2, POWER, 120)) % 120 == 17
    print("Minimum, first, stride, last", minimum, k, stride, last)
    print("Primes, local sizes", PRIMES, list(map(count, PRIMES)))
    stride_bounds(minimum, last)
    begin = process_time()
    checked = 0
    for block in blocks(tables):
        for p, table in tables.items():
            assert table[block % p].all()
        checked += len(block)
    assert checked == r
    print("CRT classes, modulus, replay CPU seconds", r, w, process_time() - begin)
    old = (1 + 30 * (SIZE - 1)) << (Q - POWER)
    radius_ratio = (arb(old) / last).sqrt()
    assert 17159689 + arb(72) / 100 < radius_ratio * w / r < 17159689 + arb(73) / 100
    print(
        "Radius, CRT, lift ratio",
        float(radius_ratio),
        w / r,
        float(radius_ratio * w / r),
    )
    print(
        "New log2 row count",
        float(
            (arb(last) / 12).sqrt().log() / arb(2).log()
            + arb(r).log() / arb(2).log()
            - arb(5 * w).log() / arb(2).log()
            + POWER // 2
        ),
    )
    for multiplier in (k, last):
        digits = (POWER * arb(2).log() + arb(multiplier).log()) / arb(10).log()
        assert 100_000_000 < digits < 100_000_000 + arb(1) / 2
        print("Log10 of N-1", digits)
    s, limit = schedule(POWER, last.bit_length())
    print(
        "Verifier order, descent, combined squares",
        s,
        limit,
        POWER - 1 + last.bit_length() - 1 + s - 1,
    )


def native_sweep(folder):
    name = compile_native(
        folder, "grid_parallel_pelldiskmiddensealign", "-shared", "-fPIC"
    )
    primitive = ctypes.CDLL(name).sweep
    scalar = ctypes.c_uint64
    residues = np.ctypeslib.ndpointer(dtype=np.uint32, ndim=1, flags="C_CONTIGUOUS")
    vector = np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS")
    primitive.argtypes = [
        ctypes.c_uint,
        scalar,
        scalar,
        scalar,
        scalar,
        scalar,
        residues,
        vector,
        ctypes.POINTER(scalar),
    ]
    primitive.restype = scalar
    return primitive


def reduced():
    width, original = 256, 44
    scale = (arb(10).log() * 100_000_000 - Q * arb(2).log()).exp()
    with TemporaryDirectory() as folder:
        native = native_sweep(folder)
        reference = compile_native(folder, "grid_parallel_pelldiskmiddense")
        for q, primes in ((44, ()), (22, ()), (22, (7, 11)), (25, (7, 11, 17))):
            threshold = int((scale * (1 << (original - q))).floor().unique_fmpz()) + 1
            k = start(q, threshold, primes)
            w = prod(primes)
            stride = 30 * w
            assert q % 3 and k + stride * (width - 1) < 1 << q
            masks = []
            for include in [(), primes] if primes else [()]:
                begin = process_time()
                classes = np.concatenate(list(blocks(allowed(q, k, include))))
                mask = np.zeros(width // 8, dtype=np.uint8)
                hits = ctypes.c_uint64()
                rows = native(
                    q,
                    k,
                    stride,
                    width,
                    prod(include),
                    len(classes),
                    classes,
                    mask,
                    ctypes.byref(hits),
                )
                print(
                    "q, start, stride, CRT, roots, hits, seconds",
                    q,
                    k,
                    stride,
                    bool(include),
                    rows,
                    hits.value,
                    process_time() - begin,
                )
                masks.append(mask)
            assert np.array_equal(masks[0], masks[-1])
            if q == original:
                assert masks[0].tobytes() == dense_sweep(reference, q, width)
            marks = np.unpackbits(masks[0], bitorder="little")
            assert int(marks.sum()) % 2 == hits.value % 2
            primes_found = 0
            for j in range(width):
                n = 1 + ((k + j * stride) << q)
                assert n % 120 == 17
                if pow(3, (n - 1) // 2, n) == n - 1:
                    assert marks[j]
                    primes_found += 1
            print("Marks and prime labels", int(marks.sum()), primes_found)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 192
    ctx.threads = 1
    actual()
    reduced()
