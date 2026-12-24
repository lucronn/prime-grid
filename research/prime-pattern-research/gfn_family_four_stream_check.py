"""Independent small-window control for the fourth-power progression sieve."""

from array import array
from functools import cache
from math import isqrt

from gmpy2 import powmod


@cache
def _strike_table(bits: int) -> tuple[array, array]:
    """Store each odd prime and the residue of t for which it divides q."""
    if bits not in (13, 16, 18, 20, 22):
        raise ValueError("Unsupported sieve width")
    limit = 1 << bits
    # Entry i represents the odd integer 2*i + 1.
    odd = bytearray([1]) * (limit // 2)
    odd[0] = 0
    for p in range(3, isqrt(limit - 1) + 1, 2):
        if odd[p // 2]:
            first = p * p // 2
            odd[first::p] = bytes(len(range(first, len(odd), p)))
    primes = array("I", (2 * i + 1 for i, live in enumerate(odd) if live))
    residues = array("I", (pow(-2**24, -1, p) for p in primes))
    return primes, residues


def survivors(start: int, blocks: int, bits: int) -> bytearray:
    """One byte per t, using Python slices for complete residue classes."""
    if start < 0 or blocks < 0:
        raise ValueError("Expected nonnegative start and block count")
    primes, residues = _strike_table(bits)
    size = blocks * 8192
    kept = bytearray([1]) * size
    for p, residue in zip(primes, residues, strict=True):
        first = (residue - start) % p
        if first < size:
            kept[first::p] = bytes(len(range(first, size, p)))

    return kept


def reference(start: int, blocks: int, bits: int) -> tuple[bytes, list[int]]:
    """Return the little-bit-order sieve mask and absolute t values passing Euler."""
    kept = survivors(start, blocks, bits)
    mask = bytearray(len(kept) // 8)
    passed = []
    for offset, live in enumerate(kept):
        if live:
            mask[offset // 8] |= 1 << (offset % 8)
            t = start + offset
            q = 1 + 2**24 * t
            if powmod(2, (q - 1) // 2, q) == 1:
                passed.append(t)
    return bytes(mask), passed
