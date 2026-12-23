"""Test the product square checksum and its triangular column decoder."""

from math import gcd, prod
from time import process_time

import numpy as np
from flint import ctx, fmpz


def checksum(n, base, width):
    """Direct half-interval XOR from squares and their triple, for small checks."""
    assert 1 < n < 1 << 30
    total = 0
    end = (n+1)//2
    for start in range(1, end, 32768):
        x = np.arange(start, min(end, start+32768), dtype=np.int64)
        r = x*x % n
        t = 3*r % n
        total ^= int(np.bitwise_xor.reduce(r ^ (r-1) ^ t ^ (t-1)))
    return (total >> base) & ((1 << width)-1)


def factor_side(n):
    """Independent check of all positive-index bits."""
    total = 0
    for p, e in fmpz(n).factor():
        if p % 12 in (5, 7):
            for j in range(1, e+1):
                total ^= int(p)**j
    return total & -2


def encode(keys, flags):
    word = 0
    for j, key in enumerate(keys):
        if flags & (1 << j):
            word ^= key
    return word


def decode(keys, word):
    flags = 0
    for j in reversed(range(len(keys))):
        assert keys[j].bit_length() == j+1
        if word & (1 << j):
            flags |= 1 << j
            word ^= keys[j]
    assert word == 0
    return flags


def controls():
    cases = 0
    for n in range(5, 4096, 2):
        if n % 3:
            assert checksum(n, 1, 11) == factor_side(n) >> 1
            cases += 1
    print("Odd moduli coprime to three", cases)

    # W, first h, width. These use s=2 and seed bit offset one.
    # Check the needed size and divisibility conditions explicitly.
    for w, start, width in ((1, 0, 3), (1, 5, 2), (7, 0, 2), (13, 0, 2),
                            (31, 0, 2), (19, 2, 2)):
        labels = [1 + 4*w*(1+(3 << (1+h))) for h in range(start, start+width)]
        base = labels[0].bit_length()-1
        keys = [n >> base for n in labels]
        flags = 0
        for j, n in enumerate(labels):
            assert n % 12 == 5 and gcd(n, prod(labels[:j])) == 1
            if fmpz(n).is_prime():
                flags |= 1 << j
            else:
                assert all(p**e < 1 << base for p, e in fmpz(n).factor())
        modulus = prod(labels)
        begin = process_time()
        word = checksum(modulus, base, width)
        elapsed = process_time()-begin
        assert word == encode(keys, flags) and decode(keys, word) == flags
        assert word == ((factor_side(modulus) >> base) & ((1 << width)-1))
        print("Labels, word, flags, half-interval visits, CPU ms",
              labels, word, flags, modulus//2, round(elapsed*1000, 3))


def target():
    w = fmpz.primorial_ui(1 << 26)//6
    assert w % 3 == 1
    for parity in (0, 1):
        scale = 96_805_592+24*parity
        leading = w*(1+(parity << 24))*(3 << 24)
        # Keep tight 64-bit bounds on leading / 2^scale.
        a = int(leading >> (scale-63))
        assert a.bit_length() == 64
        keys = []
        for j in range(26):
            # For h >= j, the seed correction in these units is <= 1/(3*2^24).
            # The row excess and final +1 together are below 2^-63.
            low = (a << j) >> 63
            high = (((a+1) << j) * (3 << 24) + a + 1 + (3 << 24)) // (3 << 87)
            assert low == high and low.bit_length() == j+1
            keys.append(low)
        assert keys == [keys[-1] >> (25-j) for j in range(26)]
        for flags in [0, (1 << 26)-1, 0x2aaa555] + [1 << j for j in range(26)]:
            assert decode(keys, encode(keys, flags)) == flags
        print("Parity, leading 64 bits, full 26-bit key", parity, a, keys[-1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    ctx.threads = 1
    controls()
    target()
