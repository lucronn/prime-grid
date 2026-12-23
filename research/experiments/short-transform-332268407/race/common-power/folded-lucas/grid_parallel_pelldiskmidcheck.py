"""Independent two-sign audit of the midpoint grid, without its sieve implementation."""

from hashlib import sha256
from math import isqrt
from resource import RUSAGE_SELF, getrusage
from sys import platform
from time import process_time

import numpy as np

Q = 332_192_808
WIDTH = 1 << 27
LIMIT = 71_582_789
PARTNER_LIMIT = 65_536
PAGE = 1 << 21


def odd_primes(limit):
    """One byte per odd natural through the bound, emitting one small chunk at a time."""
    odd = np.ones((limit + 1) // 2, np.uint8)
    odd[0] = 0
    for p in range(3, isqrt(limit) + 1, 2):
        if odd[p // 2]:
            odd[p * p // 2 :: p] = 0
    for offset in range(0, len(odd), 1 << 18):
        positions = np.flatnonzero(odd[offset : offset + (1 << 18)])
        yield from (2 * (positions + offset) + 1).tolist()


def partner_lift(p, root, sign):
    """Lift 1+2^Q(4ℓ+sign) at its root modulo p by one exact multiple of p."""
    square = p * p
    residue = pow(2, Q, square)
    n = 1 + (4 * root + sign) * residue
    assert n % p == 0
    correction = -(n // p) * pow(4 * residue, -1, p) % p
    lifted = root + correction * p
    assert (1 + (4 * lifted + sign) * residue) % square == 0
    return p, root, lifted


def signed_sieve():
    """Sieve ℓ directly in two separate arrays, deriving roots by positive powering."""
    minus = np.ones(WIDTH, np.uint8)
    plus = np.ones_like(minus)
    minus[0] = plus[0] = 0
    minus_lifts = []
    plus_lifts = []
    total = 0
    for p in odd_primes(LIMIT):
        residue = pow(2, Q, p)
        inverse = pow(4 * residue, -1, p)
        left = (residue - 1) * inverse % p
        right = -(residue + 1) * inverse % p
        minus[left::p] = 0
        plus[right::p] = 0
        if p <= PARTNER_LIMIT and p % 8 != 1:
            minus_lifts.append(partner_lift(p, left, -1))
            plus_lifts.append(partner_lift(p, right, 1))
        total += 1
    assert total == 4_205_682
    return minus, plus, minus_lifts, plus_lifts


def require_zero(candidates, other):
    """Count first powers on the other side by subtracting every square occurrence."""
    for start in range(1, WIDTH, PAGE):
        block = candidates[start : start + PAGE]
        count = np.zeros(len(block), np.int16)
        for p, root, lifted in other:
            count[(root - start) % p :: p] += 1
            square = p * p
            count[(lifted - start) % square :: square] -= 1
        assert count.min() >= 0
        block[count == 0] = 0


def remove_powers(minus, plus):
    """Any common exponent must divide Q and be small enough for 3^exponent."""
    top = 4 * WIDTH - 3
    exponent = 2
    while 3**exponent <= top:
        if Q % exponent == 0:
            base = 3
            while (value := base**exponent) <= top:
                if value % 4 == 3:
                    minus[(value + 1) // 4] = 0
                else:
                    plus[(value - 1) // 4] = 0
                base += 2
        exponent += 1


def summarize(minus, plus):
    """Interleave only for the canonical bit digest, leaving arrays separate."""
    digest = sha256()
    both = 0
    for start in range(1, WIDTH, PAGE):
        left = minus[start : start + PAGE]
        right = plus[start : start + PAGE]
        both += int(np.count_nonzero(left & right))
        rows = np.column_stack((left, right))
        digest.update(np.packbits(rows, bitorder="little"))
    counts = int(minus.sum()), int(plus.sum())
    print(
        "Total, minus, plus, both and SHA-256",
        sum(counts),
        *counts,
        both,
        digest.hexdigest(),
    )
    return sum(counts), both, digest.hexdigest()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    begin = process_time()
    minus, plus, minus_lifts, plus_lifts = signed_sieve()
    trial, both, checksum = summarize(minus, plus)
    assert trial == 16_666_339
    assert (
        checksum == "9e16c9b7e2d960fec2552a518035a7bee746ad759ff729afad937ffd963d4188"
    )
    require_zero(minus, plus_lifts)
    require_zero(plus, minus_lifts)
    isolated, both, _ = summarize(minus, plus)
    assert both == 0
    remove_powers(minus, plus)
    clean, both, checksum = summarize(minus, plus)
    assert clean == 14_346_140 and both == 0
    assert (
        checksum == "077882e6ba8e8c6c56356002fbb2a56988283e5f845e4f588c59d037035cde07"
    )
    rss = getrusage(RUSAGE_SELF).ru_maxrss
    print(
        "Removed powers, CPU seconds, peak MiB",
        isolated - clean,
        process_time() - begin,
        rss / (2**20 if platform == "darwin" else 2**10),
    )
