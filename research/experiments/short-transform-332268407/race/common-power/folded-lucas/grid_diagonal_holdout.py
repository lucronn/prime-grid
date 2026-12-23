"""Check the rising diagonal winner and compare neighboring shifts on new integers."""

from functools import lru_cache
from math import gcd, isqrt, prod

import numpy as np

from grid_strip_holdout import BLOCK, CUTOFF, LAST, WIDTH, Score, small_primes

STEP = WIDTH - 1
CENTER = WIDTH // 2
SPAN = 150
START = 30_760 - 1 - STEP
WINNER = 33_070 - 30_760
SHIFTS = (2100, 2308, WINNER, 2312, 2520)
ROWS = 16_384
FIRST = ROWS + 1
PRIMES = tuple(small_primes(isqrt(1 + STEP * (FIRST + ROWS))))
INVERSES = [(p, pow(STEP, -1, p)) for p in PRIMES if STEP % p]


def signed_offsets():
    return range(START, START + SPAN)


def sieve(first, count, screened=False):
    """Prime flags for first + STEP * j, including any small prime itself."""
    assert first > 1
    flags = bytearray(count)
    if gcd(first, STEP) != 1:
        if first in PRIMES and STEP % first == 0:
            flags[0] = 1
        return flags, flags
    flags[:] = b"\x01" * count
    early = None
    for prime, inverse in INVERSES:
        if screened and early is None and prime > CUTOFF:
            early = flags.copy()
        start = (-first * inverse) % prime
        if first + start * STEP == prime:
            start += prime
        if start < count:
            flags[start::prime] = bytes(1 + (count - start - 1) // prime)
    return flags, early


def original():
    """Clip both bands in x at each common row. Include the center row once."""
    totals = [0, 0, 0]
    for z in signed_offsets():
        right = z + WINNER
        # x = CENTER + z - r, y = CENTER + r, n = 1 + |STEP*r + z|.
        lo = max(-CENTER, right - CENTER)
        hi = min(CENTER, z + CENTER)
        for sign, count in ((-1, -lo), (1, hi)):
            a, _ = sieve(1 + STEP + sign * z, count)
            b, _ = sieve(1 + STEP + sign * right, count)
            totals[sign + 1] += (int.from_bytes(a) & int.from_bytes(b)).bit_count()
        totals[1] += int(1 - z in PRIMES and 1 + right in PRIMES)
    print("Upper, center, lower, total", *totals, sum(totals))
    assert sum(totals) == 63_650


@lru_cache(maxsize=1600)
def fresh(offset):
    first = 1 + STEP * FIRST + offset
    assert LAST < first
    assert first + STEP * (ROWS - 1) <= 1 + STEP * (FIRST + ROWS)
    full, early = sieve(first, ROWS, True)
    return tuple(np.frombuffer(a, dtype=np.uint8).reshape(-1, BLOCK) for a in (full, early))


def holdout(shift):
    raw, screened = Score(), Score()
    block_sizes = np.full(ROWS // BLOCK, BLOCK)

    def count(flags):
        return flags.sum(axis=1, dtype=np.int64)

    used = set()
    for z in signed_offsets():
        for sign in (-1, 1):
            source = sign * z
            target = sign * (z + shift)
            used.update([source % STEP, target % STEP])
            a, early_a = fresh(source)
            b, early_b = fresh(target)
            eligible = early_a & early_b
            hits = count(a & b)
            assert not np.any((a & b) & ~eligible)
            raw.add(block_sizes, count(a), count(b), hits)
            screened.add(count(eligible), count(a & eligible), count(b & eligible), hits)
    assert len(used) == 4 * SPAN
    assert raw.eligible == 2 * SPAN * ROWS
    assert raw.hits == screened.hits
    if shift == WINNER:
        assert (screened.eligible, screened.picks, screened.positives, screened.hits,
                round(screened.expected, 6)) == (247341, 120410, 120015, 58268, 58406.277956)
    wheel = prod(p/(p-1) if shift % p == 0 else 1-1/(p-1)**2
                 for p, _ in INVERSES if p <= CUTOFF)
    raw.report(f"{shift} raw, wheel {wheel:.6f}")
    screened.report(f"{shift} screened")
    return screened


def mersenne_positions():
    assert STEP == 2 * (2**14 - 1)
    positions = {(2**r - 2) % STEP for r in range(1, 15) if gcd(r, 14) == 1}
    bands = {sign * (z + shift) % STEP for sign in (-1, 1)
             for z in signed_offsets() for shift in (0, WINNER)}
    assert positions.isdisjoint(bands)
    print("Mersenne offsets", sorted(positions))


if __name__ == "__main__":
    original()
    for gap in SHIFTS:
        holdout(gap)
    mersenne_positions()
