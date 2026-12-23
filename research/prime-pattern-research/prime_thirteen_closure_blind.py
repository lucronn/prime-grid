"""Check what eight visible primes reveal about a hidden progression."""

from collections import Counter
from hashlib import sha256
from math import gcd

from gmpy2 import is_prime

from prime_thirteen_directions import FIRST, STEP
from structure import primes_through

WIDTH = 536_838_145
DIVISORS = [(p, pow(STEP, -1, p)) for p in primes_through(719) if p > 13]
OFFSETS = (-8*STEP, 24*STEP, -6, 6, 4*STEP-6, 8*STEP+6, 12*STEP-6, 12*STEP+6)
BLOCKED = (-4, -3, -2, -1, 13, 14, 15, 16, 17, 18)


def screen(start, length):
    """One byte per entry, then use integer shifts to intersect the rows."""
    flags = bytearray([1])*length
    for p, inverse in DIVISORS:
        index = -start * inverse % p
        if start+index*STEP == p:
            index += p
        flags[index::p] = bytes(1+(length-index-1)//p)
    return flags, int.from_bytes(flags, "little")


def placements(panel):
    low, high = panel*WIDTH+1, (panel+1)*WIDTH
    for residue in range(STEP):
        # Each of these classes contains a required prime larger than 13.
        if any(gcd(residue+i, STEP) != 1 for i in (0, -6, 6)):
            continue
        start = low + (residue-low) % STEP
        length = 1+(high-start)//STEP
        center, main = screen(start, length)
        _, left = screen(start-6, length)
        _, right = screen(start+6, length)
        # Bit i*8 represents first seed x. A = x+8D.
        hits = main & (main >> (32*8))
        hits &= (left >> (8*8)) & (left >> (12*8)) & (left >> (20*8))
        hits &= (right >> (8*8)) & (right >> (16*8)) & (right >> (20*8))
        for i, flag in enumerate(hits.to_bytes(length, "little")):
            if flag:
                yield start+(i+8)*STEP, center[i+8:i+21]


def count(panel):
    groups = Counter()
    sites = Counter()
    marked = Counter()
    results = []
    for a, flags in placements(panel):
        selected = all(is_prime(a+delta) for delta in OFFSETS)
        primes = sum(is_prime(a+i*STEP) for i, live in enumerate(flags) if live)
        groups[selected] += 1
        sites[selected] += sum(flags)
        marked[selected] += primes
        if selected:
            blocked = not any(is_prime(a+row*STEP) for row in BLOCKED)
            results.append((a, primes, blocked))
    if panel == 0:
        assert (FIRST, 13, True) in results
    print("Panel", panel, "starts, surviving, prime, fraction")
    for key in (True, False):
        print(key, groups[key], sites[key], marked[key], marked[key]/sites[key])
    print("Matched distribution", sorted(Counter(n for a, n, ok in results).items()))
    print("All ten composite", sorted(Counter(n for a, n, ok in results if ok).items()))
    print("First empty", min((item for item in results if item[1] == 0), default=None))
    print("First empty with ten composite", min((a for a, n, ok in results if ok and not n),
                                                default=None))
    print("Most prime centers", sorted(results, key=lambda t: (-t[1], t[0]))[:3])
    print("Digest", sha256(repr(sorted(results)).encode()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for panel in (0, 17, 18):
        count(panel)
