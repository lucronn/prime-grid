"""Independent ordinary-grid replay of selected square tests, at unit starts."""
from functools import cache
from math import gcd, isqrt

from prime_thirteen_clues_check import (
    D, PERIOD, ROWS, TARGET, YES, divisors, groups, positive_mask,
)

BEST = 0x29304288382030585
GROUPS = groups(YES)


@cache
def signs():
    """Each bit at position 12 + gap represents a positive Jacobi sign."""
    table = {n: positive_mask(n) for n in range(1, PERIOD, 2) if gcd(n, D) == 1}
    assert len(table) == 23_040
    return table


def candidates(limit, residues, needed, primes, table):
    """Cross out arithmetic progressions on the block number for each residue."""
    # Only a speed filter. A prime p blocks row i iff it divides
    # r + block*PERIOD + i*D and rejects some selected gap of that row.
    screens = []
    for p in primes:
        if p > 1600:
            break
        offsets = [i*D for i, mask in enumerate(needed) if mask & ~table[p]]
        if offsets:
            screens.append((p, pow(-PERIOD, -1, p), offsets))
    for r in residues:
        if r > limit:
            continue
        blocks = 1 + (limit-r)//PERIOD
        possible = bytearray(b"\1")*blocks
        for p, inverse, offsets in screens:
            for offset in offsets:
                first = (r+offset)*inverse % p
                possible[first::p] = bytes((blocks+p-1-first)//p)
        block = possible.find(1)
        while block >= 0:
            yield r+block*PERIOD
            block = possible.find(1, block+1)


def failures(a, needed, primes, table):
    """Trial-divide the surviving rows, including every large final cofactor."""
    bad = []
    for i, mask in enumerate(needed):
        n = a+i*D
        valid = table[1]
        for p in primes:
            if p*p > n:
                break
            if n % p:
                continue
            valid &= table[p % PERIOD]
            if mask & ~valid:
                return None
            while n % p == 0:
                n //= p
        # n is now one or prime. Every gap times D is coprime to the row,
        # so roots at each odd prime lift to every power of that prime.
        valid &= table[n % PERIOD]
        if mask & ~valid:
            return None
        bad.append(table[1] ^ valid)
    # Check that all concrete choices in a group give the same answer.
    losses = 0
    for k, group in enumerate(GROUPS):
        values = {bool(bad[i] & (1 << (12+j-i))) for i, j in group}
        assert len(values) == 1
        if values.pop():
            losses |= 1 << k
    return losses


def check(limit, *, selected=BEST):
    """Return (start, all 66 failure bits) through limit, omitting the original."""
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    assert len(GROUPS) == 66 and 0 <= selected < 1 << len(GROUPS)
    assert limit >= 1
    needed = [0 for _ in ROWS]
    for k, ((i, j), *_) in enumerate(GROUPS):
        if selected & (1 << k):
            needed[i] |= 1 << (12+j-i)
    table = signs()
    residues = [r for r in table if all(
        not (mask & ~table[(r+i*D) % PERIOD]) for i, mask in enumerate(needed))]
    assert len(residues) >= 180
    if selected & BEST == BEST:
        assert len(residues) == 180
    primes = divisors(isqrt(limit+12*D))
    matches = []
    for a in candidates(limit, residues, needed, primes, table):
        assert 1 <= a <= limit and gcd(a, D) == 1
        losses = failures(a, needed, primes, table)
        if losses is not None:
            assert losses & selected == 0
            matches.append((a, losses))
    assert ((TARGET, 0) in matches) == (limit >= TARGET)
    return sorted((a, losses) for a, losses in matches if a != TARGET)
