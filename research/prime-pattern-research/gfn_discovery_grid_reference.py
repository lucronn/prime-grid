"""Independent integer checks for the 5,350-key parity-grid screen."""

from contextlib import redirect_stdout
from functools import cache
from math import prod

from gmpy2 import powmod

from gfn_discovery_parity_grid import N, VARIABLE, axis, select
from gfn_strided_mask import PRIMES, WIDTH


START = 1 << 18
STEP = 2*N
RADIX = 1 << 87


def fold(iterable):
    """Fold integer words in order, starting at zero, with unsigned wraparound."""
    value = 0
    for word in iterable:
        value = ((value ^ int(word))*1099511628211) & ((1 << 64)-1)
    return value


def gate(start, length):
    """Count survivors of the odd-prime mask, then return all Euler passes."""
    live = bytearray([1])*length
    for p in PRIMES:
        first = (pow(-STEP, -1, p)-start) % p
        live[first::p] = bytes(len(range(first, length, p)))
    passing = []
    for offset, keep in enumerate(live):
        if keep:
            k = start+offset
            if powmod(2, N*k, 1+STEP*k) == 1:
                passing.append(k)
    return sum(live), passing


@cache
def _grid():
    # select() checks the original first-owner mask against its pinned digest.
    columns = axis()
    with redirect_stdout(None):
        rows = select(columns)
    fields = {index for _, triple in columns for index in triple}
    cube = prod(VARIABLE[index] for index in fields)**3
    return columns, rows, cube


def keys(k, multiplier):
    """Direct powers in column-then-row order, independent of the product graph."""
    if multiplier != 5 and not (multiplier == 1 and START <= k < START+WIDTH):
        raise ValueError("Use synthetic multiplier 5 outside the first 41-bit window")
    columns, rows, cube = _grid()
    q = 1+STEP*k
    left = [RADIX*pow(cube//x, N, q) % q for x, _ in columns]
    right = [-RADIX*pow(cube*multiplier*row.key, N, q) % q for row in rows]
    return left+right


def transfer():
    """Check true hits on just the first 8,192 positions of the known 41-bit band."""
    columns, rows, _ = _grid()
    multipliers = {row.d for row in rows}
    _, passing = gate(START, WIDTH)
    words = []
    for k in passing:
        q = 1+STEP*k
        powers = [pow(p, N, q) for p in VARIABLE]
        # A column prime exceeds 810 million. Any cofactor in this window
        # would fall below 8192, so the small-prime mask guarantees a unit.
        inverses = [pow(v, -1, q) for v in powers]
        factors = {d: pow(d, N, q) for d in multipliers}
        matches = {}
        for j, row in enumerate(rows):
            a, b = row.pair
            residue = powers[a]*powers[b]*factors[row.d] % q
            matches.setdefault(residue, []).append(j)
        for i, (x, (a, b, c)) in enumerate(columns):
            target = -inverses[a]*inverses[b]*inverses[c] % q
            for j in matches.get(target, ()):
                row = rows[j]
                if (row.unique >> i) & 1:
                    assert pow(x*row.key, N, q) == q-1
                    words.extend((k, i, j))
    return len(words)//3, fold(words)
