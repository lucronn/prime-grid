"""Check square products by trial division in the 180 original Jacobi classes."""
from bisect import bisect_left, bisect_right
from functools import cache, reduce
from io import StringIO
from itertools import combinations, combinations_with_replacement
from math import gcd, isqrt, prod
from operator import or_
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory

import numpy as np
from flint import fmpz

from prime_thirteen_clues_check import D, PERIOD, ROWS, TARGET, YES, divisors, required, units
from prime_thirteen_extra_check import GROUPS, signs

WHEEL = 17*19*23*29
COLUMNS = (1 << 13)-1
ORIGINAL = tuple((COLUMNS ^ (1 << i)) ^ mask for i, mask in enumerate(required(YES)))


def compile_check(work):
    binary = Path(work) / "product_trial"
    run(["clang++", "-std=c++17", "-O3", "-Wall", "-Wextra", "-Werror",
         Path(__file__).with_suffix(".cpp"), "-o", binary], check=True)
    return binary


@cache
def classes():
    table = np.zeros(PERIOD, dtype=np.uint32)
    for r, value in signs().items():
        table[r] = value
    residues = units(table, YES)
    assert len(residues) == 180
    bases = [int(r)*pow(WHEEL, -1, PERIOD) % PERIOD * WHEEL for r in residues]
    negative = table[1] ^ table
    for i in ROWS:
        row = (negative[(residues+i*D) % PERIOD] >> (12-i)) & COLUMNS
        assert (row == ORIGINAL[i]).all()
    return bases, negative


def inputs(limit, tests):
    bases, negative = classes()
    blocked = np.zeros(PERIOD, dtype=np.uint16)
    for i, mask in tests:
        # The tiny residue table encodes signs of signed gaps at position
        # 12 + gap. Shift these bits to the actual column numbers.
        parity = np.bitwise_count((negative >> (12-i)) & mask) & 1
        blocked[parity != 0] |= 1 << i
    primes = divisors(max(2039, isqrt(limit+12*D)))
    lines = StringIO()
    print(limit, len(primes), file=lines)
    print(*bases, file=lines)
    for p in primes:
        print(p, pow(-D, -1, p), blocked[p % PERIOD], file=lines)
    return lines.getvalue()


def evidence(start, factors):
    """Reconstruct exponents and evaluate the actual columns at each prime."""
    remaining = [start+i*D for i in ROWS]
    rows = [[] for _ in ROWS]
    for p in factors:
        i = start*pow(-D, -1, p) % p
        assert i < 13 and remaining[i] % p == 0
        exponent = 0
        while remaining[i] % p == 0:
            remaining[i] //= p
            exponent += 1
        rows[i].append((p, exponent))
    result = []
    for i, row in enumerate(rows):
        if remaining[i] != 1:
            assert remaining[i]**2 > start+12*D
            row.append((remaining[i], 1))
        assert prod(p**e for p, e in row) == start+i*D
        local = []
        jacobi = 0
        for p, e in row:
            negatives = sum(1 << j for j in ROWS if j != i
                            and pow(start+j*D, p//2, p) == p-1)
            local.append((p, e, negatives))
            if e % 2:
                jacobi ^= negatives
        assert jacobi == ORIGINAL[i]
        result.append(tuple(local))
    return tuple(result)


def check(limit, selected, *, products=(), binary=None):
    """Return other starts through limit and 13 rows of (prime, exponent, negative bits).

    The single clues use the usual 66-bit order. Each product (i, mask)
    uses zero-based row i and bit j for a factor from zero-based column j.
    All these products must be squares on the original. Only starts in
    the original's 180 classes are tested, even for weaker clue sets.
    """
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    assert 0 < limit <= 10**14-12*D and 0 <= selected < 1 << len(GROUPS)
    if binary is None:
        with TemporaryDirectory() as work:
            return check(limit, selected, products=products, binary=compile_check(work))
    tests = [(i, 1 << j) for k, ((i, j), *_) in enumerate(GROUPS) if selected & (1 << k)]
    tests.extend(products)
    for i, mask in tests:
        assert i in ROWS and 0 < mask <= COLUMNS and not mask & (1 << i)
        assert (mask & ORIGINAL[i]).bit_count() % 2 == 0
    output = run([binary], input=inputs(limit, tests), text=True, stdout=PIPE, check=True)
    hits = {}
    for line in output.stdout.splitlines():
        start, *factors = map(int, line.split())
        assert 1 <= start <= limit and start not in hits
        rows = evidence(start, factors)
        # A prime larger than sqrt(max row) can occur only once. A
        # negative product there would force a smaller rejecting prime.
        assert all((neg & mask).bit_count() % 2 == 0
                   for i, mask in tests for p, e, neg in rows[i])
        hits[start] = rows
    assert (TARGET in hits) == (TARGET <= limit)
    hits.pop(TARGET, None)
    return dict(sorted(hits.items()))


def packed_columns(starts):
    """One original sign bit, then a block of start bits per distinct factor index."""
    columns = [[(ORIGINAL[i] >> j) & 1 for j in ROWS] for i in ROWS]
    for position, start in enumerate(starts):
        assert start > 0 and start != TARGET and gcd(start, D) == 1
        for i in ROWS:
            n = start+i*D
            factors = fmpz(n).factor()
            assert prod(p**e for p, e in factors) == n
            for index, (prime, _) in enumerate(factors):
                assert prime.is_prime()
                p = int(prime)
                bit = 1 << (1+position+len(starts)*index)
                for j in ROWS:
                    if i != j and pow(start+j*D, p//2, p) == p-1:
                        columns[i][j] |= bit
    return columns


def product_sets(width, i, columns, window):
    """XOR column signatures first. A failed prime is sufficient to reject a start."""
    vectors = [(columns[j] << 1) | ((window >> j) & 1) for j in ROWS if j != i]
    pairs = {a ^ b for a, b in combinations(vectors, 2)}
    span = {0}
    for v in vectors:
        span |= {m ^ v for m in span}
    # Every signed gap factors over -1, 2, 3, 5, 7, 11, 13.
    assert pairs <= span and len(span) <= 128
    block = (1 << width)-1
    rejects = {}
    for m in span:
        if m & 3:  # negative on the original or on the given window
            continue
        bits = m >> 2
        failed = 0
        while bits:
            failed |= bits & block
            bits >>= width
        rejects[m] = failed
    singles = reduce(or_, (rejects[v] for v in vectors if v in rejects), 0)
    two = {rejects[m] for m in pairs if m in rejects}
    return singles, two, set(rejects.values())


def union_possible(target, rows, count):
    """Enumerate row multisets, then all attainable uncovered sets on those rows."""
    if not target:
        return True
    options = [{v & target for v in row} - {0} for row in rows]
    options = [row for row in options if row]
    reach = [reduce(or_, row) for row in options]
    if reduce(or_, reach, 0) != target:
        return False
    # Repeating a test pads every shorter nonempty solution to exactly count.
    for chosen in combinations_with_replacement(range(len(options)), count):
        suffix = [0]*(count+1)
        for k in reversed(range(count)):
            suffix[k] = suffix[k+1] | reach[chosen[k]]
        if suffix[0] != target:
            continue
        left = {target}
        for k, row in enumerate(chosen):
            # Drop a partial choice if the remaining rows cannot cover its misses.
            left = {miss & ~v for miss in left for v in options[row]
                    if not miss & ~(v | suffix[k+1])}
            if not left:
                break
            if 0 in left:
                return True
    return False


def upper_bound(starts, windows, queries):
    """Verify inclusive (cutoff, extra product count, pairs only) bounds by witnesses.

    Each supplied orientation must admit some rival no later than the cutoff,
    even using all its allowed single cells and any selection of extra products.
    Map each query to the exact set of patterns reaching the cutoff.
    Return the number of orientation × query checks.
    """
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    starts = sorted(set(map(int, starts)))
    assert starts and windows and queries
    columns = packed_columns(starts)
    _, negative = classes()

    @cache
    def responses(i, mask):
        return product_sets(len(starts), i, columns[i], mask)

    checked = 0
    for expected, orientations in windows.items():
        assert orientations
        for rank, d, direction, power in orientations:
            masks = []
            for i in ROWS:
                # d_i is even, so knowing S^N mod D determines d_i^N S^N mod 4D.
                multiplier = int(d+36+direction*6*(i-6))
                assert direction in (-1, 1) and multiplier % 2 == 0
                modulus = (1+pow(multiplier, 1 << 21, PERIOD)*int(power)) % PERIOD
                assert gcd(modulus, D) == 1
                masks.append((int(negative[modulus]) >> (12-i)) & COLUMNS)
            observed = sum(1 << k for k, ((i, j), *_) in enumerate(GROUPS)
                           if not masks[i] & (1 << j))
            assert observed == expected
            rows = [responses(i, masks[i]) for i in ROWS]
            rejected = reduce(or_, (r[0] for r in rows))
            for (cutoff, count, pairs_only), winners in queries.items():
                through = (1 << bisect_right(starts, cutoff))-1
                options = [pairs if pairs_only else span for _, pairs, span in rows]
                assert not union_possible(through & ~rejected, options, count), (
                    rank, d, direction, power, cutoff, count, pairs_only)
                before = (1 << bisect_left(starts, cutoff))-1
                assert union_possible(before & ~rejected, options, count) == (expected in winners)
                checked += 1
    return checked
