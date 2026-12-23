"""Construct and count square and twice-square generalized Fermat radices.

The geometry uses no candidate labels. If a prime r divides C^N+1 with
N=2^21, C has order 2N modulo r. In particular 2 is a square modulo r.
Both C=A^2 and C=2*A^2 are then squares modulo r, forcing 4N | r-1.
This supplies one extra bit of divisor spacing over an unrestricted C.
"""

from argparse import ArgumentParser
from bisect import bisect_right
from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from heapq import heapify, heappop, heappush
from itertools import combinations
from math import isqrt, prod
from struct import pack
from typing import NamedTuple

from gfn_discovery_parity_check import HIGH, LOW, N, RATIO
from gfn_discovery_parity_grid import T, VARIABLE


class Row(NamedTuple):
    p: int
    q: int
    m: int
    key: int
    raw: int
    unique: int


def decomposition(value):
    """Recover the unique k in {1,2} and h with value = k*h^2."""
    h = isqrt(value)
    if h*h == value:
        return 1, h
    h = isqrt(value//2)
    assert 2*h*h == value
    return 2, h


def largest_factors(limit):
    largest = [0]*(limit+1)
    for p in range(2, limit+1):
        if not largest[p]:
            for n in range(p, limit+1, p):
                largest[n] = p
    return largest


def axis(ncols, cap, minimum):
    """The first ncols smooth y = l*d², ordered by y, starting at minimum²."""
    upper = minimum + 8*ncols
    largest = largest_factors(upper)
    values = sorted(l*d*d for l in (1, 2) for d in range(minimum//2, upper+1)
                    if d % 3 and largest[d] <= cap and l*d*d >= minimum**2)
    if len(values) < ncols or values[ncols-1] > upper**2:
        raise ValueError("insufficient smooth keys in the search range")
    return values[:ncols]


def rotation(p, q):
    """The three unaligned fields fit the existing rotated octet's prime list."""
    return tuple(r for r in VARIABLE[:5] if r not in (p, q))[:3]


def eligible(columns):
    """Both axes can contain odd keys. A usable product must be even."""
    even = sum(1 << j for j, y in enumerate(columns) if y % 2 == 0)
    for p, q in combinations(VARIABLE, 2):
        s = p*q*prod(rotation(p, q))
        upper = min(HIGH, isqrt(T*s//RATIO))
        for k in (1, 2):
            factor = k*(p*q)**2
            first = isqrt((LOW-1)//factor//columns[-1])+1
            last = isqrt(upper//factor//columns[0])
            for h in range(first, last+1):
                if h % 3 == 0:
                    continue
                m = k*h*h
                x = m*(p*q)**2
                lo = bisect_right(columns, (LOW-1)//x)
                hi = bisect_right(columns, upper//x)
                mask = (1 << hi) - (1 << lo)
                if x % 2:
                    mask &= even
                if mask:
                    yield -mask.bit_count(), m, p, q, mask


def geometry(nrows=2675, ncols=3000, cap=2017, minimum=50500):
    """Select the row with the largest fresh gain, breaking ties by m,p,q."""
    columns = axis(ncols, cap, minimum)
    values = set(columns)

    @cache
    def duplicate(earlier, current):
        # If current*y = earlier*z, the same p,q give identical parity and
        # height restrictions. Thus z necessarily qualified on the older row.
        return sum(1 << j for j, y in enumerate(columns)
                   if current*y % earlier == 0 and current*y//earlier in values)

    heap = list(eligible(columns))
    heapify(heap)
    previous = defaultdict(list)
    rows = []
    while heap and len(rows) < nrows:
        score, m, p, q, mask = heappop(heap)
        fresh = mask
        for old in previous[p, q]:
            fresh &= ~duplicate(old, m)
        if not fresh:
            continue
        actual = -fresh.bit_count()
        if actual != score:
            # Cached gains are upper bounds. Requeue to resolve ties exactly.
            assert score < actual
            heappush(heap, (actual, m, p, q, mask))
            continue
        rows.append(Row(p, q, m, m*(p*q)**2, mask, fresh))
        previous[p, q].append(m)

    if len(rows) != nrows:
        raise ValueError("too few nonempty rows")
    return rows, columns


def audit(rows, columns):
    """Direct distinct-product counts grouped by the unique large prime pair."""
    assert len(set(columns)) == len(columns) and len(set(r.key for r in rows)) == len(rows)
    assert all((r-1) % (2*N) for r in VARIABLE[:5])
    assert all(y % 3 and decomposition(y)[1] < min(VARIABLE) for y in columns)
    even = sum(1 << j for j, y in enumerate(columns) if y % 2 == 0)
    digest = sha256()
    for y in columns:
        digest.update(pack("<Q", y))
    groups = defaultdict(list)
    field_set = set()
    mask_bytes = (len(columns)+7)//8
    for row in rows:
        p, q = row.p, row.q
        assert p > q and p in VARIABLE and q in VARIABLE
        assert row.m % 3 and decomposition(row.m)[1] < min(VARIABLE)
        assert row.key == row.m*(p*q)**2
        # Any p,q outside the five largest fields are aligned by construction.
        unaligned = rotation(p, q)
        assert len({p, q, *unaligned}) == 5
        bound = p*q*prod(unaligned)*T
        assert row.unique and not row.unique & ~row.raw
        assert not row.key % 2 or not row.raw & ~even
        left = (row.raw & -row.raw).bit_length()-1
        right = row.raw.bit_length()-1
        assert LOW <= row.key*columns[left]
        top = row.key*columns[right]
        assert top <= HIGH and RATIO*top*top <= bound
        groups[p, q].append(row)
        field_set.update((p, q))
        digest.update(pack("<III", p, q, row.m))
        for mask in (row.raw, row.unique):
            digest.update(mask.to_bytes(mask_bytes, "little"))

    # All h,d factors are below the smallest field. Equality of radices
    # requires equal p,q, then equality of the remaining small factor m*y.
    total = 0
    for group in groups.values():
        seen = set()
        for row in group:
            left = (row.raw & -row.raw).bit_length()-1
            right = row.raw.bit_length()
            multiplier = row.m
            unrestricted = row.key % 2 == 0
            products = {multiplier*y for y in columns[left:right] if unrestricted or y % 2 == 0}
            assert len(products) == row.raw.bit_count()
            before = len(seen)
            seen.update(products)
            assert len(seen)-before == row.unique.bit_count()
        total += len(seen)
    assert total == sum(r.unique.bit_count() for r in rows)
    print("Raw, distinct, repetitions", sum(r.raw.bit_count() for r in rows),
          total, sum(r.raw.bit_count() for r in rows)-total)
    print("Aligned fields, pairs, maximum rows per pair", len(field_set), len(groups),
          max(map(len, groups.values())))
    print("Row multipliers", sorted(Counter(r.m for r in rows).items()))
    print("Ordered geometry SHA-256", digest.hexdigest())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--rows", type=int, default=2675)
    parser.add_argument("--columns", type=int, default=3000)
    parser.add_argument("--cap", type=int, default=2017)
    parser.add_argument("--minimum", type=int, default=50500)
    opt = parser.parse_args()
    rows, columns = geometry(opt.rows, opt.columns, opt.cap, opt.minimum)
    print("Rows, columns, cap, minimum", opt.rows, opt.columns, opt.cap, opt.minimum)
    atoms = {2}
    roots = {decomposition(y)[1] for y in columns}
    roots.update(decomposition(r.m)[1] for r in rows)
    largest = largest_factors(max(roots))
    for value in roots:
        while value > 1:
            atoms.add(largest[value])
            value //= largest[value]
    print("Small prime support, largest", len(atoms), max(atoms))
    audit(rows, columns)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable geometry checks")
    main()
