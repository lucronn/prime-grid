"""Independent small-period optimization and two Mersenne applications."""

from math import gcd
import numpy as np
from flint import nmod_poly

from principal_factor_trace_rank import BASES
from principal_mersenne_sieve import BLOCK, FIRST, LENGTH, by_power, prime_slice, progressions
from principal_window import prime_table


def cost(labels):
    return sum(p-1 for p in labels) + len(labels) % 2


def divisors(factors, cap, position=0):
    """Enumerate all binary monic recurrence polynomials of a given period up to cap."""
    if position == len(factors):
        yield nmod_poly([1], 2)
        return
    factor, exponent = factors[position]
    for e in range(min(exponent, cap//factor.degree()) + 1):
        for tail in divisors(factors, cap - e*factor.degree(), position + 1):
            yield (factor**e)*tail


def sequence_rows(period, polynomial):
    """Row n of the linear map from initial state to answer at n, packed in an int."""
    relation = sum(int(c) << i for i, c in enumerate(polynomial))
    degree = polynomial.degree()
    current = int(degree > 0)
    rows = []
    for _ in range(period):
        rows.append(current)
        current <<= 1
        if current >> degree:
            current ^= relation
    assert current == int(degree > 0)
    return rows


def attainable(rows, units, labels):
    """Eliminate all unit constraints. Find the image on the exceptional indices."""
    pivots = {}
    for pos in units:
        row = rows[pos]
        while row:
            high = row.bit_length()
            if high not in pivots:
                pivots[high] = row
                break
            row ^= pivots[high]
    projected = []
    for p in labels:
        row = rows[p % len(rows)]
        for degree in sorted(pivots, reverse=True):
            if (row >> (degree-1)) & 1:
                row ^= pivots[degree]
        projected.append(row)
    masks = {0}
    for j in range(max((r.bit_length() for r in projected), default=0)):
        column = sum(((r >> j) & 1) << i for i, r in enumerate(projected))
        masks |= {mask ^ column for mask in masks}
    return masks


def finite():
    periods = [*range(3, 51), 63, 75, 90, 105, 126, 165, 189, 210]
    checked = systems = 0
    x = nmod_poly([0, 1], 2)
    for period in periods:
        labels = [p for p in prime_table(period) if p > 2 and period % p == 0]
        units = [i for i in range(period) if gcd(i, period) == 1]
        costs = {}
        cap = cost(labels)
        for polynomial in divisors((x**period + 1).factor()[1], cap):
            rows = sequence_rows(period, polynomial)
            systems += 1
            for mask in attainable(rows, units, labels):
                costs[mask] = min(costs.get(mask, cap + 1), polynomial.degree())
        for mask in range(1 << len(labels)):
            selected = [p for i, p in enumerate(labels) if (mask >> i) & 1]
            assert costs[mask] == cost(selected), (period, selected, costs[mask])
            checked += 1
    print("periods", len(periods), "polynomials", systems, "label sets", checked)


def applications():
    small = prime_table(91_800 - 32)[1:]
    assert all(pow(2, n, p) != 1 for p in BASES for n in small)
    assert (len(small), cost(small)) == (8865, 384_817_679)
    print("progression", len(small), cost(small))
    a, b = progressions(0), progressions(1)
    total = count = 0
    for start in range(0, LENGTH, BLOCK):
        size = min(BLOCK, LENGTH-start)
        pair = prime_slice(a, start, size) & prime_slice(b, start, size)
        p = FIRST + 2*(start + np.flatnonzero(pair))
        p = p[p % 4 == 3].astype(np.uint64)
        assert np.all(by_power(p, 1))
        total += int((p-1).sum())
        count += len(p)
    assert (count, total + count % 2) == (266_893, 111_343_733_042_471)
    print("first multiplier", count, total + count % 2)


if __name__ == "__main__":
    finite()
    applications()
