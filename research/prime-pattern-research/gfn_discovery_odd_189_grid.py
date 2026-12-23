"""Product-table and one-shift supply checks for the 189-term square."""

from math import isqrt, prod

import numpy as np
from flint import arb, ctx

from gfn_discovery_odd_189 import R, K, S, H, bands, banks, guard, progression
from gfn_discovery_odd_strip import strip
from gfn_discovery_odd_supply import WIDTH, intervals, primes, roots, vector_power
from structure import progression_primes


def before(n):
    """Number of positive integers less than n and coprime to six."""
    return (n+4)//6 + n//6


def compressed(cap, ranges):
    """The two residue classes 1 and 5 occupy consecutive slots in pairs."""
    live = bytearray(before(cap*cap+1))
    for x in range(1, cap+1, 2):
        if x % 3 == 0:
            continue
        for start in (1, 5):
            products = range(x*start, x*cap+1, 6*x)
            first = x*start//3
            live[first:before(x*cap+1):2*x] = bytes([1])*len(products)
    totals = []
    for u, first, stop in ranges:
        count = 0
        while stop > 1:
            count += live.count(1, before(first), before(stop))
            first, stop = (first+1)//2, (stop+1)//2
        totals.append(count)
    return totals


def expanded(cap, ranges):
    """Second count on actual v values. Propagate each odd product to all doubles."""
    upper = max(stop for _, _, stop in ranges)
    live = np.zeros(upper, dtype=bool)
    for x in range(1, cap+1, 2):
        if x % 3:
            live[x*x:x*cap+1:2*x] = True
    live[::3] = False
    # Work in increasing, nonoverlapping dyadic intervals.
    span = 1
    while 2*span < upper:
        stop = min(4*span, upper)
        live[2*span:stop:2] = live[span:(stop+1)//2]
        span *= 2
    return [np.flatnonzero(live[first:stop]).astype(np.uint64)+first for _, first, stop in ranges]


def shallow_bound(ranges, positions):
    """Check all possible positions for the expanded table independently of the axes."""
    for p in progression_primes(2 << K, 1 << 24):
        if not roots(p, K, R):
            continue
        hits = 0
        for index, (u, _, _) in enumerate(ranges):
            values = positions[index]
            target = -pow(2, -(u << K), p) % p
            match = vector_power(values, R << K, p) == target
            for flag in (True, False):
                chosen = values[match == flag]
                assert len(chosen) > 0
                for v in (chosen[0], chosen[-1]):
                    assert (pow(int(v)**R << u, 1 << K, p) == p-1) == flag
            hits += int(np.count_nonzero(match))
            positions[index] = values[~match]
        count = sum(map(len, positions))
        print("Prime, new hits, left", p, hits, count)
        if count < 4_542_956:
            break


def bounded_ranges(q):
    ranges = bands(q, True)
    upper = []
    for u, first, stop in ranges:
        width = (stop-1)-first
        size = 1+isqrt(width**2//(stop-1))
        upper.append((size-size//3, size, u))
    print("Max per key with and without witness restriction, u", max(upper),
          "5350 keys", 5350*max(upper)[0])
    with ctx.workprec(192):
        root = (arb(2).log()*WIDTH/(R << (K+1))).exp()
        for factor in (10, 11):
            cap = int((root*factor/10).floor().unique_fmpz())
            first = compressed(cap, ranges)
            positions = expanded(cap, ranges)
            assert first == list(map(len, positions))
            print("Cap, distinct products across shifts, largest slice", cap, sum(first), max(first))
            if sum(first) >= 4_542_956:
                shallow_bound(ranges, positions)
            del positions


def axis_interval(q):
    k, u = 15, 71
    assert (u << (k-S+1)) % R == 1
    assert intervals(k, R, WIDTH) == strip(R, k)
    first, stop = next((a, b) for shift, a, b in bands(q, True, k) if shift == u)
    left, right = isqrt(first-1)+1, isqrt(stop-1)
    assert first <= left**2 < right**2 < stop
    assert guard(right**2, u, H+2, k)*100 < 99*q
    print("k=15, shift=71, v inclusive and axis inclusive", first, stop-1, left, right)
    return left, right


def candidates(first, last):
    """Factor a common interval and keep one key per signature, side and sign."""
    residual = np.arange(first, last+1, dtype=np.uint32)
    large = np.ones_like(residual)
    largest = np.zeros_like(residual)
    sides = np.zeros(len(residual), dtype=np.uint8)
    for index, p in enumerate(primes(12_000)):
        if p == 3:
            continue
        multiple = p
        while multiple <= last:
            stride = slice((-first) % multiple, None, multiple)
            residual[stride] //= p
            if p > 31:
                if multiple == p:
                    large[stride] *= p
                    sides[stride] |= 1 << (index % 2)
                    largest[stride] = p
                else:
                    sides[stride] |= 3
            multiple *= p
    squares = np.arange(1, 65537, dtype=np.uint64)**2 % 65537
    positive = np.zeros(65537, dtype=bool)
    positive[squares] = True
    tables = {}
    for side in (1, 2):
        for sign in (True, False):
            keys = {}
            for i in np.flatnonzero((residual == 1) & (sides == side)).tolist():
                v = first+i
                if positive[v % 65537] == sign:
                    keys.setdefault(int(large[i]), (int(largest[i]), v))
            tables[side, sign] = sorted(keys.values())
            print("Side, square sign, available, largest seed at rank 2675, 2800",
                  side, sign, len(keys), [p for p, v in tables[side, sign][2674:2800:125]])
    return tables


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable supply controls")
    product = prod(banks()["all"][:15])
    bounded_ranges(product)
    candidates(*axis_interval(product))
    progression(15)
