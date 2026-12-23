"""Exact small-period checks and likelihood bounds for observations at translated outputs."""

from collections import Counter
from fractions import Fraction as Ratio
from itertools import product
from math import prod

from flint import arb, ctx

from structure import primes_through


STEP = 1 << 22
RANKS = 3_603_715
GRID = 536_838_144
HEIGHT = 335_544_320
SCALE = 1 << 64


def distances(raw, safe):
    total = raw.total()
    kept = safe.total()
    differences = {x: Ratio(safe[x], kept) - Ratio(raw[x], total) for x in raw}
    tv = sum(map(abs, differences.values()))/2
    chi = sum(d*d*total/raw[x] for x, d in differences.items())
    return tv, chi


def local_tests():
    moduli = (13, 17)
    shifts = (-1, 1, 2, 3)
    raw, safe, adaptive, conditioned = (Counter() for _ in range(4))
    by_mask = [0]*16
    for b in range(prod(moduli)):
        f = b*b+1
        hits = tuple((f+r) % q == 0 for q in moduli for r in shifts)
        survive = all(f % q for q in moduli)
        raw[hits] += 1
        safe[hits] += survive
        mask = sum(1 << j for j in range(4) if not hits[j] and not hits[4+j])
        # Scale P(mask | safe) - P(mask) by the two denominators.
        by_mask[mask] += prod(moduli)*survive - prod(q-2 for q in moduli)
        answers = []
        for index, r in ((0, 1), (1, None), (0, None), (0, 1),
                         (1, -1), (0, None), (1, 1), (1, None)):
            if r is None:
                r = 2+answers[-1]
            answers.append((f+r) % moduli[index] == 0)
        key = tuple(answers)
        adaptive[key] += 1
        conditioned[key] += survive
    assert safe.total() == 165
    assert distances(raw, safe) == (Ratio(172, 2431), Ratio(461, 16335))
    _, adaptive_chi = distances(adaptive, conditioned)
    assert adaptive_chi == Ratio(198082, 18866925)
    upper = Ratio(1)
    for q, m in zip(moduli, (3, 4), strict=True):
        a, b = Ratio(2, q), Ratio(2*m, q)
        upper *= 1+a*a*b/((1-a)**2*(1-b))
    assert adaptive_chi <= upper-1

    # A monotone Boolean truth table contains all upward edges from its 1s.
    edges = [(i, i | bit) for i in range(16) for bit in (1, 2, 4, 8) if not i & bit]
    monotone = strict = 0
    for table in range(1 << 16):
        if any((table >> i)&1 and not (table >> j)&1 for i, j in edges):
            continue
        diff = sum(by_mask[i] for i in range(16) if (table >> i)&1)
        assert diff <= 0
        monotone += 1
        strict += diff < 0
    assert (monotone, strict) == (168, 150)
    print("Monotone rules, strictly smaller, adaptive chi squared", monotone, strict, adaptive_chi)


def early_cover():
    """Upper-cover possible q, independent of any candidate or campaign outcomes."""
    small = [(p, -pow(STEP, -1, p) % p) for p in primes_through(65536)[1:]]
    assert len(small) == 6541
    counts = {1: 0, 2: 0}
    costs = {1: 0, 2: 0}
    width = 1024
    for low in range(1 << 20, 1 << 29, 1 << 22):
        size = min(1 << 22, (1 << 29)-low)
        alive = bytearray([1])*size
        for p, offset in small:
            start = (offset-low) % p
            alive[start::p] = bytes((size-1-start)//p+1)
        for i in range(0, size, width):
            k = low+i
            count = alive.count(1, i, i+width)
            for d in (1, 2):
                if d*k < 1 << 29:
                    counts[d] += count
                    costs[d] += count*((SCALE-1)//(d*k-1)+1)
    assert (counts[2], costs[2]) == (27_173_493, 5_213_974_095_319_780_974)
    print("Covered progression counts and scaled upper sums", counts, costs)
    return costs


def bound(k, d, m, reciprocal_fraction, early):
    """Bound conditional lift using a product of one-sided exponential moments."""
    start = max(k, (1 << 29)//d) if m == GRID else k
    assert d*(start-1) > m
    first = arb(early[d])/SCALE if start > k else arb(0)
    u = arb(m)/(d*(start-1))
    b = arb(1)/(d*start-1)
    # Integral from start-1 of the variance bound, in units of b squared.
    mass = (d*start**2)*(-u-(-u).log1p())/m
    log_n = arb(reciprocal_fraction).log()
    # Any s >= b works. Bisection only tunes the price, not its validity.
    left, right = arb(0), arb(8)
    for _ in range(40):
        s = (left+right)/2
        if mass*(1+(s-1)*s.exp()) < log_n:
            left = s
        else:
            right = s
    assert s > b
    log_bound = first + b*(log_n+mass*(s.expm1()-s))/s
    return log_bound.expm1()


def main():
    local_tests()
    early = early_cover()
    with ctx.workprec(256):
        for bits, d, m in product((42, 82), (2, 1), (12, 168, GRID)):
            k = (1 << bits)//STEP
            quarter, best = [bound(k, d, m, n, early) for n in (4, RANKS)]
            assert 0 < quarter < best
            print("Bits, d, shifts, excess at quarter and one rank",
                  bits, d, m, quarter.str(10), best.str(10))
            if bits == 82:
                feasible = (arb(m*(HEIGHT//bits))/(d*k-1)).expm1()
                print("Excess for bounded records", feasible.str(10))
                assert best < feasible < arb(".002")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the small-period and pricing checks")
    main()
