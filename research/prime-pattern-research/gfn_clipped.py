"""Distinct clipped shift-48 GFN products, direct controls and conditional cost."""

from decimal import Decimal as D, localcontext
from fractions import Fraction
from hashlib import sha256
from math import expm1, fsum, gcd, isqrt
from random import Random
from time import process_time

import gmpy2
import numpy as np
from flint import fmpz

import gfn_rectangle as rect
from gfn_bases import L, YEAR
from gfn_joint_quota import BAND, Terms
from structure import primes_through, progression_primes


SHIFT = 48
LOW = 77_137_917 << (53-SHIFT)
HIGH = 90_999_999 << (53-SHIFT)
LIVE = 6_151_504
AXES = 6626
PREVIOUS = D("124636.58")


def axes():
    left = [x for x in range(52450, 63551) if gcd(x, 6) == 1]
    right = [y for y in range(41810, 50591) if gcd(y, 6) == 1]
    assert len(left)+len(right) == AXES and left[0] > right[-1]
    return left, right


def powers():
    result = set()
    for base in range(5, isqrt(HIGH)+1, 2):
        if base % 3 == 0:
            continue
        value = base**2
        while value <= HIGH:
            if value >= LOW:
                result.add(value)
            value *= base
    return np.array(sorted(result), dtype="<u4")


def inventory(left, right):
    # Clip each row before multiplication. No out-of-bounds product is needed.
    data = []
    ys = np.array(right, dtype="<u4")
    for x in left:
        start = ys.searchsorted((LOW+x-1)//x)
        stop = ys.searchsorted(HIGH//x, side="right")
        data.append(ys[start:stop]*x)
    raw = np.concatenate(data)
    del data
    assert len(raw) == 7_342_047 and raw.min() >= LOW and raw.max() <= HIGH
    pairs = len(raw)
    raw.sort()
    keep = np.empty(len(raw), dtype=bool)
    keep[0] = True
    keep[1:] = raw[1:] != raw[:-1]
    ds = raw[keep]
    del raw
    distinct = len(ds)
    removed = powers()
    candidates = removed[removed <= ds[-1]]
    indices = ds.searchsorted(candidates)
    ds = np.delete(ds, indices[ds[indices] == candidates])
    digest = sha256(ds.tobytes()).hexdigest()
    print("Pairs, distinct, set aside, eligible, digest", pairs, distinct, distinct-len(ds), len(ds), digest)
    assert digest == "4ade744e0d76b07976217be7e194abe23e637fbf781e4b5cea56f2389e49174e"
    for d in (int(ds[0]), int(ds[-1])):
        bits = rect.width(d, 2, SHIFT)
        digits = rect.width(d, 10, SHIFT)
        print("Endpoint, digits, bits, mixed, plain", d, digits, bits, bits-SHIFT*L-1, SHIFT*L-1)
        assert digits >= 100_000_000 and bits <= rect.HEIGHT
        assert d < 1 << SHIFT and gcd(d, 6) == 1
    return ds, removed


def survivors(qs):
    """Return the ascending distinct D after the verified 32-bit screen."""
    left, right = axes()
    ds, removed = inventory(left, right)
    first = np.zeros(len(ds), dtype="<u4")
    xs = np.array(left, dtype="<u4")
    ys = np.array(right, dtype="<u4")
    multiplicity = np.zeros(len(ds), dtype=np.uint8)
    total = clipped = 0
    elapsed = 0.
    assert len(qs) == 44 and qs[0] > left[-1]
    for q in qs:
        start = process_time()
        hits = rect.join(left, right, q, SHIFT)
        elapsed += process_time()-start
        row, col = np.divmod(hits, len(right))
        values = xs[row]*ys[col]
        total += len(values)
        values = values[(values >= LOW) & (values <= HIGH)]
        clipped += len(values)
        marks = np.setdiff1d(values, removed)
        assert rect.direct(marks.astype(np.uint64), q, SHIFT).all()
        selected = ds.searchsorted(marks)
        assert np.array_equal(ds[selected], marks)
        first[selected[first[selected] == 0]] = (q-1) >> 23
        multiplicity[selected] += 1
    digest = sha256(first.tobytes()).hexdigest()
    print("Join CPU, total, clipped, unique hits, histogram", elapsed, total, clipped,
          int(multiplicity.sum()), np.bincount(multiplicity))
    print("First strikes", digest)
    assert digest == "d83c1ef4efd57d38223ffce5af9563e50f688d87372eafc6fea2df6cb8214b1d"
    live = ds[first == 0]
    assert len(live) == LIVE >= 5_500_000
    return live


def census(qs):
    live = survivors(qs)
    sample = Random(20261221457).sample(range(len(live)), 4096)
    return live[sample].astype(np.uint64)


def dependence(qs):
    # The base-five logarithm bounds every odd exponent and the sum of each row.
    assert 5**13 <= HIGH < 5**14
    neighbors = 0
    for p in primes_through(13**2):
        classes = min(13, p-1)
        if p > 13:
            count = 1
        else:
            # The width is maximal at the smallest possible p-free part, 5.
            floor_lo = int(gmpy2.iroot(LOW//5, p)[0])
            floor_hi = int(gmpy2.iroot(HIGH//5, p)[0])
            diameter = floor_hi+1-floor_lo
            count = (diameter+4)//3
            print("Prime, class cap, diameter cap, t count", p, classes, diameter, count)
        neighbors += classes*count
    positions = [q >> 23 for q in qs]
    assert min(positions) >= 512 and max(positions) < 1 << 17
    terms = [(2*k-1)**2 for k in positions]
    partial = fsum(1/x for x in terms)
    scale = 10**20
    # A second sum by integer ceilings gives an outward bound independently of summation order.
    upper = sum((scale+x-1)//x for x in terms)
    first = 2*(1 << 17)-1
    upper += (scale+first**2-1)//first**2 + (scale+2*first-1)//(2*first)
    assert partial < upper/scale < .00006
    assert neighbors*expm1(168*.00006)+1 < 100
    print("Neighbors, partial sum, sum ceiling, dispersion at .00006",
          neighbors, partial, upper/scale, neighbors*expm1(168*.00006)+1)
    refine(positions, terms, scale)


def refine(positions, terms, scale):
    """Bound the covariance by the actual index in the cyclic group of size 2k."""
    def support_count(limit, primes):
        if not primes:
            return 1
        p = primes[0]
        count = 0
        while limit >= p:
            limit //= p
            count += support_count(limit, primes[1:])
        return count

    others = primes_through(31)[3:]
    supports = [support_count(HIGH//5, others[:i]) for i in range(1, len(others)+1)]
    assert supports[-1] == 0
    # Each finite sum is < 168 * .00006 * 10^20, so dot products fit int64.
    weights = np.array([(scale+x-1)//x for x in terms], dtype=np.int64)
    orders = np.array(positions, dtype=np.int64)*2
    ratios = {}
    low_excess = Fraction(0)
    for g in range(2, 170):
        total = int((np.gcd(orders, g)-1) @ weights)
        for k in range(1 << 17, (1 << 17)+g):
            u = 2*k-1
            tail = (scale+u*u-1)//(u*u) + (scale+2*g*u-1)//(2*g*u)
            total += (gcd(g, 2*k)-1)*tail
        assert 0 <= total < scale
        ratios[g] = Fraction(total, scale-total)
        if g <= 13:
            classes = sum(gcd(j, g) == 1 for j in range(1, g))
            diameter = int(gmpy2.iroot(HIGH//5, g)[0])+1-int(gmpy2.iroot(LOW//5, g)[0])
            count = classes*((diameter+4)//3)-1
            low_excess += count*ratios[g]
    worst = max(range(14, 170), key=ratios.get)
    bound = 1+low_excess+(max(supports)-1)*ratios[worst]
    assert bound < Fraction(107, 100)
    print("Support caps, low index excess, worst g, excess bound, dispersion",
          supports, float(low_excess), worst, float(ratios[worst]), float(bound))


def divider():
    assert HIGH+(1 << 29)+(HIGH**2 >> 34)+1 < 1 << 32
    assert (1 << 61)//LOW < 1 << 32
    errors = (1 << 29)/LOW+HIGH/(1 << 34)
    assert errors < 1
    cases = corrections = overflow = recentered = 0
    for d in (LOW+1, 2_680_000_001, HIGH-1):
        half = d//2
        for w in (26, 27):
            base = 1 << w
            for j in (0, 1, 2, base//2, base-2, base-1, base):
                for delta in (-1, 0, 1):
                    m = j*d+delta
                    if not 0 <= m < d*base:
                        continue
                    top = (m >> w) >> (29-w)
                    guess = (top*((1 << 61)//d)) >> 32
                    rem = (m-guess*d) % (1 << 32)
                    fix = int(rem >= d)
                    assert (guess+fix, rem-fix*d) == divmod(m, d)
                    corrections += fix
                    cases += 1
        for a in (-half, -half+1, -1, 0, 1, half-1, half):
            for b in (-half, -half+1, -1, 0, 1, half-1, half):
                for carry in (-1, 0, 1):
                    h = a+b+carry
                    overflow += not -(1 << 31) <= h < 1 << 31
                    upper = (half-a) % (1 << 32)
                    lower = (half+a) % (1 << 32)
                    c = int(b+carry > upper)-int(-b-carry > lower)
                    assert -half <= h-c*d <= half
                    recentered += 1
    assert 0 < corrections < cases and overflow
    print("Loss ceiling, cases, corrections, centered, signed overflow", errors,
          cases, corrections, recentered, overflow)


def pricing():
    fast, fixed = rect.prices(SHIFT)
    unit = D(str(BAND))/(1 << 38)
    for law in (Terms(), Terms(2, .80, 1.10, 200, .99)):
        quotas = {b:rect.quota(b, law, LIVE) for b in range(70, 83)}
        print("Law", law)

        def costs(b, factor, percent, inputs=AXES):
            screening = factor*inputs*((1 << (b-23))-512)*unit
            primary = fast*quotas[b][0]*(100+percent)/100
            return (primary+screening+fixed)/YEAR

        for percent in (0, 1, 2):
            for factor in (1, 4, 16):
                total, b = min((costs(b, factor, percent), b) for b in quotas)
                n, before, score = quotas[b]
                print("Premium, units, bits, n, years", percent, factor, b, n, round(total, 4))
                if factor != 4 or percent != 1:
                    continue
                direct = min((costs(depth, 1, percent, LIVE), depth) for depth in quotas)
                base = costs(b, 0, percent)
                print("Primary, screen, fixed, direct best, direct same depth",
                      base-fixed/YEAR, total-base, fixed/YEAR, direct, costs(b, 1, percent, LIVE))
                print("Adjacent scores", before, score)
                for target in (PREVIOUS, rect.POOLED*D(".95"), rect.REFERENCE*D(".95")):
                    limit, depth = max(((target-costs(k, 4, 0))*YEAR*100/(fast*quotas[k][0]), k)
                                       for k in quotas)
                    print("Target, max premium %, depth", target, limit, depth)


def main():
    divider()
    qs = progression_primes(2*L, 1 << 40)
    assert len(qs) == 9748 and all(fmpz(q).is_prime() for q in qs)
    dependence(qs[44:])
    sample = census(qs[:44])
    rect.pilot(sample, qs[44:], SHIFT)
    with localcontext() as ctx:
        ctx.prec = 55
        pricing()


if __name__ == "__main__":
    main()
