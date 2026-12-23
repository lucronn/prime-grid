"""One centered block of exactly n signed addresses per draw."""

from array import array
from bisect import bisect_right
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt
from time import process_time

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied import power_bound
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import K, SCALE, ceiling, up
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelglobalpair import DENSITY, LEVEL, LOSS, coefficient

PAIR_FACTOR = F(65537, 65536)**2
INPUT_BITS = 2*K-111490646
SECONDS = (15612801, 17612443)


def rectangle(i, a, b):
    slices, grid = 1 << a, 1 << b
    low = isqrt(max(0, 2*i*i-slices*slices)*grid*grid)//slices
    high = up((i+1)*grid, slices)
    return low, high


def cumulative(a, b):
    result = array("Q")
    total = 0
    for i in range(1 << a):
        low, high = rectangle(i, a, b)
        assert 0 <= low < high <= 65536
        total += high-low
        result.append(total)
    return result


def unrank(table, value):
    i = bisect_right(table, value)
    start = table[i-1] if i else 0
    return i, value-start


@dataclass(frozen=True)
class Price:
    a: int
    b: int
    n: int
    draws: int
    area: F
    first: int
    pair: int
    false: int
    before: int
    floor: int

    @property
    def calls(self):
        return self.draws+(self.n-1).bit_length()


def price(a, b, n, area, level=LEVEL):
    density_lo = F(DENSITY, SCALE)
    density_hi = F(DENSITY+3360, SCALE)
    first = F(9*n, 4)/(density_hi*area*(2*K+1)*F(693147181, 10**9))
    first *= (1-F(1, 1 << 256))*(1-F(1, 1 << 128))
    pair = coefficient(level)*PAIR_FACTOR*n*(n-1)+F(1, 1 << 256)
    false = F(9*n, 4)*F(3272, 1000)*F(354, 10**8)/(density_lo*area*(2*K-452)*F(693147180, 10**9))
    lower = int(first*SCALE)
    upper, bad = ceiling(pair), ceiling(false+F(1, 1 << 80))
    gain = lower-upper
    assert gain > 0

    def success(m):
        return SCALE-power_bound(SCALE-gain, m, SCALE, True)-m*bad-LOSS

    lo, hi = 0, 256
    assert success(hi) >= SCALE//2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if success(mid) >= SCALE//2:
            hi = mid
        else:
            lo = mid
    assert success(lo) < SCALE//2 <= success(hi)
    assert gain*power_bound(SCALE-gain, lo, SCALE, False) > bad*SCALE
    return Price(a, b, n, hi, area, lower, upper, bad, success(lo), success(hi))


def report(label, p):
    print(label, (p.a, p.b, p.n), str(p.area), p.draws, p.calls,
          *(float(x/SCALE) for x in (p.first, p.pair, p.false, p.before, p.floor)))


def scan():
    plans = []
    for a, b in ((10, 16), (12, 16), (14, 16), (16, 16), (12, 12), (14, 14)):
        begin = process_time()
        table = cumulative(a, b)
        elapsed = process_time()-begin
        area = F(2*table[-1], 1 << (a+b))
        assert F(623, 1000) < area < F(63, 100)
        for i, end in enumerate(table):
            start = table[i-1] if i else 0
            assert unrank(table, start) == (i, 0)
            assert unrank(table, end-1) == (i, end-start-1)
        print("Table", a, b, table[-1], len(table)*table.itemsize, round(elapsed, 6))
        ns = range(30, 65) if b == 16 else (44,)
        group = [price(a, b, j << 12, area) for j in ns]
        plans.extend(group)
        report("Grid", min(group, key=lambda p: (p.calls, -p.floor)))
    best = min(plans, key=lambda p: (p.calls, p.a, -p.floor))
    print("Registered, ties", len(plans), sum(p.calls == best.calls for p in plans))
    report("Best", best)
    report("Lower level", price(best.a, best.b, best.n, best.area, 82800000))
    report("Power of two", min((p for p in plans if p.n == 131072), key=lambda p: (p.calls, p.a)))
    print("Call seconds", *(t/best.calls for t in SECONDS))
    print("Wheel digits", best.draws*3352)
    # The rank population is below 2^(2K-d)/n.
    print("Random bits", best.draws*(INPUT_BITS-(best.n.bit_length()-1)+128))


if __name__ == "__main__":
    scan()
