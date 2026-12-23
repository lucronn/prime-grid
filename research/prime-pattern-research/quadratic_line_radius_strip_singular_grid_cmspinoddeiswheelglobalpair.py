"""Directed whole-row pricing with a variable width and the global pair level."""

from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryoccupied import power_bound
from quadratic_line_radius_strip_singular_grid_cmspinoddeisunaryprice import K, SCALE, base_survival, ceiling, up

SLICES = 4096
LEVEL = 82_820_000
SPLIT, INERT = base_survival()
DENSITY = SPLIT*INERT//SCALE
HEIGHTS = (F(175, 1024), F(702, 4096), F(2809, 16384))
GAMMA = F(6232*6931, 2*10**8)
ODD_TAIL = F(1197660572, 10**9)
LOSS = ceiling(F(2, 1000))


def bins(q, r):
    """Each yield covers all credited first positions and all partners in a slice."""
    a, b = r.numerator, r.denominator
    unit = b*SLICES
    radius = q*unit
    for index in range(SLICES):
        lo = q*(a*SLICES+(b-a)*index)
        hi = lo+q*(b-a)
        outer = 1+isqrt(2*hi*hi-1)//unit
        inner = isqrt(max(0, 2*lo*lo-radius**2))//unit
        middle = max(lo//unit, isqrt(max(0, 18*lo*lo-2*radius**2))//(3*unit))
        last = max(4*lo//(3*unit), (3*lo-a*q*SLICES)//(2*unit))
        widths = (up(hi, unit)-inner, up(4*hi, 3*unit)-middle, max(0, outer-last))
        assert min(widths) >= 0
        yield sum(2*up(2*m, 3) for m in widths), 2*up(2*outer, 3)


def coefficient(level):
    return 2*(ODD_TAIL*SCALE/(GAMMA*(level-40)*SPLIT))**2


def estimates(q, r, level):
    mass = F(11, 9)-F(2, 1 << 128)
    low, high = F(DENSITY, SCALE), F(DENSITY+3360, SCALE)
    assert ((r.denominator-r.numerator)*q) % 3 == 0
    assert (3-r)**2 > 8 and low > F(1, 8)
    first = (1-F(1, 1 << 256))*3*q*mass/(2*(1-r)*high*(2*K+1)*F(693147181, 10**9))
    false = 3*q*8*F(354, 10**8)/(2*(1-r)*low*(2*K-452)*F(693147180, 10**9))
    cross = sum(c*(m-1) for c, m in bins(q, r))
    pair = coefficient(level)*F(cross, SLICES)*F(65537, 65536)**2
    return int(first*SCALE), ceiling(pair+F(1, 1 << 256)), ceiling(false+F(1, 1 << 80)), cross


@dataclass(frozen=True)
class Price:
    q: int
    r: F
    draws: int
    lifts: int
    floor: int
    before: int
    first: int
    pair: int
    false: int
    cross: int

    @property
    def calls(self):
        return self.draws+self.lifts


def plan(q, r, level=LEVEL):
    first, pair, false, cross = estimates(q, r, level)
    gain = first-pair
    if gain <= 0:
        return None

    def probability(draws):
        return SCALE-power_bound(SCALE-gain, draws, SCALE, True)-LOSS-draws*false

    lo, hi = 0, 8192
    if probability(hi) < SCALE//2:
        return None
    while lo+1 < hi:
        mid = (lo+hi)//2
        if probability(mid) >= SCALE//2:
            hi = mid
        else:
            lo = mid
    assert probability(lo) < SCALE//2 <= probability(hi)
    assert gain*power_bound(SCALE-gain, lo, SCALE, False) > SCALE*false
    lifts = (8*q*q).bit_length()
    lifts = (lifts+1)//2
    assert 1 << (2*lifts-2) <= 8*q*q < 1 << (2*lifts)
    return Price(q, r, hi, lifts, probability(hi), probability(lo), first, pair, false, cross)


def describe(name, p):
    print(name, p.q, str(p.r), p.draws, p.lifts, p.calls, p.cross,
          *(float(x/SCALE) for x in (p.first, p.pair, p.false, p.before, p.floor)))


def scan():
    shapes = []
    for q in (1 << 15, 1 << 16, 1 << 17, 1 << 18, *range(132000, 210001, 2000)):
        for r in HEIGHTS:
            if q*(r.denominator-r.numerator) % 3:
                continue
            p = plan(q, r)
            assert p
            shapes.append(p)
    for j in range(15, 19):
        describe("Dyadic", next(p for p in shapes if p.q == 1 << j))
    best = min(shapes, key=lambda p: (p.calls, -p.floor))
    print("Total choices, best calls, ties", len(shapes), best.calls,
          sum(p.calls == best.calls for p in shapes))
    describe("Best", best)
    for level in (51_900_000, 54_951_000):
        describe("Earlier level", plan(65536, HEIGHTS[0], level))
    overflow = 72323*best.draws*F(best.q, 65536)*(1+best.r)/(1+HEIGHTS[0])/(2**34-1)
    print("Overflow 34 and 35", float(overflow), float(overflow*(2**34-1)/(2**35-1)))
    print("Seconds per call", *(n/best.calls for n in (15612801, 17612443)))
    print("Padded calls", best.draws+(best.q-1).bit_length()+2)


if __name__ == "__main__":
    scan()
