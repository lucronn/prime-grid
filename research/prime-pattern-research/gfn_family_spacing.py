"""Retune two positive-power checks for the boundary cost of the staged schedule."""

from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from math import ceil

from gfn_family_intervals import MIXED, PLANS, SPAN, YEAR, boundary, menu, prior
from gfn_rectangular_stream import SQUARE, PRODUCT, COMPARE, CONVERT, SECOND
from gfn_warp_checks import geometric, geometric_row, inherited

COMMON = 298
NS = 10**6
BASE = inherited(True)
FIRST = SPAN-(BASE.exports-2)*MIXED
CUT = 33
LIMIT = 5000


@dataclass(frozen=True)
class Schedule:
    width: int
    first: int
    checked: int
    exits: int
    extra: F

    @property
    def cost(self):
        return self.checked+self.exits+self.extra


@cache
def tune(width):
    n, remainder = divmod(SPAN-1, width)
    rows = [geometric_row(width, k, remainder+1, n, True) for k in (0, 1)]
    return geometric(width, tuple(row[0] for row in rows),
                     n-1+sum(row[1] for row in rows),
                     2*n-1+sum(row[2] for row in rows), n+2)


def price(check, reserve=5):
    draw, publish = boundary(reserve)
    assert (draw*NS).denominator == 1 and (publish*NS).denominator == 1
    inside = check.exports-2
    first = SPAN-inside*check.width
    assert 1 <= first <= check.width
    total = check.loaded+int(NS*(draw*(inside+1)+publish*(inside+2)))
    slices = ceil(F(first, CUT))+inside*ceil(F(check.width, CUT))
    more = slices-ceil(F(SPAN, CUT))
    assert more >= 0 and (check.width % CUT or more == 0)
    exit_ns = 2*NS*more if reserve == 5 else 0
    lost = max(0, first-FIRST)
    extra = lost*(menu.MIXED-prior.RATE)*NS
    return Schedule(check.width, first, total, exit_ns, extra)


def lower_limit():
    """Ignore the correction and cache costs. Both rows need width-1 squares."""
    draw, publish = boundary(5)
    unit = SQUARE+2*PRODUCT+CONVERT+int((draw+publish)*NS)
    assert 2*SQUARE*LIMIT**2 > SPAN*unit
    return 10*SECOND+(2*LIMIT-3)*SQUARE-PRODUCT+(F(SPAN, LIMIT)-1)*unit


def independent_row(width, k):
    """Try every binary cache using explicit saturated weights and no frontier."""
    n = (SPAN-1)//width
    first = SPAN-n*width
    a = (1 << first)-1
    for _ in range(n):
        a = (a << k)+(1 << width)-1
    best = None
    for c in range(1, width-k+1):
        copies, tail = divmod(width-k, c)
        size, building = 1, 0
        for digit in bin(c)[3:]:
            size *= 2
            building += 1
            if digit == "1":
                size += 1
                building += 1
        assert size == c
        lead = max(width-c, first+k*n)
        top = max(lead, a.bit_length()-1)
        squares = top+size-1
        products = copies+tail+building+int(a.bit_length() > lead)
        item = (squares*SQUARE+products*PRODUCT, c, squares, products)
        if best is None or item < best:
            best = item
    assert best[1:] == geometric_row(width, k, first, n, True)
    return best


def report(check):
    rows = [independent_row(check.width, k) for k in (0, 1)]
    assert check.runs == tuple(row[1] for row in rows)
    n = check.exports-2
    other = (n-1)*(SQUARE+2*PRODUCT) + PRODUCT + (n+2)*CONVERT + 3*COMPARE + 10*SECOND
    assert check.loaded == other+sum(row[0] for row in rows)
    print("Width, first, caches, squares, products, draws, exports, check s",
          check.width, price(check).first, check.runs, check.squares, check.products,
          check.exports-1, check.exports, check.loaded/SECOND)
    for reserve in (1, 5):
        old = price(BASE, reserve)
        same_cache_policy = price(tune(MIXED), reserve)
        new = price(check, reserve)
        diff = old.cost-new.cost
        retuned = same_cache_policy.cost-new.cost
        assert diff > 0 or check.width == MIXED
        if check.width != MIXED:
            assert retuned > 0
        # Charge the growth in protected wide arithmetic a second time at +20%.
        stress = diff - F(check.loaded-BASE.loaded, 5)
        seconds = tuple(round(float(x/SECOND), 9) for x in
                        (new.checked, new.exits, new.extra, diff, retuned, stress))
        gain = [round(float(diff*COMMON*p.jobs/(NS*YEAR)), 9) for p in PLANS.values()]
        overhead = 100*diff/(prior.RATE*NS*(SPAN-new.first))
        print("Tariff, check+I/O, exit, steps, gain, vs retuned, stress, T4-y, break-even %",
              reserve, *seconds, gain, round(float(overhead), 7))


def main():
    start = ceil(F(SPAN, 683))
    assert start == 1536 and FIRST == 1552
    assert lower_limit() > price(BASE).cost
    checks = [tune(b) for b in range(start, LIMIT)]
    for style, subset in (("all", checks), ("aligned", [c for c in checks if c.width%CUT == 0])):
        leaders = sorted((price(c).cost, c.width) for c in subset)[:3]
        print(style, "top three (s, width)", [(round(float(y/SECOND), 9), b) for y, b in leaders])
        if style == "aligned":
            aligned = leaders[0][1]
        else:
            cheapest = leaders[0][1]
    print("Base", BASE, "bill sec", float(price(BASE).cost/SECOND),
          "later floor", float(lower_limit()/SECOND))
    for width in dict.fromkeys((MIXED, 2*MIXED, aligned, cheapest)):
        report(tune(width))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
