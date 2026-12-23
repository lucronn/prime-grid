"""Optimize the same-width positive-power check shared across full mixed spans."""

from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from math import ceil

from gfn_family_spacing import BASE, COMMON, CUT, SECOND, SPAN, price, tune
from gfn_family_intervals import boundary
from gfn_joint_rows import maximum_correction
from gfn_rectangular_stream import CONVERT, PRODUCT, SQUARE
from gfn_warp_checks import geometric_row, runs


STOP = 8192
SIZES = range(3, 13)
ALONE = 2442
EDGE = SECOND + 16*PRODUCT


@dataclass(frozen=True)
class Mask:
    length: int
    run: int
    products: int


@cache
def mask(length):
    if not length:
        return Mask(0, 0, 0)
    _, run, products = min(((w-1)*SQUARE+p*PRODUCT, w, p) for w, p, _ in runs(length))
    return Mask(length, run, products)


@dataclass(frozen=True)
class Final:
    overlap: bool
    masks: tuple[Mask, Mask]
    squares: int
    products: int

    @property
    def cost(self):
        return self.squares*SQUARE + self.products*PRODUCT


def shape(width):
    inside, r = divmod(SPAN-1, width)
    return r+1, inside, r+1+inside


@cache
def individual(width):
    first, inside, _ = shape(width)
    run, s, p = geometric_row(width, 1, first, inside, True)
    assert run == tune(width).runs[1]
    return s*SQUARE+p*PRODUCT


@cache
def combined(width, size, overlap):
    first, inside, shift = shape(width)
    limit = maximum_correction(width, 1, first, inside)
    top = (size*limit).bit_length()-1
    assert top >= max(shift, width)
    if overlap:
        masks = mask(min(width, shift)-1), mask(abs(width-shift))
    else:
        masks = mask(width-1), mask(shift)
    # g-1 products for the records, g-2 for the bridge and one seed insert.
    # The overlap form also builds the joint base and inserts the low bridge.
    products = 2*size-2 + 2*int(overlap) + sum(m.products for m in masks)
    squares = top + sum(m.run-1 for m in masks if m.run)
    return Final(overlap, masks, squares, products)


@cache
def cheapest(width, size):
    return min((combined(width, size, join) for join in (False, True)), key=lambda p: p.cost)


def diagnosis(width, size):
    return max(30*size, 20+ceil(F(size*individual(width), SECOND)))


@cache
def scheduled(width, reserve):
    return price(tune(width), reserve)


def saving(width, size, *, slow=F(1), reserve=5):
    """Nanoseconds per group. Diagnosis is charged separately per granted ticket."""
    new = scheduled(width, reserve)
    old = scheduled(BASE.width, reserve)
    separate = old.cost-new.cost-(slow-1)*new.extra
    final = size*individual(width)-cheapest(width, size).cost
    return size*separate + final - (size-1)*EDGE


def campaign_saving(width, size, jobs, tickets):
    return jobs*(COMMON//size)*saving(width, size)-tickets*diagnosis(width, size)*SECOND


def floor_cost(width):
    """Drop every weighted scan, the stage charge and both sets of cache products."""
    draw, publish = boundary(5)
    unit = SQUARE+2*PRODUCT+CONVERT+int((draw+publish)*10**6)
    # At least width-1 local RHS squares, n-1 weighted accumulator squares,
    # 2n-1 accumulator products. Drop constant extras on the boundaries.
    assert width**2*SQUARE > SPAN*unit
    return 10*SECOND+(width-2)*SQUARE-PRODUCT+(F(SPAN, width)-1)*unit


def search(panels):
    """Check all supported widths. Discard only those outside the controller proof."""
    lower = ceil(F(SPAN, 683))
    assert lower == 1536
    eligible = [w for w in range(lower, STOP) if shape(w)[0] >= 29]
    leaders = {}
    floor = floor_cost(STOP)
    print("Feasible integer widths, aligned, later floor s", len(eligible),
          sum(w % CUT == 0 for w in eligible), float(floor/SECOND))
    for size in SIZES:
        jobs, tickets = panels[size]
        def value(w):
            return campaign_saving(w, size, jobs, tickets)
        aligned = max((w for w in eligible if not w % CUT), key=value)
        # Even eliminating the full joint check and diagnostic bill at a
        # larger width cannot pay for its local scan once this bound holds.
        maximum = jobs*(COMMON//size)*size*(price(BASE).cost-floor)
        assert value(aligned) > maximum
        best = max(eligible, key=value)
        leaders[size] = best
        print("Group, aligned winner, winner, extra s/job vs aligned, joint",
              size, aligned, best, round(float((value(best)-value(aligned))/(SECOND*jobs)), 7),
              cheapest(best, size))
    return leaders
