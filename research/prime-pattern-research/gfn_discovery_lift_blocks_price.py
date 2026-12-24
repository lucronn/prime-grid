"""Bound a streamed block check on the existing mixed-span checkpoints."""

from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache
from math import ceil, isqrt

from gfn_family_spacing import COMMON, FIRST, MIXED, SPAN, prior
from gfn_rectangular_stream import COMPARE, CONVERT, PRODUCT, SECOND, SQUARE


BITS = 37
LIMIT = 1 << BITS
DIGIT = LIMIT-1
SIZES = (8, 16, 24, 32, 48, 64, 74, 149, 298)
MAX_IMAGES = 120
WIDEN = max(CONVERT, 1_734_849)
EQUALITY = max(COMPARE, 2_342_257)
JOBS = 1_582_313
RETRIES = 3_152_037
TAIL_COPIES = 3*(JOBS + 41 + 164*F(11, 10) + 12000*F(21, 20))
TAIL_NS = ceil(TAIL_COPIES*(260*SQUARE+215*PRODUCT+WIDEN+EQUALITY)/JOBS)
REPLAY_NS = 3_210_000*SECOND
YEAR = 31_557_600
FULL = 137_338_550
GROSS = 591_872
FOLDED = 113_580


@cache
def shifts(colors):
    count = 1
    while F(1, colors**count)+F(1, LIMIT) >= F(1, 10**11):
        count += 1
    return count


@dataclass(frozen=True)
class Layout:
    spans: int
    width: int
    colors: int

    @property
    def inside(self):
        return (SPAN-1)//self.width

    @property
    def first(self):
        return SPAN-self.inside*self.width

    @property
    def samples(self):
        return self.spans*(1+self.inside)

    @property
    def height(self):
        return BITS+(shifts(self.colors)-1).bit_length() if self.colors else BITS

    @property
    def bins(self):
        k = shifts(self.colors)
        return (k+1)*self.colors-(k//2+1)


@cache
def run_plan(length):
    """Choose a cache near the square-root tradeoff, allowing an exact tail."""
    if not length:
        return 0, 0, 0
    target = max(1, isqrt(length*PRODUCT//SQUARE))
    trials = range(max(1, target-16), min(length, target+16)+1)
    best = None
    for width in trials:
        copies, tail = divmod(length, width)
        products = copies+tail+width.bit_length()+width.bit_count()-2
        price = (width-1)*SQUARE+products*PRODUCT
        choice = price, width, products
        if best is None or choice < best:
            best = choice
    _, width, products = best
    return width, width-1, products


@dataclass(frozen=True)
class Bill:
    spec: Layout
    method: str
    images: int
    squares: int
    products: int
    overhead: int

    @property
    def arithmetic(self):
        return self.squares*SQUARE+self.products*PRODUCT

    @property
    def total(self):
        return self.arithmetic+self.overhead

    @property
    def per_span(self):
        return self.total/self.spec.spans/SECOND


def window_products(terms, bits):
    # Charge every input plus two products per digit value, including gaps.
    return ceil(bits/4)*(terms+30)


def quote(spec, method):
    a, b, g = spec.first, spec.width, spec.spans
    n, h = spec.inside, spec.height
    assert FIRST <= a <= b and a > h and n > 0
    # Joint correction, both common runs and their masks.
    squares = b+h+(spec.samples-1).bit_length()
    products = 6  # Two merges plus high factors, seed and low factor injections.
    for size in (a-h, b-a):
        _, s, p = run_plan(size)
        squares += s
        products += p
    # Staging, a protected extra copy, conversion and nonzero check.
    overhead = (spec.samples+1)*(PRODUCT+WIDEN+EQUALITY)+EQUALITY
    overhead += (10+g)*SECOND
    # The independent-weight alternatives fix the final weight to one.
    if method == "subset":
        # Treat short inputs and ordinary inputs as two separate batches.
        # Each nonempty table costs <=26 products for subsets, two bit
        # scans and three merges. Reuse the whole subset as the run input.
        tables = ceil(g/5)+ceil(g*n/5)
        squares += 72*tables
        products += 103*tables
        images = n+1+31+12
    else:
        # The two masks at each short input are accumulated separately.
        squares += 2*g*(h-1)
        products += g*(2*h+1)
        if method == "colors":
            k = shifts(spec.colors)
            # One update per shift, including the shifted boundary.
            products += g*n*(k+1)
            products += spec.colors+window_products(spec.bins, BITS)
            products += window_products(spec.bins+1, h)
            squares += BITS+h
            # Last output has its own positive exponent, up to 2^h.
            squares += h
            products += h+1
            # Windows reuse staging only after the final span is accepted.
            images = spec.bins+max(n+1, 15)+12
        else:
            assert method == "binary"
            # Interior high mask r_i-1 and following low mask 2^h-r_i
            # are bit complements. At most one unmatched high per span.
            products += g*((n+1)*BITS+n)+2*BITS
            squares += 2*(BITS-1)
            images = n+1+2*BITS+12
    return Bill(spec, method, images, squares, products, overhead)


def choices(g):
    for width in range(MIXED, SPAN, MIXED):
        for colors in (0, 3, 4, 5, 6, 7, 8):
            spec = Layout(g, width, colors)
            if spec.first <= spec.height:
                continue
            for method in (("colors",) if colors else ("binary", "subset")):
                bill = quote(spec, method)
                if bill.images <= MAX_IMAGES:
                    yield bill


def winners(g):
    best = {}
    for bill in choices(g):
        if bill.method not in best or bill.total < best[bill.method].total:
            best[bill.method] = bill
    return best


def saving(bill, folded, scale=F(1)):
    """Sensitivity only. No conversion of operation counts to measured gains."""
    g = bill.spec.spans
    credit = (SPAN-FIRST)*prior.RATE*10**6*F(GROSS-folded, FULL)
    groups = COMMON//g
    restage = (bill.spec.inside+2)*(PRODUCT+WIDEN+EQUALITY)+SECOND
    margin = groups*g*credit-scale*(groups*bill.total+TAIL_NS+F(RETRIES*restage, JOBS))
    return credit, groups, margin


def recovery(groups, margin):
    """Fund whole-job replays and bound first denial under a conditional rate."""
    if margin <= 0:
        return 0, 0
    slots = (JOBS*margin)//REPLAY_NS
    denied = slots+1
    # Solve (k-mu)^2 >= 44*(mu+(k-mu)/3) for integer mu below k.
    lo, hi = 0, denied
    while lo+1 < hi:
        mid = (lo+hi)//2
        if 3*(denied-mid)**2 >= 44*(2*mid+denied):
            lo = mid
        else:
            hi = mid
    assert 3*(denied-hi)**2 < 44*(2*hi+denied)
    return slots, lo/(groups*JOBS)


def main():
    assert SPAN == 1 << 20 and FIRST == 1552 and MIXED == 1584
    assert (SPAN-FIRST)*prior.RATE < 5_517_000
    assert GROSS == (118.03125-109)*65536
    assert SQUARE == 6_885_231 and PRODUCT == 11_020_750
    print("Total tail copies and extra ns/job", TAIL_COPIES, TAIL_NS)
    print("Shifts and miss bounds", [
        (m, shifts(m), 1/m**shifts(m)+1/LIMIT) for m in range(3, 9)])
    for g in SIZES:
        best = winners(g)
        chosen = best["colors"]
        for name in ("binary", "subset", "colors"):
            bill = best[name]
            p = bill.spec
            print("Schedule", g, name, p.colors, p.width, p.first, p.inside,
                  bill.images, bill.squares, bill.products, round(bill.per_span, 6))
        for fold in (0, FOLDED):
            credit, groups, margin = saving(chosen, fold)
            slots, limit = recovery(groups, margin)
            stressed = saving(chosen, fold, F(6, 5))[2]
            spare = float(margin/SECOND)
            print("Room", g, fold, groups, round(float(credit/SECOND), 6),
                  round(spare, 5), round(spare*JOBS/YEAR, 6), slots, limit,
                  round(float(stressed*JOBS/(SECOND*YEAR)), 6))
        if g == 32:
            print("Selected", chosen)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
