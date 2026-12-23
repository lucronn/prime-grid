"""Compare GFN checkpoint schedules at the published T4 warp-exchange prices."""

from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from functools import cache

import gfn_inverse_price as warp
import gfn_rectangular_stream as stream
from gfn_cell_budget import RECOVERY, YEAR, carry
from gfn_joint_rows import maximum_correction
from gfn_rectangular_stream import COMPARE, CONVERT, PRODUCT, SECOND, SPAN, SQUARE

# Fixed-width verifier operations and boundary costs use integer nanoseconds.
PHASE_MS = D("6.323952336"), D("5.984668026")
DRAW = int(warp.DRAW_MS * 10**6)
EXPORT = int(warp.EXPORT_MS * 10**6)
BOUNDARY = 683 * DRAW + 684 * EXPORT
TAIL = 58_055_970_836
ROUNDING = 2000
FULL = 316
STOP = 3500


@dataclass(frozen=True)
class Check:
    width: int
    runs: tuple
    squares: int
    products: int
    exports: int
    loaded: int

    @property
    def total(self):
        return self.loaded + (self.exports-1)*DRAW + self.exports*EXPORT


def geometric(width, runs, squares, products, exports):
    price = 10*SECOND + squares*SQUARE + products*PRODUCT + exports*CONVERT + 3*COMPARE
    return Check(width, runs, squares, products, exports, price)


def inherited(mixed):
    width = stream.old.MIXED if mixed else stream.old.PLAIN
    sec, _, (squares, products, exports, comparisons), _ = stream.old.interval(width, mixed)
    check = geometric(width, (), squares, products, exports)
    assert check.loaded == round(sec*SECOND) and comparisons == 3
    return check


@cache
def runs(length):
    """Include long caches beyond the rectangular scheduler's 2047 limit."""
    frontier = list(stream.runs(length))
    for width in range(2048, length+1):
        copies, tail = divmod(length, width)
        products = width.bit_length() + width.bit_count() - 2 + copies + tail
        if products < frontier[-1][1]:
            frontier.append((width, products, width.bit_length()-1))
    return frontier


def geometric_row(width, row, first, interiors, mixed):
    correction = maximum_correction(width, row, first, interiors) if mixed else 0
    top = correction.bit_length()-1
    shift = first+row*interiors
    best = None
    for length, products, _ in runs(width-row):
        lead = max(width-length, shift)
        s = length-1+max(lead, top)
        p = products+int(top >= lead)
        option = (s*SQUARE+p*PRODUCT, length, s, p)
        if best is None or option < best:
            best = option
    return best[1:]


def tune():
    """Exhaust all feasible widths under the original cap and its combined version."""
    split, combined = {}, {}
    start = SPAN//683+1
    assert (SPAN-1)//(start-1) > 682 >= (SPAN-1)//start
    for width in range(start, STOP):
        interiors, remainder = divmod(SPAN-1, width)
        for mixed in (True, False):
            rows = [geometric_row(width, row, remainder+1, interiors, mixed) for row in (0, 1)]
            squares = interiors-1 + sum(s for _, s, _ in rows)
            products = 2*(interiors-1)+1 + sum(p for _, _, p in rows)
            plan = geometric(width, tuple(r[0] for r in rows), squares, products, interiors+2)
            if plan.total > TAIL+BOUNDARY:
                continue
            if mixed not in combined or plan.total < combined[mixed].total:
                combined[mixed] = plan
            if plan.loaded <= TAIL and (mixed not in split or plan.total < split[mixed].total):
                split[mixed] = plan

    # Ignore cache products, extra boundary terms and all correction costs.
    unit = SQUARE + 2*PRODUCT + CONVERT + DRAW + EXPORT
    floor = 10*SECOND + (2*STOP-3)*SQUARE - PRODUCT + (D(SPAN)/STOP-1)*unit
    assert 2*SQUARE*STOP**2 > SPAN*unit
    assert min(c.exports for c in split.values()) >= 3
    assert floor > max(c.total for c in split.values())
    print("Geometric width range, later floor s", start, STOP-1, floor/SECOND)
    return (split[True], split[False]), (combined[True], combined[False])


def rectangular():
    plans = (stream.choose(stream.Layout(1986, 17), True),
             stream.choose(stream.Layout(2049, 17), False))
    stream.certificate(plans)
    checks = []
    for mixed, plan in zip((True, False), plans, strict=True):
        layout = plan.layout
        assert layout.n <= 682 and plan.loaded <= TAIL
        if mixed:
            assert max(x.bit_length() for x in layout.maxima()) <= 66*32
        assert max(layout.width(i) for i in range(layout.n+1)) <= 66*32
        check = Check(layout.block, plan.caches, plan.squares, plan.products+plan.copies,
                      layout.n+2, plan.loaded)
        assert check.total == plan.cost((DRAW, EXPORT))
        assert check.loaded == (11*SECOND + check.squares*SQUARE + check.products*PRODUCT
                                + check.exports*CONVERT + 3*COMPARE)
        checks.append(check)
    return tuple(checks)


def reserve():
    terminal = 10*SECOND + (stream.old.MAX_EXTRA-1)*(SQUARE+PRODUCT) + CONVERT + COMPARE
    added = 60*SECOND + 3*terminal
    extra = added*(warp.PREMIUM*RECOVERY.TERMINAL+D("1.10")*(41+164))
    assert added == 112_190_673_603 and extra/SECOND == D("1438901.4842952765")
    return added, extra


def comparison(cases, schedules):
    original = schedules["original"]
    old = 310*original[0].loaded + 6*original[1].loaded + FULL*BOUNDARY
    assert old == 24_906_123_928_344 and D(BOUNDARY)/SECOND == warp.BOUNDARY
    assert 0 <= TAIL-stream.old.cap(stream.old.PLAIN, 2, 2, False, stream.RATES)*SECOND < 1
    assert carry.L == 8*SPAN and carry.HEIGHT == 333_192_839
    for a in range(7):
        mixed_limit = carry.HEIGHT-1-(4+a)*carry.L
        assert (mixed_limit+SPAN-1)//SPAN == 286-8*a
    setup, fixed = reserve()
    assert warp.PREMIUM == D("1.05")
    for label, (mixed, plain) in schedules.items():
        print(label, mixed, plain, "loaded plus boundaries ns", mixed.total, plain.total)
        assert mixed.total >= plain.total
        assert max(mixed.total, plain.total) <= TAIL+BOUNDARY
        assert max(mixed.exports, plain.exports) <= 684

    # Every shorter list has a lower charge even after losing its discounts.
    widths = [carry.HEIGHT-1-warp.budget.order.length(16*d) for d in warp.ENDS]
    assert max(widths) == 742662
    assert len(warp.prior.phase.HIST) == 7
    for case in cases:
        base = case.price(*PHASE_MS)
        expected = D("110002.951") if case.density == 1 else D("111097.320")
        assert round(base.total, 3) == expected
        additional = case.low-3*case.jobs
        count = 286*case.jobs-8*additional
        assert 0 <= additional <= 5*case.jobs
        assert 238*case.jobs <= count <= 286*case.jobs
        print("Density, score, intended, paid, retries", case.density, round(case.score, 12),
              case.intended, case.jobs, case.retries)
        print("Extra blocks, mixed and pure checks", additional, count, FULL*case.jobs-count)
        results = {"published": base.total}
        for label, (mixed, plain) in schedules.items():
            changed = label == "rectangular"
            former = case.jobs*old
            current = count*mixed.total+(FULL*case.jobs-count)*plain.total
            # Charge 2 microseconds for the inherited cap rounding on every transfer.
            current += case.jobs*(ROUNDING+changed*setup) + changed*fixed
            saving = (former-current)/SECOND/YEAR
            result = base.total-saving
            results[label] = result
            assert saving > 0
            # Drop all prices apart from the mixed steps to lower-bound the marginal cost.
            uncredited = carry.MIXED-max(widths)-8*carry.L
            assert uncredited*PHASE_MS[0]*10**6 > 40*(mixed.total-plain.total)
            print(label, "years, saved from published", round(result, 9), round(saving, 9))
        target = results.pop("rectangular")
        # Sensitivity to both the first 316 spans and a worst-case full retry pool.
        attempts = FULL*case.jobs+warp.PREMIUM*case.retries
        for name, before in results.items():
            gain = before-target
            assert gain > 0
            margin = gain*YEAR/attempts
            print("vs", name, "years saved, %, factor, s/span, us/step",
                  *(round(x, 9) for x in (gain, 100*gain/before, before/target,
                                          margin, margin*10**6/SPAN)))
        revised_fixed = base.fixed + fixed/SECOND/YEAR
        revised_primary = target-base.retries-revised_fixed-base.screen
        print("Revised primary, retries, fixed, screen",
              *(round(x, 9) for x in (revised_primary, base.retries, revised_fixed, base.screen)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and price checks")
    with localcontext() as context:
        context.prec = 60
        split, combined = tune()
        comparison(warp.campaigns(), {
            "original": (inherited(True), inherited(False)),
            "separate": split,
            "combined": combined,
            "rectangular": rectangular(),
        })
