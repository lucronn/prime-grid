"""One-attempt midpoint recovery. Reprice fixed lists and check the extra risk tails."""

from dataclasses import dataclass
from decimal import Decimal as D, localcontext

from flint import arb, ctx


SPAN = 1 << 20
YEAR = 31_557_600
SECOND = 10**9
SQUARE, PRODUCT = 6_885_231, 11_020_750
CONVERT, COMPARE = 917_122, 803_926
DRAW, EXPORT = 23_203_218, 7_853_344
FAST, SLOW = D(".00648008869930816857"), D(".00651993273160819188")
PREMIUM = D("1.05")
TAILS, EXCEPTIONS = 25_000, 130_000
CONTAMINATED = 7*41
GAPS = (0, 250, 500, 1_000, 2_000, 4_000, 10_000, 25_000, 50_000, 100_000,
        200_000, 400_000, 800_000)


@dataclass(frozen=True)
class Plan:
    case: str
    jobs: int
    blocks: int
    retries: int
    slow: int
    score: str
    years: str


# Fixed controls from gfn_wave_late_signs.py, in density order at each cut.
PLANS = (
    Plan("original", 1_569_433, 8_194_941, 3_126_441, 1_009_654,
         ".500088366109306193", "112680.937742671"),
    Plan("original .99", 1_585_300, 8_244_645, 3_157_973, 1_018_469,
         ".500088598812504819", "113804.353259266"),
    Plan("wider", 1_562_424, 8_166_905, 3_112_512, 1_005_760,
         ".500088362461610258", "112623.480311638"),
    Plan("wider .99", 1_578_221, 8_223_408, 3_143_905, 1_014_536,
         ".500088676974111191", "113741.961589312"),
)


def rhs(width, first, interiors, row, cache, mixed):
    """Cost in nanoseconds for a binary scan of a single cached direct row."""
    assert 29 <= first <= width and 1 <= cache <= width-row and interiors >= 1
    shift = first+row*interiors
    lead = max(width-cache, shift)
    top = -1
    if mixed:
        weights = (1 << interiors)-1 if row else interiors
        correction = (((1 << first)-1) << (row*interiors))+((1 << width)-1)*weights
        top = correction.bit_length()-1
    groups, tail = divmod(width-row, cache)
    squares = cache-1+max(lead, top)
    products = cache.bit_length()+cache.bit_count()-2+groups+tail+int(top >= lead)
    return squares*SQUARE+products*PRODUCT


def half_price(width, first, interiors, rows):
    """A fresh two-row half, including its own boundary and administration charges."""
    assert first+width*interiors <= 524_801
    samples = interiors+2
    return (10*SECOND+(interiors-1)*SQUARE+(2*interiors+2)*PRODUCT+sum(rows)
            +samples*(EXPORT+CONVERT)+(samples-1)*DRAW+4*COMPARE)


def split(width, caches, cap, mixed):
    n, remainder = divmod(SPAN-1, width)
    first = remainder+1
    right = (SPAN//2+width//2)//width-1
    left = n-1-right
    lengths = (first+left*width, (right+1)*width)
    assert sum(lengths) == SPAN and max(lengths) <= 524_801 and n+1 <= 683
    left0, right0, global1, left1, right1 = caches
    a0 = rhs(width, first, left, 0, left0, mixed)
    b0 = rhs(width, width, right, 0, right0, mixed)
    whole = rhs(width, first, n, 1, global1, mixed)
    a1 = rhs(width, first, left, 1, left1, mixed)
    b1 = rhs(width, width, right, 1, right1, mixed)
    # Two k=0 accumulators use n-3 products, global k=1 uses n-1.
    # Add six product-equivalent copy slots and one second of administration.
    normal = (11*SECOND+(n-1)*SQUARE+(2*n+2)*PRODUCT+a0+b0+whole
              +(n+2)*(CONVERT+EXPORT)+(n+1)*DRAW+5*COMPARE)
    assert normal <= D(cap)*SECOND
    diagnostic = a1+10*SECOND+2*CONVERT+2*COMPARE+2*PRODUCT
    repairs = (half_price(width, first, left, (a0, a1))
               +half_price(width, width, right, (b0, b1)))
    # Charge a diagnostic and the larger of the full and two-half retries.
    # The archived per-retry check price exceeds 72 seconds before premium.
    extra = PREMIUM*(D(diagnostic+max(normal, repairs))/SECOND-72)
    assert 0 < extra < 160
    print("Width, half lengths, first, diagnostic, two halves, extra, slack (s)",
          width, lengths, D(normal)/SECOND, D(diagnostic)/SECOND,
          D(repairs)/SECOND, extra, 160-extra)
    return D(cap)


def original(squares, products, exports):
    amount = (10*SECOND+squares*SQUARE+products*PRODUCT+exports*(CONVERT+EXPORT)
              +(exports-1)*DRAW+3*COMPARE)
    return D(amount)/SECOND


def paths():
    """Exhaust the price automaton through eight attempts. Include early cutoffs."""
    transitions = {
        # Each transition gives next mode, number of halves spent and promotion flag.
        "original": (("original", 1, 0), ("left", 2, 0), ("right", 2, 0), ("end", 2, 0)),
        "left": (("left", 1, 0), ("end", 1, 0), ("right", 2, 1), ("end", 2, 1)),
        "right": (("right", 1, 0), ("end", 1, 0)),
    }
    stack = [("original", 0, 0, 0)]
    tested = 0
    while stack:
        mode, used, spent, promoted = stack.pop()
        for target, halves, extra in transitions[mode]:
            attempts = used+1
            total = spent+halves
            exceptions = promoted+extra
            assert total <= 2+(attempts-1)+exceptions
            tested += 1
            if target != "end" and attempts < 8:
                stack.append((target, attempts, total, exceptions))
    # Restarting the entire original after a short failed left repair loses the bound.
    assert 2+1+2 > 2+2
    print("Admissible attempt history prefixes", tested)


def bernstein(trials, threshold, probability):
    mean = trials*probability
    gap = threshold-mean
    assert gap > 0
    return (-gap**2/(2*(mean+gap/3))).exp()


def robbins(trials, limit, p):
    k = limit-CONTAMINATED+1
    x = arb(k)/trials
    assert p < x < 1
    cost = k*(x/p).log()+(trials-k)*((1-x)/(1-p)).log()
    coefficient = (arb(trials)/(arb("6.283185307179586")*k*(trials-k))).sqrt()
    ratio = (k+1)*(1-p)/(k+1-(trials+1)*p)
    bound = coefficient*(arb(1)/(12*trials)-cost).exp()*ratio
    assert 0 < bound < 1
    return bound


def extra_tails(high, low, alarm):
    """Uniform over all 52 checkpoint prefixes, before any campaign can exceed its caps."""
    trials, retries = 510_000_000, 3_200_000
    for plan in PLANS:
        assert 318*plan.jobs+plan.retries <= trials and plan.retries <= retries
        assert 2*plan.jobs+TAILS <= retries
    # Reserve every attempt of an overloaded span and the following span.
    assert max(20_000+30_000, 100_000)+2*8*41 < EXCEPTIONS
    bounds = (
        bernstein(trials, 20_001, high**2/2+alarm),
        bernstein(retries, 30_001, high+alarm),
        bernstein(trials, 100_001, low+alarm),
        bernstein(retries, TAILS-CONTAMINATED+1, high+alarm),
    )
    assert sum(bounds) < arb("1e-100")
    print("Extra tail upper bounds", [x.str(7) for x in bounds])
    return sum(bounds)


def risk(plans=PLANS):
    checkpoint_margins = []
    high, low = arb(".00622298"), arb(".000169825")
    p0 = 1-(-high).exp()
    q0 = high**3/6
    one = 1-(-high).exp()*(1+high+high**2/2)
    two = 1-(-low).exp()*(1+low)
    assert 0 < two < one < q0
    for alarm, q in ((arb("2e-11"), arb("4e-8")), (arb("1.8699203787435258e-10"), q0)):
        assert one+alarm < q
        p = p0+alarm
        extra = extra_tails(high, low, alarm)
        headroom = 318*sum(q0*p0**j-q*(p-q)**j for j in range(8))
        for plan in plans:
            margins = []
            for gap in GAPS:
                jobs = plan.jobs-gap
                trials = 318*jobs+plan.retries
                change = robbins(trials, plan.retries, p)-robbins(trials, plan.retries, p0)
                change += 318*jobs*(p**8-p0**8)
                change += bernstein(jobs+12_000, 12_000-CONTAMINATED+1, p)
                change += bernstein(81*jobs+plan.slow, plan.slow-CONTAMINATED+1, p)
                margins.append(headroom-change-extra)
            assert all(m > arb("1e-13") for m in margins)
            assert all(m > margins[0] for m in margins[1:])
            checkpoint_margins.append((alarm, plan, tuple(margins)))
            print("Alarm, schedule, checkpoints, least margin",
                  alarm.str(18), plan.case, len(margins), margins[0].str(14))
    return checkpoint_margins


def prices(mixed, plain):
    old_mixed = original(4_595, 1_403, 663)
    old_plain = original(3_753, 1_388, 684)
    assert (old_mixed, old_plain) == (D("78.277509747"), D("72.986281359"))
    assert 72 < old_plain < old_mixed
    assert (1 << 23)*(SLOW-FAST) > 8*(mixed-plain) > 0
    credit = (SPAN-524_801)*FAST
    assert 0 < credit < 4_625
    for plan in PLANS:
        total = D(plan.years)
        count = 310*plan.jobs-8*plan.blocks
        full = 316*plan.jobs
        assert 0 < count < full and D(plan.score) > D(".5")
        check = count*(mixed-old_mixed)+(full-count)*(plain-old_plain)
        gross = (plan.retries-TAILS-EXCEPTIONS)*credit
        saved = (gross-160*plan.retries-check)/YEAR
        updated = total-saved
        sensitivity = [saved-D(seconds*full)/YEAR for seconds in (5, 7)]
        assert saved > 100 and sensitivity[0] > 0
        if mixed == D("91.165"):
            assert sensitivity[1] < 0
        print(plan.case, "score, extra first check, saved, years, %, speedup, slack s, +5/+7",
              plan.score, *(round(x, 9) for x in
                            (check/YEAR, saved, updated, 100*saved/total, total/updated,
                             saved*YEAR/full, *sensitivity)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable price and probability checks")
    with ctx.workprec(256), localcontext() as context:
        context.prec = 60
        paths()
        risk()
        prices(split(1584, (48, 48, 56, 56, 56), "91.165", True),
               split(1537, (512, 48, 512, 512, 48), "85.357", False))
        prices(split(1825, (48, 48, 48, 48, 48), "90.250", True),
               split(1794, (256, 64, 256, 256, 64), "84.863", False))
