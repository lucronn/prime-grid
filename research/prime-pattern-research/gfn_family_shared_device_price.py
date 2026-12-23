"""Bound the fixed 1,584 and grouped 3,102 bills at common verifier prices."""

from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, floor

import gfn_family_shared_sensitivity as prior


NS = 10**9
YEAR = 31_557_600*NS
INDIVIDUAL = 1_582_313
GROUPED = 1_582_593
EXTRA = GROUPED-INDIVIDUAL
GROUPS = GROUPED * 74
INDIVIDUAL_GRANTS = 3_152_037
GROUPED_GRANTS = 3_189_459
BOOKED = F("93490.705158")
RELEASE = F("288.850271")
ROUNDING = F(1, 10**6)
MIXED_SPANS = 491_049_068
PRIMARY_NS = prior.fees.prior.RATE * 10**6
PRIMARY_STEPS = GROUPED * 296 * 1_047_024
SHIFTS = (1, 2, 3, 4, 5, 9)
CAPACITIES = tuple(count for b in (316, 317) for count in prior.fees.prior.CAPACITIES[b])
MIXED_COUNTS = tuple(b-2*s for b in (316, 317) for s in SHIFTS)
Interval = tuple[F, F]


@dataclass(frozen=True)
class Bill:
    square_ns: int
    product_ns: int
    individual: Interval
    grouped: Interval
    matched: Interval
    absolute: Interval
    diagnosis_seconds: int
    vote_seconds: int
    repeat_ns: int

    @property
    def margin_ns(self):
        """Additional common expense per group before either lower gain vanishes."""
        return min(self.matched[0], self.absolute[0])*YEAR/GROUPS

    @property
    def primary_gain(self):
        """Isolated change in years if 296 full mixed spans per job could run at S."""
        return (PRIMARY_NS-self.square_ns)*PRIMARY_STEPS/YEAR


def valid(value):
    return type(value) is int and value > 0


def direct(square, product):
    """Rebuild operation charges instead of applying the historical differences."""
    convert, compare = 917_122, 803_926
    draw, publish = 34_324_597, 12_853_344

    def span(s, p, exports):
        return 10*NS + s*square + p*product + exports*convert + 3*compare

    def cap(length):
        # The historical direct plan minimizes weighted work, then bounds
        # each row by charging the more expensive weighted unit separately.
        n = (length-1)//1537
        fee = span(n-1, 2*n-1, n+2)
        for k in (0, 1):
            _, size, count = prior.fees.row_plan(1537, k, 1537+k*n)
            weight = 2*(size-1536)+3*count
            fee += 1536*square + ceil(weight*max(F(square, 2), F(product, 3)))
        return fee

    mixed = span(4595, 1403, 663)
    plain = span(3753, 1388, 684)
    full = cap(1 << 20)
    split = max(plain+cap(426_319), 2*cap(525_057))
    prices = tuple((m+1)*mixed + (315-m)*plain + tail
                   for m, tail in zip(MIXED_COUNTS, (full,)*6+(split,)*6, strict=True))
    original = mixed + 662*draw + 663*publish
    local = span(3512, 730, 340) + 339*draw + 340*publish
    final = 3534*square + 78*product
    credit = 4*original - (4*local + final + 3*NS + 48*product)

    # The 20 premium retries in a repeat have the price of 21 regular ones.
    retry = 1000*ceil(F(max(mixed, full), 1000))
    initial = 1000*ceil(F(316*max(mixed, plain) + 2*full, 1000))
    repeat = (2_186_047_054_464_224 + initial - 18_352_539_048_000
              + 21*(retry - 58_055_971_000))
    diagnosis = max(120, 20+ceil(F(4*(3500*square+61*product), NS)))
    vote = max(1, ceil(F(15*product+10*convert+5*compare, NS)))
    reserve = (diagnosis + vote - 121)*NS*GROUPED_GRANTS
    reserve += 289*max(0, repeat - 2_400_000*NS)
    return prices, credit, retry, diagnosis, vote, repeat, reserve


OLD_PRICES, OLD_CREDIT, OLD_RETRY, *_ = direct(6_885_231, 11_020_750)


def capacity(costs, jobs, highest=False):
    """Extremize a sum over the class histogram, relaxing all rank deadlines."""
    rows = zip(costs, CAPACITIES, strict=True)
    total = 0
    for value, available in sorted(rows, reverse=highest):
        used = min(available, jobs)
        total += used*value
        jobs -= used
    assert jobs == 0
    return total


def planned_changes(changes):
    """Enclose the change in the maximum, even when costs reorder candidates."""
    # In each b class, the change is affine in the number of mixed spans.
    slope, remainder = divmod(changes[0]-changes[1], 2)
    assert remainder == 0
    residual = [x-slope*m for x, m in zip(changes, MIXED_COUNTS, strict=True)]
    assert len(set(residual[:6])) == len(set(residual[6:])) == 1
    # Evaluate the new bill on the *old* maximizing list for the lower
    # bound. The complementary upper bound applies to all feasible lists.
    low = slope*MIXED_SPANS + capacity(residual, INDIVIDUAL)
    low = max(low, capacity(changes, INDIVIDUAL))
    high = capacity(changes, INDIVIDUAL, highest=True)
    assert low <= high
    extra_low, extra_high = EXTRA*min(changes), EXTRA*max(changes)
    # Same first 15 deadlines, same final rank and 280 extra selections.
    combined_high = min(high+extra_high, capacity(changes, GROUPED, highest=True))
    return (low, high), (extra_low, extra_high), (low+extra_low, combined_high)


def price(square_ns, product_ns):
    """Return conditional T4-year intervals for integer ns per operation."""
    if not __debug__:
        raise RuntimeError("Enable the price audit")
    if not valid(square_ns) or not valid(product_ns):
        raise ValueError("Expected two positive integer operation costs in ns")
    prices, credit, retry, diagnosis, vote, repeat, reserve = direct(square_ns, product_ns)
    changes = [x-y for x, y in zip(prices, OLD_PRICES, strict=True)]
    premium = F(21, 20)*(retry-OLD_RETRY)
    group_fee = reserve - GROUPS*(credit-OLD_CREDIT)

    def control(z):
        return BOOKED + (z+INDIVIDUAL_GRANTS*premium)/YEAR

    def grouped(z):
        return BOOKED-RELEASE + (z+GROUPED_GRANTS*premium+group_fee)/YEAR

    def matched(z):
        return RELEASE - (z+(GROUPED_GRANTS-INDIVIDUAL_GRANTS)*premium+group_fee)/YEAR

    # Independent reconstruction must match every previous endpoint before
    # using the published capacities or the mixed-span witness.
    rate = prior.Rates(square_ns, product_ns)
    old, gain, combined, _, diag, allowance = prior.fixed(rate)
    assert old == [control(INDIVIDUAL*z) for z in (min(changes), max(changes))]
    assert gain == [matched(EXTRA*z) for z in (max(changes), min(changes))]
    assert combined == [grouped(GROUPED*z) for z in (min(changes), max(changes))]
    assert diagnosis == diag and vote == rate.votes()
    assert max(2_400_000*NS, repeat) == max(2_400_000*NS, allowance)

    (a, b), (c, d), (e, f) = planned_changes(changes)
    assert old[0] <= control(a) <= control(b) <= old[1]
    assert combined[0] <= grouped(e) <= grouped(f) <= combined[1]
    individual = control(a)-ROUNDING, control(b)+ROUNDING
    four = grouped(e)-2*ROUNDING, grouped(f)+2*ROUNDING
    same_price = matched(d)-ROUNDING, matched(c)+ROUNDING
    historical = BOOKED-four[1], BOOKED-four[0]
    return Bill(square_ns, product_ns, individual, four, same_price, historical,
                diagnosis, vote, repeat)


def summarize(samples):
    """Use only verified 32-operation block prices, already rounded up per step."""
    if not isinstance(samples, dict) or set(samples) != {484, 538}:
        raise ValueError("Supply both public plans")
    arms = {}
    for plan in (484, 538):
        data = samples[plan]
        if not isinstance(data, dict) or set(data) != {"S", "T", "P"}:
            raise ValueError("Supply the plain, tripled and unequal arms")
        for name in ("S", "T", "P"):
            values = data[name]
            if not isinstance(values, (tuple, list)) or len(values) != 6 or not all(map(valid, values)):
                raise ValueError("Each arm needs six positive integer ns/step prices")
            ordered = sorted(values)
            arms[plan, name] = ((ordered[2]+ordered[3]+1)//2, ordered[-1])
    result = {}
    for k, mode in enumerate(("median", "maximum")):
        s = max(values[k] for (_, name), values in arms.items() if name in ("S", "T"))
        p = max(values[k] for (_, name), values in arms.items() if name == "P")
        result[mode] = price(s, p)
    return result


def interval(pair):
    """Display outward to 0.001 T4-year."""
    return f"[{floor(pair[0]*1000)/1000:.3f}, {ceil(pair[1]*1000)/1000:.3f}]"


def scan_cost(bill, scan_ns):
    """Keep every staging charge, also paying for positive measured excess."""
    if not valid(scan_ns):
        raise ValueError("Expected a positive integer ns per complete scan")
    arithmetic = 3534*bill.square_ns + 78*bill.product_ns
    extra = max(0, scan_ns-arithmetic)
    debit = F(extra*GROUPS, YEAR)
    selective = RELEASE - F((scan_ns-25_192_024_854)*GROUPS, YEAR)
    return extra, debit, selective


def report_scan(bill, scan_ns):
    extra, debit, selective = scan_cost(bill, scan_ns)
    print("Full scan, measured excess s/group, debit T4-years",
          scan_ns/NS, extra/NS, round(float(debit), 6))
    print("After excess, matched and historical savings",
          interval([x-debit for x in bill.matched]), interval([x-debit for x in bill.absolute]))
    print("Selective final replacement alone, nominal historical saving",
          round(float(selective), 6))


def report(bill):
    print("Square, product ns", bill.square_ns, bill.product_ns)
    print("Individual, grouped T4-years", interval(bill.individual), interval(bill.grouped))
    print("Matched saving, saving vs historical", interval(bill.matched), interval(bill.absolute))
    low = bill.matched[0]
    percent = min(100*low/x for x in bill.individual)
    ratio = min(1+low/x for x in bill.grouped)
    print("Matched lower saving %, minimum ratio",
          floor(percent*10**6)/10**6, floor(ratio*10**6)/10**6)
    print("Diagnosis, votes, repeat s", bill.diagnosis_seconds, bill.vote_seconds,
          round(bill.repeat_ns/NS, 6))
    print("Booked staging, common extra headroom s/group",
          round(3+48*bill.product_ns/NS, 6), round(float(bill.margin_ns/NS), 6))
    print("Primary-only years removed, spare ns per step",
          round(float(bill.primary_gain), 3), round(float(PRIMARY_NS-bill.square_ns), 3))


def crossings():
    """Bound S at P = ceil(3S/2) by searches on the guaranteed and possible gains."""
    def gain(s, side):
        return price(s, (3*s+1)//2).absolute[side]

    for side in (0, 1):
        low, high = 10_137_508, 10_169_984
        assert gain(low, side) > 0 >= gain(high, side)
        while high > low+1:
            mid = (low+high)//2
            if gain(mid, side) > 0:
                low = mid
            else:
                high = mid
        assert gain(low, side) > 0 >= gain(high, side)
        print("Saving bound, last positive S and first nonpositive S ns", side, low, high)


def checks():
    assert (OLD_CREDIT, OLD_RETRY) == (92_912_480_234, 58_055_971_000)
    assert sum(CAPACITIES) == 3_603_715
    assert capacity(MIXED_COUNTS, INDIVIDUAL) == 490_650_619
    assert capacity(MIXED_COUNTS, INDIVIDUAL, highest=True) == 497_397_431
    assert prior.fees.menu.M == 1_047_024
    assert prior.fees.menu.SHIFTS == SHIFTS
    before, after = (prior.fees.coverage.deadlines(n, prior.BASELINE.rank)
                     for n in (INDIVIDUAL, GROUPED))
    assert before[:-1] == after[:-1] and before[-1][1] == after[-1][1]
    for s, p in ((6_885_231, 11_020_750), (9_000_000, 13_500_000),
                 (12_000_000, 18_000_000), (43_646_665, 69_862_433), (110_000_000, 160_000_000)):
        report(price(s, p))
    assert price(9_000_000, 13_500_000).absolute[0] > 0
    assert price(12_000_000, 18_000_000).absolute[1] < 0
    assert price(110_000_000, 160_000_000).repeat_ns > 2_400_000*NS
    crossings()
    old = price(6_885_231, 11_020_750)
    assert scan_cost(old, 25_192_024_854) == (0, 0, RELEASE)
    assert scan_cost(old, 25_192_024_853)[:2] == (0, 0)
    ceiling = 25_192_024_854 + floor(RELEASE*YEAR/GROUPS)
    assert scan_cost(old, ceiling)[2] > 0 > scan_cost(old, ceiling+1)[2]
    print("Only final scan, last positive saving ns", ceiling)
    samples = {d: {arm: [base+x for x in (0, 3, 5, 1, 4, 2)]
                   for arm, base in zip("STP", starts, strict=True)}
               for d, starts in [(484, (5_500_000, 5_200_000, 9_750_000)),
                                 (538, (5_300_000, 5_800_000, 9_500_000))]}
    result = summarize(samples)
    assert result == {"median": price(5_800_003, 9_750_003),
                      "maximum": price(5_800_005, 9_750_005)}
    bad = samples[538]
    for invalid in ({484: samples[484]}, {484: bad, 538: {}},
                    *({484: samples[484], 538: dict(bad, T=val)}
                      for val in ([1]*5, [1]*7, [0]*6, [-1]*6, [True]*6, [0.5]*6))):
        try:
            summarize(invalid)
        except ValueError:
            continue
        raise AssertionError("Accepted invalid block rates")
    print("Synthetic median, maximum, and eight input rejection cases passed")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--ns", type=int, nargs=2, metavar=("S", "P"))
    parser.add_argument("--scan-ns", type=int)
    args = parser.parse_args()
    if args.ns:
        quoted = price(*args.ns)
        report(quoted)
        if args.scan_ns is not None:
            report_scan(quoted, args.scan_ns)
    elif args.scan_ns is not None:
        parser.error("--scan-ns requires --ns S P")
    else:
        checks()
