"""Matched delivery and check prices for two-span verification on the 42-bit list."""

from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction
from functools import cache
from math import comb, factorial

from flint import ctx

from gfn_discovery_pair_check import max_cost
from gfn_discovery_pair_recovery import BILLS
from gfn_discovery_prefix42 import CASES, WINDOWS, YEAR, blocks, costs, inventory, limits
from gfn_rectangular_stream import PRODUCT, SECOND, SQUARE


PAIRS = 149
SINGLES = 318-2*PAIRS
SLOTS = 160
PAID = 8
TERMINAL = 12_000
PENULTIMATE = 12
ALARM = D("7.462e-12")
POWER = D("2915382.957012")
RISK_EXPONENT = 22
REFERENCE = {D(1): D("95750.485438"), D(".99"): D("96701.899"), D(".95"): D("100753.859")}


def exponent(mean, first):
    if first <= mean:
        return D(0)
    return first*(D(first)/mean).ln()-first+mean


def allowance(mean):
    """Bernstein inversion. Check the stronger exponential bound at the first denial."""
    if mean == 0:
        return 0
    z = D(RISK_EXPONENT)
    cap = int(mean+z/3+(2*mean*z+(z/3)**2).sqrt())
    assert exponent(mean, cap+1) >= z
    return cap


@dataclass(frozen=True)
class Result:
    jobs: int
    tickets: int
    risk: D
    score: D


def parameters(severity, inflation):
    pool = blocks.RECOVERY.pool
    mean = (pool.ONE if severity == 1 else pool.TWO)*blocks.depth.GRID.INFLATION*inflation
    count = 2//severity+1
    incident = 1-(-mean).exp()+ALARM
    single = mean**count/factorial(count)+ALARM
    pair = (2*mean)**count/factorial(count)+2*ALARM
    multiple = (2*mean)**2/2+2*ALARM if severity == 1 else 2*incident
    return incident, single, pair, multiple


@cache
def reserve(n, inflation, slots):
    """Use uniform labels for original spans and a separately capped paid subsequence."""
    total = 0
    for severity in (1, 2):
        u, _, _, multiple = parameters(severity, inflation)
        fixed = 32*slots+allowance(PAIRS*n*multiple)
        count = fixed+allowance(318*n*u)
        while True:
            price = fixed+allowance((318*n+count)*u)+allowance(count*u)
            if price <= count:
                break
            count = price
        total = max(total, count)
    return total


def cap_exponents(n, tickets, severity, inflation, slots):
    u, q, pair_q, _ = parameters(severity, inflation)
    rates = ((PAIRS*n*pair_q+(SINGLES*n+tickets)*q, slots+1),
             ((n+tickets)*q, PENULTIMATE+1),
             ((n+TERMINAL)*u, TERMINAL-PENULTIMATE*PAID+1))
    return tuple(exponent(mean, k) for mean, k in rates)


def risk(n, severity, inflation):
    """The constant six-tail debit is valid only at a funded crossing."""
    u, q, pair_q, _ = parameters(severity, inflation)
    first = PAIRS*pair_q+SINGLES*q+(4*PAIRS+SINGLES)*u*q/(1-u)
    exhausted = 318*n*u**PAID
    return first+exhausted+6*(-D(RISK_EXPONENT)).exp()


def score(n, density, inflation):
    baseline = CASES[density][0]
    margin = blocks.MARGIN-(n-baseline)
    assert 0 < margin <= blocks.MARGIN and n-baseline <= 1000
    missed = blocks.loss(baseline)*(D(blocks.MARGIN)/margin)**3
    p = blocks.depth.GRID.PROBABILITY*density*blocks.depth.depth(WINDOWS)
    failure = max(risk(n, law, inflation) for law in (1, 2))
    gross = (1-missed/n)*(1-(1-p)**n)
    debit = blocks.depth.GRID.DEBIT+D(3)/((WINDOWS << 22)-1)
    return gross*(1-failure)-debit


@cache
def required_jobs(density, target, inflation):
    lo = CASES[density][0]
    hi = lo+1000
    assert score(lo, density, inflation) < target <= score(hi, density, inflation)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if score(mid, density, inflation) < target:
            lo = mid
        else:
            hi = mid
    return hi


class InsufficientReserve(ArithmeticError):
    pass


def crossing(density, target, inflation, slots, display=False):
    # A trial bracket endpoint can be infeasible even when the actual quota fits.
    hi = required_jobs(density, target, inflation)
    tickets = reserve(hi, inflation, slots)
    for severity in (1, 2):
        exponents = cap_exponents(hi, tickets, severity, inflation, slots)
        if min(exponents) < RISK_EXPONENT:
            raise InsufficientReserve("a fixed reserve is too small", severity, min(exponents))
        if display:
            u, _, _, multiple = parameters(severity, inflation)
            print("Severity, overload/penultimate/terminal exponents",
                  severity, *(round(x, 5) for x in exponents))
            print("Caps on incident attempts, affected pairs, incident repairs, contamination",
                  allowance((318*hi+tickets)*u), allowance(PAIRS*hi*multiple),
                  allowance(tickets*u), 32*slots)
    failure = max(risk(hi, law, inflation) for law in (1, 2))
    result = Result(hi, tickets, failure, score(hi, density, inflation))
    lo = hi-1
    previous = score(lo, density, inflation)
    assert previous < target <= result.score
    if display:
        print("New jobs, grants, total risk, previous, target, score", hi, result.tickets,
              *(round(x, 16) for x in (result.risk, previous, target, result.score)))
    return result


def adjustments(jobs, grants, slots):
    (s, p), (both_s, both_p) = max_cost()
    gain = D((2*s-both_s)*SQUARE+(2*p-both_p)*PRODUCT)/SECOND
    control = 1+D(16*PRODUCT)/SECOND
    # Up to two diagnostic right sides plus separate fences and copies per pair.
    assert 2*D(s*SQUARE+p*PRODUCT)/SECOND+20 < 60
    return (gain*PAIRS*jobs, control*PAIRS*jobs, D(60*grants),
            2*(slots-41)*POWER, D(86400))


@cache
def original_target(density):
    n, grants = CASES[density][:2]
    target, previous = blocks.delivery(n, density, WINDOWS)
    assert grants == previous
    return target


def price(keys, density, inflation=D(1), display=False, slots=SLOTS):
    assert slots >= 41
    n, grants = CASES[density][:2]
    target = original_target(density)
    cutoffs = limits(n)
    assert (cutoffs[-1][1]*12 >= 25*(n+blocks.MARGIN))
    result = crossing(density, target, inflation, slots, display)
    added = result.jobs-n
    capacity, stop = cutoffs[-1]

    def original(size, tickets, chance, rows):
        fees = tuple(blocks.amount(t, size) for t in blocks.ceilings(keys, rows))
        if inflation == 1 and slots == SLOTS:
            bill = next(row for row in BILLS if row[0] == n)
            assert bill[:4] == (n, grants, result.jobs, result.tickets)
            assert fees[1] == D(bill[4 if size == n else 5])
        if display:
            print("Primary powers before K credit, ms", *fees)
        return costs(density, WINDOWS, size, tickets, chance, fees, True)

    base = original(n, grants, target, cutoffs)
    expected = REFERENCE[density]
    assert round(base[0], -expected.as_tuple().exponent) == expected
    resized = original(result.jobs, result.tickets, result.score,
                       cutoffs[:-1]+[(capacity+added, stop)])
    gross, *charges = adjustments(result.jobs, result.tickets, slots)
    net = (gross-sum(charges))/YEAR
    updated = tuple(x-net for x in resized)
    delta = tuple(x-y for x, y in zip(base, updated, strict=True))
    if display:
        print("Gross, staging, diagnoses, extra replays, day in T4-years",
              *(round(x/YEAR, 8) for x in (gross, *charges)))
        print("Base, resized, new, saved by stress")
        for row in zip(base, resized, updated, delta, strict=True):
            print(*(round(x, 8) for x in row))
        print("Percent, speedup, additional seconds per pair to tie",
              round(100*delta[0]/base[0], 8), round(base[0]/updated[0], 9),
              round(delta[0]*YEAR/(PAIRS*result.jobs), 6))
    return result, delta


def controls():
    # Bound actual binomial tails for each small cutoff with exact rational masses.
    comparisons = 0
    for count in (4, 7, 12, 25):
        for p in (Fraction(1, 100), Fraction(1, 5), Fraction(1, 2)):
            for k in range(1, count+1):
                exact = sum(comb(count, i)*p**i*(1-p)**(count-i) for i in range(k, count+1))
                upper = (-exponent(D(count*p.numerator)/p.denominator, k)).exp()
                assert D(exact.numerator)/exact.denominator <= upper
                comparisons += 1
    print("Finite tail checks", comparisons)


def sensitivity(keys, density, delta):
    previous = D(1), delta
    failures = set()
    for i in range(1, 101):
        factor = 1+D(i)/1000
        try:
            result, savings = price(keys, density, factor)
        except InsufficientReserve as exc:
            print("Last funded point, nominal and slow", previous[0],
                  *(round(x, 6) for x in previous[1][::2]))
            print("First unfunded point, severity, exponent", factor, exc.args[1],
                  round(exc.args[2], 6))
            return
        for j in (0, 2):
            # The shared screen fee cancels up to the last rounded Decimal digits.
            assert abs(savings[j]-savings[j+1]) < D("1e-48")
            assert savings[j] <= previous[1][j]
            if savings[j] <= 0 and j not in failures:
                failures.add(j)
                print("Cost index, last pass, saving, first loss, saving",
                      j, previous[0], round(previous[1][j], 6), factor, round(savings[j], 6))
        if i in (10, 25, 50):
            print("Incident factor, jobs, tickets, nominal and slow saving", factor,
                  result.jobs, result.tickets, *(round(x, 6) for x in savings[::2]))
        if len(failures) == 2:
            return
        previous = factor, savings
    raise AssertionError("extend sensitivity range")


def expand_reserve(keys):
    density, factor = D(".95"), D("1.05")
    for slots in range(SLOTS, SLOTS+50):
        try:
            result, savings = price(keys, density, factor, slots=slots)
        except InsufficientReserve as exc:
            print("Underfunded at 5%, slots and exponent", slots, round(exc.args[2], 8))
            continue
        assert slots > SLOTS
        exponents = cap_exponents(result.jobs, result.tickets, 1, factor, slots)
        print("First funded slots, jobs, grants, exponents, nominal and slow saving", slots,
              result.jobs, result.tickets, *(round(x, 8) for x in (*exponents, *savings[::2])))
        return
    raise AssertionError("expand reserve range")


def slower_replays(saving):
    seconds = 8225+D("1.10")*(332_824_911*D(".043646665")+3*D("23.362664"))
    extra = 2*(SLOTS-41)
    common = 164*(seconds-D("2915382.957011"))/YEAR
    added = extra*(seconds-POWER)/YEAR
    assert round(common, 6) == D("67.934664")
    tie = ((POWER+saving*YEAR/extra-8225)/D("1.10")-3*D("23.362664"))*1000/332_824_911
    print("Slow replay seconds, common years, extra years, saving, break-even ms per step",
          *(round(x, 8) for x in (seconds, common, added, saving-added, tie)))


def main():
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        controls()
        with redirect_stdout(None):
            keys = inventory()[-1]
        for density in CASES:
            print("Relative rate", density)
            _, delta = price(keys, density, display=True)
            assert min(delta) > 0
            if density == 1:
                slower_replays(delta[0])
            sensitivity(keys, density, delta)
        expand_reserve(keys)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    main()
