"""Audit proof lengths, conditional supply and the phase timing needed for parity."""

from collections import Counter, defaultdict
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction
from itertools import combinations
from math import gcd, prod

from flint import arb, ctx, fmpz

import gfn_aligned_octet_quota as grid
from gfn_aligned_octet_boundary import REPLAY
from gfn_aligned_octet_moment import energy_coefficient, supply_score
from gfn_aligned_octet_price import V_RATES
from gfn_discovery_direct_budget import PREMIUM, fees
from gfn_discovery_direct_price import ARMS
from gfn_discovery_parity_grid import HIGH, LOW, N, RATIO, SIZE, T, VARIABLE, study
from gfn_discovery_wide_price import BOUNDED


YEAR = grid.YEAR
SPAN = grid.carry.SPAN
_, MIXED, PLAIN = V_RATES
# Upward-rounded achieved scores and nominal bounded prices from the
# balanced schedule in gfn_discovery_survival.py, by assumed density.
SURVIVAL_CONTROL = {
    D(1): (D(".500088382620094159"), D("112524.691365")),
    D(".99"): (D(".500088699687075416"), D("113642.000729")),
}


def small_powers(d):
    """Retain one side per distinct odd prime, including those dividing d repeatedly."""
    parts = grid.carry.grid.factors(d)
    assert prod(p**v for p, v in parts.items()) == d//(d & -d)
    assert all(p >= 5 and fmpz(p).is_prime() for p in parts)
    return [grid.carry.grid.component(p, 37) for p in parts]


def phase_lengths(columns, rows, live):
    limits = defaultdict(list)
    for row, mask in zip(rows, live, strict=True):
        if not mask:
            continue
        # Triple products decrease with bit number.
        limits[row.d].extend(row.key*columns[i][0]
                             for i in (mask.bit_length()-1, (mask & -mask).bit_length()-1))
    phases = {}
    digits = []
    sides = Counter()
    misses = []
    with ctx.workprec(192):
        for d, endpoints in sorted(limits.items()):
            s = (d & -d).bit_length()-1
            u = d >> s
            plain = s*N-1
            extra = small_powers(d)
            sides[5+len(extra)] += 1
            assert u**16 % prod(extra) == 0
            misses.append(sum(Fraction(1, w) for w in extra)+Fraction(5, min(VARIABLE)**2))
            mixed = []
            for base in (min(endpoints), max(endpoints)):
                core = base//d
                assert d*core == base and not base % 2 and base % 3
                assert LOW <= base <= HIGH and T >= RATIO*d*base
                w = core**2*prod(extra)
                index = core*prod(extra)//prod(grid.carry.grid.factors(d))
                assert w < 1 << 381 and index < 1 << 224 and 448 < 2*s*N
                # Direct and split forms of floor(log2(C^N/(2W))).
                size = N*arb(base).log()
                decimal = (size/arb(10).log()).floor().unique_fmpz()+1
                assert decimal == (N*arb(base+1).log()/arb(10).log()).floor().unique_fmpz()+1
                assert decimal >= 100_000_000 and size < grid.carry.HEIGHT*arb(2).log()
                digits.append(int(decimal))
                power = (N*arb(u).log()+(N-2)*arb(core).log()-arb(prod(extra)).log())
                steps = int((power/arb(2).log()).floor().unique_fmpz())
                direct = (size-arb(2*w).log())/arb(2).log()
                assert steps+plain == direct.floor().unique_fmpz()
                assert 316*SPAN+grid.carry.checks.PLAIN < steps+plain < 318*SPAN
                assert steps < 316*SPAN
                mixed.append(steps)
            phases[d] = (*mixed, plain)
    assert sides == {5: 1, 6: 38, 7: 22} and max(misses) < Fraction(1, 10**10)
    low = min(map(min, limits.values()))
    high = max(map(max, limits.values()))
    assert len(REPLAY) == 12 and all(fmpz(q).is_prime() and (q-1) % (2*N) == 0 for q in REPLAY)
    assert prod(REPLAY) > 2*N*(high+2**24)**2 and 2*3**4095 < low**41
    print("Live base extrema, digits", low, high, min(digits), max(digits))
    print("Minimum Q/C², side counts, random witness miss ceiling",
          min(T/(d*max(values)) for d, values in limits.items()), dict(sides), float(max(misses)))
    print("Total steps, mixed max, plain min/max",
          min(a+c for a, _, c in phases.values()), max(b+c for _, b, c in phases.values()),
          max(b for _, b, _ in phases.values()), min(c for _, _, c in phases.values()),
          max(c for _, _, c in phases.values()))
    return phases


def terminal_price(columns, rows, live):
    """Charge both subtrees but finish the sign once, on the triple side."""
    weights = [int(D(str(r))*10**6) for r in grid.RATES]

    def cost(group, extra, finish):
        powers = [VARIABLE[i]**2 for i in group]+extra
        full, sides, counts = grid.carry.side_tree(7, 1_000_000_007, powers)
        w = prod(powers)
        assert full == pow(7, w, 1_000_000_007)
        assert sides == [pow(7, w//p, 1_000_000_007) for p in sorted(powers, reverse=True)]
        # The whole-subtree power supplies the input to the opposite subtree.
        return sum(rate*(count+root-(0 if finish else last))
                   for rate, count, root, last in zip(weights, counts, grid.power_cost(w),
                                                       grid.power_cost(min(powers)), strict=True))

    left = [cost(group, [], True) for _, group in columns]
    right = [cost(row.pair, small_powers(row.d), False) for row in rows]
    order = sorted(range(len(left)), key=left.__getitem__, reverse=True)
    peak = max(amount+next(left[i] for i in order if mask >> i & 1)
               for amount, mask in zip(right, live, strict=True) if mask)
    return grid.carry.pool.upward(10+D(peak)/10**9)


def overheads(phases, terminal):
    with redirect_stdout(None):
        _, initial, retry, _ = fees()
    total = max(b+c for _, b, c in phases.values())
    mixed = max(b for _, b, _ in phases.values())
    spans = (mixed+SPAN-1)//SPAN
    checks = grid.carry.checks
    rates = (checks.interval(checks.MIXED, True)[0], checks.interval(checks.PLAIN, False)[0],
             checks.cap(checks.PLAIN, 2, 2, False, grid.RATES))
    old = grid.carry.pool.envelope("Control", rates, 310)
    allowance = grid.carry.pool.envelope("Parity", rates, spans)
    assert old.initial == D("18316.878550") and old.repeat == allowance.repeat
    assert spans <= 316 and (SPAN-1)//min(checks.MIXED, checks.PLAIN)+1 == 683
    initial += allowance.initial-old.initial+3*(terminal-D("18.919517"))
    replay = grid.carry.replay
    products = replay.ROWS+(mixed+replay.WIDTH-1)//replay.WIDTH
    confirm = 8225+D("1.10")*(total*replay.SQUARE+products*replay.PRODUCT+3*terminal)
    fixed = 7200+100*YEAR+41*(3045904+3*terminal)+164*confirm
    fixed += PREMIUM*grid.RECOVERY.TERMINAL*3*terminal
    print("Terminal copy, spans, checks, replay products, replay seconds",
          terminal, spans, allowance.initial, products, confirm)
    print("Primary, retry, fixed years", round(initial, 9), retry, round(fixed/YEAR, 9))
    return initial, retry, fixed


def replacement(multipliers, windows):
    """At late gates model fresh lifts of every odd factor, including those in d."""
    factors = {d: grid.carry.grid.factors(d) for d in multipliers}
    indices = Counter()
    for a, b in combinations(multipliers, 2):
        x, y = factors[a], factors[b]
        indices[gcd(*(x.get(p, 0)-y.get(p, 0) for p in x.keys() | y.keys()))] += 1
    assert indices == {1: 1825, 2: 4, 3: 1}
    debit = D(max(indices))/((windows << 22)-1)
    print("Equal-core difference indices, late replacement debit", dict(indices), float(debit))
    return debit


def quotas(bits, moments, mean, debit):
    _, count, second, fourth = moments
    energy = sum(energy_coefficient(t) for t in range(1, 6))
    assert energy == 4652 and count <= second
    moment = Fraction(fourth, 4)+Fraction(3*(second**2-fourth), 16)
    moment += Fraction(energy*second**2, 2*1023**2)
    for density, previous, target, _ in ARMS:
        # A group of size m has variance at most m²/4. The earlier quota
        # routine uses its live argument as four times the variance ceiling.
        conservative, _ = grid.quota(bits, density, live=second, mean=mean, target=target+debit)
        probability = grid.PROBABILITY*density*bits
        assert supply_score(previous-1, probability, 0, mean=mean)[0] < target
        for jobs in range(previous, conservative+1):
            score, starts, missing = supply_score(jobs, probability, moment, mean=mean)
            if score-debit >= target:
                break
        prior = supply_score(jobs-1, probability, moment, mean=mean)[0]
        assert prior-debit < target <= score-debit
        revised_target, revised_budget = SURVIVAL_CONTROL[density]
        assert prior-debit < revised_target <= score-debit
        print("Grouped fourth moment quota, retries, shortage, adjacent net scores",
              jobs, starts, round(missing, 9), round(prior-debit, 14), round(score-debit, 14))
        yield jobs, starts, revised_budget


@dataclass(frozen=True)
class Budget:
    density: D
    jobs: int
    starts: int
    cap: D
    overhead: D
    screen: D

    @property
    def repeat(self):
        return PREMIUM*self.starts*SPAN

    def bridge(self, extra_ms=1):
        spans = 318*self.jobs+PREMIUM*self.starts
        return spans*(1367*extra_ms+D("160.2131"))/(1000*YEAR)

    def arithmetic(self, primary_ms, mixed, plain):
        """All primary milliseconds, plus every retry at the slower phase."""
        if not all(rate.is_finite() and rate > 0 for rate in (mixed, plain)):
            raise ValueError("require finite positive phase rates")
        return (primary_ms+self.repeat*max(mixed, plain))/(1000*YEAR)


def budgets(columns, rows, live, moments):
    phases = phase_lengths(columns, rows, live)
    initial, retry, fixed = overheads(phases, terminal_price(columns, rows, live))
    windows = int((D(2)**(grid.DEPTH-44)).to_integral_value(rounding=ROUND_CEILING))
    bits = 44+D(windows).ln()/D(2).ln()
    assert grid.DEPTH <= bits < grid.DEPTH+D("1e-10")
    mean = D(".90")*32*moments[1]/bits
    assert mean >= 1_620_000
    screening = (grid.EARLY+(windows-(1 << 26))*grid.FEE/YEAR)*(2*SIZE)/5300
    debit = replacement(phases, windows)
    print("Windows, effective bits, conditional mean, screen years",
          windows, round(bits, 12), round(mean, 8), round(screening, 9))
    cases = []
    for density, plan in zip(SURVIVAL_CONTROL, quotas(bits, moments, mean, debit), strict=True):
        jobs, starts, revised_budget = plan
        assert revised_budget == SURVIVAL_CONTROL[density][1]
        other = (jobs*initial+starts*retry+fixed+3*86400)/YEAR
        cases.append(Budget(density, jobs, starts, revised_budget, other, screening))
    return phases, cases


def campaign():
    phases, cases = budgets(*study())
    amounts = {d: b*MIXED+c*PLAIN for d, (_, b, c) in phases.items()}
    print("Max charge d", max(amounts, key=amounts.get))
    for case, budget in zip(cases, BOUNDED, strict=True):
        main = case.arithmetic(case.jobs*max(amounts.values()), MIXED, PLAIN)
        other, screening, revised_budget = case.overhead, case.screen, case.cap
        bridge = case.bridge()
        print("Phase, overhead, adverse bridge years", round(main, 6), round(other, 6),
              round(bridge, 6))
        for factor, surcharge in ((1, 0), (D("1.25"), 0), (D("1.25"), bridge)):
            base = main+other+screening*factor+surcharge
            needed = (base-budget)/main
            trial = base-main/20
            assert abs(base-main*needed-budget) < D("1e-45")
            print("Screen factor, extra, total, phase break-even %, trial, saving %, speedup",
                  factor, round(surcharge, 6), round(base, 6), round(100*needed, 6),
                  round(trial, 6), round(100*(1-trial/budget), 6), round(budget/trial, 8))
            print("Revised nominal budget, uniform break-even %, saving % at 5% phase cut",
                  revised_budget, round(100*(base-revised_budget)/main, 6),
                  round(100*(1-trial/revised_budget), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable proof and quota checks")
    with localcontext() as context:
        context.prec = 60
        campaign()
