"""Matched depth, proof, and arithmetic sensitivities for C = 4(xy)^4."""
from collections import Counter
from contextlib import redirect_stdout
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
from math import ceil, prod
from random import Random

from flint import arb, ctx, fmpz

import gfn_family_four_twist as family
import gfn_family_square_cost as square
from gfn_discovery_rotated_carry import S, T, bounds, replay
from gfn_discovery_rotated_emit import plan as carry_plan
from gfn_family_square_sign import interval_bound, rational_check
from gfn_symmetric_carry import seconds, side_tree


N = family.N
YEAR = square.YEAR
SUFFIX = 2*N-1
TERMINAL = (1239, 1239, 17, 17)
SPACING = F(498_989_671_330, 489_359_784_594)
HOST = F("1.6056234")  # Larger of the two measured CPU ratios, rounded up.
LIVE = "350ee6f0f8bfd4e5960e7efb10056f13fd7e057531ba0b071b7063b4a43ef79a"
TARGET = D(".500089126765061")
SURVIVAL = (19087, 19201)


def height(z):
    return int((arb(4*int(z)**4).log()*N/arb(2).log()).floor().unique_fmpz())


def inventory():
    x, y = (family.axis(*pair) for pair in family.AXES)
    live = family.screen(x, y, family.candidates(x, y))
    assert len(live) == 5_065_599 and sha256(live).hexdigest() == LIVE
    rate = family.variance()
    shortage = max(family.stock(h, len(live), rate) for h in SURVIVAL)
    assert shortage == 25 and 2*(-arb(27)).exp() < arb("1e-10")
    lo, hi = height(live[0])-374, height(live[-1])-38
    assert (lo, hi) == (332_192_689, 333_190_937)
    # For any W in [2^37,2^373), bound both ends for an entire run of
    # increasing z. Charge the longer power but only guaranteed whole spans.
    groups = Counter()
    for start in range(0, len(live), 4096):
        part = live[start:start+4096]
        b = (height(part[0])-374)//square.SPAN
        upper = height(part[-1])-38
        bucket = min(hi, square.BUCKET*ceil(F(upper, square.BUCKET)))
        assert b in (316, 317) and upper <= bucket
        groups[b, bucket] += len(part)
    assert groups.total() == len(live)
    print("Groups, live steps, shortage", len(groups), lo, hi, shortage)
    return live, [(b, 2, upper, count) for (b, upper), count in groups.items()], lo, hi, D(shortage)


def proof_checks(live, *, even=False):
    assert family.Q == S*T and family.MAXIMUM < 1 << 40
    assert prod(family.primes_through(37)[2:]) > family.MAXIMUM
    assert 3*372+746//9+373//9 == TERMINAL[0]
    assert 2*333 < 4*N and F(9, 2**37) < F(1, 10**10)
    assert len(square.REPLAY) == 12
    assert all((p-1) % (2*N) == 0 and fmpz(p).is_prime() for p in square.REPLAY)
    assert prod(square.REPLAY) > 2*N*(family.HIGH+2**24)**2
    assert 2*3**4095 < family.LOW**41
    stats = Counter()
    rng = Random(20261223913)
    words = bounds(15)
    fixtures = live if even else [int(live[i*(len(live)-1)//16]) for i in range(17)]
    for z in fixtures:
        radix = 4*z**4
        odd = z//(z & -z)
        assert odd > 1 and (even or odd == z)
        factors = fmpz(odd).factor()
        assert prod(int(p)**e for p, e in factors) == odd
        components = [square.grid.carry.grid.component(int(p), 37) for p, _ in factors]
        w = prod(components)
        assert 1 <= len(components) <= 9 and z**16 % w == 0 and 2**37 <= w < 2**373
        assert w//prod(int(p) for p, _ in factors) < 2**333
        full, sides, work = side_tree(3, 1_000_000_007, components)
        assert full == pow(3, w, 1_000_000_007)
        assert sides == [pow(3, w//q, 1_000_000_007) for q in sorted(components, reverse=True)]
        assert all(a <= b for a, b in zip(work, TERMINAL, strict=True))
        assert family.Q >= family.RATIO*radix**2
        replay(radix, rng, words, stats, plan=carry_plan(radix))
    assert stats["connected squares"] == 16*len(fixtures)
    assert stats["checkpoint pairs"] == 18*len(fixtures)
    print("Rotated controls", dict(stats))
    # Reduced exponents permit independent exact primality checks. Retain
    # just p per distinct odd prime here, which forces order equal to M.
    sample = Counter()
    for n in (2, 4, 8):
        for z in range(5, 2001, 1 if even else 2):
            odd = z//(z & -z)
            if z % 3 == 0 or odd == 1:
                continue
            m = (4*z**4)**n
            sides = [int(p) for p, _ in fmpz(odd).factor()]
            w = prod(sides)
            base = pow(3, m//(2*w), m+1)
            value, leaves, _ = side_tree(base, m+1, sides)
            assert value == pow(3, m//2, m+1)
            assert leaves == [pow(3, m//(2*p), m+1) for p in sorted(sides, reverse=True)]
            prime = bool(fmpz(m+1).is_prime())
            passed = value == m and m not in leaves
            assert not passed or prime
            assert not prime or value == m
            sample[prime, passed] += 1
    assert sample[True, True] and sample[False, False]
    print("Reduced controls (prime, proof pass)", dict(sample))
    limit = square.WINDOWS << 46
    assert interval_bound(limit, 4*N)*10**6 < 120
    assert rational_check(limit, 4*N)*10**6 < 120
    print("Conditional sign product log error ppm", (interval_bound(limit, 4*N)*10**6).str(10))
    return square.grid.carry.pool.upward(seconds(TERMINAL))


def check_spans(lo, hi):
    s = square.SPAN
    assert 316*s+square.PLAIN < lo < 317*s < hi < 318*s
    for t in (lo, 317*s-1, 317*s, *range(317*s+1, 317*s+square.PLAIN+2), hi):
        position = mixed = plain = 0
        b = t//s
        for size in square.lengths(t, square.PLAIN):
            if position+size <= t-SUFFIX:
                mixed += square.full(size, square.MIXED)
            elif position >= t-SUFFIX:
                plain += square.full(size, square.PLAIN)
            position += size
        assert position == t and mixed >= (b-4)*square.M and plain >= 3*square.P
    assert square.exit_cap(317, 2) <= square.exit_cap(316, 2) < 13959


def score(jobs, probability, shortage, windows):
    # Transfer the same pressure/gross calculation, with the larger
    # worst-case two-row minor replacing the square family's numerator 9.
    value, grants = square.delivery(jobs, probability, shortage, windows)
    return value-D(family.INDEX-9)/((windows << 22)-1), grants


def crossing(windows, density, shortage):
    bits = square.menu.grid.BITS(4*windows)
    p = square.grid.PROBABILITY*density*bits
    target = D(".500089191181394") if density == D(".95") else TARGET
    n = ceil((1-target-square.grid.DEBIT).ln()/(1-p).ln())
    for _ in range(10):
        if n > square.CAP:
            assert score(square.CAP, p, shortage, windows)[0] < target
            return None
        value, grants = score(n, p, shortage, windows)
        if value >= target:
            break
        n += ceil((target-value)/(p*(1-p)**n))
    while score(n-1, p, shortage, windows)[0] >= target:
        n -= 1
    previous = score(n-1, p, shortage, windows)[0]
    value, grants = score(n, p, shortage, windows)
    assert previous < target <= value
    return square.menu.grid.depth.Plan("twist", windows, n, grants, value, D(0), D(0)), previous


@dataclass(frozen=True)
class Point:
    bits: D
    plan: square.menu.grid.depth.Plan
    previous: D
    fixed: F
    late: F
    remaining: F
    accelerated: F

    def total(self, screen=F(1), mixed=F(1)):
        return self.fixed+self.remaining+self.accelerated*mixed+self.late*screen


def price(windows, density, shortage, groups, fees):
    result = crossing(windows, density, shortage)
    if result is None:
        return None
    plan, previous = result
    fixed, late = square.charges(plan, fees)
    remaining, steps = square.most_expensive(groups, plan.jobs, square.RATE)
    return Point(square.menu.grid.BITS(4*windows), plan, previous, fixed/YEAR, late/YEAR,
                 remaining/YEAR, steps*square.RATE/YEAR)


def direct(point, groups, screen, mixed):
    # Remove the cheapest classes from the full cost, then challenge
    # the accounting at the actual scalar and at the break-even scalar.
    rate = square.RATE*mixed
    ranked = sorted((left+steps*rate, count) for left, steps, count in groups)
    unpaid = sum(n for _, n in ranked)-point.plan.jobs
    fee = sum(cost*n for cost, n in ranked)
    for cost, count in ranked:
        take = min(unpaid, count)
        fee -= take*cost
        unpaid -= take
    assert unpaid == 0
    return fee/YEAR+point.fixed+screen*point.late


def show(label, point, groups, reference, screen, mixed):
    total = direct(point, groups, screen, mixed)
    plan = point.plan
    tie = square.threshold(groups, plan.jobs, (reference-point.fixed-screen*point.late)*YEAR)
    assert direct(point, groups, screen, tie/square.RATE) == reference
    assert total == point.total(screen, mixed)
    print(label, "bits, windows, jobs, grants, cost, saved %, speedup, mixed tie ms",
          round(point.bits, 5), plan.windows, plan.jobs, plan.grants,
          *(round(float(v), 8) for v in (total, 100*(1-total/reference), reference/total, tie)))
    print("Prior and selected", round(point.previous, 16), round(plan.score, 16))
    print("Eligible, remaining, fixed, late", *(round(float(v), 6) for v in
          (point.accelerated*mixed, point.remaining, point.fixed, point.late*screen)))


def campaign():
    live, classes, lo, hi, shortage = inventory()
    terminal = proof_checks(live)
    del live
    check_spans(lo, hi)
    fees = square.overheads({4: (lo-SUFFIX, hi-SUFFIX, SUFFIX)}, terminal)
    groups = square.coefficients(classes)
    nominal = F(square.CONTROLS[D(1)])
    coarse = square.coefficients([(316, 2, hi, square.CAP)])
    audit = price(square.WINDOWS, D(1), shortage, coarse, fees)
    assert round(audit.total(), 6) == F("91570.363404")
    show("Upper control", audit, coarse, nominal, F(1), F(1))
    counts = []
    for tick in range(82*16, 85*16+1):
        power = 1 << (tick-46*16)
        windows = ceil(D(power)**(D(1)/16))
        assert (windows-1)**16 < power <= windows**16
        counts.append(windows)
    assert square.WINDOWS in counts and len(counts) == 49
    for density, base in square.CONTROLS.items():
        reference = F(base)
        menu = [row for w in counts if (row := price(w, density, shortage, groups, fees))]
        print("Relative yield, covered points", density, len(menu))
        for screen in square.SCREENS:
            row = min(menu, key=lambda r:r.total(screen))
            show(f"Screen {screen}", row, groups, reference, screen, F(1))
        if density == 1:
            fixed, = [r for r in menu if r.plan.windows == square.WINDOWS]
            show("Common windows", fixed, groups, nominal, F(1), F(1))
            original = min(menu, key=lambda r:r.total())
            for screen in square.SCREENS:
                stress = min(menu, key=lambda r:r.total(screen, SPACING))
                show(f"Spacing, screen {screen}", stress, groups, nominal, screen, SPACING)
            for factor in (F(1), SPACING):
                host = min(menu, key=lambda r:r.total(HOST, factor))
                show(f"Host transfer, mixed factor {float(factor):.8f}", host, groups,
                     nominal, HOST, factor)
            screen_tie, depth = max(((nominal-row.total(0, SPACING))/row.late, row.bits)
                                    for row in menu)
            print("Best screen ratio to tie at spacing, depth", float(screen_tie), round(depth, 5))
            print("Best mixed ratio to tie at host price",
                  float(max((nominal-r.fixed-r.remaining-HOST*r.late)/r.accelerated for r in menu)))
            at_tie = (nominal-original.total(0, SPACING))/original.late
            print("Screen to tie at original depth and spacing", float(at_tie))
            loss = price(original.plan.windows, D(".99"), shortage, groups, fees)
            for factor in (F(1), SPACING):
                print("One percent lower yield here only, jobs, years, saved",
                      loss.plan.jobs, float(loss.total(1, factor)), float(nominal-loss.total(1, factor)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        campaign()
