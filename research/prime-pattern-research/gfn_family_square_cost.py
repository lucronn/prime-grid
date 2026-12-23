"""Conditional proof and price envelope for the frozen square/twice-square family.

All stock and timing inputs are hypotheses.  The pre-screen height histogram
bounds any selected distinct list, irrespective of which jobs survive.
"""

from argparse import ArgumentParser
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
from math import ceil, prod

import numpy as np
from flint import arb, ctx, fmpz

from gfn_aligned_octet_boundary import REPLAY
from gfn_discovery_joint_coverage import M, P, full
from gfn_discovery_parity_price import grid, overheads, small_powers
from gfn_family_distinct import RATE, TARIFF
from gfn_family_intervals import MIXED, PLAIN, SPAN, WINDOWS, lengths, menu
from gfn_family_ordinal_price import CONTROLS
from gfn_family_square_supply import HIGH, LOW, N, decomposition, geometry


YEAR = menu.YEAR  # milliseconds
BUCKET = 1 << 14
CAP = 1_670_000
RECOVERY = grid.RECOVERY
PREMIUM = F(21, 20)
SCREENS = (F(1), F(3, 2), F(2))


@cache
def subtree(powers, finish):
    """Pay the other subtree's input power and all complements. Finish the sign once."""
    root = prod(powers)
    answer, leaves, charges = grid.carry.side_tree(7, 1_000_000_007, powers)
    assert answer == pow(7, root, 1_000_000_007)
    assert leaves == [pow(7, root//w, 1_000_000_007) for w in sorted(powers, reverse=True)]
    terminal = grid.power_cost(min(powers))
    return sum(int(D(str(rate))*10**6)*(count+start-(0 if finish else last))
               for rate, count, start, last in
               zip(grid.RATES, charges, grid.power_cost(root), terminal, strict=True))


def proof(rows, columns):
    """Cross the two subtrees independently, relaxing even the height and parity cuts."""
    large = {(r.p, r.q) for r in rows}
    powers = [(p*p, q*q) for p, q in large]
    assert all(fmpz(p).is_prime() for pair in large for p in pair)
    h = {decomposition(r.m)[1] for r in rows}
    d = {decomposition(y)[1] for y in columns}
    roots = {a*b for a in h for b in d}
    assert max(roots) < min(min(pair) for pair in large)
    extras = set()
    index = 0
    for x in roots:
        # Factor h*d once so that repeated primes, including those dividing
        # both h and d, have exactly one odd side each.
        sides = tuple(small_powers(x))
        primes = grid.carry.grid.factors(x)
        assert 1 <= len(sides) <= 5
        assert pow(x, 16, prod(sides)) == 0
        index = max(index, prod(sides)//prod(primes))
        extras.add(sides)
    index *= max(p*q for p, q in large)
    miss = sum(max(sum(F(1, w) for w in branch) for branch in branch_list)
               for branch_list in (powers, extras))
    low = min(map(prod, powers))*min(map(prod, extras))
    high = max(map(prod, powers))*max(map(prod, extras))
    assert index < 1 << 246 and 2*246 < N and high < 1 << 381
    assert miss < F(1, 10**10)
    ns = max(subtree(v, False) for v in powers) + max(subtree(v, True) for v in extras)
    terminal = grid.carry.pool.upward(10+D(ns)/10**9)
    print("Odd side count range, W bit range, index bits, miss bound, terminal seconds",
          min(map(len, extras))+2, max(map(len, extras))+2, low.bit_length(),
          high.bit_length(), index.bit_length(), float(miss), terminal)
    assert len(REPLAY) == 12 and all((q-1) % (2*N) == 0 and fmpz(q).is_prime() for q in REPLAY)
    assert prod(REPLAY) > 2*N*(HIGH+2**24)**2 and 2*3**4095 < LOW**41
    return low, high, terminal


def shift(x):
    return (x & -x).bit_length()-1


def census(rows, columns, low, high):
    """Price capacities by valuation and upper length rounded to 16,384 steps."""
    def down(x):
        return int((N*arb(x).log()/arb(2).log()).floor().unique_fmpz())

    # If f = floor(N log2 x)+floor(N log2 y), the actual integer step
    # count floor(log2(C^N/(2W))) lies in [f-bits(high)-1,f+1-bits(low)].
    ylog = np.array(list(map(down, columns)), dtype=np.int64)
    yshift = np.array(list(map(shift, columns)), dtype=np.int64)
    hist = Counter()
    lowest, highest = 318*SPAN, 0
    for r in rows:
        packed = np.frombuffer(r.unique.to_bytes(375, "little"), dtype=np.uint8)
        mask = np.unpackbits(packed, bitorder="little").view(bool)
        assert int(mask.sum()) == r.unique.bit_count()
        f = down(r.key) + ylog[mask]
        s = shift(r.key) + yshift[mask]
        lower = f-high.bit_length()-1
        upper = f+1-low.bit_length()
        lowest = min(lowest, int(lower.min()))
        highest = max(highest, int(upper.max()))
        # The guaranteed b can underestimate the true number of full spans.
        buckets = (upper+BUCKET-1)//BUCKET
        b = lower//SPAN
        assert 1 <= s.min() <= s.max() <= 32 and 316 <= b.min() <= b.max() <= 317
        codes, counts = np.unique(((b-316)*33+s)*32768+buckets, return_counts=True)
        hist.update(dict(zip(codes.tolist(), counts.tolist(), strict=True)))
    assert hist.total() == 5_925_542 and 316*SPAN+PLAIN < lowest <= highest < 318*SPAN
    assert highest-N+1 < 316*SPAN
    print("Pre-screen jobs, height buckets, conservative total steps", hist.total(), len(hist),
          lowest, highest)
    classes = []
    for code, count in hist.items():
        group, bucket = divmod(code, 32768)
        b, s = divmod(group, 33)
        classes.append((316+b, s, min(bucket*BUCKET, highest), count))
    # Independently reconstructed from the eager product masks and decimal
    # logarithms by bisecting each column list at the next rounding boundary.
    inventory = sorted(((top, b, s), n) for b, s, top, n in classes)
    digest = sha256(repr(inventory).encode()).hexdigest()
    assert digest == "7d49156d82183ce39784f14e70b393969f2bd26cad20aa4dab77f4770b143854"
    return classes, lowest, highest


def spans(classes, lowest, highest):
    """Check whole-phase credits and additional standalone exits through valuation 32."""
    assert N == 2*SPAN and (M, P) == (full(SPAN, MIXED), full(SPAN, PLAIN))
    for remainder in range(1, PLAIN+1):
        parts = list(lengths(SPAN+remainder, PLAIN))
        assert len(parts) == 2 and sum(full(t, PLAIN) for t in parts) >= P
    assert {s for _, s, _, _ in classes} == set(range(1, 33))
    end = 317*SPAN
    for s in range(1, 33):
        for length in (lowest, end-1, end, end+1, end+PLAIN, end+PLAIN+1, highest):
            mixed = length-(s*N-1)
            b = length//SPAN
            at = exits = fast = pure = 0
            for size in lengths(length, PLAIN):
                if at+size <= mixed:
                    fast += full(size, MIXED)
                    exits += 1
                else:
                    if at >= mixed:
                        pure += full(size, PLAIN)
                    width = MIXED if at < mixed else PLAIN
                    exits += ceil(F(size, width))+int(at < mixed)
                at += size
            assert at == length and fast >= (b-2*s)*M and pure >= (2*s-1)*P
            assert exits <= exit_cap(b, s)


def exit_cap(b, s):
    # h is a lower bound on the number of spans touching the mixed prefix.
    # One transition, at most 318-h plain spans. This decreases with h.
    h = b-2*s+1
    return h-1+663+683*(318-h)


def delivery(jobs, probability, shortage, windows):
    fill = 1-shortage/jobs
    grants = RECOVERY.capacities(jobs, RECOVERY.MASS)[0]+5000
    gross = fill*(1-(1-probability)**jobs)
    value, _ = RECOVERY.delivery(jobs, probability, fill, gross, RECOVERY.MASS,
                                 (grants, grants), grid.INFLATION)
    # The inherited debit includes 1e-10 for sampling. Each new window
    # covers 2^22 possible t in q=1+2^23*t.
    assert grid.DEBIT == RECOVERY.RESIDUAL+D("1e-5")+D("1e-10")
    return value-grid.DEBIT-D(9)/((windows << 22)-1), grants


def crossing(density, windows, shortage):
    bits = menu.grid.BITS(2*windows)
    p = grid.PROBABILITY*density*bits
    target = D(".500089191181394") if density == D(".95") else D(".500089126765061")
    jobs = int((1-target-grid.DEBIT).ln()/(1-p).ln())
    for _ in range(10):
        score, grants = delivery(jobs, p, shortage, windows)
        if score >= target:
            break
        jobs += ceil((target-score)/(p*(1-p)**jobs))
    while delivery(jobs-1, p, shortage, windows)[0] >= target:
        jobs -= 1
    score, grants = delivery(jobs, p, shortage, windows)
    prior = delivery(jobs-1, p, shortage, windows)[0]
    assert jobs <= CAP and prior < target <= score
    print("Depth, yield, expected shortage cap, jobs, grants, preceding and achieved",
          round(bits, 8), density, shortage, jobs, grants, round(prior, 16), round(score, 16))
    return menu.grid.depth.Plan("square", windows, jobs, grants, score, D(0), D(0))


def charges(plan, fees):
    """Transfer raw rates with original reserves, plus a larger early key count."""
    n, g, w = plan.jobs, plan.grants, plan.windows
    restarts = PREMIUM*g
    later = w-menu.EARLY
    late = 1000*(later*F(menu.SCREEN_SECONDS)*F(25, 16)
                 + ((later+63)//64)*F(menu.BATCH_SECONDS))
    early_unit = YEAR*F("58.675")*F(5, 4)/5300
    days = 6+int((w << 22) > menu.grid.depth.LOW)
    initial, retry, fixed = map(F, fees)
    old = menu.charge(plan, TARIFF, distinct=True)
    delta = sum((F(new)-F(prev))*k for new, prev, k in
                zip(fees, menu.prefix.FEES, (n, g, 1), strict=True))
    adjusted = old+325*early_unit+1000*(delta+(8-days)*86_400)
    # Independently assemble the full fee from its terms, including the
    # unchanged reserve for the first 13,959 exits and all premium retries.
    setup, pub, restore, draw = TARIFF
    boundary = max(restore, F("160.2131")) + 684*max(F(5), pub-F("7.853344"))
    boundary += 683*max(F(5), draw-F("23.203218"))
    direct = 1000*(n*initial+g*retry+fixed+8*86_400)+5675*early_unit+late
    direct += (setup+1000)*(n+restarts)+boundary*(318*n+restarts)
    direct += 2*(13_959*n+683*restarts)+restarts*SPAN*menu.MIXED
    assert direct == adjusted
    return adjusted-late, late


def coefficients(classes):
    # Affine charges in the eligible mixed rate. The raw fallback also
    # applies to the uncovered first intervals and the whole transition.
    result = []
    for b, s, upper, count in classes:
        plain = s*N-1
        fast = (b-2*s)*M
        pure = (2*s-1)*P
        assert fast <= upper-plain and pure <= plain
        cost = (upper-plain-fast)*menu.MIXED+(plain-pure)*menu.PLAIN+pure*menu.PLAIN_K
        cost += 2*max(0, exit_cap(b, s)-13_959)
        result.append((cost, fast, count))
    return result


def most_expensive(groups, quota, mixed):
    """Exact worst-list bound given only the pre-screen class capacities."""
    assert 0 < mixed <= menu.MIXED
    ordered = sorted(groups, key=lambda x: x[0]+x[1]*mixed, reverse=True)
    base, eligible = F(0), 0
    for charge, steps, size in ordered:
        take = min(size, quota)
        base += take*charge
        eligible += take*steps
        quota -= take
        if not quota:
            return base, eligible
    raise ValueError("Requested quota exceeds pre-screen capacity")


def threshold(groups, jobs, available):
    """Re-sort at each supporting line's crossing until the exact maximum ties."""
    rate = RATE
    for _ in range(20):
        base, steps = most_expensive(groups, jobs, rate)
        tie = (available-base)/steps
        if tie == rate:
            return tie
        rate = tie
    raise ArithmeticError("Price envelope did not close")


def campaign(shortage):
    assert D(0) <= shortage < 1000 and WINDOWS % 2 == 0
    rows, columns = geometry()
    low, high, terminal = proof(rows, columns)
    classes, lower, upper = census(rows, columns, low, high)
    spans(classes, lower, upper)
    # The overhead driver needs only maximum total and mixed lengths. Use
    # s=1 at the upper limit regardless of whether they coincide.
    fees = overheads({2: (lower-N+1, upper-N+1, N-1)}, terminal)
    groups = coefficients(classes)
    print("Raw and eligible mixed then plain ms", *(float(x) for x in
          (menu.MIXED, RATE, menu.PLAIN, menu.PLAIN_K)))
    for windows in (WINDOWS//2, WINDOWS):
        for density, reference in CONTROLS.items():
            plan = crossing(density, windows, shortage)
            fixed, late = charges(plan, fees)
            primary, steps = most_expensive(groups, plan.jobs, RATE)
            other = primary+steps*RATE+fixed
            baseline = F(reference)*YEAR
            print("Windows, fixed, late, eligible mixed, remaining primary years, late multiplier to tie",
                  windows, *(round(float(x), 7) for x in
                  (fixed/YEAR, late/YEAR, steps*RATE/YEAR, primary/YEAR, (baseline-other)/late)))
            for multiplier in SCREENS:
                bill = other+late*multiplier
                tie = threshold(groups, plan.jobs, baseline-fixed-late*multiplier)
                print("Late factor, years, saving, %, speedup, mixed tie ms, slowdown %",
                      float(multiplier), *(round(float(x), 9) for x in
                      (bill/YEAR, (baseline-bill)/YEAR, 100*(1-bill/baseline),
                       baseline/bill, tie, 100*(tie/RATE-1))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable all accounting checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--shortage", type=D, default=D(2))
    with localcontext() as context, ctx.workprec(224):
        context.prec = 60
        campaign(parser.parse_args().shortage)
