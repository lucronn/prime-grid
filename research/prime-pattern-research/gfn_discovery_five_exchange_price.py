"""Matched arithmetic per interior square coordinate, independent of device timing.

One low/high multiply or multiply-add costs 1, a wide product/accumulate
costs w, and each explicit operand addition costs 1/2. As in trit_narrow,
omit shifts, tags, movement, dot accumulator bookkeeping, root setup, loads,
branches, register pressure, checkpoints and verification. Count the affected
fold increments separately because the historical tariff omitted them.
"""

from contextlib import redirect_stdout
from fractions import Fraction as F
from math import prod

import gfn_discovery_five_exchange_bounds as bounds
import gfn_discovery_trit_narrow_price as trit
from gfn_discovery_five_exchange import Exchange, FIXED, M, N, PIVOT, R, VARIABLE, first, second
from gfn_discovery_even_one import one_plan


ADD = F(1, 2)
COMBINE = 1 + 5*ADD
FIRST_ROOT = F(11*3, 2)
OLD_INCREMENTS = (8+8)*ADD  # negative sibling half folds and last plain sums, per 16
SWITCHES = (F(1), F(7, 6), F(44, 37), F(6, 5), F(5, 4), F(2))


def controls(w):
    """Reprice direct_short on the matched transform and allow mixed pairing."""
    transform = F(11, 16)*(504+512+83+72*w) + 11*36*ADD
    # First conversion, six radix products and the shared h, Jh pair on T.
    common = trit.group(6, 5, w) + 6*w + trit.group(6, 3, w)
    # Two residuals share six columns with five S exits. Short drops one
    # residual and a wide scalar, and adds six narrow kappa products.
    exits = trit.group(5, 2, w)
    direct = 23*2+1 + common + trit.group(7, 6, w) + 2*w + exits
    short = 23*2+1+6 + common + trit.group(6, 6, w) + w + exits
    legacy, binary = trit.binary(w)
    assert transform+short == binary and short < direct <= legacy-transform
    # The older seven-word report used 504 inverse products and charged no
    # sums. With forced pairing its carry was 47 ordinary plus 71 wide.
    historical = F(11, 16)*(504+504+83+72*w) + 47+71*w
    assert legacy == historical + F(11*8, 16) + (396+88)*ADD + min(0, 37*w-44)
    if w in (1, 2):
        assert historical == (F("917.5625") if w == 1 else F("1038.0625"))
        assert direct == (155 if w == 1 else 233)
        assert short == (154 if w == 1 else 228)
    return transform, direct, short


def exchange(w, shared=True):
    """Before wide Y promotion, a=3. Multiplication by a=1 saves one unit."""
    # 17 Montgomery finishes, one slope, six kappa terms, three delta terms.
    ordinary = 2*17 + 1+6+3 + COMBINE
    # Five rotations and the exceptional row. U can be too large to pair.
    recovery = trit.group(5, 5, w) + 2*w
    # The projection and S rows share v1..v4. The residual has v5,v6 left
    # over, S has five delta terms, and one wide scalar multiplies alpha.
    residual = trit.group(6, 4, w) + (2+5+1)*w
    # The five S rows share v5,Jh. Include T5 for free use of that cross
    # product if profitable. Each other T row uses v_j,Jh, plus h on T6.
    count = 6 if shared else 5
    outputs = trit.group(count, 2, w) + (13-2*(count-5))*w
    return ordinary + recovery + residual + outputs


def prefix(mode, *, decode=True, fused=False, credit=True):
    """Additional price per S field word relative to an ordinary field."""
    # Two ratio products, 18 low folds, 14 prefix adds, two correction
    # sums and 16 extra join operands. A fused three-input join absorbs 16.
    terminal = 2*3 + 18 + (14+2+16)*ADD
    terminal += {"unsigned": 2*ADD, "shift": 18*ADD, "high": 18}[mode]
    if fused:
        terminal -= 16*ADD
    # Replace eight last plain products by two-root returns. The old
    # terminal also had eight negative half folds. Quotients cost two
    # high products to decode, or store the two complete ratio roots.
    extra = 8*(3-1) - 8 + (2 if decode else 0)
    return (terminal + extra - (OLD_INCREMENTS if credit else 0))/16


def preweight():
    """Check folding the first upper root into emission on the exchange arm.

    The control already has this option in gfn_discovery_prefix_weight.
    This differs from the lane preweight B^i required by the new S rows.
    """
    fixed, star, pool, nonresidue = bounds.field_bank()
    assert tuple(fixed) == FIXED and star == PIVOT and tuple(pool) == VARIABLE
    u = [3*q//4 for q in fixed]
    # Tighten uniform() using distinct rotation primes in the same
    # triangular average over ell=1..16, without changing its selection.
    largest = sum(pool[:5])
    rot = int(F(largest, 2) + F(largest, R)*(1+sum(u)*F(9, 34)))
    h = 3*star//344+2
    delta = int(663*(1+F(h, bounds.LOW)) + F(3*5*max(nonresidue.values())*(star-min(pool)), M))
    assert (rot, h, delta) == (4_036_165_643, 9_514_914, 1_672_983)
    v = max(bounds.reduced(bounds.output_limit(q)+sum(u)*(q//2), q) for q in pool)
    special = bounds.exceptional_bound(star, u, bounds.output_limit(star))[1]
    peaks = []
    for fields, mass in ((fixed, rot+h+delta), (pool+[star], max(v, special)+2*h)):
        pairs, later = [], []
        for q in fields:
            x = 2*bounds.reduced(mass*(q//2), q)
            pairs.append(x)
            pad = max(q-bounds.K, 2*(bounds.K-q))
            for depth in range(1, 18):
                if depth % 2:
                    x = q+pad+(x*(q//2)+R-1)//R
                else:
                    x += bounds.reduced(x*(q//2), q)
                later.append(x)
            # The prefix proof uses q-K/2. Small T fields can instead
            # reach x-q, so check their own ordinary sibling joins.
            folded = bounds.folded_bound(x, q)
            if q in fixed:
                assert folded <= q-bounds.K//2
            else:
                raw = bounds.raw_bounds(q, folded, 0xff)
                assert all(y+bounds.folded_bound(y, q) < bounds.LIMIT for y in raw)
        peaks.append((max(pairs), max(later)))
    assert max(map(max, peaks)) < bounds.LIMIT
    print("First-root preweight, first/later peaks S and T", peaks,
          "common saving before row selection", float(FIRST_ROOT))


def lift_prices(plans):
    """Charge Y at setup according to proven caps, never observed small words."""
    # Geometry-only d=638 example from the physical replay. No sieve input.
    extra = 638*prod(VARIABLE[i] for i in (3, 12, 14, 43, 56))
    u = [3*q//4 for q in FIXED]
    pivot_cap = bounds.exceptional_bound(PIVOT, u, bounds.output_limit(PIVOT))[1]
    for radix in [p.radix for p in plans]+[extra]:
        plan = Exchange(radix, N)
        caps = plan.caps(plan.ell)+[pivot_cap]
        terms = sorted(k*v for k, v in zip(plan.kappa, caps, strict=True))
        # A narrow z=M*delta uses only the low Y even if Y itself overflows.
        # Otherwise promote after the largest provably narrow partial sum.
        # This option grants free sign extension into the next wide MAC.
        low = plan.low_bound < bounds.LIMIT
        narrow = sum(sum(terms[:j]) < bounds.LIMIT for j in range(1, 7))
        promoted = 0 if low else 6-narrow
        assert low == (plan.d in (484, 538))
        assert max(caps)+max(plan.fields)//2 < bounds.LIMIT
        assert sum(terms)+M < M*bounds.LIMIT
        print("d, ell, low bound, promoted products", plan.d, plan.ell, plan.low_bound, promoted)
    # Unit multipliers cost one add. Equal kappa groups can add inputs
    # before the low multiply-add. This shortcut is modular only.
    discounts = []
    for p in plans:
        original = one_plan(p, 15).k
        changed = Exchange(p.radix, N).kappa
        assert len(set(original)-{1}) == len(set(changed)-{1})
        discounts.append((6-len(set(changed)-{1}))*ADD)
        print("d, common low kappa discount", p.d, float(discounts[-1]))
    return max(discounts)


def pivot_control(p):
    """Optional stronger 15-bit comparator for the two public bases only.

    Choose signed variable CRT weights L so one fixed row collapses to U.
    Fuse its two Montgomery reductions. Grant the extra word (U and w_p),
    parity XOR/tagging of odd L and new scale tables for free. The checks
    below are bounds for that hypothetical schedule, not a connected replay.
    """
    pivot, ell = {484: (1_095_761_921, 17), 538: (1_099_431_937, 21)}[p.d]
    plan = one_plan(p, 15)
    rotation = [q for q, *_ in plan.fields[:5]]
    factors = [ell*((pivot-q)//bounds.ORDER) for q in rotation]
    u = [bounds.output_limit(q) for q in rotation]
    radius = sum(F(x*m, q) for q, x, m in zip(rotation, u, factors, strict=True))
    lift = bounds.GUARD + radius*F(p.radix+1, p.t)
    assert M*lift+sum(plan.k) < M
    # Signs +,+,-,-,+ preserve square status because every q is 1 mod 4.
    for q, m in zip(rotation, factors, strict=True):
        assert pow(m*(p.s//q), q//2, q) == 1
    peak = bounds.exceptional_bound(pivot, u, bounds.output_limit(pivot))[0]
    v = []
    for q, divisor in zip(plan.fixed, plan.cofactors, strict=True):
        row = [bounds.center(R**2*m*pow(r*divisor, -1, q), q)
               for r, m in zip(rotation, factors, strict=True)]
        if q == pivot:
            assert len(set(row)) == 1
            t = bounds.center(row[0]*pow(R, -1, q), q)
            value = bounds.output_limit(q) + peak*(abs(t)+abs(bounds.center(p.radix*t, q)))
        else:
            first_cap = bounds.reduced(sum(abs(a)*x for a, x in zip(row, u, strict=True)), q)
            sent = first_cap+bounds.output_limit(q)
            assert sent < bounds.LIMIT
            value = sent + first_cap*abs(bounds.center(p.radix, q))
        v.append(bounds.reduced(value, q))
        assert v[-1] < q
    mass = sum(v)+M+10_801_059
    assert mass < R and 2*bounds.reduced(mass*(max(rotation)//2), max(rotation)) < bounds.LIMIT
    print("Conditional control d, pivot, ell, lift, sum V", p.d, pivot, ell, float(lift), sum(v))


def cube(plans, w):
    """Original trit tariff including six prefix folds and mixed-width adds."""
    with redirect_stdout(None):  # wing prints the inner fold search
        common = sum(trit.wing(q, w, False)[0] for q in trit.FIXED+trit.SMALL)
    totals = []
    for plan in plans:
        wings = sum(trit.wing(q, w, True)[0] for q in VARIABLE if plan.radix % q == 0)
        totals.append(common+wings+trit.trit_carry(w)+F(3*17, 4))
    assert totals[0] == totals[1]
    return totals[0], totals[0]+len(trit.EXTRA)+F(3*len(trit.FIXED), 4)


def prices(plans, discount):
    assert 2**1585 > 3**1000  # 1.585 is an upper bound on log2(3)
    assert [prefix(mode) for mode in ("unsigned", "shift", "high")] == [
        F(43, 16), F(51, 16), F(60, 16)]
    print("S fee, unsigned/shift/high, compressed", *(float(prefix(mode))
          for mode in ("unsigned", "shift", "high")))
    print("S fee, full roots/fused joins/no rounding credits/extra first-split preweight",
          float(prefix("unsigned", decode=False)), float(prefix("unsigned", fused=True)),
          float(prefix("unsigned", credit=False)), float(prefix("unsigned")+F(24, 16)))
    print("w, published direct/15-bit, cube light/mixed, matched 15-bit/exchange,",
          "savings separate/shared/all-wide/strong control/high fold, break-even S fee,",
          "high fold with one-sided kappa credit")
    stressed = []
    for w in SWITCHES:
        transform, direct, short = controls(w)
        light, mixed = cube(plans, w)
        # Compare the published trit and square proxy before repricing
        # affected binary fold increments. This also checks the exchange.
        assert light+len(trit.EXTRA) > F(1585, 1000)*(transform+short)
        no_rounding = exchange(w) + 5*(prefix("unsigned", credit=False)-F(1, 16))
        assert mixed > F(1585, 1000)*(transform+no_rounding)
        baseline = transform+short + 11*OLD_INCREMENTS/16
        shared = short-exchange(w)-5*prefix("unsigned")
        separate = short-exchange(w, shared=False)-5*prefix("unsigned")
        # Full Y uses six wide rather than low products, then one wide
        # subtraction (two word adds) before the exact shift for gamma.
        promoted = shared - 6*(w-1) - 2*ADD
        # Remove the sixth first row, its radix product and two reductions.
        # Add the U combination, two wide products and one reduction.
        control_credit = trit.group(6, 5, w)-trit.group(5, 5, w)+2-w-COMBINE
        strong = promoted-control_credit
        high = strong - 5*(prefix("high")-prefix("unsigned"))
        crossover = prefix("unsigned")+strong/5
        # The public controls have certified low exits, so their kappa
        # discounts cancel. As an adverse sensitivity, force six wide
        # products anyway and let only the control group equal kappas.
        stressed.append(high-discount)
        assert shared >= separate and high > 0
        if w in (1, 2):
            assert shared == (F("11.0625") if w == 1 else F("21.0625"))
            assert control_credit == (F("2.5") if w == 1 else F("4.5"))
        print(w, *(round(float(x), 6) for x in (
            transform+direct, transform+short, light, mixed, baseline, baseline-shared,
            separate, shared, promoted, strong, high, crossover, stressed[-1])))
    # Square costs are affine between these pairing switches. The cube
    # is concave as a sum of minima, so the lower margins hold throughout.
    assert stressed[0] < 0 < min(stressed[1:])
    a, b = SWITCHES[:2]
    crossing = a - stressed[0]*(b-a)/(stressed[1]-stressed[0])
    assert crossing == F(37, 36)
    print("High fold, forced wide Y, one-sided kappa credit, exchange wins above w =", crossing)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    plans = first(), second()
    preweight()
    discount = lift_prices(plans)
    for control in plans:
        pivot_control(control)
    prices(plans, discount)
