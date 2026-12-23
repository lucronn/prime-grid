"""Bound the losses a predictor may incur on the bottom eighth of the screened GFN lists."""

from decimal import Decimal as D, localcontext
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, isqrt

import gfn_core_depth as depth
import gfn_symmetric_budget as budget
from gfn_symmetric_budget import recovery


def checkpoints(n):
    caps = recovery.capacities(n, recovery.PAIRED)
    rows = []
    previous = D(1)
    for gap in recovery.GAPS:
        k = n-gap
        assert k > 0 and 81*k <= recovery.slow_limit(k)
        risk = recovery.pressure(k, recovery.PAIRED, caps, D(1))[0]
        assert 0 <= risk <= previous
        rows.append((previous-risk, D(k)/n))
        previous = risk
    print("Jobs, retries, slow", n, *caps)
    return rows


def moment_limit(m, variance, p, rows, target):
    weight = sum(w*t for w, t in rows)

    @cache
    def hit(offset):
        size = m+min(offset, 0)
        return sum(w*(1-(1-p*t)**size) for w, t in rows)

    # Work in coordinates centered at m. Two adjacent contacts on one
    # half and a contact on the other suffice if the dual checks pass.
    radius = isqrt(variance)
    for i in range(max(2, radius-8), radius+9):
        for j in range(max(1, radius-8), radius+9):
            for offsets in ((-i, 1-i, j), (-i, j, j+1)):
                masses = []
                for x, y, z in (offsets, offsets[1:]+offsets[:1], offsets[2:]+offsets[:2]):
                    masses.append(D(variance+y*z)/((x-y)*(x-z)))
                if min(masses) < 0:
                    continue
                law = list(zip(offsets, masses, strict=True))
                size = m+sum(min(0, x)*w for x, w in law)
                baseline = sum(w*hit(x) for x, w in law)
                epsilon = (baseline-target)/(p*weight*size)

                def adjusted(x):
                    return hit(x)-p*weight*epsilon*(m+min(0, x))

                a, b, c = offsets
                first = (adjusted(b)-adjusted(a))/(b-a)
                second = (adjusted(c)-adjusted(b))/(c-b)
                square = (second-first)/(c-a)
                linear = first-square*(a+b)
                constant = adjusted(a)-a*(linear+square*a)
                if -2*square <= p*p:
                    continue

                def slack(x):
                    return adjusted(x)-(constant+x*(linear+x*square))

                outer = {x+d for x in offsets for d in (-1, 1)}-set(offsets)
                margin = min(map(slack, outer))
                if margin <= D("1e-30"):
                    continue
                assert 0 < epsilon < (1-p)**m
                assert max(abs(slack(x)) for x in offsets) < D("1e-45")
                assert abs(constant+square*variance-target) < D("1e-45")
                for k, exact in enumerate((1, 0, variance)):
                    assert abs(sum(w*x**k for x, w in law)-exact) < D("1e-45")
                print("Support and masses", [(m+x, round(w, 12)) for x, w in law])
                print("Mean size, delivery before omissions, weight, outer slack",
                      round(size, 7), round(baseline, 13), round(weight, 13), round(margin, 18))
                return epsilon
    raise AssertionError("no certified integer minorant in the search window")


def controls():
    # Exhaust every labelled list with eight positions. Only the first
    # eight two-prime lists in integer order lose a prime in policy B.
    outcomes = []
    checked = 0
    for policy in ("singletons", "pairs"):
        hits = lost = pairs = 0
        for mask in range(256):
            total = mask.bit_count()
            if total == 2:
                pairs += 1
            omit = total == 8 or (total == 1 if policy == "singletons" else total == 2 and pairs <= 8)
            retained = total-int(omit)
            hits += retained > 0
            lost += omit
            for k in range(1, 8):
                t = Fraction(k, 7)
                actual = 1-Fraction(comb(7-retained, k), comb(7, k))
                assert actual >= 1-(1-t)**total-t*omit
                checked += 1
        outcomes.append((lost, hits))
    assert outcomes == [(9, 247), (9, 255)]
    print("Checkpoint tests and missed, hits", checked, outcomes)

    # Small moment problem, checked against all one-, two- and three-point vertices.
    m = 16
    candidates = []
    for a, b, c in combinations(range(-m, m+1), 3):
        for variance in (0, m):
            masses = [Fraction(variance+y*z, (x-y)*(x-z))
                      for x, y, z in ((a, b, c), (b, c, a), (c, a, b))]
            if min(masses) >= 0:
                candidates.append(list(zip((a, b, c), masses, strict=True)))
    # When variance is slack an extreme point uses at most two masses.
    for a in range(-m, 0):
        for b in range(1, m+1):
            if -a*b <= m:
                candidates.append([(a, Fraction(b, b-a)), (b, Fraction(-a, b-a))])
    worst = Fraction(1)
    for law in candidates:
        size = sum((m+min(x, 0))*w for x, w in law)
        hit = sum((1-Fraction(31, 32)**(m+min(x, 0)))*w for x, w in law)
        worst = min(worst, (hit-Fraction(3, 10))*32/size)
    eps = moment_limit(m, m, D(1)/32, [(D(1), D(1))], D(".3"))
    assert abs(eps-D(worst.numerator)/worst.denominator) < D("1e-45")
    print("Small moment vertices and worst omission", len(candidates), round(eps, 10))


def campaign(shift):
    if shift == 1:
        supply = budget.FULL
        price = budget.screen_price(12353, D(1), batches=2, axes=depth.one.SIZE)
    else:
        supply = depth.four.PLAN
        price = budget.screen_price(14086, D(1), batches=3, axes=depth.four.SIZE)
    m = int(supply.alpha*supply.counts[-1])
    assert m == supply.alpha*supply.counts[-1] and m % 8 == 0
    n = m*7//8
    rows = checkpoints(n)
    totals = depth.invoice(shift, n, D(0), price)
    assert totals[1:3] == totals[3:]
    target = budget.FLOOR+recovery.RESIDUAL+budget.TAIL+D("1e-19")
    for rate, old in zip((D(1), D(".99")), depth.OLD[shift], strict=True):
        p = budget.models.prime_rate(rate)
        eps = moment_limit(m, int(m*supply.variance), p, rows, target)
        print("Shift, density, max missed %, required recall %, normalized eighth",
              shift, rate, round(100*eps, 9), round(100*(1-eps), 9), round(8*eps, 9))
        for i in (0, 3, 4):
            control = D(old[i])
            spare = control-totals[i]
            print("Bill, spare T4-years, potential %, speedup, seconds per shallow row",
                  *(round(x, 6) for x in (totals[i], spare, 100*spare/control, control/totals[i],
                                         spare*budget.YEAR/supply.counts[-1])))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the dual and delivery checks")
    with localcontext() as context:
        context.prec = 70
        controls()
        campaign(1)
        campaign(4)
