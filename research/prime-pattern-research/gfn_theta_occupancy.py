"""Finite-slate occupancy, correlated lift costs and one-nomination thresholds."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, gcd, prod

import gmpy2
from flint import arb, ctx, fmpz

from gfn_theta_period import moment_panel
from gfn_theta_strip import HEIGHT, LOSS, TARGET, costs, nominal

SIZE = 6_151_504
LIMIT = 4_160_000
LOW = 77_137_917 << 5
HIGH = 90_999_999 << 5
STEP = 1 << 23
STOP = 1 << 17
SCALE = 10**26
MASS = F(712, 1000)


def ceiling(num, den):
    return -(-num // den)


def divisors(number):
    values = [1]
    for p, e in fmpz(number).factor():
        values += [d*int(p)**j for j in range(1, e+1) for d in values]
    return values


def bounds():
    """Use direct gcd sums for pairs and sparse divisor sums for triples."""
    positions = [k for k in range(512, STOP) if fmpz(STEP*k+1).is_prime()]
    assert len(positions) == 9704
    pair = {k: ceiling(SCALE, (k-1)**2) for k in positions}
    gap = {}
    for g in range(1, 170):
        value = sum(gcd(k, g)*v for k, v in pair.items())
        for k in range(STOP, STOP+g):
            a = k-1
            value += gcd(k, g)*ceiling(SCALE*(a+g), g*a*a)
        gap[g] = value

    def count_rest(limit, primes):
        if not primes:
            return 1
        p = primes[-1]
        count = 0
        while limit >= p:
            limit //= p
            count += count_rest(limit, primes[:-1])
        return count

    others = (7, 11, 13, 17, 19, 23, 29, 31)
    supports = [count_rest(HIGH//5, others[:j]) for j in range(1, len(others)+1)]
    assert max(supports) == 65 and not supports[-1]

    def strip(g):
        diameter = int(gmpy2.iroot(HIGH//5, g)[0])+1-int(gmpy2.iroot(LOW//5, g)[0])
        return (diameter+4)//3

    def pair_ratio(g):
        return F(gap[g], SCALE-gap[g])

    small = sum((strip(g)*int(fmpz(g).euler_phi())-1)*pair_ratio(g) for g in range(2, 14))
    large = (max(supports)-1)*max(pair_ratio(g) for g in range(14, 170))
    print("Pair costs, small, large, total, unit, worst", float(small), float(large),
          float(small+large), gap[1]/SCALE, max(gap.values())/SCALE)
    print("Strip small g", [strip(g) for g in range(2, 14)])
    print("Row replacement control", 2*SIZE*sum(1/k**2 for k in positions))

    end = 13**3
    cubes = [0]*(end+1)
    # Factor only the small progression positions. Aggregate by divisors.
    for k in positions:
        cost = ceiling(SCALE, (k-1)**3)
        for r in divisors(k):
            if r <= end:
                cubes[r] += cost
    extra = 0
    worst = 0
    for r in range(1, end+1):
        a = ceiling(STOP, r)*r-1
        cubes[r] += ceiling(SCALE*(a+2*r), 2*r*a**3)
        cubes[r] *= int(fmpz(r).euler_phi())
        if r > 1:
            cap = min((int(p)-1)**2*strip(int(p)) if p <= 13 else 104
                      for p, _ in fmpz(r).factor())
            extra += cap*cubes[r]
        worst = max(worst, sum(cubes[d] for d in divisors(r)))
    total = small+large
    triple = F(extra, SCALE-cubes[1])*MASS/3
    coarse = F(cubes[1], SCALE-cubes[1])*MASS**3/6
    remainder = F(512, 511)*F(cubes[1], SCALE-5*cubes[1])*MASS**4/24
    print("Cubic costs, unit, worst, premium, extra, residual", cubes[1]/SCALE,
          worst/SCALE, extra/SCALE, float(triple), float(coarse), float(remainder))
    assert total+triple < 1-MASS
    assert remainder < F(15, 10**10)
    return total, triple, remainder


def hazard(size, n, true):
    """A specified false row comes first among it and the true rows, with a true row in n."""
    def falling(m, j):
        return prod(m-i for i in range(j))

    h = true+1
    zero = falling(size-n, h)
    one = h*n*falling(size-n, h-1)
    return (1-F(zero+one, falling(size, h)))/h


def controls():
    slate_tests = miss_fail = 0
    for rates in combinations_with_replacement(range(5), 6):
        probs = [F(a, 4) for a in rates]
        mean = sum(probs)/6
        scatter = sum((a-mean)**2 for a in probs)
        for n in range(2, 7):
            average = sum(prod(1-a for a in subset)
                          for subset in combinations(probs, n))/comb(6, n)
            inclusion = F(n*(n-1), 30)
            slack = max(0, 1-F(n-2, 4)*6*mean)*inclusion*scatter/2
            assert average+slack <= (1-mean)**n
            miss_fail += prod(1-a for a in probs[:n]) > (1-mean)**n
            slate_tests += 1
    assert miss_fail
    # Sample a subset first, then order it uniformly. All flagged rows may
    # collide on the very same draw. Count the union and its individual terms.
    ordered = failed_single = 0
    for t in range(1, 6):
        for n in range(1, 7):
            hit = one = either = preceding = count = 0
            for sample in permutations(range(6), n):
                count += 1
                first = next((j for j, row in enumerate(sample) if row < t), None)
                if first is None:
                    continue
                hit += 1
                one += t in sample[:first]
                either += any(i <= t+1 for i in sample[:first])
                preceding += first
            assert F(one, count) == hazard(6, n, t)
            assert either <= min(2, 6-t)*one and 2*preceding <= hit*(n-1)
            failed_single += either > one
            ordered += count
    assert failed_single
    print("Symmetric bounds, fixed-order failures, ordered samples, shared-coin controls",
          slate_tests, miss_fail, ordered, failed_single)


def lift_controls():
    # Three pair-independent rows with determinant two, plus one exceptional pair.
    k = 4
    masks = [tuple(((x, y, x+y+2*z, x+2*y)[j]-b) % k != 0
                   for j, b in enumerate(shift))
             for shift in ((0, 0, 0, 0), (0, 0, 1, 1))
             for x, y, z in product(range(k), repeat=3)]
    cases = understated = overstated = 0
    for gate in (masks[:64], masks[64:]):
        for terminal in product((F(0), F(1, 2), F(1)), repeat=4):
            pi = [a*F(k-1, k) for a in terminal]
            for n in (2, 3, 4):
                paid = list(combinations(range(4), n))
                exact = independent = ceiling_loss = 0
                for rows in paid:
                    exact += sum(prod(1-terminal[i]*mask[i] for i in rows)
                                 for mask in gate)/len(gate)
                    independent += prod(1-pi[i] for i in rows)
                    if 0 in rows and 3 in rows:
                        ceiling_loss += 2*terminal[0]*terminal[3]/k**2
                    for triple in combinations(rows, 3):
                        if 0 not in triple or 3 not in triple:
                            ceiling_loss += prod(terminal[i] for i in triple)/k**3
                assert abs(exact-independent) <= ceiling_loss
                understated += exact > independent
                overstated += exact < independent
                cases += 1
    assert understated and overstated
    print("Integrated gate checks and surrogate miss too low, high",
          cases, understated, overstated)


def ball(x):
    return arb(x.numerator)/x.denominator


def pricing(pair, triple, residual):
    fixed = tuple(costs())
    print("One proof, execution and independent replay", *(round(x, 6) for x in fixed))
    mass, _, excess = moment_panel()
    ordinary = sum(arb(1)/(k*(STEP*k+1)) for k in range(512, 65536)
                   if fmpz(STEP*k+1).is_prime())+arb(1)/(STEP*65535)
    periodic = (mass+excess[33]/15)/7
    field = arb(55_532_140)/(1 << 64)
    draw = arb(SIZE)/(1 << 64)
    for density in ("1", ".99"):
        p = nominal(HEIGHT, 32)*arb(density)
        assert LIMIT*p < ball(MASS)
        assert 1-(LIMIT-2)*SIZE*p/(SIZE-2) > ball(pair+triple)

        def dependence(n):
            return ball(pair+triple)*n*(n-1)*p**2/(2*(SIZE-1))+ball(residual)

        for name, rate in (("ordinary", ordinary), ("period", periodic), ("field", field)):
            goal = arb(str(TARGET))
            old = int(((1-goal-SIZE*rate).log()/(1-p).log()).ceil().unique_fmpz())

            def gross(n):
                return 1-(1-p)**n

            def floor(n, adjust):
                value = gross(n)-dependence(n)
                if not adjust:
                    return value-SIZE*rate-draw
                if name == "field":
                    return value*(1-(n-1)*rate/2)-draw
                risks = [hazard(SIZE, n, j) for j in (1, 2, 3)]
                assert max(risks) == risks[1] > F(1, 5)
                return value-SIZE*rate*ball(risks[1])-draw

            def crossing(adjust):
                lo, hi = 4_090_000, LIMIT
                assert floor(lo, adjust) < goal < floor(hi, adjust)
                while hi-lo > 1:
                    mid = (lo+hi)//2
                    if floor(mid, adjust) < goal:
                        lo = mid
                    else:
                        hi = mid
                assert floor(lo, adjust) < goal < floor(hi, adjust)
                assert floor(hi+1, adjust) > floor(hi, adjust)
                return hi

            assert gross(old-1) < goal+SIZE*rate < gross(old)
            full, early = crossing(False), crossing(True)
            assert early < old <= full < old+100
            net = floor(early, True)-arb(str(LOSS))
            debit = gross(early)-floor(early, True)-dependence(early)-draw
            print(name, density, "old, full, ordered", old, full, early,
                  "gate, ordered risk, net", dependence(early).str(12), debit.str(12),
                  net.str(14), "s/row", *(round((31_557_600-b)/early, 9) for b in fixed))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with ctx.workprec(192), localcontext() as context:
        context.prec = 55
        controls()
        lift_controls()
        pricing(*bounds())
