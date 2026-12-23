"""Check the continuous rearrangement and enclose its finite-inventory cost."""

from functools import cache
from fractions import Fraction
from itertools import product
from math import isqrt, prod

from flint import arb, ctx, fmpq

from gfn_late_tag import TARGET, dickman, hit, tag_ratio, tail_error
from gfn_size_conditioning import HEIGHTS, INVENTORY, nominal


def profile_checks(rho):
    """Integrate the subsolution on all half-valued masks of two small grids."""

    @cache
    def endpoint(square):
        # v = exp(A) is the square root of a rational. Preserve exact half-integers.
        n = isqrt(4*square.numerator//square.denominator)
        if n*n*square.denominator == 4*square.numerator:
            v = arb(n)/2
        else:
            v = arb(fmpq(square.numerator, square.denominator)).sqrt()
        t = v
        knots = []
        while t > 0:
            knots.append(t)
            t -= 1
        assert t <= 0
        zeroth = first = arb(0)
        for knot in reversed(knots):
            value = rho(knot)
            first = (knot**2*value+zeroth+first)/2
            zeroth = knot*value+zeroth
        return v, value, zeroth, first

    cases = equalities = top = 0
    for n in (6, 7):
        for entries in product(range(3), repeat=n-1):
            mask = (0,)+entries
            square = Fraction(1)
            v, value, c0, c1 = endpoint(square)
            total = arb(0)
            for i, q in enumerate(mask):
                if q == 0:
                    integral = value/n
                else:
                    square *= Fraction(i+1, i)**q
                    w, val, d0, d1 = endpoint(square)
                    if q == 1:
                        integral = 2*i*(d1-c1)/(n*v*v)
                    else:
                        integral = i*(d0-c0)/(n*v)
                    v, value, c0, c1 = w, val, d0, d1
                total += (2-mask[n-1-i])*integral/2
            slack = total-value
            assert slack > -arb("1e-25")
            if 1 not in mask and list(mask) == sorted(mask):
                assert slack.contains(0)
                top += 1
            equalities += int(slack.contains(0))
            cases += 1
    print("Directed profiles, equality compatible, top intervals", cases, equalities, top)


def supply_checks():
    """Exhaust small iid score laws and take each best subset by sorting."""
    laws = 0
    scenarios = 0
    for n in range(1, 6):
        for weights in ((1, 1, 1), (2, 1, 4), (3, 3, 1)):
            mass = [Fraction(w, sum(weights)) for w in weights]
            for middle in (Fraction(1, 8), Fraction(1, 3)):
                support = (Fraction(0), middle, Fraction(1, 2))
                mean = sum(q*p for q, p in zip(mass, support, strict=True))
                scores = [0]*n
                for row in product(range(3), repeat=n):
                    weight = prod(mass[j] for j in row)
                    misses = sorted(1-support[j] for j in row)
                    miss = 1
                    for k, p in enumerate(misses):
                        miss *= p
                        scores[k] += weight*(1-miss)
                    scenarios += 1
                for jobs, score in enumerate(scores, 1):
                    assert score <= hit(n, jobs, mean, mean/support[-1])
                    laws += 1
    print("Exact comparisons, score vectors", laws, scenarios)


def finite_error(a, growth):
    """One-sided error of replacing finite survivor weight by the limit."""
    constant = arb.const_euler().exp()
    positive = constant*constant.log()-constant+1
    negative = 2-constant-constant*(2/constant).log()
    # Beyond two use the sum of the successive factorial bounds through infinity.
    later = constant*(arb(1).exp()-arb(5)/2)
    even = (growth+1/growth)/2
    odd = (growth-1/growth)/2
    atom = constant*a*(even-1)
    local = a*(odd*(1+negative)+even*(positive+later))/(1-100*a)
    remainder = growth*constant/arb.fac_ui(101)
    return atom+local+remainder


def upper_score(height, stress, jobs, growth, rho, independent):
    """Upper bound at all suppression costs A <= log(growth)."""
    a = arb(44)/height
    scaled = rho(growth)-finite_error(a, growth)
    if not scaled > a*arb.const_euler().exp():
        return arb(1)
    ratio = scaled/(a*arb.const_euler().exp())-1
    limit = stress/(stress+ratio)
    if not independent:
        return jobs*limit
    prime = stress*nominal(height, 44)
    return hit(INVENTORY, jobs, prime, prime/limit)


def rejected(height, stress, jobs, rho, independent):
    """Find and certify a rejected grid point. No claim of optimal rounding."""
    target = arb(str(TARGET))
    lo, hi = 5_000_000, 7_000_000
    while hi-lo > 1:
        mid = (lo+hi)//2
        score = upper_score(height, stress, jobs, arb(mid)/10**6, rho, independent)
        if score < target:
            lo = mid
        else:
            hi = mid
    growth = arb(lo)/10**6
    assert upper_score(height, stress, jobs, growth, rho, independent) < target
    return growth.log()


def study(density, rho):
    error = tail_error()
    target = arb(str(TARGET))
    # Endpoints derived by the preceding independent late-tag search.
    cutoffs = ((50293216, 50544446, 50775598), (50229512, 50482251, 50714724),
               (50426032, 50678453, 50910681), (50360569, 50614558, 50848159))
    configurations = product(HEIGHTS, (arb(1), arb(99)/100))
    for (height, stress), row in zip(configurations, cutoffs, strict=True):
        base = nominal(height, 44)
        for jobs, cutoff in enumerate(row, 11):
            u = arb(height)/cutoff
            required = (arb(height-44)/cutoff).log()
            composite = tag_ratio(u, arb(44), height, density, error)[1]
            passed = hit(INVENTORY, jobs, base*stress, base*(stress+composite))
            assert passed > target
            union = rejected(height, stress, jobs, rho, False)
            independent = rejected(height, stress, jobs, rho, True)
            assert union < independent < required < arb("1.1")*union
            print("H, stress, k, union, iid, tag, maximum iid drop %",
                  height, stress.str(4), jobs,
                  *(x.str(13) for x in (union, independent, required,
                                         100*(1-independent/required))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable the subsolution, finite error and supply checks")
    with ctx.workprec(192):
        density = dickman()
        scale = arb.const_euler().exp()

        def rho(x):
            return scale*density(x)

        profile_checks(rho)
        supply_checks()
        study(density, rho)
