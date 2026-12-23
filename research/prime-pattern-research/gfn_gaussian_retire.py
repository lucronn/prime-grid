"""Uniform price sensitivity for picking fully screened survivors after all strikes."""

from fractions import Fraction
from itertools import product
from math import comb, prod

from flint import arb, ctx

from gfn_gaussian_linear import inert_count, polytope_cost
from gfn_gaussian_pivots import JOBS, physical_ceiling, product_prices

PAIRS = 4_838_388


def divergence(n, quota, fraction):
    assert n >= quota
    p = arb(fraction.numerator)/fraction.denominator
    if n*fraction >= quota:
        return arb(0)
    value = quota*(arb(quota)/(n*p)).log()
    if n > quota:
        value += (n-quota)*(arb(n-quota)/(n*(1-p))).log()
    return value


def log_union(d, n, quota, fraction, colors, pairs):
    """Logarithm of the union bound, capped at zero, for the upper-tail regime."""
    assert 1 <= d <= pairs and quota >= 2*d
    if n < quota:
        return arb(-10**9)  # The event is empty.
    log_count = d*(1+(arb(pairs)/d).log())
    value = log_count-divergence(n, quota, fraction)/colors
    return min(arb(0), value)


def bins(first, stop, count):
    for i in range(count):
        low = first+i*(stop-first)//count
        high = first+(i+1)*(stop-first)//count-1
        if high >= low:
            yield low, high


def basis_terms(cap, d, n, quota, slots, sizes):
    """Each ordered basis identifies one space, even with repeated rows."""
    assert cap(d) < n
    blocks = [(last-first+1, d-last, cap(last)) for first, last in bins(0, d, slots)]
    for low, high in bins(quota, cap(d)+1, sizes):
        choices = prod(max(free, low-covered)**length for length, free, covered in blocks)
        yield d*arb(n).log()-arb(choices).log(), high


def basis_test(cap, inert):
    target = -arb(10**7).log()
    for d, budget in ((1083, 17688), (972, 15826)):
        assert polytope_cost(d, inert) <= budget < polytope_cost(d+1, inert)
        for slots in (16, 32):
            terms = list(basis_terms(cap, d, 2*PAIRS, JOBS, slots, 4*slots))
            for survival in (Fraction(1, 2), Fraction(9, 20)):
                tails = [(tax, divergence(m, JOBS, survival)) for tax, m in terms]
                for colors in (16, 8, 4):
                    bounds = [tax-loss/colors for tax, loss in tails]
                    clears = all(b < target for b in bounds)
                    print("Basis d, bins, s, h, log upper, clears", d, slots, survival,
                          colors, round(max(map(float, bounds)), 4), clears)
    for slots in (64, 96):
        terms = basis_terms(cap, 1083, 2*PAIRS, JOBS, slots, 4*slots)
        bounds = [tax-divergence(m, JOBS, Fraction(1, 2))/16 for tax, m in terms]
        print("Refined bins, log upper, clears", slots, round(max(map(float, bounds)), 4),
              all(b < target for b in bounds))


def dependent_toy():
    # Each coin is duplicated on two equal orientations. The only three
    # one-dimensional subspaces have 4, 4, 2 coins respectively.
    p = Fraction(1, 8)
    for quota in (6, 8):
        probability = Fraction(0)
        for coins in product((0, 1), repeat=10):
            leaders = max(sum(coins[:4]), sum(coins[4:8]), sum(coins[8:]))
            if 2*leaders >= quota:
                ones = sum(coins)
                probability += p**ones*(1-p)**(10-ones)
        one = sum(comb(4, k)*p**k*(1-p)**(4-k) for k in range(quota//2, 5))
        assert probability == 1-(1-one)**2
        exact = arb(probability.numerator)/probability.denominator
        good = log_union(1, 8, quota, p, 2, 10).exp()
        wrong = log_union(1, 8, quota, p, 1, 10).exp()
        assert wrong < exact < good < 1
        costs = basis_terms([0, 8].__getitem__, 1, 20, quota, 32, 128)
        bound = max((tax-divergence(m, quota, p)/2).exp() for tax, m in costs)
        assert exact < bound < good
        print("Toy quota, exact, h=2 upper, h=1 violation", quota, probability, float(good), float(wrong))


def minimum_dimension(capacity, survival, colors):
    def risk(d):
        return log_union(d, capacity(d), JOBS, survival, colors, PAIRS)

    target = -arb(10**7).log()
    lo, hi = 390, 2494
    assert risk(lo) < target < risk(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if risk(mid) < target:
            lo = mid
        else:
            hi = mid
    assert risk(lo) < target < risk(hi)
    print("Survival, h, dimension floor, adjacent log bounds",
          survival, colors, hi, round(float(risk(lo)), 5), round(float(risk(hi)), 5))
    return hi


def main():
    with ctx.workprec(128):
        dependent_toy()
        cap = physical_ceiling()
        inert = inert_count()
        for survival in (Fraction(1, 2), Fraction(9, 20)):
            for colors in (1, 2, 4, 8, 16):
                d = minimum_dimension(cap, survival, colors)
                product_prices(polytope_cost(d, inert))
        assert cap(390) < JOBS <= cap(391)
        print("No survival model, dimension floor", 391)
        product_prices(polytope_cost(391, inert))
        basis_test(cap, inert)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable selection checks")
    main()
