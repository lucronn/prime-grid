"""Bound supported Gaussian product inventories via independent prime exponents."""

from bisect import bisect_right
from collections import Counter
from decimal import Decimal as D
from functools import cache
from itertools import accumulate, combinations, combinations_with_replacement
from math import isqrt

from flint import fmpz, fmpz_mat

from gfn_gaussian_check import LOW, HIGH
from gfn_gaussian_conjugate import monomials

JOBS = 1_570_382
BUDGETS = sorted((10_144, 13_246, 13_246*6409//4800, 13_246*5735//4800))


def generators(limit):
    """Prime norms, with the two split generators distinct even at equal norm."""
    norms = [2]
    for p in range(5, limit+1, 4):
        if fmpz(p).is_prime():
            norms.extend((p, p))
    for p in range(7, isqrt(limit)+1, 4):
        if fmpz(p).is_prime():
            norms.append(p*p)
    return sorted(norms)


def cofactor_count(free, low, high):
    """Count a large annulus without storing all the eligible cofactors."""
    left = monomials(free[:12], high)
    right = monomials(free[12:], high)
    return sum(bisect_right(left, high//r)-bisect_right(left, (low-1)//r) for r in right)


def pivot_bounds(low, high, free, large, tail):
    """Give every pivot its own most favorable set of partners."""
    smallest = large[0]
    assert smallest**3 > high
    zero = cofactor_count(free, low, high)
    small = monomials(free, high//smallest)

    def count(scale):
        return bisect_right(small, high//scale)-bisect_right(small, (low-1)//scale)

    # An unlisted large prime has no large partner. Let b=floor(high/p).
    last = high//(high//smallest+1)
    tail_max = max(bisect_right(small, b)-bisect_right(small, (low*b-1)//high)
                   for b in range(1, last+1))
    rows = Counter()
    for p, multiplicity in Counter(large).items():
        partners = [count(p*q) for q in large[:bisect_right(large, high//p)]]
        diagonal = count(p*p)
        if p*p <= high:
            partners.remove(diagonal)
        partners.sort(reverse=True)
        # A single projected factor fixes the entire large part. It may hide
        # a second factor on a coordinate outside the chosen pivot set.
        single = max(count(p), partners[0] if partners else 0)
        fixed = 2*(single+diagonal)
        prefix = tuple(accumulate((n for n in partners if n), initial=0))
        rows[fixed, prefix] += multiplicity

    @cache
    def ceiling(d):
        if d == 0:
            return zero
        prices = Counter()
        if tail:
            prices[2*tail_max] = d
        for (fixed, prefix), multiplicity in rows.items():
            score = fixed+prefix[min(d, len(prefix))-1]
            prices[score] += multiplicity
        left = d
        total = 0
        for score in sorted(prices, reverse=True):
            used = min(left, prices[score])
            total += used*score
            left -= used
            if left == 0:
                return zero+total//2
        raise ValueError("more pivots than available coordinates")

    return zero, ceiling, len(small), bisect_right(small, high//smallest**2), tail_max


def controls():
    count = hidden = 0
    for low, high in ((12, 78), (25, 124), (77, 124)):
        free = [2]
        large = [5, 5, 13, 13, 29]
        assert large[0]**3 > high
        rows = Counter()
        for size in (0, 1, 2):
            for factors in combinations_with_replacement(range(len(large)), size):
                vec = [0]*len(large)
                scale = 1
                for i in factors:
                    scale *= large[i]
                    vec[i] += 1
                while scale <= high:
                    if scale >= low:
                        rows[tuple(vec)] += 1
                    scale *= 2
        dims = range(1, len(large)+1)
        zero, caps, *_ = pivot_bounds(low, high, free, large, False)
        assert zero == rows[(0,)*len(large)]
        support = [v for v in rows if any(v)]
        for d in dims:
            for basis in combinations(support, d):
                if fmpz_mat(list(basis)).rank() != d:
                    continue
                included = [v for v in support if fmpz_mat([*basis, v]).rank() == d]
                assert zero+sum(rows[v] for v in included) <= caps(d)
                count += 1
                hidden += d == 1 and any(v.count(1) == 2 for v in included)
        # A tail starting above high/min(large) may contain arbitrary singles.
        head = [p for p in large if p*large[0] <= high]
        assert head and len(head) < len(large)
        relaxed = pivot_bounds(low, high, free, head, True)[1]
        assert all(relaxed(d) >= caps(d) for d in dims)
    assert hidden
    print("Independent small bases, hidden controls", count, hidden)


def product_prices(products):
    screen = D("1953.673723792")
    rates = (("112353.622917", "3870.098130", "105874.679189"),
             ("125907.975915", "3957.714209", "119615.954345"))
    payment = screen*products/13246
    for old, fixed, initial in rates:
        old, fixed, initial = map(D, (old, fixed, initial))
        total = fixed+initial+payment
        required = max(D(0), 100*(total-old)/payment)
        print("Products, total, saving %, speedup, required reduction %", products,
              round(total, 6), round(100*(1-total/old), 6),
              round(old/total, 8), round(required, 6))


def inverse_prices(ceiling, step_counts=(17, 18), survival_rates=(100, 60, 50, 45, 40, 35)):
    observed = {}
    for survival in survival_rates:
        quota = (100*JOBS+survival-1)//survival
        lo, hi = 0, 1
        while ceiling(hi) < quota:
            lo, hi = hi, 2*hi
        while hi-lo > 1:
            mid = (hi+lo)//2
            observed[mid] = ceiling(mid)
            if observed[mid] >= quota:
                hi = mid
            else:
                lo = mid
        assert ceiling(lo) < quota <= ceiling(hi)
        print("Survival, quota, pivots, adjacent", survival, quota, hi, ceiling(lo), ceiling(hi))
        for steps in step_counts:
            product_prices(steps*hi)
    values = [observed[d] for d in sorted(observed)]
    assert values == sorted(values)


def physical_ceiling():
    assert 449**3 <= HIGH < 450**3
    free = generators(449)
    large = [p for p in generators(HIGH//450) if p > 449]
    large = [p for p in large if p <= HIGH//large[0]]
    assert large[0] == 457
    zero, limits, one, two, tail = pivot_bounds(LOW, HIGH, free, large, True)
    assert (zero, one, two) == (341_103, 43_513, 304)
    print("Free, explicit large, smooth zero, prefix one, prefix two, tail",
          len(free), len(large), zero, one, two, tail)
    return limits


def main():
    controls()
    limits = physical_ceiling()
    for budget in BUDGETS:
        for steps in (18, 17):
            d = budget//steps
            cap = limits(d)
            print("Budget, steps, pivots, cap, threshold %, jobs at 45 and 50 %",
                  budget, steps, d, cap, round(100*JOBS/cap, 6), cap*45//100, cap//2)
    inverse_prices(limits)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable pivot checks")
    main()
