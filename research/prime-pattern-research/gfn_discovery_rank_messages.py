"""Information required to shorten a product-ordered generalized Fermat search."""

from itertools import combinations
from math import comb, factorial, log, prod, sqrt

from flint import arb, ctx

from gfn_discovery_channels import ORDER, POOL, correction, divergence, factor
from gfn_discovery_ladder_envelope import PRICE, WIDTH, YEAR, erasures, work
from gfn_discovery_rank_overlap import (
    BUDGETS, COUNT, DELTA, GRID, H, HIGH, J, K, LOW, SIGMA, errors, first_open, two_signs,
)


TIER = 1_500_000
GIB = 1 << 33


class Campaign:
    def __init__(self, quota, minus, plus):
        self.q = quota
        density = arb(1) if quota == 1_562_424 else arb(".99")
        base = arb("1.781072417990198")*79*density
        h, j, k = map(arb, (H, J, K))
        self.low = base/333192839
        self.upper = base*(h+j+k+arb("1e-14")).exp()/332192807
        self.rate = base*(h/2+j+k+arb("1e-14")).exp()/332192807
        self.extra = 2*((h/2).exp()-1)*COUNT*plus
        self.loss = (h*COUNT*minus+j*GRID*arb(".002046745514357")
                     +k*GRID*arb(".00208715416429"))
        self.ratio = ((j+k)/2+arb("1e-12")).exp()/(1-self.upper)
        self.slope = (1-arb(SIGMA**2)/(LOW-quota)**2)*(1-self.upper)**quota*self.low
        assert errors(self.upper) < arb(DELTA)

    def absolute(self, t):
        return (-self.rate*(t+self.extra)/(1-self.upper)).exp()-arb(".5")-arb(DELTA)

    def ordered(self, t):
        d = self.q-t-self.loss-self.ratio*self.extra-(self.ratio-1)*(HIGH-self.q)
        allowance = self.upper*((self.ratio-1)*SIGMA/2+4)+2*arb(DELTA)
        return self.slope*d-allowance


def mass_bounds(campaign, start, stop, weighted):
    """Upper total mass and lower/upper selected mass using dominating weights."""
    assert 0 < start <= stop <= campaign.q < LOW
    extra = campaign.extra if weighted else arb(0)
    scale = campaign.rate if weighted else campaign.upper
    filled = 1-arb(SIGMA**2)/(LOW-start)**2
    bounds = []
    for r in range(1, ORDER+1):
        total = (HIGH+extra)**r/factorial(r)
        if r >= 2:
            total += SIGMA**2*(POOL+extra)**(r-2)/(2*factorial(r-2))
        small = filled*comb(start, r)
        large = (stop+extra)**r/factorial(r) if weighted else arb(comb(stop, r))
        # At fixed selected mass the variance grows with total mass.
        assert 0 < small < large < total
        assert small > total/2 or small < total/2
        assert large > total/2 or large < total/2
        selected = min(max(small, total/2), large)
        variance = selected*(total-selected)
        bounds.append((r, total, variance, factor(r)*scale**r))
    return bounds, large*factor(ORDER)*scale**ORDER


def penalty(bounds, bits):
    terms, result = bounds
    for r, total, variance, scale in terms:
        cost = divergence(r, bits)
        pinsker = total*(cost/2).sqrt()
        moment = (2*cost*variance).sqrt()+total*cost/3
        assert pinsker < moment or moment < pinsker
        result += scale*min(pinsker, moment)
    return result


def inverse(bounds, target):
    """First integer alphabet width for which the present comparison is inconclusive."""
    lo, hi = 0, 1 << 60
    while hi-lo > 1:
        mid = (lo+hi)//2
        value = penalty(bounds, mid)
        if value < target:
            lo = mid
        else:
            assert value > target
            hi = mid
    assert penalty(bounds, lo) < target < penalty(bounds, hi)
    return hi


def ladders(campaign, absolute):
    for multiplier, widen in ((1, 0), (8191, 369)):
        marks = WIDTH-erasures(multiplier)
        for width in (1, 4096, 16384):
            k = 0
            while work(width+widen, k, marks, True)[0] < absolute:
                k += 1
            jobs, minimum = work(width+widen, k-1, marks, True)
            next_jobs, _ = work(width+widen, k, marks, True)
            assert 0 < jobs < absolute <= next_jobs
            bounds = mass_bounds(campaign, jobs, jobs, True)
            ceiling = arb(".5")-campaign.absolute(jobs)+penalty(bounds, GIB)
            assert ceiling < arb(".5")
            print("Ladder marks, width, last k, adjacent jobs, upper %, private years at half",
                  marks, width, k-1, jobs, next_jobs, (100*ceiling).str(14),
                  round(float(minimum(absolute)*PRICE/YEAR), 8))


def compare(campaign):
    q = campaign.q
    print("Quota, public limits", q, first_open(q, campaign.absolute),
          first_open(q, campaign.ordered))
    for bits in (1 << 20, GIB):
        old = correction(q, campaign.upper, bits)
        for weighted in (False, True):
            drift = penalty(mass_bounds(campaign, TIER, q, weighted), bits)
            assert drift < old
            half = first_open(q, lambda t: campaign.absolute(t)-drift)
            match = first_open(q, lambda t: campaign.ordered(t)-drift)
            assert half > 1_520_000 and 1000*match > 995*q
            print("Bits, weighted, old, drift, half, ordered, savings %",
                  bits, weighted, old.str(14), drift.str(16), half, match,
                  round(100*(q-match)/q, 7))
            print("Positive exclusions at previous jobs",
                  (campaign.absolute(half-1)-drift).str(10),
                  (campaign.ordered(match-1)-drift).str(10))
            if weighted and bits == GIB:
                ladders(campaign, half)
                years = (half+1)*332192433*PRICE/YEAR
                print("Primary and one replay years", round(float(years), 8))
    for keep in (99, 90):
        t = keep*q//100
        bounds = mass_bounds(campaign, t, t, True)
        drift = penalty(bounds, GIB)
        needed = inverse(bounds, campaign.ordered(t))
        print("Keep %, quota, minimum bits, ceiling %, minimum gap pp", keep, t,
              needed, (100*(arb(".5")-campaign.absolute(t)+drift)).str(14),
              (100*(campaign.ordered(t)-drift)).str(14))


def controls():
    """Check both KL directions of displacement and a finite, label-dependent slate."""
    cases = 0
    for i in range(1, 100):
        p = i/100
        for j in range(101):
            a = j/100
            d = (a*log(a/p) if a else 0)+((1-a)*log((1-a)/(1-p)) if a < 1 else 0)
            assert abs(a-p) <= sqrt(2*d*p*(1-p))+d/3+1e-13
            cases += 1
    # Five independent flags. Pick three positions, giving hits priority in one
    # treatment, misses priority in the other. Mix in a uniform list for support.
    probabilities = (.05, .12, .15, .21, .28)
    n, t = len(probabilities), 3
    checks = 0
    for prefer in (False, True):
        outcomes = []
        for mask in range(1 << n):
            flags = tuple(bool(mask & (1 << i)) for i in range(n))
            weight = prod(p if flag else 1-p for p, flag in zip(probabilities, flags, strict=True))
            chosen = sorted(range(n), key=lambda i: flags[i] != prefer)[:t]
            outcomes.append((flags, weight, chosen))
        for r in range(1, t+1):
            total = selected = drift = largest = 0
            uniform = comb(t, r)/comb(n, r)
            for subset in combinations(range(n), r):
                w = prod(probabilities[i] for i in subset)
                p = a = 0
                for flags, weight, chosen in outcomes:
                    include = .8*all(i in chosen for i in subset)+.2*uniform
                    p += weight*include
                    if all(flags[i] for i in subset):
                        a += weight*include/w
                largest = max(largest, a*log(a/p)+(1-a)*log((1-a)/(1-p)))
                total += w
                selected += w*p
                drift += w*(a-p)
                checks += 1
            assert (drift > 0) == prefer
            bound = sqrt(2*largest*selected*(total-selected))+largest*total/3
            assert abs(drift) <= min(total*sqrt(largest/2), bound)+1e-14
    # With inventory equally often zero or ten, E choose(N,2) exceeds (EN)^2/2.
    assert comb(10, 2)/2 > 5**2/2
    print("Binary KL cases, weighted subsets and counterexample", cases, checks, 22.5, 12.5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable probability and interval checks")
    controls()
    with ctx.workprec(192):
        signs = two_signs()
        for quota, _ in BUDGETS:
            compare(Campaign(quota, *signs))
