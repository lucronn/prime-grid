"""Design a prospective positive-report test for a specified discovery budget."""

from decimal import Decimal as D, localcontext
from functools import cache
from math import comb
from statistics import NormalDist

from flint import arb, ctx

import gfn_discovery_history_support_price as price


SIZE = D(".025")
POWER = D(".8")
MEAN = D(12*price.RANK//25)
SCENARIOS = (("1.05", ".5"), ("1.10", ".5"), ("1.10", "0"),
             ("1.20", ".25"), ("1.20", ".5"))


class Campaign:
    def __init__(self, saving, ends, reference):
        self.saving = saving
        self.h, self.target, self.debit = reference
        limit = price.REFERENCE*(100-saving)/100
        self.jobs = price.bracket(lambda n: price.costs(n, ends)[1] > limit,
                                  1_254_878, price.BASE.jobs)-1
        self.years = price.costs(self.jobs, ends)[1]
        self.fourth = D(price.blocks.MOMENT.numerator)/price.blocks.MOMENT.denominator
        self.root = self.fourth.sqrt().sqrt()
        self.rows = [(k, w, MEAN-k, self.excess(MEAN-k))
                     for k, w in price.weights(self.jobs)]
        discount = (-self.h*MEAN).exp()
        gap = min(d for _, _, d, _ in self.rows)
        margin = gap*(discount-D(101)/256)-self.excess(0)-self.h*self.fourth.sqrt()
        assert margin > 0 and min(k for k, *_ in self.rows) > 600_000
        assert all(w >= 0 for _, w, *_ in self.rows)
        print("Budget %, jobs, retry grants, upper years, derivative margin",
              saving, self.jobs, price.grants(self.jobs), round(float(self.years), 6),
              round(margin, 6))

    def excess(self, x):
        if x <= self.root:
            return self.root/2-D(101)*x/256
        return 27*self.fourth/(256*x**3)

    def score(self, f, u):
        a = (u-f)/(1-f)
        scale = (1-f)/f
        curvature = (self.h*a*self.root)**2/2
        result = -self.debit
        for k, weight, d, short in self.rows:
            corner = k*scale
            width = min(d, corner)
            loss = self.h*((1-a)*short+a*self.excess(abs(corner-d)))
            loss += curvature*(width/d)**2
            bound = 1-(-self.h*(k+a*width)).exp()-loss
            result += weight*max(0, bound)
        return result

    @cache
    def threshold(self, f):
        """Surround the required share, using one for an unattainable tariff."""
        assert 0 < f < 1 and self.score(f, f) < self.target
        if self.score(f, D(1)) < self.target:
            return D(1), D(1)
        lo, hi = f, D(1)
        while hi-lo > D("1e-20"):
            mid = (lo+hi)/2
            if self.score(f, mid) < self.target:
                lo = mid
            else:
                hi = mid
        lo -= D("1e-19")
        hi += D("1e-19")
        assert self.score(f, lo) < self.target-D("1e-22")
        assert self.score(f, hi) > self.target+D("1e-22")
        return lo, hi


def ball(p):
    return arb(str(p), "1e-58")


@cache
def tail(n, c, p):
    """Binomial probability of at least c reports. Include both endpoints."""
    if c <= 0:
        return arb(1)
    if c > n:
        return arb(0)
    if p == 1:
        return arb(1)
    if p == 0:
        return arb(0)
    x = ball(p)
    if c == n:
        return x**n
    return x.beta_lower(c, n+1-c, regularized=True)


def reaches(value, level):
    cutoff = ball(level)
    if value >= cutoff:
        return True
    assert value < cutoff, (value, level)
    return False


def critical(n, p, level):
    """Largest c with tail >= level. The normal guess only seeds the search."""
    if p == 1:
        return n
    offset = NormalDist().inv_cdf(1-float(level))
    guess = float(n*p)+offset*float(n*p*(1-p))**.5+.5
    c = min(n, max(0, int(guess)))
    while not reaches(tail(n, c, p), level):
        c -= 1
    while reaches(tail(n, c+1, p), level):
        c += 1
    return c


def randomized(n, null, alternative):
    """Best power when randomization at the boundary count is allowed."""
    c = critical(n, null, SIZE)
    null_upper = tail(n, c+1, null)
    if alternative == 1 and c < n:
        return arb(1)
    x = ball(null)
    mass = comb(n, c)*x**c*(1-x)**(n-c)
    share = (ball(SIZE)-null_upper)/mass
    assert share >= 0 and share <= 1
    if alternative == 1:
        return share
    y = ball(alternative)
    return tail(n, c+1, alternative)+share*comb(n, c)*y**c*(1-y)**(n-c)


def power_point(n, c):
    """Surround the smallest alternative retaining power .80."""
    low, high = D(0), D(1)
    while high-low > D("1e-16"):
        mid = (low+high)/2
        if reaches(tail(n, c, mid), POWER):
            high = mid
        else:
            low = mid
    return low, high


def design(campaign, peak, floor, policy):
    fixed = policy == "fixed"
    split = (1-floor)/(peak-floor)
    anchor = D(".8") if fixed else split

    def retention(f):
        return min(peak*f, 1-floor*(1-f))

    def invert(r):
        if r <= peak*split or floor == 0:
            return r/peak
        return 1-(1-r)/floor

    alt = retention(anchor)
    low, high = campaign.threshold(anchor)
    print("Anchor", campaign.saving, peak, floor, policy, round(anchor, 10),
          round(high, 10), round(alt, 10))
    if low >= alt:
        print("INFEASIBLE", campaign.saving, peak, floor, policy, anchor, alt)
        return
    assert high < alt
    print("Maximum dilution toward uniform", round((alt-high)/(alt-anchor), 9))

    def sufficient(n):
        return reaches(randomized(n, low, alt), POWER)

    end = 2
    while not sufficient(end):
        end *= 2
    first = price.bracket(sufficient, 1, end)
    assert reaches(randomized(first, high, alt), POWER)

    # Deterministic power need not increase from n to n+1.
    n = first
    while True:
        best = critical(n, alt, POWER)
        for c in (best, best+1):
            if c < 1 or c > n or (fixed and c > best):
                continue
            if fixed:
                f_lower = f = anchor
            else:
                r_low, r_high = power_point(n, c)
                f_lower = invert(r_low)-D("1e-17")
                f = invert(r_high)+D("1e-17")
                assert not reaches(tail(n, c, retention(f_lower)), POWER)
            if reaches(tail(n, c, campaign.threshold(f_lower)[0]), SIZE):
                continue
            q_low, q_high = campaign.threshold(f)
            size = tail(n, c, q_high)
            r = retention(f)
            power = tail(n, c, r)
            assert not reaches(size, SIZE) and reaches(power, POWER)
            assert f*600_000 >= 1
            print("DESIGN", campaign.saving, peak, floor, policy, n, c, f, q_low, q_high, r, first)
            print("Randomized floor, reports, hits, fraction, null, alt, size, power",
                  first, n, c, round(f, 10), round(q_high, 10), round(r, 10),
                  round(float(size), 10), round(float(power), 10))
            return
        n += 1


def calculate():
    reference = price.reference()
    ends = price.tariff()
    historical = D(19_284_396)/19_938_265
    for saving in (1, 5, 10):
        campaign = Campaign(saving, ends, reference)
        q = campaign.threshold(historical)[1]
        print("31-bit control, fraction, threshold, all 309",
              round(historical, 10), round(q, 10), round(q**309, 10))
        for peak, floor in SCENARIOS:
            for policy in ("free", "fixed"):
                design(campaign, D(peak), D(floor), policy)
        if saving == 5:
            # Sensitivity analysis: replace 10% of the (1.10, .5) reports
            # with independent uniform draws. The change preserves the split.
            for policy in ("free", "fixed"):
                design(campaign, D("1.09"), D(".55"), policy)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable probability and price assertions")
    ctx.prec = 192
    with localcontext() as arithmetic:
        arithmetic.prec = 65
        calculate()
