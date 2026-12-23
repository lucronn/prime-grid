"""Price one screened generalized Fermat list and one hazard-ordered 9M prefix."""

from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from fractions import Fraction
from itertools import combinations, product
from math import ceil, exp, expm1, fsum, isqrt, log, log1p, sqrt

import numpy as np

import gfn_bases as base
import polynomial
import prime_norm_window_wheel_quarticexchange as exchange


YEAR = base.YEAR
HEIGHT = 333_192_839
GAMMA = 1.781072417990198
FLOOR = float(base.FLOOR)
DEBITS = 2*float(base.DEBIT)
TARGET = -log1p(-FLOOR-DEBITS)
COUNT = 727_173
DEPTHS = range(61, 73)


@dataclass(frozen=True)
class Law:
    supply: float = .90
    dispersion: int = 100
    rates: float = 1.
    grh: bool = False


def error(bits):
    """Outward rational GRH log-tail bound, with integer square root for odd bits."""
    d = base.L
    x = 1 << bits
    lo = Fraction(69*bits, 100)
    hi = Fraction(70*bits, 100)
    disc = d*22*Fraction(7, 10)
    c = (Fraction(1, 6)+2/lo)*disc+d
    e = (d+1)*(Fraction(1, 24)+2/lo**2)
    value = (c+e*hi+2*(1+1/lo)*(c+e*(hi+2)))/isqrt(x)+Fraction(d*d, 2*(x-d))
    if bits % 2 == 0:
        assert value == polynomial.tail(bits, d, disc, 0)
    return ceil(value*10**9)/1e9


def assumptions(bits, law):
    m = law.supply*base.SURVIVORS32*32/bits
    correction = 1-error(bits) if law.grh else 1.
    probability = GAMMA*bits/HEIGHT*law.rates*correction
    hazard = -log1p(-probability)
    assert m*hazard < log(2)
    return m, hazard, -log1p(-.2366*law.rates)


def missing(n, m, v):
    gap = m-n
    # The rationalized expression avoids subtracting almost equal numbers.
    return v*m/(2*(sqrt(gap*gap+v*m)+gap)) if v else 0.


def log_miss(n, m, v, h):
    return log1p(expm1(-h*n)*(1-missing(n, m, v)/n))


def sharp_miss(n, m, v, h):
    """Log of the largest miss over nonnegative real supplies at fixed moments."""
    if not v:
        return -h*n
    variance = v*m
    gap = m-n

    def derivative(z):
        distance = gap+z
        return h*(distance+variance/distance)+2*expm1(-h*z)

    low, high = 0., n
    if derivative(n) < 0:
        for _ in range(55):
            mid = (low+high)/2
            if derivative(mid) > 0:
                low = mid
            else:
                high = mid
    z = high
    distance = gap+z
    weight = variance/(variance+distance**2)
    upper = m+variance/distance
    lower = n-z
    result = -h*n+log1p(weight*expm1(h*z))
    achieved = weight*exp(-h*lower)+(1-weight)*exp(-h*min(n, upper))
    assert abs(exp(result)-achieved) < 1e-13
    assert abs((upper-m)*(m-lower)-variance) < 1e-9*max(1, variance)
    return result


def first_true(low, high, test):
    """Return the first true integer in a monotone interval, or high+1."""
    end = high+1
    while low < end:
        mid = (low+end)//2
        if test(mid):
            end = mid
        else:
            low = mid+1
    return low


def controls():
    laws = 0
    for (a, b), weight, scale in product(combinations(range(16), 2), (.1, .4, .8), (1., .9)):
        mu = a*weight+b*(1-weight)
        m = mu*scale
        v = weight*(1-weight)*(b-a)**2/mu
        for n in range(1, int(m)+1):
            h = .5/m
            actual = weight*exp(-h*min(a, n))+(1-weight)*exp(-h*min(b, n))
            sharp = exp(sharp_miss(n, m, v, h))
            assert actual <= sharp+1e-14 and sharp <= exp(log_miss(n, m, v, h))+1e-14
            laws += 1
    count = 0
    for m, v, h, unit in product((10.3, 35, 51.4), (1, 9, 16), (.002, .01), (.1, 1, 2)):
        low = ceil(v/4)
        high = int(m)

        def cost(n):
            residual = .6+log_miss(n, m, v, h)
            return n*unit+80*residual+200*max(0., residual-.4)

        prices = [cost(n) for n in range(low, high+1)]
        assert min(np.diff(prices, 2)) > -1e-11
        best = first_true(low, high-1, lambda n: cost(n+1) >= cost(n))
        assert abs(cost(best)-min(prices)) < 1e-11
        count += 1
    print("Small moment and exhaustive optimizer controls", laws, count)


class Archive:
    def __init__(self):
        p, hazard, _ = exchange.mersenne.inventory()
        cap = exchange.mersenne.NINE
        assert p.searchsorted(cap, side="right") == COUNT
        p = p[:COUNT].copy()
        hazard = hazard[:COUNT].copy()
        assert p.sum() == 255_120_574_039_043
        self.rate = exchange.calibrations()[0][0]
        self.native = exchange.stock_cost(cap, self.rate)
        self.drain = exchange.replay(cap, exchange.CPU_SECOND)
        cost = 1.01*self.rate*p+self.native
        assert self.drain < cost.min()
        order = np.argsort(cost/hazard, kind="stable")
        self.steps = np.r_[0, np.cumsum(p[order], dtype=np.int64)]
        self.raw = hazard[order]
        self.total = fsum(self.raw)
        self.share = np.r_[0., np.cumsum(self.raw)]
        self.share /= self.share[-1]
        self.price = self.steps*(1.01*self.rate)+np.arange(COUNT+1)*self.native
        assert -expm1(-self.total) > .2366
        mixed, plain = map(float, base.archived_rates()["paired"])
        self.work = 110_894_726*mixed+222_298_111*plain
        self.slot = self.work*1.10+4624
        self.fixed = self.drain+100*YEAR+41*(1.10*32*86400+4624)
        print("9M rate, marginal, years, drain, GFN main, slot, fixed",
              self.rate, -expm1(-self.total), self.price[-1]/YEAR, self.drain,
              self.work, self.slot, self.fixed)

    def fractional(self, required):
        assert 0 < required <= 1.
        k = int(self.share.searchsorted(required))
        fraction = (required-self.share[k-1])/(self.share[k]-self.share[k-1])
        return k, self.price[k-1]+fraction*(self.price[k]-self.price[k-1])


@dataclass(frozen=True)
class Offer:
    bits: int
    gfn: int
    mersenne: int
    years: float
    score: float
    lower: float
    full: float

    def bill(self, widening=4, start=60):
        screen = base.RAW*start*(1 << (self.bits-61))
        return self.years+screen*(widening if self.bits > 64 else 1)/YEAR


def optimize(archive, bits, law, ideal=False, bound=log_miss):
    m, h, full = assumptions(bits, law)
    v = 0 if ideal else law.dispersion
    low, high = max(1, ceil(v/4)), int(m)
    assert TARGET > m*h and full < TARGET

    def share(n):
        return (TARGET+bound(n, m, v, h))/full

    low = first_true(low, high, lambda n: share(n) <= 1)
    if low > high:
        return None

    def objective(n):
        return archive.fractional(share(n))[1]+archive.slot*n

    n = first_true(low, high-1, lambda j: objective(j+1) >= objective(j))
    assert objective(n) <= min(map(objective, {max(n-1, low), min(n+1, high)}))+.01
    k, partial = archive.fractional(share(n))
    relaxed = (archive.fixed+partial+archive.slot*n)/YEAR
    price = (archive.fixed+archive.price[k]+archive.slot*n)/YEAR
    fixed_m = (archive.fixed+archive.price[-1]+archive.slot*low)/YEAR

    def score(index):
        return -expm1(bound(n, m, v, h)-full*archive.share[index])-DEBITS

    assert score(k-1) < FLOOR <= score(k)
    assert 0 <= price-relaxed < .087
    return Offer(bits, n, k, price, score(k), relaxed, fixed_m)


def audit(archive, offer, law, selected=True):
    """Recompute selected odds from powers and an independent prefix sum."""
    bits, n, k = offer.bits, offer.gfn, offer.mersenne
    m = D(str(law.supply))*base.SURVIVORS32*32/bits
    gap = m-n
    shortage = ((gap**2+law.dispersion*m).sqrt()-gap)/2
    scale = D(str(law.rates))
    extra = 1-D(str(error(bits))) if law.grh else D(1)
    p = D(str(GAMMA))*bits*scale*extra/HEIGHT
    miss = (1-p)**n
    gfn_miss = miss+(1-miss)*shortage/n
    full_miss = 1-D(".2366")*scale
    prefix = fsum(archive.raw[:k])

    def score(amount):
        m_miss = full_miss**(D(str(amount))/D(str(archive.total)))
        return 1-gfn_miss*m_miss-2*base.DEBIT

    before = score(prefix-archive.raw[k-1])
    actual = score(prefix)
    if not selected:
        return actual
    assert before < base.FLOOR <= actual and abs(float(actual)-offer.score) < 1e-12
    print("Prefix hazard, credit", prefix, float(1-full_miss**(D(str(prefix))/D(str(archive.total)))))
    print("Audit b, n, k, total steps, mean, shortfall cap, previous, score",
          bits, n, k, archive.steps[k], round(m, 3), round(shortage, 3),
          round(before, 13), round(actual, 13))


def old(archive):
    for bits in (61, 69):
        m, h, full = assumptions(bits, Law())

        def score(n):
            debit = 100*m/(100*m+(m-n)**2)
            return -expm1(-full-h*n)-debit-DEBITS

        def cost(n):
            screen = 60*base.RAW*(1 << (bits-61))
            return (archive.price[-1]+archive.fixed+n*archive.slot+screen)/YEAR

        if bits == 61:
            assert abs(score(base.QUOTA)-float(base.score(HEIGHT, base.QUOTA)[0])) < 1e-13
            assert round(cost(base.QUOTA), 2) == 156481.13
        k = first_true(1, int(.8*m), lambda n: score(n) >= FLOOR)
        assert k == {61: 1_326_553, 69: 1_173_169}[bits]
        assert score(k-1) < FLOOR <= score(k)
        print("Cantelli control", bits, k, score(k), cost(k))


def study(archive):
    scenarios = {
        "nominal": Law(),
        "99%": Law(rates=.99),
        "lower mean": Law(supply=.80),
        "double dispersion": Law(dispersion=200),
        "combined": Law(.80, 200, .99),
        "GRH stress": Law(.90, 100, .99, True),
    }
    print("GRH rational log caps", [(b, error(b)) for b in DEPTHS])
    sharp = [optimize(archive, b, Law(), bound=sharp_miss) for b in DEPTHS]
    count = (sharp[0].full*YEAR-archive.fixed-archive.price[-1])/archive.slot
    assert round(count) == 1_323_079
    for widening in (1, 4, 16):
        best = min(sharp, key=lambda o: o.bill(widening))
        print("Sharp winner, widening, b, n, k, score, years, whole 9M",
              widening, best.bits, best.gfn, best.mersenne, best.score, best.bill(widening),
              min(o.bill(widening)+o.full-o.years for o in sharp))
    for name, law in scenarios.items():
        offers = [o for b in DEPTHS if (o := optimize(archive, b, law))]
        assert len(offers) == len(DEPTHS)
        control = offers[0]
        print(name, "61-bit price, GFN, 9M, full 9M", control.bill(),
              control.gfn, control.mersenne, control.full+base.RAW*60/YEAR)
        if name == "nominal":
            audit(archive, control, law)
            print("Fourfold grid", [(o.bits, round(float(o.bill()), 3)) for o in offers])
            primary = min(offers, key=lambda o: o.bill())
            for key, changed in scenarios.items():
                print("Frozen 67-bit stress", key, round(audit(archive, primary, changed, False), 12))
        for widening, start in ((1, 60), (4, 60), (16, 60), (4, 600)):
            best = min(offers, key=lambda o: o.bill(widening, start))
            years = best.bill(widening, start)
            full = min(o.bill(widening, start)+o.full-o.years for o in offers)
            saving = 1-years/control.bill(widening, start)
            print(name, "widening, start, depth, GF, M, years, score, full M, saved vs 61",
                  widening, start, best.bits, best.gfn, best.mersenne, round(years, 5),
                  round(best.score, 12), round(full, 5), round(100*saving, 5))
            if (widening, start) == (4, 60) or (name == "nominal" and widening == 16):
                audit(archive, best, law)
            if name == "nominal":
                ideal = min(o.bill(widening, start)+o.lower-o.years
                            for b in DEPTHS if (o := optimize(archive, b, law, True)))
                print("Perfect-supply lower, gap, screen, serial, repeated, saving vs original",
                      ideal, years-ideal, years-best.years,
                      years+(best.mersenne-1)*archive.drain/YEAR,
                      years+best.gfn*archive.slot/YEAR, 1-years/156481.13)
                if start == 60 and widening in (4, 16):
                    assert years < .97*156481.13


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 55
        controls()
        stock = Archive()
        old(stock)
        study(stock)
