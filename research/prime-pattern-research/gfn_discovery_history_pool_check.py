"""Exact two-state counterexample for pooled rank calibration at fixed stock."""

from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product

import gfn_discovery_history_support_price as price


STOCK = 1_723_758
HIGH = 5*STOCK//6


class Pool:
    """All mass is in the high tier with probability q, otherwise in the low tier."""

    def __init__(self, high, low, q, mass):
        self.high, self.low = high, low
        self.q = q
        self.a, self.b = mass/high, mass/low
        assert 0 < self.a < 1 and 0 < self.b < 1 and 0 < self.q < 1

    def hit(self, n, j):
        assert 0 <= j <= self.high and 0 <= n-j <= self.low
        return 1-self.q*(1-self.a)**j-(1-self.q)*(1-self.b)**(n-j)

    def best(self, n):
        """Merge two decreasing marginal-gain sequences, breaking ties low."""
        left, right = max(0, n-self.low), min(n, self.high)
        while left < right:
            j = (left+right)//2
            # Replacing the last low trial by the next high changes hit by high-low.
            high = self.q*self.a*(1-self.a)**j
            low = (1-self.q)*self.b*(1-self.b)**(n-j-1)
            if high > low:
                left = j+1
            else:
                right = j
        return left

    def score(self, n, top_first=False):
        return self.hit(n, min(n, self.high) if top_first else self.best(n))


def small_checks():
    allocations = 0
    for high, low in product(range(1, 7), repeat=2):
        for q in (F(high, high+low), F(1, 7), F(17, 20), F(11, 12)):
            pool = Pool(high, low, q, F(1, 2))
            before = 0
            for n in range(high+low+1):
                choices = range(max(0, n-low), min(high, n)+1)
                j = max(choices, key=lambda u: pool.hit(n, u))
                assert pool.best(n) == j and 0 <= j-before <= 1
                before = j
                allocations += len(choices)

    # Exhaust all 2^7 decision trees of depth three, including branches after hits.
    # Conditional on the active tier its first three draws have independent bits.
    trees = 0
    for high, low in ((5, 3), (3, 5), (3, 3)):
        pool = Pool(high, low, F(7, 10), F(3, 2))
        optimum = F(0)
        for policy in product((0, 1), repeat=7):
            total = F(0)
            for active, share, rate in ((1, pool.q, pool.a), (0, 1-pool.q, pool.b)):
                for bits in product((0, 1), repeat=3):
                    node = draws = hits = 0
                    for _ in range(3):
                        selected = policy[node] == active
                        hit = bits[draws] if selected else 0
                        draws += selected
                        hits += hit
                        node = 2*node+1+hit
                    if hits:
                        total += share*rate**sum(bits)*(1-rate)**(3-sum(bits))
            assert total == pool.hit(3, policy[0]+policy[1]+policy[3])
            optimum = max(total, optimum)
            trees += 1
        assert optimum == pool.score(3)
    print("Exact small allocations and adaptive policies", allocations, trees)


def budget(saving, ends):
    limit = price.REFERENCE*F(100-saving, 100)
    caps = []
    for side in (0, 1):
        cap = price.bracket(lambda n: price.costs(n, ends)[side] > limit,
                            1_254_878, price.BASE.jobs)-1
        assert price.costs(cap, ends)[side] <= limit < price.costs(cap+1, ends)[side]
        caps.append(cap)
    print("Saving %, maximum jobs under lower and upper tariffs", saving, *caps)
    return caps


def minimum(pool, target, top_first=False):
    n = price.bracket(lambda k: pool.score(k, top_first) >= target, 0, STOCK)
    before = pool.score(n-1, top_first)
    after = pool.score(n, top_first)
    assert before < target-D("1e-22") and after > target+D("1e-22")
    print("Top first" if top_first else "Optimal", "minimum jobs, gross below and at",
          n, round(before, 15), round(after, 15))
    return n


def checked_score(pool, n, top_first=False):
    # Every optimal prefix occurs in one order by merging the marginal gains.
    result = D(0)
    last = (0, 0)
    for k, weight in sorted(price.weights(n)):
        j = min(k, HIGH) if top_first else pool.best(k)
        assert j >= last[0] and k-j >= last[1] and weight >= 0
        # For any mass share u, the log derivative of the within-tier miss
        # bound is at most -gap. Its second derivative is at least -bend.
        a, b = pool.a, pool.b
        gap = j*a-(k-j)*b/(1-b)
        bend = j*(a/(1-a))**2+(k-j)*(b/(1-b))**2
        assert gap > 0 and gap**2 > bend
        result += weight*pool.hit(k, j)
        last = j, k-j
    return result


def pooled_bound(n, p, q, target, debit):
    """Replay at f=5/6 with an independent parametrization of both tier draws."""
    mu = 12*price.RANK//25
    cap = mu-6000
    margin = mu-4400
    assert mu == 1_723_754
    moment = price.blocks.MOMENT
    scale = D(27*moment.numerator)/(256*moment.denominator)
    tilt = (q/(5*(1-q))).ln()/p
    high = slope = spread = bonus = D(0)
    for k, weight in price.weights(n):
        # With high exposure k+x the low exposure must be k-5x.
        x = min(D(cap-k), D(k)/5, tilt/6)
        assert 0 <= k-5*x <= k+x <= cap
        miss_high = (-p*(k+x)).exp()
        miss_low = (-p*(k-5*x)).exp()
        high += weight*(1-miss_high)
        slope += weight*6*x*p*miss_high
        spread += weight*(miss_low-miss_high)
        bonus += weight*(miss_high-miss_high**4)/3
    assert 0 < slope < spread < high
    base = high-debit-24*p-scale*(spread/(4400**3*margin)+D(1)/(6000**3*cap))

    def certificate(b):
        loss = (1-q)*((1-b)*slope+b*spread)
        assert loss <= slope and bonus*margin >= loss*price.RANK
        return base-mu*loss/margin

    unrestricted = certificate(1)
    half = certificate(D(".50"))
    print("Pooled share, jobs, after-debit bounds at b=1 and .50",
          round(q, 12), n, round(unrestricted, 18), round(half, 18))
    if q == D(".877"):
        assert half > unrestricted > target
    else:
        assert unrestricted < target < half
        crossing = 1-(target-unrestricted)/(2*(half-unrestricted))
        assert abs(certificate(crossing)-target) < D("1e-68")
        left = D(".781605000178434703")
        assert certificate(left) > target > certificate(left+D("1e-18"))
        print("5% largest b at the assumed share", round(crossing, 24))


def pair_counterexample(n, p, b, required):
    """Two pools with the same aggregate rank curve and a given double miss."""
    f, omitted = D(5)/6, D(1)/12
    v = omitted*(1-b)/(1-omitted)
    rare = (omitted-v)/(1-v)
    assert 0 < v < omitted and 0 < rare < 1
    assert abs((1-rare)*v+rare-omitted) < D("1e-70")
    assert abs((1-rare)*v*v+rare-omitted*b) < D("1e-70")
    high = p*(1-v)/f
    low = p*v/(1-f)
    lone = p/(1-f)

    def failure(j):
        return (1-rare)*(1-high)**j*(1-low)**(n-j) + rare*(1-lone)**(n-j)

    # A positive sum of exponentials in j is convex. At this endpoint the
    # last forward difference is negative, so all high first is optimal.
    assert n >= HIGH and failure(HIGH-1) > failure(HIGH) > 1-required
    print("Adverse paired case, jobs, pair limit, best gross", n, b,
          round(1-failure(HIGH), 15))


def calculate():
    small_checks()
    h, target, debit = price.reference()
    required = target+debit
    p = 1-(-h).exp()
    assert abs(p-price.grid.PROBABILITY*price.menu.grid.BITS(price.WINDOWS)) < D("1e-70")
    assert STOCK % 6 == 0 and 12*price.RANK//25 <= STOCK <= price.RANK
    print("Pool, high, low, required before debit", STOCK, HIGH, STOCK-HIGH, required)
    ends = price.tariff()
    cheap, upper = budget(5, ends)
    pool = Pool(HIGH, STOCK-HIGH, D(11)/12, STOCK*p)
    assert abs(pool.q*pool.a/p-D("1.10")) < D("1e-70")
    assert abs((1-pool.q)*pool.b/p-D(".5")) < D("1e-70")
    for n in (cheap, upper):
        assert pool.best(n) == HIGH and pool.score(n) < required
        assert checked_score(pool, n) <= pool.score(n)
        print("Jobs, optimal high, perfect recovery gross", n, HIGH, round(pool.score(n), 15))
    n = minimum(pool, required)
    assert n > cheap and pool.best(n) == HIGH
    print("Years at minimum under both tariffs", *(round(float(v), 6) for v in price.costs(n, ends)))
    pooled_bound(upper, p, pool.q, target, debit)
    pair_counterexample(upper, p, D(".839"), required)
    pair_counterexample(cheap, p, D(".890"), required)

    _, upper = budget(1, ends)
    for q in map(D, (".85", ".86", ".877")):
        pool = Pool(HIGH, STOCK-HIGH, q, STOCK*p)
        j = pool.best(upper)
        assert j < HIGH and pool.hit(upper, j) > pool.hit(upper, HIGH)
        achieved = checked_score(pool, upper)
        top = checked_score(pool, upper, True)
        print("High share, selected high, gross optimal and top first", q, j,
              round(pool.hit(upper, j), 15), round(pool.hit(upper, HIGH), 15))
        print("After recovery and debit", round(achieved-debit, 15), round(top-debit, 15))
        n = minimum(pool, required)
        top_min = minimum(pool, required, True)
        assert n < top_min
        print("Cheapest tariff years even for perfect top-first recovery",
              round(float(price.costs(top_min, ends)[0]), 6))
        if q == D(".877"):
            assert achieved > required > pool.hit(upper, HIGH)
            pooled_bound(upper, p, q, target, debit)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled for the counterexample")
    price.ctx.prec = 192
    with localcontext() as arithmetic:
        arithmetic.prec = 76
        calculate()
