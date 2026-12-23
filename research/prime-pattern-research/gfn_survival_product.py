"""Bound the doubled GFN sieve product and dependence under the fixed unit model."""

from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_CEILING, ROUND_FLOOR, localcontext
from hashlib import sha256
from itertools import combinations, product
from math import gcd, prod
from random import Random

import gmpy2 as mp
import numpy as np
from flint import fmpz

import gfn_cost_order as aggregate
import gfn_doubled_order as grid
import gfn_valuation_order as order
from gfn_bases import FLOOR, YEAR
from gfn_joint_quota import Terms
from structure import primes_through, progression_primes


SCALE = 10**18
START = 1 << 16
RISK = D("1e-10")
DRAWS = 131072


def ceil_div(num, den):
    return -(-num//den)


def totient(n):
    return sum(gcd(a, n) == 1 for a in range(1, n+1))


def quotient_controls():
    pairs = [((1, 0), (1, d)) for d in (1, 2, 3, 4, 6, 13)]
    pairs += [((1, 10), (3, 2)), ((5, 3), (1, 4)), ((0, 1), (2, 1))]
    tested = incompatible = 0
    for (a, b), (c, d) in pairs:
        for h in range(2, 25, 2):
            counts = Counter(((a*x+b*y) % h, (c*x+d*y) % h)
                             for x, y in product(range(h), repeat=2))
            index = gcd(a*d-b*c, h)
            for shift in product(range(h), repeat=2):
                matches = counts[shift]
                assert matches in (0, index)
                assert h*h-2*h+matches <= (h-1)**2+index-1
                incompatible += matches == 0
                tested += 1
            assert len(counts)*index == h*h
    assert incompatible > 0
    print("Translated targets, incompatible", tested, incompatible)


def vectors(primes, limit, row=()):
    if not primes:
        if gcd(*row) == 1:
            yield row
        return
    power = primes[0]
    degree = 1
    while power <= limit:
        yield from vectors(primes[1:], limit//power, row+(degree,))
        power *= primes[0]
        degree += 1


def large_row(weights):
    # For gcd >= 14 the supports coincide. Dominate each by the first primes >= 5.
    primes = primes_through(31)[2:]
    assert prod(primes[:-1]) <= grid.HIGH < prod(primes)
    census = []
    best = (0, (), 0)
    for size in range(2, len(primes)):
        rows = list(vectors(primes[:size], grid.HIGH))
        census.append(len(rows))
        bounds = [0]*len(rows)
        degrees = [0]*len(rows)
        for i, j in combinations(range(len(rows)), 2):
            v, w = rows[i], rows[j]
            g = 0
            for k in range(1, size):
                for h in range(k):
                    g = gcd(g, v[k]*w[h]-v[h]*w[k])
                if 0 < g < 14:
                    break
            if g >= 14:
                bounds[i] += weights[g]
                bounds[j] += weights[g]
                degrees[i] += 1
                degrees[j] += 1
        best = max(best, max(zip(bounds, rows, degrees, strict=True)))
    print("Support census and worst row", census, best)
    assert census == [47, 140, 200, 165, 74, 17, 1]
    return best[0]


def covariance(known, multiplier=2):
    assert (5**13 <= grid.HIGH < 5**14 and 5 << 29 <= grid.HIGH < 5 << 30
            and grid.HIGH < 2*grid.LOW)
    # The quotient size is 2k for random units, k for prescribed signs.
    assert multiplier in (1, 2)
    sums = [0]*170
    for d in range(2, 170):
        stride = d//gcd(multiplier, d)
        step = multiplier*stride
        first = step*ceil_div(START, stride)-1
        bound = sum(ceil_div(SCALE, (multiplier*k-1)**2) for k in known if k % stride == 0)
        bound += ceil_div(SCALE, first**2)+ceil_div(SCALE, step*first)
        weighted = totient(d)*bound
        for g in range(d, 170, d):
            sums[g] += weighted
    assert max(sums) < SCALE
    weights = [ceil_div(SCALE*z, SCALE-z) for z in sums]
    small = 0
    sizes = []
    for g in range(2, 14):
        def root(value):
            return int(mp.iroot(value, g)[0])

        diameter = sum((root(grid.HIGH//(5 << a))-root(grid.LOW//(5 << a))+5)//3
                       for a in range(30))
        limit = root(grid.HIGH//5)
        coprime = (limit+5)//6+(limit+1)//6
        neighbors = totient(g)*min(diameter, coprime)-1
        sizes.append(neighbors)
        small += neighbors*weights[g]
    large = large_row(weights)
    print("Small degrees, row contributions, total", sizes, small, large, small+large)
    if multiplier == 2:
        assert small == 151511212473561244 and large == 8404202503470887
    return D(small+large)/SCALE


def interval(hits, draws=DRAWS):
    """Outward binary KL inversion, once per tail on the fixed grid."""
    mean = D(hits)/draws
    limit = -(RISK/2).ln()+D("1e-30")

    def excluded(i):
        q = D(i)/1_000_000
        divergence = mean*(mean/q).ln()+(1-mean)*((1-mean)/(1-q)).ln()
        return draws*divergence > limit

    def endpoint(outside, inside):
        assert excluded(outside) and not excluded(inside)
        while abs(outside-inside) > 1:
            mid = (outside+inside)//2
            if excluded(mid):
                outside = mid
            else:
                inside = mid
        return D(outside)/1_000_000

    center = round(mean*1_000_000)
    return endpoint(1, center), endpoint(999999, center)


def tail_sample():
    rng = Random(20261221478)
    digest = sha256()
    kept = euler = hits = 0
    for _ in range(DRAWS):
        base = 1 << rng.randrange(16, 55)
        k = rng.randrange(base, 2*base)
        if rng.randrange(k) >= base:
            continue
        kept += 1
        q = (k << 24)+1
        if mp.powmod(2, (q-1)//2, q) != 1:
            continue
        euler += 1
        if fmpz(q).is_prime():
            digest.update(k.to_bytes(8, "little"))
            hits += 1
    bounds = interval(hits)
    print("Proposed, kept, Euler, prime, digest", DRAWS, kept, euler, hits, digest.hexdigest())
    print("Event limits", *bounds)
    return bounds


def survival(known, lower, upper):
    # x + x^2/2 <= -log(1-x) <= x + x^2/(2(1-x)).
    lower_log = sum(SCALE//(2*k)+SCALE//(8*k*k) for k in known)
    upper_log = sum(ceil_div(SCALE, 2*k)+ceil_div(SCALE, 4*k*(2*k-1)) for k in known)
    direct = prod(1-D(1)/(2*k) for k in known)
    assert (-D(upper_log)/SCALE).exp() < direct < (-D(lower_log)/SCALE).exp()
    heavy = D(upper_log)/SCALE+39*upper*START/(2*START-1)
    light = D(lower_log)/SCALE+39*lower/2
    lo = (-heavy).exp()-D("1e-30")
    hi = (-light).exp()+D("1e-30")
    print("Through 40 bits, log enclosures", round(direct, 14), lower_log, upper_log)
    print("Through 79 bits, survival enclosure", round(lo, 13), round(hi, 13))
    print("Implied relative 32-bit rates", round(lo*79/32, 10), round(hi*79/32, 10))
    return lo, hi


def quote(menu, law, risk, retry, fixed, seed):
    def offer(n):
        budget, extra, _ = menu.charge(n, law)
        return order.score(n, law, extra)-risk, budget, extra

    low, high = seed-1024, seed+1024
    while high-low > 1:
        middle = (low+high)//2
        if offer(middle)[0] >= FLOOR:
            high = middle
        else:
            low = middle
    previous = offer(low)[0]
    actual, budget, extra = offer(high)
    assert previous < FLOOR <= actual
    cap = aggregate.check_pressure(high)
    other = retry*cap+fixed+order.ORDER_FEE
    years = (budget+other)/YEAR+aggregate.SCREEN
    print("Jobs, previous, score, extra slots, budget, years", high, round(previous, 13),
          round(actual, 13), round(extra, 7), round(budget, 4), round(years, 8))
    return years


def price_inputs():
    with redirect_stdout(None):
        initial, retry, fixed, _, _, gap, _ = grid.prices()
        mixed, _ = grid.two_term_rates()
        values, primes = order.inventory()
    powers = np.bitwise_count((values & -values)-1)
    bins, discount = order.price_bins(values, powers, mixed, gap*grid.L)
    menu = order.menu(initial-discount, D(order.STEP), bins)
    return values, primes, bins, menu, retry, fixed


def pricing(alpha, variance, menu, retry, fixed):
    for law, seed, expected in ((Terms(), 1661000, "110242.02"),
                                (order.pool.STRESS, 1678048, "111366.78")):
        baseline = quote(menu, law, 0, retry, fixed, seed)
        assert round(baseline, 2) == D(expected)
        revised = Terms(supply=alpha*79/32, spread=variance, rate=law.rate)
        current = quote(menu, revised, RISK, retry, fixed, seed)
        print("Saving, %, speedup", round(baseline-current, 8),
              round(100*(1-current/baseline), 8), round(baseline/current, 9))


def run():
    quotient_controls()
    primes = progression_primes(2*grid.L, 1 << 40)
    known = [q >> 24 for q in primes if q >= 1 << 32]
    assert len(known) == 4858 and min(known) >= 256 and max(known) < START
    row = covariance(known)
    lower, upper = tail_sample()
    lo, _ = survival(known, lower, upper)
    alpha = lo.quantize(D(".0001"), rounding=ROUND_FLOOR)
    variance = (1-(1-row)*alpha).quantize(D(".001"), rounding=ROUND_CEILING)
    print("Floor, mean count, variance coefficient", alpha, alpha*grid.LIVE, variance)
    if upper > D(".0405") or alpha*79 < D(".90")*32 or row > D(".16"):
        print("Predeclared gate failed")
        return
    _, _, _, menu, retry, fixed = price_inputs()
    pricing(alpha, variance, menu, retry, fixed)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    with localcontext() as context:
        context.prec = 55
        run()
