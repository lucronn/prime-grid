"""Whole-bin bound for 27 dyadic parity answers. No production powers."""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, exp, log, prod

from quadratic_line_radius_strip_singular_grid_cmcapacity import (
    ACTIVE, H, PLANS, UPPER, shapes,
)

FIB = (2, 3, 5, 8, 13, 21, 34, 55, 89, 144)
ORDER = 20
GAP = 4
LIMIT = 503
P32 = F(938, 10000)


def pair(a, b):
    return tuple(sorted((a, b)))


@cache
def trees(n):
    if n == 1:
        return {()}
    return {pair(a, b) for i in range(1, n//2+1)
            for a in trees(i) for b in trees(n-i)}


@cache
def splits(tree):
    """Each clade with its complement, suppressing unary nodes."""
    if not tree:
        return set()
    cuts = {tree, tree[::-1]}
    for left, right in (tree, tree[::-1]):
        for x, y in splits(left):
            cuts.add((x, pair(y, right)))
    return cuts


@cache
def cost(tree):
    return 0 if not tree else 1+min(max(cost(a), cost(b)) for a, b in splits(tree))


def tree_controls():
    worst = [max(map(cost, trees(n))) for n in range(1, 14)]
    for q, threshold in enumerate(FIB[:5]):
        assert max(worst[:threshold-1]) <= q < worst[threshold-1]
    print("Trees, depths", sum(len(trees(n)) for n in range(1, 14)), worst)


def local_masks(slots, p, jump):
    return [sum(1 << k for k, x in enumerate(slots) if (x-u) % p not in (0, jump))
            for u in range(p)]


def local_roots(gap, limit):
    delta = 1 << (2*gap+7)
    return [(p, next(x for x in range(p) if (x*x-delta) % p == 0))
            for p in ACTIVE if p <= limit]


def small_controls():
    differences = checks = 0
    for gap in (2, 3, 4):
        raw = tuple(range(14))
        masks = [local_masks(raw, p, j) for p, j in local_roots(gap, 31)]
        last = masks[-1]
        d = len(raw)-min(mask.bit_count() for mask in last)
        for x, y, z in product(*masks[:3]):
            alive = x & y & z
            n = alive.bit_count()
            hist = Counter((alive & a).bit_count() for a in last)
            assert sum((n-r)*count for r, count in hist.items()) == 2*n
            for s in (2, 4):
                actual = sum(count*comb(r, s) for r, count in hist.items())
                upper = (31*d-2*n)*comb(n, s)+2*n*comb(max(0, n-d), s)
                assert actual*d <= upper
                checks += 1
                differences += actual*31**(s-1) != comb(n, s)*29**s
    print("Convex controls and differences from iid", checks, differences)
    assert differences


def selberg_controls():
    """Enumerate the exact quadratic form and finite majorant on toy wheels."""
    checks = 0
    for gap in (2, 3, 4):
        slots = (0, 1, 3)
        forbidden = {p: {u for i in slots for u in (i % p, (i-jump) % p)}
                     for p, jump in local_roots(gap, 23)}
        weights = {p: F(len(a), p-len(a)) for p, a in forbidden.items()}
        subs = [frozenset(p for p, take in zip(forbidden, mask) if take)
                for mask in product((0, 1), repeat=len(forbidden))]
        ratios = {d: prod(weights[p] for p in d) for d in subs}
        for level in (17, 50, 150, 400):
            support = [d for d in subs if prod(d) <= level]
            total = sum(ratios[d] for d in support)
            lambdas = {d: (-1)**len(d)*prod(1+weights[p] for p in d)
                       *sum(ratios[e] for e in subs if not (d & e) and prod(d | e) <= level)
                       /total for d in support}
            assert lambdas[frozenset()] == 1 and max(map(abs, lambdas.values())) == 1
            ratios_sum = sum(ratios.values())
            assert total/ratios_sum == sum(prod(F(len(a), p) if p in d else 1-F(len(a), p)
                                                 for p, a in forbidden.items()) for d in support)
            form = sum(x*y*prod(F(len(forbidden[p]), p) for p in (d | e))
                       for d, x in lambdas.items() for e, y in lambdas.items())
            assert form == 1/total
            for u in range(79, 396):
                hits = {p for p in forbidden if u % p in forbidden[p]}
                square = sum(w for d, w in lambdas.items() if d <= hits)**2
                assert square >= int(not hits)
                checks += 1
    print("Selberg square controls", checks)


def finite_bound():
    upper = sum((2*(p**4).bit_length()*(1 << 40)+4*p-1)//(4*p) for p in ACTIVE)
    assert 10*upper < 127*(1 << 40)
    assert 12.7+16+12*2.072/(256*log(2)) < 29
    assert .115274*26/32*exp(12*2.072/(8192*26*log(2))) < P32
    assert -2037+2*870+2*ORDER*2.77/log(2) < -137
    mean = 29*ORDER
    return 1+F(32*mean, (870-mean)**2)


@cache
def complete(slots):
    """Bound the complete-wheel factorial moment with exact integers."""
    return wheel_moment(slots, GAP, ORDER, LIMIT)*P32**ORDER


@cache
def wheel_moment(slots, gap, order, limit):
    """Upper bound divided by the single-position density to this order."""
    primes = local_roots(gap, limit)
    masks = [local_masks(slots, p, j) for p, j in primes[:4]]
    hist = Counter((a & b & c & d).bit_count() for a, b, c, d in product(*masks))
    f = [comb(n, order) for n in range(max(hist)+1)]
    denominator = sum(hist.values())
    for p, jump in primes[4:][::-1]:
        hits = Counter(i % p for x in slots for i in (x, x-jump))
        d = max(hits.values())
        assert d <= order and 2*max(hist) <= p*d
        assert all(f[i]+f[i+2] >= 2*f[i+1] for i in range(len(f)-2))
        f = [0]*order+[(p*d-2*n)*f[n]+2*n*f[n-d] for n in range(order, len(f))]
        denominator *= p*d
    avg = F(sum(num*f[n] for n, num in hist.items()), denominator)
    density = prod(F(p-2, p) for p, _ in primes)
    delta = 1 << (2*gap+7)
    assert (slots[-1]-slots[0])**2 < delta < limit**2
    edge = 1+F(1, limit-2*order)
    return avg*edge**comb(order, 2)/density**order


def plan():
    ratio = finite_bound()
    print("Selberg multiplier", float(ratio))
    fixed = scaled = -.002
    loss = 0.
    weight = 1.
    lags = PLANS[1]
    for i, lag in enumerate(lags):
        roots = min(i+1, len(lags)-1)
        gap = -1 if i < 2 else GAP
        bins = shapes(lag, lag-gap)
        n = sum(len(row)*num for row, num in bins.items())
        p = .95*3.6999*n/(H*log(2))-1.05*UPPER**2*(n*n+3*n/.0665848**2)*(1+3e-12)
        if i < 2:
            assert max(map(len, bins)) <= 4 and roots+lag-gap+2 <= 27
            charge = F(0)
        else:
            assert roots+lag-gap+6 == 27
            wheel = sum(num*complete(row) for row, num in bins.items())/comb(FIB[6], ORDER)
            rounding = sum(num*comb(len(row), ORDER) for row, num in bins.items())
            rounding = F(rounding, comb(FIB[6], ORDER) << 137)
            assert rounding < F(1, 1 << 70)
            charge = wheel*ratio+rounding
            print("Lag, shapes, max, wheel, actual upper", lag, len(bins), max(map(len, bins)),
                  float(wheel), float(charge))
        fixed += weight*(p-.04)
        scaled += weight*(p-.04*n/21090281)
        loss += weight*float(charge)
        weight *= 1-p
    print("Before, loss, net", fixed, scaled, loss, fixed-loss, scaled-loss)
    assert fixed-loss > .50 and scaled-loss > .50


def independent():
    """TF45 diagnostic for 26 answers, using exact shape frequencies."""
    p = .0666197
    for gap in range(2, 8):
        cut = FIB[gap+1]
        bins = shapes(22, 22-gap)
        diagnostic = 0.
        for row, num in bins.items():
            n = len(row)
            mass = comb(n, cut)*p**cut*(1-p)**(n-cut)
            tail = mass
            for k in range(cut, n):
                mass *= (n-k)*p/((k+1)*(1-p))
                tail += mass
            diagnostic += num*tail
        print("26-call iid diagnostic, gap, failure threshold, expected overflow bins",
              gap, cut, diagnostic)


if __name__ == "__main__":
    tree_controls()
    small_controls()
    selberg_controls()
    plan()
    independent()
