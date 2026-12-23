"""Comparison tournaments for the deep maximum-score selector."""

from collections import Counter
from fractions import Fraction as Fr
from functools import lru_cache
from itertools import combinations, product
from math import ceil, comb, factorial, pi, sqrt

import numpy as np
from flint import arb, ctx, fmpz_poly

from prime_norm_half_lottery_priority import (
    SLOTS, certify, dense_census, evaluate, interval, proposal, spectral_mass, unit_prices,
)
from prime_norm_half_lottery_weights import gates


SLOPE = Fr(9539, 1000)
MULTIPLIER = Fr(11, 4)
COEFFICIENTS = (
    673735, -11952453, 45987842, 109193310,
    -415297988, -93292640, 938966282, -574278088,
)


def translate(poly, shift, scale):
    """Coefficients after x = shift + scale*t."""
    return [sum(c*comb(j, k)*shift**(j-k) for j, c in enumerate(poly) if j >= k)
            * scale**k for k in range(len(poly))]


def bernstein(poly, left, right):
    shifted = translate(poly, left, right-left)
    n = len(poly)-1
    return [sum(shifted[j]*Fr(comb(k, j), comb(n, j)) for j in range(k+1))
            for k in range(n+1)]


def minimum(poly, left, right, splits):
    delta = (right-left)/splits
    return min(min(bernstein(poly, left+i*delta, left+(i+1)*delta))
               for i in range(splits))


def polynomial_certificate():
    poly = translate([Fr(c, 10**9) for c in COEFFICIENTS], -1, 2)
    assert sum(abs(c)*2**j for j, c in enumerate(COEFFICIENTS)) < 256*10**9
    ramp = poly.copy()
    ramp[0] -= 1
    ramp[1] += SLOPE
    repair = max(0, -minimum(poly, Fr(0), Fr(1), 256),
                 -minimum(ramp, Fr(0), Fr(1), 256))
    pivot = Fr(89, 400)
    knots = [(pivot, evaluate(poly, pivot))]
    knots.extend((Fr(x, 400), Fr(y, 10**6)) for x, y in (
        (90, 4744), (223, 2364), (349, 685), (400, 5565)))
    derivative = [k*c for k, c in enumerate(poly) if k]
    second = [k*c for k, c in enumerate(derivative) if k]
    assert minimum(second, Fr(0), pivot, 4) > 0
    previous = evaluate(derivative, pivot)
    assert previous < 0
    integral = sum(c*pivot**(k+1)/(k+1) for k, c in enumerate(poly))
    gap = Fr(0)
    for (x, y), (u, v) in zip(knots, knots[1:]):
        slope = (v-y)/(u-x)
        assert previous <= slope
        previous = slope
        line_diff = [-c for c in poly]
        line_diff[0] += y-slope*x
        line_diff[1] += slope
        gap = max(gap, -minimum(line_diff, x, u, 64))
        integral += (u-x)*(y+v)/2
    # A constant shift of both functions for the lower bound, then of the
    # convex majorant alone for the gap, preserves its downward variation.
    down = poly[0]-min(y for x, y in knots)
    integral += repair+gap
    poly[0] += repair
    print("repair, gap, integral, down", *(float(v) for v in (repair, gap, integral, down)))
    assert integral < Fr(".069") and down < Fr("1.142")
    return poly, integral, down


def high_bins():
    # Bound the first sine lobe Si(pi)/pi by the integrated alternating series.
    upper = sum((-1)**k*arb.pi()**(2*k)/((2*k+1)*factorial(2*k+1))
                for k in range(7))
    assert upper < arb(".59")
    den = 2**60
    values = [0]*201
    values[54] = (59*den+99)//100
    for j in range(55, 201):
        u = arb(j-1)/200
        f = (1-u)*u.cos_pi()/u.sin_pi()+1/arb.pi()
        values[j] = int((f*den/200).ceil().unique_fmpz())
        assert f > 0 and 200*arb(values[j])/den >= f
    masses = fmpz_poly(values)
    power = fmpz_poly([1])
    tail = Fr(0)
    for k, coefficient in enumerate(COEFFICIENTS[1:], 1):
        power *= masses
        above = sum(int(x) for x in power.coeffs()[751:])
        tail += Fr(abs(coefficient)*2**k*above, 10**9*den**k)
    assert 54*15 >= 200*4 and 750*4 == 200*15
    print("omitted per law", float(tail), "low bin", upper)
    return tail


def negative_bounds(left, right):
    # Upper bounds on K(t), p(-t) throughout [left,right], left>0.
    a = interval(left)
    width = interval(right-left)
    top = min(arb(1), abs(a.sin_pi())+arb.pi()*width)
    kernel = min(arb(1), (top/(arb.pi()*a))**2)
    # The bracket r/K decreases. Bound its value at a by a finite sum
    # followed by the same trapezoid bound used for the original sign gates.
    y = a+5
    remaining = 1/y+1/(2*y**2)+1/(6*y**3)
    bracket = a*a*(sum(1/(a+j)**2 for j in range(5))+remaining)-a-arb(".5")
    return kernel, min(arb(".5"), kernel*bracket)


def wrap_price(left, right, terms):
    k = MULTIPLIER
    price = arb(".5")
    for j in range(1, terms+1):
        a, r = negative_bounds(j*left, j*right)
        b, s = negative_bounds(j*k*left, j*k*right)
        price += r+s-2*r*s+a*b/2
    x = interval(left)
    price += (1+interval(k)**-3)/(12*arb.pi()**2*x**3*terms**2)
    price += 1/(6*arb.pi()**4*interval(k)**2*x**4*terms**3)
    return price*min(interval(right), 1/arb.pi())


def wrap_certificate():
    limit = arb(".2476")
    intervals = [(Fr(4, 15), Fr(1))]
    stats = Counter()
    while intervals:
        left, right = intervals.pop()
        upper = wrap_price(left, right, 18)
        if upper < limit:
            stats["certified"] += 1
            continue
        assert right-left > Fr(1, 10**6), (left, right, upper)
        middle = (left+right)/2
        intervals.extend(((left, middle), (middle, right)))
        stats["split"] += 1
    # L>=1, use sums j^-3 < 3/2 and j^-4 < 4/3.
    k = interval(MULTIPLIER)
    high = arb(".5")+(1+k**-3)/(4*arb.pi()**2)+2/(3*arb.pi()**4*k**2)
    assert high/arb.pi() < limit
    print("wrap intervals", dict(stats), "large spacing", high/arb.pi())
    return limit


def correction_charge(scale, wrap):
    root = (2*arb.pi()).sqrt()
    assert 1-Fr(".06")**2/6 == Fr(".9994")
    exponent = (scale*arb(".06").sin())**2/2
    assert exponent > 1
    tail = (-exponent).exp()
    bound = wrap*(root/(scale*arb(".9994"))+arb.pi()*tail)
    assert scale*bound/root < arb(".248")
    return bound


@lru_cache(maxsize=None)
def edge(x):
    p, _, shifted = gates(x)
    q = gates(MULTIPLIER*x)[0]
    a = float(interval(x).sinc_pi()**2)
    b = float(interval(MULTIPLIER*x).sinc_pi()**2)
    correction = p*(1-q)+a*b/4
    assert correction >= -1e-12 and (x > 0 or correction >= p-1e-12)
    return p, shifted, correction


def rank_controls(poly, integral, down):
    stats = Counter()
    values = list(map(float, poly))
    for size in range(2, 6):
        pairs = list(combinations(range(size), 2))
        ceiling = float(size*integral+down)
        for orientation in product((0, 1), repeat=len(pairs)):
            losses = [0]*size
            for bit, pair in zip(orientation, pairs):
                losses[pair[bit]] += 1
            assert sum(evaluate(values, t/size) for t in losses) <= ceiling+1e-9
            stats["binary tournaments"] += 1
            stats["no unbeaten vertex"] += min(losses) > 0
        for scores in product(range(3), repeat=size):
            for width in (1, 8, 10000):
                # The smaller index wins exact ties.
                order = sorted(range(size), key=lambda i: (-scores[i], i))
                losses = [0.]*size
                shifted = [0.]*size
                correction = [0.]*size
                missing = 0.
                incident = [0.]*size
                for i, j in pairs:
                    x = Fr(2*(scores[j]-scores[i])-1, width)
                    for a, z in ((i, x), (j, -x)):
                        p, h, ell = edge(z)
                        losses[a] += p
                        shifted[a] += h
                        correction[a] += ell
                    gap = max(0., 1-edge(x)[1]-edge(-x)[1])
                    incident[i] += gap
                    incident[j] += gap
                    missing += gap
                for k in range(1, size+1):
                    assert sum(sorted(losses)[:k]) >= comb(k, 2)-1e-10
                leading = [i for i, y in enumerate(shifted) if y <= size*.006]
                count = len(leading)
                assert comb(count, 2) <= count*size*.006+missing+1e-11
                assert count-1 <= 2*size*.006+max(incident)+1e-11
                raw = [evaluate(values, t/size) for t in losses]
                assert sum(raw) <= ceiling+1e-9
                for i in range(size):
                    charge = raw[i]+float(SLOPE)*correction[i]/size
                    assert charge+1e-10 >= int(i == order[0])
                stats["uncorrected misses"] += raw[order[0]] < 1-1e-9
                stats["all shifted losses small"] += count == size
                stats["score panels"] += 1
    assert stats["uncorrected misses"] and stats["all shifted losses small"]
    print("rank checks", dict(stats))


def clusters():
    # The leading group rotates. A fixed pair is rarely in it, but a pair
    # picked after finding that group is always ambiguous at both scales.
    stats = Counter()
    for leaders in combinations(range(8), 4):
        scores = [Fr(1, 10000)*(8-i) if i in leaders else Fr(-5*(i+1)) for i in range(8)]
        ambiguous = []
        for multiplier in (1, 2):
            near = set()
            for i, j in combinations(range(8), 2):
                x = multiplier*(scores[i]-scores[j])
                if edge(x)[1]+edge(-x)[1] < .01:
                    near.add((i, j))
            assert near == set(combinations(leaders, 2))
            ambiguous.append(near)
        stats["fixed pair"] += (0, 1) in ambiguous[0]
        stats["fixed both"] += (0, 1) in ambiguous[0] & ambiguous[1]
        stats["selected both"] += tuple(leaders[:2]) in ambiguous[0] & ambiguous[1]
        stats["placements"] += 1
    assert stats["fixed both"]*stats["placements"] > stats["fixed pair"]**2
    assert stats["selected both"] == stats["placements"]
    # Disjoint small gaps and a strictly ordered chain.
    for paired in (False, True):
        scores = [Fr(i//2)+Fr(i%2, 10000) if paired else Fr(i) for i in range(8)]
        near = [abs(scores[i]-scores[j]) < Fr(".01") for i, j in combinations(range(8), 2)]
        assert sum(near) == 4*int(paired)
    print("leading clusters", dict(stats))


def frequency_controls():
    stats = Counter()
    for size in range(2, 8):
        # Each row is one coordinate's signed jump angles on a common support.
        for pattern in ("aligned", "disjoint", "mixed", "exact"):
            if pattern == "aligned":
                angles = np.tile([.9, .2, 2., 0.], (size, 1))
            elif pattern == "disjoint":
                angles = np.eye(size)*1.4
            elif pattern == "mixed":
                angles = np.array([[(i+1)*(j-2)/5 for j in range(5)] for i in range(size)])
            else:
                angles = np.tile([2., 0., 0., 0.], (size, 1))
            weights = np.minimum(1., angles**2).sum(axis=1)
            for signs in product((-1, 1), repeat=size):
                step = min(.73/(size-1), (3.75-.27*size)/comb(size, 2))
                bins = .27+np.arange(size)*step
                assert min(bins) >= 4/15 and sum(bins) <= 3.75+1e-12
                frequencies = np.array(signs)*bins
                if pattern == "exact":
                    frequencies *= 15
                var = np.sum(np.sin(frequencies @ angles)**2)
                assert var <= max(weights)*3.75**2+1e-10
                stats["phase vectors"] += 1
    assert abs(np.sin(5*pi/10)) > .1
    # The capped joint test admits a product of seven bins that a separate
    # all-frequency price of one on each factor would discard.
    assert 7*.5 < 3.75 < 7
    print("signed cap controls", dict(stats))


def fit_controls():
    # Numerical design comparisons. A weighted square for the second
    # derivative makes the integrated polynomial convex by construction.
    q = .0052
    powers = min((1/(d+1)+q*d, d) for d in range(1, 13))
    squares = []
    convex = []
    for n in range(1, 7):
        mean = Fr(n*(n+2), 2)
        slope = 2*float(mean)
        moment = sum((2*i+1)*Fr(i*(i+1)-mean)**2 for i in range(n+1))/(n+1)**2
        assert moment == mean**2/3
        best = max(0., slope-q*slope**2*(n+1)**2/6)
        area = (1+3*(1-best/slope)**2)/(n+1)**2
        squares.append((area+q*best, n))
        i, j = np.indices((n, n))
        denom = 1/(i+j+2)
        cost = .5/(i+j+3)+q/(i+j+1)
        inv = np.linalg.inv(np.linalg.cholesky(denom))
        convex.append((float(np.linalg.eigvalsh(inv @ cost @ inv.T)[0]), 2*n))
    print("design controls", powers, min(squares), min(convex))


def ordered_control():
    # The joint cap also works when c=5/2, without changing the standalone
    # correction of the earlier ordered estimate.
    budget, scale = 450, 68
    low = ceil(200*scale/(2.5**2*budget))
    improved = spectral_mass(5, low, scale, budget)
    earlier = spectral_mass(5, 80, scale, budget)
    assert improved < earlier
    print("ordered comparison", low, improved, earlier)


def correction_controls():
    # Numerical integration and atom checks only. wrap_certificate() above
    # supplies the continuous, infinite-tail bound for the final calculation.
    def soft_tail(x):
        y = np.abs(x)
        stop = y+17
        reciprocal = 1/stop
        series = reciprocal+reciprocal**2/2+reciprocal**3/6-reciprocal**5/30
        series += reciprocal**7/42-reciprocal**9/30
        series += sum(1/(y+j)**2 for j in range(1, 17))
        return np.sinc(y)**2*(.5-y+y**2*series)

    def correction(x, k):
        p, q = soft_tail(x), soft_tail(k*x)
        a = np.sinc(x)**2
        b = np.sinc(k*x)**2
        middle = .5*(p+q)-p*q
        return middle+b/4, middle+a*b/4

    grid = np.linspace(0., 32., 4097)
    for k in range(1, 7):
        older, improved = correction(grid, k)
        assert np.all(improved <= older+1e-14)
        print("truncated areas", k, 2*np.trapezoid(older, grid), 2*np.trapezoid(improved, grid))
    for j in range(129):
        x = Fr(j, 17)
        actual = (edge(x)[2]+edge(-x)[2])/2
        test = correction(float(x), float(MULTIPLIER))[1]
        assert abs(actual-test) < 1e-10
    maximum = 0.
    for angle in (.5, 1., pi/2, pi, 1.5*pi, 9*pi):
        n = int((120/min(1, angle))**2)
        radius = 6*ceil(sqrt(n))
        offsets = np.arange(-radius, radius+1)
        ratios = (n//2-np.arange(radius))/(n//2+np.arange(1, radius+1))
        positive = np.cumprod(ratios)
        mass = np.r_[positive[::-1], 1., positive]
        mass /= mass.sum()
        for phase in (0., .125, .5):
            z = offsets*angle/pi+phase
            value = mass @ correction(z, float(MULTIPLIER))[1]
            maximum = max(maximum, value)
    assert maximum < .248*sqrt(2*pi)/120
    print("lattice correction, 18 examples", maximum)


def prices(initial, integral, down, tail, wrap):
    models = (("original", 8388634, Fr("2.138976"), False),
              ("explicit", initial, Fr("1.664295"), True),
              ("general", 33000000, Fr("2.3"), False))
    for scale in (120, 128):
        budget = scale*15//4
        q = correction_charge(scale, wrap)
        extra = interval(SLOPE)*q+2*interval(tail)
        for model in models:
            selected = proposal(model, 3, 1024, budget, integral, down, Fr(0))
            result = certify(model, selected, integral, down, Fr(0), extra)
            print(model[0], scale, selected[1:], "pair, A, mean, cap, slack", result)
            if model[0] != "general":
                assert result[0] < arb(".5")
            else:
                # Hold transfer costs fixed, solve for the least sufficient
                # integer sieve level, then invert the arithmetic constraint.
                _, _, m, _, level, degree, _, _, cutoff = selected
                needed = result[2]*level/(1-1/arb(2).sqrt())
                first = int(needed.ceil().unique_fmpz())
                order = 2*degree+m+cutoff
                capacity = 166096762-100000-2*first
                mean = result[2]*level/first
                assert 1-(1-mean)**2+arb(2)**-100 < arb(".5")
                assert result[3]*level/first < 1
                print("general information condition", order, first, capacity,
                      capacity-64*order, (capacity-33000000)/order)


def main():
    ctx.prec = 96
    poly, integral, down = polynomial_certificate()
    fit_controls()
    rank_controls(poly, integral, down)
    clusters()
    frequency_controls()
    correction_controls()
    ordered_control()
    tail = high_bins()
    wrap = wrap_certificate()
    unit_prices()
    initial = dense_census()
    prices(initial, integral, down, tail, wrap)


if __name__ == "__main__":
    main()
