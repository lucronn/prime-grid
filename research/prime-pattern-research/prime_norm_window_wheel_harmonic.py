"""Enclose the two signed-norm harmonics before inverting the modular rows."""

from collections import Counter
from dataclasses import replace
from decimal import Decimal as D
from itertools import product
from math import isqrt, prod
from random import Random
from time import process_time_ns

from flint import fmpz_mat

from prime_norm_window_wheel_bandpilot import coefficients, norm
from prime_norm_window_wheel_emptybox import Input, origin
from prime_norm_window_wheel_moments8 import compute, first, moments
from prime_norm_window_wheel_rowinverse import inverse_reader
from prime_norm_window_wheel_slopebatch import price
from prime_norm_window_wheel_slopepilot import plant


TOP, UNIT = 1070313, 1000000
RANKS = 491714
GROUPS = 20


def angular_range(poly, denominator, ranks, centered=True):
    """Exact integer endpoints for the first and second harmonics plus trace."""
    constant, x, y, c, d, trace, rank = poly
    linear = 2*x*x+y*y
    harmonic = 2*c*c+d*d
    center = c*(2*x*x-y*y)+2*d*x*y if centered else 0
    # Radius multiplied by 6*UNIT. A pure second harmonic has known extrema.
    square = 24*TOP*UNIT*linear+32*TOP*TOP*harmonic
    if not linear:
        square = 18*TOP*TOP*harmonic
    scale = max(1, linear)
    radius = isqrt(square*scale**2)
    middle = 6*UNIT*scale*constant+2*TOP*center
    delta = 6*UNIT*scale*rank*(ranks-1)
    lo = middle+6*scale*min(UNIT*trace, TOP*trace)+min(0, delta)
    hi = middle+6*scale*max(UNIT*trace, TOP*trace)+max(0, delta)
    div = 6*UNIT*scale*denominator
    return -((radius-lo)//div), (hi+radius)//div


def affine_row(triple, scale):
    return tuple(4*scale*x for x in triple)+(0, 0, 0, 0)


def quadratic_row(left, right):
    f, x, y = left
    g, u, v = right
    return (4*f*g, 4*(f*u+g*x), 4*(f*v+g*y), 2*x*u-y*v,
            2*(x*v+y*u), 2*x*u+y*v, 0)


def pullback(u, t0, geometry):
    """Expand X,Y and their products in a,b,a²−2b²,2ab,a²+2b²."""
    ox, oz, p, q, s, t = geometry
    a0, b0 = 12*ox+3, 18*oz-2
    scale = 36*u*u
    left = (-3*t*a0+2*s*b0, 3*t*t0, -2*s*t0)
    right = (3*q*a0-2*p*b0, -3*q*t0, 2*p*t0)
    denominator = 4*scale**2
    return denominator, (affine_row(left, scale), affine_row(right, scale),
                         quadratic_row(left, left), quadratic_row(left, right),
                         quadratic_row(right, right), (0,)*6+(denominator,))


def metric_weights(ranks):
    ratio = ((TOP, UNIT), (TOP, 2*UNIT), (4*TOP**2, 3*UNIT**2),
             (2*TOP**2, 3*UNIT**2), (3*(TOP-UNIT)**2, 4*UNIT**2),
             (3*ranks*ranks, 4))
    return [isqrt((a << 80)//b) for a, b in ratio]


class HarmonicFrame:
    def __init__(self, data, geometry, bounds, require_bound):
        v = data.u*data.r
        t0 = 4*v*isqrt(v//2)
        assert t0*t0 == 8*v**3
        self.den, self.expansion = pullback(data.u, t0, geometry)
        self.ranks = data.ranks
        self.r = data.r
        self.factor = None
        self.require_bound = require_bound
        # Round the change of metric to short integers after the usual
        # cardinality scaling. This step can only affect row quality.
        weights = metric_weights(data.ranks)
        metric = []
        for vector, (lo, hi) in zip(self.expansion, bounds):
            scale = (hi-lo+1)*self.den*(1 << 20)
            metric.append([(n*w+scale//2)//scale for n, w in zip(vector[1:], weights)])
        self.metric = fmpz_mat(metric)
        assert self.metric.det()

    def projected(self, row):
        poly = [sum(n*c for n, c in zip(row, column)) for column in zip(*self.expansion)]
        lo, hi = angular_range(poly, self.den, self.ranks)
        return lo, hi-lo

    def certify(self, rows, determinant):
        # The pilot has only the prime 5. Five possible long shifts suffice.
        extent = 1
        for width, _, _, row, _ in rows:
            enlarged = 8*sum(map(abs, row[:5]))+abs(row[5])
            enlarged += 8*4*(abs(row[2])+abs(row[3]))
            extent *= max(0, width)+enlarged
        volume = determinant*self.r**12*self.ranks
        if self.require_bound and extent*10**6 > 46*volume:
            raise ArithmeticError("basis needs exact repair before enumeration")
        self.factor = extent/volume


def read(data, panels, require_bound=True):
    coeffs, geometry = coefficients(data.u, data.z0, data.start)
    query = data.query(coeffs)
    h = (panels[0][0]-coeffs[0]) % 8
    assert all((digit-coeffs[0]) % 8 == h for digit, _, _ in panels)
    assert data.r**2 % 8 == 0
    low, high = min(panels)[0], max(panels)[0]+query[2]-1
    base = 17+72*data.start
    scale = 72*data.u**2
    square = 8*(data.u*data.r)**3
    if base+scale*low < square or UNIT*(base+scale*high) > TOP*square:
        raise ValueError("targets outside harmonic band")
    frame = HarmonicFrame(data, geometry, query[1], require_bound)
    found, parity, counts = inverse_reader(data, panels, cuts=moments(coeffs, h),
                                           query=query, frame=frame)
    return found, parity, counts, frame.factor


def endpoints(linear_scale):
    stats = Counter()
    # Exercise both signs and points close to the upper boundary.
    samples = [(x, y) for x, y in product(range(-21, 22), range(-15, 16))
               if UNIT*400 <= UNIT*(x*x+2*y*y) <= TOP*400]
    for i, j, c, d in product(range(-2, 3), repeat=4):
        x, y = i*linear_scale, j*linear_scale
        for trace in (-3, 0, 3):
            poly = (-7, 20*x, 20*y, 400*c, 400*d, 400*trace, -2)
            low, high = angular_range(poly, 1, 5)
            wrong = angular_range(poly, 1, 5, centered=False)
            no_trace = angular_range((*poly[:5], 0, -2), 1, 5)
            no_cross = angular_range((*poly[:4], 0, *poly[5:]), 1, 5)
            for a, b in samples:
                value = -7+x*a+y*b+c*(a*a-2*b*b)+2*d*a*b+trace*(a*a+2*b*b)
                assert low <= value-8 <= value <= high
                stats["points"] += 1
                for label, (lo, hi) in zip(("origin", "trace", "cross"),
                                         (wrong, no_trace, no_cross)):
                    stats[label] += value-8 < lo or hi < value
    assert angular_range((-9, 0, 0, 0, 0, 0, 0), 3, 1) == (-3, -3)
    print("support", linear_scale, dict(stats))
    return stats


def true_sites(data, found):
    _, (ox, oz, p, q, s, t) = coefficients(data.u, data.z0, data.start)
    return {(panel, i, ox+data.u*(p*x+s*y), oz+data.u*(q*x+t*y))
            for panel, (x, y, xx, xy, yy, i) in found if (xx, xy, yy) == (x*x, x*y, y*y)}


def whole_boxes():
    stats = Counter()
    for r, fraction in product((4, 8), range(1, 10)):
        v = 1 << 23
        u = v//r
        z0 = fraction*u//37
        t0 = 4*v*isqrt(v//2)
        start = (t0*t0+71)//72
        data = Input(u, z0, 12289, start, 0, 1, 0, 0, r, 7)
        coeffs, geometry = coefficients(u, z0, start)
        if 16*r**3*u < 25*coeffs[5]:
            stats["degenerate"] += 1
            continue
        ox, oz, p, q, s, t = geometry
        _, bounds, modulus, _, _ = data.query()
        den, expansion = pullback(u, t0, geometry)
        candidates = []
        groups = {h: {(h, i, i*123) for i in range(3)} for h in range(8)}
        for x, y in product(*(range(lo, hi+1) for lo, hi in bounds[:2])):
            nx, nz = ox+u*(p*x+s*y), oz+u*(q*x+t*y)
            a, b = 12*nx+3, 18*nz-2
            inputs = (t0*t0, a*t0, b*t0, a*a-2*b*b, 2*a*b, a*a+2*b*b, 3*t0*t0)
            point = (x, y, x*x, x*y, y*y, 3)
            for row, value in zip(expansion, point):
                assert sum(c*w for c, w in zip(row, inputs)) == value*den*t0*t0
            stats["signed"] += 1
            energy, rem = divmod(norm(nx, nz)-start, u*u)
            assert not rem
            if 0 <= energy < modulus:
                assert UNIT*t0*t0 <= UNIT*(a*a+2*b*b) <= TOP*t0*t0
                word, digit = divmod(energy, r*r)
                candidates.append((digit, word, nx, nz))
                groups[digit % 8].add((digit, word % 5, (word//5-(x+y) % 7) % data.period))
                stats["negative"] += min(x, y) < 0
        for group in groups.values():
            panels = sorted(group)
            wanted = {(panel, i, nx, nz) for panel, (digit, offset, seed) in enumerate(panels)
                      for actual, word, nx, nz in candidates if digit == actual
                      for i in range(7) if word == offset+5*((seed+i) % data.period)}
            plain, baseline, plain_stats = compute(data, panels, "moments")
            found, parity, counts, _ = read(data, panels, require_bound=False)
            assert true_sites(data, found) == true_sites(data, plain) == wanted
            assert parity == baseline
            stats["sites"] += len(wanted)
            stats["box tuples"] += plain_stats["tuples"]
            stats["new tuples"] += counts["tuples"]
            stats["queries"] += len(panels)
    assert stats["sites"] and stats["negative"]
    print("complete", dict(stats))


def cases(wide=False):
    rng = Random(1320 if wide else 320)
    shifts = (24, 48, 96, 192) if wide else (7, 11, 15, 18)
    for shift in shifts:
        v = 1 << (10*shift+15)
        r = 1 << shift
        u = v//r
        period, start, _ = origin(u, r)
        words = (5*u//29, 11*u//41) if wide else (3*u//19, 7*u//23)
        for z in words:
            data = Input(u, z, period, start, 0, rng.randrange(period), 0, 0, r, RANKS)
            planted, hit = plant(data, [(-1, 0, 0)]*GROUPS)
            anchor, offset, seed = planted[8]
            data = replace(data, start=start+anchor*u*u)
            inverse = pow(72*v*v, -1, 5)
            ordinary = []
            if wide:
                digits = []
                while len(digits) < GROUPS:
                    k = rng.randrange(1, r*r//32)
                    if k not in digits:
                        digits.append(k)
            else:
                digits = rng.sample(range(1, r*r//32), GROUPS)
            for k in digits:
                digit = (anchor+32*k) % (r*r)-anchor
                number = 17+72*(data.start+digit*u*u)
                code = ((rng.randrange(1, 5)-number)*inverse) % 5
                ordinary.append((digit, code, rng.randrange(period)))
            companion = list(ordinary)
            companion[8] = (0, offset, seed)
            old = [replace(data, u=2*u, r=r//2, z0=z+delta) for delta in (0, u)]
            yield data, old, ordinary, companion, hit


def pilot(wide=False):
    pairs = list(cases(wide))
    data, _, ordinary, _, _ = pairs[0]
    try:
        read(replace(data, start=0), ordinary)
    except ValueError as exc:
        assert "outside harmonic band" in str(exc)
    else:
        raise AssertionError("incorrect band admitted")
    print("coefficient series", "wide" if wide else "initial")
    for reverse in (False, True):
        for planting in (False, True):
            costs = Counter()
            factors = []
            for j, (data, old, ordinary, companion, hit) in enumerate(pairs):
                panels = companion if planting else ordinary
                prior = [(d//4, h, a) for d, h, a in panels]
                baseline = None
                arms = ("two", "box", "harmonic")
                order = arms[j % 3:]+arms[:j % 3]
                if reverse != planting:
                    order = order[::-1]
                for method in order:
                    requests = [(data, panels)] if method != "two" else [(x, prior) for x in old]
                    sites, parity = set(), set()
                    for case, batch in requests:
                        start = process_time_ns()
                        if method == "harmonic":
                            found, odd, stats, factor = read(case, batch)
                        else:
                            found, odd, stats = compute(case, batch, "moments")
                        costs[method+" ns"] += process_time_ns()-start
                        if method == "harmonic":
                            factors.append(factor)
                            if planting:
                                assert hit in found
                        costs[method+" tuples"] += stats["tuples"]
                        sites.update(true_sites(case, found))
                        parity.symmetric_difference_update(odd)
                    if baseline is None:
                        baseline = sites, parity
                    assert (sites, parity) == baseline
                costs["sites"] += len(baseline[0])
            print("reverse", reverse, "plant", planting, dict(costs),
                  "factor", min(factors), max(factors), "above", sum(f > .000046 for f in factors))
        pairs.reverse()


def physical():
    q = D(TOP)/UNIT
    delta = 1-1/q
    area = 3/D(2).sqrt()
    defect = (D(".999")-D(".501")**2)**(-D("7.5"))
    bound = 128*delta*(q/(18*area))**4*defect
    assert bound < D(".00004582")
    assert D(".16")*(D(165)/166)**2*128 > 20
    assert D(450)*D(6)**6 < D(2)**25
    assert 3*11073091-200-25 > 8000000
    print("coefficient", bound, "old/new bound", D(2048)*D(".000017188316")/bound)
    h, before, after = first(GROUPS, 4)
    assert h == RANKS
    print("price", price(1, GROUPS, h, True), "net", before, after)
    for b in (11073091, 11073092, 11073093):
        mean = D(".000046")*GROUPS*h*D(2)**(10*b-110730928)/32
        mean *= (1+D(2)**-40)/(1-D(2)**-40)
        print("b", b, "logU", 110730935-b, "mean", float(mean), "cap", float(16*mean))


if __name__ == "__main__":
    physical()
    errors = endpoints(1)+endpoints(20)
    assert all(errors[k] for k in ("origin", "trace", "cross"))
    whole_boxes()
    pilot()
    pilot(wide=True)
