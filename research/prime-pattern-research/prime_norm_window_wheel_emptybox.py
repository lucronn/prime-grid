"""Certified rejection of empty six-coordinate signed-norm regions."""

from collections import Counter
from dataclasses import dataclass
from itertools import product
from math import gcd, isqrt, prod
from random import Random
from time import process_time_ns

from flint import fmpz_mat

from prime_norm_window_wheel_bandpilot import (
    Oracle, coefficients, fixture, norm, request_builder,
)
from prime_norm_window_wheel_shortgate import floor_sum


@dataclass(frozen=True)
class Input:
    u: int
    z0: int
    period: int
    start: int
    seed: int
    slope: int
    offset: int
    radius: int
    r: int = 2
    ranks: int = 5

    def query(self, coeffs=None):
        if coeffs is None:
            coeffs, _ = coefficients(self.u, self.z0, self.start)
        if self.radius:
            hx = hy = self.radius
        else:
            # Round .4 RW/length to nearest with ties upward.
            def cap(a):
                twice = isqrt(16*self.r**3*self.u//(25*a))
                return (twice+1)//2

            hx, hy = cap(coeffs[3]), cap(coeffs[5])
        bounds = ((-hx, hx), (-hy, hy), (0, hx*hx), (-hx*hy, hx*hy),
                  (0, hy*hy), (0, self.ranks-1))
        assert all(lo < hi for lo, hi in bounds)
        assert gcd(*coeffs[3:]) == 1
        step = self.r**2*5
        target = self.r**2*self.offset+step*self.seed
        return coeffs, bounds, self.period*step, target, self.slope*step


def projected(row, bounds):
    low = sum(c*(lo if c >= 0 else hi) for c, (lo, hi) in zip(row, bounds))
    width = sum(abs(c)*(hi-lo) for c, (lo, hi) in zip(row, bounds))
    return low, width


def simple(coeffs, bounds, modulus, target, step):
    ranks = bounds[-1][1]+1
    for k in range(1, 17):
        row = [(k*c+modulus//2) % modulus-modulus//2 for c in coeffs[1:]]
        low, width = projected(row, bounds[:-1])
        if width >= modulus-1:
            continue
        initial = k*(target-coeffs[0])-low
        hits = (floor_sum(ranks, modulus, k*step, initial)
                -floor_sum(ranks, modulus, k*step, initial-width-1))
        assert 0 <= hits <= ranks
        if not hits:
            return True
    return False


def weighted_rows(coeffs, bounds, modulus, step, cardinality=False, cuts=(), frame=None):
    """Use FLINT for the reduction. Verify the resulting multiples exactly."""
    spans = [hi-lo+int(cardinality) for lo, hi in bounds]
    source = (*coeffs[1:], -step)
    weighted = [[c*d for c, d in zip(source, spans)]]
    diagonal = [[int(i == j) for j in range(6)] for i in range(6)]
    if cuts:
        assert modulus % 8 == 0 and all(8 % divisor == 0 for _, _, divisor in cuts)
        local = [[v*(8//divisor) for v in values] for values, _, divisor in cuts]
        local.extend([[8*v for v in row] for row in diagonal])
        inputs = fmpz_mat(local)
        small, change = inputs.hnf(transform=True)
        assert change*inputs == small and small.rank() == 6
        active = [i for i, row in enumerate(small.tolist()) if any(row)]
        applied = fmpz_mat([[change[i, j] for j in range(len(cuts))] for i in active])
        for i in active:
            weighted.append([int(small[i, j])*d*(modulus//8) for j, d in enumerate(spans)])
    else:
        for j, d in enumerate(spans):
            diagonal[j][j] = modulus*d
        weighted.extend(diagonal)
    options = {"delta": .999, "eta": .501} if cardinality else {}
    original = fmpz_mat(weighted)
    if frame is None:
        reduced, transform = original.lll(transform=True, **options)
    else:
        # The metric chooses row combinations only. Recover the original
        # integer coefficients for exact support and congruence checks.
        _, transform = (original*frame.metric).lll(transform=True, **options)
        reduced = transform*original
    result = []
    changes = transform.tolist()
    if cuts:
        local_factors = fmpz_mat([row[1:] for row in changes])*applied
        changes = [[row[0], *extra] for row, extra in zip(changes, local_factors.tolist())]
    for vector, change in zip(reduced.tolist(), changes):
        if not any(vector):
            continue
        k = int(change[0]) % modulus
        row = [int(v)//d for v, d in zip(vector, spans)]
        check = [k*c for c in source]
        offset = 0
        for factor, (values, rhs, divisor) in zip(change[1:], cuts):
            scale = (int(factor) % divisor)*(modulus//divisor)
            check = [a+scale*c for a, c in zip(check, values)]
            offset += scale*rhs
        for a, d, v, c in zip(row, spans, vector, check):
            assert a*d == v and (a-c) % modulus == 0
        low, width = projected(row, bounds) if frame is None else frame.projected(row)
        result.append((width, k, low, row, offset % modulus))
    assert len(result) == 6
    return sorted(result)


def rows(coeffs, bounds, modulus, step):
    return [entry[:3] for entry in weighted_rows(coeffs, bounds, modulus, step)]


def visit(oracle, data, filtered):
    start_ns = process_time_ns()
    coeffs, bounds, modulus, target, step = data.query()
    stats = Counter()
    found = set()
    if filtered:
        tests = rows(coeffs, bounds, modulus, step)
        for width, k, low in tests:
            if (k*(target-coeffs[0])-low) % modulus > width:
                stats["rejected"] += 1
                break
    if not stats["rejected"]:
        assert all(max(abs(lo), abs(hi)) < 2**63 for lo, hi in bounds)
        request = request_builder(coeffs, modulus, target, step)
        found = oracle.points(request(bounds))
        stats["solver"] += 1
    sites = {(x, y, i) for x, y, xx, xy, yy, i in found
             if (x*x, x*y, y*y) == (xx, xy, yy)}
    elapsed = process_time_ns()-start_ns
    if filtered:
        spans = [hi-lo for lo, hi in bounds]
        width, k, _ = tests[0]
        stats["Minkowski"] = int(width**6 <= 720*modulus**5*prod(spans))
        stats["nonunit"] = int(gcd(k, modulus) > 1)
        stats["width ppm"] = 10**6*width//modulus
        stats["weighted ns"] = elapsed
    else:
        stats["native ns"] = elapsed
    return found, sites, stats


def check(oracle, data, first):
    expected = None
    if data.radius:
        _, _, expected = fixture(data.u, data.z0, data.period, data.start, data.seed,
                                 data.slope, data.offset, data.radius)
    start = process_time_ns()
    rejected = simple(*data.query())
    stats = Counter({"simple ns": process_time_ns()-start, "simple": int(rejected)})
    for filtered in (first, not first):
        found, sites, counts = visit(oracle, data, filtered)
        if expected is None:
            expected = found
        assert found == expected and not (rejected and found)
        stats.update(counts)
    stats.update({"boxes": 1, "empty": int(not found), "linear": len(found),
                  "sites": len(sites)})
    assert stats["solver"]+stats["rejected"] == 2
    return stats


def origin(u, r):
    v = u*r
    w = isqrt(v//2)
    assert w*w == v//2
    t = 4*v*w
    power = v.bit_length()-1
    b = 1 << (power+(3-power) % 6)
    assert (t*t+12*b-16) % 72 == 0
    start = (t*t+12*b-16)//72+b
    period = 1+30*((v//128-5)//150)
    offset = ((2-17-72*start)*pow(72*v*v, -1, 5)) % 5
    return period, start, offset


def pilot(oracle):
    tiny = Counter()
    for u, period, z0 in product((16, 32), (7, 11), (0, 3, 7, 11)):
        start = 12*u*u+17+u
        offset = ((1+z0 % 4-17-72*start)*pow(288*u*u, -1, 5)) % 5
        data = Input(u, z0, period, start, (z0+4) % period, (3*z0+2) % period,
                     offset, 2 if z0 == 0 else 1)
        tiny.update(check(oracle, data, tiny["boxes"] % 2 == 0))
    print("tiny", dict(tiny))
    assert tiny["linear"] == 114 and tiny["sites"] == 4
    ordinary, planted = Counter(), Counter()
    for exponent in (16, 32, 64, 128, 256, 512):
        u = 1 << exponent
        z0 = u//7
        period, start, offset = origin(u, 2)
        data = Input(u, z0, period, start, 17, 5, offset, 2)
        control = Input(u, z0, period, norm(u//3, z0), 0, 5, 0, 2)
        first = ordinary["boxes"] % 2 == 0
        ordinary.update(check(oracle, data, first))
        planted.update(check(oracle, control, not first))
    print("fixed", dict(ordinary), "planted", dict(planted))
    assert planted["sites"] == 6
    rng = Random(314)
    scaled = Counter()
    for b in (6, 10, 14, 18):
        u, r = 1 << (9*b+45), 1 << b
        period, start, offset = origin(u, r)
        for z0 in (u//7, 3*u//11):
            data = Input(u, z0, period, start, rng.randrange(period), rng.randrange(period),
                         offset, 0, r, 488726)
            result = check(oracle, data, scaled["boxes"] % 2 == 0)
            print("scaled", b, data.query()[1][0:2], dict(result), flush=True)
            scaled.update(result)
    print("scaled total", dict(scaled))


def projection_law():
    cases = biased = 0
    for wheel, period in ((5, 7), (35, 11)):
        m = 4*wheel*period
        units = [u for u in range(wheel) if gcd(u, wheel) == 1]
        for constant in (0, 13):
            targets = []
            for carry, unit, a in product(range(4), units, range(period)):
                h = ((unit-constant-72*carry)*pow(288, -1, wheel)) % wheel
                targets.append((carry+4*(h+wheel*a)) % m)
            for k in (1, 2, 4, 5, 7, 11, 20, 35, 77, 140):
                g = gcd(k, m)
                q = m//g
                small = gcd(q, wheel)
                allowed = {k//g*t % q for t in range(q) if gcd(constant+72*t, small) == 1}
                actual = Counter(k*t % m//g for t in targets)
                assert set(actual) == allowed and len(set(actual.values())) == 1
                biased += len(actual) != q
                cases += 1
    assert 0 < biased < cases
    print("projected laws", cases, "nonuniform on full ring", biased)


def physical():
    # All physical exponents cancel before evaluation.
    assert 10*11073089-110730928 == -38
    assert .16*(165/166)**2*128 > 20 and 2*6**.5/4096 < 1/512
    coefficient = 17188316/10**12
    bound = (720*coefficient*488725*2**-38/(1-2**-40))**(1/6)
    assert bound < .052936
    q_min = 83**2/.052936
    error = max(32*85085/(46080*q_min), 64/829440)
    assert error < .000455
    print("width ratio", bound, "q lower", q_min, "error", error, "pass", bound+error)


if __name__ == "__main__":
    physical()
    projection_law()
    solver = Oracle()
    try:
        pilot(solver)
    finally:
        solver.release(solver.context)
