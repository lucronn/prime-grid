"""Bounded exact recovery on the high-coordinate equations of a signed row."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt
from random import Random

from flint import fmpz_mat, fmpz_poly

from quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn import (
    D_BITS, K, by_real, coordinates, dot, draw_valid, integer_kernel, minus, mul, plant,
    plus, quotient, reconstruct, reduce_basis, round_basis, scale, system, wedge, weighted_sum,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace import random_prefix


def products(linear):
    z, t = linear[:2], linear[2:4]
    return mul(z, z)+mul(z, t)+mul(t, t)


def height_bounds(w, u, v, mod, y):
    """Support of each determinant coordinate on the full height ellipsoid."""
    def forms(point):
        return wedge(point, v)+wedge(u, point)

    matrix = [forms(tuple(int(j == i) for j in range(4))) for i in range(4)]
    limits = []
    for row, center in zip(zip(*matrix), forms(w)):
        a, b, c, d = row
        dual = a*a+a*b+b*b+c*c+c*d+d*d
        limits.append((isqrt(4*y*dual//3)+abs(center))//mod**2)
    return tuple(limits)


def quadratic_roots(a, b, c):
    assert a > 0
    disc = b*b-4*a*c
    if disc < 0:
        return set()
    root = isqrt(disc)
    if root*root != disc:
        return set()
    return {n//(2*a) for n in (-b+root, -b-root) if n % (2*a) == 0}


def linears(base, directions, height, stats):
    """Intersect a projected line, or the two remaining rows, with exact identities."""
    if not directions:
        return [base[:4]]
    direction = next((row[:4] for row in directions if any(row[:4])), None)
    if direction is None:
        return [base[:4]]
    if len(directions) > 2 or fmpz_mat([row[:4] for row in directions]).rank() == 1:
        stats["lines"] += 1
        step = quotient(direction, gcd(*direction))
        center = base[:4]
        zero = height(center)
        right, left = height(plus(center, step)), height(minus(center, step))
        roots = quadratic_roots((right+left)//2-zero, (right-left)//2, zero)
        return [plus(center, scale(a, step)) for a in roots]

    stats["planes"] += 1
    first, second = directions

    def equations(a, b):
        row = plus(base, plus(scale(a, first), scale(b, second)))
        return (height(row[:4]),)+minus(products(row[:4]), row[4:10])

    # Represent each constraint as A t² + B(s) t + C(s), in row parameters s,t.
    samples = [equations(a, b) for a, b in ((0, 0), (1, 0), (-1, 0),
                                             (0, 1), (0, -1), (1, 1))]
    forms = []
    for c, right, left, up, down, both in zip(*samples):
        a = (up+down)//2-c
        b = fmpz_poly([(up-down)//2, both-right-up+c])
        poly = fmpz_poly([c, (right-left)//2, (right+left)//2-c])
        forms.append((a, b, poly))
    a, b, c = forms[0]
    assert a > 0
    for d, e, f in forms[1:]:
        linear, constant = a*e-d*b, a*f-d*c
        eliminant = a*constant**2-b*constant*linear+c*linear**2
        if eliminant:
            break
    else:
        raise AssertionError("All six quadratic residuals proportional to the height")
    candidates = []
    for s, _ in eliminant.roots():
        s = int(s)
        for t in quadratic_roots(a, int(b(s)), int(c(s))):
            if not any(equations(s, t)):
                candidates.append(plus(base[:4], plus(scale(s, first[:4]), scale(t, second[:4]))))
    return candidates


def projected_rank(rows):
    return fmpz_mat([row[:4] for row in rows]).rank() if rows else 0


def prefix_length(lengths, cutoff):
    return max((i+1 for i, value in enumerate(lengths) if value <= cutoff), default=0)


def model(w, u, v, det, mod, y, columns, q, stats, pilot=False):
    """One checked elimination and reduction shared by every compatible target."""
    bounds = height_bounds(w, u, v, mod, y)
    size = max(1, 2*max(bounds))
    if pilot:
        limit = (isqrt(2*y)+max(map(abs, w)))//mod
        size = max(1, 16*limit*max(map(abs, u+v))//mod)
    weights = ([size*2*q]*4+[2*q]*6+[size**2])[:len(columns)]

    def expand(row):
        return tuple(value*weight for value, weight in zip(row, weights))

    def unweight(row):
        result = tuple(value//weight for value, weight in zip(row, weights))
        assert expand(result) == row
        return result

    kernel, particular = integer_kernel(columns)
    reduced, normals, lengths = reduce_basis([expand(row) for row in kernel])
    stats["reductions"] += 1
    unit = size**2*2*q
    for key, factor in (("old", 128**2), ("tight", 32)):
        count = prefix_length(lengths, factor*unit**2)
        stats[key, count, projected_rank(reduced[:count])] += 1
    if pilot:
        return None
    raw = [unweight(row) for row in reduced]
    maximum = expand(bounds+products(bounds)+(2*q,))
    radius2 = dot(maximum, maximum)
    assert radius2 <= 8*unit**2
    inverse = det[0]+2*det[1], -det[1]
    denom, zero = mul(inverse, det)
    assert not zero and denom
    origin = scale(denom, w)

    def height(linear):
        change = plus(by_real(u, linear[:2]), by_real(v, linear[2:4]))
        scaled = plus(origin, scale(mod, by_real(change, inverse)))
        return coordinates(scaled)[1]-y*denom**2

    def recover(rhs, validate, expected=(), budget=32):
        stats["targets"] += 1
        start = particular(rhs)
        if start is None:
            assert not expected
            stats["inconsistent"] += 1
            return set(), True
        rounded = round_basis(expand(start), reduced, normals, lengths)
        base = unweight(rounded)
        assert weighted_sum(columns, base) == rhs
        # The component orthogonal to the kernel is fixed throughout the coset.
        offsets = [F(dot(rounded, vec), length) for vec, length in zip(normals, lengths)]
        assert all(abs(a) <= F(1, 2) for a in offsets)
        residual = dot(rounded, rounded)-sum(a*a*b for a, b in zip(offsets, lengths))
        assert residual >= 0
        count = prefix_length(lengths, 4*radius2)
        stats["box", count, projected_rank(raw[:count])] += 1
        for witness in expected:
            assert weighted_sum(columns, witness) == rhs
            exact = expand(witness)
            assert dot(exact, exact) <= radius2
            delta = minus(exact, rounded)
            assert all(not dot(delta, vec) for vec in normals[count:])
        found = set()
        remaining = budget

        def visit(row, n, left):
            nonlocal remaining
            if left < 0:
                return True
            if not remaining:
                return False
            remaining -= 1
            stats["nodes"] += 1
            if n <= 2 or projected_rank(raw[:n]) <= 1:
                for linear in linears(row, raw[:n], height, stats):
                    point = reconstruct(w, u, v, det, mod, linear)
                    if point is not None and validate(point):
                        found.add(point)
                return True
            j = n-1
            center = -F(dot(expand(row), normals[j]), lengths[j])
            num, den = center.numerator, center.denominator
            width = isqrt((left*den**2)//lengths[j])
            lo, hi = -((width-num)//den), (num+width)//den
            if lo > hi:
                return True
            if hi > lo:
                stats["forks"] += 1
            if hi-lo+1 > remaining:
                stats["oversized"] += 1
                return False
            for step in range(lo, hi+1):
                new = plus(row, scale(step, raw[j]))
                if not visit(new, j, left-lengths[j]*(step-center)**2):
                    return False
            return True

        forced = sum(a*a*b for a, b in zip(offsets[count:], lengths[count:]))
        complete = visit(base, count, radius2-residual-forced)
        stats["complete" if complete else "unresolved"] += 1
        return found, complete

    return recover


def solve(r, x0, y, k, d, l, s, stats, expected=(), fixed=None, toggle=False,
          budget=32, pilot=False):
    mod, stride, q = 1 << l, 1 << (k-s), 1 << s
    w, u, v, det, columns, rhs = system(r, x0, y, mod, stride)
    if fixed is not None:
        rhs = minus(rhs, scale(fixed, columns.pop()))
    recover = model(w, u, v, det, mod, y, columns, q, stats, pilot)
    if pilot:
        return
    witnesses = []
    for point in expected:
        eta = quotient(minus(point, w), mod)
        linear = quotient(wedge(eta, v)+wedge(u, eta), mod)
        slot = coordinates(point)[0]//stride
        witness = linear+products(linear)
        witnesses.append(witness+(slot,) if fixed is None else witness)

    def valid(point, address):
        x, yy, _ = coordinates(point)
        return (yy == y and x % stride == address and draw_valid(point, k, d)
                and (fixed is None or x//stride == fixed)
                and tuple(a % mod for a in point) == r)

    points, certain = recover(rhs, lambda point: valid(point, x0), witnesses, budget)
    if certain:
        assert set(expected) <= points
    stats["certified hits"] += len(points) if certain else 0
    stats["certified plants"] += len(expected) if certain else 0
    stats["certified empty"] += certain and not points
    if toggle:
        wrong = x0 ^ (stride//2)
        assert (wrong-x0) % mod**2 == 0 and stride > 1 << d
        shift = mul(mul(det, det), (0, (wrong-x0)//mod**2))
        alternate, done = recover(plus(rhs, shift), lambda point: valid(point, wrong))
        stats["toggle empty"] += done and not alternate
        stats["toggle hits"] += len(alternate)
    return points, certain


def tiny():
    for k, d, l, s in ((4, 4, 2, 0), (6, 4, 2, 2)):
        table = defaultdict(set)
        bound = isqrt((4 << k)//3)
        pairs = [(a, b) for a, b in product(range(-bound, bound+1), repeat=2)
                 if a*a-a*b+b*b < 1 << k]
        for a, b in product(pairs, repeat=2):
            point = a+b
            if draw_valid(point, k, d):
                x, y, _ = coordinates(point)
                key = (tuple(z % (1 << l) for z in point), x % (1 << (k-s)), y)
                table[key].add(point)
        assert sum(map(len, table.values())) == (72 if k == 4 else 1008)
        for budget in (32, 4096):
            stats = Counter()
            for (r, x0, y), truth in list(table.items())[:8]:
                hits, done = solve(r, x0, y, k, d, l, s, stats, truth, budget=budget)
                assert hits <= truth and (not done or hits == truth)
                if budget == 4096 and not done:
                    stats["large cap misses"] += 1
            print("Exhaustive", k, budget, dict(stats))
            if not stats["unresolved"]:
                break


def plants(rng, k):
    h = round(k*D_BITS/(2*K))
    points = {True: [], False: []}
    while min(map(len, points.values())) < 2:
        point = plant(rng, k, h)
        group = points[coordinates(point)[0] > 0]
        if len(group) < 2:
            group.append(point)
    return points[True]+points[False]


def report(title, stats):
    print(title, {key: value for key, value in stats.items()
                  if value and isinstance(key, str)})
    for mode in ("old", "tight", "box"):
        histogram = {(key[1], key[2]): value for key, value in stats.items()
                     if isinstance(key, tuple) and key[0] == mode}
        if histogram:
            print(mode, histogram)


def scaled(seed, widths, pilot=False):
    rng = Random(seed)
    totals, doubled, fixed = Counter(), Counter(), Counter()
    for k in widths:
        d = 2*round(k*D_BITS/(2*K))
        gap = 2*round(k*2_819_000/(2*K))
        points = plants(rng, k)
        for c in range(gap, 2*gap+1, 2):
            l = k//3-c
            stats = Counter()
            for point in points:
                x, y, _ = coordinates(point)
                i, x0 = divmod(x, 1 << (k-2))
                r = tuple(z % (1 << l) for z in point)
                solve(r, x0, y, k, d, l, 2, stats, [point], toggle=True, pilot=pilot)
                if c == 2*gap and not pilot:
                    solve(r, x0, y, k, d, l, 2, fixed, [point], fixed=i)
            totals.update(stats)
            if c == 2*gap:
                doubled.update(stats)
            if not pilot:
                print(k, c, stats["certified plants"], stats["toggle empty"],
                      stats["nodes"], stats["planes"], stats["lines"])
    report(("Pilot" if pilot else "Signed", seed), totals)
    report("Doubled", doubled)
    if fixed:
        report("Known slot", fixed)
    return totals


def independent():
    rng = Random(33102)
    stats = Counter()
    for k in (480, 960):
        d = 2*round(k*D_BITS/(2*K))
        l = k//3-4*round(k*2_819_000/(2*K))
        for _ in range(8):
            r, x0, y = random_prefix(rng, k, d, l, 2)
            solve(r, x0, y, k, d, l, 2, stats)
    report("Fresh unplanted doubled", stats)


if __name__ == "__main__":
    tiny()
    scaled(32419, (384, 768, 1536), pilot=True)
    scaled(32419, (384, 768, 1536))
    scaled(33101, (480, 960))
    independent()
