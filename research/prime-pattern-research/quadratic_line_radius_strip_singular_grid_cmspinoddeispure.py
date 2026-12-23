"""One aggregate read on independent centered dyadic grids with a 56-bit code."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, combinations_with_replacement
from math import ceil, isqrt
from operator import xor
from random import Random

from quadratic_line_radius_code import artin_schreier_basis
from quadratic_line_radius_strip_singular_one_word import decode
from quadratic_line_radius_strip_singular_grid_cmspinoddeiscircle import (
    GOAL, PARTS, SCALE, crossing, lower_terms, rounding_power,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeisslope import binary_terms, sparse_product
from quadratic_line_radius_strip_singular_grid_cmspinoddeisstop import (
    D_BITS, K, SLICES, TINY, WIDTHS, bounds, coefficients, factor, multiplicities,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheel import certified_rows, starts
from theta_decode import Field, powers

ORDER = (1 << 28)+1


def raw_slots(s, b):
    q, rows = 1 << s, 1 << b
    den = 4*rows*SLICES
    totals = [0]*SLICES
    for h in range(rows*SLICES):
        lo = q*(rows*SLICES+3*h)
        hi = lo+3*q
        inner = isqrt(max(0, 2*lo*lo-(den*q)**2))//den
        outer = min(hi*hi, 2*hi*hi-(den*q)**2//8)
        totals[h % SLICES] += 2*((isqrt(outer-1)+den)//den-inner)
    return max(totals)


def clean_terms(mean, upper, pair, false, mixed):
    overlap = min(false, mixed)
    return [(x-false, max(0, z-overlap), max(0, y-overlap))
            for x, z, y in lower_terms(mean, upper, pair, PARTS)]


def screened_terms(mean, upper, pair, false, mixed, late, left, right):
    clean = max(0, mean-2*right-min(mixed, false))
    accepted = max(0, mean-pair/2-min(false, (mixed+late)/2))
    empty = 1-upper+left-false
    spare = empty+(false-late)/2
    return empty, spare, clean, accepted


def screen_floor(terms, n):
    x, spare, y, z = terms
    # Charge one reserved singleton, then permit one extra screenable mark.
    return (n*(y*spare**(n-1)+max(z-y, 0)*x**(n-1))
            + n*(n-1)//2*y*y*x**(n-2))


def screen_crossing(view, upper, debit, cap):
    mean, pair = view.first, view.pair
    args = mean, upper, pair, view.false, view.mixed, view.late
    start, _, ymax, z = screened_terms(*args, 0, 0)
    end = screened_terms(*args, pair/2, pair/2)
    xmin, extra, ymin, _ = end
    if not z:
        return None
    assert 0 <= view.late <= view.false and cap*(view.false-view.late) <= start

    # At t=pair/2 every passing uniform bound also passes this endpoint.
    x = int(xmin*SCALE)
    base = int(extra*SCALE)
    a, b, c = (int(v*SCALE) for v in (ymin, max(0, z-ymin), ymin*ymin))
    xprev = SCALE
    spare = base
    for n in range(2, cap+1):
        xcurr = xprev*x//SCALE
        raw = n*(a*spare+b*xcurr)+n*(n-1)//2*c*xprev
        loss = n*debit+F(2, 1000)
        if raw >= (GOAL+n*debit)*SCALE*SCALE:
            decreasing = (ymin > 0 and z >= ymin and (n-1)*ymax <= 2*start
                          and (2*ymin-z)*start >= (n-2)*ymax*ymax/2)
            if decreasing:
                return n, F(raw, SCALE*SCALE)-loss, True
            # With no derivative certificate use the lower endpoint for
            # emptiness and the upper one for clean singletons in each cell.
            width = pair/(2*PARTS)
            low = raw
            for j in range(PARTS):
                x0, x1, y, z = screened_terms(*args, j*width, (j+1)*width)
                p0 = rounding_power(int(x0*SCALE), n-2, False)
                p1 = rounding_power(int(x1*SCALE), n-1, False)
                bound = n*(int(y*SCALE)*p1+int(max(z-y, 0)*x0*SCALE)*p0)
                bound += n*(n-1)//2*int(y*y*SCALE)*p0
                low = min(low, bound)
                if low < (GOAL+n*debit)*SCALE*SCALE:
                    break
            if low >= (GOAL+n*debit)*SCALE*SCALE:
                return n, F(low, SCALE*SCALE)-loss, False
        xprev = xcurr
        spare = spare*base//SCALE
    return None


@dataclass(frozen=True)
class Plan:
    s: int
    b: int
    n: int
    per_grid: int
    floor: F

    @property
    def terms(self):
        bands = 1 << self.b
        # Rows wholly below the upper-cut gap have at most three endpoints.
        central = (isqrt(8*bands*bands)-bands)//3
        return self.n*(4*bands-central)

    @property
    def slots(self):
        return self.per_grid*self.n


def compare():
    plans = {"union": [], "clean": [], "screen": []}
    monotone = set()
    details = {}
    for s, b in WIDTHS:
        main = F(7*(1 << (s+b)), 4)
        upper = (1+TINY)*main/((2*K-3)*F(693147180, 10**9))
        if upper*4096 < GOAL:
            continue
        view = bounds(True, s, b)
        mean, pair = view.first, view.pair
        if pair >= 2*mean:
            continue
        raw = raw_slots(s, b)
        cap = min(4096, ORDER//raw)
        if cap*mean < GOAL:
            continue
        assert 0 < mean <= upper < 1-view.false
        details[s, b] = list(map(float, (mean, upper, pair, view.false, view.mixed, view.late)))
        debit = view.error+F(1, 1 << 99)
        options = [
            ("union", lower_terms(mean, upper, pair, PARTS), debit+view.false),
            ("clean", clean_terms(mean, upper, pair, view.false, view.mixed), debit),
        ]
        for name, terms, loss in options:
            result = crossing(terms, loss, cap)
            if result:
                n, floor = result
                plans[name].append(Plan(s, b, n, raw, floor))

        screened = screen_crossing(view, upper, debit, cap)
        if screened:
            n, floor, tight = screened
            plans["screen"].append(Plan(s, b, n, raw, floor))
            if tight:
                monotone.add((s, b))

    def order(p):
        return p.terms, p.n, p.slots

    for name, feasible in plans.items():
        print(name, len(feasible))
        if not feasible:
            continue
        for key, metric in (("terms", order), ("starts", lambda p: (p.n, order(p))),
                            ("tags", lambda p: (p.slots, order(p)))):
            p = min(feasible, key=metric)
            coins = p.n*(2*K-D_BITS-p.s-p.b-2)
            print(key, "s,b,n,raw,tags,terms,floor,coins", p.s, p.b, p.n, p.per_grid,
                  p.slots, p.terms, float(p.floor), coins)
            print("A,U,B,f,mixed,late", details[p.s, p.b], "screen monotone", (p.s, p.b) in monotone)
            assert p.slots <= ORDER and p.floor >= F(503, 1000)
    return min(plans["screen"], key=order)


def joint_laws():
    # Entries give prime count, false count and the number of late false marks.
    labels = ((0, 0, 0), (1, 0, 0), (2, 0, 0), (3, 0, 0), (0, 1, 0),
              (0, 1, 1), (0, 2, 0), (1, 1, 0), (1, 1, 1), (2, 1, 0))
    checked = 0
    for active in combinations_with_replacement(labels[1:], 4):
        law = Counter(active)
        law[labels[0]] = 12
        mean, pair, false, mixed, late = (
            F(sum(fn(z, f, l) for z, f, l in active), 16)
            for fn in (lambda z,f,l: z, lambda z,f,l: z*(z-1), lambda z,f,l: f,
                       lambda z,f,l: z*f, lambda z,f,l: l))
        if not mean:
            continue
        t = mean-1+F(sum(count for (z, _, _), count in law.items() if not z), 16)
        assert 0 <= t <= pair/2
        if pair:
            left = min(PARTS-1, int(2*PARTS*t/pair))*pair/(2*PARTS)
            right = left+pair/(2*PARTS)
        else:
            left = right = F(0)
        x, extra, single, both = screened_terms(mean, mean, pair, false, mixed, late, left, right)
        if x <= 0:
            continue
        poly = Counter({(0, 0, 0): 1})
        for n in range(1, 6):
            following = Counter()
            for (i, j, k), ways in poly.items():
                for (z, f, l), count in law.items():
                    if i+j+z+f <= 2:
                        following[i+z, j+f, k+l] += ways*count
            poly = following
            if n == 1 or n*(false-late) > x:
                continue
            exact = F(poly[1, 0, 0]+poly[2, 0, 0]+poly[1, 1, 0], 16**n)
            assert screen_floor((x, extra, single, both), n) <= exact
            clean = max(0, mean-pair/2-min(mixed, false))
            clean_bound = n*clean*x**(n-1)+n*(n-1)//2*single**2*x**(n-2)
            assert clean_bound <= F(poly[1, 0, 0]+poly[2, 0, 0], 16**n)
            checked += 1
    print("Joint occupancy checks", checked)


def samples(k, d, s):
    top, q = 1 << k, 1 << s
    stride, slope = top//q, 2*top
    series = factor(top//2-1)
    rows = {y: coefficients(series, y)[0] for y in range(top//4, top, 2) if y % 3}
    grids, wanted = [], {}
    for base, start in starts(k, d, s, 1, ()):
        intervals = certified_rows(top, stride, 2, base, start, 256)
        assert intervals is not None
        runs = []
        for j, row in enumerate(intervals):
            y = base+3*top//8*j
            for i in range(-2*q, 2*q):
                x = start+stride*i
                index = 2*(slope*y+x)
                count = rows[y][(x-1)//4]
                assert wanted.setdefault(index, count) == count
            for lo, hi in sorted(row):
                marks = []
                for i in range(lo, hi):
                    x = start+i*stride
                    norm = 2*y*y-x*x
                    mark = bool(x % 3 and multiplicities(x, y, norm)[0])
                    assert mark == bool(rows[y][(x-1)//4] % 2)
                    if mark:
                        marks.append(i-lo)
                    tail = x-top if i < 0 else x+top
                    assert tail*tail > 2*y*y
                pieces = sorted(row)
                touching = len(pieces) == 2 and pieces[0][1] == pieces[1][0]
                runs.append((slope*y+start+lo*stride-2, hi-lo, lo < 0, touching, marks))
        grids.append(runs)
    theta, _ = binary_terms(slope, 1, max(wanted))
    observed = sparse_product(theta, wanted)
    assert all(observed[index] == value for index, value in wanted.items())
    print("Size, draws, projected coefficients", k, len(grids), len(wanted))
    return grids, observed


def check_words(field, alpha, basis, k, d, s):
    grids, observed = samples(k, d, s)
    q = 1 << s
    stride = 1 << (k-s)
    root = field.power(alpha, 1 << (-(k-s) % field.degree))
    assert field.power(root, stride) == alpha
    rng = Random(36217)
    p = powers(field, alpha, 20*q)
    lookup = dict(enumerate(p))
    for i, weight in enumerate(powers(field, field.inverse(alpha), q+1)):
        lookup[-i] = weight
    # Independently expand (1+b/z)^(T-R) at its nonzero binary digits.
    factors = {0: 1}
    for j in range(k-s, k):
        jump, scalar = 1 << j, field.power(root, 1 << j)
        factors.update({i+jump: field.mul(v, scalar) for i, v in factors.items()})
    assert factors == {r*stride: p[r] for r in range(q)}
    counts = Counter()
    for trial in range(96):
        batch = [rng.randrange(len(grids)) for _ in range(1+trial % 4)]
        if trial % 5 == 0:
            batch[-1] = batch[0]
        direct, cursor, tags = 0, 0, set()
        both = {name: Counter() for name in ("signed", "merged", "wrong")}
        for index in batch:
            for start, length, negative, touching, marks in grids[index]:
                for offset in marks:
                    tag = lookup[cursor+offset]
                    tags.add(tag)
                    direct ^= tag
                shift = -q if negative else 0
                normal = (shift, shift+length)
                merged = normal
                if touching:
                    merged = (0, q) if negative else (length,)
                for mode, offsets in (("signed", normal), ("merged", merged), ("wrong", (0, length))):
                    for offset in offsets:
                        both[mode][start+stride*offset] ^= lookup[cursor+offset]
                cursor += length
        for mode, endpoints in both.items():
            answer = 0
            for e, weight in endpoints.items():
                for jump, power in factors.items():
                    if observed[2*(e+jump+2)] % 2:
                        answer ^= field.mul(weight, power)
            if mode != "wrong":
                assert answer == direct
            else:
                counts["wrong direction"] += answer != direct
        if len(tags) <= 2:
            assert decode(field, basis, direct) == tags
            counts["decoded"] += 1
        counts["words"] += 1
    assert counts["wrong direction"]
    print("Word comparison", dict(counts))


def replay(plan):
    field = Field(56)
    alpha = field.generator(ORDER)
    basis = artin_schreier_basis(field)
    check_words(field, alpha, basis, 7, 4, 3)
    check_words(field, alpha, basis, 9, 5, 4)
    points = (0, 1, plan.per_grid-1, plan.per_grid, plan.slots//2, plan.slots-1, ORDER-1)
    tags = {field.power(alpha, i) for i in points}
    assert len(tags) == len(points)
    tested = 0
    for size in range(3):
        for selected in combinations(tags, size):
            assert decode(field, basis, reduce(xor, selected, 0)) == set(selected)
            tested += 1
    print("Boundary decodes", tested)


if __name__ == "__main__":
    joint_laws()
    replay(compare())
