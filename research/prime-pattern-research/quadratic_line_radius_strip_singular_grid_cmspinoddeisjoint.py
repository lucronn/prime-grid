"""A checked real quadratic recovers a full signed, banded representation grid."""

from collections import Counter, defaultdict
from itertools import combinations, product
from math import isqrt
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn import (
    D_BITS, K, coordinates, dot, draw_valid, integer_kernel, minus, mul, plus,
    quotient, reconstruct, reduce_basis, round_basis, scale, system, wedge, weighted_sum,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeisproject import height_bounds, plants, prefix_length, products


def square_roots(value):
    """All integral square roots in the basis 1, epsilon = 1 + sqrt(2)."""
    a, b = sum(value), value[1]
    norm = a*a-2*b*b
    if a < 0 or norm < 0 or isqrt(norm)**2 != norm:
        return set()
    roots = set()
    for signed in {isqrt(norm), -isqrt(norm)}:
        x, y = isqrt((a+signed)//2), isqrt((a-signed)//4)
        for u, v in product({x, -x}, {y, -y}):
            candidate = (u-v, v)
            if mul(candidate, candidate) == value:
                roots.add(candidate)
    return roots


def theta(row, q, bands):
    i, j = row[-2:]
    return 4*bands*i-3*q*j, 3*q*j


def real_scale(row, coefficient):
    result = ()
    for i in range(0, 10, 2):
        result += mul(row[i:i+2], coefficient)
    return result


def joint_line(base, short, q, bands):
    """Return every possible linear tuple, or None for an unresolved projection."""
    if not any(any(row[:4]) for row in short):
        return {base[:4]}
    step = next(row for row in short if any(row[:4]))
    weight = theta(step, q, bands)
    if not any(weight):
        return None
    for row in short:
        if real_scale(row, weight) != real_scale(step, theta(row, q, bands)):
            return None

    # One moving coordinate and its relaxed square suffice.
    linear, square = (0, 4) if any(step[:2]) else (2, 8)
    z, dz = base[linear:linear+2], step[linear:linear+2]
    a = mul(dz, dz)
    b = minus(scale(2, mul(z, dz)), step[square:square+2])
    c = minus(mul(z, z), base[square:square+2])
    disc = minus(mul(b, b), scale(4, mul(a, c)))
    conjugate = (a[0]+2*a[1], -a[1])
    den = 2*mul(a, conjugate)[0]
    assert den
    answers = set()
    for root in square_roots(disc):
        numerator = mul(minus(root, b), conjugate)
        change = real_scale(step, numerator)
        if any(x % den for x in change):
            continue
        actual = plus(base[:10], quotient(change, den))
        if products(actual[:4]) == actual[4:]:
            answers.add(actual[:4])
    return answers


def algebra():
    values = set(product(range(-4, 5), repeat=2))
    squares = {mul(z, z) for z in product(range(-12, 13), repeat=2)}
    for value in values:
        assert bool(square_roots(value)) == (value in squares)
    for z in values:
        assert square_roots(mul(z, z)) == {z, scale(-1, z)}
    q, bands = 8, 2
    counts = Counter()
    for j, x, y in product((0, 1), range(-2, 3), range(-2, 3)):
        first = (x, y, 1, -2)
        slope = (1, -1, x, y) if j == 0 else (0, 0, -1, 2)
        solution = first+products(first)
        difference = theta((x, y), q, bands)
        second = plus(first, real_scale(slope+(0,)*6, difference)[:4])
        z, t = first[:2], first[2:]
        u, v = slope[:2], slope[2:]
        derivative = (scale(2, mul(z, u))+plus(mul(u, t), mul(z, v))+scale(2, mul(t, v)))
        motion = plus(slope+derivative, real_scale((0,)*4+products(slope), difference))
        rows = [real_scale(motion, theta(index, q, bands))+index for index in ((1, 0), (0, 1))]
        base = plus(solution+(0, 0), plus(scale(3, rows[0]), rows[1]))
        exact = {first, second}
        assert joint_line(base, rows, q, bands) == exact
        broken = [rows[0], plus(rows[1], (1,)+(0,)*11)]
        assert joint_line(base, broken, q, bands) is None
        counts[len(exact)] += 1
    print("Root controls, generated lines, rejected changes", len(values), dict(counts), sum(counts.values()))


def grid(point, k, d, l, s, b, stats):
    top, mod, q, bands = 1 << k, 1 << l, 1 << s, 1 << b
    step, stride = 3*top//(4*bands), top//q
    x, y, _ = coordinates(point)
    i, address = divmod(x, stride)
    j, phase = divmod(y-top//4, step)
    center = top//4+phase
    r = tuple(a % mod for a in point)
    w, u, v, det, columns, rhs = system(r, address, center, mod, stride)
    square = mul(det, det)
    shift = step//mod**2
    columns.append(mul(square, (-shift, -shift)))
    bounds = height_bounds(w, u, v, mod, top-1)
    size = max(1, 2*max(bounds))
    weights = [size*2*q]*4+[2*q]*6+[size**2, size**2*(2*q//bands)]

    def expand(row):
        return tuple(wt*x for wt, x in zip(weights, row))

    maximum = expand(bounds+products(bounds)+(2*q, bands))
    radius2 = dot(maximum, maximum)
    kernel, particular = integer_kernel(columns)
    reduced, normals, lengths = reduce_basis([expand(row) for row in kernel])
    count = prefix_length(lengths, 4*radius2)
    stats["reductions"] += 1
    stats["early "+str(count)] += 1
    short = [tuple(x//wt for wt, x in zip(weights, row)) for row in reduced[:count]]
    assert all(expand(row) == vec for row, vec in zip(short, reduced))

    def recover(target, addr):
        start = particular(target)
        if start is None:
            return set()
        out = round_basis(expand(start), reduced, normals, lengths)
        base = tuple(x//wt for wt, x in zip(weights, out))
        assert expand(base) == out and weighted_sum(columns, base) == target
        options = joint_line(base, short, q, bands)
        if options is None:
            return None
        found = set()
        for linear in options:
            candidate = reconstruct(w, u, v, det, mod, linear)
            if candidate is None or not draw_valid(candidate, k, d):
                continue
            xx, yy, _ = coordinates(candidate)
            row, rem = divmod(yy-center, step)
            if (not rem and 0 <= row < bands and xx % stride == addr
                    and tuple(a % mod for a in candidate) == r):
                found.add(candidate)
        return found

    result = recover(rhs, address)
    other = address ^ (stride//2)
    wrong_rhs = plus(rhs, mul(square, (0, (other-address)//mod**2)))
    alternate = recover(wrong_rhs, other)
    eta = quotient(minus(point, w), mod)
    linear = quotient(wedge(eta, v)+wedge(u, eta), mod)
    truth = linear+products(linear)+(i, j)
    assert weighted_sum(columns, truth) == rhs
    assert dot(expand(truth), expand(truth)) <= radius2
    if result is not None:
        assert point in result
        stats["certified"] += 1
    else:
        stats["unresolved"] += 1
    if alternate is not None:
        stats["toggle empty"] += not alternate
        stats["toggle hits"] += len(alternate)


def small_grid():
    mod, stride, step, q, bands = 4, 16, 48, 8, 2
    groups = defaultdict(list)
    pairs = [(a, b) for a, b in product(range(-13, 14), repeat=2)
             if a*a-a*b+b*b < 128]
    for left, right in product(pairs, repeat=2):
        point = left+right
        if draw_valid(point, 7, 4):
            x, y, _ = coordinates(point)
            r = tuple(z % mod for z in point)
            groups[r, x % stride, 32+(y-32) % step].append(point)
    stats = Counter()
    for (r, x0, y0), points in groups.items():
        if len(points) < 2:
            continue
        w, u, v, det, cols, rhs = system(r, x0, y0, mod, stride)
        cols.append(mul(mul(det, det), (-3, -3)))
        originals = []
        for point in points:
            x, y, _ = coordinates(point)
            eta = quotient(minus(point, w), mod)
            linear = quotient(wedge(eta, v)+wedge(u, eta), mod)
            row = linear+products(linear)+(x//stride, (y-y0)//step)
            assert weighted_sum(cols, row) == rhs
            originals.append(row)
        checked = set()
        for left, right in combinations(originals, 2):
            change = minus(right, left)
            i, j = change[-2:]
            kind = "height" if j else "address" if i else "same position"
            if kind in checked:
                continue
            checked.add(kind)
            stats[kind] += 1
            if not i and not j:
                assert joint_line(left, [change], q, bands) is None
                continue
            # Multiplication by 24 epsilon takes 8i + 24 sqrt(2) j to a legal pair.
            other = real_scale(change, (0, 24))+(24*i+144*j, 8*i+24*j)
            assert weighted_sum(cols, other) == (0, 0)
            assert i*other[-1] != j*other[-2]
            base = plus(left, plus(scale(3, change), other))
            assert joint_line(base, [change, other], q, bands) == {left[:4], right[:4]}
    print("Actual prefixes, tuples, chosen pairs", len(groups), sum(map(len, groups.values())), dict(stats))


def counts():
    gap = 5_530_000
    l = K//3-gap
    p = 3*gap//2+500
    enlarged = p+30000
    expected = 2*l-12*enlarged
    lower = expected-4100
    dual_exponent = lower+2*(30000-70)-2-4
    exceptional = expected+50000-dual_exponent
    assert expected == 27764 and exceptional == -5754
    theta_bound = (4*2**13+3*2**12)*2**24
    assert 10*(2*4*theta_bound*2**12)**2 < 2**140
    print("Low, prefix exponent, dual lower, exception, transfer", l, 2*l,
          dual_exponent, exceptional, exceptional+51)


if __name__ == "__main__":
    counts()
    algebra()
    small_grid()
    rng = Random(33106)
    for width in (384, 768, 1152):
        depth = 2*round(width*D_BITS/(2*K))
        samples = plants(rng, width)
        scaled = 2*round(width*5_530_000/(2*K))
        for gap in (scaled-4, scaled):
            stats = Counter()
            for sample, (s, b) in zip(samples, [(3, 1), (14, 3)]*2):
                grid(sample, width, depth, width//3-gap, s, b, stats)
            print("Width, gap", width, gap, dict(stats))
