"""Use the two linear combinations of product residuals before solving a square."""

from collections import Counter
from itertools import product
from random import Random
from unittest.mock import patch

import quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint as joint
from quadratic_line_radius_strip_singular_grid_cmspinoddeisjoint import (
    D_BITS, K, coordinates, draw_valid, joint_line, minus, mul, plants, plus,
    products, quotient, real_scale, reconstruct, scale, system, theta, wedge, weighted_sum,
)


def conjugate(x):
    return x[0]+2*x[1], -x[1]


def exact_point(base, step, numerator, denominator):
    """Divide in the field, then require all five changed entries to be integral."""
    inverse = conjugate(denominator)
    divisor, zero = mul(denominator, inverse)
    assert divisor and not zero
    change = real_scale(step, mul(numerator, inverse))
    if any(x % divisor for x in change):
        return set()
    row = plus(base[:10], quotient(change, divisor))
    if products(row[:4]) != row[4:]:
        return set()
    return {row[:4]}


def scalar_line(base, short, q, bands):
    """A set is a checked result. None means the line needs further work."""
    step = next((row for row in short if any(row[:4])), None)
    if step is None:
        return {base[:4]}, "fixed"
    weight = theta(step, q, bands)
    if not any(weight) or any(real_scale(row, weight) != real_scale(step, theta(row, q, bands))
                              for row in short):
        return None, "unresolved projection"

    z, t, p, h, f = (base[i:i+2] for i in range(0, 10, 2))
    a, b, c, e, g = (step[i:i+2] for i in range(0, 10, 2))
    if not any(a):
        z, t, p, f = t, z, f, p
        a, b, c, g = b, a, g, c
    cross = minus(mul(a, t), mul(b, z))
    first = plus(mul(a, minus(cross, e)), mul(b, c))
    second = minus(mul(b, plus(cross, e)), mul(a, g))
    square = minus(mul(z, z), p)
    mixed = minus(mul(z, t), h)
    other = minus(mul(t, t), f)
    first0 = minus(mul(a, mixed), mul(b, square))
    second0 = minus(mul(a, other), mul(b, mixed))
    if any(first):
        return exact_point(base, step, scale(-1, first0), first), "first"
    if any(second):
        return exact_point(base, step, scale(-1, second0), second), "second"
    if any(first0+second0):
        return set(), "inconsistent"
    derivative = minus(scale(2, mul(z, a)), c)
    leading = mul(a, a)
    if mul(derivative, derivative) == scale(4, mul(leading, square)):
        return exact_point(base, step, scale(-1, derivative), scale(2, leading)), "double"
    return None, "unresolved square"


def synthetic():
    q, bands = 8, 2
    stats = Counter()
    for x, y in product(range(-1, 2), repeat=2):
        for swapped in (False, True):
            z, t = (x, y), (1, -2)
            a, b = (1, -1), ((0, 0) if swapped else (x, y))
            linear = t+z if swapped else z+t
            true = linear+products(linear)+(0, 0)
            derivative = (scale(2, mul(z, a))+plus(mul(z, b), mul(t, a))+scale(2, mul(t, b)))
            for kind, extra in (("first", (0, 0, 1, 0, 0, 0)),
                                ("second", (0, 0, 0, 0, 1, 0)),
                                ("double", (0,)*6),
                                ("unresolved square", products(a+b))):
                c, e, f = (plus(derivative, extra)[j:j+2] for j in (0, 2, 4))
                line = b+a+f+e+c if swapped else a+b+c+e+f
                rows = [real_scale(line, theta(index, q, bands))+index for index in ((1, 0), (0, 1))]
                base = plus(true, plus(rows[0], scale(3, rows[1])))
                answer, reason = scalar_line(base, rows, q, bands)
                old = joint_line(base, rows, q, bands)
                assert linear in old and reason == kind
                if answer is None:
                    assert len(old) == 2
                else:
                    assert answer == old == {linear}
                stats[reason] += 1
                broken = [rows[0], plus(rows[1], (1,)+(0,)*11)]
                assert scalar_line(base, broken, q, bands)[0] is None
                assert joint_line(base, broken, q, bands) is None
                stats["broken"] += 1
                if kind == "double":
                    wrong = plus(base, (0,)*6+(1,)+(0,)*5)
                    assert scalar_line(wrong, rows, q, bands) == (set(), "inconsistent")
                    assert joint_line(wrong, rows, q, bands) == set()
                    stats["inconsistent"] += 1
    print("Synthetic cases", dict(stats))


def honest():
    rng = Random(33112)
    q, bands = 8, 2
    for k in (96, 192):
        depth = 2*round(k*D_BITS/(2*K))
        mod = 1 << (k//3-2)
        stride, step = (1 << k)//q, 3*(1 << k)//(4*bands)
        stats = Counter()
        for point in plants(rng, k):
            assert draw_valid(point, k, depth)
            x, y, _ = coordinates(point)
            i, x0 = divmod(x, stride)
            j, phase = divmod(y-(1 << (k-2)), step)
            y0 = (1 << (k-2))+phase
            r = tuple(a % mod for a in point)
            w, u, v, det, columns, rhs = system(r, x0, y0, mod, stride)
            offset = step//mod**2
            columns.append(mul(mul(det, det), (-offset, -offset)))
            eta = quotient(minus(point, w), mod)
            linear = quotient(wedge(eta, v)+wedge(u, eta), mod)
            true = linear+products(linear)+(i, j)
            assert weighted_sum(columns, true) == rhs

            # Set dz=1 and di=1, solve for dp using the square column, clear denominators.
            pivot = columns[4]
            norm, zero = mul(pivot, conjugate(pivot))
            assert norm and not zero
            dp = mul(conjugate(pivot), scale(-1, plus(columns[0], columns[10])))
            direction = (norm, 0, 0, 0)+dp+(0,)*4
            rows = [direction+(norm, 0), real_scale(direction, (-3, 3))+(0, norm)]
            assert all(weighted_sum(columns, row) == (0, 0) for row in rows)
            base = plus(true, plus(scale(3, rows[0]), rows[1]))
            assert weighted_sum(columns, base) == rhs
            answer, reason = scalar_line(base, rows, q, bands)
            assert answer == joint_line(base, rows, q, bands) == {linear}
            assert reconstruct(w, u, v, det, mod, next(iter(answer))) == point
            stats[reason] += 1
        print("Signed full equations", k, dict(stats))


def secants():
    saved = {}
    stats = Counter()
    for point in product(range(-5, 6), repeat=4):
        if not draw_valid(point, 7, 4):
            continue
        x, y, _ = coordinates(point)
        r = tuple(a % 4 for a in point)
        key = r, x % 16, 32+(y-32) % 48
        first = saved.setdefault(key, point)
        xx, yy, _ = coordinates(first)
        if (xx, yy) == (x, y):
            continue
        _, x0, y0 = key
        w, u, v, det, cols, rhs = system(r, x0, y0, 4, 16)
        cols.append(mul(mul(det, det), (-3, -3)))

        def encode(z):
            a, b, _ = coordinates(z)
            eta = quotient(minus(z, w), 4)
            linear = quotient(wedge(eta, v)+wedge(u, eta), 4)
            row = linear+products(linear)+(a//16, (b-y0)//48)
            assert weighted_sum(cols, row) == rhs
            return row

        left, right = encode(first), encode(point)
        move = minus(right, left)
        base = plus(left, scale(3, move))
        assert joint_line(base, [move], 8, 2) == {left[:4], right[:4]}
        assert scalar_line(base, [move], 8, 2) == (None, "unresolved square")
        stats["distinct slots"] += 1
        if stats["distinct slots"] == 8:
            break
    assert stats["distinct slots"] == 8
    print("Tiny genuine secants", dict(stats))


def retained():
    """Reuse the joint replay's exact reduction, support, rounding and validation."""
    rng = Random(33113)
    counts = Counter()
    calls = []

    def compare(base, short, q, bands):
        answer, reason = scalar_line(base, short, q, bands)
        reference = joint_line(base, short, q, bands)
        assert answer == reference or reason == "unresolved square"
        counts[reason] += 1
        calls.append((len(short), reason))
        return answer

    for k in (192, 384):
        depth = 2*round(k*D_BITS/(2*K))
        scaled = 2*round(k*5530000/(2*K))
        points = plants(rng, k)[::2]
        stats = Counter()
        with patch.object(joint, "joint_line", compare):
            for gap in range(scaled-3, scaled):
                for point in points:
                    joint.grid(point, k, depth, k//3-gap, 3, 1, stats)
        print("Complete joint reductions", k, dict(stats))
    print("Retained-row results including high toggles", dict(counts))
    rng = Random(33114)
    stats = Counter()
    with patch.object(joint, "joint_line", compare):
        for k in (198, 204, 210, 216, 222, 228):
            depth = 2*round(k*D_BITS/(2*K))
            for point in plants(rng, k):
                start = len(calls)
                joint.grid(point, k, depth, k//3-4, 3, 1, stats)
                if calls[start][1] in ("first", "second", "double"):
                    print("Moving control", k, calls[start:], dict(stats))
                    return
    print("Transition without moving certification", dict(stats))


def price():
    l, p = K//3-5530000, 8295500
    exponent = 4*l+2*p-(2*K-D_BITS-24-2)+12
    assert exponent == -5032080
    print("Additional plan failure exponent", exponent)


if __name__ == "__main__":
    price()
    synthetic()
    honest()
    secants()
    retained()
