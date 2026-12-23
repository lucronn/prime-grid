"""Checked cubic moment equations for one signed integer representation row."""

from collections import Counter
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn import (
    D_BITS, K, coordinates, draw_valid, dot, integer_kernel, minus, mul, plus,
    quotient, reconstruct, reduce_basis, round_basis, scale, system, wedge, weighted_sum,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeisproject import (
    height_bounds, plants, prefix_length, products, projected_rank, solve,
)


def moments(linear, slot):
    z, t = linear[:2], linear[2:]
    p, h, f = mul(z, z), mul(z, t), mul(t, t)
    cubic = mul(z, p)+mul(t, p)+mul(t, h)+mul(t, f)
    result = linear+products(linear)+cubic
    if slot is not None:
        result += (slot,)+scale(slot, linear)
    return result


def cubic_system(columns, rhs, fixed):
    """Assemble the coefficients of Q, z Q and t Q after moving the constant."""
    z, t, p, h, f = columns[:10:2]
    slot = columns[-1]
    if fixed is not None:
        rhs = minus(rhs, scale(fixed, slot))
    zero = (0, 0)
    neg = scale(-1, rhs)
    triples = [(z, neg, zero), (t, zero, neg),
               (p, z, zero), (h, t, z), (f, zero, t),
               (zero, p, zero), (zero, h, p), (zero, f, h), (zero, zero, f)]
    result = []

    def append_triple(a, b, c):
        result.append(a+b+c)
        result.append(mul(a, (0, 1))+mul(b, (0, 1))+mul(c, (0, 1)))

    for triple in triples:
        append_triple(*triple)
    if fixed is None:
        result.append(slot+zero+zero)
        append_triple(zero, slot, zero)
        append_triple(zero, zero, slot)
    return result, rhs+zero+zero


def attempt(r, x0, y, k, d, l, s, stats, point=None, fixed=None):
    mod, stride, q = 1 << l, 1 << (k-s), 1 << s
    w, u, v, det, columns, rhs = system(r, x0, y, mod, stride)
    matrix, target = cubic_system(columns, rhs, fixed)
    limits = height_bounds(w, u, v, mod, y)
    size = max(1, 2*max(limits))
    weights = [size**2*2*q]*4+[size*2*q]*6+[2*q]*8
    if fixed is None:
        weights += [size**3]+[size**2]*4

    def expand(row):
        assert len(row) == len(weights)
        return tuple(value*weight for value, weight in zip(row, weights))

    maximum = expand(moments(limits, 2*q if fixed is None else None))
    radius2 = dot(maximum, maximum)
    if point is not None:
        eta = quotient(minus(point, w), mod)
        linear = quotient(wedge(eta, v)+wedge(u, eta), mod)
        slot = coordinates(point)[0]//stride
        assert fixed is None or slot == fixed
        true = moments(linear, slot if fixed is None else None)
        assert weighted_sum(matrix, true) == target
        assert dot(expand(true), expand(true)) <= radius2
    kernel, particular = integer_kernel(matrix)
    assert len(kernel) == (17 if fixed is None else 12)
    stats["attempts"] += 1
    start = particular(target)
    if start is None:
        assert point is None
        stats["inconsistent"] += 1
        return
    reduced, normals, lengths = reduce_basis([expand(row) for row in kernel])
    stats["reductions"] += 1
    out = round_basis(expand(start), reduced, normals, lengths)
    answer = tuple(x//weight for x, weight in zip(out, weights))
    assert expand(answer) == out and weighted_sum(matrix, answer) == target
    count = prefix_length(lengths, 4*radius2)
    rank = projected_rank(reduced[:count])
    stats[count, rank] += 1
    candidate = reconstruct(w, u, v, det, mod, answer)
    if point is not None:
        delta = minus(expand(true), out)
        assert all(not dot(delta, vec) for vec in normals[count:])
        stats["rounded"] += candidate == point
    if rank:
        stats["unresolved"] += 1
        return
    valid = False
    if candidate is not None and draw_valid(candidate, k, d):
        x, yy, _ = coordinates(candidate)
        valid = (yy == y and x % stride == x0 and tuple(a % mod for a in candidate) == r
                 and (fixed is None or x//stride == fixed))
    if point is not None:
        assert valid and candidate == point
    stats["hit" if valid else "empty"] += 1


def replay(seed, widths, compare):
    rng = Random(seed)
    for k in widths:
        d = 2*round(k*D_BITS/(2*K))
        doubled = 4*round(k*2_819_000/(2*K))
        samples = plants(rng, k)
        selected = [samples[0]] if k == 1536 else [samples[0], samples[2]]
        for gap in ([doubled, 2*round(k/48)] if compare else [doubled]):
            l = k//3-gap
            joint, control, altered = Counter(), Counter(), Counter()
            for point in selected:
                x, y, _ = coordinates(point)
                slot, x0 = divmod(x, 1 << (k-2))
                r = tuple(a % (1 << l) for a in point)
                attempt(r, x0, y, k, d, l, 2, joint, point)
                if compare:
                    solve(r, x0, y, k, d, l, 2, control, [point])
                    attempt(r, x0 ^ (1 << (k-3)), y, k, d, l, 2, altered)
                else:
                    attempt(r, x0, y, k, d, l, 2, control, point, slot)
            print("K, gap, joint", k, gap, dict(joint))
            if compare:
                print("Quadratic certified", control["certified plants"], "toggle", dict(altered))
            else:
                print("Given slot", dict(control))


if __name__ == "__main__":
    replay(32419, (384, 768, 1536), False)
    replay(33103, (576, 1152), True)
