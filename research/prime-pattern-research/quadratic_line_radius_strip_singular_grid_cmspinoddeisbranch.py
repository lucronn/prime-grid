"""Two affine sums for four sibling residues at a fixed relative norm."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate import (
    dot, lattice, real_multiple, rows, tangent,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole import coordinates, gradient


def add(first, second, scale=1):
    return tuple(a+scale*b for a, b in zip(first, second))


def reduce_vector(vector, modulus):
    return tuple(a % modulus for a in vector)


def derivative(point, step):
    return tuple(dot(row, step) for row in rows(point))


def pivot_table(r, basis, m):
    """A right inverse of the two rows using only their bottom two bits."""
    pivots = [i for i, v in enumerate(basis) if m in v]
    assert len(pivots) == 2
    table = {}
    for first, second in product(range(4), repeat=2):
        step = [0]*4
        step[pivots[0]], step[pivots[1]] = first, second
        table[reduce_vector(derivative(r, step), 4)] = tuple(step)
    assert len(table) == 16
    return table


def child_basis(r, a, basis, m, table):
    """Lift each nonpivot column once. All four children use this graph."""
    result = []
    for vector in basis:
        if m in vector:
            result.append([2*i for i in vector])
            continue
        first = derivative(r, vector)
        second = derivative(a, vector)
        rhs = tuple((f//m+s) % 2 for f, s in zip(first, second))
        lifted = add(vector, table[rhs], -m)
        result.append(list(reduce_vector(lifted, 2*m)))
    return result


def transitions(r, x, y, m):
    """Return four parent-coordinate origins, one child basis and controls."""
    a, basis = lattice(r, x, y, m)
    table = pivot_table(r, basis, m)
    common = child_basis(r, a, basis, m, table)
    base_x, base_y, _ = coordinates(add(r, a, m))
    residual = (base_x-x)//m**2, (base_y-y)//m**2
    origin = add(a, table[reduce_vector(residual, 4)], -m)
    steps = [real_multiple(r, 1, 0), real_multiple(r, 0, 1)]
    shifts = []
    for step in steps:
        change = add(derivative(a, step), coordinates(step)[:2])
        shifts.append(add(step, table[reduce_vector(change, 4)], -m))
    u, v = shifts
    carry = tuple(-m*i for i in table[0, 2])
    both = add(add(add(origin, u), v), carry)
    origins = (origin, add(origin, v), add(origin, u), both)
    return origins, common, a, steps, table, carry


def check_parent(r, x, y, m, stats):
    origins, common, a, steps, table, carry = transitions(r, x, y, m)
    stats["parents"] += 1
    bits = [reduce_vector(t, 2) for t in origins]
    assert len(set(bits)) == 4
    target_norm = 2*y*y-x*x
    base = add(r, bits[0], m)

    def in_child_period(vec):
        return all(v % 2 == 0 for v in vec) and tangent(base, [v//2 for v in vec], 2*m)

    assert not in_child_period(carry)
    assert in_child_period([2*v for v in carry])
    for first, second in product(range(4), repeat=2):
        difference = add(origins[first], origins[second], -1)
        assert in_child_period([2*v for v in difference]) == (first//2 == second//2)
    without_carry = add(origins[3], carry, -1)
    xx, yy, _ = coordinates(add(r, without_carry, m))
    assert ((xx-x) % (4*m*m), (yy-y) % (4*m*m)) == (0, 2*m*m)
    stats["omitted mixed carry errors"] += 1

    residuals = Counter()
    for index, (i, j) in enumerate(product(range(2), repeat=2)):
        b = bits[index]
        child = add(r, b, m)
        reference, fresh = lattice(child, x, y, 2*m)
        assert fresh == common
        assert in_child_period(add(origins[index], add(b, reference, 2), -1))
        stats["child solves"] += 1
        grad = gradient(child)
        low_norm = coordinates(child)[2]
        raw = add(add(a, steps[0], i), steps[1], j)
        for correction in table.values():
            t = add(raw, correction, m)
            assert reduce_vector(t, 2) == b
            s = tuple(v//2 for v in t)
            point = add(r, t, m)
            assert point == add(child, s, 2*m)
            xx, yy, norm = coordinates(point)
            assert (xx-x) % (m*m) == (yy-y) % (m*m) == 0
            residual = (xx-x)//(m*m) % 4, (yy-y)//(m*m) % 4
            residuals[residual] += 1
            assert (residual == (0, 0)) == in_child_period(add(t, origins[index], -1))
            raw_norm = low_norm + 4*m*dot(grad, s)
            corrected = raw_norm + 4*m*m*dot(grad, s)
            assert (norm-corrected) % (8*m*m) == 0
            assert ((norm-target_norm) % (8*m*m) == 0) == (residual[0] == 0)
            stats["unadjusted absolute errors"] += (norm-raw_norm) % (8*m*m) != 0
            stats["quotient classes"] += 1
    assert len(residuals) == 16 and set(residuals.values()) == {4}
    return bits


def exact_weights(m, x, y):
    """Enumerate the exact height via two binary forms, before any low split."""
    bound = isqrt(4*y//3)
    by_norm = defaultdict(list)
    for a, b in product(range(-bound, bound+1), repeat=2):
        n = a*a-a*b+b*b
        if n <= y:
            by_norm[n].append((a, b))
    counts = defaultdict(Counter)
    for n, first in by_norm.items():
        for (a, b), (c, d) in product(first, by_norm.get(y-n, ())):
            label = 2*a*c-a*d-b*c+2*b*d+y-2*n
            if label not in (x, x-4*m*m):
                continue
            z = a, b, c, d
            r = reduce_vector(z, m)
            bit = tuple(v//m % 2 for v in z)
            counts[r, label][bit] += 1
    return counts


def controls(level):
    m = 1 << level
    x, y = 2*m*m-3, 2*m*m+2
    for target in (x, x-4*m*m):
        assert (2*y*y-target*target+1) % (8*m*m) == 4*m*m
        assert target % 4 == 1 and y % 3 and target % 3
    weights = exact_weights(m, x, y)
    stats = Counter()
    witness = None
    for r in product(range(m), repeat=4):
        xx, yy, _ = coordinates(r)
        if (xx-x) % m or (yy-y) % m:
            continue
        bits = check_parent(r, x, y, m, stats)
        for target in (x, x-4*m*m):
            values = weights.pop((r, target), None)
            if values is None:
                continue
            assert set(values) <= set(bits)
            vector = tuple(values[b] for b in bits)
            stats["exact tuples"] += sum(vector)
            if sum(vector) % 2 and witness is None:
                witness = r, target, vector
    assert not weights
    assert stats["parents"] == 3*m*m//2
    print("l", level, dict(stats), "odd example", witness)
    return witness is not None


if __name__ == "__main__":
    for levels in ((2, 3), (4, 5)):
        examples = [controls(level) for level in levels]
        assert any(examples)
