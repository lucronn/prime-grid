"""Sparse primary probes for the joint strike at 7 and 17."""

from functools import cache
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from flint import nmod_mat
from quadratic_line_radius_strip_singular_grid_cmspinoddactual import joint_row, multiply
from quadratic_line_radius_strip_singular_grid_cmspinoddcommute import (
    elements, insert, permutations, times,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddjoint import (
    SIZE, WIDTH, coupled, factorization, indicator_relation, minima, odd_order,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddskip import evaluate


@cache
def product_perms(p):
    return tuple([WIDTH*i+j for i in first for j in second]
                 for first, second in zip(permutations(7, p), permutations(17, p), strict=True))


def transpose_apply(perm, word):
    return sum(1 << perm[i] for i in elements(word))


@cache
def symmetry():
    s, t = product_perms(1)
    cycle = [s[t[i]] for i in range(SIZE)]
    projection = [(1 << i) ^ (1 << j) ^ (1 << cycle[j]) for i, j in enumerate(cycle)]
    bases = [{}, {}]
    for i, j in enumerate(t):
        if i <= j:
            word = (1 << i) | (1 << j)
            part = times(projection, word)
            insert(bases[0], part)
            insert(bases[1], word ^ part)
    return projection, bases


@cache
def columns(p):
    return tuple(sum_in_binary(1 << row for row in indices)
                 for indices in zip(*product_perms(p)))


def sum_in_binary(words):
    value = 0
    for w in words:
        value ^= w
    return value


def poly_columns(poly, p):
    matrix = columns(p)
    unit = [1 << i for i in range(SIZE)]
    previous = unit
    for j in range(poly.bit_length()-2, -1, -1):
        previous = [times(previous, v) for v in matrix]
        if poly >> j & 1:
            previous = [a ^ b for a, b in zip(previous, unit)]
    return previous


def divide(n, d):
    result = 0
    while n.bit_length() >= d.bit_length():
        step = n.bit_length()-d.bit_length()
        result ^= 1 << step
        n ^= d << step
    assert not n
    return result


def primary(poly, chain, factor):
    w = evaluate(divide(poly, factor), chain)
    assert transpose_apply(product_perms(1)[1], w) == w
    projection, bases = symmetry()
    w0 = times(projection, w)
    matrix = poly_columns(factor, 3)
    for j, target in enumerate((w0, w ^ w0)):
        if not target:
            continue
        assert not times(matrix, target)
        image = {}
        for v in bases[j].values():
            insert(image, times(matrix, v))
        nullity = len(bases[j])-len(image)
        print(hex(factor), j, "dimension, nullity, hamming",
              len(bases[j]), nullity, target.bit_count())
        yield j, target, nullity


def solve_scalar(orbit, row, slot):
    d = len(orbit)//2
    sequence = [(v >> slot) & 1 for v in orbit]
    hankel = nmod_mat([sequence[j:j+d] for j in range(d)], 2)
    rhs = nmod_mat([[(v & row).bit_count() % 2] for v in orbit[:d]], 2)
    assert hankel.rank() == d
    solution = hankel.solve(rhs)
    return sum(int(solution[i, 0]) << i for i in range(d))


def scalar_polynomial(h, factor):
    """First relation of the scalar 1,h,h^2,... in F2[z]/factor."""
    pivot = {}
    power = 1
    for i in range(factor.bit_length()):
        v, coeff = power, 1 << i
        while v:
            j = v.bit_length()-1
            if j not in pivot:
                pivot[j] = v, coeff
                break
            row, mask = pivot[j]
            v ^= row
            coeff ^= mask
        if not v:
            assert factorization(coeff) == [(coeff, 1)]
            return coeff
        power = multiply(power, h, factor)
    raise AssertionError("No dependence in the field")


def checked_orbits(poly, chain, slot):
    for g in (0x1cfd0b9, 0x7e481):
        d = g.bit_length()-1
        assert (g, 1) in factorization(poly)
        for part, target, nullity in primary(poly, chain, g):
            assert nullity == d
            orbit = [target]
            while len(orbit) < 2*d:
                orbit.append(coupled(3, orbit[-1]))
            assert not evaluate(g, orbit)
            for small in (11, 13):
                h = solve_scalar(orbit, columns(small)[slot], slot)
                for i in (0, 1, d-1):
                    assert evaluate(h, orbit[i:i+d]) == coupled(small, orbit[i])
            yield g, part, orbit


def second_row():
    source = Path(__file__).with_name("quadratic_line_radius_strip_singular_grid_cmspinoddsecond.c")
    with TemporaryDirectory() as work:
        binary = Path(work)/"second"
        run(["clang", "-O3", "-std=c11", "-Wall", "-Wextra", "-o", binary, source], check=True)
        for p in (3, 11, 13):
            assert int(check_output([binary, str(p)]), 16) == columns(p)[3]
        return int(check_output([binary, "1048589"]), 16)


def replay():
    slot = 1
    poly, chain = indicator_relation(3)
    probes = list(checked_orbits(poly, chain, slot))
    assert len(probes) == 4
    row = joint_row(ordinal=slot)
    assert row.bit_count() == 1910
    check = second_row()
    assert check.bit_count() == 1874
    constraints = set()
    for g, part, orbit in probes:
        h = solve_scalar(orbit, row, slot)
        assert h == solve_scalar(orbit, check, 3)
        minimal = scalar_polynomial(h, g)
        constraints.add((minimal, 1))
        print("Probe, part, scalar, minpoly, order",
              hex(g), part, hex(h), hex(minimal), odd_order(minimal))
    periods = minima(constraints)
    assert periods == (4398063550465, 4398063550465, 2164126775264)
    print("Necessary minima on tested factors, struck, both, plain", periods)


if __name__ == "__main__":
    replay()
