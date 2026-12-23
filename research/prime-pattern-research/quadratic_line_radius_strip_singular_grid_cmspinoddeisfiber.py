"""Exact fixed-target tangent fibers and sign orbits in the low shell."""

from collections import defaultdict
from itertools import product

from flint import fmpz_mat

from quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn import by_real, coordinates, lattice, mul, rows
from quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace import good_residues


def verify(l):
    mod = 1 << l
    roots = [z for z in product(range(mod), repeat=2)
             if tuple(a % mod for a in mul(z, z)) == (1, 0)]
    predicted = {((sign+a*mod//2) % mod, b*mod//2)
                 for sign, a, b in product((-1, 1), (0, 1), (0, 1))}
    assert set(roots) == predicted and len(roots) == 8
    groups = defaultdict(lambda: defaultdict(set))
    for point in good_residues(l):
        x, y, _ = coordinates(point)
        _, basis = lattice(point, x, y, mod)
        key = tuple(rows(fmpz_mat(basis).hnf()))
        groups[x % mod, y % mod][key].add(point)
    assert len(groups) == mod//2
    counts = [0, 0, 0]
    for fibers in groups.values():
        assert len(fibers) == 3*mod**2//16
        for points in fibers.values():
            first = min(points)
            images = {tuple(a % mod for a in by_real(first, z)) for z in roots}
            signs = {min(r, tuple(-a % mod for a in r)) for r in points}
            assert len(signs) == 4 and len(points) == 8 and points == images
            counts[0] += len(points)
            counts[1] += len(signs)
            counts[2] += 1
    print("Low, targets, prefixes, sign pairs, fibers", l, len(groups), *counts)


if __name__ == "__main__":
    for width in (3, 4, 5):
        verify(width)
