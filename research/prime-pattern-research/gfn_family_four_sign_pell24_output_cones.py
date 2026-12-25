"""Primitive cones for homogeneous four-product rows with a free axis.

Remove the pivot and the axis. After rescaling by |t_i-t_h|/(t_i-P),
the other four coordinates lie on a positive plane spanned by two
signed words of mass at most three. Signs may be absorbed into words.
Emit exact lattice parameters followed by the no-axis triple masks.
"""
from itertools import combinations, product
from math import gcd, lcm

from gfn_family_four_sign_pell24_output_pressure import FIELDS, TAILS, masks
from gfn_family_four_sign_pell24_output_shared_types import primitive


def planes():
    words = [w for w in product(range(-2, 3), repeat=4)
             if sum(map(abs, w)) <= 3 and primitive(w) == w]
    unique = set()
    for a, b in combinations(words, 2):
        columns = list(zip(a, b, strict=True))
        if (0, 0) in columns:
            continue
        boundary = set()
        for x, y in columns:
            ray = primitive(tuple(x*j-y*i for i, j in columns))
            if ray and min(ray) >= 0:
                boundary.add(ray)
        if len(boundary) == 2:
            unique.add(tuple(sorted(boundary)))
    assert len(unique) == 145
    return sorted(unique)


def coefficients(p, h, axis, rays):
    indices = [i for i in range(6) if i not in (h, axis)]
    numerator = [abs(TAILS[i]-TAILS[h]) for i in indices]
    common = lcm(*numerator)
    factors = [(TAILS[i]-p)*(common//n) for i, n in zip(indices, numerator, strict=True)]
    u, v = (primitive(tuple(x*y for x, y in zip(r, factors, strict=True))) for r in rays)
    if sum(u) < sum(v):
        u, v = v, u
    # A plane containing an axis corresponds to a triple with two free
    # tail slots. Omit only the lower free index to avoid double counts.
    for ray in (u, v):
        if ray.count(0) == 3 and indices[ray.index(1)] < axis:
            return None
    g = gcd(*(u[i]*v[j]-u[j]*v[i] for i, j in combinations(range(4), 2)))
    c = next(k for k in range(g) if all((x+k*y) % g == 0 for x, y in zip(u, v, strict=True)))
    assert max(*u, *v, g) < 10**7
    return g, c, *u, *v


def main():
    rows = planes()
    for f, p in enumerate(FIELDS):
        for h in range(6):
            for axis in range(6):
                if h == axis:
                    continue
                for rays in rows:
                    parameters = coefficients(p, h, axis, rays)
                    if parameters:
                        print(f, h, axis, *parameters)
    print(-1)
    for mask, steps in masks(3):
        print(mask, *steps)


if __name__ == "__main__":
    main()
