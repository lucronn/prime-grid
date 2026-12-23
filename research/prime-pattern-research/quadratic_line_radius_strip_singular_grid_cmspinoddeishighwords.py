"""The remaining norm and height characters at a fixed low pair."""

from collections import Counter
from itertools import combinations, product
from random import Random

import numpy as np
from flint import fmpz_mat

from quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn import (
    D_BITS, K, closest, coordinates, dot, lattice, plant, plus, quotient, scale,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeiscompletion import squared_sum
from quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate import rows
from quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace import combination
from quadratic_line_radius_strip_singular_grid_cmspinoddeistoggle import mul
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole import trace_dual


def exponents(j, v, margin=16_000):
    l = 49_966_882
    side = 8_295_500-margin
    h = D_BITS-2*l+v
    assert side < j < h < l and h+2 < 1 << 24
    assert 2*l+j <= D_BITS and D_BITS+v < K-24
    relative = 2*h+j+100-4*side
    tuples = 2*K-D_BITS-4*l-j-v
    grids = tuples+2*l-1
    print("j, v, modulus, Fourier error, tuples, completions before s+b", j, v, h,
          relative, tuples, grids)
    return relative


def increments(point, l, modulus):
    m = 1 << l
    x, y, _ = coordinates(point)
    r = tuple(z % m for z in point)
    offset, raw = lattice(r, x, y, m)
    w, scaled, _ = closest(plus(r, scale(m, offset)), [scale(m, row) for row in raw])
    basis = [quotient(row, m) for row in scaled]
    xx, yy, norm = coordinates(w)
    dx, dy = rows(w)
    first, second = [quotient(tuple(dot(row, b) for b in basis), m) for row in (dx, dy)]
    delta = mul((1, 2, 0, 0), r)
    inv = scale(pow(coordinates(delta)[2], -1, m), trace_dual(delta))
    shifts = [tuple(map(int, row)) for row in (m*fmpz_mat(basis).inv()).tolist()]
    for j, vec in enumerate(shifts):
        assert combination(basis, vec) == tuple(m*int(j == i) for i in range(4))
    origin = (1, 2, 0, 2)
    points = list(product(range(modulus), repeat=4))
    images, phi, height = [], [], []
    for n in points:
        vector = plus(origin, scale(3, n))
        eta = combination(basis, vector)
        a, b, c, d = mul(eta, inv)
        assert b % modulus == d % modulus == 0
        a, b = (a+c) % modulus, c % modulus
        images.append((a, b))
        x1, y1, n1 = coordinates(plus(w, scale(m, eta)))
        assert (x1-xx) % m**2 == (y1-yy) % m**2 == 0
        assert (n1-norm) % (2*m*m) == 0
        increment = (n1-norm)//(2*m*m)
        high = (y1-yy)//(m*m)
        diag, cross = a*a+2*b*b, 2*a*b
        predicted = 2*yy*dot(second, vector)-xx*dot(first, vector)+3*norm*diag
        assert (increment-predicted) % modulus == 0
        assert (high-dot(second, vector)-3*(yy*diag+xx*cross)) % modulus == 0
        phi.append(increment % modulus)
        height.append(high % modulus)
    assert len(set(images)) == modulus**2
    assert Counter(zip(phi, height)) == Counter({p: modulus**2 for p in product(range(modulus), repeat=2)})
    vectors = np.array(points, dtype=np.int64)
    outputs = np.array([phi, height], dtype=np.int64).T
    derivatives = []
    for shift in shifts:
        shifted = (vectors+shift) % modulus
        index = np.ravel_multi_index(shifted.T, (modulus,)*4)
        diff = (outputs[index]-outputs) % modulus
        assert np.all(diff == diff[0])
        derivatives.append(tuple(map(int, diff[0])))
    i, j = next((i, j) for i, j in combinations(range(4), 2)
                if (derivatives[i][0]*derivatives[j][1]-derivatives[i][1]*derivatives[j][0]) % 2)
    return vectors, outputs, shifts[i], shifts[j], derivatives[i], derivatives[j], xx, yy, norm


def characters(point, l, modulus):
    vectors, outputs, u, v, du, dv, x, y, norm = increments(point, l, modulus)
    dual = {}
    for h, k in product(range(modulus), repeat=2):
        key = (dot(du, (h, k)) % modulus, dot(dv, (h, k)) % modulus)
        assert key not in dual
        dual[key] = h, k
    stats = Counter()
    tested = set()
    for xi in product(range(modulus), repeat=4):
        h, k = dual[dot(u, xi) % modulus, dot(v, xi) % modulus]
        if not (h % 2 or k % 2):
            continue
        tested.add((h, k))
        a, b = h*norm+k*y, k*x
        assert (2*a*a-b*b) % 4
        size = squared_sum(outputs @ (h, k)-vectors @ xi, modulus)
        assert size <= 8*modulus**6
        stats["zero" if size == 0 else "nonzero"] += 1
        if not k % 2:
            # Restricting the second conductor to N/2 fixes one coordinate modulo two.
            direction = tuple(du[0]*t-dv[0]*s for s, t in zip(u, v))
            assert any(value % 2 for value in direction)
            assert dot(direction, xi) % 2 == 0
            stats["shorter"] += 1
    assert len(tested) == 3*modulus**2//4
    print("Low, modulus, primitive pairs, compatible shifts", l, modulus, len(tested), dict(stats))


def words(k, d, s, b, l, j, v):
    top, target = 1 << k, 1 << d
    stride, step = top >> s, 3*top//(4 << b)
    known = 1 << (2*l+j)
    word_mod = 1 << v
    sizes = Counter()
    positions = 0

    def above(x, y):
        value, rem = divmod(2*y*y-x*x+1-target, 2*target)
        assert rem == 0
        return value % word_mod

    for base in range(top//4, top//4+step, 2):
        if base % 3 == 0:
            continue
        root = next(a for a in range(1, target, 4) if (2*base**2-a*a+1-target) % (2*target) == 0)
        for x0 in range(root, stride, target):
            word = above(x0, base)
            sizes[base % known, word] += 1
            for row in range(1 << b):
                y = base+row*step
                assert y % known == base % known
                for i in range(-(2 << s), 2 << s):
                    x = x0+stride*i
                    assert above(x, y) == word
                    positions += 1
    assert len(sizes) == known*word_mod//2 and len(set(sizes.values())) == 1
    print("Grid width, classes, per class, positions", k, len(sizes), min(sizes.values()), positions)


def scaled_area(x0, x1, y0, y1):
    """Coefficients of 2 sqrt(2) times the clipped area in 1, sqrt(2)."""
    if x1 <= 0:
        x0, x1 = -x1, -x0
    assert 0 <= x0 < x1 and 0 < y0 < y1
    a = b = 0
    for x, y, sign in ((x0, y1, 1), (x0, y0, -1), (x1, y1, -1), (x1, y0, 1)):
        if 2*y*y > x*x:
            a += sign*(2*y*y+x*x)
            b -= sign*2*x*y
    return a, b


def leading():
    residues = Counter()
    for row in product(range(3), repeat=4):
        x, y, _ = coordinates(row)
        residues[x % 3, y % 3] += 1
    assert residues[0, 0] == 9 and len(residues) == 5
    assert all(residues[key] == 18 for key in product((1, 2), repeat=2))
    # Rational coordinates in 1, sqrt(2) for the two embeddings of epsilon.
    plus_unit, minus_unit = (1, 1), (1, -1)

    def real_product(u, v):
        return u[0]*v[0]+2*u[1]*v[1], u[0]*v[1]+u[1]*v[0]

    # The coefficient-pair map has two identical Vandermonde blocks.
    difference = tuple(a-b for a, b in zip(plus_unit, minus_unit))
    vandermonde = real_product(difference, difference)
    assert vandermonde == (8, 0) and 3*vandermonde[0] == 4*6
    # Jacobian of R+ = y + epsilon+ (x+y), and similarly for R-.
    first = real_product(plus_unit, plus((1, 0), minus_unit))
    second = real_product(minus_unit, plus((1, 0), plus_unit))
    jacobian = tuple(a-b for a, b in zip(first, second))
    assert jacobian == (0, 2)
    top, target, stride, step = 8192, 32, 1024, 3072
    xwidth, ywidth = stride//4, step//4
    groups = Counter()
    for y in range(top//4, top//4+step, 2):
        if y % 3 == 0:
            continue
        root = next(x for x in range(1, target, 4)
                    if (2*y*y-x*x+1-target) % (2*target) == 0)
        for x in range(root, stride, target):
            above = (2*y*y-x*x+1-target)//(2*target) % 2
            key = (y % 32, above, x//xwidth, (y-top//4)//ywidth, x % 3, y % 3)
            groups[key] += 1
    assert len(groups) == 16*2*4*4*3*2
    count_y = ywidth//(3*32)
    ratio_x = xwidth//(2*target)
    assert all(size in (count_y*(ratio_x//3), count_y*((ratio_x+2)//3))
               for size in groups.values())
    total = (0, 0)
    areas = Counter()
    for i, j, high_x, high_y in product(range(-16, 16), range(2), range(4), range(4)):
        x = i*stride+high_x*xwidth
        y = top//4+j*step+high_y*ywidth
        cell = scaled_area(x, x+xwidth, y, y+ywidth)
        total = plus(total, cell)
        if cell == (0, 0):
            areas["empty"] += 1
        elif cell == (0, 2*xwidth*ywidth):
            areas["full"] += 1
        else:
            areas["edge"] += 1
    assert total == (15*top**2//4, 0)
    print("Leading words, starts, class sizes, rectangles", len(groups), sum(groups.values()),
          dict(Counter(groups.values())), dict(areas))


if __name__ == "__main__":
    assert exponents(9_000_000, 300_000) == -404136
    assert exponents(9_500_000, 300_000) > 0
    assert exponents(9_000_000, 300_000, 98_000) == -76136
    rng = Random(34107)
    for low in (5, 8):
        sample = plant(rng, 6*low, low+2)
        for order in (4, 8):
            characters(sample, low, order)
    words(11, 5, 3, 1, 2, 1, 2)
    words(13, 7, 4, 2, 2, 3, 2)
    leading()
