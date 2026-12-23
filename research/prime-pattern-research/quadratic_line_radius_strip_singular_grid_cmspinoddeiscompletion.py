"""Two radical directions in the remaining absolute norm of a tangent lift."""

from collections import Counter
from itertools import combinations, product
from random import Random

import numpy as np
from flint import fmpz_mat

from quadratic_line_radius_strip_singular_grid_cmspinoddeisbatch import check_plant
from quadratic_line_radius_strip_singular_grid_cmspinoddeiscolumn import (
    D_BITS, K, closest, coordinates, dot, gradient, lattice, plant, plus, quotient, scale,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddeisonetrace import combination
from quadratic_line_radius_strip_singular_grid_cmspinoddeisproject import plants
from quadratic_line_radius_strip_singular_grid_cmspinoddeistoggle import mul
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswhole import trace_dual


def exponents(c):
    l = K//3-c
    p = 3*c//2+500
    high = D_BITS-2*l
    side = p-820
    assert c % 2 == 0 and 0 < side < high < l and high+2 < 1 << 24
    error = 2*high-3*side+75
    assert error < -400000
    transfer = 4*l+4*(p-497)+1-high-(2*K-D_BITS-24-2)+12
    assert transfer == 51
    print("Gap, low, P, M bits, side bits, error, transfer", c, l, p, high, side, error, transfer)
    if c in (5_530_000, 5_638_000):
        return
    j = 2*p+1500
    t = l-j
    v = K//2-l+2
    assert v < t-5 and p+400+l//2 < l-3
    direction = 17+4*v-3*t
    uniform = 12*p+2309-l
    hit = 3*l+16*p+301-high-(2*K-D_BITS-24-2)+12
    assert hit == 19*c-K//3+8339
    print("Direction, uniform, actual, prefix exponent", direction, uniform, hit, 2*l)
    return max(direction, uniform, hit)


def squared_sum(exponents, modulus):
    """Compute the integer squared magnitude via the cyclotomic relation at two."""
    histogram = np.bincount(exponents % modulus, minlength=modulus)
    cyclic = [int(histogram @ np.roll(histogram, j)) for j in range(modulus)]
    half = modulus//2
    assert cyclic[1:half] == cyclic[half+1:]
    return cyclic[0]-cyclic[half]


def control(point, l, modulus):
    m = 1 << l
    x, y, _ = coordinates(point)
    r = tuple(a % m for a in point)
    offset, basis = lattice(r, x, y, m)
    w, scaled, _ = closest(plus(r, scale(m, offset)), [scale(m, row) for row in basis])
    basis = [quotient(row, m) for row in scaled]
    xw, yw, hw = coordinates(w)
    linear = tuple(dot(gradient(w), row)//m for row in basis)
    assert all(dot(gradient(w), row) % m == 0 for row in basis)

    # Express m times each ambient coordinate vector in the reduced basis.
    matrix = fmpz_mat(basis)
    radical = [tuple(map(int, row)) for row in (m*matrix.inv()).tolist()]
    for j, coeffs in enumerate(radical):
        assert combination(basis, coeffs) == tuple(m*int(j == i) for i in range(4))
        assert dot(linear, coeffs) == gradient(w)[j]
    u = next(row for row in radical if dot(row, linear) % 2)
    v = next(row for row in radical if any((u[i]*row[j]-u[j]*row[i]) % 2
                                            for i, j in combinations(range(4), 2)))
    delta_r = mul((1, 2, 0, 0), r)
    inverse = scale(pow(coordinates(delta_r)[2], -1, m), trace_dual(delta_r))
    vectors = list(product(range(modulus), repeat=4))
    values, images, polar = [], set(), []
    for coeffs in vectors:
        eta = combination(basis, coeffs)
        a, b, c, d = mul(eta, inverse)
        assert b % m == d % m == 0
        a, b = (a+c) % modulus, c % modulus
        images.add((a, b))
        xx, yy, _ = coordinates(eta)
        quad = 2*yw*yy-xw*xx
        assert (quad+3*(a*a+2*b*b)) % modulus == 0
        raw = coordinates(plus(w, scale(m, eta)))[2]-hw
        value, rem = divmod(raw, 2*m*m)
        assert not rem and (value-dot(linear, coeffs)-quad) % modulus == 0
        values.append(value % modulus)
        if (2*a) % modulus == (4*b) % modulus == 0:
            polar.append(coeffs)
    assert len(images) == modulus**2 and len(polar) == 8*modulus**2
    assert set(Counter(values).values()) == {modulus**3}
    points = np.array(vectors, dtype=np.int64)
    values = np.array(values, dtype=np.int64)
    for shift in (u, v):
        shifted = (points+shift) % modulus
        index = np.ravel_multi_index(shifted.T, (modulus,)*4)
        assert np.all((values[index]-values-dot(shift, linear)) % modulus == 0)
    frequencies = Counter()
    rejected = 0
    for xi in vectors:
        multiplier = dot(xi, u)*pow(dot(linear, u), -1, modulus) % modulus
        if multiplier % 2 == 0 or (dot(xi, v)-multiplier*dot(linear, v)) % modulus:
            if rejected < 12:
                assert squared_sum(values-points @ xi, modulus) == 0
                rejected += 1
            continue
        size = squared_sum(multiplier*values-points @ xi, modulus)
        assert size in (0, len(polar)*modulus**4)
        frequencies[size] += 1
    assert sum(frequencies.values()) == modulus**3//2
    assert frequencies[0] and frequencies[len(polar)*modulus**4]
    print("Low, modulus, points, radical, squared sums, incompatible", l, modulus,
          len(values), len(polar), dict(frequencies), rejected)


def scaled():
    rng = Random(33105)
    for k in (768, 1152):
        d = 2*round(k*D_BITS/(2*K))
        l = k//3-2*round(k*2_920_430/(2*K))
        stats = Counter()
        for point, (s, b) in zip(plants(rng, k), [(14, 3), (17, 5)]*2):
            check_plant(point, k, d, l, s, b, stats, False)
        print("Grid plants", k, d, l, dict(stats))


if __name__ == "__main__":
    assert exponents(2_920_430) == -373
    assert exponents(2_920_450) > 0
    exponents(5_530_000)
    exponents(5_638_000)
    rng = Random(33104)
    for low in (5, 8):
        sample = plant(rng, 6*low, low+2)
        for order in (4, 8):
            control(sample, low, order)
    scaled()
