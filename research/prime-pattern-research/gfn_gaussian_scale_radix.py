"""Real signed packing, Gaussian carry and fixed-input lift controls for the scale grid."""

from fractions import Fraction as F
from itertools import product
from math import exp, factorial, gcd, isqrt, prod
from random import Random

from flint import ctx, fmpz

from gfn_gaussian_norm import M, gaussian_power
from gfn_gaussian_scale import coordinates, scale_candidates, target_angles
from gfn_gaussian_scale_screen import H
from gfn_packing_floor import paired_counts

N = M//4
LENGTH = 2*N
DRAWS = 1 << 16
SIGNED = (584, 581, 579, 578, 575, 554, 549, 543, 528, 521, 483)


def fields():
    ceiling = ((1 << 33)-8)//(7*LENGTH)
    ks = [k for k in range(ceiling, 0, -1) if fmpz(k*LENGTH+1).is_prime()]
    assert tuple(ks[:11]) == SIGNED
    split = [k for k in ks if not k % 2][:11]
    assert len(split) == 11 and len(set(SIGNED) & set(split)) == 4
    roots = {}
    for k in set(SIGNED) | set(split):
        q = k*LENGTH+1
        g = next(t for t in range(2, 1000) if pow(t, (q-1)//2, q) == q-1)
        roots[q] = pow(g, k, q)
        assert pow(roots[q], LENGTH//2, q) == q-1
        if k in split:
            assert pow(pow(g, k//2, q), LENGTH, q) == q-1
    print("Signed and scalar-terminal cofactors", SIGNED, split)
    return {k*LENGTH+1: roots[k*LENGTH+1] for k in SIGNED}, prod(k*LENGTH+1 for k in split)


def moments(draws, radius):
    mean = F(2, draws**2)+16*radius**2/draws
    second = 2*(F(1, 4)+F(2, draws**2))**2+16*radius**4/draws
    return mean, second


def envelope(q_product, low, high):
    radius = 1+F(1, 2*DRAWS)
    mean, second = moments(DRAWS, radius)
    error = F(3*q_product, low**4*(low**2-1))+F(1, 1 << 19)
    assert error < radius-1
    incoming = 2*N*radius**2*(F(2, low**2)+F(1, low**4))
    assert incoming < F(1, 10**10)
    threshold = F(495, 1000)*q_product/high**4-4*radius**2-N*mean-F(1, 10**10)
    variance = 2*N*second
    amplitude = 2*(2*radius**2+mean)
    exponent = threshold**2/(2*variance+2*amplitude*threshold/3)
    assert threshold > 0
    print("CRT ratio min/max, T, variance, amplitude, exponent",
          q_product/high**4, q_product/low**4, *map(float, (threshold, variance, amplitude, exponent)))
    return exponent


def lift_checks(q_product, scalar_product, low, high):
    exponent = envelope(q_product, low, high)
    floor = F(72489, 1000)
    assert exponent > floor
    slots = 4*N*((1 << 20)+683)
    bound = slots/sum(floor**j/factorial(j) for j in range(151))
    assert bound < F(146, 10**21) < F(2, 10**11)
    print("Risk estimate and upper bound", slots*exp(-float(exponent)), float(bound))
    assert envelope(scalar_product, low, high) < 4


def moment_controls():
    # Coordinates in eighths, rotations in fifths, perturbations in 32nds.
    choices = {}
    for r in (0, 1, 4, 7):
        choices[r] = [tuple({r-8*((4*r+8*u+e)//32) for e in (-1, 0, 1)}) for u in range(4)]
    mean, second = moments(4, F(33, 32))
    ideal_second = 2*(F(1, 4)+F(2, 4**2))**2
    checks = 0
    unit = 5*8**2
    for parts in product(choices, repeat=4):
        samples = list(product(*(choices[r] for r in parts)))
        for cosine, sine in ((5, 0), (0, 5), (3, 4)):
            tails = [[], []]
            ideal = []
            for sets in samples:
                vals = [cosine*(a*c-b*d)-sine*(a*d+b*c) for a, b, c, d in product(*sets)]
                tails[0].append(max(vals))
                tails[1].append(-min(vals))
                # For this grid an ambiguity occurs on an exact floor tie.
                a, b, c, d = map(min, sets)
                ideal.append(cosine*(a*c-b*d)-sine*(a*d+b*c))
            assert abs(sum(ideal)) <= F(2, 4**2)*unit*len(samples)
            assert sum(x*x for x in ideal) <= ideal_second*unit**2*len(samples)
            for tail in tails:
                assert abs(sum(tail)) <= mean*unit*len(samples)
                assert sum(x*x for x in tail) <= second*unit**2*len(samples)
                checks += len(tail)
    print("Signed pair and draw checks", checks)


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def mul(x, y):
    return x[0]*y[0]-x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def conjugate(x):
    return x[0], -x[1]


def norm(x):
    return x[0]**2+x[1]**2


def value(digits, radix):
    total = (0, 0)
    for d in reversed(digits):
        total = add(mul(total, radix), d)
    return total


def packed(digits, sign):
    return [x for x, _ in digits]+[-sign*y for _, y in digits]


def real_square(data, wrap=-1):
    size = len(data)
    result = [0]*size
    for i, x in enumerate(data):
        for j, y in enumerate(data):
            result[(i+j) % size] += (1 if i+j < size else wrap)*x*y
    return result


def gaussian_square(digits, sign):
    n = len(digits)
    square = [(0, 0)]*n
    for i, x in enumerate(digits):
        for j, y in enumerate(digits):
            v = mul(x, y)
            if i+j >= n:
                v = mul((0, -sign), v)
            k = (i+j) % n
            square[k] = add(square[k], v)
    return square


def quadratic_terminals(data, square, roots):
    size = len(data)
    count = 0
    for q, zeta in roots.items():
        root = pow(zeta, LENGTH//size, q)
        assert pow(root, size//2, q) == q-1
        for j in range(1, size, 2):
            w = pow(root, j, q)
            def reduce_pair(row):
                a = b = 0
                for k in range(size-2, -1, -2):
                    a, b = (a*w+row[k]) % q, (b*w+row[k+1]) % q
                return a, b
            a, b = reduce_pair(data)
            assert ((a*a+w*b*b) % q, 2*a*b % q) == reduce_pair(square)
            count += 1
    return count


def carry(inputs, radix, sign, modulus, draws):
    # The exact inverse y has denominator norm(modulus). Compare every local
    # approximation with it, then round using the same table throughout a row.
    size = norm(modulus)
    scale = norm(radix)
    denom = scale**2
    last = mul(value(inputs, radix), conjugate(modulus))
    prev_y = mul((0, -sign), last)
    prev = mul((0, -sign), inputs[-1])
    quotients = []
    for x, sample in zip(inputs, draws, strict=True):
        y = mul(add(mul((size, 0), x), prev_y), conjugate(radix))
        assert all(v % scale == 0 for v in y)
        y = tuple(v//scale for v in y)
        local = mul(add(mul(radix, x), prev), gaussian_power(*conjugate(radix), 2))
        pair = []
        for approx, exact, draw in zip(local, y, sample, strict=True):
            assert abs(approx*size-exact*denom)*(1 << 19) < size*denom
            z = (approx*DRAWS+draw*denom)//(denom*DRAWS)
            assert abs(exact-z*size)*2*DRAWS <= size*(2*DRAWS+1)
            pair.append(z)
        quotients.append(tuple(pair))
        prev_y, prev = y, x
    assert prev_y == last
    shifted = [mul((0, -sign), quotients[-1])]+quotients[:-1]
    return [add(add(x, incoming), mul((-radix[0], -radix[1]), z))
            for x, incoming, z in zip(inputs, shifted, quotients, strict=True)]


def radix_for(point, d, h):
    return mul(((-4)**h*d**4, 0), gaussian_power(*point, 4))


def small_quotients(roots, q_product, points, scales):
    rng = Random(20261221631)
    rows = primitive = steps = checks = 0
    for point, d, m, sign in product(points, scales, (8, 16, 32, 64), (-1, 1)):
        radix = radix_for(point, d, H)
        k = norm(point)*d*d << H
        assert norm(radix) == k**4
        n = m//4
        modulus = add(gaussian_power(*radix, n), (0, sign))
        size = norm(modulus)
        shift = (1 << (H*m//2))*d**m
        assert size == k**m+2*sign*shift*gaussian_power(*point, m)[1]+1
        if gcd(*modulus) == 1:
            primitive += 1
            unit = -modulus[0]*pow(modulus[1], -1, size) % size
            assert (unit**2+1) % size == 0
        else:
            unit = None
        rows += 1
        digits = [tuple(rng.randrange(-k*k//2, k*k//2) for _ in range(2)) for _ in range(n)]
        draws = [tuple(rng.randrange(DRAWS) for _ in range(2)) for _ in range(n)]
        for multiplier in (1, 3, 3, 1):
            data = packed(digits, sign)
            square = real_square(data)
            assert square != real_square(data, 1)
            coeffs = gaussian_square(digits, sign)
            assert square == packed(coeffs, sign)
            assert 1000*max(map(abs, square)) < 495*q_product
            original = value(digits, radix)
            digits = carry([mul((multiplier, 0), z) for z in coeffs], radix, sign, modulus, draws)
            result = value(digits, radix)
            delta = add(result, mul((-multiplier, 0), mul(original, original)))
            assert all(x % size == 0 for x in mul(delta, conjugate(modulus)))
            if unit is not None:
                r = (radix[0]+radix[1]*unit) % size
                scalar = sum(x*pow(r, j, size) for j, x in enumerate(data)) % size
                assert (result[0]+unit*result[1]-multiplier*scalar**2) % size == 0
            steps += 1
        checks += quadratic_terminals(data, square, roots)
    print("Rows, primitive, steps, terminal checks", rows, primitive, steps, checks)


def primitive_controls():
    hits = []
    for point, h, d, sign in product(((2, 1), (3, 2), (4, 1)), range(1, 6), range(1, 32), (-1, 1)):
        if d % 3 == 0:
            continue
        modulus = add(gaussian_power(*radix_for(point, d, h), 2), (0, sign))
        common = gcd(*modulus)
        if common > 1:
            size = norm(modulus)
            assert size % common**2 == 0
            assert all(x % common == 0 for x in modulus)
            assert all((size//common)*x % size == 0 for x in conjugate(modulus))
            hits.append((point, h, d, sign, modulus, common))
    assert hits
    print("Nonprimitive controls, first", len(hits), hits[0])


def main():
    angles = target_angles()
    scales = scale_candidates(angles, H)[113]
    points = coordinates(angles)
    low = norm(points[-1])*scales[0]**2 << H
    high = norm(points[0])*scales[-1]**2 << H
    print("Axes and K range", points[0], points[-1], scales[0], scales[-1], low, high)
    assert (scales[0], scales[-1], norm(points[-1]), norm(points[0])) == (
        3990142, 4154375, 85236581, 88550909)
    roots, scalar_product = fields()
    q_product = prod(roots)
    lift_checks(q_product, scalar_product, low, high)
    moment_controls()
    small_quotients(roots, q_product, (points[0], points[-1]), (scales[0], scales[-1]))
    primitive_controls()
    old = paired_counts(11)[0]+3*11*20+F(13*11, 2)
    extra = 11*6*2//2
    print("Old halves, direct increment, penalty %", float(old), extra, float(100*extra/old))
    assert old*LENGTH == 2198863872 and extra*100 > F(4454, 10000)*old


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    with ctx.workprec(160):
        main()
