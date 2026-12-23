"""Exact completion of canonical norm-circle seeds by a short polynomial."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt
from time import process_time

from flint import fmpz_mat, fmpz_poly

from quadratic_gaussian import bilinear
from quadratic_lift import affine_ball, block, gradient, prepare, seeds, square_pair
from quadratic_reverse import norm
from quadratic_single_bounds import M, N
from quadratic_theta_block import theta
from root_scale_lattice import exact, gram_data


def residue(point, q):
    return tuple(x % q for x in point)


def extensions(r, q, h):
    """Solve the two congruences in one step, provided h/q divides q/2."""
    width = exact(h, q)
    assert (q//2) % width == 0
    a, b, c, d = r
    u, v, w, x = gradient(r)
    inv = pow(a*v-b*u, -1, width)
    first = exact(-1-norm(r), 2*q)
    second = exact(-bilinear(r), q)
    for i, j in product(range(width), repeat=2):
        f, s = first-c*i-d*j, second-w*i-x*j
        left, right = (v*f-b*s)*inv % width, (a*s-u*f)*inv % width
        child = (a+q*left, b+q*right, c+q*i, d+q*j)
        assert (norm(child)+1) % (2*h) == bilinear(child) % h == 0
        yield child


# A pair represents a + b sqrt(2) for integers or univariate polynomials.
def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def mul(x, y):
    a, b = x
    c, d = y
    return a*c+2*b*d, a*d+b*c


def scale(x, k):
    return x[0]*k, x[1]*k


def circle_product(left, right, u_squared):
    """Reduce (P+uB)(C+uD) with u²=4α−t²."""
    p, b = left
    c, d = right
    return add(mul(p, c), mul(u_squared, mul(b, d))), add(mul(p, d), mul(b, c))


def basis_elements(r, alpha, degree):
    a, b, c, d = r
    x, y = (a, exact(b-d, 2)), (c, exact(b+d, 2))
    one = fmpz_poly([1])
    t = fmpz_poly([0, 1])
    zero = (fmpz_poly(), fmpz_poly())
    u_squared = add(scale(alpha, 4*one), (-t*t, 0))
    constant = add(alpha, (norm(r), bilinear(r)))
    v = add(scale(constant, one), scale(x, -t)), scale(y, -one)
    w = scale(y, t), scale(x, -one)
    power = (one, zero[0]), zero
    yield power
    for _ in range(degree):
        yield circle_product(w, power, u_squared)
        power = circle_product(v, power, u_squared)
        yield power


def coefficient_lattice(r, alpha, q, degree):
    dimension = 4*degree+2
    modulus = q**(2*degree)
    rows = []
    for level, (p, b) in enumerate(basis_elements(r, alpha, degree)):
        row, other = [], []
        weight = q**(2*degree-level)
        for j in range(2*degree+1):
            pair = b if j % 2 else p
            real, radical = (int(poly[j//2])*weight % modulus for poly in pair)
            row.extend((real, radical))
            other.extend((2*radical % modulus, real))
        rows.extend((row, other))
    rows.extend([[modulus*int(i == j) for j in range(dimension)] for i in range(dimension)])
    hermite = fmpz_mat(rows).hnf().tolist()
    assert all(not any(row) for row in hermite[dimension:])
    basis = hermite[:dimension]
    assert fmpz_mat(basis).det() == q**(2*degree*(2*degree+1))
    return basis


def sqrt_pairs(pair):
    """All integral square roots in Z[sqrt(2)], including the rational axes."""
    a, b = pair
    delta = a*a-2*b*b
    if delta < 0 or a < 0:
        return set()
    root = isqrt(delta)
    if root*root != delta:
        return set()
    answers = set()
    for signed in {root, -root}:
        x, y = isqrt((a+signed)//2), isqrt((a-signed)//4)
        for candidate in product({x, -x}, {y, -y}):
            if mul(candidate, candidate) == pair:
                answers.add(candidate)
    return answers


def real_roots(poly, counts):
    """Integral roots in the real quadratic subfield via minimal polynomials."""
    assert poly
    roots = set()
    counts["factorizations"] += 1
    for factor, exponent in poly.factor()[1]:
        counts["factors"] += 1
        counts["extra multiplicities"] += exponent-1
        if factor.degree() > 2 or factor.leading_coefficient() != 1:
            continue
        if factor.degree() == 1:
            roots.add((-int(factor[0]), 0))
        elif int(factor[1]) % 2 == 0:
            a = -int(factor[1])//2
            twice = a*a-int(factor[0])
            if twice >= 0 and 2*isqrt(twice//2)**2 == twice:
                b = isqrt(twice//2)
                roots.update(((a, b), (a, -b)))
    return roots


def recover(row, degree, alpha, r, q, counts):
    p = tuple(fmpz_poly(row[k::4]) for k in (0, 1))
    b = tuple(fmpz_poly(row[k::4]) for k in (2, 3))
    t = fmpz_poly([0, 1])
    multiplier = add((t*t, 0), scale(alpha, -4))
    c, d = add(mul(p, p), mul(multiplier, mul(b, b)))
    eliminant = c*c-2*d*d
    assert eliminant and eliminant.degree() <= 4*degree
    for x in real_roots(eliminant, counts):
        counts["abscissae"] += 1
        remainder = add(scale(alpha, 4), scale(mul(x, x), -1))
        for y in sqrt_pairs(remainder):
            counts["circle points"] += 1
            a, e = x
            c, f = y
            if a % 2 or c % 2 or (e-f) % 2:
                continue
            point = a//2, (e+f)//2, c//2, (f-e)//2
            if residue(point, q) == r and (norm(point), bilinear(point)) == alpha:
                yield point


def complete(r, q, alpha, degree, counts):
    """A certified short row gives all completions. None means use the fallback."""
    basis = coefficient_lattice(r, alpha, q, degree)
    radius = 2*(isqrt(2*alpha[0])+1)
    weights = [radius**((j+1)//2) for j in range(2*degree+1) for _ in range(2)]
    scaled = fmpz_mat([[x*w for x, w in zip(row, weights)] for row in basis])
    reduced, transform = scaled.lll(transform=True)
    assert transform*scaled == reduced and abs(transform.det()) == 1
    counts["coefficient lattices"] += 1
    row = [int(x) for x in reduced.tolist()[0]]
    length_squared = sum(x*x for x in row)
    if 3*(2*degree+1)*length_squared >= q**(4*degree):
        counts["uncertified"] += 1
        return None
    counts["certified"] += 1
    coefficients = [exact(x, w) for x, w in zip(row, weights)]
    return sorted(recover(coefficients, degree, alpha, r, q, counts))


def full_search(full_seeds, h, target, zs, counts):
    points = defaultdict(list)
    for child in full_seeds:
        prepared = prepare(child, h, counts)
        for z in zs:
            counts["translations"] += 1
            empty = True
            for point in affine_ball(child, h, target, z, prepared, counts):
                counts["ball points"] += 1
                if norm(point) == target and bilinear(point) == z:
                    points[z].append(point)
                    empty = False
            counts["empty translations"] += empty
    return points


def toy(size):
    h, target, zs = block(size)
    q = 8*size
    counts, control = Counter(), Counter()
    start = process_time()
    recovered = defaultdict(list)
    seen = set()
    for r in seeds(q):
        counts["short seeds"] += 1
        children = list(extensions(r, q, h))
        assert len(children) == size**2
        seen.update(children)
        fallback = []
        for z in zs:
            points = complete(r, q, (target, z), 2, counts)
            if points is None:
                fallback.append(z)
            else:
                recovered[z].extend(points)
        if fallback:
            results = full_search(children, h, target, fallback, counts)
            for z in fallback:
                recovered[z].extend(results[z])
    elapsed = process_time()-start
    start = process_time()
    truth = full_search(seeds(h), h, target, zs, control)
    reference_time = process_time()-start
    assert seen == set(seeds(h))
    for z in zs:
        assert sorted(recovered[z]) == sorted(truth[z])
        assert sorted(map(square_pair, truth[z])) == sorted(theta(target*target-2*z*z))
        counts["hits"] += len(truth[z])
    print("T, counts, solver CPU, full CPU", size, dict(counts), elapsed, reference_time)


def planted(k):
    """Round a single congruence near an offset of length 7T/8."""
    h = 8 << (2*k)
    r = next(seeds(h))
    inv = pow(r[0], -1, h//2)
    rows = [[h//2, 0, 0, 0]]
    for j in range(1, 4):
        row = [-r[j]*inv % (h//2), 0, 0, 0]
        row[j] = 1
        rows.append(row)
    basis = [[int(x) for x in row] for row in fmpz_mat(rows).lll().tolist()]
    det, coeff = gram_data(basis)
    offset = [exact(-norm(r)-1, 2*h)*inv % (h//2), 0, 0, 0]
    desired = [7 << (k-3), 0, 0, 0]
    for i in reversed(range(4)):
        dots = []
        for j in range(i+1):
            dot = sum((a-b)*c for a, b, c in zip(desired, offset, basis[j]))
            for l in range(j):
                dot = exact(det[l+1]*dot-coeff[j][l]*dots[l], det[l])
            dots.append(dot)
        multiplier = (dots[-1]+det[i+1]//2)//det[i+1]
        offset = [x+multiplier*y for x, y in zip(offset, basis[i])]
    point = tuple(a+h*b for a, b in zip(r, offset))
    assert (norm(point)+1) % (h*h) == bilinear(point) % h == 0
    return h, point


def sufficient_bits(radius_bits, degree):
    """Smallest integer satisfying the strict LLL bound for radius ≤ 2^radius_bits."""
    width = 2*degree+1
    numerator = 4*degree*(degree+1)*radius_bits+(2*width-1)*width
    growth = (3*width)**(2*width)
    return (numerator+growth.bit_length()-1)//(4*degree*width)+1


def larger(k):
    setup = process_time()
    h, point = planted(k)
    alpha = norm(point), bilinear(point)
    radius = 2*(isqrt(2*alpha[0])+1)
    bits = sufficient_bits((radius-1).bit_length(), 2)
    q = 1 << bits
    assert 8 << k <= q <= h
    r = residue(point, q)
    group = list(extensions(residue(r, q//2), q//2, q))
    assert r in group and len(group) == 4
    setup = process_time()-setup
    counts, control = Counter(), Counter()
    start = process_time()
    solutions = [complete(seed, q, alpha, 2, counts) for seed in group]
    solver = process_time()-start
    assert None not in solutions and point in solutions[group.index(r)]
    start = process_time()
    for seed, found in zip(group, solutions):
        oracle = full_search(extensions(seed, q, h), h, alpha[0], [alpha[1]], control)
        assert found == sorted(oracle[alpha[1]])
        counts["empty prefixes"] += not found
        counts["hits"] += len(found)
    print("k, target bits, supplied bits, counts, control, setup/solve/control CPU",
          k, alpha[0].bit_length(), bits, dict(counts), dict(control), setup, solver,
          process_time()-start)


def arithmetic_checks():
    counts = Counter()
    t = fmpz_poly([0, 1])
    test = (t-3)**2*(t*t-2)*(t*t-3)*(2*t-1)
    assert real_roots(test, counts) == {(3, 0), (0, 1), (0, -1)}
    for pair in product(range(-5, 6), repeat=2):
        assert sqrt_pairs(mul(pair, pair)) == {pair, scale(pair, -1)}
    assert sqrt_pairs((0, 0)) == {(0, 0)} and not sqrt_pairs((3, 0))
    for degree in (1, 2, 4, 8, 32):
        bits = sufficient_bits(N//2+2, degree)
        span = 2*degree*bits+degree*(N//2+2)
        print("degree, precision, seed bits, per short seed, saved bits, max entry bits",
              degree, bits, 2*bits-4, 2*(bits-27_682_739), M-2*bits, span+1)
    # Bound the logarithmic term directly instead of constructing the huge lattice.
    degree = 50_000_000
    width = 2*degree+1
    bits = 41_524_108
    assert 3*width < 2**29
    assert 4*degree*width*bits > (4*degree*(degree+1)*(N//2+2)
                                  +(2*width-1)*width+58*width)
    assert 2*bits-4 == 83_048_212 and 2*(bits-27_682_739) == 27_682_738


if __name__ == "__main__":
    arithmetic_checks()
    for size in (1, 2, 4):
        toy(size)
    for k in (16, 24, 32):
        larger(k)

