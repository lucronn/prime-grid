"""Two exact high-coordinate constraints on the unmasked four-variable shell."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
from random import Random

from flint import fmpz_mat

from quadratic_line_radius_strip_singular_grid_cmspinoddeisisolate import (
    D_BITS, K, coordinates, dot, gradient, lattice, tangent, wedge,
)


def plus(x, y):
    return tuple(a+b for a, b in zip(x, y))


def minus(x, y):
    return tuple(a-b for a, b in zip(x, y))


def scale(n, x):
    return tuple(n*a for a in x)


def quotient(x, m):
    assert all(a % m == 0 for a in x)
    return tuple(a//m for a in x)


def mul(x, y):
    """Real coordinates in 1, epsilon, where epsilon²=1+2 epsilon."""
    a, b = x
    c, d = y
    return a*c+b*d, a*d+b*c+2*b*d


def by_real(x, z):
    a, c = mul(x[::2], z)
    b, d = mul(x[1::2], z)
    return a, b, c, d


def norm(x):
    a, b, _ = coordinates(x)
    return b, a+b


def trace(x, y):
    return minus(norm(plus(x, y)), plus(norm(x), norm(y)))


def rows(matrix):
    return [tuple(map(int, r)) for r in matrix.tolist()]


def reduce_basis(basis):
    """Check the integer basis change and compute exact orthogonal spacings."""
    initial = fmpz_mat(basis)
    output, transform = initial.lll(transform=True)
    assert output == transform*initial and abs(transform.det()) == 1
    reduced = rows(output)
    orthogonal, lengths = [], []
    for row in reduced:
        v = row
        for u, size in zip(orthogonal, lengths):
            coefficient = F(dot(v, u), size)
            assert abs(coefficient) <= F(51, 100)
            v = minus(v, scale(coefficient, u))
        orthogonal.append(v)
        lengths.append(dot(v, v))
    assert all(2*b >= a for a, b in zip(lengths, lengths[1:]))
    return reduced, orthogonal, lengths


def round_basis(start, reduced, orthogonal, lengths):
    result = start
    for row, normal, size in reversed(list(zip(reduced, orthogonal, lengths))):
        amount = round(F(dot(result, normal), size))
        result = minus(result, scale(amount, row))
    return result


def closest(start, basis):
    """Exact rational nearest-plane rounding after integer basis reduction."""
    reduced, orthogonal, lengths = reduce_basis(basis)
    result = round_basis(start, reduced, orthogonal, lengths)
    return result, reduced, lengths


def draw_valid(point, k, d):
    x, y, n = coordinates(point)
    height = 1 << k
    return (height//4 <= y < height and y % 2 == 0 and y % 3 and x % 4 == 1
            and x % 3 and 0 < n and (n+1) % (2 << d) == 1 << d)


def system(r, x0, y, mod, stride):
    """Return the affine representative, two real directions and eleven columns."""
    seed, basis = lattice(r, x0, y, mod)
    w, reduced, _ = closest(plus(r, scale(mod, seed)), [scale(mod, row) for row in basis])
    directions = [quotient(row, mod) for row in reduced]
    assert all(tangent(r, vec, mod) for vec in directions)
    assert abs(fmpz_mat(directions).det()) == mod**2
    u, v = next((a, b) for a, b in combinations(directions, 2) if any(wedge(a, b)))
    det = quotient(wedge(u, v), mod)
    linear = [mul(det, quotient(trace(w, a), mod)) for a in (u, v)]
    columns = []
    for coeff in linear+[norm(u), trace(u, v), norm(v)]:
        columns.extend([coeff, mul(coeff, (0, 1))])
    square = mul(det, det)
    columns.append(mul(square, (0, -stride//mod**2)))
    rhs = mul(square, quotient(minus((y, x0+y), norm(w)), mod**2))
    return w, u, v, det, columns, rhs


def weighted_sum(columns, amounts):
    return tuple(dot(row, amounts) for row in zip(*columns))


def integer_kernel(columns):
    """Return the full kernel and a particular-solution map for high targets."""
    matrix = fmpz_mat(columns)
    form, transform = matrix.hnf(transform=True)
    assert transform*matrix == form and abs(transform.det()) == 1
    width = matrix.ncols()
    triangular = rows(form)
    change = rows(transform)
    assert all(row[j] and not any(row[:j]) for j, row in enumerate(triangular[:width]))
    assert not any(map(any, triangular[width:]))
    kernel = change[width:]

    def particular(target):
        assert len(target) == width
        result = (0,)*len(columns)
        for j, row in enumerate(triangular[:width]):
            n, rem = divmod(target[j], row[j])
            if rem:
                return None
            result = plus(result, scale(n, change[j]))
            target = minus(target, scale(n, row))
        assert not any(target)
        return result

    return kernel, particular


def integer_solve(columns, target, size, q, bands=None):
    """Compute the integer kernel and a particular solution before rounding."""
    kernel, particular = integer_kernel(columns)
    start = particular(target)
    if start is None:
        return None
    weights = [size*2*q]*4+[2*q]*6+[size**2]
    if bands is not None:
        assert 2*q % bands == 0
        weights.append(size**2*(2*q//bands))
    assert len(weights) == len(columns)

    def expand(row):
        return tuple(x*w for x, w in zip(row, weights))

    out, reduced, lengths = closest(expand(start), [expand(row) for row in kernel])
    result = tuple(x//w for x, w in zip(out, weights))
    assert expand(result) == out and weighted_sum(columns, result) == target
    # All integer weights above are 2q times the analytic metric.
    radius = 128*size**2*2*q
    last = max((j for j, square in enumerate(lengths) if square <= radius**2), default=-1)
    prefix = reduced[:last+1]
    assert all(dot(row, row) < (32*radius)**2 for row in prefix)
    return result, all(not any(row[:4]) for row in prefix)


def reconstruct(w, u, v, det, mod, answer):
    z, t = answer[:2], answer[2:4]
    numerator = plus(by_real(u, z), by_real(v, t))
    inverse = (det[0]+2*det[1], -det[1])
    denominator, zero = mul(det, inverse)
    assert not zero and denominator
    candidate = by_real(numerator, inverse)
    if any(a % denominator for a in candidate):
        return None
    return plus(w, scale(mod, quotient(candidate, denominator)))


def check(point, k, d, l, s, stats, solve, geometric=False):
    assert draw_valid(point, k, d)
    mod, stride, q = 1 << l, 1 << (k-s), 1 << s
    x, y, _ = coordinates(point)
    slot, x0 = divmod(x, stride)
    r = tuple(a % mod for a in point)
    w, u, v, det, columns, rhs = system(r, x0, y, mod, stride)
    eta = quotient(minus(point, w), mod)
    z, t = quotient(wedge(eta, v), mod), quotient(wedge(u, eta), mod)
    assert by_real(eta, det) == plus(by_real(u, z), by_real(v, t))
    true = z+t+mul(z, z)+mul(z, t)+mul(t, t)+(slot,)
    assert weighted_sum(columns, true) == rhs
    assert reconstruct(w, u, v, det, mod, true) == point
    # Toggling a free high address digit preserves both affine congruences.
    if stride > 1 << d:
        wrong = x0 ^ (stride//2)
        assert (wrong-x0) % mod**2 == 0
        wrong_rhs = mul(mul(det, det), quotient(minus((y, wrong+y), norm(w)), mod**2))
        assert weighted_sum(columns, true) != wrong_rhs
        stats["wrong address"] += 1
    stats["columns"] += 1
    if not solve:
        return
    size = 1 << max(0, (k-3*l)//2)
    if geometric:
        limit = (isqrt(2*y)+max(map(abs, w)))//mod
        size = max(1, 16*limit*max(map(abs, u+v))//mod)
    answer, certified = integer_solve(columns, rhs, size, q)
    bounded = max(map(abs, z+t)) <= size and max(map(abs, true[4:10])) <= size**2
    if geometric:
        assert bounded
        shifted = integer_solve(columns, wrong_rhs, size, q)
        if shifted is None:
            stats["certified empty"] += 1
        else:
            alternate, certain = shifted
            assert certain == certified
            other = reconstruct(w, u, v, det, mod, alternate)
            if certain:
                valid = (other is not None and draw_valid(other, k, d)
                         and coordinates(other)[1] == y and coordinates(other)[0] % stride == wrong
                         and tuple(a % mod for a in other) == r)
                assert not valid
                stats["certified empty"] += 1
    found = reconstruct(w, u, v, det, mod, answer)
    if found is not None and draw_valid(found, k, d):
        xx, yy, _ = coordinates(found)
        if yy == y and xx % stride == x0 and tuple(a % mod for a in found) == r:
            stats["verified"] += 1
    assert (found == point) == (answer[:4] == true[:4])
    if certified and bounded:
        assert found == point
    stats["bounded"] += bounded
    stats["bounded certified"] += certified and bounded
    stats["solves"] += 1
    stats["affine"] += w == point
    stats["recovered"] += found == point
    stats["different linear"] += answer[:4] != true[:4]
    stats["pure difference"] += answer[:4] == true[:4] and answer != true

    diff = minus(answer, true)
    i, j = diff[:2], diff[2:4]
    direction = plus(by_real(u, i), by_real(v, j))
    translated = (minus(scale(2, mul(z, i)), diff[4:6])
                  +minus(plus(mul(z, j), mul(t, i)), diff[6:8])
                  +minus(scale(2, mul(t, j)), diff[8:10]))
    left = mul(det, quotient(trace(point, direction), mod))
    assert left == minus(weighted_sum(columns[4:10], translated), scale(diff[-1], columns[-1]))


def small():
    for k, d, l, s in ((4, 4, 2, 0), (6, 4, 2, 2)):
        stats = Counter()
        bound = isqrt((4 << k)//3)
        pairs = [(a, b) for a, b in product(range(-bound, bound+1), repeat=2)
                 if (a % 2 or b % 2) and a*a-a*b+b*b < 1 << k]
        for a, b in product(pairs, repeat=2):
            point = a+b
            if draw_valid(point, k, d):
                check(point, k, d, l, s, stats, stats["solves"] < 8)
        print("Complete columns, K", k, dict(stats))


def plant(rng, k, h):
    """A single absolute norm congruence with a random real target."""
    mod = 1 << h
    while True:
        r = [rng.randrange(mod) for _ in range(4)]
        x, y, _ = coordinates(r)
        if x % 4 != 1 or y % 2:
            continue
        pivot = next(i for i, g in enumerate(gradient(r)) if g % 2)
        for j in range(2, h):
            if (coordinates(r)[2]+1) % (1 << (j+2)):
                r[pivot] ^= 1 << j
        g = gradient(r)
        inverse = pow(g[pivot], -1, mod)
        needed = (mod**2-1-coordinates(r)[2])//(2*mod)
        needed = needed*(1+mod//2) % mod
        basis = []
        for j in range(4):
            row = [0]*4
            if j == pivot:
                row[j] = mod
            else:
                row[j] = 1
                row[pivot] = -g[j]*inverse % mod
            basis.append(row)
        side = 1 << (k//2-h)
        target = tuple(rng.randrange(-side, side) for _ in range(4))
        start = [0]*4
        start[pivot] = needed*inverse % mod
        delta, _, _ = closest(minus(start, target), basis)
        point = plus(r, scale(mod, plus(target, delta)))
        assert (coordinates(point)[2]+1) % (2*mod**2) == mod**2
        if draw_valid(point, k, 2*h):
            return point


def larger():
    rng = Random(132911)
    for k, c, geometric in ((96, 2, False), (192, 4, False), (384, 6, False),
                             (384, 6, True), (768, 8, True)):
        h = k//3
        samples = {True: [], False: []}
        while min(map(len, samples.values())) < 4:
            point = plant(rng, k, h)
            group = samples[coordinates(point)[0] > 0]
            if len(group) < 4:
                group.append(point)
        for l in ([h-c, 16] if k == 96 else [h-c]):
            stats = Counter()
            for point in samples[True]+samples[False]:
                check(point, k, 2*h, l, 2, stats, True, geometric)
            print("Planted K, l, geometric", k, l, geometric, dict(stats))


def price():
    low = K//3-1600000
    p = (K-3*low)//2+500
    assert 2*low < D_BITS and K-3*low == 4800000
    radius = low//2+p+400
    valuation = 2*p+1500
    assert radius < low-3
    assert 17+4*radius-2*low-2*valuation < -1000
    starts = 2*K-D_BITS-24-2
    linear = 3*low+16*p+300+8*p+4000-starts+12
    assert linear < -1000000
    print("Production low, P, collision exponent, log2 low scan upper", low, p, linear, 2*low+1)


if __name__ == "__main__":
    price()
    small()
    larger()
