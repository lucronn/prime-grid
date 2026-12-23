"""Exact mixed archimedean/dyadic block checks on miniature affine rows."""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb, isqrt

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryrough import ordinary
from root_scale_lattice import reduce_basis
from theta_decode import Field, moments


def conic_points(n):
    for b in range(1, isqrt(n//6)+1):
        a = isqrt(n-6*b*b)
        if a and a*a+6*b*b == n:
            yield a, b


def angular_floor(n, a, b, bits):
    # b/(sqrt(n)+a) = (sqrt(n)-a)/(6b).
    return (isqrt(n << (2*bits))-(a << bits))//(6*b)


def at_least(n, a, b, bits, index):
    ref = (b << bits)-index*a
    return ref >= 0 and ref*ref >= index*index*n


@cache
def harmonics(d):
    # Components of (1+sqrt(-6)t)^(2j) times (1+6t^2)^(d-j).
    result = []
    for j in range(d+1):
        for component in range(1+(j > 0)):
            row = [0]*(2*d+1)
            for i in range(component, 2*j+1, 2):
                base = comb(2*j, i)*(-6)**(i//2)
                for h in range(d-j+1):
                    row[i+2*h] += base*comb(d-j, h)*6**h
            result.append(row)
    return result


def translated(poly, scale, offset):
    # Coefficient k in scale^degree P((offset+z)/scale).
    deg = len(poly)-1
    return [sum(poly[j]*comb(j, k)*offset**(j-k)*scale**(deg-j)
                for j in range(k, deg+1)) for k in range(deg+1)]


def multiply(row, matrix):
    return [sum(a*b for a, b in zip(row, column)) for column in zip(*matrix)]


def odd_root(n, sign, bits):
    root = sign
    assert (root*root-n) % 8 == 0
    for j in range(3, bits+1):
        if (root*root-n) >> j & 1:
            root += 1 << (j-1)
    assert (root*root-n) % (1 << (bits+1)) == 0
    return root


def jets(n, d, s, sign, bits):
    # b=s+2t, a=a0+2f(t), and a0*f+f^2+6s*t+6t^2=0.
    modulus = 1 << bits
    order = 2*d
    a0 = odd_root(n-6*s*s, sign, bits+2)
    inverse = pow(a0, -1, modulus)
    f = [0]*order
    for k in range(1, order):
        rem = sum(f[i]*f[k-i] for i in range(1, k))
        rem += 6*s*(k == 1)+6*(k == 2)
        f[k] = -inverse*rem % modulus
    a = [a0]+[2*x for x in f[1:]]
    b = [s, 2]+[0]*(order-2)

    def product(x, y):
        return [sum(x[j]*y[i-j] for j in range(i+1)) for i in range(order)]

    real = [1]+[0]*(order-1)
    imag = [0]*order
    result = [real]
    for _ in range(d):
        real, imag = (
            [(x-6*y) % modulus for x, y in zip(product(real, a), product(imag, b))],
            [(x+y) % modulus for x, y in zip(product(real, b), product(imag, a))],
        )
        result.extend([real, imag])
    return result


def modular_basis(n, d, s, sign, depth):
    size = 2*d+1
    rows = [[int(i == j) for j in range(size)] for i in range(size)]
    if not depth:
        return rows
    jet = jets(n, d, s, sign, 2*d*depth)
    for k, column in enumerate(zip(*jet)):
        modulus = 1 << ((2*d-k)*depth)
        values = [sum(x*y for x, y in zip(row, column)) % modulus for row in rows]
        if not any(values):
            continue
        pivot = min((i for i, v in enumerate(values) if v), key=lambda i: values[i] & -values[i])
        common = values[pivot] & -values[pivot]
        quotient = modulus//common
        inverse = pow(values[pivot]//common, -1, quotient)
        for i, value in enumerate(values):
            if i != pivot and value:
                step = (value//common*inverse) % quotient
                if 2*step > quotient:
                    step -= quotient
                rows[i] = [x-step*y for x, y in zip(rows[i], rows[pivot])]
        rows[pivot] = [x*quotient for x in rows[pivot]]
    for row in rows:
        for k, value in enumerate(multiply(row, jet)):
            assert value % (1 << ((2*d-k)*depth)) == 0
    return rows


@cache
def inverse_harmonics(d):
    rows = harmonics(d)
    m = len(rows)
    work = [[Fraction(x) for x in row]+[Fraction(i == j) for j in range(m)]
            for i, row in enumerate(rows)]
    for j in range(m):
        pivot = next(i for i in range(j, m) if work[i][j])
        work[pivot], work[j] = work[j], work[pivot]
        work[j] = [x/work[j][j] for x in work[j]]
        for i in range(m):
            if i != j:
                work[i] = [x-work[i][j]*y for x, y in zip(work[i], work[j])]
    return [row[m:] for row in work]


def recover(row, d, scale, offset, radii):
    # Reverse the translation exactly, then the harmonic and radial changes.
    poly = [sum(row[j]*comb(j, k)*(-offset)**(j-k) for j in range(k, 2*d+1))
            // scale**(2*d-k) for k in range(2*d+1)]
    original = multiply(poly, inverse_harmonics(d))
    coefficients = [int(x/r) for x, r in zip(original, radii)]
    assert all(x == c*r for x, c, r in zip(original, coefficients, radii))
    return coefficients


def exact_bound(n, coeff, transformed, limit):
    # Each shifted true coefficient is x+y sqrt(n). Sum its absolute values.
    terms = [(c*n**((j+1)//4), ((j+1)//2) % 2) for j, c in enumerate(coeff)]
    rational = radical = 0
    for column in zip(*transformed):
        x = sum(z*v for z, (v, odd) in zip(column, terms) if not odd)
        y = sum(z*v for z, (v, odd) in zip(column, terms) if odd)
        negative = x < 0 if x*x >= n*y*y else y < 0
        rational += -x if negative else x
        radical += -y if negative else y
    gap = limit-rational
    if radical >= 0:
        return gap > 0 and gap*gap > n*radical*radical
    return gap >= 0 or gap*gap < n*radical*radical


def eliminant(n, b, coeff):
    # On a²=n-6b² evaluate A(b)+aB(b) with integer pairs.
    square = n-6*b*b
    x, y = 1, 0
    u, v = 0, 0
    left, right = coeff[0], 0
    for j in range(1, len(coeff), 2):
        x, y, u, v = y*square-6*b*u, x-6*b*v, b*x+v*square, b*y+u
        left += coeff[j]*x+coeff[j+1]*u
        right += coeff[j]*y+coeff[j+1]*v
    return left*left-square*right*right, left, right


def block(n, d, ell, s, sign, bits, index, stats, coarse=False):
    m = 2*d+1
    depth = max(0, ell-1)
    scale = 1 << bits
    precision = 0 if coarse else 2*d*bits+2*d+4*d*(m-1)+(4*d*m).bit_length()+2
    radius = isqrt(n << (2*precision))
    radii = [radius**j << ((d-j)*precision) for j in ((i+1)//2 for i in range(m))]
    transformed = [translated(row, scale, index) for row in harmonics(d)]
    weighted = [[v*r for v in row] for r, row in zip(radii, transformed)]
    basis = modular_basis(n, d, s, sign, depth)
    lattice = [multiply(row, weighted) for row in basis]
    reduced, _, _ = reduce_basis(lattice, stats)
    coeff = recover(reduced[0], d, scale, index, radii)
    assert multiply(coeff, weighted) == reduced[0] and any(coeff)
    if depth:
        for j, value in enumerate(multiply(coeff, jets(n, d, s, sign, 2*d*depth))):
            assert value % (1 << ((2*d-j)*depth)) == 0
    limit = 1 << (2*d*(bits+depth))
    valid = exact_bound(n, coeff, transformed, limit)
    if coarse:
        stats["coarse failed"] += not valid
    elif not valid:
        return None
    accepted = set()
    roots = 0
    for b in range(1, isqrt(n//6)+1):
        value, left, right = eliminant(n, b, coeff)
        if value:
            continue
        roots += 1
        a = isqrt(n-6*b*b)
        if not a or a*a+6*b*b != n or left+a*right:
            stats["extraneous roots"] += 1
            continue
        if ell and (b % (1 << ell) != s or a % 4 != sign):
            continue
        if at_least(n, a, b, bits, index) and not at_least(n, a, b, bits, index+1):
            accepted.add((a, b))
        else:
            stats["outside angular block"] += 1
    assert roots <= 2*d
    truth = {(a, b) for a, b in conic_points(n)
             if (not ell or (b % (1 << ell) == s and a % 4 == sign))
             and angular_floor(n, a, b, bits) == index}
    if coarse:
        stats["coarse missed"] += len(truth-accepted)
    else:
        assert truth == accepted
    return accepted


def controls():
    stats = Counter()
    # Full positive t range on the smallest prime. Use the exact row certificate.
    for index in range(14):
        result = block(7, 2, 0, 0, 1, 5, index, stats)
        stats["short unresolved"] += result is None
    points = set()
    for index in range(419):
        result = block(7, 2, 0, 0, 1, 10, index, stats)
        assert result is not None
        points.update(result)
    assert points == {(1, 1)}
    print("Full small grids", dict(stats))
    stats.clear()
    for n in (7, 55, 175, 511):
        cases = set(conic_points(n)) or {(1, 1)}
        for d in (2, 3):
            for a, b in sorted(cases):
                total = ((d+1)*isqrt(n).bit_length()+2*d)//(2*d+1)+8
                for ell in (0, 5, total+1):
                    bits = total-max(0, ell-1)
                    center = angular_floor(n, a, b, bits)
                    for index in range(max(0, center-1), min(1 << bits, center+2)):
                        result = block(n, d, ell, b % (1 << ell), a % 4, bits, index, stats)
                        assert result is not None
                        stats["qualified blocks"] += 1
                        stats["occupied"] += bool(result)
                    if not ell:
                        block(n, d, ell, 0, 1, bits, center, stats, coarse=True)
    print("Degrees and signs", dict(stats))


def rows():
    field = Field(28)
    stats = Counter()
    for k in (0, 2, 6):
        for q in (1, 25):
            actual, expected = [], []
            for i in range(8):
                label = 96*(120+k-17*i)+79
                n = q*label
                truth = set(conic_points(n))
                bits = (3*isqrt(n).bit_length()+4)//5+4
                blocks = {(b % 32, a % 4, angular_floor(n, a, b, bits)) for a, b in truth}
                found = set()
                for s, sign, index in blocks:
                    result = block(n, 2, 5, s, sign, bits, index, stats)
                    assert result is not None
                    found.update(result)
                assert found == truth
                stats["points"] += len(found)
                stats["supplied blocks"] += len(blocks)
                stats["labels"] += 1
                if len(found) % 2:
                    actual.append(i)
                if ordinary(label):
                    expected.append(i)
            assert actual == expected
            assert moments(field, 2, actual, 4) == moments(field, 2, expected, 4)
            stats["field sums"] += 4
    print("Affine", dict(stats))


if __name__ == "__main__":
    controls()
    rows()
