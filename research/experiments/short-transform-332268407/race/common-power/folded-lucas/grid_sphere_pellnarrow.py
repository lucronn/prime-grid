"""Recover signed-strip Pell points from short real intervals of rational slope."""
from collections import Counter
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz, fmpz_mat, fmpz_poly

from grid_record_level7_predict import pixels
from grid_record_phasepair import direct, reduce_point
from grid_sphere_lucas import candidate, certify
from grid_translate_family import B, E, J, R


def matrix(c, v, degree, center, scale):
    """Coefficients of q^degree times 1,x,y,x²,xy,... in the local variable."""
    shift = fmpz_poly([center, 1])
    square = 2*shift**2
    q = scale**2-square
    x = c*(scale**2+square) + 4*v*scale*shift
    y = v*(scale**2+square) + 2*c*scale*shift
    rows = [q**degree]
    for k in range(1, degree+1):
        common = x**(k-1) * q**(degree-k)
        rows.extend((common*x, common*y))
    return fmpz_mat([[row[i] for i in range(len(rows))] for row in rows])


def local_points(c, v, center, scale, polynomial, stats):
    """Extract all rational roots in [-1,1) and check the original integral wedge."""
    if abs(polynomial[0]) > sum(abs(a) for a in polynomial.coeffs()[1:]):
        return
    for factor, _ in polynomial.factor()[1]:
        if factor.degree() != 1:
            continue
        a, b = -int(factor[0]), int(factor[1])
        assert b > 0
        if not -b <= a < b:
            continue
        stats["rational roots"] += 1
        u, w = center*b+a, scale*b
        denominator = w*w-2*u*u
        x, rx = divmod(c*(w*w+2*u*u)+4*v*u*w, denominator)
        y, ry = divmod(v*(w*w+2*u*u)+2*c*u*w, denominator)
        if not rx and not ry and 0 < x < y and gcd(x, y) == 1:
            assert 2*y*y-x*x == 2*v*v-c*c
            yield x, y


def recover(z, height, degree, stats):
    """Bisect only when the exact interval bound on the current vector fails."""
    c, v = reduce_point(z, height)
    c = abs(c)
    n = 2*v*v-c*c
    size = 2*degree+1
    maximum = 2+(n.bit_length()*(degree+1)+2*size-1)//(2*size)
    stack = [(0, 0)]
    while stack:
        depth, center = stack.pop()
        scale = 3 << depth
        left, right = center-1, center+1
        if c*(scale**2+2*right**2)+4*v*scale*right <= 0:
            continue
        if (c-v)*(scale**2+2*left**2)+(4*v-2*c)*scale*left >= 0:
            continue
        basis = matrix(c, v, degree, center, scale)
        assert abs(basis.det()) == (2*scale)**(degree*size)*n**(degree*(degree+1)//2)
        reduced, change = basis.lll(transform=True, gram="exact")
        assert change*basis == reduced and abs(change.det()) == 1
        row = reduced.tolist()[0]
        stats["lattices"] += 1
        stats["max depth"] = max(depth, stats["max depth"])
        qmin = scale**2-2*(abs(center)+1)**2
        if sum(abs(a) for a in row) < qmin**degree:
            stats["intervals"] += 1
            yield from local_points(c, v, center, scale, fmpz_poly(row), stats)
        else:
            assert depth < maximum
            for sign in (1, -1):
                stack.append((depth+1, 2*center+sign))


def tangent(r, b, j, points, stats):
    """Test both roots of the exact tangent identity in the original coordinates."""
    step, base = 1 << r, 1 << b
    height, z = base*step, 1+step*j
    n = 2*height**2-z*z
    top = 2*base**2-j*j
    large = top*step-j
    kx, ky = reduce_point(z, height)
    for x, y in points:
        for sign in (1, -1):
            for c in range(1, 16):
                for a in range(-(2*c//3), 2*c//3+1):
                    if gcd(a, c) != 1:
                        continue
                    p, q, norm = c*c+2*a*a, 2*a*c, c*c-2*a*a
                    u = p*sign*x-2*q*y
                    w = p*y-q*sign*x
                    linear = j*(u-norm*z)-2*base*(w-norm*height)
                    num, den = u-norm*z, 2*(w+norm*height)
                    assert den > 0 and linear % 2 == 0
                    assert linear*(den**2-2*num**2) == -4*norm*num*(base*den+large*num)
                    stats["tangent checks"] += 1
                    inside = base**2*norm <= large and 16*norm*large*num**2 <= den**2
                    if inside:
                        stats["inside"] += 1
                        assert linear == 0
                    if linear:
                        continue
                    if num:
                        assert norm % top == 0 and large*num == -base*den
                        assert top*(u-norm*z) == -4*base**2*norm
                        assert top*(w-norm*height) == -2*base*j*norm
                        stats["second"] += 1
                    else:
                        stats["first"] += 1
                    if gcd(n, norm) == 1:
                        assert (x, y) == (abs(kx), ky)
                        stats["inside coprime"] += int(inside)
                    elif (x, y) != (abs(kx), ky):
                        stats["extra with divisor"] += 1


def center_count(bound):
    """Möbius count of reduced fractions in [-1/3,1/3] with denominator <= bound."""
    totals = [0]
    for c in range(1, bound+1):
        totals.append(totals[-1]+2*(c//3)+1)
    return sum(int(fmpz(d).moebius_mu())*totals[bound//d] for d in range(1, bound+1))


def controls():
    predictions = {}
    totals = Counter()
    for r, b, degree in ((6, 2, 1), (6, 2, 2), (7, 2, 3), (8, 3, 2), (10, 4, 2)):
        stats = Counter()
        limit = isqrt(2 << (2*b))
        labels = [j for j in range(-limit, limit+1) if j % 2 and (1+(j << r)) % 3]
        start = process_time()
        recovered = {j: list(recover(1+(j << r), 1 << (r+b), degree, stats))
                     for j in labels}
        elapsed = process_time()-start
        start = process_time()
        truth = {j: list(direct(candidate(r, b, j))) for j in labels}
        direct_time = process_time()-start
        good = []
        for j, points in recovered.items():
            n = candidate(r, b, j)
            assert sorted(points) == sorted(truth[j])
            prime = len(points) % 2
            assert prime == fmpz(n).is_prime() == certify(r, b, j)
            predictions[n] = prime
            if prime:
                good.append(j)
            if degree == 2:
                tangent(r, b, j, points, totals)
        print("r b degree labels points good signs", r, b, degree, len(labels),
              sum(map(len, recovered.values())), good)
        print("solver, direct CPU", elapsed, direct_time, dict(stats))
    assert pixels(predictions) == predictions
    print("viewer labels, primes", len(predictions), sum(predictions.values()), dict(totals))
    assert totals["second"] and totals["extra with divisor"]


def projected():
    bound = isqrt(4*J)
    assert center_count(50) == sum(gcd(a, c) == 1 for c in range(1, 51)
                                    for a in range(-(c//3), c//3+1))
    print("denominator bound, distinct centers", bound, center_count(bound))
    assert (2 << (2*B))-J*J > 2**26 and J.bit_length() < R
    assert (4*J).bit_length()+2*B < R+26
    assert bound < 2**15 and R+26 > 2*(83_048_196+15-2)
    for degree in (1, 2, 4, 16, 128, 1024):
        size = 2*degree+1
        depth = 2+(E*(degree+1)+2*size-1)//(2*size)
        print("degree, dimension, sufficient depth", degree, size, depth)


if __name__ == "__main__":
    ctx.threads = 1
    controls()
    projected()
