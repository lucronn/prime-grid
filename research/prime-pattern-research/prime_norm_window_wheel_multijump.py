"""Leading-pair tests for polynomial sharing across widened vertical words."""

from collections import Counter
from itertools import product
from math import comb, factorial, prod

from flint import fmpz_poly


Y = fmpz_poly([0, 1])
D = 9-72*Y**2


def valuation(number):
    n = abs(int(number))
    return (n & -n).bit_length()-1 if n else float("inf")


def content(poly, radius=0):
    return min((valuation(c)-radius*i for i, c in enumerate(poly.coeffs())),
               default=float("inf"))


def slope_polys(k):
    parts = [fmpz_poly([]), fmpz_poly([])]
    for j in range(k+1):
        parts[j % 2] += comb(k, j)*(-18)**(j//2)*(2*Y)**j*D**((k-j)//2)
    p, q = parts
    assert valuation(p[0]) == 0 and valuation(q[1]) == 1+valuation(k)
    return p, q


def norm_difference(k, left, right):
    if k % 2:
        return D*left**2-right**2
    return left**2-D*right**2


def local(stats):
    slopes = [slope_polys(k) for k in range(1, 6)]
    for bits in range(3, 9):
        s = 1 << bits
        target = (-2*pow(9, -1, s)) % s
        inverse = {(2*x*x+x) % s: x for x in range(s)}
        assert len(inverse) == s
        for z in range(s):
            y = 9*z-1
            x = inverse[(target-9*z*z+2*z) % s]
            ell, b = 9*(4*x+1), 2*y
            norm = ell*ell+18*b*b
            assert (ell*ell-D(y)) % s == 0 and norm % s == 9 % s
            u, v = z-3, 9*(x-2)
            h = 18*u*u+v*v
            c = s*h+ell*u+b*v
            assert c % 9 == 0
            assert ell*u == c-s*h-b*v
            assert norm*v*v == ell*ell*h-18*(c-s*h)**2+36*b*v*(c-s*h)
            stats["wrong sign"] += 72*b*v*(c-s*h) != 0
            a, d = 1, 0
            for k, (p, q) in enumerate(slopes, 1):
                old_a, old_d = a, d
                a, d = ell*a-18*b*d, b*a+ell*d
                assert a*old_a+18*d*old_d == ell*norm**(k-1)
                first = int(p(y))*(ell if k % 2 else 1)
                second = int(q(y))*(1 if k % 2 else ell)
                assert (a-first) % s == (d-second) % s == 0
                for h1, h2 in ((1, 0), (0, 1), (3, -5), (4, 6)):
                    alpha = h1*a-18*s*h2*old_d
                    beta = h1*d+s*h2*old_a
                    assert (first*beta-second*alpha) % s == 0
                    stats["bad slope"] += (first*beta+second*alpha) % s != 0
                    common = min(valuation(alpha), valuation(beta), bits)
                    mod = 1 << (bits-common)
                    left = int(p(y))*(beta >> common)
                    right = int(q(y))*(alpha >> common)
                    delta = int(D(y))
                    raw = delta*left**2-right**2 if k % 2 else left**2-delta*right**2
                    assert raw % mod == 0
                    stats["invalid double"] += raw % (mod*mod) != 0
                    stats["divisible"] += common > 0
                    stats["local pairs"] += 1


def polynomial_checks(stats):
    linear = [fmpz_poly(list(pair)) for pair in product((-1, 0, 1, 2), repeat=2)]
    for k in range(1, 6):
        p, q = slope_polys(k)
        degree = 2*(1+k)
        for alpha, beta in product(linear, repeat=2):
            if min(content(alpha), content(beta)) != 0:
                continue
            left, right = p*beta, q*alpha
            r = norm_difference(k, left, right)
            u, v = 2*content(left, 2), 2*content(right, 2)
            assert content(r, 2) == (min(u-1, v) if k % 2 else min(u, v-1))
            assert content(r, 2) <= 2*valuation(k)
            assert content(r) <= 2*degree+2*valuation(k)
            stats["unnormalized"] += content(2**80*r, 2) > 2*valuation(k)
            stats["primitive"] += 1
            for step in (1, 12):
                nodes = [9*(j*step-17)-1 for j in range(degree+1)]
                loss = valuation(factorial(degree))+degree*valuation(step)
                assert min(valuation(r(y)) for y in nodes) <= content(r)+loss
                levels = (step*degree).bit_length()
                assert len(set(y % (1 << levels) for y in nodes)) == degree+1
                assert loss <= degree*(levels-1)
                stats["interpolations"] += 1
        missing = prod(Y-(9*j-1) for j in range(degree))
        assert all(missing(9*j-1) == 0 for j in range(degree))
        assert missing(9*degree-1) == 9**degree*factorial(degree)
        stats["missing"] += 1


def physical():
    r = 166096404
    for spatial, bits in ((2, 102213180), (3, 97703776)):
        for width, levels in ((2**20, 0), (128, 37000)):
            degree = 2*(width+spatial)
            loss = degree-1 if not levels else degree*(levels-1)
            margins = []
            for k in range(1, spatial+1):
                small = k*(2*bits-r+7)
                margins.append(bits-(small+2*degree+2*valuation(k)+loss))
            assert min(margins) > 0
            print("spatial, word degree, nodes, levels, margins", spatial, width,
                  degree+1, levels, margins)
            if levels:
                assert (1 << levels) > degree*(1 << 36990)


if __name__ == "__main__":
    stats = Counter()
    local(stats)
    polynomial_checks(stats)
    physical()
    for key in ("wrong sign", "bad slope", "invalid double", "unnormalized", "missing"):
        assert stats[key] > 0
    print(dict(stats))
