"""Exact Gauss border checks on the reused TF64 conic controls."""

from collections import Counter
from math import gcd, isqrt

from bank_parameter import BANK
from character import jacobi
from cubic_lift import determinant, pool
from root_descent import auxiliaries
from root_real import auxiliary
from signed_root import factors


def square_witness(n, d, disc, b, c, counts):
    """Small box oracle for a conic point, oriented towards the chosen form."""
    for y in range(1, isqrt(abs(d))+1):
        for z in range(1, isqrt(disc)+1):
            counts["box trials"] += 1
            square = disc*y*y+d*z*z
            if square < 0 or gcd(z, n) != 1:
                continue
            x = isqrt(square)
            if x*x != square:
                continue
            if (x-b*y) % d:
                x = -x
            u, rem = divmod(x-b*y, d)
            assert not rem and d*u*u+2*b*u*y+c*y*y == z*z
            # Insert an isotropic vector into the easy determinant -D^2 border.
            first, rem = divmod(disc*y-b*x, d)
            assert not rem
            left, right = d*first+b*x, b*first+c*x
            assert left*first+right*x+disc*z*z == 0
            new = ((d, b, left), (b, c, right), (left, right, 0))
            assert determinant(new) == -(disc*z)**2
            assert d*right*right-2*b*left*right+c*left*left == (disc*z)**2
            common = gcd(left, right)
            assert (disc*z) % common == 0
            top = (d*right-b*left)//common
            bottom = disc*z//common
            assert top*z == -bottom*x and gcd(bottom, n) == 1
            counts["isotropic transfers"] += 1
            return x*pow(z, -1, n) % n
    return None


def borders():
    counts = Counter()
    menu = auxiliaries()
    for n in pool():
        prime = factors(n) == [(n, 1)]
        squares = {}
        for x in range(n):
            squares.setdefault(x*x % n, []).append(x)
        for ell in BANK:
            sign = jacobi(ell, n)
            d = sign*ell
            q = auxiliary(n, ell, sign, menu, counts)
            disc = q*n
            b = next(i for i in range(1, 2*ell, 2) if (i*i-disc) % ell == 0)
            c, rem = divmod(b*b-disc, d)
            assert not rem and c % 4 == 0
            roots = squares.get(d % n, [])
            assert bool(roots) == all(jacobi(d, p) == 1 for p, _ in factors(n))
            counts["requests"] += 1
            counts["direct powers"] += pow(ell, (n+1)//2, n) == d % n
            counts["soluble"] += bool(roots)
            counts["prime"] += prime
            if prime:
                assert roots and -d % n not in squares
            root_q = next(i for i in range(q) if (i*i-d) % q == 0)
            for r in roots:
                root = r+n*((root_q-r)*pow(n, -1, q) % q)
                y = pow(root, -1, disc)
                z, rem = divmod(1-d*y*y, disc)
                assert not rem
                matrix = ((d, b, 0), (b, c, y), (0, y, z))
                assert determinant(matrix) == -1 and (-d*y)**2 % disc == d % disc
                counts["unimodular"] += 1
                for x in (-3, 0, 4):
                    a = (y-x)*b
                    for last in (-2, 1):
                        gram = ((d, b, x), (b, c, a), (x, a, last))
                        hessian = ((2*d, b, x), (b, c//2, a), (x, a, last))
                        assert (d*determinant(gram)+(b*x-d*a)**2) % disc == 0
                        assert (2*d*determinant(hessian)+(b*x-2*d*a)**2) % disc == 0
                        counts["border pairs"] += 1
            value = square_witness(n, d, disc, b, c, counts)
            assert (value is not None) == bool(roots)
            if roots:
                assert value in roots
    print("border controls", dict(counts))


def collision():
    roots = []
    for d, b, c in ((107, -89, 18), (-73, 85, -24)):
        assert b*b-4*d*c == 217 and d+2*b+4*c == 1
        root = d+b
        assert root*root-217 == d
        roots.append({root % 31, -root % 31})
    assert roots[0].isdisjoint(roots[1])
    print("same principal class, different roots", roots)


if __name__ == "__main__":
    borders()
    collision()
