"""Finite-modulus degree bounds and exact tests with common base points."""

from fractions import Fraction as Q
from math import comb, gcd, log2

from bank_parameter import certificate, evaluate
from bank_rank import bareiss, resultant, roots_mod, trace_equation
from class_scaled_check import polynomial_product
from dyadic import N_BITS
from relation_bounds import log_interval


def central(a, degree):
    return sum((-1)**j*comb(2*a, j)*comb(a*degree-j*(degree+1)+2*a-1, 2*a-1)
               for j in range(a*degree//(degree+1)+1))


def cutoffs():
    log_two_lo, log_two_hi = log_interval(Q(2))
    for a, multiplier, count in ((2, 1, 32), (6, 20*163, 13)):
        for degree in range(7):
            row = [1]
            for _ in range(a):
                row = polynomial_product(row, [1]*(degree+1))
            assert central(a, degree) == sum(x*x for x in row)
        for height in (128, 192):
            # Floating point locates the crossing. Rational enclosures prove both sides.
            def size(d):
                return multiplier**2*central(a, d)

            bits = 2*(192+a*height)
            lo, hi = 0, 1_000_000
            while hi-lo > 1:
                middle = (hi+lo)//2
                if a*middle*(bits+log2(size(middle))) < N_BITS-1:
                    lo = middle
                else:
                    hi = middle
            assert hi < a**(count-1)
            for d in (lo, hi):
                mass = size(d)
                exponent = mass.bit_length()-1
                lower, upper = log_interval(Q(mass, 2**exponent))
                low = a*d*(bits+exponent+lower/log_two_hi)
                high = a*d*(bits+exponent+upper/log_two_lo)
                assert high < N_BITS-1 if d == lo else low > N_BITS-1
                print("a, H, D, log bound", a, height, d, float(high))


def shifted(f, offset):
    return [sum(c*comb(i, j)*offset**(i-j) for i, c in enumerate(f) if i >= j)
            for j in range(len(f))]


def minor(polys):
    """Choose a full-rank square minor in the original rows by rational elimination."""
    degree = max(len(poly)-1 for poly in polys)
    if not degree:
        return 1, next(poly[0] for poly in polys if poly[0])
    pivots = {}
    chosen = []
    for poly in polys:
        for j in range(degree):
            row = [0]*j+poly+[0]*(2*degree-len(poly)-j)
            reduced = list(map(Q, row))
            for col, pivot in pivots.items():
                scale = reduced[col]
                if scale:
                    reduced = [x-scale*y for x, y in zip(reduced, pivot)]
            col = next((i for i, x in enumerate(reduced) if x), None)
            if col is not None:
                pivots[col] = [x/reduced[col] for x in reduced]
                chosen.append(row)
    return len(chosen), bareiss([[row[c] for c in pivots] for row in chosen])


def plant(equations, prime):
    a = len(equations[0])-1
    modulus = prime**2
    fitted = []
    for f in equations:
        x = roots_mod(f, prime)[0]
        value, derivative = certificate(f, x, modulus)
        lifted = (x-value*pow(derivative, -1, modulus)) % modulus
        assert not evaluate(f, lifted, modulus)
        fitted.append(shifted(f, lifted-1))
    assert resultant(*fitted) != 0
    for base in ([1], [2, 3]):
        common = [1]
        for _ in range(a):
            common = polynomial_product(common, base)
        polys = []
        for scale, f in zip((6, 10), fitted):
            # P/Q = (T+offset)·scale·base / (scale·base) at theta=1.
            assert gcd(modulus, scale*sum(base)) == 1
            poly = [scale**a*x for x in polynomial_product(common, f)]
            assert sum(poly) % modulus == 0
            polys.append(poly)
        rank, det = minor(polys)
        assert rank == 2*a+len(common)-1 and det and det % modulus == 0
        assert bool(resultant(*polys)) == (len(base) == 1)
        print("degree, modulus, gcd degree, rank, minor bits",
              a, modulus, len(common)-1, rank, abs(det).bit_length())


def tests():
    plant([[-17, 0, 1], [-19, 0, 1]], 59)
    plant([trace_equation(7), trace_equation(13)], 337)
    # Every denominator T vanishes at 0. The common gcd T^2 is not a unit.
    equations = [[0, 0, 1-d] for d in (17, 19)]
    rank, det = minor(equations)
    assert rank == 2 and det and det % 55 != 0
    assert minor([[8**2-3], [9**2-20]]) == (1, 61)
    print("nonunit counterexample N=55, determinant", det, "constant at N=61")


if __name__ == "__main__":
    cutoffs()
    tests()
