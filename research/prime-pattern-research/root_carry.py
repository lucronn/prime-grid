"""Parity, relative norm and rational norm tests for thin carry supports."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod

from binomial_bounds import UPPER
from character import jacobi
from cubic_short import TICKETS, X
from dyadic import N_BITS
from eta import BOUND, SUPPLY
from literal_check import determinant
from probe import HI
from root_radix import carry_vector, check, last_count, terms
from root_real_price import BIAS
from signed_root import factors
from structure import primes_through


def price():
    log_f = (N_BITS+64)*HI
    error = (Q(4, 3)*(log_f/2+5)+192*HI)*(1 << 96)+2+log_f
    bias = 9*error/X+Q(4*13400, TICKETS)+Q(314, 100)*2**65*192*HI/X
    assert bias < BIAS and 100*(log_f+100) < 1 << 96
    print("both parities bias", float(bias))
    for rank in (1, 3, 5):
        rate = 1-Q(1, 2**rank)+BIAS
        modeled = UPPER*SUPPLY*rate**32
        assert modeled < Q(1, 2)
        print("obstruction rank, per prime, any in model", rank, float(rate**32), float(modeled))
    for bits in (64, 128, 256, 512, 1024, 4096):
        mass = 2*BOUND*(1+(1 << 192))*(1 << (2*bits))
        bounds = []
        for cap in (0, 1, 6):
            # floor(M/(2^g-1)) <= cap iff 2^g > floor(M/(cap+1))+1.
            bounds.append(last_count(lambda m: mass*m//(cap+1)+1))
        print("bits, cap 0, cap 1, cap 6", bits, *bounds)


def small_support():
    counts = Counter()
    primes = (3, 5, 7, 11, 13, 17)
    for bits in product((0, 1), repeat=len(primes)):
        k = prod(p for p, include in zip(primes, bits) if include)
        part = prod(p for p, include in zip(primes, bits) if include and p % 4 == 3)
        for ell in primes_through(127)[1:]:
            if ell % 8 != 1 or k % ell == 0:
                continue
            if jacobi(3, ell) != 1 or jacobi(part, ell) != 1:
                continue
            for h, use_k, two in product((1, 2, 3, 4, 5, 6, 9, 13, 15, 25), (1, k), (1, 2)):
                a = h*use_k*two
                if a % ell == 0:
                    continue
                support = [p for p, e in factors(a) if e % 2 and p != 2]
                # A rational norm N*a needs (a/ell)=-1 and all other odd factors split.
                at_argument = jacobi(a, ell) == -1
                at_multiplier = all(jacobi(-ell, p) == 1 for p in support)
                assert not (at_argument and at_multiplier)
                counts["support checks"] += 1
                counts["argument only passes"] += at_argument
    print("negative probe obstruction", dict(counts))


def norm_matrix(c, cells, coefficients):
    """Multiplication in Q[alpha] with alpha^cells=c, allowing Laurent terms."""
    matrix = [[Q(0) for _ in range(cells)] for _ in range(cells)]
    for j in range(cells):
        for power, weight in coefficients.items():
            wrap, row = divmod(j+power, cells)
            matrix[row][j] += weight*Q(c)**wrap
    denominator = c
    integral = [[int(v*denominator) for v in row] for row in matrix]
    assert all(v*denominator == a for row, reduced in zip(matrix, integral)
               for v, a in zip(row, reduced))
    return Q(determinant(integral), denominator**cells)


def opposite():
    cases = 0
    for n, k in ((5, 7), (7, 4), (11, 13)):
        c = k << n
        for m in (2, 4, 6, 8, 10):
            for i, j in product(range(1, m, 2), range(0, m, 2)):
                for odd, even in ((2, 1), (-2, 1), (4, -3)):
                    left, right = odd << (i*n//m), even << (j*n//m)
                    norm = norm_matrix(c, m, {-i: left, -j: right})
                    diff = j-i
                    g = gcd(m, diff)
                    degree, step = m//g, diff//g
                    ratio = Q(right, left)
                    factor = 1-ratio**degree*Q(c)**(-step)
                    assert norm == Q(left**m, (-c)**i)*factor**g
                    fitted = ratio**(degree//2)*Q(c)**((1-step)//2)
                    assert c*factor == c-fitted**2
                    if abs(odd) == 2:
                        a = n*step-degree*(j*n//m-i*n//m-1)
                        assert a % 2 and 0 < a < 2*degree
                        assert factor*Q(c)**step*Q(2)**(a-n*step) == Q(k)**step*2**a-1
                    cases += 1
    print("two-carry determinants", cases)


def relative():
    counts = Counter()
    examples = {}
    for n, k in ((5, 10), (5, 7), (7, 13), (7, 7), (9, 7), (11, 13)):
        c = k << n
        assert gcd(*(e for _, e in factors(c))) == 1
        m = 4
        choices = list(terms(n, m, (-1, 0, 1)))
        by_square = {}
        for x, a in choices:
            by_square.setdefault(x*x % (c-1), []).append(a)
        for ell in primes_through(127)[1:]:
            if gcd(ell, c*(c-1)) > 1 or jacobi(c, ell) != 1:
                continue
            d = ell*jacobi(ell, c-1)
            for y, b in choices:
                if gcd(y, c-1) != 1:
                    continue
                for a in by_square.get(d*y*y % (c-1), []):
                    h = carry_vector(n, k, d, a, b)
                    if sum(value != 0 for value in h) != 1:
                        continue
                    check(n, k, d, a, b, counts)
                    examples.setdefault(d < 0, (n, k, d, a, b, h))
    print("ternary relative witnesses", len(examples))
    # A multiplier outside the mask supplies a split quadratic test.
    n, k, d = 5, 5, 13
    a, b = (1, 1, -1, 1), (0, 0, -1, 1)
    assert carry_vector(n, k, d, a, b) == [0, 0, 22, 0]
    assert gcd((k << n)-1, -4+8) == 1
    check(n, k, d, a, b, counts)
    assert counts["relative tests"] >= 3
    # For alpha^3 = 3584, (288 + 24 alpha - alpha^2)^2 + 5 (2 alpha^2)^2
    # is a multiple of alpha-1. Divide both coordinates by 32.
    a, b = (9, -14, 42), (0, 28, 0)
    assert gcd(224, 3583) == 1 and jacobi(5, 3583) == -1
    assert carry_vector(9, 7, -5, a, b)[1:] == [0, 0]
    check(9, 7, -5, a, b, counts)
    assert counts["odd relative tests"] == 1
    assert 24**2+5*56**2 == 127*128
    assert (2**3-128) % 5 == 0 and jacobi(1+2+4, 5) == -1
    print("relative square checks including additional witnesses", dict(counts))


if __name__ == "__main__":
    price()
    small_support()
    opposite()
    relative()
