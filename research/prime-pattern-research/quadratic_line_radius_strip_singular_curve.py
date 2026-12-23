"""Finite checks of the elliptic substitution and primitive support witnesses."""

from collections import Counter
from fractions import Fraction
from math import isqrt

from primitive import multiply
from quadratic_line_radius_strip_cubic_proof import log_bounds
from quadratic_line_radius_strip_primitive_orbits import tables
from quadratic_line_radius_strip_singular_section import parameters, unit_power


def bounds():
    steps = 209_590_315
    lo2, hi2 = log_bounds(Fraction(2))
    lo3, hi3 = log_bounds(Fraction(3))
    bits = 332_192_789
    assert bits < steps*lo3/hi2 < steps*hi3/lo2 < bits+1
    elementary = (bits+8)//5
    modular = 110_730_919
    assert 5*elementary-8 <= bits
    assert 3*modular + (18*modular).bit_length() <= bits
    print("floor log2 m, elementary k, modular k", bits, elementary, modular)


def witnesses(k):
    precision = 1 << 16
    modulus = 1 << k
    mask = (1 << precision) - 1
    # The geometric sums place ones at multiples of the stride.
    progression = mask//((1 << modulus)-1)
    multiples = ((1 << (precision + (-precision) % 3))-1)//7
    nonmultiples = mask ^ multiples
    theta = sum(1 << (t*t) for t in range(1, isqrt(precision)+1, 2))
    square = sum(1 << (2*t*t) for t in range(1, isqrt(precision//2)+1, 2))
    power = theta
    maximum = skipped = checks = 0
    for b in range(1, modulus, 2):
        for c in range(b % 8, modulus, 8):
            hits = power & (progression << c)
            primitive = hits & nonmultiples
            assert primitive, (k, b, c)
            first = (hits & -hits).bit_length()-1
            u = (primitive & -primitive).bit_length()-1
            assert u % modulus == c and u % 3
            assert u <= 18*b.bit_count()*modulus**3
            assert u < 2**(5*k-8)
            skipped += first != u
            maximum = max(maximum, u)
            checks += 1
        power = multiply(power, square) & mask
    print("k, classes, first divisible by 3, max primitive index", k, checks, skipped, maximum)


def elliptic_unit(steps, degree):
    """g(T^steps(P)) / P^(3^steps), by successive formal cube roots."""
    mask = (1 << (degree+1))-1
    v = 1
    for i in range(1, steps+1):
        shift = 3**i
        cube = unit_power(v, 3, degree)
        if shift > degree:
            v = cube
            continue
        precision = degree + shift
        inverse = pow(3, -1, 1 << precision.bit_length())
        root = unit_power(1 ^ (cube << shift), inverse, precision)
        v = (root ^ 1) >> shift
        assert v & 1
    if 3**steps > degree:
        return v
    p = (v << 3**steps) & mask
    factor = unit_power(1 ^ p, 8, degree)
    cube = multiply(p, multiply(p, p) & mask) & mask
    return multiply(multiply(v, factor) & mask, 1 ^ cube) & mask


def centers(exponents):
    _, mark = tables(3**max(exponents)+1029)
    stats = Counter()
    jacobian = sum(1 << i for i in (0, 8, 32, 40, 12, 20, 44, 52))
    projected = sum(1 << i for i in (8, 20, 32, 44))
    for s in exponents:
        m = 3**s
        start = m+5
        for A in range(start+(64-start) % 288, start+1025, 288):
            assert A % 32 == 0 and A % 9 == 1
            L, M, J = parameters(A, m)
            if J >= 32:
                continue
            assert M % 32 == 0 and (L-5) % 3 == 2
            gap = A-start
            value = unit_power(elliptic_unit(s, gap), M+1, gap)
            answer = (multiply(value, projected) >> gap) & 1
            assert answer == (multiply(value, jacobian) >> gap) & 1
            omitted = (multiply(value ^ (value << 3), projected) >> gap) & 1
            truth = sum(mark[A-m*t*t] for t in range(1, isqrt((A-5)//m)+1, 2)) % 2
            assert answer == truth, (s, A, M, gap)
            stats["rows"] += 1
            stats["ones"] += answer
            stats["omitted errors"] += omitted != truth
            stats["s"+str(s)] += 1
    assert all(stats["s"+str(s)] for s in exponents)
    print("Endpoint checks", dict(stats))


if __name__ == "__main__":
    bounds()
    for k in range(3, 9):
        witnesses(k)
    centers((1, 3, 5))
    centers((7, 9))
