"""Exact phase-elimination, overlap and Fourier controls for orbit_norm.md."""

from collections import Counter
from functools import cache
from itertools import combinations_with_replacement, product
from math import gcd, isqrt, prod
from typing import NamedTuple

from probe import HI, LO, M


class LinearIdeal(NamedTuple):
    base: tuple[int, int]
    exponent: int
    rotation: int
    numerator: int
    denominator: int
    index: int
    root: int


def linear_ideal(order, base, exponent, rotation):
    a, b = (value**exponent for value in base)
    degree = order//2
    full = a**degree + b**degree
    index = full//(full & -full)
    inverse = pow(rotation, -1, order)
    root = pow(a*pow(b, -1, index), inverse, index)
    assert pow(root, degree, index) == index-1
    return LinearIdeal(base, exponent, rotation, a, b, index, root)


@cache
def short_relation(order, u, v):
    edge = isqrt(order)
    residues = {}
    for i, j in product(range(edge+1), repeat=2):
        residue = (i*u+j*v) % order
        if residue in residues:
            x, y = residues[residue]
            assert x != i and y != j
            return i-x, j-y
        residues[residue] = i, j
    raise ArithmeticError("missing collision")


def independent_integer(order, first, second):
    a, b = short_relation(order, first.rotation, second.rotation)
    top = bottom = 1
    for ideal, power in ((first, a), (second, b)):
        x, y = ideal.numerator, ideal.denominator
        if power < 0:
            x, y = y, x
        top *= x**abs(power)
        bottom *= y**abs(power)
    assert top != bottom
    return abs(top-bottom)//gcd(top, bottom)


def dependent_index(order, first, second):
    g = gcd(first.exponent, second.exponent)
    phase = (first.rotation*second.exponent-second.rotation*first.exponent)//g
    if phase % order:
        return 1
    a, b = first.base
    expected = a**(g*order//2)+b**(g*order//2)
    return expected//(expected & -expected)


def overlaps():
    counts = Counter()
    for order in (32, 64):
        entries = [linear_ideal(order, base, exponent, rotation)
                   for base, exponent, rotation in
                   product(((2, 1), (3, 1), (3, 2)), (1, 2, 3, 5, 6, 9, 15), range(1, 16, 2))]
        for first, second in combinations_with_replacement(entries, 2):
            common = gcd(first.index, second.index, first.root-second.root)
            value = pow(first.root, second.rotation, first.index)
            assert common == gcd(first.index, second.denominator*value-second.numerator)
            if first.base == second.base:
                assert common == dependent_index(order, first, second)
                assert gcd(common, first.index//common) == 1
                assert gcd(common, second.index//common) == 1
                counts["dependent"] += 1
                counts["compatible"] += common > 1
            else:
                assert independent_integer(order, first, second) % common == 0
                counts["independent"] += 1
                counts["independent hits"] += common > 1
    print("ideal pairs", dict(counts))


def coset_controls():
    order, p = 12, 97
    root = next(a for a in range(2, p) if pow(a, order, p) == 1
                and pow(a, 6, p) != 1 and pow(a, 4, p) != 1)
    cosets = []
    for n in (1, 2, 3, 4, 6, 12):
        for offset in range(order//n):
            mask = sum(1 << j for j in range(offset, order, order//n))
            coefficient = pow(root, -n*offset, p)
            cosets.append((mask, n, coefficient))
    checked = cancelled = 0
    for terms in combinations_with_replacement(cosets, 3):
        for signs in product((-1, 1), repeat=3):
            grouped = list(zip(terms, signs))
            profile = [sum(e*((mask >> i) & 1) for (mask, _, _), e in grouped)
                       for i in range(order)]
            energy = sum(v*v for v in profile)
            gram = sum(e*f*(a & b).bit_count() for (a, _, _), e in grouped
                       for (b, _, _), f in grouped)
            assert gram == energy
            checked += 1
            if energy:
                support = sum(v != 0 for v in profile)
                assert support*sum(order//n for _, n, _ in terms) >= order
                continue
            cancelled += 1
            # Each side has degree at most 36, so 37 values determine it.
            for x in range(37):
                values = [1-coeff*pow(x, n, p) for _, n, coeff in terms]
                left = prod(v for v, e in zip(values, signs) if e > 0)
                right = prod(v for v, e in zip(values, signs) if e < 0)
                assert (left-right) % p == 0
    assert {0}.isdisjoint({4}) and {0, 4} <= set(range(0, 12, 4))
    print("signed coset triples, polynomial cancellations", checked, cancelled)


def limits():
    # Use powers of R=2^floor(s/32), never the giant integer itself.
    min_bits, max_bits = 4096//32, M//32
    assert min_bits == 128 and 1+2*max_bits*HI < 2**23 and 1+M*HI < 2**27
    assert 1+3*23 < min_bits and 4*M*HI < 2**29
    assert (12*30**6)**2 * 3**11 < 2**84
    # Matveev correction <2^94 R^7 per cycle; length >=R^30/4.
    assert 42 + 23 + 27 + 1 < 94 and 96+1 < min_bits
    assert 2*HI < 2 and 4+2 < 2**min_bits
    # Signed energy >=R^-4 versus <3R^-7 + R^-9 + R^-10.
    assert LO > 1/2 and 3+1+1 < 2**(3*min_bits)
    print("target log2 R, lower exponent of denominator log norm, prime bound exponent",
          max_bits, M-1-8*max_bits, M-1-max_bits)


if __name__ == "__main__":
    limits()
    overlaps()
    coset_controls()
