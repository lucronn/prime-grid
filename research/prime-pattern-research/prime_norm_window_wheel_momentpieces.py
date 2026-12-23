"""Finite checks for affine pieces of the vertical power curve."""

from collections import Counter
from itertools import product
from math import factorial, prod

from flint import fmpz_mat


def hull(points, modulus):
    start = points[0]
    generators = [[x**i-start**i for i in range(1, 5)] for x in points[1:]]
    generators.extend([[modulus*int(i == j) for i in range(4)] for j in range(4)])
    matrix = fmpz_mat(generators).hnf()
    basis = tuple(tuple(map(int, row)) for row in matrix.tolist() if any(row))
    return basis, int(abs(fmpz_mat(basis).det()))


def classes():
    for d in range(6):
        count = 1 << d
        modulus = 1 << (4*d+3)
        kernels = set()
        for c in range(count):
            points = [c+count*j for j in range(12)]
            basis, index = hull(points, modulus)
            assert (basis, index) == hull(points[:5], modulus)
            assert index == 32*count**10
            assert hull(points, modulus//2)[1]*2 == index
            kernels.add(basis)
            for other in range(c):
                difference = (other+count)**2-other**2-(2*c+count)*count
                assert difference % (2*count**2)
        assert len(kernels) == count
        print("pieces", count, "index log", index.bit_length()-1,
              "kernels", len(kernels), "prepared ratio at b+d", count/(2**d))


def subsets():
    largest = Counter()
    for mask in range(1, 256):
        points = [i for i in range(8) if mask >> i & 1]
        size = len(points)
        _, index = hull(points, 8)
        assert index*size**10 <= (5*8)**10
        largest[size] = max(largest[size], index)
        if size >= 5:
            vandermonde = prod(y-x for i, x in enumerate(points[:5]) for y in points[:i])
            assert vandermonde % index == 0
    print("subset maxima mod 8", dict(largest))
    assert largest[8] == 32


def valuation(x):
    return (x & -x).bit_length()-1 if x else 100


def derivative():
    counts = Counter()
    modulus = 512
    for a, b, c, d in product(range(8), repeat=4):
        if not ((a | b | c | d) & 1):
            continue
        r, origin = min((valuation(a+2*b*x+3*c*x*x+4*d*x**3), x) for x in range(4))
        assert r <= 3
        values = {(x*(a+x*(b+x*(c+d*x)))) % modulus
                  for x in range(origin, origin+modulus, 2**(r+1))}
        assert len(values) == modulus//(2**(2*r+1))
        assert len({v % (2**(2*r+1)) for v in values}) == 1
        counts[r] += 1
    assert counts.total() == 8**4-4**4 and counts[3] > 0
    print("primitive derivatives", dict(counts))


def price():
    for d in (0, 1, 2, 4, 8, 16, 32):
        branches = 2**d
        for increase in (d, d+1):
            setups = branches*2**(-increase)
            tuples = branches*2**(9*increase-10*d)
            assert (setups, tuples) == ((1, 1) if increase == d else (.5, 512))
        print("log pieces", d, "shared index log upper", 4*d+28,
              "required", 10*d+5)
    assert factorial(4)*factorial(3)*factorial(2) == 9*32
    assert 4*4+28 < 10*4+5


if __name__ == "__main__":
    classes()
    subsets()
    derivative()
    price()
