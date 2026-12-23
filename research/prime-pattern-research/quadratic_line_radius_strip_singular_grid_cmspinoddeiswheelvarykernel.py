"""Simultaneous supersingular weights in the algebra of primitive abscissae."""

from functools import cache, reduce
from math import gcd, prod
from operator import xor

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarybridge import factors
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarycyclic import divide, primitive
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryhecke import divisors
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import multiply
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalslope import prime


def product(a, b):
    return multiply(a, b, a.bit_length()+b.bit_length())


def common(a, b):
    while b:
        a, b = b, divide(a, b)[1]
    return a


def exact(a, b):
    quotient, remainder = divide(a, b)
    assert not remainder
    return quotient


@cache
def psi(n):
    if n <= 4:
        return (0, 1, 1, 18, 1)[n]
    k = n//2
    if n % 2:
        def cubic(i):
            return product(psi(i), product(psi(i), psi(i)))
        return product(psi(k+2), cubic(k)) ^ product(psi(k-1), cubic(k+1))
    left = product(psi(k+2), product(psi(k-1), psi(k-1)))
    right = product(psi(k-2), product(psi(k+1), psi(k+1)))
    return product(psi(k), left ^ right)


@cache
def primitive_modulus(n):
    modulus = psi(n)
    for d in divisors(n)[1:-1]:
        modulus = exact(modulus, primitive_modulus(d))
    return modulus


class Algebra:
    def __init__(self, n):
        self.modulus = primitive_modulus(n)
        self.degree = self.modulus.bit_length()-1
        self.phi = sum(gcd(i, n) == 1 for i in range(n))
        self.groups = prod((p+1)*p**(e-1) for p, e in factors(n).items())
        assert self.degree == self.phi*self.groups//2

    def mul(self, a, b):
        return divide(product(a, b), self.modulus)[1]

    def sq(self, a):
        return self.mul(a, a)

    def power(self, a, k):
        value = 1
        while k:
            if k % 2:
                value = self.mul(value, a)
            a = self.sq(a)
            k //= 2
        return value

    def inverse(self, a):
        g, h = self.modulus, a
        r, s = 0, 1
        while h:
            quotient, remainder = divide(g, h)
            g, h = h, remainder
            r, s = s, r ^ product(quotient, s)
        assert g == self.mul(r, a) == 1
        return r

    def multiple(self, i):
        numerator = self.mul(psi(i-1), psi(i+1))
        return 2 ^ self.mul(numerator, self.inverse(self.sq(psi(i))))

    def invariant(self, x):
        return self.power(self.sq(self.sq(x)) ^ x, 3)

    def duplicate(self, coeffs):
        # Divide the numerator by 1+t^2*x^2 in increasing t-degree.
        length = min(15, 2*len(coeffs))
        squares = [self.sq(x) for x in coeffs]
        result = [0]*length
        for i in range(length):
            if i % 4 == 0:
                result[i] = self.sq(squares[i//4])
            if i % 2:
                result[i] = squares[i//2]
            for j in range(i//2):
                result[i] ^= self.mul(squares[j], result[i-2*j-2])
        return result

    def lift(self, x):
        coeffs = [x]
        for _ in range(4):
            coeffs = self.duplicate(coeffs)
        return coeffs

    def masses(self, bit, exceptional):
        assert self.sq(bit) == bit
        roots = common(bit ^ 1, self.modulus)
        total = roots.bit_length()-1
        short = common(roots, exceptional).bit_length()-1
        unit = 4*self.phi
        assert short % unit == (total-short) % (3*unit) == 0
        return short//unit, (total-short)//(3*unit)


def replay(n):
    ring = Algebra(n)
    values = [ring.multiple(i) for i in range(1, (n+1)//2)]
    assert values[0] == 2 and values[1] == ring.sq(ring.sq(2))
    exceptional = 1
    for i, x in enumerate(values, 1):
        if i > 1 and any((i*i+d*i+1) % n == 0 for d in (-1, 1)):
            difference = ring.invariant(x) ^ ring.invariant(2)
            extra = common(exact(ring.modulus, exceptional), difference)
            exceptional = product(exceptional, extra)

    def power_sum(k):
        value = reduce(xor, (ring.power(x, k) for x in values))
        assert ring.sq(ring.sq(value)) == value
        return value

    p3, p9, p15, p21 = map(power_sum, (3, 9, 15, 21))
    trace = p3 ^ p9 ^ ring.sq(p3 ^ p9)
    slope = 1 ^ ring.sq(reduce(xor, (ring.inverse(1 ^ ring.power(x, 3)) for x in values)))
    assert ring.power(slope, 3) == 1
    jet = p15 ^ ring.sq(p15 ^ p9 ^ p21)
    if n <= 31:
        sums = [reduce(xor, column) for column in zip(*(ring.lift(x) for x in values))]
        assert sums[0] == power_sum(1)
        expected = (ring.sq(p3), p3 ^ ring.sq(p3), p9 ^ ring.sq(p9),
                    trace, p15 ^ ring.sq(p15) ^ p9 ^ ring.sq(p21))
        assert tuple(sums[j] for j in (2, 5, 8, 11, 14)) == expected
        direct = sums[14] ^ sums[11]
        for i in (2, 5, 8):
            direct ^= sums[i] ^ ring.sq(sums[i])
        assert direct == jet

    weight = ring.mul(slope ^ ring.sq(slope), trace)
    all_orbits = ring.masses(1, exceptional)
    traced = ring.masses(trace, exceptional)
    weighted = ring.masses(weight, exceptional)
    assert trace == 1
    assert sum(weighted) % 2 == primitive(n) == prime(n)
    print(n, "degree", ring.degree, "kernels", ring.groups, "orbits", all_orbits,
          "trace", traced, "weight", weighted, "trace constant", trace == 1)


if __name__ == "__main__":
    for level in (7, 31, 55):
        replay(level)
