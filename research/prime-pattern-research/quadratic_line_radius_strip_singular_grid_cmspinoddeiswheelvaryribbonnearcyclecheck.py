"""Small exact replays for the rank, field-conjugate and fixed-sieve alternatives."""

from fractions import Fraction as F
from functools import reduce
from itertools import permutations, product
from math import ceil, comb, factorial, gcd, prod
from operator import xor
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband import H
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearbridge import binary_rank
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcube import dependent
from quadratic_line_radius_strip_singular_one_word import Circle48
from quadratic_line_radius_strip_ternary_line import SQUARE, log_interval
from structure import primes_through
from theta_decode import Field


def interpolation():
    f = Field(8)
    z = f.generator(17)
    coeffs = [[f.power(z, 1 << (i+j)) for i in range(4)] for j in range(3)]
    polynomials = [dict() for _ in range(4)]
    for sequence in permutations(range(4)):
        i = sequence[-1]
        terms = {(0, 0, 0): 1}
        for j in range(3):
            root = f.inverse(coeffs[j][sequence[j]])
            for other in sequence[j+1:]:
                c = coeffs[j][other]
                norm = f.inverse(1 ^ f.mul(root, c))
                terms = {key: f.mul(v, norm) for key, v in terms.items()}
                if other != i:
                    for key, v in list(terms.items()):
                        plus = tuple(a+int(k == j) for k, a in enumerate(key))
                        terms[plus] = terms.get(plus, 0) ^ f.mul(v, c)
        for key, v in terms.items():
            polynomials[i][key] = polynomials[i].get(key, 0) ^ v
    total = {}
    for i, terms in enumerate(polynomials):
        assert len(terms) <= 6
        for shift in product(range(2), repeat=3):
            for key, value in terms.items():
                tag = value
                for j, flag in enumerate(shift):
                    if flag:
                        tag = f.mul(tag, coeffs[j][i])
                result = tuple(a+b for a, b in zip(key, shift))
                total[result] = total.get(result, 0) ^ tag
    assert {key: v for key, v in total.items() if v} == {(0, 0, 0): 1}
    rng = Random(5200)
    tape = [rng.randrange(2) for _ in range(160)]
    broken = 0
    for shifts in ((1, 2, 4), (0, 0, 0), (3, 4, 7), (2, 17, 1)):
        def pos(key):
            return sum(x*y for x, y in zip(key, shifts))
        tags = [(pos(b), f.power(z, b[0]+2*b[1]+4*b[2])) for b in product(range(2), repeat=3)]
        outputs = [reduce(xor, (tag*tape[a+s] for s, tag in tags), 0) for a in range(112)]
        for a in range(64):
            pieces = [reduce(xor, (f.mul(v, f.power(outputs[a+pos(key)], 1 << i))
                                   for key, v in terms.items()), 0)
                      for i, terms in enumerate(polynomials)]
            assert reduce(xor, pieces, 0) == tape[a]
            broken += bool(pieces[2])
    assert broken and comb(1 << 20, 34) > 2**476 and 2*factorial(25) < 2**85
    print("interpolation, monomials checked, shifts, omissions", len(total), 256, broken)


def quotient(f, order):
    a = f.generator(order)
    poly = [1]
    for _ in range(f.degree):
        poly = [u ^ f.mul(a, v) for u, v in zip(poly+[0], [0]+poly)]
        a = f.mul(a, a)
    assert max(poly) == 1 and poly[-1]
    weights = [1]
    for b in poly[1:-1]:
        weights.append(b ^ f.mul(a, weights[-1]))
    assert f.mul(a, weights[-1]) == 1
    assert binary_rank(weights) == f.degree
    print("field, binary factor, weight rank", f.degree, hex(sum(v << i for i, v in enumerate(poly))), len(weights))
    if f.degree == 8:
        mask = sum(v << i for i, v in enumerate(poly))
        rem, q = (1 << order)+1, 0
        while rem.bit_length() > f.degree:
            bit = rem.bit_length()-f.degree-1
            q ^= 1 << bit
            rem ^= mask << bit
        assert rem == 0
        basis = []
        for j in range(order):
            word = reduce(xor, (w for i, w in enumerate(weights) if j >= i and q >> (j-i) & 1), 0)
            assert word == f.power(a, j)
            basis.append(word)
        direct = collected = 0
        for i in range(1, 1 << 16):
            # Gray walk, position 16 is a forced zero.
            flip = (i & -i).bit_length()-1
            direct ^= basis[flip]
            bits = (i ^ (i >> 1)) << 1
            collected = reduce(xor, (w for j, w in enumerate(weights)
                                     if (bits & (q << (j+1))).bit_count() % 2), 0)
            assert collected == direct
        print("all 16-slot vectors", 1 << 16)


def price():
    n = 2**24
    primes = primes_through(1129)
    inert = [p for p in primes if 263 <= p <= 677 and p % 6 == 5]
    assert len(inert) == 35 and gcd(prod(inert), n+1) == 1
    assert 280 < prod(inert).bit_length() <= 328
    assert (n+1) == 97*257*673 and 24*(2749-24)+1 == 65401
    ratio = F(prod(primes), prod(p-1 for p in primes))
    lo, hi = log_interval(3)
    p0, p1 = ratio/(H*hi), ratio/(H*lo)
    delta = F(1, 2**25)
    four, fa, fb = dependent(24)
    lower = {}
    upper = {}
    for j, omitted in enumerate((0, 0, 0, four, fa+fb), 1):
        lower[j] = (1-delta)*(comb(n, j)-omitted)*p0**j
        upper[j] = (1+delta)*((comb(n, j)-omitted)*p1**j+omitted*p1**(j-1))
    t, r = F(".764"), F(".753")
    low = t*lower[1]-t**2*upper[2]+t**3*lower[3]-t**4*upper[4]
    high = r*upper[1]-r**2*lower[2]+r**3*upper[3]-r**4*lower[4]+r**5*upper[5]
    print("sieve event", float(low), float(high), "fixed product bits", prod(inert).bit_length())
    assert low > F(".502729") and high < F(".499153")
    assert F("3.68")**64/factorial(64) < F(1, 2**90)
    assert 2*F("1.84")**65/factorial(65) < F(1, 2**200)
    for b, left, right in ((26, ".39164", ".39308"), (45, ".22651", ".22688"), (64, ".15930", ".15949")):
        minimum = F("12.59689")/(F("1.782")*(b*hi+1/(2*b*hi)))
        maximum = F("12.59690")/(F("1.781")*(b*lo-1/(2*b*lo)))
        assert F(left) < minimum < maximum < F(right)
        assert F("1024.01")/(n*minimum) < F(".000384")
        needed = ceil(t*n*F(right))
        years = [((needed+1)*(498291255*SQUARE+830488157*op)+75*86400+7200)/(36525*864)
                 for op in (F(0), F(".001"))]
        print("TF, endpoints, quotas, T4 years", b, float(minimum), float(maximum),
              ceil(r*n*F(left)), needed, [round(float(y), 3) for y in years])


if __name__ == "__main__":
    interpolation()
    quotient(Field(8), 17)
    quotient(Circle48(), (1 << 24)+1)
    price()
