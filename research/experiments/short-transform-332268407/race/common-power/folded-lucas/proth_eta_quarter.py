"""One congruence lattice for all labels in a dyadic divisor block."""

from collections import Counter
from dataclasses import dataclass
from math import gcd, isqrt
from random import Random
from time import process_time

from flint import fmpz_mat, fmpz_mpoly_ctx, fmpz_poly

from proth_eta_columns import factor_pairs
from proth_eta_histogram import COUNT, EXPONENT, direct


RING = fmpz_mpoly_ctx.get(("j", "y"))
J, Y = RING.gens()


def v2(value):
    return (value & -value).bit_length()-1


@dataclass
class Block:
    m: int
    size: int
    r: int
    x: int
    start: int

    def __post_init__(self):
        self.b = 1 << self.r
        self.modulus = 1 << (self.m-self.r)
        self.cut = 3*self.size
        assert self.cut < self.b and 0 < self.x < self.b and self.x % 2
        self.z = pow(self.x, -1, self.b)
        self.k = (self.x*self.z-1)//self.b
        self.a = self.x+self.b*J
        self.other = self.z+self.b*Y
        self.f = self.k+self.z*J+self.x*Y+self.b*J*Y
        self.width = 4*self.start
        limit = self.cut*self.modulus
        left = self.b*self.start
        self.height = 2*max(2, (limit+left-1)//left)

    def norm(self, poly):
        return int(sum(abs(c)*self.width**i*self.height**j
                       for (i, j), c in poly.terms()))

    def cleared(self, poly):
        """Return (x+Bj)^deg_y P(j,(M h-k-zj)/(x+Bj)), using y for h."""
        degree = int(poly.degrees()[1])
        numerator = self.modulus*Y-self.k-self.z*J
        return sum(c*J**i*numerator**j*self.a**(degree-j)
                   for (i, j), c in poly.terms())

    def valuation(self, poly):
        return min(v2(int(c)) for c in self.cleared(poly).coeffs())

    def tangent(self, poly):
        return self.a*poly.derivative(0)-self.other*poly.derivative(1)

    def pair(self, index):
        if self.start <= index < 2*self.start:
            a = self.x+self.b*index
            w = self.b*self.modulus
            h = a-pow(w, -1, a)
            if h < self.cut and h % 3 == 2 and a*a < 1+w*h:
                return a, h//3
        return None


def short_relation(block, degree):
    """Saturate the odd determinant before LLL reduction."""
    n = degree+1
    rank = n*n
    exponents = [(i, j) for i in range(n) for j in range(n)]
    scales = [block.width**i*block.height**j for i, j in exponents]
    rows = []
    for e in range(n):
        polynomial = block.f**(degree-e)*block.modulus**e
        boundary = [Y**i for i in range(e+1)]+[J**i*Y**e for i in range(1, e+1)]
        for term in boundary:
            coeffs = (polynomial*term).to_dict()
            rows.append([coeffs.get(key, 0) for key in exponents])
    for i in range(rank):
        row = [0]*rank
        row[i] = block.modulus**degree
        rows.append(row)
    basis = fmpz_mat(rows).hnf().tolist()[:rank]
    det_exponent = degree*n*(4*degree+5)//6
    assert fmpz_mat(basis).det() == block.modulus**det_exponent
    scaled = fmpz_mat([[value*scale for value, scale in zip(row, scales, strict=True)]
                       for row in basis])
    vector = scaled.lll().tolist()[0]
    poly = RING.from_dict({key: value//scale for key, value, scale
                           in zip(exponents, vector, scales, strict=True)})
    assert block.norm(poly) == sum(abs(int(c)) for c in vector)
    assert block.valuation(poly) >= degree*(block.m-block.r)
    return poly


def roots(poly):
    assert poly and poly.degrees()[1] == 0
    coeffs = [0]*(int(poly.degrees()[0])+1)
    for (i, _), c in poly.terms():
        coeffs[i] = c
    return [int(root) for root, _ in fmpz_poly(coeffs).roots()]


def quadratic_classes(a, b, c, modulus):
    """Disjoint arithmetic progressions solving a*t²+b*t+c=0 mod 2^k."""
    stack = [(a, b, c, modulus, 0, 1)]
    while stack:
        a, b, c, modulus, offset, step = stack.pop()
        common = gcd(a, b, c, modulus)
        modulus //= common
        if modulus == 1:
            yield offset, step
            continue
        a, b, c = ((value//common) % modulus for value in (a, b, c))
        for bit in (0, 1):
            value = (a+b)*bit+c
            if value % 2 == 0:
                stack.append((4*a, 4*a*bit+2*b, value, modulus,
                              offset+step*bit, 2*step))


def line_indices(block, poly):
    """Intersect an affine integer line with the remaining product congruence."""
    coeffs = poly.to_dict()
    p = int(coeffs[(1, 0)])
    q = int(coeffs[(0, 1)])
    c = int(coeffs.get((0, 0), 0))
    common = gcd(p, q)
    if c % common:
        return
    if q < 0:
        common = -common
    p, q, c = p//common, q//common, c//common
    j = (-c*pow(p, -1, q)) % q
    y = -(c+p*j)//q
    lower = (block.start-j+q-1)//q
    upper = (2*block.start-1-j)//q
    if p > 0:
        lower = max(lower, (y-block.height+p-1)//p)
        upper = min(upper, (y-1)//p)
    else:
        lower = max(lower, -((y-1)//(-p)))
        upper = min(upper, (block.height-y)//(-p))
    a = -block.b*q*p
    b = block.z*q-block.x*p+block.b*(q*y-p*j)
    c = int(block.f(j, y))
    for offset, step in quadratic_classes(a, b, c, block.modulus):
        first = lower+(offset-lower) % step
        for t in range(first, upper+1, step):
            yield j+q*t


def eliminate(block, poly, counts):
    """Take a tangent resultant when certified, else specialize the label."""
    assert block.norm(poly) < 1 << block.valuation(poly)
    squarefree = poly//poly.gcd(poly.derivative(0)).gcd(poly.derivative(1))
    for candidate in (squarefree, poly):
        if block.norm(candidate) >= 1 << block.valuation(candidate):
            continue
        if candidate.total_degree() == 1 and candidate.degrees() == (1, 1):
            counts["line"] += 1
            return line_indices(block, candidate)
        tangent = block.tangent(candidate)
        if not tangent or block.norm(tangent) >= 1 << block.valuation(tangent):
            continue
        resultant = candidate.resultant(tangent, 1)
        if resultant:
            counts["tangent"] += 1
            return roots(resultant)
    cleared = block.cleared(poly)
    result = []
    for t in range(block.size):
        h = 2+3*t
        specialized = cleared.subs({1: h})
        if not specialized:
            counts["division"] += 1
            exceptional = block.f-block.modulus*h
            quotient = poly//exceptional
            assert quotient*exceptional == poly
            assert block.valuation(quotient) == block.valuation(poly)-(block.m-block.r)
            assert block.norm(quotient)*block.modulus <= block.norm(poly)
            return eliminate(block, quotient, counts)
        result.extend(roots(specialized))
    counts["label loop"] += 1
    return result


def extract(block, poly, counts):
    indices = eliminate(block, poly, counts)
    return {pair for i in indices if (pair := block.pair(i)) is not None}


def complete(m, bits, r, degree):
    size = 1 << bits
    b = 1 << r
    stop = isqrt(1+((3*size-1) << m))
    expected = sorted((a, t) for a, t in factor_pairs(m, size) if a > 3*size)
    pairs = []
    counts = Counter()
    for x in range(1, b, 2):
        if x > 3*size:
            h = x-pow(1 << m, -1, x)
            if h < 3*size and h % 3 == 2 and x*x < 1+(h << m):
                pairs.append((x, h//3))
        start = 1
        while x+b*start <= stop:
            block = Block(m, size, r, x, start)
            poly = short_relation(block, degree)
            pairs.extend(extract(block, poly, counts))
            start *= 2
    assert sorted(pairs) == expected
    assert direct(t for _, t in pairs) == direct(t for _, t in expected)
    print("Complete", m, bits, "pairs", len(pairs), dict(counts))


def check_quadratics():
    rng = Random(2026)
    for _ in range(1000):
        modulus = 1 << rng.randrange(1, 9)
        a, b, c = (rng.randrange(modulus) for _ in range(3))
        actual = []
        for first, step in quadratic_classes(a, b, c, modulus):
            actual.extend(range(first, modulus, step))
        expected = [i for i in range(modulus) if (a*i*i+b*i+c) % modulus == 0]
        assert sorted(actual) == expected


def wide_label_block():
    # The known factorization of 1+4v^4 supplies a nonempty block.
    v = 70 << 65
    a = 2*v*v-2*v+1
    h = 8*70**4
    assert a*(2*v*v+2*v+1) == 1+(h << 259)
    block = Block(259, COUNT, 103, a % (1 << 103), 1 << 40)
    poly = short_relation(block, 2)
    line = J+Y-2_630_667_468_799
    assert poly % (line**2) == 0 and block.valuation(line) == 68
    assert block.norm(line) == 10_327_248_863_231
    assert list(line_indices(block, line)) == [a >> 103]
    counts = Counter()
    assert extract(block, poly, counts) == {(a, h//3)}
    assert counts == {"line": 1}
    print("Full label width", block.start, "indices, recovered", a >> 103, h//3)


def derivative_check():
    a = 11_795_509_333_313
    expected = {(a, 2)}
    counts = Counter()
    for r, degree, start in ((33, 2, 1024), (43, 4, 1)):
        block = Block(87, 8, r, a % (1 << r), start)
        poly = short_relation(block, degree)
        scanned = {p for i in range(start, 2*start) if (p := block.pair(i))}
        assert extract(block, poly, counts) == scanned == expected
    # Supply a deliberately exceptional component on the second block.
    lifted = (block.f-8*block.modulus)*poly
    assert extract(block, lifted, counts) == expected
    assert counts == {"label loop": 1, "tangent": 2, "division": 1}
    print("Two widths and exceptional component", dict(counts))


def exponent_bounds():
    for d in (1, 2, 4, 8, 32, 128, 1024, 12885):
        rank = (d+1)**2
        # Clear the denominator in the sufficient LLL inequality, rounding
        # log2(d+1) up by using the bit length of d.
        numerator = (2*d*((d+2)*EXPONENT+3*(d+1)*32)
                     +3*(d+1)*(rank-1+4*d.bit_length()))
        r = numerator//(2*d*(4*d+5))+1
        assert 2*r < EXPONENT
        print("Degree", d, "rank", rank, "sufficient seed bits", r)


if __name__ == "__main__":
    start_time = process_time()
    check_quadratics()
    for case in ((13, 1, 7), (17, 2, 9), (19, 2, 10)):
        complete(*case, degree=2)
    wide_label_block()
    derivative_check()
    exponent_bounds()
    print("CPU seconds", round(process_time()-start_time, 3))
