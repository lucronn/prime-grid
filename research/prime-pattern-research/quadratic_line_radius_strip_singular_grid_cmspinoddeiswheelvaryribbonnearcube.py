"""Independent finite controls for the 24-shift affine wheel acquisition."""

from collections import Counter
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import comb, gcd, prod
from operator import xor

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearband import D_BITS, H, K, divisor_bit
from quadratic_line_radius_strip_primitive_hecke import euler_product
from quadratic_line_radius_strip_riesel import mark
from quadratic_line_radius_strip_ternary_line import log_interval, pairs
from structure import primes_through
from theta_decode import Field


def det(rows):
    if not rows:
        return 1
    return sum((-1)**j*v*det(tuple(r[:j]+r[j+1:] for r in rows[1:]))
               for j, v in enumerate(rows[0]) if v)


def matrices():
    sizes = []
    for width in range(1, 5):
        counts = Counter()
        seen = set()
        for rows in combinations(product((0, 1), repeat=width), width):
            index = abs(det(rows))
            if not index:
                continue
            augmented = ((1,)+(0,)*width,)+tuple((1, *row) for row in rows)
            for j in range(width+1):
                minors = [abs(det(tuple(row[:j]+row[j+1:] for row in augmented[:i]+augmented[i+1:])))
                          for i in range(width+1)]
                assert max(minors) <= 3 and sum(minors) <= 15*index
            counts[index] += 1
            if index not in seen:
                seen.add(index)
                differences = {tuple(sum(x*y for x, y in zip(row, t)) % index for row in rows)
                               for t in product(range(index), repeat=width)}
                assert len(differences) == index**(width-1)
        sizes.append(max(counts))
        print("matrix size, invertible unordered row sets by index", width, dict(counts))
    assert sizes == [1, 1, 2, 3]


def rank(points):
    # Eliminate the constant column by moving the first vertex to the origin.
    pivot = points[0]
    rows = [point ^ pivot for point in points[1:]]
    columns = sorted({sum(((v >> j) & 1) << i for i, v in enumerate(rows))
                      for j in range(max(points).bit_length())} - {0})
    key = tuple(columns), len(rows)
    if key not in rank_cache:
        basis = {}
        for code in columns:
            col = [(code >> i) & 1 for i in range(len(rows))]
            for i in sorted(basis):
                u = basis[i]
                col = [u[i]*a-col[i]*b for a, b in zip(col, u)]
            if any(col):
                basis[next(i for i, v in enumerate(col) if v)] = col
        rank_cache[key] = 1+len(basis)
    return rank_cache[key]


rank_cache = {}


def dependent(d):
    n = 1 << d
    four = n*(3**d-2*n+1)//8
    five_a = (n-4)*four
    five_b = (8**d-3*6**d+3*4**d-2**d)//6
    return four, five_a, five_b


def distinct_sets():
    for d in range(2, 5):
        vertices = range(1 << d)
        quads = {sum(1 << x for x in s) for s in combinations(vertices, 4) if rank(s) < 4}
        types = Counter()
        for s in combinations(vertices, 5):
            value = rank(s)
            assert value in (4, 5)
            if value == 4:
                mask = sum(1 << x for x in s)
                hits = sum((mask ^ (1 << x)) in quads for x in s)
                assert hits <= 1
                types[hits] += 1
        assert (len(quads), types[1], types[0]) == dependent(d)
        print("dimension and exceptions", d, dependent(d))
    # Counts of contained quadrilaterals via the subset zeta transform.
    counts = [int(mask in quads) for mask in range(1 << 16)]
    for i in range(16):
        step = 1 << i
        for start in range(step, 1 << 16, 2*step):
            for j in range(start, start+step):
                counts[j] += counts[j-step]
    tight = improved = 0
    for mask, b in enumerate(counts):
        z = mask.bit_count()
        raw = z-comb(z, 2)+2*comb(z, 4)-5*comb(z, 5)
        bound = raw+2*(z-5)*b
        assert bound <= int(1 <= z <= 2)
        tight += bound == int(1 <= z <= 2)
        improved += bound > raw
    print("masks, equality, strict increase", len(counts), tight, improved)

    # Recover every minimal five-point relation from three binary columns.
    relations = set()
    for rows in combinations(list(product((0, 1), repeat=4))[1:], 3):
        coeff = tuple((-1)**j*det(tuple(row[:j]+row[j+1:] for row in rows))
                      for j in range(4))
        coeff = (-sum(coeff), *coeff)
        if all(coeff):
            scale = gcd(*coeff)*(1 if coeff[0] > 0 else -1)
            relations.add(tuple(x//scale for x in coeff))
    assert len(relations) == 20
    for relation in relations:
        assert sum(sum(a*b for a, b in zip(relation, column)) == 0
                   for column in product((0, 1), repeat=5)) == 8
    print("minimal circuit types", len(relations))


def correlations():
    # On Z/8 the grid on 0,1,3,4 has nonconstant Fourier modulus <= 1/2.
    # The operator norm also controls indicator vectors after their DC parts are removed.
    probs = []
    for mask in range(256):
        shifted = [((mask << j) | (mask >> (8-j))) & 255 for j in (0, 1, 3, 4)]
        probs.append(shifted)
    unequal = 0
    for a, shifted in enumerate(probs):
        for b in range(256):
            u, v = a.bit_count(), b.bit_count()
            hits = sum((t & b).bit_count() for t in shifted)
            assert 4*(2*hits-u*v)**2 <= u*(8-u)*v*(8-v)
            unequal += 2*hits != u*v
    print("binary translations, differing from uniform", 256**2, unequal)


def cube_controls(exponents):
    field = Field(8)
    z = field.generator(17)
    counts = Counter()
    for d in exponents:
        modulus = 1 << d
        step = 30*modulus
        c0 = 2*pow(modulus, -1, 15) % 15
        c0 += 15 if c0 % 2 == 0 else 0
        base = 4*step+modulus*c0-1
        bound = (base+36*step-7)//24
        bits = euler_product(bound, (1, 2, 4))
        for shifts in ((1, 2, 4, 8), (0, 2, 2, 5), (5, 3, 6, 7), (3, 3, 3, 3)):
            # Multiply four literal binomials with cancellations before the terminal read.
            mask = {0: 1}
            for j, delta in enumerate(shifts):
                twist = field.power(z, 1 << j)
                old = tuple(mask.items())
                for i, v in old:
                    mask[i+delta] = mask.get(i+delta, 0) ^ field.mul(v, twist)
            for a in range(8):
                top = base+step*(a+sum(shifts))
                address = (top-7)//24
                actual = reduce(xor, (tag for i, tag in mask.items()
                                      if bits >> (address-i*(step//24)) & 1), 0)
                expected = wrong = 0
                for slot in range(16):
                    offset = sum(delta for j, delta in enumerate(shifts) if slot >> j & 1)
                    value = base+step*(a+offset)
                    ordinary = pairs(value) % 2
                    assert ordinary == mark(value) == divisor_bit(value*25*121)
                    counts["visits"] += 1
                    counts["already inert"] += value % 11 == 0
                    if ordinary:
                        expected ^= field.power(z, 15-slot)
                        wrong ^= field.power(z, slot)
                assert expected == actual
                counts["words"] += 1
                counts["reverse errors"] += wrong != actual
    print("cube", exponents, dict(counts))


def common_digits():
    checks = Counter()
    # Include repeated denominators. The proof only needs the product to be odd.
    for primes in ((5, 11, 17, 23), (5, 5, 11, 11)):
        y = 1 << 48
        q = prod(r*r for r in primes)
        width = (q*4*16).bit_length()
        for nums in (*product((0, 1, 7), repeat=4), (1, 2, 3, 4)):
            steps = []
            for j, (a, r) in enumerate(zip(nums, primes)):
                den = r*r
                delta = a*y//den+j
                hi = (q//den)*a
                lo = (q//den)*(den*j-a*y % den)
                assert q*delta == hi*y+lo
                steps.append((hi, lo))
            low = sum(min(0, b) for _, b in steps)
            top = sum(v*y+max(0, w) for v, w in steps)
            residues, upper, lower = set(), set(), set()
            exponents = []
            for mask in range(16):
                term = sum(max(0, -w) if mask >> j & 1 else v*y+max(0, w)
                           for j, (v, w) in enumerate(steps))
                high_part, low_part = divmod(term, y)
                assert low_part < 1 << width and (term+low) % q == 0
                residues.add(high_part % q)
                upper.add(high_part)
                lower.add(low_part)
                exponents.append(term)
            if len(residues) == 16:
                assert len(upper) == len(lower) == 16
                checks["full minors"] += 1
                checks["repeated prime minors"] += len(set(primes)) < 4
            else:
                checks["residue collisions"] += 1
            for anchor in (0, (1 << width)-1, 3*y-100):
                correction = (-anchor-low) % (1 << width)
                middle = set()
                plain = set()
                for mask in range(16):
                    addr = anchor+sum(v*y+w for j, (v, w) in enumerate(steps) if mask >> j & 1)
                    assert anchor+correction+top-exponents[mask] == addr+correction
                    middle.add((addr+correction) % y >> width)
                    plain.add(addr % y >> width)
                assert middle == {((anchor+correction+top) % y) >> width}
                checks["rows"] += 1
                checks["carry splits"] += len(plain) > 1
    assert checks["carry splits"] and checks["repeated prime minors"] and checks["residue collisions"]
    print("middle", dict(checks))


def physical():
    n = 1 << 24
    four, five_a, five_b = dependent(24)
    i4, i5 = comb(n, 4)-four, comb(n, 5)-five_a-five_b
    primes = primes_through(1129)
    ratio = F(prod(primes), prod(p-1 for p in primes))
    p_low, p_high = (ratio/(H*x) for x in reversed(log_interval(3)))
    eps = F(1, 2**25)
    assert (1+F(151, 2**60))*(1+F(1, 2**61))**5 < 1+F(1, 2**52)
    assert (1+F(1, 2**52))*F(H, H-1)**5 < 1+eps
    assert 59*(F(1, 2**74)+F(22, 7*2**80))+F(1, 2**74) < F(1, 2**68)
    assert (3**24-1)//2 < 2**38
    common = (1-eps)*(n*p_low+2*i4*p_low**4)
    negative = (1+eps)*(comb(n, 2)*p_high**2+5*i5*p_high**5)
    print("rank exceptions", four, five_a, five_b)
    for weight in (5, 3):
        credit = common-negative-(1+eps)*(weight*five_a+5*five_b)*p_high**4
        net = credit-F(".00028")-F(".002002")-F(1, 2**50)
        print("dependent weight, credit and floor", weight, float(credit), float(net))
        assert net > F(".525")
    assert K+180-5029 == 166091555
    assert 24*206+80+5 == 5029 and D_BITS > 4096
    print("accepted bits, bytes", K+300+24*389, (K+300+24*389+7)//8)


if __name__ == "__main__":
    matrices()
    distinct_sets()
    correlations()
    cube_controls((5, 7))
    cube_controls((9, 11))
    common_digits()
    physical()
