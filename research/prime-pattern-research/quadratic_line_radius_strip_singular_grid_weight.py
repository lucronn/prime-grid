"""Derivative projection on U times the Eisenstein polynomials."""

from fractions import Fraction
from math import ceil, factorial, prod

from quadratic_line_radius_strip_singular_grid_aligned import center, production
from quadratic_line_radius_strip_singular_grid_ray import L, Y
from structure import primes_through


def add(poly, monomial, coefficient):
    if not coefficient:
        return
    value = poly.get(monomial, 0)+coefficient
    if value:
        poly[monomial] = value
    else:
        poly.pop(monomial, None)


def combine(left, right, scale=1):
    out = left.copy()
    for term, value in right.items():
        add(out, term, value*scale)
    return out


def raise_weight(poly):
    # A = 12 Q d/dQ. One factor of U in every monomial.
    out = {}
    for (a, b, c), value in poly.items():
        add(out, (a+1, b, c), (4+a+4*b+6*c)*value)
        add(out, (a-1, b+1, c), -a*value)
        add(out, (a, b-1, c+1), -4*b*value)
        add(out, (a, b+2, c-1), -6*c*value)
    return out


def lower_weight(poly):
    out = {}
    for (a, b, c), value in poly.items():
        add(out, (a-1, b, c), a*value)
    return out


def repeat_raising(poly, count):
    for _ in range(count):
        poly = raise_weight(poly)
    return poly


def project(poly, k):
    answer = {}
    r = 0
    multiple = 1
    while poly:
        answer = combine(answer, repeat_raising(poly, r), Fraction((-1)**r, multiple))
        r += 1
        multiple *= r*(k-r-1)
        poly = lower_weight(poly)
    assert not lower_weight(answer)
    return answer


def loss(d):
    return max(0, (2*d+3).bit_length()-3)


def projection():
    tested = terms = 0
    for d in range(10):
        for c in range(d//3+1):
            for b in range((d-3*c)//2+1):
                a = d-2*b-3*c
                poly = {(a, b, c): 1}
                k = 4+2*d
                comm = combine(lower_weight(raise_weight(poly)),
                               raise_weight(lower_weight(poly)), -1)
                assert comm == {(a, b, c): k}
                assert not project(raise_weight(poly), k+2)
                restored = {}
                current = poly
                for j in range(a+1):
                    weight = k-2*j
                    upper = prod(range(weight, weight+j))
                    divisor = factorial(j)*upper
                    part = project(current, weight)
                    restored = combine(restored, repeat_raising(part, j), Fraction(1, divisor))
                    for r in range(a-j+1):
                        bottom = prod(range(weight-r-1, weight-1))
                        scale = Fraction(4**(j+r)*factorial(a),
                                         factorial(a-j-r)*divisor*factorial(r)*bottom)
                        assert (scale*2**loss(d)).denominator % 2 == 1
                        terms += 1
                    current = lower_weight(current)
                assert restored == poly
                tested += 1
    print("Monomials and normalized multipliers", tested, terms)


def intervals():
    total = 0
    for start in range(1, 129):
        for width in range(1, 33):
            values = [v & -v for v in range(start, start+width+1)]
            bound = width-width.bit_count()+(start+width).bit_length()-1
            block = prod(values)
            assert max(block//v for v in values) <= 1 << bound
            total += width+1
    print("Intervals with an omitted integer", total)


def blocks(h):
    return 2*(h//24)+min(2, (h % 24+7)//8)


def required(s):
    d = 2**(s-3)-1
    return (1+3*d+d-d.bit_count()+loss(d))*blocks(1+d//2)


def smaller_mandatory():
    forced = required(15)
    degree = 768
    pi = Fraction("3.14")
    x = 2**44
    disc = degree*(4+10*Fraction(".694")+Fraction("1.1"))
    bracket = (2*degree*(Fraction(31, 8*pi)+1/(4*pi)+Fraction(6, 30))
               +(1/(2*pi)+Fraction(3, 30))*disc)
    rough = (2**22*bracket+degree*(Y+forced+1))*31/(x-2)
    # One prescribed (u,v) modulo 32 in the box of radius sqrt(Y).
    below_wheel = 364**2
    assert 5793**2 > Y and 2*5793/32+1 < 364
    delta = (2**22*bracket+degree*(below_wheel+forced+1))*31/(x-2)
    print("Coarse deletion error and refined bound", float(rough), float(delta))
    assert delta < Fraction(".04")
    small_half = (1-Fraction(".04"))*(x-2)/(degree*31)
    small_trials = 2**34*(forced+Fraction(1, 2))/small_half
    # The large stock uses the previous discriminant bound with extra deletions.
    big_error = (2**50*5_248_196_960+degree*(Y+forced+1))*70/(2**100-2)
    assert big_error < Fraction(".0004")
    large_half = (1-Fraction(".0004"))*(2**100-2)/(degree*70)
    large_trials = 2**92*2_100_000/(2*large_half)
    bits = 44*(forced+1)+100*2_063_687
    top = L+12+10*(2**9-1)
    assert bits+12 < L and top < 3*117_510_945-2
    print("Small field disc log, bracket and sign error cap, fresh error",
          ceil(disc), ceil(bracket), float(delta), float(big_error))
    print("Pair trials (small, large), random bytes, bits, height cap",
          ceil(small_trials), ceil(large_trials), ceil((34*small_trials+92*large_trials)/8),
          bits, top)
    print("Rotated words, mandatory symbols, storage for three rows",
          6*(forced+1+2_063_687)*64, (forced+1)*2_063_687, 3*4096//8)
    for linear in (Fraction(0), Fraction(1, 1000)):
        p, z = top-117_510_945-1, 117_510_945-2
        proof = 2*(2*p+z)*Fraction(".0066899224")+(8*p+3*z)*linear
        print("Proof/replay T4-days, residual days",
              float(proof/86400), float(290-Fraction("14.36")-proof/86400))


def oriented_limit():
    count = sum((2*u*u+u*v+4*v*v) % 3 == 2 for u in range(3) for v in range(3))
    assert count == 4
    density = count*(Fraction("1.5")/96+Fraction(1, 5700))*(Fraction("1.1")/96+Fraction(1, 5700))
    n = required(16)
    assert density < Fraction(1, 1024) and (n//3)**2 > 2**43
    assert 63*n//2 > 3*117_510_945-2
    print("Oriented bound, count at 16, bit lower bound", float(density), n, 63*n//2)


def chains():
    lengths = [0]
    longest = 0
    for e in range(1, 2049):
        odd = e//(e & -e)
        length = 0
        if odd % 3:
            predecessor = odd-(8 if odd % 3 == 1 else 16)
            length = 1+lengths[max(0, predecessor)]
        lengths.append(length)
        longest = max(longest, length)
        assert longest <= blocks(e)
    print("Chain lengths at h=512, 1024 and 2048",
          *(max(lengths[:h+1]) for h in (512, 1024, 2048)))


def hecke():
    primes = [p for p in primes_through(1000) if p % 24 == 17][:10]
    bound = 160
    limit = bound*max(primes)
    full = (1 << (limit+1))-1
    mask = (1 << (bound+1))-1
    powers = [1]
    square_list = [n*n for n in range(1, 300, 2) if n*n <= limit and n % 3]
    assert 300**2 > limit
    for _ in range(64):
        value = 0
        for square in square_list:
            value ^= powers[-1] << square
        powers.append(value & full)
    for group in (primes[:5], primes[5:]):
        tests = nonzero = 0
        for p in group:
            for e in range(1, 65):
                if e % 3 == 0:
                    continue
                image = 0
                for i in range(1, bound+1):
                    bit = powers[e] >> (i*p) & 1
                    if i % p == 0:
                        bit ^= powers[e] >> (i//p) & 1
                    image |= bit << i
                tests += 1
                nonzero += bool(image)
                while image:
                    a = (image & -image).bit_length()-1
                    step = e & -e
                    assert a < e and (a & -a) == step
                    assert (a//step - 17*(e//step)) % 24 == 0
                    image ^= powers[a] & mask
        print("Hecke inputs, tests and nonzero images", group, tests, nonzero)


if __name__ == "__main__":
    projection()
    intervals()
    chains()
    hecke()
    print("Depth, mandatory, maximum bits",
          [(s, required(s), (required(s)+1+2_063_687)*100) for s in range(6, 16)])
    center(16384, 10, required)
    production(14, required)
    smaller_mandatory()
    oriented_limit()
