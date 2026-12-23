"""Simultaneous folded lifts for short scalar inputs and multiplicative checks."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod

from character import jacobi
from dyadic import N_BITS
from eta import BOUND
from pell_roots import constraints, slopes
from signed_root import factors


def expand(equation, width):
    """Keep the multiplicity of each position in a homogeneous equation."""
    result = Counter()
    for coefficient, factors_ in equation:
        choices = [[i for i, x in enumerate(form) if x] for form in factors_]
        for indices in product(*choices):
            powers = tuple(indices.count(i) for i in range(width))
            result[powers] += coefficient*prod(f[i] for f, i in zip(factors_, indices))
    return {powers: c for powers, c in result.items() if c}


def folded(n, k, shifts, polynomial, degree):
    entries = []
    for powers, coefficient in polynomial.items():
        exponent = sum(a*j for a, j in zip(shifts, powers))
        wrap, pos = divmod(exponent, n)
        assert wrap < degree
        entries.append((pos, coefficient*k**(degree-1-wrap), powers[1:]+(-wrap,)))
    total = sum(c << pos for pos, c, _ in entries)
    quotient, remainder = divmod(total, (k << n)-1)
    assert not remainder
    gap = max(1, (sum(abs(c) for _, c, _ in entries)+abs(quotient)).bit_length())
    if quotient:
        zeros = (0,)*len(shifts)
        entries.extend([(0, quotient, zeros), (n, -k*quotient, zeros[:-1]+(1,))])
    return constraints(entries, gap), gap


def certify(n, k, shifts, equations, counts):
    width = len(shifts)
    assert shifts[0] == 0 and max(shifts) < n
    rows, polys = [], []
    max_degree = gap = 1
    for equation in equations:
        degree = len(equation[0][1])
        assert all(len(forms) == degree for _, forms in equation)
        poly = expand(equation, width)
        local, threshold = folded(n, k, shifts, poly, degree)
        rows.extend(local)
        polys.append(poly)
        max_degree = max(max_degree, degree)
        gap = max(gap, threshold)
        counts["equations"] += 1
    solution = slopes(rows, width)
    if solution is None:
        assert n <= width*max_degree**(width-1)*(gap-1)
        counts["forced zero"] += 1
        return None
    r = solution[-1]
    assert 1 <= r <= max_degree**(width-1)
    # Check the original unfurled equations at alpha^r=C, using alpha^(-slope).
    degrees = [0]+solution[:-1]
    for poly in polys:
        coefficients = Counter()
        for powers, c in poly.items():
            exponent = sum(a*j for a, j in zip(shifts, powers))
            weight = -sum(a*j for a, j in zip(degrees, powers))
            wrap, slot = divmod(weight, r)
            coefficients[slot] += (c << exponent)*Fraction(k << n)**wrap
        assert not any(coefficients.values())
    counts["lifted"] += 1
    return degrees, r


def scalar_equation(a, b, arg, sign, top, bottom):
    if b == 0:
        return [(1, [top]*a), (-sign*arg, [bottom]*a)]
    return [(arg**(b-1), [top]*a), (-sign, [bottom]*a)]


def circuit(n, k, a, b, arg, sign, v, separate):
    """Represent all multiplication outputs by two blocks of digits."""
    modulus = (k << n)-1
    half = n//2
    unit = (1, 0)
    equations = []
    wires = []

    def wire(value):
        scale = 1+len(wires) % 3 if separate else 1
        high, low = divmod(value*scale, 1 << half)
        wires.append(value)
        return value, (low, high), (scale, 0)

    def multiply(x, y):
        z = wire(x[0]*y[0] % modulus)
        if separate:
            equation = [(1, [x[1], y[1], z[2]]), (-1, [z[1], x[2], y[2]])]
        else:
            equation = [(1, [x[1], y[1]]), (-1, [z[1], unit])]
        equations.append(equation)
        return z

    def power(x, exponent):
        value = x
        for bit in bin(exponent)[3:]:
            value = multiply(value, value)
            if bit == "1":
                value = multiply(value, x)
        return value

    base = wire(v)
    source = wire(arg % modulus)
    equations.append([(1, [source[1]]), (-arg, [source[2]])])
    result = power(base, a)
    if b:
        result = multiply(result, power(source, b))
    equations.append([(1, [result[1]]), (-sign*arg, [result[2]])])
    return equations


def controls():
    counts = Counter()
    for n, k in product((7, 9, 11), range(1, 32, 3)):
        value = (k << n)-1
        if gcd(*(e for _, e in factors(value+1))) != 1:
            continue
        for arg in (37, 41, 43, 47):
            sign = jacobi(arg, value)
            if not sign:
                counts["nonunit"] += 1
                continue
            for a in range(2, 9):
                q, b = divmod((value+1)//2, a)
                v = pow(arg, q, value)
                shifts = [0, n//2]
                if b == 1:
                    immediate = scalar_equation(a, b, arg, sign, (sign, 0), (1, 0))
                    assert certify(n, k, shifts, [immediate], counts)
                    counts["immediate"] += 1
                if (pow(v, a, value)*pow(arg, b, value)-sign*arg) % value:
                    counts["literal failed"] += 1
                    continue
                high, low = divmod(v, 1 << (n//2))
                direct = scalar_equation(a, b, arg, sign, (low, high), (1, 0))
                for name, equations in (("endpoint", [direct]),
                                        ("common", circuit(n, k, a, b, arg, sign, v, False)),
                                        ("separate", circuit(n, k, a, b, arg, sign, v, True))):
                    success = certify(n, k, shifts, equations, counts)
                    if b != 1:
                        assert not success
                    counts[name, "constant" if b == 1 else "nontrivial", bool(success)] += 1
    print("short scalar and wires", dict(counts))


def reduce_form(form, shifts, slopes_, r, c):
    vector = [0]*r
    for coeff, exponent, weight in zip(form, shifts, slopes_):
        wrap, index = divmod(-weight, r)
        vector[index] += (coeff << exponent)*Fraction(c)**wrap
    return vector


def monomial_ratio(numerator, denominator, c):
    r = len(denominator)
    assert any(denominator) and any(numerator)
    rotated = denominator
    for j in range(r):
        idx = next(i for i, x in enumerate(rotated) if x)
        ratio = Fraction(numerator[idx], rotated[idx])
        if all(u == ratio*v for u, v in zip(numerator, rotated)):
            return ratio, j
        rotated = [c*rotated[-1]]+rotated[:-1]
    raise AssertionError("power with rational value was not monomial")


def planted():
    counts = Counter()
    for a in range(2, 9):
        n = 1001*a
        k = 5 if n % 2 == 0 else 7
        c = k << n
        b = (c//2) % a
        offset = (b-1)*1001
        for extra in ((0,), (0, 3)):
            left = [max(offset, 0)+i for i in extra]
            right = [max(-offset, 0)+i for i in extra]
            shifts = sorted(set(left+right))
            top = [int(i in left) for i in shifts]
            bottom = [int(i in right) for i in shifts]
            equation = scalar_equation(a, b, k, 1, top, bottom)
            solution = certify(n, k, shifts, [equation], counts)
            assert solution
            weights, r = solution
            numerator = reduce_form(top, shifts, weights, r, c)
            denominator = reduce_form(bottom, shifts, weights, r, c)
            ratio, j = monomial_ratio(numerator, denominator, c)
            assert a*j % r == 0 and ratio**a*c**(a*j//r) == Fraction(k)**(1-b)
            assert (ratio.numerator*pow(ratio.denominator, -1, c-1)
                    -pow(2, offset, c-1)) % (c-1) == 0
            counts["nonconstant"] += b != 1
            counts["radical"] += j > 0
    print("planted", dict(counts))


def field_checks():
    counts = Counter()
    for r in range(1, 6):
        c = 24
        for vector in product(range(-2, 3), repeat=r):
            if not any(vector):
                continue
            out = list(vector)
            for a in range(2, 9):
                result = [0]*r
                for i, x in enumerate(out):
                    for j, y in enumerate(vector):
                        wrap, slot = divmod(i+j, r)
                        result[slot] += x*y*c**wrap
                out = result
                counts["powers"] += 1
                if not any(out[1:]):
                    counts["rational"] += 1
                    support = [j for j, x in enumerate(vector) if x]
                    assert len(support) == 1 and a*support[0] % r == 0
    print("pure fields", dict(counts))


def bound(degree, terms, mass, bits=128):
    scale = (BOUND+1)*BOUND**(degree-2)
    gap = (scale*mass*(terms << bits)**degree).bit_length()
    return terms*degree**(terms-1)*(gap-1), gap


def budgets():
    limits = {}
    for a in range(2, 65):
        mass = 1+2**(192*max(1, a-2))
        t = max(t for t in range(1, 19) if bound(a, t, mass)[0] < N_BITS)
        limits[a] = t
        assert a**(t-1) < BOUND
        if a in (2, 3, 4, 5, 6, 8, 16, 32, 64):
            print("degree, shifts, limit, gap", a, t, *bound(a, t, mass))
    assert min(limits.values()) == 3
    for degree in (2, 3):
        mass = 1+2**192
        terms = max(t for t in range(1, 19) if bound(degree, t, mass)[0] < N_BITS)
        print("wire degree, shifts, limit, gap", degree, terms, *bound(degree, terms, mass))


if __name__ == "__main__":
    budgets()
    planted()
    controls()
    field_checks()
