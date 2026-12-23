"""Elimination cases for a whole box of centers in the sixth-power representation."""

from collections import Counter
from itertools import product
from math import gcd
from time import process_time

from flint import ctx, fmpz_mat, fmpz_poly

from proth_diffusion_fareywindowradix import (
    AC, FIRST, LAST, Y_BITS, column_data, det3, projection,
)

T = fmpz_poly([0, 1])


def classify(d, digits):
    """Verify the polynomial relations before classifying the surviving quadratic."""
    center = fmpz_poly([0]+digits)
    modulus = 1+d*T**6
    if center.degree() <= 2:
        return "small"
    data = column_data(d, digits)
    high = [row[3:] for row in data]
    low = [fmpz_poly(row[:3]) for row in data]
    pivot = det3(*high[:3])
    if not pivot:
        # A dependence among only the linear-in-z columns.
        basis, nullity = fmpz_mat(high[:3]).transpose().nullspace()
        assert nullity > 0
        u = [int(basis[k, 0]) for k in range(3)]
        b = d*fmpz_poly(u)
        c = -sum(u[i]*low[i] for i in range(3))
        assert b and not (c-center*b) % modulus
        return "singular"
    equations = []
    for last in (3, 4):
        u = []
        for k in range(3):
            columns = high[:3]
            columns[k] = high[last]
            u.append(-det3(*columns))
        b = d*fmpz_poly(u)
        c = -(sum(u[i]*low[i] for i in range(3))+pivot*low[last])
        a = d*pivot*T**(last-3)
        assert not (a*center**2-b*center+c) % modulus
        equations.append((a, b, c))
    (a, b, c), (ar, br, cr) = equations
    assert ar == T*a
    if br != T*b or cr != T*c:
        assert not ((cr-T*c)-(br-T*b)*center) % modulus
        return "linear"
    assert b.degree() <= 1 and c.degree() <= 1
    if b[1]:
        return "sloping"
    if c[1]:
        assert not ((2*a*center-b)**2-(b*b-4*a*c)) % modulus
        return "square"
    return "constant"


def norm_gcd(d, digits, shift):
    """An exact gcd with only a small resultant as modulus."""
    poly = fmpz_poly(digits)
    assert poly and poly.degree() <= 5
    modulus = abs(int((1+d*T**6).resultant(poly)))
    assert modulus > 0
    y = pow(2, shift, modulus)
    numerator = 0
    for v in reversed(digits):
        numerator = (numerator*y+v) % modulus
    n = (1+d*pow(y, 6, modulus)) % modulus
    return gcd(modulus, n, numerator), modulus.bit_length()


def norm_checks():
    count = 0
    for shift in (4, 59, 137):
        y = 1 << shift
        for s in (FIRST, LAST):
            d = AC*s*s
            n = 1+d*y**6
            for digits in product((-1, 0, 1), repeat=6):
                if not any(digits):
                    continue
                g, _ = norm_gcd(d, list(digits), shift)
                assert g == gcd(n, sum(a*y**i for i, a in enumerate(digits)))
                count += 1
    print("reduced norm checks", count)
    for i, witness, row in [(22909, 99791389, 68485), (6681758, 4656834139, 68241),
                            (66997237, 28547251, 67160)]:
        s = FIRST+6*i
        outcomes = [norm_gcd(AC*s*s, [row, 0, 0, sign*232*s], Y_BITS)
                    for sign in (-1, 1)]
        assert any(g % witness == 0 for g, _ in outcomes)
        print("prior label, both (gcd, resultant bits)", i, outcomes)


def main():
    ctx.threads = 1
    start = process_time()
    for bits, gap in [(93, 864), (1_000_000, 6_000_300)]:
        v = 2*bits+71
        assert 3*v+80 <= gap
        assert 11*v+95 < Y_BITS
        assert Y_BITS-gap > bits
    assert AC == 32*29 and AC*LAST**2+1 < 2**68
    # Ternary coefficient grid at both boundary labels and a small odd s.
    for s in (1, FIRST, LAST):
        d = AC*s*s
        counts = Counter()
        for coeffs in product((-1, 0, 1), repeat=5):
            digits = list(coeffs)
            method = classify(d, digits)
            passes = not any(projection(d, digits))
            counts[method, passes] += 1
        print(s, "case and passes both determinant tests", dict(counts))
    # Changing D really does reach the two other algebraic branches.
    assert classify(2, [0, -2, -1, -2, 2]) == "sloping"
    assert classify(4, [0, -1, 0, 0, 2]) == "square"
    norm_checks()
    print("internal CPU seconds", round(process_time()-start, 6))


if __name__ == "__main__":
    main()
