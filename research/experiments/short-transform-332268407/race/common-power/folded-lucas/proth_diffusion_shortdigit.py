"""Certified extraction of balanced inverse pairs with a short second digit."""

from fractions import Fraction
from math import gcd, isqrt
from random import Random
from time import process_time

from flint import arb, arb_series, ctx, fmpz_mat, fmpz_mpoly_ctx, fmpz_poly

RING = fmpz_mpoly_ctx.get(("u", "r"))
U, R = RING.gens()
PRIZE_T = 55_365_473


def curve(t, n):
    """Clear denominators in the completed square for the minus sign."""
    B = 1 << t
    return ((B**2*U**2-1) + U**6 + 4*U**2*R
            - 2*B*(U**4+R) - B**2*R**2 - (4*(n-1)//B**4)*U**2)


def parameters(t, n, xbits):
    """Bound the analytic branch on a dyadic disk in u/Z."""
    assert t >= 7 and t % 2 and (n-1) % (1 << (4*t)) == 0
    B = 1 << t
    Z = 1 << (t//2)
    c0 = 1-Fraction(4*(n-1), B**6)-Fraction(4, B**3)
    assert 0 < c0 < 1
    radius_bits = 1
    while True:
        square = Fraction(1, 4**radius_bits)
        if square + square**2/4 <= c0/2:
            break
        radius_bits += 1
    gap = t//2-radius_bits-xbits
    assert gap >= 1
    return B, Z, c0, gap


def monomials(degree):
    return [(a, d-a) for d in range(degree+1) for a in range(min(5, d)+1)]


def sufficient(t, degree, radius_bits):
    """Largest X exponent certified using integer arithmetic."""
    keys = monomials(degree)
    count = len(keys)
    total = sum(a+b for a, b in keys)
    # Bound log2(6 sqrt(2) N) from above by an integer.
    overhead = (9*count).bit_length()
    numerator = 4*(t//2)*total + count*(count-1 + 4*overhead)
    gap = numerator//(2*count*(count-1))+1
    return t//2-radius_bits-gap


def relation(t, n, xbits, degree):
    B, Z, c0, gap = parameters(t, n, xbits)
    keys = monomials(degree)
    count = len(keys)
    scale = count << (gap*count)
    old_cap = ctx.cap
    ctx.cap = count
    try:
        with ctx.workprec(scale.bit_length()+degree*Z.bit_length()+128):
            x = arb_series([0, 1 << xbits])
            z = x/Z
            inside = (arb(c0.numerator)/c0.denominator
                      + (arb(2)/B**3-1)*z**2 + z**4/4)
            y = -arb(1)/B + 2*x**2/B**2 + x*inside.sqrt()
            powers = [arb_series([1])]
            for _ in range(degree):
                powers.append(powers[-1]*y)
            rows = []
            for index, (a, b) in enumerate(keys):
                series = scale*x**a*powers[b]
                row = []
                for j in range(count):
                    value = series[j]
                    nearest = int((value.mid()+arb(1)/2).floor().unique_fmpz())
                    assert abs(value-nearest) < 1
                    row.append(nearest)
                row.extend([0]*count)
                row[count+index] = 3*count*Z**(a+b)
                rows.append(row)
    finally:
        ctx.cap = old_cap

    basis = fmpz_mat(rows)
    reduced, transform = basis.lll(transform=True)
    assert transform*basis == reduced
    vector = reduced.tolist()[0]
    norm = int(sum(map(abs, vector)))
    assert 0 < norm < scale, (t, xbits, degree, norm.bit_length(), scale.bit_length())
    poly = RING.from_dict(dict(zip(keys, transform.tolist()[0], strict=True)))
    assert poly and poly.degrees()[0] <= 5
    return poly, int(scale).bit_length()-int(norm).bit_length()


def roots(poly):
    assert poly and poly.degrees()[1] == 0
    coefficients = [0]*(int(poly.degrees()[0])+1)
    for (i, _), c in poly.terms():
        coefficients[i] = c
    return {int(root) for root, _ in fmpz_poly(coefficients).roots()}


def candidate(t, u, sign=-1):
    """Recover the only possible ordered pair at this odd offset."""
    B = 1 << t
    total = B+sign*u*u
    diff = -sign*pow(u, -1, B) % B
    a = (total-diff)//2
    b = total-a
    d = sign+B*u+B**2*a
    e = sign-B*u+B**2*b
    if 1 < d < e < 4*d and d*e % 3 == 2 and gcd(d, e) == 1:
        r, rem = divmod(u*diff+sign, B)
        assert rem == 0
        return d, e, r
    return None


def solve(t, n, xbits, degree):
    poly, margin = relation(t, n, xbits, degree)
    exact = curve(t, n)
    possible = roots(poly.resultant(exact, 1))
    result = []
    for u in sorted(possible):
        if u % 2 == 0 or abs(u) > 1 << xbits:
            continue
        pair = candidate(t, u)
        if pair and pair[0]*pair[1] == n:
            d, e, r = pair
            assert poly(u, r) == exact(u, r) == 0
            result.append((u, d, e))
    return result, margin, len(possible)


def calibration():
    """Direct inverses modulo B^4, including the four small real-width controls."""
    for t in (17, 19, 21, 23, 25, 27, 29, 31):
        B = 1 << t
        limit = 1 << ((t-3)//2)
        Q = 1 << (6*t-31)
        count = hits = 0
        for u in range(1-limit, limit, 2):
            for sign in (-1, 1):
                pair = candidate(t, u, sign)
                if sign == 1:
                    assert pair is None
                if pair is None:
                    continue
                d, e, r = pair
                assert e == pow(d, -1, B**4)
                count += 1
                n = d*e
                if n % Q == 1:
                    assert n//Q % 3 == 2 and n//Q < 3*(1 << 28)
                    assert curve(t, n)(u, r) == 0
                    hits += 1
        print("Direct t, coprime prefix matches, exact matches", t, count, hits)


def planted(t, xbits, sign, seed):
    """Plant by changing the multiplier width while retaining an odd exponent."""
    rng = Random(seed)
    for _ in range(1024):
        u = sign*(rng.randrange(1 << (xbits-1), 1 << xbits) | 1)
        pair = candidate(t, u)
        if pair is None:
            continue
        d, e, r = pair
        B = 1 << t
        if B**3//4 < e-d < B**3//2:
            n = d*e
            k, rem = divmod(n-1, 1 << (4*t-1))
            assert rem == 0 and k % 3 == 2 and k < (1 << (2*t-1))
            assert curve(t, n)(u, r) == 0
            return n, (u, d, e)
    raise AssertionError("no plant")


def controls():
    for t, xbits, degree in ((61, 10, 3), (101, 21, 4), (201, 51, 4)):
        for sign in (-1, 1):
            n, expected = planted(t, xbits, sign, 20261217+t+sign)
            for offset in (0, 6):
                target = n+(offset << (4*t-1))
                start = process_time()
                result, margin, count = solve(t, target, xbits, degree)
                elapsed = process_time()-start
                if offset == 0:
                    assert expected in result
                if t == 61:
                    brute = []
                    B = 1 << t
                    for u in range(1-(1 << xbits), 1 << xbits, 2):
                        s = B**3-u**2*B**2-2
                        if s*s < 4*target:
                            continue
                        gap = isqrt(s*s-4*target)
                        if gap*gap != s*s-4*target:
                            continue
                        d, e = (s-gap)//2, (s+gap)//2
                        if (d+1-B*u) % B**2 == 0 and e < 4*d and gcd(d, e) == 1:
                            brute.append((u, d, e))
                    assert brute == result
                print("LLL t, xbits, degree, sign, offset, roots, hits, margin, CPU ms",
                      t, xbits, degree, sign, offset, count, len(result), margin, round(1000*elapsed, 3))


if __name__ == "__main__":
    calibration()
    controls()
    for degree in (4, 8, 16, 32, 64, 128):
        print("Prize degree, dimension, guaranteed log2 X", degree, len(monomials(degree)),
              sufficient(PRIZE_T, degree, 16))
