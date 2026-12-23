"""A common polynomial for the full bitmap of strong tests, with literal controls."""
from fractions import Fraction
from math import gcd
from random import Random

from flint import nmod_poly

from grid_companion_digit import TOTAL, strong, strong_targets


def kernel(p, e, r):
    """Reverse the truncated binomial expansion of the digit-tail operator."""
    m = p**r
    block = p**e
    x = nmod_poly([0, 1], m)
    w = x+1
    lead = x**block
    correction = lead+1-w**block
    result = nmod_poly([1], m)
    for j in range(1, r):
        result = correction*result+lead**j
    assert result*(w**block-1) == lead**r
    return result


def series(value, p, e, r):
    """Literal (1+X)^value to degree r*p^e using Vandermonde precision."""
    limit = r*p**e
    scale = 1
    while scale <= limit:
        scale *= p
    precision = scale*p**(r-1)
    top = value.numerator*pow(value.denominator, -1, precision) % precision
    return nmod_poly([1, 1], p**r).pow_trunc(top, limit+1)


def residue(x, m):
    return x.numerator*pow(x.denominator, -1, m) % m


def tail(x, p, e):
    block = p**e
    return (x-residue(x, block))/block


def verify_tails():
    rng = Random(431)
    tests = 0
    for p in (2, 3, 5, 7):
        for e in range(1, 7):
            block = p**e
            if block > 800:
                break
            for r in range(1, 7):
                k = kernel(p, e, r)
                for _ in range(10):
                    x = Fraction(rng.randrange(-5000, 5000), p*rng.randrange(1, 110)+1)
                    actual = int((k*series(x, p, e, r))[r*block])
                    assert actual == residue(tail(x, p, e), p**r)
                    tests += 1
    print("Literal rational digit-tail coefficients", tests)


def literal_bitmap(p, e, r, numbers):
    block, m = p**e, p**r
    assert m >= 1 << len(numbers)
    k = kernel(p, e, r)
    pool = nmod_poly([], m)
    adjustment = Fraction(0)
    expected = 0
    for j, n in enumerate(numbers):
        if gcd(n, p) != 1:
            assert n > p
            continue
        # A=1 control. A common choice D=B-1 permits a small integer marker.
        for target, sign in strong_targets(n, 1):
            assert target <= e
            b = sign*p**(e-target)
            z = (3*block-2*b+n)//(2*n)
            gamma = Fraction(-z, block-1)
            assert block < z*n+b < 2*block
            beta = Fraction(b, n)
            diff = series(beta+gamma, p, e, r)-series(beta, p, e, r)
            pool += (1 << j)*diff
            adjustment += (1 << j)*gamma
        expected |= int(strong(n, 1, p)) << j
    actual = (int((k*pool)[r*block])-residue(adjustment, m)) % m
    assert actual == expected
    print("Base, numbers, actual bitmap (rightmost first)", p, numbers,
          format(actual, f"0{len(numbers)}b"))
    return actual


def intersection():
    # Same physical labels and same bit order for both rounds, without
    # performing any separate primality tests to build the bitmaps.
    numbers = (7, 11, 13, 15)
    first = literal_bitmap(2, 7, 4, numbers)
    second = literal_bitmap(3, 7, 3, numbers)
    assert first & second == 7
    assert literal_bitmap(2, 8, 6, (7, 9, 11, 13, 15, 17)) == 45


if __name__ == "__main__":
    verify_tails()
    intersection()
    r = (TOTAL+207)//208
    assert 208*r >= TOTAL and TOTAL % (8 << 20) == 0
    print("Precision, recovered bytes, maximum modulus bytes", r, TOTAL//8, 32*r)
