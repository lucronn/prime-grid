"""Finite checks of the Lambert identities and all branches at small levels."""

from collections import Counter
from functools import cache
from math import isqrt


PRECISION = 1024
MASK = (1 << PRECISION)-1
DELTA = sum(1 << (a*a) for a in range(1, isqrt(PRECISION)+1, 2))


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def mul(x, y):
    """Truncated carryless multiplication."""
    result = 0
    while y:
        bit = y & -y
        result ^= x << (bit.bit_length()-1)
        y ^= bit
    return result & MASK


@cache
def square(x):
    return mul(x, x)


@cache
def series(period, d, odd_multiples):
    """Expand signed progression terms. Equal opposite terms cancel."""
    require(d % period != 0, "pole")
    out = 0
    for sign in (1, -1):
        start = sign*d % period
        for divisor in range(start, PRECISION, period):
            step = (2 if odd_multiples else 1)*divisor
            for n in range(divisor, PRECISION, step):
                out ^= 1 << n
    return out


def X(period, d):
    return series(period, d, True)


def alpha(period, d):
    return series(period, d, False)


def Z(period, d):
    # For 0<d<period the renormalized sum of chi is alpha^2.
    return square(alpha(period,d)) ^ (d//period & 1)


def order(x):
    require(x != 0, "increase precision")
    return (x & -x).bit_length()-1


def check_level(k):
    D = 1 << k
    M = 4*D
    period = 2*M
    counts = Counter()
    discriminant = DELTA
    for _ in range(k+3):
        discriminant = square(discriminant)
    require(discriminant != 0, "discriminant precision")
    for a in range(1, M, 2):
        x = X(period,a)
        require(order(x)==a and X(4,a)==DELTA, "root order")
        counts["branches"] += 1
        theta = DELTA
        for j in range(1,k+2):
            theta = square(theta)
            y = X(4 << j, a)
            require(mul(y, y ^ X(2 << j, a)) == square(theta), "tower")
        require(mul(square(x), X(period,2*a)^square(x)) == discriminant, "duplication")
        for d in range(2,M-1):
            y = X(period, a*d)
            plus = X(period, a*(d+1))
            minus = X(period, a*(d-1))
            require(plus != minus and x != y, "distinct orders")
            c = mul(x,y)
            require(mul(plus^minus,square(x^y)) == c, "addition")
            # Check the telescope with both signs before eliminating Z.
            for sign in (1,-1):
                shift = a*(d-sign)
                z = Z(period,a*d) ^ Z(period,sign*a)
                mixed = mul(z,X(period,shift)) ^ X(2*period,shift+period)
                require(mixed == c, "mixed identity")
            counts["additions"] += 1
        for b in range(1,M//2,2):
            d = M//2-b
            numerator = X(period,a*d)
            denominator = X(M,a*d)
            # Recover the residue from the series orders independently.
            residue = int(order(numerator) > order(denominator))
            expected = ((a-1)//2 + a*b//M) & 1
            require(residue == expected, "alpha residue")
            conjugate = alpha(M,a*b)^residue
            require(mul(1^square(conjugate),denominator)==numerator, "alpha root")
            require(square(conjugate)^conjugate==X(M,a*b), "alpha additive relation")
            counts["alpha_residues"] += 1
        for j in range(k+1):
            residue = int(order(X(8 << j,a)) > order(X(4 << j,a)))
            expected = ((a >> (j+1)) ^ (a >> (j+2))) & 1
            require(residue == expected, "adjacent bits")
            counts["h_residues"] += 1
    return counts


if __name__=="__main__":
    tests = Counter()
    for k in range(1,6):
        tests.update(check_level(k))
    print("q precision", PRECISION, dict(tests))
