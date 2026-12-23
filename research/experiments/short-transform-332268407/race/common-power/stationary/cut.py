"""Verify every branch of the complete upper-total cut at modest powers of two."""

from collections import Counter
from functools import cache
from math import isqrt


def mul(x, y, precision):
    """Carryless product over F2, truncated to the given number of terms."""
    out = 0
    while y:
        bit = y & -y
        out ^= x << (bit.bit_length()-1)
        y ^= bit
    return out & ((1 << precision)-1)


def inverse(x, precision):
    if not x & 1:
        raise ArithmeticError("nonunit")
    y = 1
    known = 1
    while known < precision:
        known = min(precision, 2*known)
        y = mul(x, mul(y, y, known), known)
    return y


def lambert(d, period, precision, odd_multiples):
    value = 0
    for sign in (1, -1):
        for divisor in range(sign*d % period, precision, period):
            for n in range(divisor, precision, divisor*(1+odd_multiples)):
                value ^= 1 << n
    return value


def delta_unit(precision):
    return sum(1 << (x*x-1) for x in range(1, isqrt(precision)+1, 2))


def branch_polynomial(k, a, precision):
    """Compute q^P times the full finite cut using only conjugated Lambert sums.

    X has order a. We store its reciprocal after multiplying by q^a.
    The square root starts at -(a-1)/2, so the maximum possible pole is P.
    """
    D = 1 << k
    b = (a-1)//2
    P = b+a*(D-1)
    if P+1 != precision:
        raise ValueError("incomplete principal part")
    unit = lambert(a, 4*D, 2*precision+a, True) >> a
    reciprocal = inverse(unit, 2*precision)
    square = mul(delta_unit(2*precision), reciprocal, 2*precision)
    y = sum(1 << n for n in range(precision) if (square >> (2*n)) & 1)
    if mul(y,y,2*precision) != square:
        raise ArithmeticError("square root failed")

    # Each h_j conjugate is a Lambert sum plus its adjacent-bit constant.
    hs = []
    for j in range(k):
        value = lambert(a*((2 << j)-1), 4 << j, D, False)
        constant = ((a >> (j+1)) ^ (a >> (j+2))) & 1
        hs.append(value ^ constant)
    result = 0
    for r in range(D):
        h = 1
        for j, value in enumerate(hs):
            if r >> j & 1:
                h = mul(h, value ^ ((r >> (j+1)) & 1), D)
        # Frobenius places the h coefficients at multiples of 2D.
        offset = P-b-a*r
        for n in range(D):
            if h >> n & 1:
                result ^= y << (offset+2*D*n)
        y = mul(reciprocal,y,precision)
    return result & ((1 << precision)-1)


def principal_prediction(D, a, P):
    w = 2*D-a
    B = (a*a-1)//2
    # sqrt(t/q) has exponents (x^2-1)/2 for positive odd x.
    unit = sum(1 << ((x*x-1)//2) for x in range(1,a+1,2))
    tail = sum(1 << n for n in range(0,B+1,4*D*w))
    numerator = unit ^ (unit << (w*w))
    return mul(numerator,tail,B+1) << (P-B)


@cache
def raw(n):
    """Independent integer lattice count, including the square endpoints."""
    hits = 0
    for x in range(1,isqrt(n)+1,2):
        y = isqrt(n-x*x)
        hits += y > 0 and y%2 == 0 and x*x+y*y == n
    return hits & 1


def check_branch(k, a):
    D = 1 << k
    w = 2*D-a
    P = (a-1)//2+a*(D-1)
    actual = branch_polynomial(k,a,P+1)
    if actual != principal_prediction(D,a,P):
        raise ArithmeticError("principal part mismatch")

    # Here A=k+1, enough to cover the required degree in the low shifts.
    t = delta_unit(P+1) << 1
    square_root_low = 0
    for _ in range(k+1):
        t = mul(t,t,P+1)
        square_root_low ^= t
        t = mul(t,t,P+1)
    residue = mul(actual,square_root_low,P+1) >> P
    parity = 0
    terms = 0
    for n in range(a*a,0,-8*D*w):
        parity ^= raw(n)
        terms += 1
    if residue != parity or actual >> P != 1:
        raise ArithmeticError("residue mismatch")
    return Counter(branches=1, coefficients=P+1, norms=terms, hits=residue)


if __name__=="__main__":
    total = Counter()
    for k in range(1,6):
        for a in range(1,2 << k,2):
            total.update(check_branch(k,a))
    print(dict(total))
