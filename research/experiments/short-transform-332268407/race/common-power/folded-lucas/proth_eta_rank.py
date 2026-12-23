"""Exact checks for the bit ranks and the excluded factor classes."""

from math import isqrt

from proth_eta_binary import code


M = 332_192_807
A_BITS = 166_096_418


def matrix(s):
    """Check every entry of a scaled version against actual modular inversion."""
    q = 1 << s
    Q = (1 << 17)*q**4
    w = Q**3*q**2
    labels = range(1, 1 << (s//3), 6)
    y = {}
    for x in labels:
        residue = -pow(3*x*x, -1, q) % q
        y[x], = [j for j in range(q+residue, 4*q, q) if j % 3 == 1]
    assert len(set(y.values())) == len(labels)
    for z in labels:
        base = q*y[z]
        for width, depth, precision in ((31, 27, 31), (64, 27, 63), (64, 26, 63)):
            # Increase s for the column-prefix test when the toy q is too short.
            anchor = code(1+Q*base, depth, precision)
            boundary = code(Q**3*q, depth, precision)
            for x in labels:
                j = x+base
                a = 1+Q*j
                b = pow(a, -1, w)
                residual = 1-Q*j+Q**2*j*j
                lam = x*x*pow(z*z, -1, q) % q
                assert 0 < residual < Q**3
                assert b == residual+Q**3*(q*lam-x**3)
                if s >= width:
                    assert code(a, depth, precision) == anchor
                if x == z:
                    assert (a % 3, b % 3) == (2, 1)
                    assert Q**3 < b < Q**3*q
                    assert code(b, depth, precision) < boundary
                else:
                    assert b > 2*Q**3*q
                    assert code(b, depth, precision) >= boundary+(1 << depth)
    return len(labels)**2


def large_prefix():
    """Exercise the full leading-bit widths without forming a prize-size matrix."""
    s = 72
    q = 1 << s
    Q = (1 << 17)*q**4
    for prefix in (q, 2*q-1, 4*q-1):
        for precision in (31, 63):
            start = 1+Q*q*prefix
            stop = start+Q*((1 << (s//3))-1)
            assert code(start, 27, precision) == code(stop, 27, precision)


def gap_limit(u):
    return min(11*u-3*M-88, 4*u-M-88)//6


def constants():
    rank = 4+sum(min(1 << (k-1), 3 << (31-k)) for k in range(1, 31))
    assert rank == 163_837
    s, u = 23_728_054, 94_912_233
    assert s % 2 == 0 and u == 4*s+17 and 3*u+2*s == M
    assert u+2*s+3 < A_BITS < 3*u
    assert 4*u+2*s > M+28
    assert s//3-3 == 7_909_348
    lower, upper = 90_598_047, 94_912_239
    assert gap_limit(lower-1) < 0
    assert gap_limit(upper) == 7_909_343 and gap_limit(u) == 7_909_339
    # Monotone endpoint tests for the auxiliary bounds throughout the interval.
    assert A_BITS+3 < 2*lower and M-3*upper > 30
    assert 3*upper <= M and 7*upper-2*M <= 64
    assert 2*gap_limit(upper) < lower
    for exponent in (lower, u, upper):
        bits = gap_limit(exponent)
        p = M-3*exponent
        assert 4+6*bits+3*(p+28) <= exponent+min(exponent, 2*p)
        assert 12*bits <= exponent
        print("Block exponent and allowed offset bits", exponent, bits)
    print("Single operand rank bound", rank, "inverse rank lower exponent", s//3-3)


def identities():
    """Check both quotients and the elimination identity on actual small divisors."""
    counts = [0, 0, 0]
    for u in range(2, 10):
        b = 1 << u
        for c in (-5, -3, -1, 1, 3, 5):
            for j in range(1, min(3*b, 120)):
                a = b*j+c
                if a <= 1:
                    continue
                # Select the least positive t making a divide 1+B^3 t.
                t = -pow(b**3, -1, a) % a
                assert (1+b**3*t) % a == 0
                k, r = divmod(j**3-c**3*t, a)
                d, r2 = divmod(j**2+b*c*c*t, a)
                assert r == r2 == 0
                assert j*j == k*b+c*d and j*d == k+c*c*t
                lhs = k*k+2*k*c*c*t-c*d**3
                assert lhs == b*k*d*d-c**4*t*t
                if j*j <= b//2:
                    counts[0] += 1
                elif j > 2*c*c*t:
                    counts[2] += 1
                else:
                    counts[1] += 1
    assert all(counts)
    print("Divisor identity checks by size", counts)


def excluded_classes():
    """Exhaust two small scaled regimes at all offsets and all relevant j."""
    checked = 0
    for u, p, bits, offset in ((16, 8, 1, 1), (20, 10, 2, 1)):
        b = 1 << u
        unit = 1 << p
        limit = unit << bits
        assert 16*offset**6*limit**3 <= b*min(b, unit**2)
        for h in range(1, 1 << bits):
            n = 1+b**3*h*unit
            for c in range(-offset, offset+1):
                if c % 2:
                    for j in range(1, (isqrt(n)-c)//b+1):
                        assert n % (b*j+c)
                        checked += 1
    print("Excluded scaled factors tested", checked)


if __name__ == "__main__":
    constants()
    print("Inverse submatrix entries", sum(matrix(s) for s in range(8, 25, 2)))
    large_prefix()
    identities()
    excluded_classes()
