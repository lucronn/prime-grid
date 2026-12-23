"""A second quadratic form for the packed axis and its sparse parity sweep."""
from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz
from gmpy2 import jacobi

from grid_affine_singleton import local_unit
from grid_axis_packed import CUTOFF, N


M = 5*13*17
PERIOD = 16*3*M
SCALE = 8*M


def check_classes():
    """List the reduced forms [a,2b,c] and test the local norm conditions."""
    assert M == 33**2+4**2 and gcd(M, 33) == 1
    assert (-M) % 7 == 1 and 7 % 4 == 3
    assert all(p % 4 == 1 and p <= CUTOFF for p in (5, 13, 17))
    forms = []
    for a in range(1, isqrt(4*M//3)+1):
        for b in range((-a)//2+1, a//2+1):
            c, rem = divmod(b*b+M, a)
            if rem or c < a or (a == c and b < 0):
                continue
            if gcd(a, 2*b, c) == 1:
                forms.append((a, 2*b, c))
    eligible = [f for f in forms if all(local_unit(f, p) for p in (4, 5, 13, 17))]
    assert len(forms) == 16 and eligible == [(1, 0, M), (26, 26, 49)]
    print("Reduced forms, eligible classes", len(forms), eligible)


def sparse_rows():
    roots = [x for x in range(M) if x*x % M == 1]
    assert roots == sorted({r % M for x in (1, 324, 339, 441) for r in (x, -x)})
    allowed = [x for x in range(16) if any((x*x+M*y*y) % 16 == 1 for y in range(16))]
    assert allowed == [0, 1, 4, 7, 8, 9, 12, 15]
    offsets = [x for x in range(PERIOD)
               if x % M in roots and x % 3 and x % 16 in allowed]
    assert len(offsets) == 128 and PERIOD == 53_040
    ratio = Fraction(PERIOD, 6*len(offsets))
    assert ratio == Fraction(1105, 16)
    # For Y >= 2^(N/2), count every full period and discard the last partial one.
    assert N == 332_192_810 and N % 2 == 0
    assert 2**9*len(offsets) > PERIOD
    assert (PERIOD*len(offsets)).bit_length() < N//2-9
    print("Row count, period, Gaussian/alternative density, visit exponent",
          len(offsets), PERIOD, float(ratio), N//2-9)
    return offsets


def points(height, offsets):
    """Scan positive x. A label here has floor(sqrt(n)) equal to height."""
    n = 1+height*height
    result = []
    visits = 0
    for r in offsets:
        for x in range(r, height+1, PERIOD):
            visits += 1
            v = (n-x*x)//M
            y = isqrt(v)
            if y*y == v and gcd(x, y) == 1:
                assert x*x+M*y*y == n
                result.append((x, y))
    return result, visits


def check_small(offsets):
    """Compare the direct sweep, an ideal count on tiny inputs and FLINT."""
    distribution = Counter()
    classes = Counter()
    visits = gaussian = 0
    bit = 0
    for t in range(1, 481):
        if t % 3 == 0:
            continue
        height = SCALE*t
        n = 1+height*height
        factors = fmpz(n).factor()
        assert all(p % 4 == 1 for p, _ in factors)
        split = all(jacobi(-M, int(p)) == 1 for p, _ in factors)
        expected = 2**(len(factors)-1) if split else 0
        spin = 33+4*height
        assert jacobi(spin, n) == jacobi(M, spin) == 1
        if split:
            assert prod(jacobi(spin, int(p))**int(e) for p, e in factors) == 1
        pairs, checked = points(height, offsets)
        assert len(pairs) == expected
        assert len(pairs) % 2 == fmpz(n).is_prime()
        distribution[len(pairs)] += 1
        if len(pairs) == 1:
            x, _ = pairs[0]
            classes[min(x % M, -x % M)] += 1
        visits += checked
        gaussian += height//4-height//12
        bit ^= len(pairs) % 2
    assert distribution == {0: 175, 1: 71, 2: 56, 4: 18}
    assert classes == {1: 23, 324: 14, 339: 17, 441: 17}
    assert bit == 1
    print("Primitive counts, prime classes, prime parity", distribution, classes, bit)
    print("Sparse and Gaussian visits, ratio", visits, gaussian, gaussian/visits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    started = process_time()
    check_classes()
    check_small(sparse_rows())
    print("Single-thread CPU seconds", round(process_time()-started, 3))
