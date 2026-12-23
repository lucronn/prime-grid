"""Integral transformations between square-and-triangle coefficient solutions."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt
from time import process_time

from flint import ctx

from proth_diffusion_fareygaps import MAX_S, U, large_root, root
from proth_diffusion_fareypool import FIRST, SIZE


R_BITS = U-1
KERNELS = (17, 33, 73)


def valuation(n):
    assert n > 0
    return (n & -n).bit_length()-1


def unit(D):
    """First norm-one convergent of sqrt(D), tracking the exact signed norm."""
    base = isqrt(D)
    assert base*base != D
    m, den, digit = 0, 1, base
    x, y, prev_x, prev_y = digit, 1, 1, 0
    sign = -1
    while True:
        m = digit*den-m
        den = (D-m*m)//den
        if den == 1 and sign == 1:
            assert x*x-D*y*y == 1
            return x, y
        digit = (base+m)//den
        x, prev_x = digit*x+prev_x, x
        y, prev_y = digit*y+prev_y, y
        sign = -sign


def remaining(Q, max_scale=1):
    """Test the odd-part inequality and prove failure beyond the stopping index."""
    D = 29*Q
    x, y = unit(D)
    assert x >= 6 and x % 2 and D*y % 2 == 0
    d, Y, k = x, y, 1
    limit = 4*MAX_S**2*max_scale**2
    while Y*Y < (limit*d*k*k << (2*valuation(y))):
        assert valuation(Y) == valuation(y)+valuation(k)
        odd = Y >> valuation(Y)
        if odd*odd < limit*d:
            yield k, valuation(Y)
        d, Y = d*x+D*Y*y, d*y+Y*x
        k += 1


def squarefree(n):
    for p in range(2, isqrt(n)+1):
        while n % (p*p) == 0:
            n //= p*p
    return n


def directions():
    cache = {}
    for width in (3, 64):
        counts, kernels = Counter(), set()
        for b in range(width+1):
            for c in range(width+1):
                if gcd(b, c) != 1:
                    continue
                Q = 8*b*b+c*c
                assert Q % 29 and Q < 2**16
                if Q not in cache:
                    cache[Q] = list(remaining(Q))
                if not cache[Q]:
                    counts["growth"] += 1
                    continue
                assert max(v for _, v in cache[Q]) <= 13
                if c % 2 == 0:
                    assert Q % 16 in (8, 12)
                    counts["even"] += 1
                elif isqrt(Q)**2 == Q:
                    counts["square"] += 1
                elif squarefree(Q) in KERNELS:
                    counts["root"] += 1
                else:
                    counts["open"] += 1
                    kernels.add(squarefree(Q))
        print("Width, unsigned directions, counts, open kernels",
              width, sum(counts.values()), dict(counts), len(kernels))
        if width == 3:
            assert not kernels and counts["root"] == 3


def target(z):
    scale = 1 << 256
    powers = list(remaining(z, scale))
    bits = R_BITS+600
    vmax = max(v for _, v in powers)
    assert 2*(R_BITS-vmax)+3 >= bits+1
    assert MAX_S < 2**29 and z < 2**8
    # The common root helper solves 29*w^2 = argument to one extra bit.
    for size in (65, 127, 251, 513):
        assert large_root(29*z, size) == root(29*z, size)
    start = process_time()
    w = large_root(29*z, bits)
    high = Fraction(int(w >> (bits-560)), 1 << 560)
    nearest = high.limit_denominator(scale)
    distance = abs(high-nearest)
    assert distance > Fraction(1, 1 << 559)
    log_gap = (distance.denominator//distance.numerator).bit_length()-1
    print("Kernel, surviving powers, max valuation, root prefix, gap exponent, CPU",
          z, len(powers), vmax, hex(int(w >> (bits-64))), log_gap,
          round(process_time()-start, 4))


def transform(x, a, B, b, c, d, lam, sign):
    Q = 8*b*b+c*c
    assert d*d-29*Q*lam*lam == 1 and (d-sign) % Q == 0
    L, E = b*x+c*a, 8*b*a-c*x
    extra = ((d-sign)//Q)*L+29*lam*B
    X, A, T = sign*x+8*b*extra, sign*a+c*extra, d*B+lam*L
    assert X*X+8*A*A-232*T*T == 1
    assert 8*b*A-c*X == sign*E
    assert lam*lam*(E*E-Q) == 8*(2*d*B*T-B*B-T*T)
    return X, A, T


def controls():
    lifts = direct = 0
    for b, c in ((0, 1), (1, 0), (1, 1), (1, 3), (2, 1), (3, 1)):
        Q = 8*b*b+c*c
        d, lam = unit(29*Q)
        if (d-1) % Q and (d+1) % Q:
            d, lam = 2*d*d-1, 2*d*lam
        sign = 1 if (d-1) % Q == 0 else -1
        for B in range(1, 41):
            n = 1+232*B*B
            for a in range(1, isqrt(n//8)+1):
                x = isqrt(n-8*a*a)
                if x*x+8*a*a != n:
                    continue
                for y in (-a, a):
                    X, A, T = transform(x, y, B, b, c, d, lam, sign)
                    assert transform(X, A, T, b, c, d, -lam, sign) == (x, y, B)
                    lifts += 1
                    if T > 0 and valuation(T) == valuation(B):
                        direct += 1
    assert transform(27, -5, 2, 3, 1, 4233, 92, -1)[2] == 2*7729
    print("Direct isometries, positive equal-valuation lifts", lifts, direct)
    for t in range(17, 10000, 34):
        b, c = t*t+6*t-8, 3*t*t-16*t-24
        assert gcd(b, c) == 1 and 8*b*b+c*c == 17*(t*t+8)**2
    assert 34*(1 << 122) < (1 << 128)-17


def component_bounds():
    assert R_BITS % 2 == 0 and R_BITS//2+3 == 83_048_204
    assert 64**2 < 29**2*8 and R_BITS-3 > 4
    possible = []
    for d in range(2, 696):
        if (d*d-1) % 29:
            continue
        Q = (d*d-1)//29
        reduced = Q
        while reduced % 4 == 0:
            reduced //= 4
        if reduced % 8 == 1:
            possible.append((d, Q))
    assert possible == [(521, 9360), (695, 16656)]
    assert all((8*b*b+c*c) % 5 for b in range(5) for c in range(5) if b or c)
    assert 9360 % 5 == 0 and 9360 % 25
    assert 8*20**2+116**2 == 16656
    first_large = (MAX_S//695-FIRST)//6+1
    assert FIRST+6*(SIZE-1) == MAX_S and first_large == 96_049
    assert 695*(FIRST+6*first_large) > MAX_S
    assert (2*695**2-1)*FIRST > MAX_S
    print("First large index, retained labels", first_large, SIZE-first_large)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    controls()
    component_bounds()
    directions()
    for z in KERNELS:
        target(z)
    print("Internal CPU", process_time()-start)
