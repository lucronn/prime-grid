"""Classify the three nonsquare strict counts by the shortest lattice vector."""

from collections import Counter
from math import gcd, isqrt, pi, sqrt
from time import process_time

from flint import ctx

from proth_diffusion_bridge import L
from proth_diffusion_fareydual import bit, least, rescale, solutions
from proth_diffusion_fareyshort import nonsquare, selected


HEIGHTS = (3, 5, 7)


def chi(odd):
    return int(odd % 8 in (3, 5))


def baseline(u, r):
    w = r//(r & -r)
    return int((u*u+r*r) % 32 in (1, 9, 13, 21)) ^ chi(w)


def threshold(d):
    """Maximal disk from each C-only residue exclusion, as (numerator, radicand)."""
    if d % 32 == 17:
        return 2, 7
    if d % 32 == 5:
        return 1, 3
    if d % 32 in (1, 13, 29):
        return 1, 5
    return 1, 7


def inside(P, u, r):
    d = u*u+r*r
    num, rad = threshold(d)
    return rad*d*d < (P*num)**2


def paired(P, u, r):
    """Include both members of an adjacent valuation pair or neither."""
    a = (r & -r).bit_length()-1
    upper = a+(a % 2)
    w = r >> a
    if upper == 2:
        if u % 8 not in (1, 7):
            return False
        rad = 3 if u*u % 32 == 1 else 7
        return rad*(u*u+(w << upper)**2)**2 < P*P
    return inside(P, u, w << upper)


def classify(P, W, cross, D, q, b, j):
    """Raw eight-offset masks from at most three oriented coefficients."""
    q %= 32
    for p in HEIGHTS:
        mask = 0 if j else bit(1) ^ bit(p)
        for index in (1, 2, 3):
            radius = p*W*W-(index*P)**2
            if radius <= 0:
                continue
            width = isqrt(radius-1)
            lo = -((width+index*cross)//W)
            hi = (width-index*cross)//W
            for s in range(lo, hi+1):
                other, rem = divmod(s*s-p, index)
                if rem:
                    continue
                A, C = (index, other) if j else (other, index)
                if A % 2:
                    mask ^= bit(A+2*s*q+C*q*q)
        mask ^= nonsquare(p, 1, -q) ^ nonsquare(p, b, 0)
        yield rescale(mask, D)


def lattice(P, j, u, r, t):
    """One ordered shortest vector and the generator of the complementary direction."""
    n = u*u+r*r
    W = n << (2*j)
    c = -pow(r, -1, u) % u
    d = (1+r*c)//u
    Y = u*c+r*d
    w = r//(r & -r)
    if j == 0:
        cross = P*Y
        D, q, b = n, 0, w
        slope = r*pow(u, -1, P)
    else:
        scale = P >> j
        cross = (t*n << j)-P*Y
        D, q, b = t*t*n, (1 << j)*pow(t, -1, 32), t*w
        slope = (t*r-scale*d)*pow(t*u-scale*c, -1, P)
    if least(cross, W)**2+P*P < W*W:
        return None
    masks = tuple(classify(P, W, cross, D, q, b, j))
    return least(slope, P), masks


def catalog(h):
    P = 1 << (h+1)
    limit = isqrt((4*P*P)//3)
    for j in range((h+1)//2+1):
        bound = limit >> (2*j)
        for u in range(1, isqrt(bound)+1, 2):
            for r in range(2, isqrt(bound-u*u)+1, 2):
                if gcd(u, r) != 1:
                    continue
                for t in range(1, max(2, 1 << j), 2):
                    hit = lattice(P, j, u, r, t)
                    if hit is not None:
                        yield j, u, r, hit


def axis(h):
    P = 1 << (h+1)
    yield 0
    for j in range(1, (h+1)//2+1):
        for t in range(1, max(2, 1 << (j-1)), 2):
            yield least((P >> j)*pow(t, -1, P), P)


def controls(h):
    P = 1 << (h+1)
    direct = Counter()
    for p in HEIGHTS:
        for i, v, m in solutions(p, h):
            if v > 4*m:
                a = least(2*i*pow(v, -1, P), P)
                direct[a, p] ^= bit(v-4*m)
    seen = set(axis(h))
    if h % 2:
        X = 1 << ((h+1)//2)
        for t in range(1, X//2, 2):
            a = least(X*pow(t, -1, P), P)
            hit = ((t*t % 32 == 1) and 2*X*X < (X+t)**2 and (2*X+t)**2 < 6*X*X)
            assert sum(direct[a, p] for p in HEIGHTS) % 2 == hit
    zero = 0
    active = set()
    cases = 0
    for j, u, r, (a, masks) in catalog(h):
        assert 0 < a < P//2 and a not in seen
        seen.add(a)
        assert masks == tuple(direct[a, p] for p in HEIGHTS)
        cases += 1
        value = sum(masks) % 2
        zero += 1-value
        if j == 0:
            if inside(P, u, r):
                assert value == baseline(u, r)
            if selected(u, r, isqrt(P*P//7)):
                assert paired(P, u, r)
            if paired(P, u, r) and value:
                active.add((u, r))
    for u, r in active:
        a = (r & -r).bit_length()-1
        assert (u, r*2 if a % 2 else r//2) in active
    assert len(seen) == P//4+1
    print("h, nonaxis slopes, zero, paired odd", h, cases, zero, len(active))
    return cases


def coverage():
    h = (L+1)//2
    assert (h+1)//2 == 41_524_101 and h % 2
    # Reuse the t=4 rows of the verified high-valuation boundary.
    assert [(v//2) % 16 for v in (217, 121)] == [12, 12]
    for d in range(1, 32, 4):
        possible = set()
        for p in HEIGHTS:
            for c in (1, 2):
                for s in range(32):
                    a, rem = divmod(s*s-p, c)
                    if not rem and a % 2 and a*d % 32 in (1, 31):
                        possible.add((c, p))
        n, rad = threshold(d)
        assert all(c*c*rad >= n*n*p for c, p in possible)
        assert (n, rad) in possible
    first = (1/sqrt(3)+1/sqrt(7))/(8*pi)
    tail = (1/sqrt(5)+4/sqrt(7))/(24*pi)
    partial = first+tail*(1-4**-5)
    lower = ((1/1.73206+1/2.64576)/(8*3.14160) +
             (1/2.23607+4/2.64576)*(1-4**-5)/(24*3.14160))
    assert partial > lower > 0.06396
    assert 4356-(h+1)//8 < -100
    print("Paired odd limit and through valuation 12", first+tail, partial)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    checks = sum(controls(h) for h in range(7, 11))
    print("Individual masks", 3*checks)
    coverage()
    print("CPU seconds", round(process_time()-start, 4))
