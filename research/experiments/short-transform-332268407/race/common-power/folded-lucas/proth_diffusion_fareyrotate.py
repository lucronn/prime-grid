"""Fold conjugate g=2 midpoint lattices and sum all even-short towers from j=2."""

from collections import Counter
from fractions import Fraction
from math import gcd, isqrt
from time import process_time

from flint import ctx

from proth_diffusion_fareydual import HEIGHTS, bit, least, rescale, solutions
from proth_diffusion_fareyouter import chi
from proth_diffusion_fareyshear import ORIGIN, midpoint, pair
from proth_diffusion_fareyshort import nonsquare


FORMS = ((5, 13), (13, 5))


def product(form, left, right):
    a, b, sign = form
    u, v = left
    s, t = right
    return a*u*s + b*v*t + sign*(u*t+v*s)


def complete(u, v):
    """Complete the primitive vector (u,v) to determinant one."""
    s = -pow(v, -1, u) % u
    return s, (1+v*s)//u


def verify_flags():
    """Check the orientation correction on all residue classes."""
    count = 0
    for u in range(1, 32, 2):
        for v in range(0, 32, 2):
            vector = (u, v)
            baseline = 0
            for sign in (-1, 1):
                for a, b in FORMS:
                    D = product((a, b, sign), vector, vector) % 32
                    assert D % 8 == 5
                    baseline ^= rescale(0x0e, D)
            assert (baseline & 1) == (v % 4 == 2)
            for q in range(0, 32, 2):
                for p in HEIGHTS:
                    total = 0
                    for sign in (-1, 1):
                        w = u + sign*v
                        if p == 1:
                            local = ORIGIN[q//2 % 8] ^ (chi(w)*0x3c)
                        else:
                            local = nonsquare(p, 1, -q) ^ nonsquare(p, w, 0)
                        for a, b in FORMS:
                            D = product((a, b, sign), vector, vector)
                            total ^= rescale(local, D % 32)
                    assert total == 0xff*(p == 1 and v % 4 == 2 and q % 8 != 4)
                    count += 1
    print("Orientation checks", count)


def initial(p, P, D, T, E, first):
    """For a short first column assume a complementary column divisible by N."""
    assert D*E-T*T == P*P
    W = D if first else E
    assert W < 2*P
    mask = 0
    if first:
        assert T % 32 == E % 32 == 0
        mask = bit(D)
        if p == 1:
            distance = least(2*T, 32*D)
            for label in range(1, 16, 2):
                if distance > label*D:
                    mask ^= bit(label*D)
        else:
            mask ^= bit(p*D)
    for index in range(1, 6):
        radius = p*W*W-index*index*P*P
        if radius <= 0:
            break
        width = isqrt(radius-1)
        lo = -((index*T+width)//W)
        hi = (width-index*T)//W
        for s in range(lo, hi+1):
            other, rem = divmod(s*s-p, index)
            if rem:
                continue
            A, C = (other, index) if first else (index, other)
            if A % 2:
                mask ^= bit(A*D+2*s*T+C*E)
    return mask


def source(N, r):
    m = (1+r)*pow(1-r, -1, 2*N) % (2*N)
    assert m % 4 == 1
    return 2*m-1


def basis(N, r):
    beta, gamma, first = midpoint(8*N, 2, source(N, r))
    (x, y), (z, w) = beta, gamma
    u, v = (x+y)//4, (x-y)//4
    s, t = (z+w)//4, (z-w)//4
    if first:
        if u < 0:
            u, v = -u, -v
        c, d = complete(u, v)
        s, t = N*c, N*d
    assert u % 2 and not (v % 2 or s % 2 or t % 2)
    assert (v-r*u) % N == (t-r*s) % N == 0 and abs(u*t-v*s) == N
    return (u, v), (s, t), first


def orbit(N, r):
    """Masks for the two or four folded slopes in an orbit."""
    beta, gamma, first = basis(N, r)
    u, v = beta
    s, t = gamma
    q = s*pow(u, -1, 32) % 32
    fixed = r in (0, N//2)
    flag = not fixed and v % 4 == 2 and q % 8 != 4
    masks = [0xff*flag, 0, 0, 0]
    for sign in ((-1,) if fixed else (-1, 1)):
        for a, b in FORMS:
            form = a, b, sign
            D = product(form, beta, beta)
            T = product(form, beta, gamma)
            E = product(form, gamma, gamma)
            assert D % 8 == 5 and (T-q*D) % 32 == 0
            for j, p in enumerate(HEIGHTS):
                masks[j] ^= initial(p, 8*N, D, T, E, first)
    return masks


def interval(lo, hi, scale, offset, width):
    """Intersect [lo,hi] with |scale*x-offset|<=width."""
    return max(lo, -((width-offset)//scale)), min(hi, (width+offset)//scale)


def shortest_runs(X, n, N, Y):
    """Complementary indices for which the chosen direction is shortest."""
    W = X*X*n
    if W <= N:
        return [(1, X-1)]
    gap = isqrt(W*W-N*N-1)+1
    start = -N*Y//W
    runs = []
    for k in (start, start+1):
        lo = max(1, -((-N*Y-k*W-gap)//(X*n)))
        hi = min(X-1, (N*Y+(k+1)*W-gap)//(X*n))
        if lo <= hi:
            runs.append((lo, hi))
    return runs


def count(lo, hi, residue, period):
    return (hi-residue)//period - (lo-1-residue)//period if lo <= hi else 0


def tower(N, c, d):
    """Return the square and combined bits over all j>=2 and all odd indices."""
    n = c*c+d*d
    limit = isqrt(4*N*N//3)//n
    j = (limit.bit_length()-1)//2
    if j < 2:
        return 0, 0
    X = 1 << j
    if 3*X*X*n <= 2*N:
        return 0, 0
    vector = c, d
    other = complete(c, d)
    Y = c*other[0]+d*other[1]
    runs = shortest_runs(X, n, N, Y)
    flag = 0
    if j >= 3 and d % 4 == 2:
        flag = sum(count(lo, hi, 1, 2) for lo, hi in runs) % 2
    combined = flag
    for sign in (-1, 1):
        for a, b in FORMS:
            form = a, b, sign
            L = product(form, vector, vector)
            M = product(form, vector, other)
            Z = product(form, other, other)
            E = X*X*L
            for p in (3, 7):
                radius = p*E*E-(24*N)**2
                if radius <= 0:
                    continue
                width = isqrt(radius-1)
                lo_s = (3*N*M-width-3*E)//E+1
                hi_s = (3*N*M+width-1)//E
                assert hi_s-lo_s < 9
                for s in range(lo_s, hi_s+1):
                    C, rem = divmod(s*s-p, 3)
                    if rem:
                        continue
                    offset = 3*N*M-s*E
                    for low, high in runs:
                        lo, hi = interval(low, high, 3*X*L, offset, width)
                        if lo > hi:
                            continue
                        for tau in range(1, 16, 2):
                            D = tau*tau*L-2*tau*(N//X)*M+(N//X)**2*Z
                            T = X*tau*L-N*M
                            if (3*D+2*s*T+C*E) % 32 in (1, 31):
                                combined ^= count(lo, hi, tau, 16) % 2
    return flag, combined


def selected(masks):
    return masks[0] & 1, sum(masks) % 2


def direct(h):
    N = 1 << (h-2)
    P = 8*N
    masks = Counter()
    for p in HEIGHTS:
        for i, v, m in solutions(p, h):
            if i % 2 and v > 4*m:
                a = least(2*i*pow(v, -1, P), P)
                masks[a, p] ^= bit(v-4*m)
    seen = set()
    totals = [0, 0]
    for r in range(0, N//2+1, 2):
        expected = [0]*4
        square = 0
        for index in {r, -r % N}:
            z = source(N, index)
            square ^= pair(P, 2, z)
            for w in (z, -z-2):
                a = 2*least(pow(w, -1, 4*N), 4*N)
                assert a not in seen
                seen.add(a)
                for k, p in enumerate(HEIGHTS):
                    expected[k] ^= masks[a, p]
        got = orbit(N, r)
        assert expected[0] == square and got == expected, (h, r, expected, got)
        for k, value in enumerate(selected(got)):
            totals[k] += value
    assert seen == set(range(2, 4*N, 4))
    print("h, slopes, orbits, odd square, odd combined", h, len(seen), N//4+1, *totals)


def check_towers(h):
    N = 1 << (h-2)
    limit = isqrt(4*N*N//3)
    directions = odd_square = odd_combined = 0
    seen = set()
    for c in range(1, isqrt(limit//16)+1, 2):
        for d in range(2, isqrt(limit//16-c*c)+1, 2):
            if gcd(c, d) != 1:
                continue
            directions += 1
            n = c*c+d*d
            b, f = complete(c, d)
            Y = c*b+d*f
            square = combined = 0
            X = 4
            while X*X*n <= limit:
                W = X*X*n
                for tau in range(1, X, 2):
                    if least(X*tau*n-N*Y, W)**2+N*N < W*W:
                        continue
                    u = tau*c-(N//X)*b
                    v = tau*d-(N//X)*f
                    r = least(v*pow(u, -1, N), N)
                    assert r not in seen and 0 < r < N//2
                    seen.add(r)
                    a1, a2 = selected(orbit(N, r))
                    square ^= a1
                    combined ^= a2
                X *= 2
            assert (square, combined) == tower(N, c, d), (h, c, d)
            odd_square += square
            odd_combined += combined
    print("h, directions, orbits, odd square, odd combined",
          h, directions, len(seen), odd_square, odd_combined)


def check_twos(h):
    """Test the j=1 inner disk and the swap of its two odd coordinates."""
    N = 1 << (h-2)
    radius = N//18
    paired = set()
    zero = 0
    for c in range(1, isqrt(radius)+1, 2):
        for d in range(2, isqrt(radius-c*c)+1, 2):
            if gcd(c, d) != 1:
                continue
            b, f = complete(c, d)
            u, v = c-N//2*b, d-N//2*f
            r = least(v*pow(u, -1, N), N)
            assert orbit(N, r) == [0xff*(d % 4 == 2), 0, 0, 0]
            w = d//2
            if w % 2 == 0:
                zero += 1
            elif c != w and c*c+w*w <= N//72:
                paired.add((c, w))
    assert all((w, c) in paired for c, w in paired)
    print("h, j=1 zero, paired odd", h, zero, len(paired))


def check_axes(h):
    N = 1 << (h-2)
    assert selected(orbit(N, 0)) == (int(h % 6 != 1), int(h % 6 == 1))
    assert orbit(N, N//2) == [0]*4
    count_orbits = 2
    for j in range(2, (h-3)//2+1):
        X = 1 << j
        for tau in range(1, X//2, 2):
            r = least((N//X)*pow(tau, -1, N), N)
            assert selected(orbit(N, r)) == (0, 0)
            count_orbits += 1
    assert count_orbits == (1 << ((h-5)//2))+1
    return count_orbits


def witnesses():
    """Use rational leading terms and a uniform tail bound at the target."""
    h = 83_048_201
    B = (h-9)//2
    assert B == 41_524_096 and h % 6 == 5
    for c in (1, 5):
        distances = []
        hits = []
        for a, b in FORMS:
            assert 3*(b*c*c+1) < 8*128
            label = least(pow(a, -1, 32), 32)
            for sign in (-1, 1):
                center = Fraction(pow(2, B+8, 32*c), c)
                estimate = center - Fraction(256*sign, b*c*c)
                distance = least(estimate, 32)
                assert abs(distance-label) > Fraction(1, 4)
                distances.append(str(distance))
                hits.append(int(distance > label))
        assert sum(hits) % 2 == (c == 5)
        print("c, distances, hits", c, distances, hits)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    verify_flags()
    for h in range(7, 12):
        direct(h)
    for h in (9, 12, 15, 17, 19):
        check_towers(h)
        check_twos(h)
    print("Horizontal orbits", sum(check_axes(h) for h in range(7, 20, 2)))
    witnesses()
    print("CPU seconds", round(process_time()-start, 4))
