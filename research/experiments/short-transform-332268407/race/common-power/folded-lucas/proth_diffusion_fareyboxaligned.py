"""Proper gcd bounds for radix-shifted primitive quadratic probes."""

from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareyboxsign import parameters
from proth_diffusion_fareypool import FIRST, SIZE, U


def coefficients(v, w, h):
    return v << max(h, 0), w << max(-h, 0)


def aligned(v, w, h, u, s):
    """Clear the closest multiple of twice the absolute shift."""
    if h >= 0:
        k = u//(2*h) if h else 0
        r = u - (2*k+1)*h
        left = v*(58*v*v)**k
        right = w*(-w*w)**k*s
    else:
        k = 1 + u//(-2*h)
        r = u + (2*k-1)*h
        left = w**(2*k-1)
        right = (-58)**k*v**(2*k-1)*s
    return (left << max(-r, 0)) + (right << max(r, 0))


def bound(u, bits):
    return 1 + isqrt(2*(2*u+1)*(bits+34))


def short_relation(h, u, bits):
    """Find the cheapest point in the guaranteed lattice diamond."""
    modulus = 2*u+1
    radius = bound(u, bits)-1
    assert radius < modulus
    rows = []
    for j in range(1, radius//(bits+34)+1):
        k = (j*(u-h)+u)//modulus
        r = j*(h-u)+k*modulus
        rows.append(((bits+34)*j+abs(r), j, k, r))
    cost, j, k, r = min(rows)
    assert cost <= radius and 0 <= k <= j
    return j, k, r


def residual(v, w, h, u, s):
    bits = max(abs(v), w).bit_length()
    j, k, r = short_relation(h, u, bits)
    left = (-29)**k*v**j*s**max(2*k-j, 0)
    right = (-w)**j*s**max(j-2*k, 0)
    value = (left << max(r, 0)) - (right << max(-r, 0))
    assert value.bit_length() <= bound(u, bits)
    return value


def recover(value, v, w, h, u, s):
    """Recompute the exact gcd with both inputs reduced modulo a known multiple."""
    assert value and h <= u
    d = abs(fmpz(value))
    n = 1 + 29*s*s*pow(fmpz(2), 2*u+1, d)
    x = v + w*s*pow(fmpz(2), u-h, d)
    return int(d.gcd(n).gcd(x))


def reduced():
    tests = proper = degeneracies = 0
    for u in (131, 509):
        assert fmpz(2*u+1).is_prime()
        for h in range(-u-1, u+1):
            series = [(1, 1), (-1, 1), (3, 5), (-7, 29), (29, 3)]
            for v, w in series:
                i = (h+u+1)*97 + abs(v)
                s = FIRST+6*i
                a, b = coefficients(v, w, h)
                S = s << u
                n = 1+58*S*S
                g = gcd(n, a+b*S)
                _, c, m = parameters(a, b, u, FIRST)
                assert gcd(c+i, m) == g
                assert aligned(v, w, h, u, s) % g == 0
                result = residual(v, w, h, u, s)
                assert result and result % g == 0
                proper += 1 < g < n
                tests += 1
        for s in (FIRST, 29**4, FIRST+6*(SIZE-1)):
            S = s << u
            n = 1 + 58*S*S
            for v, w, h in ((-s, 1, u), (1, 29*s, -u-1)):
                a, b = coefficients(v, w, h)
                assert aligned(v, w, h, u, s) == residual(v, w, h, u, s) == 0
                assert gcd(n, a+b*S) == n and gcd(n, -a+b*S) == 1
                degeneracies += 1
    print("Reduced tests, proper hits, whole-label exceptions", tests, proper, degeneracies)


def actual():
    modulus = 2*U+1
    assert FIRST + 6*(SIZE-1) < min(1 << 29, 29**6)
    assert all(modulus % j for j in range(3, 31, 2))
    assert modulus % 31 == 0
    # These hits are known. Choose v to reproduce each in both orientations.
    known = ((5332, 16964989), (25829808, 26132819),
             (31699139, 36899897), (6681758, 4656834139))
    hits = []
    sizes = []
    full_time = fast_time = short_time = 0
    for i, p in known:
        s = FIRST+6*i
        assert (1+29*s*s*pow(2, modulus, p)) % p == 0
        for h in (165930, -165931):
            v = -s*pow(2, U-h, p) % p
            if v % 2 == 0:
                v -= p
            start = process_time()
            a, b = coefficients(v, 1, h)
            norm = fmpz(b*b+58*a*a)
            g = int(norm.gcd(a+b*s*pow(fmpz(2), U, norm)))
            first = process_time()
            fast = aligned(v, 1, h, U, s)
            assert recover(fast, v, 1, h, U, s) == g
            second = process_time()
            small = residual(v, 1, h, U, s)
            assert recover(small, v, 1, h, U, s) == g
            full_time += first-start
            fast_time += second-first
            short_time += process_time()-second
            assert g == p
            hits.append(g)
            sizes.append((norm.bit_length(), fast.bit_length(), small.bit_length()))
    print("Known-hit replays", hits)
    print("Maximum bits of norm and both residuals", *map(max, zip(*sizes)))
    print("CPU norm, aligned, short", full_time, fast_time, short_time)
    for bits in (64, 93, 54157, 54158, 1000000):
        print("Coefficient bits, proper gcd exponent bound", bits, bound(U, bits))


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    reduced()
    split = process_time()
    actual()
    end = process_time()
    print("CPU reduced, target, total", split-start, end-split, end-start)
