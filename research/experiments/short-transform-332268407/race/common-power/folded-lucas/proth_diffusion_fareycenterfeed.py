"""Rational multiples of Fermat centers and shared real quadratic convergents."""

from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_fareypool import FIRST, SIZE, U

GUARD = 65_800
DENOM = 1 << GUARD
HEIGHTS = (0, 64, 1024, 16384)


def certificate(low, height):
    """Certify a uniform lower bound on the distance to an integer."""
    root = Fraction(low, DENOM)
    cap = 1 << (2*height+31)
    limit = 1 << (2*height+60)
    p, q = root.limit_denominator(limit).as_integer_ratio()
    assert gcd(p, q) == 1 and cap < q <= limit
    error = abs(q*low-p*DENOM)+q
    assert 2*cap*error < DENOM
    radius = 83_048_170-2*height
    assert 2*height+2*radius+1-166_096_417 < -(2*height+61)
    print("Height, radius exponent, denominator bits, slack bits",
          height, radius-1, q.bit_length(), GUARD-(2*cap*error).bit_length())


def target():
    assert 29*FIRST*FIRST > 2**28 and FIRST+6*(SIZE-1) < 2**29
    assert U+14 == 166_096_417
    start = process_time()
    root, remainder = (fmpz(58) << (2*(U+GUARD))).sqrtrem()
    assert 0 <= remainder <= 2*root
    low = int(root % DENOM)
    assert (low*low+int(remainder % DENOM)) % DENOM == 0
    split = process_time()
    one_row(root, remainder)
    del root, remainder
    checked = process_time()
    print("Fractional prefix SHA-256", sha256(low.to_bytes(GUARD//8, "big")).hexdigest())
    for height in HEIGHTS:
        certificate(low, height)
    print("Radical, one row and certificates CPU", split-start, checked-split, process_time()-checked)


def one_row(root, remainder):
    """l = ceil(alpha), r = 1. Check the unrestricted square residual across all labels."""
    # Convert the existing guarded sqrt to the integer part and its exact remainder.
    base = root >> GUARD
    low = root-(base << GUARD)
    rem = (remainder+((base*low) << (GUARD+1))+low*low) >> (2*GUARD)
    delta = 2*base+1-rem
    assert delta.bit_length() > 166_000_000
    precision = 160
    den = 1 << precision
    radical, rest = (delta << (2*precision)).sqrtrem()
    assert 0 <= rest <= 2*radical
    part = int(radical % den)
    frac = Fraction(part, den)
    closest = frac.limit_denominator((1 << 29)-1)
    gap = abs(frac-closest)
    assert gap > Fraction(1, 1 << 100)
    print("r=1 fractional prefix, nearest, absolute gap", part, closest, float(gap))


def endpoint_checks():
    centers = offsets = hits = lattice_hits = legendre = 0
    for u in range(2, 8):
        for s in range(1, 185, 6):
            n = 1+58*(s << u)**2
            small = 1 << max(0, (n.bit_length()-10)//6)
            wide = isqrt(isqrt(n))
            for a in range(1, 9):
                for b in range(1, a+1):
                    if gcd(a, b) != 1 or gcd(a*b, n) != 1:
                        continue
                    c = isqrt(n*a*a)//b
                    centers += 1
                    for endpoint in range(c-wide, c+wide+1):
                        offsets += 1
                        g = gcd(n, endpoint)
                        if g*g < n or g == n:
                            continue
                        t = endpoint//g
                        h = 2*a*b*t*s
                        value = (b*t)**2*g+a*a*(n//g)
                        common = gcd(h, value)
                        l, r = value//common, h//common
                        residual = (l*s)**2-n*r*r
                        j = isqrt(residual)
                        assert j*j == residual and g in (gcd(l*s+j, n), gcd(l*s-j, n))
                        hits += 1
                        lattice_hits += abs(endpoint-c) <= small
                        legendre += 2*h*(value**2-58*(h << u)**2) <= value+isqrt(58*(h << u)**2)
    print("Centers, offsets, hits, lattice-range hits, Legendre hits",
          centers, offsets, hits, lattice_hits, legendre)


def convergents(d):
    """Successive rational convergents to sqrt(d), using complete quotients."""
    a0 = isqrt(d)
    a, t, q = a0, 0, 1
    l0, l1, r0, r1 = 0, 1, 1, 0
    while True:
        l0, l1 = l1, l1*a+l0
        r0, r1 = r1, r1*a+r0
        if r1 > 1 << 24:
            return
        yield l1, r1
        t = a*q-t
        q = (d-t*t)//q
        a = (a0+t)//q


def upper_feed(u, labels):
    d = 58 << (2*u)
    rows = tests = squares = 0
    found = set()
    for l, r in convergents(d):
        delta = l*l-d*r*r
        if delta <= 0:
            continue
        rows += 1
        for s in labels:
            tests += 1
            v = delta*s*s-r*r
            if v < 0:
                continue
            j = isqrt(v)
            if j*j == v:
                squares += 1
                n = 1+d*s*s
                assert (l*s-j)*(l*s+j) == n*r*r
                for candidate in (l*s+j, l*s-j):
                    divisor = gcd(candidate, n)
                    if 1 < divisor < n:
                        found.add(s)
                        print("Square", u, s, l, r, j, divisor)
                        break
    return rows, tests, squares, found


def feed_trials():
    start = process_time()
    rows = tests = squares = count = 0
    for u in range(1, 26):
        a, b, c, found = upper_feed(u, range(1, 20_000, 6))
        rows += a
        tests += b
        squares += c
        count += len(found)
    print("Exploratory upper rows, tests, squares, factored labels and CPU",
          rows, tests, squares, count, process_time()-start)
    small = large = 1
    for p in range(2, 4097):
        if not all(p%q for q in range(2, isqrt(p)+1)):
            continue
        if p <= 512:
            small *= p
        else:
            large *= p
    for u in (26, 28, 30, 32):
        start = process_time()
        pool = {}
        for i in range(1024):
            s = FIRST+6*i
            n = 1+58*(s<<u)**2
            assert 29*s*s < 1 << (2*u+1)
            if gcd(n, small)==1:
                pool[s] = n
        prepared = process_time()
        rows, tests, squares, found = upper_feed(u, pool)
        fed = process_time()
        direct = {s for s, n in pool.items() if gcd(n, large)>1}
        deeper = process_time()
        primes = {s for s, n in pool.items() if pow(3,(n-1)//2, n)==n-1}
        done = process_time()
        assert not primes.intersection(found|direct)
        times = [start, prepared, fed, deeper, done]
        print("Fresh", u, len(pool), rows, tests, squares, len(found), len(direct),
              len(found-direct), len(primes),
              [round(1000*(b-a), 4) for a, b in zip(times, times[1:])])


if __name__ == "__main__":
    ctx.threads = 1
    started = process_time()
    endpoint_checks()
    feed_trials()
    target()
    print("Total CPU", process_time()-started)
