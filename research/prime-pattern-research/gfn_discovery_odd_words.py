"""Exact word-size certificates for three odd-terminal price leads."""

from fractions import Fraction
from math import prod

from gfn_discovery_odd_price import REFERENCE, cost
from structure import progression_primes, strong_prime_check


R = 1 << 32
S64 = 1 << 63
D = 1 << 59
UNIT = 1 << 28
SPLIT = 1 << 20
BETA = Fraction(9, 16)
GUARD = Fraction(99, 100)
K = 20
TARGET = 332_192_807


def nearest(x, q):
    return (x + q//2)//q


def center(x, q):
    return x - nearest(x, q)*q


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def log_floor_bound(base, k, upper):
    """Enclose log2(base**2**k) without forming the full power."""
    mant, shift = base, 0
    for _ in range(k):
        square = mant*mant
        drop = max(0, square.bit_length()-192)
        mant = (square + ((1 << drop)-1 if upper else 0)) >> drop
        shift = 2*shift+drop
    return mant.bit_length()-1+shift


def first_above(k, r, a, target):
    lo, hi = 1, 1 << 70
    while hi-lo > 1:
        mid = (hi+lo)//2
        if log_floor_bound(mid**r << a, k, False) >= target:
            hi = mid
        else:
            lo = mid
    assert log_floor_bound(hi**r << a, k, False) >= target
    assert log_floor_bound(lo**r << a, k, True) < target
    return hi


def geometry(k, r, s, a, d):
    b = a << (k-s)
    v = [(b*i+r-1)//r for i in range(r+1)]
    radices = [d**(1 << (k-s)) << (v[i+1]-v[i]) for i in range(r)]
    bounds = [BETA**2*(2*r-1-(-b*(i+2) % r))*(1 << s)*x*radices[(i+1) % r]
              for i, x in enumerate(radices)]
    return radices, bounds


def banks(s, f, guard):
    primes = progression_primes(2 << s, R//2-1)
    start = next(i for i in range(len(primes)-f+1) if prod(primes[i:i+f])*GUARD >= guard)
    for name, fields in (("high", primes[-f:]), ("first", primes[start:start+f])):
        assert all(strong_prime_check(q) for q in fields)
        assert guard <= GUARD*prod(fields)
        yield name, fields


def multiplier(numerator, denominator):
    u = 0
    while nearest(numerator << (u+1), denominator) < R//2:
        u += 1
    scale = nearest(numerator << u, denominator)
    assert scale < R//2
    return scale, u


def projection(fields, radices, height, strip=False):
    """Certify the common scales and test worst phase errors with exact fractions."""
    total = prod(fields)
    half = [q//2 for q in fields]
    mass = sum(half)+(len(fields)+1)//2
    w = [nearest(D, q) for q in fields]
    e = sum(Fraction(t*abs(D-q*x), D*q) for t, q, x in zip(half, fields, w, strict=True))
    assert GUARD+e+Fraction(1, R) < 1
    assert max(half)+max(w) < R//2
    assert dot(half, w) < S64 and D*((len(fields)+1)//2) < S64
    assert mass*SPLIT//2 < S64 and max(half)+UNIT//2 < R//2
    errors = []
    max_delta = 0
    for i, radix in enumerate(radices):
        denom = radix*radices[i-1]
        for mult in (1, 3):
            scale, u = multiplier(mult*total, denom)
            slope = Fraction(mult*total, denom)
            extra = abs(slope-Fraction(scale, 1 << u))
            if strip:
                extra = Fraction(1, 2 << u)
            error = slope*(e+Fraction(1, R))+extra+Fraction(2, UNIT)+Fraction(mass, 2*UNIT*SPLIT)
            errors.append(error)
            high = mass*(UNIT//2+1)+((scale*(R//2)) >> (3+u))+1+UNIT//2
            assert high < S64
            max_delta = max(max_delta, high//UNIT+1)
    limit = BETA-Fraction(1, 2)-Fraction(1+3*BETA**2*height, min(radices))
    print("projection error, passes, delta cap", float(max(errors)), max(errors) < limit, max_delta)
    if strip:
        assert max(errors) < limit
    return max_delta


def old_reciprocal(fields, bounds):
    """Test an even coefficient at the heaviest phase with the old dot scale."""
    total = prod(fields)
    cofactors = [total//q for q in fields]
    x = [p//2 for p in fields]
    if len(fields) != 17:
        x[0] = 0
    if center(dot(x, cofactors), total) % 2:
        x[1] -= 1
    c = center(dot(x, cofactors), total)
    assert abs(c) <= max(bounds) and c % 2 == 0
    old = dot(x, [nearest(2*D, p) for p in fields])
    assert (old >= S64) == (len(fields) > 16)
    print("unshifted 2^60 reciprocal example / 2^63", old/S64)


def mont(n, p):
    correction = center(n*pow(p, -1, R), R)
    assert (n-correction*p) % R == 0
    return (n-correction*p)//R


def grouped(x, row, delta, p):
    acc = delta
    corrections = 0
    for j in range(0, len(x), 4):
        tmp = acc
        for k in range(j, min(j+4, len(x)), 2):
            a, b = row[k:k+2]
            u, v = x[k:k+2]
            assert max(abs(u+b), abs(v+a)) < R//2
            tmp = (tmp + (u+b)*(v+a)-u*v-a*b) % (R*R)
        raw = acc + dot(x[j:j+4], row[j:j+4])
        assert -S64 < raw < S64 and center(tmp, R*R) == raw
        acc = center(raw, p*R)
        corrections += acc != raw
        assert abs(acc-raw) <= p*R
    z = mont(acc, p)
    assert abs(z) < p
    return z, corrections


def matrix(fields, radices, bounds, delta_cap):
    total = prod(fields)
    cofactors = [total//q for q in fields]
    half = [q//2 for q in fields]
    hmax = (len(fields)+1)//2
    rows = signed = quotient = signed_hits = quotient_hits = 0
    tests = corrections = 0
    for radix in sorted(set(radices)):
        for mult in (1, 3):
            whole = [nearest(mult*x, radix) for x in (*cofactors, total)]
            for p in fields:
                rows += 1
                row = [center(a, p) for a in whole]
                mass = [t*abs(a) for t, a in zip(half, row[:-1], strict=True)]
                cap = sum(mass)+hmax*abs(row[-1])+delta_cap
                signed += cap >= S64
                quotient += cap+p*R//2 >= S64
                assert (p//2)**2+(R//2-1)*(p//2+1) < p*R//2
                skip, vary = sorted(range(len(fields)), key=mass.__getitem__)[:2]
                x = [t if a >= 0 else -t for t, a in zip(half, row[:-1], strict=True)]
                x[skip] = 0
                sign = 1 if x[vary] > 0 else -1
                over64 = over32 = False
                for step in range(17):
                    x[vary] = sign*(half[vary]-step)
                    h = nearest(dot(x, cofactors), total)
                    words = [*x, -h]
                    c = dot(words, [*cofactors, total])
                    assert abs(c) <= min(bounds) and abs(h) <= hmax
                    if c % 2:
                        continue
                    exact = nearest(mult*c, radix)
                    delta = exact-dot(words, whole)
                    assert abs(delta) <= delta_cap
                    raw = dot(words, row)+delta
                    over64 |= not -S64 <= raw < S64
                    over32 |= not -R//2 <= mont(raw, p) < R//2
                    z, changes = grouped(words, row, delta, p)
                    assert (z*R-exact) % p == 0
                    tests += 1
                    corrections += changes
                signed_hits += over64
                quotient_hits += over32
    print("rows, 64/32 uncertified, 64/32 hit, repaired, corrections",
          rows, signed, quotient, signed_hits, quotient_hits, tests, corrections)


def audit():
    for r, s, f in ((5, 18, 17), (5, 19, 9), (9, 17, 19)):
        a = pow(2 << (K-s), -1, r)
        d = first_above(K, r, a, TARGET) | 1
        radices, bounds = geometry(K, r, s, a, d)
        assert all(x % 2 == 0 for x in radices)
        print("r,s,a,d", r, s, a, d)
        print("headroom per position, recenter checks",
              [(ref-cost(r, s, f, wide, "school"))/(r << s) for wide, ref in REFERENCE.items()],
              f*((f+4)//4))
        for name, fields in banks(s, f, max(bounds)):
            print(name, min(fields), max(fields), "max |c|/Q", float(max(bounds)/prod(fields)))
            old_reciprocal(fields, bounds)
            cap = projection(fields, radices, (2*r-1) << s)
            matrix(fields, radices, bounds, cap)


def strip_geometry():
    for a in range(1, 5):
        low = first_above(21, 5, a, TARGET-1)
        high = first_above(21, 5, a, 333_192_839)-1
        print("strip endpoints", a, low, high)
        yield geometry(21, 5, 19, a, low), geometry(21, 5, 19, a, high)


def lift(c, fields, cofactors):
    t = [center(c*pow(m, -1, q), q) for m, q in zip(cofactors, fields, strict=True)]
    value = dot(t, [nearest(D, q) for q in fields])
    h = value//D
    h += (sum(t)-c-h) % 2
    assert dot(t, cofactors)-h*prod(fields) == c
    slope = nearest(value-h*D, 1 << 28)
    assert abs(slope) < R//2
    return [*t, -h], slope


def word_carry(words, predecessor, factors, mult, radix, prev, minimum):
    whole = [nearest(mult*x, radix) for x in factors]
    fixed = [nearest(center(mult*x, radix)*SPLIT*UNIT, radix) for x in factors]
    high = dot(words, [nearest(x, SPLIT) for x in fixed])
    low = dot(words, [center(x, SPLIT) for x in fixed])
    _, u = multiplier(mult*factors[-1], minimum)
    scale = nearest((mult*factors[-1]) << u, radix*prev)
    assert scale < R//2
    tail = (predecessor*scale) >> (3+u)
    assert max(abs(high), abs(low), abs(high+low//SPLIT+tail+UNIT//2)) < S64
    delta = nearest(high+low//SPLIT+tail, UNIT)
    return whole, delta


def replay(fields, radices, bounds, small):
    total = prod(fields)
    cofactors = [total//q for q in fields]
    ends = [int(b) for b in bounds]
    width = len(radices)
    checks = 0
    for variant in range(8):
        c = [(-1)**(variant+i)*(end-variant//2) for i, end in enumerate(ends)]
        c[variant % width] = variant-4
        states = [lift(x, fields, cofactors) for x in c]
        for mult in (1, 3):
            for wrap in (-1, 1):
                q, residues = [], []
                for i, (t, _) in enumerate(states):
                    sign = 1 if i else wrap
                    radix, prev = radices[i], radices[i-1]
                    whole, delta = word_carry(t, sign*states[i-1][1], [*cofactors, total],
                                              mult, radix, prev, small[i]*small[i-1])
                    current = dot(t, whole)+delta
                    exact = mult*(c[i]*prev+sign*c[i-1])
                    assert abs(current*radix*prev-exact) < BETA*radix*prev
                    q.append(current)
                    row = []
                    for p in fields:
                        raw = dot(t, [center(a, p) for a in whole])+delta
                        z = mont(raw, p)
                        assert abs(raw) < S64 and abs(z) < R//2 and (z*R-current) % p == 0
                        row.append(z)
                    residues.append(row)
                for i, radix in enumerate(radices):
                    sign = 1 if i else wrap
                    digit = mult*c[i]-radix*q[i]+sign*q[i-1]
                    assert abs(digit) <= BETA*radix
                    for j, p in enumerate(fields):
                        raw = (states[i][0][j]*center(mult*cofactors[j]*pow(R, -1, p), p)
                               +residues[i][j]*center(-radix, p)+sign*residues[i-1][j])
                        out = mont(raw, p)
                        assert abs(out) < p and (out*R*R-digit) % p == 0
                        checks += 1
    return checks


def strip():
    bands = list(strip_geometry())
    guard = max(max(upper[1]) for _, upper in bands)
    _, fields = list(banks(19, 9, guard))[1]
    total = prod(fields)
    mass = sum(p//2 for p in fields)+5
    print("strip fields, guard", fields, float(guard/total))
    terminal = 9*(max(fields)//2)**2
    print("terminal signed numerator, signed quotient fractions", terminal/S64,
          (terminal+max(fields)*R//2)/S64)
    assert terminal+max(fields)*R//2 < S64
    assert R < 3*min(fields)
    checks = 0
    for lower, upper in bands:
        radices = lower[0]
        delta = projection(fields, radices, 9 << 19, True)
        peak = max(mass*(p//2)+delta+p*R//2 for p in fields)
        print("raw quotient bound / 2^31", peak/S64)
        assert peak < S64
        assert all((p//2)**2+(R//2-1)*(p//2+1) < p*R//2 for p in fields)
        checks += replay(fields, *lower, radices)
        checks += replay(fields, *upper, radices)
    print("strip word checks", checks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions for the range checks")
    audit()
    strip()
