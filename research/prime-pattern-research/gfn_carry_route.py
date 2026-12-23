"""Absorb coefficient parity into a 2S lift and eliminate one shared word."""

from collections import Counter
from fractions import Fraction as F
from math import gcd
from random import Random

from gfn_skip_scale_split import (
    FIELDS, FIRST, GUARD, LARGE, LIMIT, N, Q, R, RADICES, RECIP, S, SECOND,
    SMALL, S_PARTS, T, TABLE, T_PARTS, center, convert, divide, dot, montgomery,
    nearest, shift, signed_word, square, value,
)


SCALE = 2*S
LARGE_PARTS = (S_PARTS[0], *(2*x for x in S_PARTS[1:]))
DENOMS = (2*FIRST[0], *FIRST[1:])
WEIGHTS = tuple(nearest(1 << 60, q) for q in DENOMS)


def bounds():
    assert all((q-1) % (2*N) for q in FIRST)
    assert all(q % 2 == 1 for q in FIELDS)
    assert all(c % 2 == 0 and SMALL <= c <= LARGE for c in RADICES.values())
    assert all((part*q == SCALE) for part, q in zip(LARGE_PARTS, DENOMS, strict=True))
    u = [3*q//4 for q in FIRST]
    u[0] += FIRST[0]
    v = [3*q//4 for q in SECOND]
    assert max(u) < LIMIT
    errors = []
    for caps, fields, weights in ((u, DENOMS, WEIGHTS), (v, SECOND, RECIP[6:])):
        assert max(weights) < LIMIT
        assert dot(caps, weights) < 1 << 63
        err = sum(x*abs(F(1, q)-F(w, 1 << 60))
                  for x, q, w in zip(caps, fields, weights, strict=True))
        errors.append(err+F(1, 1 << 27))
    x, y = F(37, 8), F(15, 4)
    ex, ey = errors
    size = GUARD/2+x*LARGE/T+x/T
    assert size+y < 2214
    ratio = nearest(LARGE << 22, T)
    rate = nearest(3*T << 37, SMALL)
    first = (x+ex)*(1 << 27)
    short = (size+ey+F(1, 1 << 19))*(1 << 19)
    assert max(first, (y+ey)*(1 << 27), short, ratio, rate) < LIMIT
    assert first*ratio+(y+ey)*(1 << 49)+(1 << 48) < 1 << 63
    assert short*rate+(1 << 56) < 1 << 63
    error = ey+ex*LARGE/T+(x+ex)/(1 << 23)+x/T
    assert GUARD/2+error < F(1, 2)
    residual = ey+F(1, 1 << 19)
    rounding = (3*residual*T/SMALL+(size+residual)/(1 << 38)
                +3*size*T/(SMALL*(SMALL-1)))
    assert rounding < F(2, TABLE)
    assert 3*(x+(GUARD*T/2+x)/SMALL)+rounding < 14
    peaks = []
    for q in SECOND:
        wide = sum(u)*(q//2)
        p = (wide+LIMIT*q)//R
        term = 3*q//4+p*(1+q//2)
        out = (term+LIMIT*q)//R
        assert max(wide, term) < 1 << 63 and p < LIMIT and 4*out <= 3*q
        peaks.append((p, out))
    mass = sum(v)+2214+28
    assert mass < R and all(mass*(q//2) < min(1 << 63, LIMIT*q) for q in FIELDS)
    print("Caps u0, |λ|, |h|, p, v, mass", u[0], int(size+y), 14,
          *map(max, zip(*peaks)), mass)
    print("Projection caps", dot(u, WEIGHTS), dot(v, RECIP[6:]))
    print("x,y errors, lift, final", float(ex), float(ey), float(GUARD/2+error),
          float(rounding))


def successor(index, n):
    # The diagonal at coefficient i+1 uses digit j and its opposite.
    return ((index >> 1)+1) & (n//2-1)


def addresses():
    assert N == 512*4096
    # Translate a 64-position pair of groups by multiples of one sector.
    samples = (0, 64, 4096-64, 4096, N//2-64, N//2, N-64)
    for base in samples:
        for i in range(base+1, base+64, 2):
            assert successor(i, N) == ((i+1) % N)//2
    counts = Counter()
    for base in (0, 32):
        for name, delta in (("ordinary", 0), ("next", 1)):
            counts[name] += 2*len({(i//2+delta)//32 for i in range(base, base+32, 2)})
    assert (counts["ordinary"], counts["next"]) == (4, 6)
    print("Regular parity sector bytes", *(counts[k]*(N//64)*32 for k in ("ordinary", "next")))
    print("Saved shared bytes including 512 two-write one-read bootstraps", 8*N+12*512)


def two_s(coeff, radix, a, draws, rng, counts, digits=None):
    n = len(coeff)
    assert max(map(abs, coeff)) <= GUARD*Q
    columns = []
    for q, basis in zip(FIRST, LARGE_PARTS, strict=True):
        terms = divide(coeff, radix, q)
        inverse = pow(basis, -1, q)
        columns.append([signed_word(r*inverse, q, rng) for r in terms])
    for i, word in enumerate(columns[0]):
        bit = coeff[(i+1) % n] & 1
        if digits is not None:
            j = successor(i, n)
            assert bit == ((digits[j] ^ digits[j+n//2]) & i & 1)
            counts["stale diagonal"] += bit != coeff[i] & 1
        columns[0][i] += FIRST[0]*((word ^ bit) & 1)
        assert abs(columns[0][i]) < LIMIT
    rows = list(zip(*columns, strict=True))
    k = [dot(u, LARGE_PARTS) for u in rows]
    d = []
    for c, now, prev in zip(coeff, k, shift(k), strict=True):
        z, rem = divmod(c-radix*now+prev, SCALE)
        assert not rem
        assert (c-radix*now+prev+S) % SCALE == S
        counts["flipped successor"] += 1
        d.append(z)
    counts["bad k wrap"] += bool((coeff[0]-radix*k[0]+k[-1]) % SCALE)
    columns = []
    for q, part in zip(SECOND, T_PARTS, strict=True):
        inverse = pow(SCALE*part, -1, q)
        projection = [center(R*R*v*inverse, q) for v in LARGE_PARTS]
        p = [montgomery(dot(row, projection), q) for row in rows]
        small = []
        for i, prev in enumerate(shift(p)):
            t = signed_word(R*coeff[i]*inverse, q, rng)
            v = montgomery(t+p[i]*center(-radix, q)+prev, q)
            assert 4*abs(v) <= 3*q and (v*part-d[i]) % q == 0
            small.append(v)
        columns.append(small)
    ratio = nearest(radix << 22, T)
    rate = nearest(a*T << 37, radix)
    h, lifted = [], []
    for i, v in enumerate(zip(*columns, strict=True)):
        x = dot(rows[i], WEIGHTS) >> 33
        y = dot(v, RECIP[6:]) >> 33
        lift = (-x*ratio-(y << 22)+(1 << 48)) >> 49
        assert abs(lift) <= 2214 and dot(v, T_PARTS)+lift*T == d[i]
        short = (y >> 8)+(lift << 19)
        scaled = short*rate+(draws[i] << 40)
        assert abs(short) < LIMIT and abs(scaled) < 1 << 63
        assert abs((short*rate)*radix-(a*d[i] << 56))*TABLE < 2*(radix << 56)
        h.append(scaled >> 56)
        lifted.append((*v, lift))
    assert max(map(abs, h)) <= 14
    out = [a*x-radix*y+z for x, y, z in zip(d, h, shift(h), strict=True)]
    assert max(map(abs, out)) <= radix
    modulus = radix**n+1
    ref = a*value(coeff, radix) % modulus
    actual = value(out, radix)
    assert actual*SCALE % modulus == ref
    counts["bad h wrap"] += (actual+2*h[-1])*SCALE % modulus != ref
    counts["wrong scale"] += actual*S % modulus != ref
    for j, q in enumerate(FIELDS):
        inverse = pow(R, -1, q)
        weights = [center(a*t*inverse, q) for t in (*T_PARTS, T)]
        adjust = [center(-radix*inverse, q), center(inverse, q)]
        for i, prev in enumerate(shift(h)):
            v = lifted[i]
            body = dot(v, weights) if j < 6 else v[j-6]*weights[j-6]
            result = montgomery(body+dot((h[i], prev), adjust), q)
            assert abs(result) < q and (result*R*R-out[i]) % q == 0
            counts["words"] += 1
            if j == 0:
                assert (sum(v)+prev-out[i]) % 2 == 0
                counts["parities"] += 1
    return out


def digits(value_in, radix, n):
    if value_in == radix**n:
        return [-1]+[0]*(n-1)
    result = []
    for _ in range(n):
        value_in, digit = divmod(value_in, radix)
        result.append(digit)
    assert value_in == 0
    return result


def check(name, rng):
    radix = RADICES[name]
    counts = Counter()
    limit = int(GUARD*Q)
    panel = [-limit, 1-limit, -1, 0, 1, limit-1, limit]
    panel += [rng.randint(-limit, limit) for _ in range(32-len(panel))]
    for a in (1, 3):
        for draw in (2, TABLE-2):
            for row in (panel, panel[::-1]):
                two_s(row, radix, a, [draw]*len(row), rng, counts)
    for n in (8, 32, 128):
        modulus = radix**n+1
        assert gcd(SCALE, modulus) == 1
        targets = (0, 3, modulus-1, rng.randrange(modulus))
        for target in targets:
            current = digits(target*SCALE % modulus, radix, n)
            control = digits(target*S % modulus, radix, n)
            draws = [4*rng.randrange(TABLE//4)+2 for _ in current]
            for a in (3, 1, 3, 3, 1, 1):
                current = two_s(square(current), radix, a, draws, rng, counts, current)
                # The reference's optional octet terminal is specialized to 32 digits.
                control, _, _ = convert(square(control), radix, a, draws, rng,
                                        control if n == 32 else None)
                target = a*target**2 % modulus
                assert value(current, radix) == SCALE*target % modulus
                assert value(control, radix) == S*target % modulus
                counts["steps"] += 1
    assert all(counts[k] for k in ("bad k wrap", "bad h wrap", "stale diagonal", "wrong scale"))
    print(name, dict(counts))


if __name__ == "__main__":
    bounds()
    addresses()
    rng = Random(20261221217)
    for point in ("small", "large", "one", "four"):
        check(point, rng)
