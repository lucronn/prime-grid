"""Certify the upper ambiguity bins by base order and small finite fields."""

from collections import Counter
from math import gcd, isqrt, prod

from flint import fmpz

from gfn_theta_family import gaussian_row, valuation
from structure import primes_through


HEIGHT = 333_192_839
SHIFT = 48 << 21
PREVIOUS = 55_532_140
PERIOD = 1 << 22
UPPER = 90_999_999 << 5
DELTA = 20000
LOWER = UPPER-DELTA


def residue_map(p):
    # The quotient's imaginary part is affine in X at each normalized z.
    coefficients = []
    for z in range(p):
        square = z*z % p
        if square == p-1:
            continue
        inverse = pow((square+1)**2, -1, p)
        coefficients.append(((square-1)*inverse % p, -2*z*inverse % p))
    return coefficients


def possible(coefficients, x, p):
    return {(slope*x+intercept) % p for slope, intercept in coefficients}


def field_checks():
    checks = 0
    for p in primes_through(19)[1:]:
        coefficients = residue_map(p)
        # Construct every normalized factor pair by literal multiplication.
        direct = {x: set() for x in range(p) if (x*x+1) % p}
        for z in range(p):
            real, imag = z*z-1, 2*z
            for a in range(p):
                for w in range(p):
                    if (a*real-w*imag) % p != 1:
                        continue
                    x = (a*imag+w*real) % p
                    if x in direct:
                        direct[x].add(w)
        for x, values in direct.items():
            assert values == possible(coefficients, x, p)
            checks += 1
    for m in range(3, 13):
        mod = 1 << m
        u = 1+mod//2
        a = pow(u, -2, mod)
        d = -pow(u, -3, mod)
        assert (u*u-1) % mod == 0 and a*u*u % mod == 1
        assert (a*u+d*u*u) % mod == 0
        assert d % (mod//2) == mod//2-1 and d % mod not in (1, mod-1)
    # A nonprimitive product of odd real part need not have coprime coordinates.
    assert gcd(3, 3) > 1 and (3**2-6**2-2*4*3*6) % 9 == 0
    print("Field image checks, strict local exponent controls", checks, 10)


def identity(x, v, a, d, u, t, counter):
    h = valuation(x)
    scale = 1 << (v-1)
    y = u*u+scale*scale*t*t
    assert gcd(u, t) == 1 and 2 <= v < h
    assert a*(u*u-scale*scale*t*t)-4*scale*scale*d*u*t == 1
    assert x == 2*scale*(a*u*t+d*(u*u-scale*scale*t*t))
    bits = min(valuation(y-1)-1, 2*v-3, h-v)
    assert (d*u**3+t) % (1 << min(2*v-2, h-v)) == 0
    assert (u-1) % (1 << bits) == 0 or (u+1) % (1 << bits) == 0
    assert d % (1 << bits) in (t % (1 << bits), -t % (1 << bits))
    counter["rows"] += 1
    counter["nontrivial modulus"] += bits >= 3
    counter["missing order"] += d % PERIOD not in (t % PERIOD, -t % PERIOD)
    counter["positive d"] += d > 0
    s = int(fmpz(d*d*t).root(3))
    if s**3 == d*d*t:
        counter["cube"] += 1
        assert t*a-2*d*u != 3*s
    for p in primes_through(43)[1:]:
        if (x*x+1) % p == 0:
            continue
        local = possible(residue_map(p), x, p)
        w = 2*scale**3*d*t*t % p
        if t % p == 0:
            counter["unsafe division"] += w not in local
        else:
            assert w in local
            counter["wrong sign"] += -w % p not in local
            counter["local checks"] += 1


def controls():
    generated, genuine = Counter(), Counter()
    for v in range(2, 9):
        scale = 1 << (v-1)
        for u in range(1, 3*scale, 2):
            for t in range(1, 8, 2):
                for d in range(-63, 64, 2):
                    real = u*u-scale**2*t*t
                    a, remainder = divmod(1+4*scale**2*d*u*t, real)
                    if not remainder:
                        x = 2*scale*(a*u*t+d*real)
                        if x > 0 and valuation(x) > v:
                            identity(x, v, a, d, u, t, generated)
    for x in range(8, 16385, 2):
        n = x*x+1
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        if len(factors) == 1 and factors[0][1] == 1:
            continue
        if prod(e+1 for _, e in factors) % 4 != 2:
            continue
        assert prod(p**e for p, e in factors) == n
        assert all(fmpz(p).is_prime() for p, _ in factors)
        prime, = [p for p, e in factors if e % 2]
        v, a, d, u, c = gaussian_row(x, prime, isqrt(n//prime))
        if 2 <= v < valuation(x):
            identity(x, v, a, d, u, c >> (v-1), genuine)
    assert (generated["rows"], genuine["rows"]) == (64, 60)
    combined = generated+genuine
    assert min(combined[name] for name in ("wrong sign", "unsafe division", "cube", "missing order"))
    print("Constructed and genuine counts", dict(generated), dict(genuine))


def candidates():
    # e^3 > 16. Hence the omitted part of the strip loses over 16 bits of X.
    assert (1 << 21)*DELTA > 12*UPPER
    assert sum(3**i*120//prod(range(1, i+1)) for i in range(6)) > 16*120
    start = PREVIOUS-12
    # 2^(H-32) <= [2^(3v-2) (2^22-1)]^2.
    assert 1 << (HEIGHT-32-(6*start-4)) <= (PERIOD-1)**2
    entries = set()
    pairs = 0
    for x in range(52450, 63551):
        if gcd(x, 6) != 1:
            continue
        for y in range(max(41810, LOWER//x+1), min(50590, UPPER//x)+1):
            if gcd(y, 6) == 1:
                pairs += 1
                entries.add(x*y)
    bases = sorted(entries)
    assert all(LOWER < d <= UPPER and gcd(d, 6) == 1 for d in bases)
    assert (pairs, len(bases), bases[0], bases[-1]) == (215, 206, 2911980071, 2911999925)
    print("Axis pairs, distinct upper D and endpoints", pairs, len(bases), bases[0], bases[-1])
    return bases


def tables(bases):
    result = []
    for p in primes_through(401)[1:]:
        coefficients = residue_map(p)
        groups = {}
        for idx, base in enumerate(bases):
            x = pow(base << 48, 1 << 21, p)
            assert (x*x+1) % p
            groups[x] = groups.get(x, 0) | (1 << idx)
        masks = [0]*p
        for x, group in groups.items():
            for value in possible(coefficients, x, p):
                masks[value] |= group
        result.append((p, masks))
    return result


def pairs(limit):
    assert isqrt(limit) < PERIOD//2
    # Then |d| >= PERIOD-t > PERIOD/2.
    for t in range(1, isqrt(2*limit//PERIOD)+1, 2):
        cap = limit//(t*t)
        for base in (PERIOD-t, PERIOD+t):
            for d in range(base, cap+1, PERIOD):
                yield d, t
                yield -d, t


def physical():
    assert 4*SHIFT > HEIGHT+8
    bases = candidates()
    full = (1 << len(bases))-1
    masks = tables(bases)
    unresolved = []
    for delta in range(13):
        v = PREVIOUS-delta
        assert min(2*v-3, SHIFT-v) >= 22 and 8*v > HEIGHT+12
        power = HEIGHT-6*v+4
        assert power == 3+6*delta
        limit = isqrt((1 << power)-1)
        assert (limit < PERIOD-1) == (delta < 7)
        if delta < 7:
            continue
        columns = [(p, pow(2, 3*v-2, p), values) for p, values in masks]
        total = probes = left = latest = 0
        for d, t in pairs(limit):
            total += 1
            value = d*t*t
            surviving = full
            for p, factor, values in columns:
                if t % p == 0:
                    continue
                probes += 1
                surviving &= values[factor*value % p]
                if not surviving:
                    latest = max(p, latest)
                    break
            if surviving:
                left += surviving.bit_count()
                if len(unresolved) < 5:
                    idx = (surviving & -surviving).bit_length()-1
                    unresolved.append((v, bases[idx], d, t))
        expected = 2*sum((limit//(t*t)+t)//PERIOD+(limit//(t*t)-t)//PERIOD
                         for t in range(1, isqrt(2*limit//PERIOD)+1, 2))
        assert total == expected
        print("Depth, max product, signed pairs, probes, last p, surviving tuples",
              v, limit, total, probes, latest, left)
        assert total == (4, 48, 420, 3492, 28364, 228052)[delta-7]
        assert left == 0, unresolved
    print("First unresolved", unresolved)
    return unresolved


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable exact controls")
    field_checks()
    controls()
    physical()
