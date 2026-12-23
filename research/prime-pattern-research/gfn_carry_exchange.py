"""How many bits must the predecessor communicate after an even CRT lift?"""

from collections import Counter
from fractions import Fraction as F
from math import gcd, log2, prod

from gfn_skip_twiddle_cut import FIELDS


FIRST, SECOND = FIELDS[:6], FIELDS[6:]
S, T = prod(FIRST), prod(SECOND)
N, R, L = 1 << 21, 1 << 32, 1 << 16
RADICES = {
    "small": (3_256_033_567 << 8)**4,
    "large": (3_536_515_888 << 8)**4,
    "one": (425_666_959_249 << 1)**4,
    "four": (55_826_137_939 << 4)**4,
}
COFACTORS = [2*(S//q) for q in FIRST]
PARTS = [T//q for q in SECOND]
FIRST_INVERSE = [pow(t, -1, q) for t, q in zip(COFACTORS, FIRST, strict=True)]
LAST_INVERSE = [R*pow(S*t, -1, q) % q for t, q in zip(PARTS, SECOND, strict=True)]
ERROR = F(4907, 10**11)
QUARTER = L//4+2


def center(x, q):
    return (x+q//2) % q-q//2


def nearest(n, d):
    return (n+d//2)//d


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def montgomery(v, q):
    lo = center(v*pow(q, -1, R), R)
    numerator = v-lo*q
    assert numerator % R == 0
    return numerator//R


def first(k):
    return tuple(center(k*inv, q) for q, inv in zip(FIRST, FIRST_INVERSE, strict=True))


def last(c):
    return tuple(center(c*inv, q) for q, inv in zip(SECOND, LAST_INVERSE, strict=True))


def unique(words, fields):
    return all(4*abs(x) < q for x, q in zip(words, fields, strict=True))


def check_limits():
    low, high = RADICES["small"], RADICES["large"]
    assert all(low <= c <= high and c % 2 == 0 for c in RADICES.values())
    assert all(gcd(q, S*T//q) == 1 for q in FIELDS)
    assert 7*high**2*1000 < 995*S*T and S < low**2//4
    # Difference from a half draw, current digit term and inherited carry.
    slack = F(2, L)+21*F(high, S)+F(27, low)+ERROR
    assert slack < F(1, 2000)
    assert 2**158 < low < high < 2**159
    assert S > 10**9*T and prod(2*(3*q//4)+1 for q in SECOND)*100 < 760*T
    assert (sum(F(1, q) for q in SECOND)+F(10, low)) < F(1, 10**6)
    assert (1+F(2, low))**2 < F(1000001, 10**6)
    # Per pair use (1+1.001*S/(a*T*g))*(1+4g). The total gcd
    # over the unrestricted interval is at most C^2*(1+ln C).
    for a in (1, 3):
        bound = ((1+F(5005*S, 1000*a*T))*F(1000001, 4*10**6)
                 + 4*112)
        assert bound < F(126*S, 100*a*T)
        outputs = F(999999, 10**6)**2 * F(100*a*low**2, 126*S)
        messages = outputs / (F(760, 100)*2*(18*a+1))
        assert messages > 2**128
        print("multiplier, bits required (log2 lower bound)", a, log2(messages))
    print("rounding slack", float(slack))


def miniatures():
    tests = rejected = 0
    for c in (12, 16, 20, 24):
        for t in (5, 7, 9):
            for k in (1, 2, 5):
                for b in range(c//2, c+1):
                    for d in range(c//2, c+1):
                        g = gcd(b, d)
                        # Directly count collisions for all attainable right sides.
                        hist = Counter(2*(b*x-d*y) for x in range(-c, c+1)
                                       for y in range(-c, c+1))
                        sums = Counter()
                        for delta, count in hist.items():
                            for j in range(-k, k+1):
                                sums[delta-j*t] += count
                        bound = (1+k//g)*(1+4*g)
                        if gcd(g, t) == 1:
                            assert max(sums.values()) <= bound
                            tests += 1
                        else:
                            rejected += max(sums.values()) > bound
    assert rejected
    print("gcd pair checks, nonunit failures", tests, rejected)


def pair(target, c):
    high = nearest(center(target, S), c)
    low = center(target, S)-high*c
    assert abs(low) <= c//2 and abs(high) < c
    return low, high


def find(c, a):
    # At index eight force one unambiguous nonzero u. At the next
    # index require all words to have only one legal signed alias.
    k = COFACTORS[0]*nearest(QUARTER*FIRST[0], 2*L*a)
    assert unique(first(k), FIRST)
    for step in range(1, 20_001):
        b = c-step
        if gcd(b, S*T) != 1:
            continue
        y, x = pair(-(k+c**3*b*b)*pow(2*b, -1, S), c)
        g9 = -(2*b*x+c*c*b*b)
        if not unique(first(g9), FIRST) or not unique(last(2*b*y), SECOND):
            continue
        base = (-x*x*pow(2*b, -1, T)) % T
        lo, hi = base-((c+base)//T)*T, base+((c-base)//T)*T
        assert -c <= lo < -c+T and c-T < hi <= c
        print("distance b from C", step)
        return [(b, x, y, z) for z in (lo, hi)]
    raise AssertionError("search budget")


def sparse(c, values):
    b, x, y, z = values
    r, s = pair(-(z*c**2+y*c**3+x*c**4+b*c**6), c)
    digits = [r, s, z, y, x, 0, b]
    assert max(map(abs, digits)) <= c
    assert sum(v*c**i for i, v in enumerate(digits)) % S == 0
    coeff = [0]*13
    for i, v in enumerate(digits):
        for j, w in enumerate(digits):
            coeff[i+j] += v*w
    assert max(map(abs, coeff))*1000 < 995*S*T
    inv = {12: 0}
    for i in range(12, 0, -1):
        inv[i-1] = (c*inv[i]-coeff[i]) % S
    assert (c*inv[0]-coeff[0]) % S == 0
    return digits, coeff, inv


def project(u):
    return tuple(montgomery(dot(u, [center(R*w*inv, q) for w in COFACTORS]), q)
                 for q, inv in zip(SECOND, LAST_INVERSE, strict=True))


def fixed(c, a, draw, u, t, parity, prev, sign):
    p = project(u)
    v = [montgomery(t[j]+p[j]*center(-c, q)+sign*prev[j], q)
         for j, q in enumerate(SECOND)]
    assert all(4*abs(x) <= 3*q for x, q in zip(v, SECOND, strict=True))
    xp = dot(u, [nearest(1 << 60, q) for q in FIRST]) >> 32
    yp = dot(v, [nearest(1 << 60, q) for q in SECOND]) >> 33
    lower = (-xp*nearest(c << 22, T)-(yp << 22)) >> 49
    lift = lower+((lower ^ parity ^ sum(v)) & 1)
    short = (yp >> 9)+(lift << 18)
    h = (short*nearest(a*T << 37, c)+(draw << 39)) >> 55
    return dot(v, PARTS)+T*lift, h


def verify(c, a, values, rotate):
    digits, coeff, inv = sparse(c, values)
    # Shift the input by n/2-4 to push its square's degree eight over zero.
    direction = -1 if rotate else 1
    observations, hs, ds = [], [], []
    prior = first(inv[7])
    margins = []
    for i, draw in ((8, QUARTER), (9, L//2+2)):
        if rotate:
            draw = L-draw
        sign = direction if i == 8 else 1
        word = direction*coeff[i]
        u, t = first(direction*inv[i]), last(word)
        assert unique(u, FIRST) and unique(t, SECOND)
        assert i != 8 or not any(t)
        bits = (digits[4] & 1, 0) if not rotate else (0, digits[4] & 1)
        parity = (bits[0] ^ bits[1]) if i == 8 else 0
        assert parity == word & 1
        observations.append((u, t, bits, draw))
        current, incoming = dot(u, COFACTORS), dot(prior, COFACTORS)
        d, rem = divmod(word-c*current+sign*incoming, S)
        assert rem == 0
        h, residual = divmod(a*d*L+c*draw, c*L)
        margins.append(F(min(residual, c*L-residual), c*L))
        assert margins[-1] > ERROR
        assert fixed(c, a, draw, u, t, parity, project(prior), sign) == (d, h)
        if i == 8:
            assert (word-c*current-sign*incoming) % S != 0
            assert fixed(c, a, draw, u, t, parity, project(prior), -sign)[0] != d
        prior = u
        hs.append(h)
        ds.append(d)
    result = a*ds[1]-c*hs[1]+hs[0]
    assert abs(result) <= c
    return observations, hs, ds, result, min(margins)


def witnesses():
    smallest = F(1)
    count = 0
    for label, c in RADICES.items():
        for a in (1, 3):
            values = find(c, a)
            for rotate in (False, True):
                left, right = [verify(c, a, row, rotate) for row in values]
                assert left[0] == right[0] and left[1][1] == right[1][1]
                assert left[2][1] == right[2][1] and abs(left[1][0]-right[1][0]) == 1
                assert abs(left[3]-right[3]) == 1 and (left[3] ^ right[3]) & 1
                smallest = min(smallest, left[-1], right[-1])
                if rotate:
                    assert (left[3], right[3]) == (-original[0], -original[1])
                else:
                    original = left[3], right[3]
                count += 1
            print(label, a, "both signs passed")
    print("two-state collisions, smallest rounding margin", count, float(smallest))


if __name__ == "__main__":
    check_limits()
    miniatures()
    witnesses()
