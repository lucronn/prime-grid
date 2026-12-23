"""A scaled, division-free carry on the five-factor octet family."""

from collections import Counter
from fractions import Fraction as F
from math import prod
from random import Random

from gfn_aligned_carry import paired
from gfn_aligned_octet_supply import N, SHIFT, fields
from gfn_dither import TABLE, center, nearest, shift, square, value
from gfn_pair_envelope import GUARD, R, montgomery


FIXED = fields()[:6]
T = prod(FIXED)
BLOCK = 1 << 24
LOW = 942856113619723935324372560386171812349739009
HIGH = 1136119556520794264209259743558914178603810817


def bounds(*, raw=False):
    """Uniform word bounds on the 5,300-key grid, including the scale projection."""
    q = max(FIXED)
    word = (q*R + q*q)//(2*R)
    numerator = 5*word*(q//2)
    p = numerator//R + q//2 + 1
    w = word + p
    v = (p*(q//2) + w)//R + q//2 + 1
    assert numerator < 1 << 63 and w < R//2
    assert p*(q//2) + w < 1 << 63 and 3*v < 2*min(FIXED)
    ratio = F(T, SHIFT*LOW)
    assert 10953*SHIFT**2*HIGH <= T and ratio < 13199*SHIFT
    lift = GUARD + F(5*word, 663224321)*F(1+SHIFT*HIGH, T)
    assert lift < F(496, 1000)
    maximum = 3*ratio
    h = int(maximum*lift) + 2
    mass = 6*v if raw else sum(qi//2 for qi in FIXED)
    level_limit = 4 if raw else 3
    assert sum(F(v, qi) for qi in FIXED) < 4
    projection = 1 + F(mass, 2*BLOCK) + F(mass, 2*BLOCK**2)
    top_limit = maximum*level_limit+projection
    lift_error = projection/F(10953*SHIFT) + top_limit/(2*BLOCK**2)
    assert lift + lift_error < F(1, 2)
    approximation = F(mass, 2*BLOCK**2) + F(level_limit, 2*BLOCK) + maximum/(SHIFT*LOW-1)
    assert approximation < F(4, TABLE)
    assert top_limit < R//2
    assert (mass//2+BLOCK)*BLOCK < 1 << 63
    assert top_limit*(F(BLOCK**2, 10953*SHIFT) + 1) < 1 << 63
    assert (maximum*BLOCK/min(FIXED) + 1) + q//2 < R//2
    assert word + q//2 < R//2 and v+q//2 < R//2
    if not raw:
        assert mass+3+2*h < R
    assert level_limit*int(maximum+1)+h < R//2
    assert BLOCK**2 < 10953*SHIFT*R//2
    assert level_limit*BLOCK//2+mass//2+BLOCK+top_limit*BLOCK < 1 << 63
    print("Word, p, transfer, raw v, h", word, p, w, v, h)
    print("Lift, lift error, final error", float(lift), float(lift_error), float(approximation))
    return v, h


def mont(x, q):
    assert abs(x) < 1 << 63
    z = montgomery(x, q)
    assert abs(z) < R//2 and (z*R-x) % q == 0
    return z


class Plan:
    def __init__(self, s, a, *, raw=False):
        self.s = s
        self.a = a
        self.raw = raw
        self.radix = s*SHIFT
        self.variable = tuple(q for q in fields()[6:] if s % q == 0)
        assert len(self.variable) == 5 and prod(self.variable) == s
        self.primes = self.variable + FIXED
        self.parts = [s//q for q in self.variable]
        self.cofactors = [T//q for q in FIXED]
        self.scales = []
        self.inputs = []
        for j, q in enumerate(self.primes):
            part = s//q if j < 5 else s*(T//q)
            target = 1 if j < 5 else R
            self.scales.append((N//8)*pow(R, -5, q) % q)
            self.inputs.append(center(target*R**6*pow(part*(N//8), -1, q), q))
        self.rows = [[center(R**2*p*pow(s*(T//q), -1, q), q) for p in self.parts]
                     for q in FIXED]
        self.hi, self.lo = [], []
        for p in self.cofactors:
            weight = nearest(a*p*BLOCK**2, self.radix)
            upper = nearest(weight, BLOCK)
            self.hi.append(upper)
            self.lo.append(weight-upper*BLOCK)
        self.recip = nearest(BLOCK**2*self.radix, a*T)
        self.whole = nearest(a*T, self.radix)
        self.frac = nearest((a*T-self.whole*self.radix)*BLOCK, self.radix)
        self.outputs = []
        for q in self.primes:
            weights = ([a*p for p in self.cofactors] + [a*T, 1] if s % q == 0
                       else [a*(T//q), -self.radix, 1])
            self.outputs.append([center(x*pow(R, -1, q), q) for x in weights])

    def recover(self, c, rng):
        words = []
        for q, scale, wt in zip(self.primes, self.scales, self.inputs, strict=True):
            x = c*scale % q
            if x and rng.randrange(2):
                x -= q
            words.append(mont(x*wt, q))
        u = words[:5]
        r = sum(x*m for x, m in zip(u, self.parts, strict=True))
        assert (c-r) % self.s == 0
        p = [mont(paired(u[:4], row[:4]) + u[4]*row[4], q)
             for row, q in zip(self.rows, FIXED, strict=True)]
        sent = [x-y for x, y in zip(words[5:], p, strict=True)]
        assert max(map(abs, sent)) < R//2
        return r, p, sent

    def lift(self, p, incoming, draw, d, counts):
        v = [mont(x*center(self.radix, q) + y, q)
             for x, y, q in zip(p, incoming, FIXED, strict=True)]
        if self.raw:
            counts["outside center"] += sum(2*abs(x) > q for x, q in zip(v, FIXED, strict=True))
        else:
            v = [center(x, q) for x, q in zip(v, FIXED, strict=True)]
        return self.project(v, draw, d, counts)

    def project(self, v, draw, d, counts):
        top, low = paired(v, self.hi), paired(v, self.lo)
        level = -nearest((top >> 24)*self.recip, BLOCK**2)
        assert abs(level) <= (4 if self.raw else 3)
        raw = sum(x*m for x, m in zip(v, self.cofactors, strict=True))
        assert raw + level*T == d
        remainder = top + ((low+(draw << 32)) >> 24) + level*self.frac
        h = level*self.whole + (remainder >> 24)
        assert abs(h) < 11_000_000
        error = (level*self.whole*BLOCK**2 + top*BLOCK+low + level*self.frac*BLOCK)
        assert abs(error*self.radix - self.a*d*BLOCK**2)*TABLE < 4*self.radix*BLOCK**2
        counts["nonzero lift"] += level != 0
        counts["omit low"] += h != level*self.whole + ((top+(draw << 8)+level*self.frac) >> 24)
        counts["coordinates"] += 1
        return v, level, h

    def step(self, coefficients, draws, rng, counts):
        assert max(map(abs, coefficients)) < GUARD*self.s*T
        records = [self.recover(c, rng) for c in coefficients]
        remainders = [(c-r)//self.s for c, (r, _, _) in zip(coefficients, records, strict=True)]
        d = [SHIFT*r + previous for (r, _, _), previous in zip(records, shift(remainders), strict=True)]
        rows = []
        for i, (x, draw) in enumerate(zip(d, draws, strict=True)):
            incoming = [w if i else -w for w in records[i-1][2]]
            rows.append(self.lift(records[i][1], incoming, draw, x, counts))
        out = []
        for i, (v, level, h) in enumerate(rows):
            prev = rows[i-1][2] if i else -rows[-1][2]
            e = self.a*d[i] - self.radix*h + prev
            assert abs(e) <= self.radix
            for j, (q, row) in enumerate(zip(self.primes, self.outputs, strict=True)):
                if j < 5:
                    num = paired(v + [level, prev], row)
                else:
                    num = v[j-5]*row[0] + paired([h, prev], row[1:])
                digit = mont(num, q)
                assert abs(digit) < q and (digit*R**2 - e) % q == 0
            counts["wrong wrap"] += i == 0 and (2*remainders[-1]) % T != 0
            counts["h wrap"] += i == 0 and prev != 0
            out.append(e)
        return out

    def boundary(self, digits, expected, counts):
        """Recenter the five-term CRT sum before multiplying by the scale."""
        unwrapped, carry = [], []
        for digit in digits:
            terms = [center(digit*pow(m, -1, q), q)
                     for m, q in zip(self.parts, self.variable, strict=True)]
            low = sum(t*m for t, m in zip(terms, self.parts, strict=True))
            k, rem = divmod(digit-low, self.s)
            assert rem == 0 and abs(k) <= 514
            slope = sum(t*nearest(R, q) for t, q in zip(terms, self.variable, strict=True))
            b = nearest(slope, R)
            assert abs(b) <= 3
            unwrapped.append(SHIFT*(low-b*self.s))
            carry.append(k+b)
        ordinary = [x+y for x, y in zip(unwrapped, shift(carry), strict=True)]
        assert max(map(abs, ordinary)) <= self.radix
        assert value(ordinary, self.radix) == expected
        small = [center(x, SHIFT) for x in ordinary]
        inverse = small[1:] + [-small[0]]
        restored = [nearest(x, SHIFT)+self.s*y for x, y in zip(ordinary, inverse, strict=True)]
        assert max(map(abs, restored)) <= 257*self.s+1
        assert value(restored, self.radix) == value(digits, self.radix)
        counts["boundaries"] += len(digits)


def study():
    bounds()
    counts = Counter()
    rng = Random(20261221357)
    for s in (LOW, HIGH):
        plans = {a: Plan(s, a) for a in (1, 3)}
        radix = s*SHIFT
        guard = int(GUARD*s*T)
        for plan in plans.values():
            for _ in range(6):
                sample = [guard, -guard, guard-1, 0] + [rng.randint(-guard, guard) for _ in range(28)]
                draws = [4, 65532]*16
                plan.step(sample, draws, rng, counts)
        for n in (8, 32):
            modulus = radix**n + 1
            for digits in ([0]*(n-1) + [-3*s], [radix//2]*n,
                           [rng.randint(-radix, radix) for _ in range(n)]):
                expected = SHIFT*value(digits, radix) % modulus
                draws = [8*rng.randrange(8192)+4 for _ in range(n)]
                for a in (1, 3)*4:
                    expected = a*expected**2 % modulus
                    digits = plans[a].step(square(digits), draws, rng, counts)
                    assert SHIFT*value(digits, radix) % modulus == expected
                    plans[a].boundary(digits, expected, counts)
                    counts["wrong scale"] += value(digits, radix) != expected
                    counts["steps"] += 1
    assert min(counts.values()) > 0 and counts["steps"] == 96
    print(dict(counts))
    old_wide = 7 + 7 + 6 + 30 + 18 + 1 + 17
    new_wide = 2 + 18 + 6 + 3 + 6 + 2 + 1 + 20 + 1 + 12
    assert (old_wide, new_wide) == (86, 71)
    for price in (1, 2):
        common = F(11, 16)*(504+504+24+24+32+3+72*price) + 33
        old, new = common + old_wide*price+45, common + new_wide*price+47
        print("Wide charge, old, new, saved %, speedup", price, float(old), float(new),
              float(100*(1-new/old)), float(old/new))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    study()
