"""Collapse seven quotient rows by sharing four field factors with the radix."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import gcd, prod
from random import Random
from struct import pack

from gfn_aligned_grid import SHIFT, axes
from gfn_dither import SCALE, SPLIT, TABLE, center, dot, nearest, shift, square, value
from gfn_packing_floor import ORIGINAL, paired_counts
from gfn_pair_envelope import (COFACTORS, FIELDS, GUARD, LARGE, N, Q, R, SMALL,
                               SignedCarry, montgomery)


D_MAX = LARGE//prod(FIELDS[-4:])//SHIFT
T_BOUND = tuple((q*R+q*q)//(2*R) for q in FIELDS)
GUARD_INT = int(GUARD*Q)
ORACLE_SHA = "a53f3516f839f5269d6a56700a7f4abd828c7b888fc25358a9765fd4424ef6c9"


def proof(quotient_error, h_bits, correction_bits):
    mass = sum(T_BOUND)+7
    shared = sum(T_BOUND[:4])
    assert D_MAX < 1 << 27 and SHIFT*D_MAX < 1 << 39
    fraction = GUARD if quotient_error == 31507 else 1
    assert 3*fraction*Q/SMALL**2+1+1/(1 << 19) < quotient_error
    adjustment = (mass+1)//2+quotient_error
    assert adjustment < R
    weight = D_MAX//2+1
    assert weight+max(T_BOUND) < R//2
    partial = D_MAX*adjustment+weight*mass
    correction = SHIFT*D_MAX*quotient_error+(SHIFT//2)*shared
    assert partial < 1 << 60 and correction < 1 << correction_bits
    assert (correction+3*mass)//SHIFT < 1 << h_bits
    print("Uniform d, mass, shared mass, adjustment, partial, correction",
          D_MAX, mass, shared, adjustment, partial, correction)
    for full in (True, False):
        limits = []
        for q, bound in zip(FIELDS, T_BOUND, strict=True):
            row = mass*(q//2)+adjustment if full else shared*(q//2)+correction
            reduced = row//R+q//2+1
            emitted = bound*(q//2)+reduced*(1 if full else 1+q//2)
            assert row < 1 << 63 and reduced < R//2 and emitted < R*q//2
            limits.append((row, reduced, emitted/(R*q//2)))
        print("Full row" if full else "Compressed row", *(max(col) for col in zip(*limits)))


def paired(words, row):
    """Emulate two's-complement 64-bit wrapping of the shared-pair dot product."""
    assert len(words) == len(row) and not len(words) % 2
    acc = 0
    for i in range(0, len(row), 2):
        x, y = words[i:i+2]
        a, b = row[i:i+2]
        assert max(abs(x+b), abs(y+a)) < 1 << 31
        acc = (acc+(x+b)*(y+a)-x*y-a*b) % (1 << 64)
    result = center(acc, 1 << 64)
    assert result == dot(words, row)
    return result


class Aligned(SignedCarry):
    def __init__(self, shared, d, a):
        self.s = prod(FIELDS[j] for j in shared)
        self.t = Q//self.s
        self.d = d
        self.u = SHIFT*d
        self.shared = shared
        # Only the unshared, odd transform fields invert SHIFT*d.
        assert len(set(shared)) == len(shared) == 4 and d % 3 and 0 < d <= D_MAX < min(FIELDS)
        assert SMALL <= self.s*self.u <= LARGE
        super().__init__(self.s*self.u, a)
        self.lift_shift = 24
        self.factor = [1 if j in shared else self.u for j in range(11)]
        self.weights = [center(w*pow(f, -2, q), q) for w, f, q in
                        zip(self.weights, self.factor, FIELDS, strict=True)]
        self.g = []
        self.r = []
        for j, m in enumerate((*COFACTORS, Q)):
            g = a+SHIFT*nearest(a*(m-self.s), self.s*SHIFT)
            if j in shared:
                assert 2*abs(g*self.s-a*m) <= SHIFT*self.s
            else:
                assert g*self.s == a*m
            r, remainder = divmod(self.u*self.whole[j]-g+a, SHIFT)
            assert remainder == 0 and abs(r) <= d//2+1
            self.g.append(g)
            self.r.append(r)
        self.short_rows = [[center(self.g[k], q) for k in shared] for q in FIELDS]
        self.previous = [center(a*(self.t//q)*pow(R, -1, q), q) if j not in shared else 0
                         for j, q in enumerate(FIELDS)]
        self.frac = [hi*SPLIT+lo for hi, lo in self.fraction]
        self.rise = [hi*SPLIT+lo for hi, lo in self.slope]

    def scaled_lift(self, coefficient, signs):
        words = []
        for j, q in enumerate(FIELDS):
            x = coefficient*self.factor[j]**2*self.scale[j] % q
            if signs >> j & 1:
                x -= q
            t = montgomery(x*self.weights[j], q)
            assert abs(t) <= T_BOUND[j]
            words.append(t)
        top = dot(words, self.high[:-1])+self.high[-1]//2
        h = ((top >> self.lift_shift)*self.reciprocal) >> 32
        assert abs(h) <= 7
        words.append(-h)
        assert dot(words, (*COFACTORS, Q)) == coefficient
        return words

    def split(self, t, kappa):
        assert abs(kappa) < R
        product = self.d*(kappa % R) - (self.d*R if kappa < 0 else 0)
        assert product == self.d*kappa
        h = product+paired(t, self.r)
        assert abs(h) < 1 << 42
        c = SHIFT*h-self.a*sum(t)
        assert abs(c) < 1 << 54
        z = dot(t, self.whole)+kappa
        assert self.u*z == dot(t, self.g)+c
        subset = [t[j] for j in self.shared]
        rows = []
        for j, q in enumerate(FIELDS):
            if j in self.shared:
                raw = paired(t, self.rows[j])+kappa
                assert (raw-z) % q == 0
            else:
                raw = paired(subset, self.short_rows[j])+c
                assert (raw-self.u*z+self.a*t[j]*(self.t//q)) % q == 0
            word = montgomery(raw, q)
            assert abs(word) < R//2
            rows.append(word)
        return z, rows

    def adjustment(self, t, prev, draw):
        return (dot(t, self.frac)+prev+draw*(SCALE//TABLE))//SCALE

    def projected_slope(self, t):
        return dot(t, self.rise)

    def replay(self, coefficients, signs, draws, mutations):
        assert max(map(abs, coefficients)) <= GUARD_INT
        ts = [self.scaled_lift(x, s) for x, s in zip(coefficients, signs, strict=True)]
        slopes = [self.projected_slope(t) for t in ts]
        z, rows = [], []
        for t, prev, u in zip(ts, shift(slopes), draws, strict=True):
            kappa = self.adjustment(t, prev, u)
            exact, words = self.split(t, kappa)
            z.append(exact)
            rows.append(words)
        digits = [self.a*x+prev-self.radix*y
                  for x, prev, y in zip(coefficients, shift(z), z, strict=True)]
        outputs = bytearray()
        for i, digit in enumerate(digits):
            direction = 1 if i else -1
            for j, q in enumerate(FIELDS):
                prev = rows[i-1][j]
                if j in self.shared:
                    numerator = self.raw[j]*ts[i][j]+direction*prev
                else:
                    cancel = center(-self.radix, q)*rows[i][j]
                    diagonal = ts[i-1][j]*self.previous[j]
                    numerator = cancel+direction*(prev+diagonal)
                    mutations["wrong scale"] += (self.u-1)*digit % q != 0
                    mutations["stale"] += (ts[i][j]-ts[i-1][j])*self.previous[j] % q != 0
                    if i == 0:
                        mutations["wrong wrap"] += 2*diagonal % q != 0
                assert abs(numerator) < R*q//2
                out = montgomery(numerator, q)
                assert -q < out < q and (out*R**2-self.factor[j]*digit) % q == 0
                outputs += pack("<i", out)
        return digits, outputs


def panels():
    rng = Random(20261221558)
    digest = sha256()
    mutations = Counter()
    cases = 0
    for subset in combinations(range(11), 4):
        multiple = prod(FIELDS[j] for j in subset)*SHIFT
        lo, hi = -(-SMALL//multiple), LARGE//multiple
        while gcd(lo, 6) > 1:
            lo += 1
        while gcd(hi, 6) > 1:
            hi -= 1
        for d in (lo, hi):
            for a in (1, 3):
                plan = Aligned(subset, d, a)
                g = GUARD_INT
                coefficients = [g, -g, 0, 1, -1, rng.randint(-g, g)]
                signs = [rng.getrandbits(11) for _ in coefficients]
                draws = [rng.randrange(TABLE) for _ in coefficients]
                _, out = plan.replay(coefficients, signs, draws, mutations)
                digest.update(out)
                cases += 1
    print("Plans, emitted words, SHA, mutations", cases, cases*66, digest.hexdigest(), mutations)
    assert cases == 1320 and digest.hexdigest() == ORACLE_SHA
    assert all(mutations[name] for name in ("wrong scale", "stale", "wrong wrap"))


def wide_correction():
    plan = Aligned((0, 1, 2, 3), 53658731, 3)
    words = [-1224736766, -1218445213, 1214250840, -1212153696, 1205862153, 1161822110,
             1151336305, 1138753531, -1107296201, 1092615949, 1012924318]
    t = [montgomery(w*m, q) for w, m, q in zip(words, plan.weights, FIELDS, strict=True)]
    top = dot(t, plan.high[:-1])+plan.high[-1]//2
    t.append(-(((top >> 24)*plan.reciprocal) >> 32))
    coefficient = dot(t, (*COFACTORS, Q))
    signs = sum((w < 0) << j for j, w in enumerate(words))
    assert abs(coefficient) < GUARD_INT and plan.scaled_lift(coefficient, signs) == t
    kappa = dot(t, plan.frac)//SCALE
    assert kappa == 2405429381 and kappa >= 1 << 31
    plan.split(t, kappa)
    plan.split([-v for v in t], dot([-v for v in t], plan.frac)//SCALE)
    print("Guarded correction exceeding signed 32 bits", kappa)


def connected():
    rng = Random(20261221547)
    left, right = axes()
    checks = steps = 0
    for i, j in ((0, 0), (-1, -1), (1637, 981), (424, 2)):
        _, a, x = left[i]
        _, b, y = right[j]
        base = SHIFT*left[i][0]*right[j][0]
        group = tuple(sorted(a+b))
        plans = {mult: Aligned(group, x*y, mult) for mult in (1, 3)}
        control = {mult: SignedCarry(base, mult) for mult in (1, 3)}
        for length in (4, 16):
            starts = [[-1]+[0]*(length-1), [base//2]*length,
                      [rng.randrange(base) for _ in range(length)]]
            for start in starts:
                draws = [rng.randrange(TABLE) for _ in start]
                g = [(v*TABLE+u*base)//(base*TABLE) for v, u in zip(start, draws, strict=True)]
                digits = [v-base*h+prev for v, h, prev in zip(start, g, shift(g), strict=True)]
                target = value(start, base)
                for mult in (1, 3, 3, 1)*2:
                    signs = [rng.getrandbits(11) for _ in start]
                    other = control[mult].step(digits, draws, rng)
                    digits, _ = plans[mult].replay(square(digits), signs, draws, Counter())
                    target = mult*target**2 % (base**length+1)
                    assert value(digits, base) == target == value(other, base)
                    checks += sum(x != y for x, y in zip(digits, other, strict=True))
                    steps += 1
        # Treat an unshared field as shared. A unit quotient with zero
        # predecessor exposes the dropped cancellation.
        false_field = plans[1].factor.index(plans[1].u)
        assert base % FIELDS[false_field] != 0
        t = plans[1].scaled_lift(base+base//2, 0)
        z, _ = plans[1].split(t, dot(t, plans[1].frac)//SCALE)
        assert z == 1 and base*z % FIELDS[false_field] != 0
    assert checks == 0 and steps == 192
    print("Connected steps and different integer digits", steps, checks)


def price():
    old, additions = paired_counts(11)
    # Charge the new paired dot, high and low portions of d*kappa, and
    # the removed quotient columns and zero cancellation terms.
    new = old-7*(12-4)+12+3-4*2
    transform = 3*11*N*20+13*11*N//2
    assert transform+old*N == ORIGINAL
    total = transform+new*N
    print("Old and new carry halves, paired input adds, square total, saving, speedup",
          old, new, additions, additions-7*8+12, total, 1-total/ORIGINAL, ORIGINAL/total)
    assert 100*total < 97*ORIGINAL


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all word and residue checks")
    proof(31507, 42, 54)
    proof(64000, 43, 55)
    wide_correction()
    panels()
    connected()
    price()
