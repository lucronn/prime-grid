"""Alignment of the ten-limb reciprocal family with 4096-column final inverses."""

from decimal import Decimal as D
from fractions import Fraction as F
from math import ceil, isqrt, prod
from random import Random

import prime_norm_window_reciprocal_early as early
import prime_norm_window_reciprocal_ten as ten
from prime_norm_window_reciprocal_sixteenfold import H, add, convolve, limbs, shorten, value
from prime_norm_window_reciprocal_sixteenjitter import (
    B, CAP, FIELDS, GROUP, Q, RISK, S, log_lower, recode, table,
)


W = 4096
M = 1014*W
R = 40*M+4
N = 2*M+1
STEPS = 2*R-1
R_UNIT = 40*M
N_UNIT = 2*M
STEPS_UNIT = 2*R_UNIT-1
REPLAY = 148_664_943
OLD = early.direct.R


def geometry():
    assert R == 166_133_764 and M-W < (OLD-4)//40 <= M
    assert W % GROUP == 0 and N <= W*W//2 and 2*N-1 < W*W
    # 1014 rows per raw block, four blocks, one top square and the zero tail.
    assert (W-4*(M//W))*W-1 == W*W-(2*N-1) == 163_839
    assert R_UNIT == 166_133_760 and W*W-(2*N_UNIT-1) == 163_841
    # Floor and ceiling bounds on log10(2), hence on decimal length.
    assert D(".301029995663") < D(2).log10() < D(".301029995664")
    assert 100_022_492*10**12 < 2*R*301_029_995_663
    assert (2*R+1)*301_029_995_664 < 100_022_493*10**12
    assert 100_022_490*10**12 < 2*R_UNIT*301_029_995_663
    assert (2*R_UNIT+1)*301_029_995_664 < 100_022_491*10**12
    # A separate unsigned base-2^32 square for the deterministic replay.
    replay_digits = (2*R+32)//32
    assert replay_digits == (2*R_UNIT+32)//32
    replay_size = 20 << 20
    replay_fields = (3_837_788_161, 3_628_072_961, 3_313_500_161)
    assert 2*replay_digits-1 <= replay_size and set(replay_fields).isdisjoint(FIELDS)
    assert 2*replay_digits*(2**32-1)**2 < prod(replay_fields)
    for p in replay_fields:
        assert (p-1) % replay_size == 0 and all(p % j for j in range(3, isqrt(p)+1, 2))
        roots = (pow(g, (p-1)//replay_size, p) for g in range(2, 100))
        assert any(pow(w, replay_size//2, p) != 1 and pow(w, replay_size//5, p) != 1
                   for w in roots)
    assert 2*360 < R_UNIT and 6*ten.P < 2**360
    assert M >= 12+9-1+3 and B == 2**40
    assert 6*(2*9*3*B**2+19*3*B+17*2**15*B)+16*9*2*B**2+2*B < 2**90
    assert 6*(2*9*3*B**2+4*3*B)+9*2*B**2+2*B < 2**90
    checked = 0
    for block, halo in enumerate((13, 5, 5, 13)):
        for a in (0, 1, M//W-1):
            for b in (*range(halo+1), W-1):
                for d in range(halo+1):
                    j = a*W+b-d
                    row = a-(b < d)
                    if row < 0:
                        assert j < 0
                    else:
                        site = (row+block*(M//W))*W+(b-d) % W
                        assert site == block*M+j and block*M <= site < (block+1)*M
                    checked += 1
    for r, n in ((R, N), (R_UNIT, N_UNIT)):
        print("aligned r, m, n, steps, 32-bit replay inputs, halo checks",
              r, M, n, 2*r-1, replay_digits, checked)


def jitter():
    n = N-1
    assert n % GROUP == 0 and B//(64*S*16) == 64
    first = 16*13*log_lower(F(2))-8191*F(n, GROUP*S)
    second = 552*log_lower(F(552, 256))-552+256
    bias = F(65, 2048)
    variance = n*(F(1, 8)+bias**2)
    bound = 2*(1+bias**2)

    def bernstein(t):
        return t*t/(2*(variance+bound*t/3))

    deviation = 16_456
    third = bernstein(deviation)
    assert bernstein(deviation-1) < 128 <= min(first, second, third)
    drift = n*(F(2, B)+F(1, B**2))+2*F(129, B)*(1+F(1, B))+F(129, B)**2
    assert drift < 1
    limit = ceil(n*bias**2+deviation+2*552+2)
    p, q, r = sorted(FIELDS)
    assert limit == 25_930 and (limit+2)*B**2 < p*q*(r//2) < Q//2 < 2**95
    term = exponential = F(1)
    for j in range(1, 191):
        term *= F(128, j)
        exponential += term
    print("jitter exponents", *(f"{float(h):.8f}" for h in (first, second, third)))
    for steps, size, changed in ((STEPS, N, 0), (STEPS_UNIT, N_UNIT, 1)):
        risk = 2*CAP*steps*(2*(2*size-1)+2)/exponential
        assert risk < RISK
        print("steps, normalized ceiling, queue risk", steps, limit+2*changed, f"{float(risk):.10g}")


def trace(prime, r):
    """Six 64-bit words stripped from numerator and denominator."""
    plus, minus = pow(2, 79, prime), pow(2, -79, prime)
    for i in range(20, -1, -1):
        plus = plus*plus % prime
        minus = minus*minus % prime
        if (r-384) >> i & 1:
            plus = 2*plus % prime
        if (r+384) >> i & 1:
            minus = (minus+(minus & 1)*prime)//2
    return (plus+minus) % prime


def sieve():
    ten.stride_bounds()
    ten.interval_bounds()
    mask = (1 << 21)-1
    for r in (OLD, R, R_UNIT):
        assert all((r+d) >> 21 == 79 for d in (-2048, -384, 384, 2048))
        print("sieve r, suffix popcounts", r, *(((r+d) & mask).bit_count() for d in (-384, 384)))
    primes = [5, 7, 11, 13]
    for stop in (2**43, 2**64, 2**65, 2**67, 1448*2**57):
        primes.extend(early.direct.public_primes(stop, 4))
    for r in (R, R_UNIT):
        strikes(r, primes)


def strikes(r, primes):
    unique = exceptional = 0
    for prime in primes:
        l = pow(2, r, prime)
        inv = pow(2, -384, prime)
        offset = -(l+pow(l, -1, prime)+3)*pow(6, -1, prime) % prime
        for target in (0, ten.S-1):
            origin = ten.H+(offset-target-ten.H) % prime
            assert ten.H <= origin < ten.H+ten.ORIGINS
            numerator = -(trace(prime, r)+(3+6*origin)*inv)*pow(6, -1, prime) % prime
            rank = numerator*pow(inv, -1, prime) % prime
            assert rank == target % prime
            assert (l*l+(3+6*(origin+target))*l+1) % prime == 0
            unique += 1
        if prime > ten.S:
            for delta in (0, 1):
                origin = ten.H+(offset-ten.H) % prime+delta
                assert prime <= ten.M and prime*inv % prime == 0
                numerator = -(trace(prime, r)+(3+6*origin)*inv)*pow(6, -1, prime) % prime
                assert (numerator == 0) == (delta == 0)
                assert ((l*l+(3+6*(origin+prime*(ten.S-1)))*l+1) % prime == 0) == (delta == 0)
                exceptional += 1
    shortage = (ten.FINAL_SIGMA/4/(ten.LOW-D(CAP)/ten.S))**2
    assert shortage < D(".00006989")
    print("unique endpoints, exceptional strides, shortage bound", unique, exceptional, shortage)


def unit_fold(raw, m, u, factor, theta):
    """D=1 reference using the full array of diagonals and the full outgoing K."""
    n = 2*m
    assert m >= 23 and len(raw) == 4*m-1 and len(theta) == n
    assert 0 < u < 2**360 and u % 6 == 3 and factor in (1, 3, 6)
    assert max(map(abs, raw))*2 < Q
    padded = raw+[0]
    c0, c1, c2, c3 = (shorten(padded, m, block, 0) for block in range(4))
    y = [0]*(n+10)
    taps = limbs(u, 9)
    for offset, a, b, outer in ((0, c1, c3, c0), (m, c2, c0, c3)):
        add(y, offset, a, factor)
        add(y, offset, b, -factor)
        add(y, offset, convolve(taps, outer), -factor)

    def diagonals():
        assert max(map(abs, y)) < 2**90
        row = [0]*(n+12)
        for i, digit in enumerate(y):
            high, rest = divmod(digit+H*(B+1), B**2)
            row[i] += rest % B-H
            row[i+1] += rest//B-H
            row[i+2] += high
        return row

    before = diagonals()
    k = before[n:]
    k[0] += (before[n-1]+H)//B
    assert max(map(abs, k)) <= B+1025
    add(y, 0, k, -1)
    add(y, m, convolve(taps, k), -1)
    after = diagonals()
    assert before[n-1:] == after[n-1:]
    signed, result, _ = recode(after[:n], 0, list(theta[:-1])+[H])
    assert result[-1] == 0 and value(signed) == value(result)
    assert value(y) == value(result)+value(k)*B**n
    length = B**m
    modulus = length**2+u*length+1
    assert (length*value(result)-factor*value(raw)) % modulus == 0
    return result[:-1]


def unit_controls():
    rng = Random(R_UNIT)
    steps = hits = forced = 0
    for m in (23, 64):
        length = B**m
        theta = table(rng, m)
        for u in (3, 3+6*ten.H, 3+6*(ten.H+ten.ORIGINS-1)):
            modulus = length**2+u*length+1
            for base in (3, 6):
                # Give the last diagonal a value that would emit a nonzero
                # top under the random threshold and zero under the forced one.
                initial = [rng.randrange(-H, H) for _ in theta]
                initial[-1] = H-1 if theta[-1] > H else -H
                _, control, _ = recode(initial, 0, theta)
                _, start, _ = recode(initial, 0, theta[:-1]+[H])
                assert control[-1] and not start[-1] and value(control) == value(start)
                assert (value(control[:-1])-value(start)) % modulus
                forced += 1
                row = start[:-1]
                x = value(row)*pow(length, -1, modulus) % modulus
                for factor in (base, 1, base):
                    row = unit_fold(convolve(row, row), m, u, factor, theta)
                    x = factor*x*x % modulus
                    assert (value(row)-x*length) % modulus == 0
                    steps += 1

        # At u=3, (L+1)^2 = -L mod P. A square root of -1 stored
        # in the L scale is (L+1)*sqrt(L), giving two genuine terminals.
        row = limbs((length+1)*isqrt(length), 2*m)
        for sign in (-1, 1):
            row = unit_fold(convolve(row, row), m, 3, 1, theta)
            target = [0]*(2*m)
            target[m] = sign
            assert row == target
            hits += 1
    print("unit-scale dense steps, true terminals, nonzero top controls", steps, hits, forced)


class Calendar:
    """The paired ten-limb calendar, repriced for the aligned exponent."""

    def __init__(self, r=R):
        assert early.CAP == CAP
        stages = early.releases(early.PLANS[0], 8, early.direct.LAST)
        assert len(stages) == 2219 and stages[-1].cutoff == 1448*2**57
        times, ratios = early.ten_schedule(stages)
        self.schedule = [t+early.TICKS+2*early.PAUSE for t in times], ratios
        self.steps = 2*r-1
        self.reserve = 75*early.DAY+self.steps*REPLAY+2*early.TICKS
        self.p = early.direct.GAMMA_EXP*stages[-1].log_b/((2*r+1)*early.direct.LN2)
        self.debit = D(RISK.numerator)/RISK.denominator

    def score(self, day, ticks, relative=D(1)):
        end = day*early.DAY-self.reserve
        slots = early.launches(self.schedule, end, self.steps*ticks+2*early.TICKS, CAP)
        return early.ten_score(slots, self.p*relative)-self.debit, slots[0]

    def days(self, ticks, relative=D(1)):
        lo = (self.schedule[0][0]+self.reserve)//early.DAY
        end = self.schedule[0][-1]+self.reserve+CAP*(self.steps*ticks+2*early.TICKS)
        hi = (end+early.DAY-1)//early.DAY
        if self.score(hi, ticks, relative)[0] < early.GOAL:
            raise ValueError("attempt cap insufficient at this yield")
        while hi-lo > 1:
            mid = (lo+hi)//2
            if self.score(mid, ticks, relative)[0] >= early.GOAL:
                hi = mid
            else:
                lo = mid
        good, count = self.score(hi, ticks, relative)
        assert good >= early.GOAL > self.score(lo, ticks, relative)[0]
        return hi, count

    def threshold(self, day, relative=D(1)):
        lo, hi = 1, 15*early.MS
        while hi-lo > 1:
            mid = (lo+hi)//2
            if self.score(day, mid, relative)[0] >= early.GOAL:
                lo = mid
            else:
                hi = mid
        good, count = self.score(day, lo, relative)
        assert good >= early.GOAL > self.score(day, hi, relative)[0]
        return lo, count


def prices(r=R):
    calendar = Calendar(r)
    print("aligned final-list probability, reserve days", calendar.p, calendar.reserve/early.DAY)
    for relative in (D(1), D(".95")):
        price, count = calendar.threshold(early.QUARTIC, relative)
        print("relative yield, passing ticks, attempts, adjacent scores", relative, price, count,
              *(f"{calendar.score(early.QUARTIC, t, relative)[0]:.15f}" for t in (price, price+1)))
    for price in (65_969_052, 60_000_000, 50_000_000):
        days, count = calendar.days(price)
        print("ticks, days, years, launches", price, days, f"{days/365.25:.4f}", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for the replay")
    geometry()
    jitter()
    sieve()
    unit_controls()
    prices()
    prices(R_UNIT)
