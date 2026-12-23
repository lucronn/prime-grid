"""Deterministic true-hit and simultaneous randomized lookup bounds."""

from ctypes import POINTER, c_uint32
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import product
from math import ceil, isqrt
from random import Random
from tempfile import TemporaryDirectory

from flint import fmpz

import gfn_bounded_join as bounded
from gfn_bases import FLOOR, L, YEAR
from gfn_clipped import AXES, LIVE, axes
from gfn_joint_quota import BAND, Terms
from gfn_rectangle import quota
from structure import primes_through, progression_primes


FIELD = (1 << 31)-1
SCALE = 1 << 80
PAIRS = 3700*2926
BANDS = range(73, 83)
SEED = 20261221463+1000000


def interval_bounds(primes, maximum):
    """Outward fixed-point bounds on surviving density for lengths >= 2^t."""
    low = [SCALE-(SCALE >> i) for i in range(maximum+1)]
    high = [SCALE+(SCALE >> i) for i in range(maximum+1)]
    for p in primes:
        for t in range(maximum, -1, -1):
            v = t-p.bit_length()
            upper = high[v] if v >= 0 else SCALE << (-v)
            lower = low[v] if v >= 0 else 0
            low[t] = max(0, low[t]-(upper+p-1)//p)
            high[t] -= lower//p
            assert 0 <= low[t] <= high[t]
    return low, high


def interval_checks():
    rng = Random(SEED)
    tests = 0
    for primes in ([3], [3, 5, 7], primes_through(43)[1:], primes_through(211)[1:]):
        low, high = interval_bounds(primes, 14)
        for t in range(15):
            for _ in range(8):
                # Scale by 11 to exercise nonintegral endpoints and lengths.
                start = rng.randrange(-20000, 20000)
                length = rng.randrange(11 << t, 22 << t)
                first = (start+10)//11
                stop = (start+length+10)//11
                kept = bytearray([1])*(stop-first)
                for p in primes:
                    j = (rng.randrange(p)-first) % p
                    if j < len(kept):
                        kept[j::p] = bytes(1+(len(kept)-1-j)//p)
                assert low[t]*length <= 11*sum(kept)*SCALE <= high[t]*length
                tests += 1
    print("Interval controls", tests)


def tiny():
    # Exhaust the coefficient projection and subsequent key map independently.
    p = 3
    tests = 0
    for dimension in (2, 3):
        points = list(product(range(p), repeat=dimension))
        maps = list(product(range(p), repeat=dimension+1))
        rows = [[(v[0]+sum(a*b for a, b in zip(v[1:], point, strict=True))) % p
                 for v in maps] for point in points]
        for i, row in enumerate(rows):
            for other in rows[:i]:
                counts = [0]*(p*p)
                for a, b in zip(row, other, strict=True):
                    counts[a*p+b] += 1
                assert len(set(counts)) == 1
                tests += 1
    print("Pairwise uniform tiny projections", tests)


def checked_ceil_sqrt(x):
    # Round the square root of a nonnegative rational up to 10^-9.
    den = 10**9
    root = isqrt(ceil(x*den*den))
    if F(root*root, den*den) < x:
        root += 1
    return F(root, den)


def false_bound(width, minimum, multiplier):
    buckets = 1 << width
    u, r = divmod(FIELD, buckets)
    chance = F(r*(u+1)**2+(buckets-r)*u*u, FIELD**2)
    mean = PAIRS*chance
    # Variance of a single count <= PAIRS times its mean.
    return mean+checked_ceil_sqrt(multiplier*PAIRS*mean/minimum)


def proof():
    assert fmpz(FIELD).is_prime() and 1 << 59 < FIELD**2
    assert 3*(FIELD-1)*((1 << 29)-1)+FIELD-1 < 1 << 62
    assert 2*(FIELD-1)**2+FIELD-1 < 1 << 63
    left, right = axes()
    assert max(left)*max(right) < 1 << 32
    small = primes_through(8192)[1:]
    low, high = interval_bounds(small, 58)
    eligible = progression_primes(2*L, 1 << 41)
    assert len(eligible) == 19125 and min(eligible) > max(small)
    bounds = {400: {}, 2_000_000_000: {}}
    for b in BANDS:
        t = b-24
        count = 1 << t
        minimum = (count*low[t]+SCALE-1)//SCALE
        assert minimum*1000 > count*121
        prime_hits = PAIRS*((80*L)//(b-1))
        coarse = masked = 0
        for p in eligible:
            if p*p >= 1 << b:
                break
            coarse += (count+p-1)//p
            v = (count//p).bit_length()-1
            assert v >= 0 and (1 << v)*p <= count
            masked += count*high[v]//(p*SCALE)
        assert masked <= coarse
        true = F(prime_hits+PAIRS*masked, minimum)
        loose = F(prime_hits+PAIRS*coarse, minimum)
        row = [loose, true]
        for multiplier, costs in bounds.items():
            false = false_bound(30, minimum, multiplier)
            visits = true+false_bound(10, minimum, multiplier)
            costs[b] = 23*(true+false)
            assert costs[b] < 100
            row.extend([false, visits, costs[b]])
        print("Band", b, minimum, coarse, masked, *(round(float(x), 8) for x in row))
    with localcontext() as ctx:
        ctx.prec = 55
        jobs, previous, score = quota(78, Terms(), LIVE)
        debit = Decimal("1e-8")
        assert previous-debit < FLOOR <= score-debit
        print("Extra debit, quota, adjusted scores", debit, jobs, round(previous-debit, 13),
              round(score-debit, 13))
    for multiplier, costs in bounds.items():
        print("Tail probability", 20/multiplier)
        price(costs)


def price(costs):
    # Marginal screen charge for confirmations under the 80% scalable assumption.
    unit = F(str(BAND))/(1 << 38)
    increase = sum(4*unit*AXES*(1 << (b-24))*F(4, 5)*costs[b]/bounded.BASE
                   for b in range(73, 79))/YEAR
    remaining = F("128882.35")*F(".95")-F("121669.84")-increase
    extra_units = remaining*YEAR/(AXES*((1 << 55)-512))
    print("Added years, slack years, extra ns per raw axis-position",
          float(increase), float(remaining), float(extra_units*10**9))


def tag_function(k, params):
    a = [sum(x*y for x, y in zip(params[j:j+3], (1, k % FIELD, k//FIELD), strict=True)) % FIELD
         for j in range(0, 12, 3)]

    def tag(z):
        x = z & ((1 << 29)-1)
        y = (z >> 29) & ((1 << 29)-1)
        return (a[0]*x+a[1]*y+a[2]*(z >> 58)+a[3]) % FIELD

    return tag


def main():
    tiny()
    interval_checks()
    proof()
    rng = Random(SEED)
    params = (c_uint32*12)(*(rng.randrange(FIELD) for _ in range(12)))
    left, right = axes()
    program = bounded.schedule(left, right)
    with TemporaryDirectory() as folder:
        lib = bounded.build(folder)
        lib.indexed_join.argtypes = [*lib.bounded.argtypes, POINTER(c_uint32)]
        lib.indexed_join.restype = c_uint32
        lib.indexed_controls.argtypes = [*lib.controls.argtypes, POINTER(c_uint32)]
        lib.indexed_controls.restype = None
        ks = [bounded.prime(b) for b in (73, 76, 77, 78, 82)]+[bounded.prime(77, True)]
        for k in ks:
            bounded.check(lib, k, program, left, right, params=params, tag=tag_function(k, params))
        bounded.controls(lib, ks[2], params)
        # Force all keys into one bucket with a degenerate affine function.
        bounded.controls(lib, ks[2], (c_uint32*12)())


if __name__ == "__main__":
    main()
