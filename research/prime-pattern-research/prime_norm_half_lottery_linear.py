"""Single-height sampling with a scalar phase and core-preserving inert guards."""

from collections import Counter
from fractions import Fraction as F
from math import floor, isqrt
from unittest.mock import patch

import numpy as np

from prime_norm_half_jump import positive
from prime_norm_half_lottery_cut import coefficient
from prime_norm_prefix import H, K_BITS, L, LOSS
from prime_norm_public_sieve import prime
from prime_norm_section_shift import log_bounds
from structure import primes_through
from theta_decode import MODULI, Field, decode, moments


SLOTS = 1 << 23
PERIOD = (1 << 31)-1
SMALL = [p for p in primes_through(2**16) if p > 3 and p % 3 == 2]
LO, HI = log_bounds(F(2))


def physical():
    # ln(9*2^(H-37)) and ln(10^99999999), with only small rational arguments.
    assert (H-34)*LO+log_bounds(F(9, 8))[0] > 99_999_999*(3*HI+log_bounds(F(5, 4))[1])
    assert 9*2**19+2 < 2**23  # In units X/2^56.
    assert F(4, 2**56) < F(96, 2**60)
    assert prime(PERIOD)
    assert pow(2, H-60, 5)*96 % 5 == 1
    assert pow(2, H-59, 5)*96 % 5 == 2
    assert all(pow(-3, (p-1)//2, p) == p-1 for p in SMALL)
    # Use the previously enclosed wheel product and the two endpoint errors.
    u = L/(F(".03240017180909")*(H-33)*HI)-F(1, 2**180)
    v = L/(F(".03240017066179")*(H-34)*LO)+F(1, 2**180)
    pair = v*v+F(1, 2**180)
    extra = v*(H-34)/(H-290)/2**25+F(L, 2**127)
    assert 4*u > 1 and extra < F("8.4e-9")
    for z in range(20):
        assert 3*z-z*(z-1) <= 4*int(1 <= z <= 3)
    slope = F(1, PERIOD)+F(1, 2**400)
    score = 3*u-(4-F(1, L))*pair-4*extra-LOSS-slope
    print("single, pair, extra, floor", *(float(x) for x in (u, v, pair, extra, score)))
    assert score > F(".52523")
    # Explicit progression bound (mod 12) on both endpoints.
    error = F(25)*HI/24+F(1, 12)+6/(20*LO)+(F(1, 6)+3/(20*LO))*F("2.5")
    assert error < F("2.3")
    supply = (2**25-2**20)/(4*25*HI)-F("2.3")*(5793+1024)
    print("certified large primes, small guards", floor(supply), len(SMALL))
    early = (2**22-2**20)/(2*22*HI)-F("2.3")*(2048+1024)
    late = (2**24-2**22)/(2*24*HI)-F("2.3")*(4096+2048)
    print("lower counts at 22 and 24 bits", floor(early), floor(late))
    assert early > 80_000
    return floor(supply), floor(late)


def covers(bits, center):
    """Zero the shifted classes, then check their union on the absolute differences."""
    span = 9*2**(bits-37)//96+1
    assert span < 2**20
    left = np.ones(2*span+1, dtype=np.bool_)
    clean = left.copy()
    for p in SMALL:
        first = (span+center) % p
        left[first::p] = False
        # Only a first power outside the square class gives an exact guard.
        hits = clean[first::p]
        excluded = ((span+center-first)//p) % p
        saved = hits[excluded::p].copy()
        hits[:] = False
        hits[excluded::p] = saved
    # Independent factor check on positive magnitudes, using valuation counters.
    maximum = span+center
    any_divisor = np.zeros(maximum+1, dtype=np.uint16)
    first_power = any_divisor.copy()
    for p in SMALL:
        any_divisor[p::p] += 1
        first_power[p::p] += 1
        first_power[p*p::p*p] -= 1
    any_divisor[0] = 1
    for flags, factors in ((left, any_divisor), (clean, first_power)):
        split = span+center
        assert np.array_equal(flags[split:], factors[:span-center+1] == 0)
        assert np.array_equal(flags[:split], factors[:0:-1] == 0)
        assert flags[span]
        flags[span] = False
    remain = int(left.sum())
    repeated = int(clean.sum())
    assert clean[span+center] and not left[span+center]
    paired = int(np.count_nonzero(left[span+1:] & left[span-1::-1]))
    low = sum(p.bit_length()-1 for p in SMALL)+20*repeated
    print("bits, span, mask guards, paired, exact guards, repeat bits lower",
          bits, span, remain, paired, repeated, low)
    return remain, paired, repeated, low


def calendar(ell):
    k = H//2
    depth = k-ell
    assert 3*depth-H-24 > 60
    b, z = H-depth-34, depth-2
    squares, linear = 2*b+z, 3*b+z
    packed = (2*K_BITS-32)//8
    assert packed*8 == 2*K_BITS-32
    base = (365-75)*86400-10800-2*squares*F(".0066899224")
    for visits in (SLOTS, 93*SLOTS):
        cost = F(SLOTS+93+visits, 1000)
        slow = base-80-cost-2*linear*F(".001")
        fast = base-16-cost
        print("depth, bytes, squares, linear, visits, seconds",
              depth, packed, squares, linear, visits, floor(slow), floor(fast))


def guards():
    supply, late = physical()
    masked, paired, _, low = covers(60, 2)
    _, _, fewer, _ = covers(59, 1)
    assert max(masked-paired, paired) < supply
    assert 80_000 < fewer < 80_000+late
    assert 3*(H//2-48_000_000-low) < H
    high = sum(p.bit_length() for p in SMALL)+22*80_000+24*(fewer-80_000)
    shorter = 48_574_163+high+458
    shorter -= 1-shorter % 2
    print("repeat bits upper, ell upper", high, shorter)
    calendar(48_574_621)
    calendar(shorter)


def physical_support(field, word):
    positions = decode(field, 2, word)
    if positions and all(0 <= i < SLOTS for i in positions):
        return positions
    return None


def fields():
    field = Field(31)
    assert field.order == PERIOD and field.power(2, PERIOD) == 1
    inside = ((0,), (SLOTS-1,), (47, 178481), (0, SLOTS//2, SLOTS-1))
    for indices in inside:
        word = moments(field, 2, indices, 3)
        assert physical_support(field, word) == indices
    for indices in ((), (SLOTS,), (0, SLOTS)):
        word = moments(field, 2, indices, 3)
        assert decode(field, 2, word) == indices
        assert physical_support(field, word) is None
    print("physical decoder cases", len(inside)+3)


def signed(limit):
    root = isqrt(limit)+2
    left = [(u*(3*u-1)//2, 6*u-1) for u in range(-root, root+1)]
    right = [(8*t*t+3*t, 16*t+3) for t in range(-root, root+1)]
    return [[(a, x) for a, x in side if a <= limit] for side in (left, right)]


def panels():
    for size in (128, 256, 512):
        for p in (5, 17, 29, 41):
            first = (-size-31*pow(96, -1, p)) % p
            for origin in range(first, size-3*p, p):
                yield size, p, origin, p, 1
    yield 128, 5, 36, 30, 1
    yield 128, 5, 167, 5, -1


def evaluate(field, sides, size, origin, step, scale, p, remove, wrap=False):
    low = step & -step
    c = pow(step//low, -1, size)
    target = size-1-3*low
    result = []
    for j, side in enumerate(sides):
        terms = []
        for a, x in side:
            if j == remove and x % p == 0:
                continue
            degree = a-origin if not j else a
            value = degree % size if wrap else degree
            terms.append((c*degree+(target if not j else 0), field.power(2, scale*value)))
        result.append(terms)
    return coefficient(field, *result, size, target)


def grids():
    stats = Counter()
    field = Field(5)
    direct = positive(96*1024+31)
    for size, p, origin, step, sign in panels():
        assert (96*(origin+sign*size)+31) % p == 0
        forbidden = int(pow(96*origin+31, (p-1)//2, p) == p-1)  # 1 means y.
        last = origin+3*step
        sides = signed(last)
        protected = [[(a, x) for a, x in side if j != forbidden or x % p]
                     for j, side in enumerate(sides)]
        core = [origin+i*step for i in range(4)]
        counts = Counter(a+b for a, _ in sides[0] for b, _ in sides[1])
        safe = Counter(a+b for a, _ in protected[0] for b, _ in protected[1])
        for e in core:
            assert safe[e] == counts[e] == direct[96*e+31]
            alias = e+sign*size
            assert not safe[alias]
            stats["core labels"] += 1
            if counts[alias]:
                assert (96*alias+31) % (p*p) == 0
                stats["upper aliases" if sign > 0 else "lower aliases"] += counts[alias]
        stats["panels"] += 1
        stats["right deleted" if forbidden else "left deleted"] += 1
        if sign < 0:
            continue  # The opposite spill has no guard in this panel.
        assert last < size and max(counts) < origin+2*size
        expected = moments(field, 2, [j for j, e in enumerate(core) if counts[e] % 2], 3)
        for odd, word in zip((1, 3, 5), expected):
            scale = odd*pow(step, -1, field.order)
            args = field, sides, size, origin, step, scale, p
            assert evaluate(*args, forbidden) == word
            stats["moment checks"] += 1
            stats["wrong errors"] += evaluate(*args, 1-forbidden) != word
            stats["drop errors"] += evaluate(*args, -1) != word
            stats["wrap errors"] += evaluate(*args, forbidden, wrap=True) != word
    print("signed controls", dict(stats))
    assert all(stats[key] for key in ("left deleted", "right deleted", "upper aliases",
                                      "lower aliases", "wrong errors", "drop errors", "wrap errors")), stats


def pure():
    field = Field(5)
    direct = positive(96*2048+31)
    stats = Counter()
    for size, p in ((512, 5), (2048, 5), (2048, 17)):
        step = p*p
        inv = pow(96, -1, step)
        bad = (-size-31*inv) % step
        assert (96*(bad+size)+31) % step == 0
        origins = [e for e in range(size-3*step) if (96*(e+size)+31) % step in range(p, step, p)]
        for origin in origins[:4]:
            sides = signed(origin+3*step)
            counts = Counter(a+b for a, _ in sides[0] for b, _ in sides[1])
            indices = []
            for i in range(4):
                e = origin+i*step
                assert counts[e] == direct[96*e+31] and not counts[e+size]
                if counts[e] % 2:
                    indices.append(i)
                stats["labels"] += 1
            for odd, word in zip((1, 3, 5), moments(field, 2, indices, 3)):
                scale = odd*pow(step, -1, field.order)
                assert evaluate(field, sides, size, origin, step, scale, p, -1) == word
                stats["moments"] += 1
    print("pure controls", dict(stats))


if __name__ == "__main__":
    guards()
    with patch.dict(MODULI, {31: 0x9, 5: 0x5}):
        fields()
        grids()
        pure()
