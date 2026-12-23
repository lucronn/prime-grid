"""Fold the quotient parity of a generalized Fermat carry into its integer split."""

from dataclasses import dataclass
from fractions import Fraction as F
from random import Random

from gfn_dither import SCALE, SPLIT, UNIT, center, dot, nearest, projection
from gfn_dither_device import initializer
from gfn_five_sources import _replace
from gfn_pair_envelope import montgomery
from gfn_pair_kernel import KERNEL, PLAN
from gfn_skip_slope import (BASE, COFACTORS, D, FIELDS, GUARD, LIMITS, N, Q, R, RADICES,
                            SLACK, SMALL, TABLE)
import gfn_skip_slope_native as native


ROOT_D = BASE - 195401*(1 << 29)
WIDE = tuple(3*q//4 for q in FIELDS)
DAMAGED = (*WIDE, 8)
LONG = 1 << 63
HEADROOM = (1 << 45) + UNIT + sum(DAMAGED) + 1


@dataclass(frozen=True)
class Split:
    whole: tuple
    high: tuple
    low: tuple
    matrix: tuple

    def safe(self):
        return dot(DAMAGED, map(abs, self.high))+HEADROOM < LONG


def split(scaled, radix, parity=None):
    """Add the same integer shift to every modular row, without recentering."""
    old = tuple(nearest(x, radix) for x in scaled)
    whole = old
    if parity is not None:
        whole = tuple(2*nearest(x-parity*radix, 2*radix)+parity for x in scaled)
    high, low = zip(*(projection(x-w*radix, radix)
                      for x, w in zip(scaled, whole, strict=True)), strict=True)
    matrix = tuple(tuple(center(u, q)+(w-u) for u, w in zip(old, whole, strict=True))
                   for q in FIELDS)
    return Split(whole, high, low, matrix)


def choose(scaled, radix):
    even = split(scaled, radix, 0)
    if even.safe():
        return even
    odd = split(scaled, radix, 1)
    if not odd.safe():
        raise ArithmeticError("neither parity fits the high accumulator")
    return odd


def cross(row):
    return sum(row[i]*row[i+1] for i in range(0, len(row), 2))


def render(row):
    # The new high weights can equal +/-2^30, unlike the original projections.
    assert len(row) == 12 and max(map(abs, row)) <= UNIT
    assert abs(cross(row)) < LONG
    return initializer([initializer(row), f"{cross(row)}LL"])


def columns(radix, multiplier):
    scaled = tuple(multiplier*m for m in (*COFACTORS, Q))
    return split(scaled, radix), choose(scaled, radix)


def sources(data):
    """Return a new row source package, preserving the transform and slope constants."""
    plan = data[PLAN]
    matches = [c for c in RADICES.values() if render(columns(c, 1)[0].high) in plan]
    if len(matches) != 1:
        raise ValueError("unknown or ambiguous row plan")
    first, marker, second = plan.partition("template<>\nDITHER_STEP constexpr Plan parameters<3>()")
    if not marker:
        raise ValueError("missing multiplier-three specialization")
    parts = []
    for a, source in ((1, first), (3, second)):
        old, new = columns(matches[0], a)
        for before, after in zip((old.high, *old.matrix), (new.high, *new.matrix), strict=True):
            source = _replace(source, render(before), render(after))
        source = _replace(source, initializer([x & 1 for x in old.whole]),
                          initializer([x & 1 for x in new.whole]))
        parts.append(source)
    kernel = _replace(data[KERNEL], """    U bit = U(small);
    #pragma unroll
    for (int j=0; j<12; ++j) bit ^= U(x.t[j])&p.parity[j];""",
                      """    const U bit = U(small) ^ (x.diagonal & U(p.parity[0]));""")
    return {**data, PLAN: marker.join(parts), KERNEL: kernel}


def ranges():
    """Bound both parities, both predecessor denominators and damaged 32-bit inputs."""
    assert all(3*q//4 == (q+q//2)//2 for q in FIELDS)
    assert max(DAMAGED)+UNIT < R//2 and 6*UNIT**2 < LONG
    assert sum(DAMAGED)*SPLIT < LONG
    assert 5443*RADICES["large"]**2 < Q < 10543*SMALL**2
    # The opposite-parity high words differ by exactly UNIT, straddling zero.
    assert sum(DAMAGED)*UNIT//2+HEADROOM < LONG
    assert F(3*Q, SMALL**2*(SMALL-1)) < SLACK
    for denominator, caps in ((D, LIMITS), (ROOT_D, WIDE)):
        weights = tuple(nearest(denominator, q) for q in FIELDS)
        assert denominator % (1 << 29) == 0
        assert max(weights)+max(DAMAGED) < R//2 and 5*max(weights)**2 < LONG
        assert dot(WIDE[:10], weights[:10]) < LONG
        assert max(weights)*WIDE[-1] < LONG
        assert nearest(3*Q << 77, denominator*SMALL**2) < R
        error = sum(F(t*abs(center(denominator, q)), q*denominator)
                    for t, q in zip(caps, FIELDS, strict=True))
        # The root variant separately requires sum |t_j|/q_j < 7.14.
        top = dot(caps, weights)
        if denominator == ROOT_D:
            assert top >= LONG
            top = (F(714, 100)+error)*denominator
        assert top < LONG
        assert GUARD+error+F(top*abs(denominator-BASE), denominator*BASE) < 1
        assert (GUARD+error)*denominator+(1 << 28) < F(996, 1000)*denominator
        assert 996*denominator < 1000*BASE
        total = 3*10543*(error+F(1 << 28, denominator))+F(996*denominator, 1000 << 78)
        total += F(1, UNIT)+F(sum(caps)+8, 2*SCALE)+SLACK
        assert total < F(2, TABLE)
        print("Denominator, top/2^60, error", denominator, float(top/BASE), float(total))
    for q, t in zip(FIELDS, WIDE, strict=True):
        numerator = sum(DAMAGED)*(q//2+1)+(LONG//UNIT)
        z = (numerator+q*R//2)//R
        assert numerator < LONG and z < R//2
        assert t*(q//2)+z*(q//2+1) < R//2*q


def paired(words, row):
    value = -cross(words)-cross(row)
    for i in range(0, 12, 2):
        value += (words[i]+row[i+1])*(words[i+1]+row[i])
    assert -LONG <= value < LONG and value == dot(words, row)
    return value


def check_split(old, new, words, diagonal, prior, draw):
    low = paired(words, new.low)
    high = paired(words, new.high)+prior+(draw << 14)
    small = (high+(low >> 24)) >> 30
    reference = (dot(words, old.high)+prior+(draw << 14)+(low >> 24)) >> 30
    quotient = dot(words, old.whole)+reference
    assert dot(words, new.whole)+small == quotient
    assert (small ^ (diagonal & new.whole[0])) & 1 == quotient & 1
    for before, after in zip(old.matrix, new.matrix, strict=True):
        assert paired(words, after)+small == dot(words, before)+reference
    return quotient, small != reference, (small ^ reference) & 1


def recover(value, denominator, rng):
    """Sample the archived inverse or representatives satisfying both scaled caps."""
    words = []
    for q, m in zip(FIELDS, COFACTORS, strict=True):
        if denominator == D:
            raw = value*(N//8)*pow(R, -5, q) % q - rng.randrange(2)*q
            k = center(R**6*pow(m*(N//8), -1, q), q)
            t = montgomery(raw*k, q)
        else:
            t = center(value*pow(m, -1, q), q)
            other = t+q if t < 0 else t-q
            if abs(other) <= 3*q//4 and rng.randrange(2):
                t = other
        words.append(t)
    if sum(F(abs(t), q) for t, q in zip(words, FIELDS, strict=True)) >= F(714, 100):
        assert denominator == ROOT_D
        words = [center(t, q) for t, q in zip(words, FIELDS, strict=True)]
    caps = LIMITS if denominator == D else WIDE
    assert all(abs(t) <= cap for t, cap in zip(words, caps, strict=True))
    top = dot(words, [nearest(denominator, q) for q in FIELDS])
    estimate = top >> 60
    h = estimate+((estimate ^ value ^ sum(words)) & 1)
    assert abs(h) <= 8 and dot(words, COFACTORS)-h*Q == value
    packed = nearest(top-h*denominator, 1 << 29)
    assert -R//2 < packed < R//2
    return (*words, -h), packed


def controls():
    rng = Random(20261221903)
    count = damaged = odd_bit = missed_shift = missed_bit = 0
    limit = int(GUARD*Q)
    inputs = [0, -1, 1, -limit, 1-limit, limit-1, limit]
    inputs.extend(rng.randint(-limit, limit) for _ in range(64))
    for name, c in RADICES.items():
        for a in (1, 3):
            old, new = columns(c, a)
            scaled = tuple(a*m for m in (*COFACTORS, Q))
            alternate = split(scaled, c, 1)
            assert new.low == old.low == alternate.low and alternate.safe()
            assert all(w % 2 == 0 for w in new.whole)
            assert all(abs(e)+abs(o) == UNIT for e, o in zip(new.high, alternate.high, strict=True))
            fixed = [nearest(x*SCALE, c) for x in scaled]
            print("Point, multiplier, old bits, even peak, damaged high fraction", name, a,
                  sum(w & 1 for w in old.whole), max(map(abs, new.high)),
                  float(F(dot(DAMAGED, map(abs, new.high)), LONG)))
            for denominator in (D, ROOT_D):
                factor = nearest(a*Q << 77, denominator*c*c)
                samples = [recover(v, denominator, rng) for v in inputs]
                for i, (words, _) in enumerate(samples):
                    for sign in (-1, 1):
                        prior = (sign*samples[i-1][1]*factor) >> 18
                        draw = rng.choice((2, 65534, rng.randrange(2, TABLE, 4)))
                        z, mismatch, flipped = check_split(old, new, words, inputs[i]&1, prior, draw)
                        z_odd = check_split(old, alternate, words, inputs[i]&1, prior, draw)[0]
                        direct = (dot(words, fixed)+prior*SPLIT+draw*(SCALE//TABLE))//SCALE
                        assert z == z_odd == direct
                        odd_bit += inputs[i] & 1
                        exact = a*(inputs[i]*c+sign*inputs[i-1])*TABLE+draw*c*c
                        assert -2*c*c < exact-z*TABLE*c*c < (TABLE+2)*c*c
                        missed_shift += mismatch
                        missed_bit += flipped
                        count += 1
            for variant in (new, alternate):
                for pattern in (variant.high, *variant.matrix):
                    for sign, diagonal in ((-1, 0), (1, 0), (-1, 1), (1, 1)):
                        words = tuple(sign*t if w >= 0 else -sign*t
                                      for w, t in zip(pattern, DAMAGED, strict=True))
                        assert sum(words) % 2 == 0
                        words = (*words[:-1], 8-diagonal if words[-1] > 0 else diagonal-8)
                        check_split(old, variant, words, diagonal, sign*(1 << 45), 65535)
                        damaged += 1
    # A deliberately extreme row requires the odd fallback.
    synthetic = [SMALL-1]*12
    assert not split(synthetic, SMALL, 0).safe()
    assert choose(synthetic, SMALL).whole == (1,)*12
    assert missed_shift and missed_bit and odd_bit
    print("Exact quotients per parity, damaged, odd diagonals, missing matrix and parity detections",
          count, damaged, odd_bit, missed_shift, missed_bit)
    for point in ("one", "four"):
        data = native.sources("row_"+point)
        original = native.fingerprint(data)
        changed = sources(data)
        assert native.fingerprint(data) == original
        assert {k for k in data if data[k] != changed[k]} == {KERNEL, PLAN}
        assert "p.parity[j]" not in changed[KERNEL]
        print("Row source", point, native.fingerprint(changed))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic controls")
    ranges()
    controls()
