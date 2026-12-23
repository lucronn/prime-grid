"""Integer and probability certificates for a single signed parity predecessor."""

from fractions import Fraction as F
from math import floor
from random import Random

from flint import ctx

from gfn_dither import SCALE, SPLIT, UNIT, center, dot, nearest
from gfn_midpoint_guard import EVENTS, ball, moments, positive_tail
from gfn_pair_envelope import montgomery
from gfn_skip_layers import (CASES, FIELDS, GUARD, LARGE, N, Q, R, SMALL, SPAN_RISK, TABLE,
                             exponential_lower)


BASE = 1 << 60
D = BASE-29684*R
COFACTORS = tuple(Q//q for q in FIELDS)
LIMITS = tuple((q*R+q*q)//(2*R) for q in FIELDS)
MASS = 7+sum(LIMITS)
WEIGHTS = tuple(nearest(D, q) for q in FIELDS)
RADICES = {"large": LARGE, "small": SMALL,
           **{point: (d << shift)**4 for point, (shift, d, _) in CASES.items()}}
SLACK = F(1, 10**10)


def reciprocal_error(denominator):
    total = sum(t*abs(center(denominator, q))*m
                for t, q, m in zip(LIMITS, FIELDS, COFACTORS, strict=True))
    return F(total, denominator*Q)


def bound(denominator, precision, ratio):
    e = reciprocal_error(denominator)+F(1 << 28, denominator)
    rounding = F(996*denominator, 1000 << (precision+1))
    return 3*ratio*e+rounding+F(1, UNIT)+F(MASS, 2*SCALE)+SLACK


def choose():
    windows = {0: None, 16384: None, 32768: None}
    for u in range(-32768, 32769):
        item = reciprocal_error(BASE+u*R), u
        for width, best in windows.items():
            if abs(u) <= width and (best is None or item < best):
                windows[width] = item
    ratio = F(Q, SMALL**2)
    for width, (e, u) in windows.items():
        denominator = BASE+u*R
        signed, unsigned = (bound(denominator, b, ratio) for b in (76, 77))
        print("Window, u, reciprocal error, 76/77-bit bounds", width, u,
              float(e), float(signed), float(unsigned))
        assert signed > F(2, TABLE)
        assert (unsigned < F(2, TABLE)) == (width == 32768)
    assert windows[16384][1] == -13335
    assert BASE+windows[32768][1]*R == D


def scale(radix, multiplier):
    return nearest(multiplier*Q << 77, D*radix**2)


def word_ranges():
    error = reciprocal_error(D)
    top = dot(WEIGHTS, LIMITS)
    bias = error+F(top*abs(D-BASE), D*BASE)
    assert top < 1 << 63 and GUARD+bias < 1
    assert top < 7*BASE
    # Once h is known, the rounded signed word is close to c D / (Q 2^29).
    packed = floor(((GUARD+error)*D+(1 << 28))/(1 << 29))
    assert packed < R//2 and (packed << 29)*1000 < 996*D
    factor = scale(SMALL, 3)
    assert 0 < scale(LARGE, 1) <= factor < R
    assert (R//2)*factor < 1 << 63
    assert F(3*Q, SMALL**2*(SMALL-1)) < SLACK
    assert N*F(2*SMALL+1, SMALL**2) < SLACK
    assert 5443*LARGE**2 < Q < 10543*SMALL**2
    assert bound(D, 77, 10543) < F(2, TABLE)
    print("Clean top, bias, packed, unsigned scale, full-strip error", top,
          float(bias), packed, factor, float(bound(D, 77, 10543)))

    # For arbitrary signed 32-bit inputs, recover() always gives this bound.
    damaged = tuple((q+q//2)//2 for q in FIELDS)
    assert dot(damaged[:10], WEIGHTS[:10]) < 1 << 63 <= dot(damaged, WEIGHTS)
    assert max(damaged)+max(WEIGHTS) < R//2
    assert 5*max(WEIGHTS)**2 < 1 << 63 and 6*max(damaged)**2 < 1 << 63
    # After wrapping top, floor(top/2^60) is in [-8,7] and |h| <= 8.
    mass = sum(damaged)+8
    low = mass*SPLIT
    high = mass*(UNIT//2+1)+((R//2*factor) >> 18)+UNIT+mass+1
    assert max(low, high) < 1 << 63
    adjustment = high//UNIT+1
    outputs = []
    for t, q in zip(damaged, FIELDS, strict=True):
        numerator = mass*(q//2)+adjustment
        z = (numerator+R//2*q)//R
        assert numerator < 1 << 63 and z < R//2
        emit = t*(q//2)+z*(q//2+1)
        assert emit < R//2*q
        outputs.append((z, (emit+R//2*q)//R))
    print("Damaged top, adjustment, z, output caps", dot(damaged, WEIGHTS), adjustment,
          *map(max, zip(*outputs, strict=True)))


def check_risks():
    assert EVENTS == 2*N*(N//2+683)
    with ctx.workprec(192):
        for bits in (13, 14):
            step = TABLE >> bits
            assert bound(D, 77, 10543) < F(step, 2*TABLE)
            assert all(0 < seed//step*step+step//2 < TABLE for seed in range(TABLE))
            count, fixed, mean, cap, v = moments(bits, False)
            for name, ratio in [("floor", F(5443))]+[
                    (name, F(Q, c*c)) for name, c in RADICES.items()]:
                threshold = GUARD*ratio-fixed-N*mean-SLACK
                assert threshold > 0
                _, risk = positive_tail(count, cap, v, threshold)
                assert risk < ball(SPAN_RISK)
                print("Bits, point, ratio, upper enclosure", bits, name, float(ratio),
                      risk.str(9))
                if name == "floor":
                    exponent = threshold**2/(2*count*v+2*cap*threshold/3)
                    lower = F(floor(10000*exponent), 10000)
                    direct = EVENTS/exponential_lower(lower, 150)
                    assert (direct < SPAN_RISK) == (bits == 14)
                    print("Bernstein exponent floor and risk", float(lower), float(direct))


def projections():
    rng = Random(20261221678)
    limit = int(GUARD*Q)
    inputs = [0, -limit, 1-limit, limit-1, limit]
    inputs.extend(rng.randint(-limit, limit) for _ in range(128))
    recovery = [center(R**6*pow(m*(N//8), -1, q), q)
                for m, q in zip(COFACTORS, FIELDS, strict=True)]
    inverse = [(N//8)*pow(R, -5, q) % q for q in FIELDS]
    checked = bad_parity = bad_word = bad_scale = bad_sign = 0
    for coefficient in inputs:
        for signs in (0, 2047, rng.getrandbits(11)):
            raw = [coefficient*w % q-((signs >> j)&1)*q
                   for j, (q, w) in enumerate(zip(FIELDS, inverse, strict=True))]
            words = [montgomery(x*w, q) for x, w, q in zip(raw, recovery, FIELDS, strict=True)]
            assert all(abs(x) <= t for x, t in zip(words, LIMITS, strict=True))
            top = dot(words, WEIGHTS)
            odd = (coefficient ^ sum(words)) & 1
            estimate = top >> 60
            h = estimate+((estimate ^ odd)&1)
            assert abs(h) <= 7 and dot(words, COFACTORS)-h*Q == coefficient
            wrong = estimate+((estimate ^ odd ^ 1)&1)
            bad_parity += dot(words, COFACTORS)-wrong*Q != coefficient
            bad_word += (dot(words, COFACTORS)+COFACTORS[0]-coefficient) % Q != 0
            packed = (top-h*D+(1 << 28)) >> 29
            assert -R//2 < packed < R//2
            for c in RADICES.values():
                for a in (1, 3):
                    factor = scale(c, a)
                    for sign in (-1, 1):
                        projected = (sign*packed*factor) >> 18
                        exact = sign*a*coefficient*UNIT
                        tolerance = 2*c*c*UNIT
                        assert abs(projected*c*c-exact)*TABLE < tolerance
                        bad_sign += abs(projected*c*c+exact)*TABLE >= tolerance
                        damaged = (sign*packed*factor) >> 17
                        bad_scale += abs(damaged*c*c-exact)*TABLE >= tolerance
                        checked += 1
    assert bad_parity == bad_word == 3*len(inputs)
    assert bad_sign == bad_scale == checked-48
    print("Projections, parity, word, sign and scale detections", checked,
          bad_parity, bad_word, bad_sign, bad_scale)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    choose()
    word_ranges()
    check_risks()
    projections()
