"""Adversarial signed exit coefficients and a small same-draw equivalence oracle."""

from itertools import product
from random import Random

from gfn_grid_t4 import CASES
from gfn_pair_boundary import COFACTORS as PARTS, PRODUCT, SCALE as REFRESH, SUBSET
from gfn_scale_projection import (COFACTORS, FIELDS, GUARD, N, Q, R, SCALE, SPLIT, TABLE,
                                  SignedCarry, center, dot, montgomery, nearest, shift,
                                  slope_word, value)
from gfn_scale_projection_kernel import DENOMINATOR
from gfn_scale_projection_ring import octet_plan

SIGNS = (-1, 0, 1)
UNSCALE = [pow(R*R, -1, q) for q in FIELDS]


def limit(c):
    return c+(c >> 19)+64002


def forced_predecessor(rng, recovery):
    words = []
    for q, weight in zip(FIELDS, recovery, strict=True):
        error = nearest(DENOMINATOR, q)*q-DENOMINATOR
        raw = [rng.randrange(1-q, q) for _ in range(256)]
        words.append(min((montgomery(x*weight, q) for x in raw), key=lambda t: error*t))
    while True:
        x = center(dot(words, COFACTORS), Q)
        if abs(x) < GUARD*Q:
            break
        words[words.index(max(words, key=abs))] = 0
    h = nearest(dot(words, COFACTORS), Q)
    assert abs(h) <= 7
    for w, m, q in zip(words, COFACTORS, FIELDS, strict=True):
        assert (x-w*m) % q == 0
    return x, [*words, -h]


def redraw(digit, draw, c):
    weights = [center(digit*pow(m, -1, q), q) for m, q in zip(PARTS, SUBSET, strict=True)]
    h = nearest(sum(weights), 1 << 30)
    assert dot(weights, PARTS)-h*PRODUCT == digit
    columns = [nearest(m*REFRESH, c) for m in (*PARTS, PRODUCT)]
    projection = dot([*weights, -h], columns)+draw*(REFRESH//TABLE)
    return projection//REFRESH


def challenge(c, a, recovery, rng):
    plan = SignedCarry(c, a)
    x, t = forced_predecessor(rng, recovery)
    weights = [nearest(DENOMINATOR, q) for q in FIELDS]
    top = dot(weights, t[:-1])
    assert (top+(1 << 59)) >> 60 == -t[-1]
    v = top+t[-1]*DENOMINATOR
    new = slope_word(v, nearest(a*Q << 76, DENOMINATOR*c*c))*SPLIT
    old = dot(t, [hi*SPLIT+lo for hi, lo in plan.slope])
    # Place the compact argument below one. The exact sum may exceed one.
    current = nearest(c*(SCALE-(SCALE >> 20)-new), a*SCALE)
    assert abs(current) < GUARD*Q
    words = []
    for q, w in zip(FIELDS, recovery, strict=True):
        raw = current*(N//8)*pow(R, -5, q) % q
        words.append(montgomery(raw*w, q))
    words.append(-nearest(dot(words, COFACTORS), Q))
    assert dot(words, (*COFACTORS, Q)) == current

    fraction = [hi*SPLIT+lo for hi, lo in plan.fraction]
    previous = dot(t, plan.whole)+dot(t, fraction)//SCALE
    result = []
    for slope in (old, new):
        z = dot(words, plan.whole)+(dot(words, fraction)+slope)//SCALE
        digit = a*current-c*z+previous
        for j, q in enumerate(FIELDS):
            encoded = montgomery(words[j]*plan.raw[j]+center(-c, q)*montgomery(center(z, q), q)
                                 +montgomery(center(previous, q), q), q)
            assert (encoded*R**2-digit) % q == 0
        result.append(digit)
    assert abs(result[0]) <= limit(c)
    assert (result[1]-result[0]) % c == 0
    for delta in (result[0], result[1]):
        assert abs(delta)*TABLE < c*(TABLE+4)+2*TABLE
    old_h, new_h = [redraw(digit, TABLE-1, c) for digit in result]
    assert -2 <= old_h <= 1
    print("a, old/new digit excess in draw units, redraw floors", a,
          *(round((digit-c)*TABLE/c, 8) for digit in result), old_h, new_h)
    return abs(result[1]) > limit(c), new_h > 1


def encode(digits):
    return [tuple(center(x*w, q) for q, w in zip(FIELDS, UNSCALE, strict=True)) for x in digits]


def check(reference, image, c):
    """Reference digits are trusted. Decode only the adjacent carry differences."""
    lookup = {tuple((c*k-j)*w % q for q, w in zip(FIELDS, UNSCALE, strict=True)): (k, j)
              for k, j in product(SIGNS, repeat=2)}
    assert len(lookup) == 9 and 2*c+2 < Q
    carries = []
    for d, row in zip(reference, image, strict=True):
        if any(abs(x) >= q for q, x in zip(FIELDS, row, strict=True)):
            return False
        delta = tuple((x-d*w) % q for q, x, w in zip(FIELDS, row, UNSCALE, strict=True))
        pair = lookup.get(delta)
        if pair is None:
            return False
        carries.append(pair)
    return shift([k for k, _ in carries]) == [j for _, j in carries]


def controls(c):
    tested = mutations = 0
    for n in (1, 2, 4):
        reference = [c//2 if i % 2 else -c//2 for i in range(n)]
        for k in product(SIGNS, repeat=n):
            other = [x+c*z-prev for x, z, prev in zip(reference, k, shift(k), strict=True)]
            assert value(reference, c) == value(other, c)
            assert check(reference, encode(other), c)
            tested += 1
            if k[-1]:
                wrong = other.copy()
                wrong[0] -= 2*k[-1]
                assert not check(reference, encode(wrong), c)
                mutations += 1
            wrong = other.copy()
            wrong[-1] += 1
            assert not check(reference, encode(wrong), c)
            broken = encode(other)
            row = list(broken[0])
            row[-1] += 1
            broken[0] = tuple(row)
            assert not check(reference, broken, c)
            row[-1] = FIELDS[-1]
            assert not check(reference, broken, c)
            mutations += 3
    wide = [2*c-1, -1]
    assert check([c-1, 0], encode(wide), c) and wide[0] > limit(c)
    print("Valid carry vectors, rejected mutations and overwide equivalent", tested, mutations, True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    rng = Random(20261221637)
    too_wide = bad_refresh = 0
    for shift_bits, d, _ in CASES.values():
        radix = (d << shift_bits)**4
        _, weights = octet_plan(d, shift_bits)
        print("Shift", shift_bits)
        for a in (1, 3):
            exceeded, overflow = challenge(radix, a, weights, rng)
            too_wide += exceeded
            bad_refresh += overflow
        controls(radix)
    print("Overwide and refresh overflow counts", too_wide, bad_refresh)
