"""Dense two-square integer oracle for the parity carry at d = 22².

Write J for the negacyclic shift, U for all ones, r = n/8 and L = U²/2.
V = (3-J^r)U/2 is two on the first eighth and one elsewhere. With
A = C/22+1, the input is AV. The first raw square is A²F for F = V².
Since 484 A² = (C+22)², the carried digits are Y = (22+J)²F.
Their raw square is (22+J)^4 V^4, and the second carry multiplies by 1452.
"""

from collections import Counter
from fractions import Fraction
from math import comb
from random import Random

from gfn_discovery_direct_ramp import product, triangle
from gfn_discovery_parity_check import (
    BLOCK, GUARD, N, R, Plan, output_limit, recover, shift, square,
)
from gfn_dither_device import initializer


FOURTH = [comb(4, i)*22**(4-i) for i in range(5)]


def delayed_sum(coefficients, digits, stride, divisor):
    """Evaluate a short polynomial in J^stride with exact division."""
    out = []
    for i in range(len(digits)):
        total = sum(c*(digits[i-j*stride] if i >= j*stride else -digits[i-j*stride])
                    for j, c in enumerate(coefficients))
        assert total % divisor == 0
        out.append(total//divisor)
    return out


def short_replay(p: Plan, n, rng, words, stats):
    r = n//8
    ramp = [i+1-n//2 for i in range(n)]
    curved = [triangle(i, 1-n//2)-triangle(n-2-i, -n//2) for i in range(n)]
    assert curved == square(ramp)
    shape = [2]*r+[1]*(n-r)
    f = delayed_sum([9, -6, 1], ramp, r, 2)
    g = delayed_sum([81, -108, 54, -12, 1], curved, r, 4)
    assert f == square(shape) and g == square(f)
    amp = p.radix//22+1
    digits = [amp*x for x in shape]
    y = product([484, 44, 1], f)
    second = product(FOURTH, g)
    # A positive wrap in either sparse polynomial gives a different digit.
    assert y[0] != 484*f[0]+44*f[-1]+f[-2]
    assert second[0] != sum(a*g[-i] for i, a in enumerate(FOURTH))
    image = [[x*scale % q for x in digits] for q, _, _, scale in p.fields]
    for factor, raw, expected in ((1, [amp**2*x for x in f], y),
                                  (3, second, [1452*x for x in second])):
        assert raw == square(digits)
        bits = [0 if i & 1 else (digits[i//2] ^ digits[i//2+n//2]) & 1
                for i in range(n)]
        assert bits == [x & 1 for x in raw] and sum(bits) == r
        inverse = recover(raw, image, p.fields, words, rng, stats)
        rows = [p.transport(row, bit, stats) for row, bit in zip(inverse, bits, strict=True)]
        draws = [4, 65532]*(n//2)
        outputs = p.project(rows, raw, draws, factor, stats)
        low = f if factor == 1 else second
        m = [(row[0]-x)//p.s for row, x in zip(rows, low, strict=True)]
        h = ([a+b for a, b in zip(m, shift(f), strict=True)] if factor == 1
             else [3*a for a in m])
        assert h == [out[3] for out in outputs]
        digits, parity, image = p.emit(outputs, factor, stats)
        assert digits == expected and parity == [x & 1 for x in expected]
    assert not any(parity)


def controls(p: Plan):
    assert p.d == 484 and p.radix == 484*p.s
    words = {q: output_limit(q) for q, *_ in p.fields}
    assert all(limit < q for q, limit in words.items())
    stats, rng = Counter(), Random(20261221334)
    for n in (8, 16, 32, 64, 128):
        short_replay(p, n, rng, words, stats)
    print("Dense squares at n=8 through 128, inverse words", stats["inverse words"])

    # For t=i+1, F is 7t-10r, t-4r, 2t-6r on [1,r], (r,2r], (2r,n].
    # Both ends fall strictly outside the centered interval of the first CRT.
    c, q = p.radix, p.s*p.t
    amp = c//22+1
    r = N//8
    peak = 10*r
    def outside(threshold):
        bound = int(threshold*q/amp**2)
        assert 3*r < bound < peak-7
        return (peak-bound-1)//7, (peak-bound+1)//2

    negative, positive = outside(Fraction(1, 2))
    y = 529*peak
    second = N*y**2
    first_ratio = Fraction(peak*amp**2, q)
    second_ratio = Fraction(second, q)
    assert max(first_ratio, second_ratio) < GUARD
    assert N*(N-1)*(N-2) < 2**63
    assert 256*N*(N//2)**2 < 2**127 and 1452*second < 2**127

    # The five-field representative is F+mS in round one, Y²+mS in
    # round two. The signed predecessor gives integer carries m+JF and
    # 3m respectively. The residual and projection errors together must
    # stay below the nearest admissible draw, including negative wrap.
    assert second < p.s
    radius = sum(part*q_i//p.s for part, (q_i, *_) in zip(p.parts, p.fields[:5], strict=True))
    assert radius <= 65
    first_error = Fraction((484+44)*peak+radius, c)
    second_error = Fraction(3*(484*second+radius), c)
    # Each fixed-field Montgomery word is bounded by q_i. Use this looser
    # bound here instead of the tighter aggregate bound in field_bounds().
    mass = sum(p.fixed)
    projection = Fraction(mass, 2*BLOCK**2)+Fraction(13, 2*BLOCK)
    assert 65536*(projection+max(first_error, second_error)) < 4

    # The first lift differs from J(raw)/Q by at most radius*(C+1)/T.
    # Include the truncated high projection and reciprocal rounding. Beyond
    # ±.501 Q even rounding the approximate lift to nearest must be wrong.
    mu = Fraction(p.t, c)
    error = 1+Fraction(mass, 2*BLOCK)+Fraction(mass, 2*BLOCK**2)
    top = mu*sum(v*q_i//p.t for v, q_i in zip(p.cofactors, p.fixed, strict=True))+error
    drift = Fraction(radius*(c+1), p.t)+error/mu+top/(2*BLOCK**2)
    assert drift < Fraction(1, 1000)
    misses = outside(Fraction(501, 1000))
    assert min(misses) > 0
    print("First and second guard ratios", float(first_ratio), float(second_ratio))
    print("Raw square below -Q/2, above Q/2, odd positions per inverse",
          negative, positive, r)
    print("First lift deviation bound and guaranteed nearest misses", float(drift), sum(misses))


def constants(p: Plan, *, limits=None):
    """C++ arrays in the incoming plan's field order, with unshifted scales."""
    assert p.d == 484
    amp = p.radix//22+1
    primes, scales, gains, inputs, squares = [], [], [], [], []
    for q, denominator, target, scale in p.fields:
        gain = target*pow(denominator, -1, q) % q
        assert (gain*R-(N//8)*scale**2) % q == 0
        assert amp % q
        primes.append(q)
        scales.append(scale)
        gains.append(gain)
        inputs.append(initializer([2*amp*scale % q, amp*scale % q]))
        squares.append(amp**2*gain % q)
    bounds = map(output_limit, primes) if limits is None else (limits[q] for q in primes)
    return f"""
constexpr I prime[] = {initializer(primes)};
constexpr I limit[] = {initializer(bounds)};
constexpr I scale[] = {initializer(scales)};
constexpr I normalization[] = {initializer(gains)};
constexpr I initial[][2] = {initializer(inputs)};
constexpr I initial_square[] = {initializer(squares)};
constexpr I fourth[] = {initializer(FOURTH)};
"""
