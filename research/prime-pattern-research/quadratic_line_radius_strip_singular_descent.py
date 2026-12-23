"""Adaptive signed localization by shrinking polynomial correlations."""

from collections import Counter
from math import isqrt
from random import Random

from primitive import multiply
from quadratic_line_radius_strip_primitive_orbits import tables
from quadratic_line_radius_strip_singular_section import polar, unit_power


def stretch(bits, stride, width):
    result = 0
    while bits:
        low = bits & -bits
        degree = (low.bit_length()-1)*stride
        if degree >= width:
            break
        result |= 1 << degree
        bits ^= low
    return result


def dot(a, b):
    return (a & b).bit_count() % 2


def normalized_child(ratio, t, precision):
    """U=R^2+Y^t U^2 by successive Frobenius dilations."""
    unit = 0
    power = 1
    while (power-1)*t <= precision:
        remaining = precision+1 - (power-1)*t
        unit ^= stretch(ratio, 2*power, remaining) << ((power-1)*t)
        power *= 2
    assert unit & 1
    return unit


def correlate(functional, branch, H):
    reversed_bits = int(f"{functional:0{H+1}b}"[::-1], 2)
    product = multiply(reversed_bits, branch) & ((1 << (H+1))-1)
    return sum(((product >> (H-2*i)) & 1) << i for i in range(H//2+1))


def locate(C, J, n, inspect=None):
    assert C & 1 and C.bit_length() <= J+1
    assert n >= 2 and n & (n-1) == 0
    assert n*(n-1)//2 <= J < n*(n+1)//2
    functional, ratio, inverse = C, 1, 1
    r = 1
    for level in range(n.bit_length()-1):
        D = 1 << level
        H, t = J//D, 2*D-r
        last = 2*D == n
        precision = H-t if last else max(H-t, H//2)
        unit = normalized_child(ratio, t, precision)
        high = (unit << t) & ((1 << (H+1))-1)
        choose_high = dot(functional, high)
        if inspect:
            inspect(D, r, functional, high, ratio, inverse, choose_high)
        if choose_high:
            r = 4*D-r
        if last:
            return r
        branch = high if choose_high else high ^ 1
        if D == 1:
            # Correlate the sparse first mask by shifts.
            merged = functional if not choose_high else 0
            for bit in range(H.bit_length()):
                merged ^= functional >> (1 << bit)
            functional = sum(((merged >> (2*j)) & 1) << j for j in range(H//2+1))
        else:
            functional = correlate(functional, branch, H)
        mask = (1 << (H//2+1))-1
        base = unit & mask if D == 1 else multiply(unit & mask, inverse & mask) & mask
        other = (inverse ^ (base << t)) & mask
        ratio, inverse = (other, base) if choose_high else (base, other)
        assert functional & 1


def direct_masks(n, J):
    # W_{i,j} = [q^(j-T_i)] H^(-1-8j), obtained in the original q variable.
    triangles = [i*(i+1)//2 for i in range(n)]
    series = sum(1 << i for i in triangles)
    current = unit_power(series, -1, J)
    factor = stretch(current, 8, J+1)
    mask = (1 << (J+1))-1
    weights = [0]*n
    for j in range(J+1):
        for i, T in enumerate(triangles):
            if T > j:
                break
            weights[i] |= ((current >> (j-T)) & 1) << j
        current = multiply(current, factor) & mask
    return weights


def signed_mask(weights, r, m):
    result = 0
    for i, bits in enumerate(weights):
        t = 2*i+1
        if (t-r) % m == 0 or (t+r) % m == 0:
            result ^= bits
    return result


def verify(n, J, C, weights, detailed):
    def check(D, r, functional, high, ratio, inverse, chosen):
        parent = signed_mask(weights, r, 4*D)
        child = signed_mask(weights, 4*D-r, 8*D)
        assert dot(C, parent) == 1 and chosen == dot(C, child)
        if detailed:
            mask = (1 << (J+1))-1
            assert multiply(parent, stretch(high, D, J+1)) & mask == child
            companion = signed_mask(weights, 2*D-r, 4*D)
            e = D*(D-r)//2
            test = multiply(parent, stretch(ratio, D, J+1))
            assert (test << max(e, 0) ^ companion << max(-e, 0)) & mask == 0
            assert multiply(ratio, inverse) & ((1 << (J//D+1))-1) == 1
            expected = sum(dot(C, parent << (D*j)) << j for j in range(J//D+1))
            assert expected == functional

    t = locate(C, J, n, check)
    assert 1 <= t < 2*n and t % 2 and dot(C, weights[t//2])
    return t


def vector_for(mask, J, weights, rng):
    # Leading triangular coefficients give pivots. Leave all other bits random.
    C = rng.getrandbits(J+1)
    for i in reversed(range(len(weights))):
        if dot(C, weights[i]) != (mask >> i) & 1:
            C ^= 1 << (i*(i+1)//2)
    assert sum(dot(C, w) << i for i, w in enumerate(weights)) == mask
    return C


def controls():
    rng = Random(20261219)
    for n in (2, 4, 8, 16, 32, 64):
        counts = Counter()
        seen = set()
        for slack in sorted({0, n//2, n-1}):
            J = n*(n-1)//2 + slack
            weights = direct_masks(n, J)
            if n <= 8:
                masks = [x for x in range(2**n) if x.bit_count() % 2]
            elif n == 16:
                masks = [1 << i for i in range(n)]
            else:
                masks = []
            for mask in masks:
                C = vector_for(mask, J, weights, rng)
                seen.add(verify(n, J, C, weights, True))
                counts["prescribed"] += 1
            for _ in range(16):
                C = rng.getrandbits(J+1) | 1
                seen.add(verify(n, J, C, weights, n <= 16))
                counts["arbitrary"] += 1
        if n <= 16:
            assert len(seen) == n
        print("Width, checks, distinct returns", n, dict(counts), len(seen))


def rows():
    _, mark = tables(23000)
    stats = Counter()
    for s in (1, 3, 5, 7):
        B = 3**s
        for A in range(1792, min(23001, B*(1+8*256)+5), 2304):
            if A < B+13:
                continue
            n = (isqrt((A-5)//B)+1)//2
            if n < 2 or n & (n-1):
                continue
            C, M, J, _ = polar(A, s)
            assert M % 256 == 0 and J < 256
            weights = direct_masks(n, J)
            bits = [mark[A-B*t*t] for t in range(1, 2*n, 2)]
            assert [dot(C, w) for w in weights] == bits
            stats["rows"] += 1
            stats["visits"] += n
            if C & 1:
                t = verify(n, J, C, weights, True)
                assert bits[t//2]
                stats["decoded"] += 1
    assert stats["decoded"] > 0
    print("Real power checks", dict(stats))


def prices():
    n = 2**18
    J = n*(n-1)//2 + 3**13//8
    widths = []
    for i in range(1, 17):
        H = J//2**i
        widths.extend((H+1, H//2+1))
    assert sum(widths)*2 < 3*(J+1)
    tile = 2**29
    blocks = [(width+tile-1)//tile for width in widths]
    pairs = sum(count*(count+1)//2 for count in blocks)
    print("Maximum J, sparse shifts, products, sum widths, maximum, tile pairs",
          J, J.bit_length(), len(widths), sum(widths), max(widths), pairs)
    print("Raw bytes, seconds per pair in one day", (J+8)//8, 86400//pairs)


if __name__ == "__main__":
    prices()
    controls()
    rows()
