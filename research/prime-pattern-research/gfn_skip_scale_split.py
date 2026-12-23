"""Check two rectangular conversions against signed integer GFN squares."""

from fractions import Fraction as F
from math import prod
from random import Random

from gfn_dither import center, dot, nearest, shift, square, value
from gfn_pair_envelope import montgomery
from gfn_skip_divide8 import quotient32, root
from gfn_skip_slope import FIELDS, GUARD, LARGE, N, Q, R, RADICES, SMALL, TABLE


FIRST, SECOND = FIELDS[:6], FIELDS[6:]
S, T = prod(FIRST), prod(SECOND)
S_PARTS = tuple(S//q for q in FIRST)
T_PARTS = tuple(T//q for q in SECOND)
RECIP = tuple(nearest(1 << 60, q) for q in FIELDS)
LIMIT = R//2
HALF_DRAW = F(2, TABLE)


def bounds():
    assert S*T == Q and len(set(FIELDS)) == 11
    assert all((q-1) % (2*N) and (q-1) % (N//4) == 0 for q in FIELDS)
    assert all(q*(2-q) % R == 1 for q in FIELDS)
    assert all(SMALL <= c <= LARGE and c % 2 == 0 for c in RADICES.values())
    assert 343*T < SMALL < LARGE < 478*T and S > 2_000_000*LARGE
    caps = [3*q//4 for q in FIELDS]
    assert max(caps)+max(RECIP) < LIMIT
    errors = []
    for fields, weights in ((FIRST, RECIP[:6]), (SECOND, RECIP[6:])):
        top = sum((3*q//4)*w for q, w in zip(fields, weights, strict=True))
        error = sum((3*q//4)*abs(F(1, q)-F(w, 1 << 60))
                    for q, w in zip(fields, weights, strict=True))
        assert top < 1 << 63
        errors.append(error+F(1, 1 << 27))
        print("Fields, dot cap, truncated error", len(fields), top, float(errors[-1]))

    # |k/S| <= 4.5. Exact d/T = c/Q - (C/T)(k/S) + prev(k/S)/T.
    x, y = F(9, 2), F(15, 4)
    ratio = F(LARGE, T)
    size = GUARD+ratio*x+x/T
    assert size+y < 2155
    ex, ey = errors
    lift_error = ey+ratio*ex+(x+ex)/(1 << 23)+x/T
    assert GUARD+lift_error < 1
    assert (y+ey)*(1 << 27) < LIMIT
    ey += F(1, 1 << 19)
    # Bound the missing terms of H^-1, including the signed wrap.
    tail = 3*size*T/(SMALL*(SMALL-1))
    floor_error = 3*ey*T/SMALL+(size+ey)/(1 << 38)+tail
    assert floor_error < HALF_DRAW
    assert 3*(x+(GUARD*T+x)/SMALL)+floor_error < 14
    lift_factor = nearest(LARGE << 22, T)
    rate = nearest(3*T << 37, SMALL)
    first = (x+ex)*(1 << 27)
    second = (size+ey)*(1 << 19)
    assert max(first, second, lift_factor, rate) < LIMIT
    assert first*lift_factor+(y+ey)*(1 << 49) < 1 << 63
    assert second*rate+(1 << 56) < 1 << 63
    print("Lift and floor error bounds, two scale caps", float(lift_error),
          float(floor_error), lift_factor, rate)

    peaks = []
    for q in SECOND:
        dot_cap = sum(caps[:6])*(q//2)
        p = (dot_cap+LIMIT*q)//R
        numerator = (3*q//4)+p*(q//2+1)
        v = (numerator+LIMIT*q)//R
        assert max(dot_cap, numerator) < 1 << 63
        assert p < LIMIT and v <= 3*q//4
        peaks.append((p, v))
    mass = sum(caps[6:])+2154+2*14
    assert mass < R
    for q in FIELDS:
        assert mass*(q//2) < min(LIMIT*q, 1 << 63)
    print("First conversion, second weights and output mass", *map(max, zip(*peaks)), mass)


def paired(words, row):
    """Modulo 2^64 for intermediates, signed 64-bit for the final dot."""
    total = 0
    for i in range(0, len(words)-1, 2):
        x, y = words[i:i+2]
        a, b = row[i:i+2]
        assert max(abs(x+b), abs(y+a)) < LIMIT
        total += (x+b)*(y+a)-x*y-a*b
    if len(words) % 2:
        total += words[-1]*row[-1]
    result = center(total, 1 << 64)
    assert result == dot(words, row)
    return result


def signed_word(x, q, rng):
    """Allow noncentered representatives throughout the scaled-root range."""
    t = center(x, q)
    other = t-q if t > 0 else t+q
    return other if abs(other) <= 3*q//4 and rng.getrandbits(1) else t


def divide(coeff, radix, q):
    """Solve (C-X)g = c in the polynomial ring, starting at the wrapped end."""
    last = sum(x*pow(radix, i, q) for i, x in enumerate(coeff))
    g = [0]*len(coeff)
    g[-1] = last*pow(pow(radix, len(coeff), q)+1, -1, q) % q
    for i in range(len(coeff)-1, 0, -1):
        g[i-1] = (radix*g[i]-coeff[i]) % q
    assert (radix*g[0]+g[-1]-coeff[0]) % q == 0
    return g


def lift_and_round(u, v, parity, radix, a, draw):
    x = paired(u, RECIP[:6]) >> 33
    y = paired(v, RECIP[6:]) >> 33
    ratio = nearest(radix << 22, T)
    lower = (-x*ratio-(y << 22)) >> 49
    lift = lower+((lower ^ parity ^ sum(v)) & 1)
    # Truncate before adding the integral lift to keep both factors signed.
    short = (y >> 8)+lift*(1 << 19)
    rate = nearest(a*T << 37, radix)
    assert max(abs(x), abs(y), abs(short), rate) < LIMIT
    scaled = short*rate+(draw << 40)
    correction = scaled >> 56
    assert abs(scaled) < 1 << 63 and abs(lift) <= 2154 and abs(correction) <= 14
    return lift, correction, scaled


def convert(coeff, radix, a, draws, rng, digits=None):
    """Use only the six inverse images, five square images and diagonal bits."""
    assert max(map(abs, coeff)) <= GUARD*Q
    length = len(coeff)
    columns = []
    for q, part in zip(FIRST, S_PARTS, strict=True):
        quot = divide(coeff, radix, q)
        if digits is not None:
            data = [center(x, q) for x in digits]
            actual = quotient32(data, root(q, 8), radix % q, q, rng.getrandbits(1))
            assert [x % q for x in actual] == quot
            quot = actual
        inverse = pow(part, -1, q)
        columns.append([signed_word(x*inverse, q, rng) for x in quot])
    us = list(zip(*columns, strict=True))
    k = [dot(u, S_PARTS) for u in us]
    # Independent reference with exact division, including the wrap at i=0.
    ds = []
    for i, prev in enumerate(shift(k)):
        d, remainder = divmod(coeff[i]-radix*k[i]+prev, S)
        assert remainder == 0
        ds.append(d)

    small = []
    for q, part in zip(SECOND, T_PARTS, strict=True):
        inverse = pow(S*part, -1, q)
        row = [center(R*R*m*inverse, q) for m in S_PARTS]
        p = [montgomery(paired(u, row), q) for u in us]
        small.append([])
        for i, prev in enumerate(shift(p)):
            t = signed_word(R*coeff[i]*inverse, q, rng)
            v = montgomery(t+p[i]*center(-radix, q)+prev, q)
            assert abs(v) <= 3*q//4 and (v*part-ds[i]) % q == 0
            small[-1].append(v)
    vs = list(zip(*small, strict=True))
    lifted, corrections = [], []
    for i, (u, v) in enumerate(zip(us, vs, strict=True)):
        bit = coeff[i] & 1
        if digits is not None:
            bit = 0 if i & 1 else (digits[i//2] ^ digits[i//2+length//2]) & 1
            assert bit == (coeff[i] & 1)
        parity = (bit+sum(us[i-1])) & 1
        lift, h, scaled = lift_and_round(u, v, parity, radix, a, draws[i])
        d = dot(v, T_PARTS)+lift*T
        assert d == ds[i] and d % 2 == parity
        assert abs((scaled-(draws[i] << 40))*radix-(a*d << 56))*TABLE < 2*(radix << 56)
        lifted.append((*v, lift))
        corrections.append(h)

    output = [a*d-radix*h+prev for d, h, prev in
              zip(ds, corrections, shift(corrections), strict=True)]
    assert max(map(abs, output)) <= radix
    for j, q in enumerate(FIELDS):
        inv = pow(R, -1, q)
        row = [center(a*m*inv, q) for m in (*T_PARTS, T)]
        cancel = [center(-radix*inv, q), center(inv, q)]
        for i, prev in enumerate(shift(corrections)):
            h = corrections[i]
            body = paired(lifted[i], row) if j < 6 else vs[i][j-6]*row[j-6]
            word = montgomery(body+paired((h, prev), cancel), q)
            assert -q < word < q and (R*R*word-output[i]) % q == 0
            assert (output[i] ^ coeff[i] ^ sum(us[i-1]) ^ prev) & 1 == 0

    # A one-period lift error changes the exact integer by T. A consistent
    # change to h preserves the residue, so test its digit envelope separately.
    wrong, _, _ = lift_and_round(us[0], vs[0], 1-(ds[0] & 1), radix, a, draws[0])
    assert abs(wrong-lifted[0][-1]) == 1
    modulus = radix**length+1
    reference = a*value(coeff, radix) % modulus
    assert value(output, radix)*S % modulus == reference
    changed = output.copy()
    changed[0] -= 3*radix
    changed[1] += 3
    assert value(changed, radix)*S % modulus == reference and abs(changed[0]) > radix
    wrong_wrap = coeff[0]-radix*k[0]+k[-1]
    changed = output.copy()
    changed[0] += 2*corrections[-1]
    return output, wrong_wrap % S != 0, value(changed, radix)*S % modulus != reference


def replay():
    rng = Random(20261221191)
    limit = int(GUARD*Q)
    for point, radix in RADICES.items():
        length = 32
        modulus = radix**length+1
        unscale = pow(S, -1, modulus)
        rows = steps = bad_k = bad_h = bad_scale = 0
        edge = [-limit, 1-limit, -1, 0, 1, limit-1, limit]
        cases = edge+[rng.randint(-limit, limit) for _ in range(length-len(edge))]
        for a in (1, 3):
            for panel in (cases, cases[::-1], [-x for x in cases]):
                for draw in (2, TABLE-2):
                    _, flip_k, flip_h = convert(panel, radix, a, [draw]*length, rng)
                    bad_k += flip_k
                    bad_h += flip_h
                    rows += length
        high, low = divmod(3*S, radix)
        starts = [[0]*length, [-1]+[0]*(length-1), [radix//2]*length,
                  [(-1)**i*radix for i in range(length)], [low, high]+[0]*(length-2)]
        starts += [[rng.randint(-radix, radix) for _ in range(length)] for _ in range(4)]
        for digits in starts:
            target = value(digits, radix)*unscale % modulus
            for a in (3, 1, 3, 3, 1, 1):
                draws = [4*rng.randrange(1 << 14)+2 for _ in digits]
                coeff = square(digits)
                digits, flip_k, flip_h = convert(coeff, radix, a, draws, rng, digits)
                target = a*target**2 % modulus
                scaled = value(digits, radix)
                assert scaled == target*S % modulus
                bad_scale += scaled != target
                bad_k += flip_k
                bad_h += flip_h
                steps += 1
                rows += length
        assert min(bad_k, bad_h, bad_scale) > 0
        print(point, "rows, connected steps, k/h wrap and stale scale witnesses",
              rows, steps, bad_k, bad_h, bad_scale)


def products():
    """Count signed source products for an internal square, excluding addressing."""
    # 16 words in a transform thread, one word per field in a carry thread.
    forward = 18*8*3+9*8
    inverse = 18*8*3+9*8+8*3
    terminal = 24+8*3+16*2+3  # half folds, wrap weights, reduction, decodes
    wide = 2*36
    assert (forward, inverse, terminal) == (504, 528, 83)
    # Shared pairs, projections, conversion matrix, scale and emission.
    old_wide = 6+(6+12)+66+1+22
    new_wide = (3+3)+(3+3)+(15+18)+2+(5+5+11+1)
    old_low_high = 2*(11+11)+1
    new_low_high = 2*(5+5+11)
    assert (old_wide, new_wide, old_low_high, new_low_high) == (113, 69, 45, 42)
    for cost in (1, 2):
        common = F(len(FIELDS)*(forward+inverse+terminal+cost*wide), 16)
        old = common+old_low_high+cost*old_wide
        for label, extra in (("full", 34+8*3), ("compressed", 34+8*3+2),
                             ("standalone", 76)):
            new = common+new_low_high+cost*new_wide+F(len(FIRST)*extra, 16)
            assert new < old
            print("Wide price, roots, old, new, saved %, ratio", cost, label,
                  float(old), float(new), float(100*(old-new)/old), float(old/new))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    bounds()
    replay()
    products()
