"""Keep the original scale while using an even first correction throughout."""

from collections import Counter
from fractions import Fraction as F
from random import Random

from gfn_skip_scale_split import (
    FIELDS, FIRST, GUARD, LARGE, LIMIT, Q, R, RADICES, RECIP, S, SECOND,
    SMALL, S_PARTS, T, TABLE, T_PARTS, center, convert, divide, dot, montgomery,
    nearest, shift, signed_word, square, value,
)


BASIS = tuple(2*p for p in S_PARTS)
PROJECTIONS = tuple(tuple(center(R*R*p*pow(S*t, -1, q), q) for p in BASIS)
                    for q, t in zip(SECOND, T_PARTS, strict=True))
ERROR = F(4907, 10**11)
MOVES = (3, 1, 3, 3, 1, 1, 3, 1)


def bounds():
    errors = []
    caps = [3*q//4 for q in FIELDS]
    for primes, cap, reciprocal, factor in ((FIRST, caps[:6], RECIP[:6], 2),
                                            (SECOND, caps[6:], RECIP[6:], 1)):
        assert dot(cap, reciprocal) < 1 << 63
        delta = sum(x*abs(F(1, q)-F(w, 1 << 60))
                    for q, x, w in zip(primes, cap, reciprocal, strict=True))
        errors.append(factor*delta+F(1, 1 << 27))
    ex, ey = errors
    x, y = 9, F(15, 4)
    size = GUARD+F(x*(LARGE+1), T)
    lift_error = ey+ex*LARGE/T+(x+ex)/(1 << 23)+F(x, T)
    short_error = ey+F(1, 1 << 18)
    final_error = (3*short_error*T/SMALL+(size+short_error)/(1 << 38)
                   +3*size*T/(SMALL*(SMALL-1)))
    assert size+y < 4304 and GUARD+lift_error < 1
    assert final_error < ERROR < F(1, 1 << 19) < F(2, TABLE)
    assert 3*(x+(GUARD*T+x)/SMALL)+final_error < 28
    large27 = (x+ex)*(1 << 27)
    small27 = (y+ey)*(1 << 27)
    short18 = (size+short_error)*(1 << 18)
    ratio = nearest(LARGE << 22, T)
    rate = nearest(3*T << 37, SMALL)
    assert max(large27, small27, short18, ratio, rate) < LIMIT
    assert LIMIT*(ratio+(1 << 22)) < 1 << 63
    assert LIMIT*rate+(1 << 55) < 1 << 63
    assert max(caps)+max(RECIP) < LIMIT
    peaks = []
    for q, row in zip(SECOND, PROJECTIONS, strict=True):
        numerator = dot(caps[:6], list(map(abs, row)))
        p = (numerator+LIMIT*q)//R
        term = 3*q//4+p*(1+q//2)
        v = (term+LIMIT*q)//R
        assert max(term, numerator) < 1 << 63 and p < LIMIT and 4*v <= 3*q
        peaks.append((p, v))
    mass = sum(caps[6:])+4303+2*28
    assert mass < R and all(mass*(q//2) < min(1 << 63, LIMIT*q) for q in FIELDS)
    print("Projection errors, lift error, floor error", *map(float, (*errors, lift_error, final_error)))
    print("Integer ceilings x27,y27,short18; projection caps, emission mass",
          *[int(b)+1 for b in (large27, small27, short18)], *map(max, zip(*peaks)), mass)
    # Legal lift words exposing the inadequacy of the old signed short format.
    k = dot(caps[:6], BASIS)
    c = center((LARGE-1)*k, S)
    d, rem = divmod(c-(LARGE-1)*k, S)
    assert not rem and abs(c) < GUARD*Q
    assert d*(1 << 19) < -(LIMIT+1)*T
    print("Large-radix 19-bit witness d/T and old scaled value", float(F(d, T)), (d << 19)//T)


def first_words(coeff, radix, rng):
    columns = []
    for q, basis in zip(FIRST, BASIS, strict=True):
        inverse = pow(basis, -1, q)
        column = divide(coeff, radix, q)
        columns.append([signed_word(z*inverse, q, rng) for z in column])
    for q, factor in zip(SECOND, T_PARTS, strict=True):
        inverse = R*pow(S*factor, -1, q)
        columns.append([signed_word(c*inverse, q, rng) for c in coeff])
    return list(zip(*columns, strict=True))


def verify(coeff, radix, multiplier, draws, rows, stats):
    assert max(map(abs, coeff)) <= GUARD*Q
    k = [dot(row[:6], BASIS) for row in rows]
    assert all(g % 2 == 0 for g in k)
    ds = []
    for c, now, prev in zip(coeff, k, shift(k), strict=True):
        d, rem = divmod(c-radix*now+prev, S)
        assert not rem and (c-d) % 2 == 0
        stats["old basis"] += (2*c-radix*now+prev) % S != 0
        ds.append(d)
    stats["wrap k"] += (coeff[0]-radix*k[0]+k[-1]) % S != 0
    columns = []
    for j, (q, weights, factor) in enumerate(zip(SECOND, PROJECTIONS, T_PARTS, strict=True)):
        p = [montgomery(dot(row[:6], weights), q) for row in rows]
        col = []
        for i, prev in enumerate(shift(p)):
            v = montgomery(rows[i][j+6]+p[i]*center(-radix, q)+prev, q)
            assert 4*abs(v) <= 3*q and (v*factor-ds[i]) % q == 0
            col.append(v)
        columns.append(col)
    ratio = nearest(radix << 22, T)
    rate = nearest(multiplier*T << 37, radix)
    hs, lifted = [], []
    for i, v in enumerate(zip(*columns, strict=True)):
        x27 = dot(rows[i][:6], RECIP[:6]) >> 32
        y27 = dot(v, RECIP[6:]) >> 33
        lower = (-x27*ratio-(y27 << 22)) >> 49
        lift = lower+((lower ^ coeff[i] ^ sum(v)) & 1)
        assert abs(lift) <= 4303 and lift*T+dot(v, T_PARTS) == ds[i]
        wrong = lower+((lower ^ coeff[i] ^ sum(v) ^ 1) & 1)
        assert abs(lift-wrong) == 1
        stats["parity flip"] += 1
        short = (y27 >> 9)+(lift << 18)
        exact = multiplier*ds[i]
        err = abs(short*rate*radix-(exact << 55))
        assert err*ERROR.denominator < ERROR.numerator*(radix << 55)
        assert abs(short) < LIMIT
        h = (short*rate+(draws[i] << 39)) >> 55
        assert abs(h) <= 28
        stats["wrong shift"] += (short*rate+(draws[i] << 40)) >> 56 != h
        hs.append(h)
        lifted.append((*v, lift))
    out = [multiplier*d-radix*h+prev for d, h, prev in zip(ds, hs, shift(hs), strict=True)]
    assert max(map(abs, out)) <= radix
    for i, prev in enumerate(shift(hs)):
        assert (out[i] ^ coeff[i] ^ prev) & 1 == 0
        stats["stale parity"] += sum(rows[i-1][:6]) & 1
    for j, q in enumerate(FIELDS):
        inv = pow(R, -1, q)
        weights = [center(multiplier*t*inv, q) for t in (*T_PARTS, T)]
        for i, prev in enumerate(shift(hs)):
            row = lifted[i]
            body = dot(weights, row) if j < 6 else weights[j-6]*row[j-6]
            word = montgomery(body+hs[i]*center(-radix*inv, q)+prev*center(inv, q), q)
            assert abs(word) < q and (word*R*R-out[i]) % q == 0
            stats["field"] += 1
    modulus = radix**len(rows)+1
    target = value(coeff, radix)*multiplier % modulus
    assert value(out, radix)*S % modulus == target
    stats["wrap h"] += (value(out, radix)+2*hs[-1])*S % modulus != target
    stats["rows"] += len(rows)
    return out, lifted, hs


def starts(n, c, rng):
    high, low = divmod(3*S, c)
    return [[0]*n, [low, high]+[0]*(n-2), [-1]+[0]*(n-1),
            [rng.randint(-c, c) for _ in range(n)]]


def run(point, rng):
    radix = RADICES[point]
    stats = Counter()
    edge = int(GUARD*Q)
    panel = [-edge, 1-edge, -1, 0, 1, edge-1, edge]
    panel += [rng.randint(-edge, edge) for _ in range(32-len(panel))]
    for a in (1, 3):
        for draw in (2, TABLE-2):
            rows = first_words(panel, radix, rng)
            verify(panel, radix, a, [draw]*len(panel), rows, stats)
    for n in (8, 32, 128):
        modulus = radix**n+1
        for digits in starts(n, radix, rng):
            z = value(digits, radix)*pow(S, -1, modulus) % modulus
            draws = [4*rng.randrange(1 << 14)+2 for _ in digits]
            for a in MOVES:
                coeff = square(digits)
                assert all((term & 1) == (0 if i & 1 else (digits[i//2] ^ digits[i//2+n//2]) & 1)
                           for i, term in enumerate(coeff))
                rows = first_words(coeff, radix, rng)
                result, _, _ = verify(coeff, radix, a, draws, rows, stats)
                z = a*z*z % modulus
                assert value(result, radix) == S*z % modulus
                if n == 32:
                    previous, _, _ = convert(coeff, radix, a, draws, rng)
                    assert value(previous, radix) == S*z % modulus
                    stats["other representatives"] += sum(x != y for x, y in zip(previous, result, strict=True))
                digits = result
                stats["steps"] += 1
    assert stats["steps"] == 96 and stats["field"] == 11*stats["rows"]
    assert all(stats[k] > 0 for k in ("old basis", "parity flip", "stale parity",
                                     "wrong shift", "wrap k", "wrap h"))
    print(point, dict(stats))


def placement():
    """Bracket changes on the carry warps without repricing the columns or startup."""
    from dataclasses import replace

    from gfn_skip_bank_critical import PACKED_MIDDLE, packed
    from gfn_skip_direct_critical import FOLDED, compare, direct, leaders
    from gfn_skip_weave_critical import aggregate, stress

    assert 4*(2*(1 << 21)+3*512) == 16_783_360
    for variant, middle in ((direct, FOLDED), (packed, PACKED_MIDDLE)):
        print(variant.__name__, "path, % aggregate, path, paired min/max, wins/losses")
        for cut in (0, .10, .15, .20):
            base = stress(stress(variant(), "I", -cut), "F", -cut)
            print("Column discount, peak roles", cut, leaders(base))
            for delta in (2, 4, 6, 8):
                costs = [value-16*delta for value in base.carry[0]]
                trial = replace(base, carry=[costs]*32)
                assert abs(aggregate(base)-aggregate(trial)-65536*delta) < 1e-6
                wins, losses = compare(delta, base, trial, middle, middle)
                assert not losses and (cut or not wins)


if __name__ == "__main__":
    from gfn_carry_rectangle import scaled

    bounds()
    rng = Random(20261221259)
    for name in ("small", "large", "one", "four"):
        run(name, rng)
    placement()
    for family, length in (("four", 128), ("four", 256), ("one", 128),
                           ("one", 256), ("one", 512), ("four", 512)):
        scaled(family, length, S, error_units=4907)
