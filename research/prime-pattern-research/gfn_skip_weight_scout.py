"""Check folding five inverse and eleven forward root products into carry coefficients."""

from collections import Counter
from fractions import Fraction as F
from random import Random

from gfn_half_fold_check import folded_bound
from gfn_skip_layers import layers
from gfn_skip_middle_cut import root
from gfn_skip_scale_split import (
    FIELDS, FIRST, GUARD, LARGE, N, Q, R, RADICES, RECIP, S, SECOND, SMALL,
    S_PARTS, T, TABLE, T_PARTS, center, divide, dot, lift_and_round, montgomery,
    nearest, paired, shift, signed_word, value,
)


LIMIT = R//2
SIGNS = tuple(root(q, 4) for q in FIELDS)
BACK = tuple(center(R**6*pow((N//8)*(Q//q), -1, q), q) for q in SECOND)


def times(raw, weight, q):
    quotient = nearest(weight*R, q)
    return raw*weight-q*nearest(raw*quotient, R)


def forward_range(pair_mass):
    """Propagate a new first-pair envelope through the original alternating layers."""
    peaks = []
    for q in FIRST:
        magnitude = q+pair_mass*(q//2)//R
        sequence = [magnitude]
        for depth in range(1, 18):
            if depth % 2:
                pad = max(q-R//4, 2*(R//4-q))
                magnitude = q+pad+(magnitude*(q//2)+R-1)//R
            else:
                magnitude += (LIMIT*q+magnitude*(q//2))//R
            sequence.append(magnitude)
        assert max(sequence) < LIMIT
        assert folded_bound(magnitude, q) == folded_bound(layers(q, False)[-1], q)
        peaks.append((sequence[0], max(sequence), magnitude))
    print("Pair mass, first pair, peak, terminal", pair_mass, *map(max, zip(*peaks)))


def envelope():
    """All signed raw words, both orientations and the complete radix strip."""
    u_caps = [3*q//4 for q in FIRST]
    v_caps = []
    pair_mass = 2*(2154+28)
    for j, q in enumerate(SECOND):
        first = sum(u_caps)*(q//2)
        p = (first+LIMIT*q)//R
        cap = []
        for w in (BACK[j], center(BACK[j]*SIGNS[j+6], q)):
            second = p*(q//2+1)+LIMIT*abs(w)
            v = (second+LIMIT*q)//R
            assert max(first, second) < 1 << 63 and p < LIMIT
            assert v+28 < q
            cap.append(v)
        pair_mass += sum(cap)
        v_caps.append(max(cap))
    # Every input to a paired sum fits, including both projection tables.
    assert max(u_caps+v_caps)+max(RECIP) < LIMIT
    errors = []
    for primes, caps, weights in ((FIRST, u_caps, RECIP[:6]), (SECOND, v_caps, RECIP[6:])):
        assert dot(caps, weights) < 1 << 63
        errors.append(sum(b*abs(F(1, q)-F(w, 1 << 60))
                          for b, q, w in zip(caps, primes, weights, strict=True))+F(1, 1 << 27))
    x = F(9, 2)
    y = sum(F(b, q) for b, q in zip(v_caps, SECOND, strict=True))
    size = GUARD+x*LARGE/T+x/T
    assert size+y < 2155
    ex, ey = errors
    lift_error = ey+ex*LARGE/T+(x+ex)/(1 << 23)+x/T
    assert GUARD+lift_error < 1
    assert (y+ey)*(1 << 27) < LIMIT
    assert (x+ex)*(1 << 27)*nearest(LARGE << 22, T)+(y+ey)*(1 << 49) < 1 << 63
    ey += F(1, 1 << 19)
    floor_error = 3*ey*T/SMALL+(size+ey)/(1 << 38)+3*size*T/(SMALL*(SMALL-1))
    assert floor_error < F(2, TABLE) and 3*(x+(GUARD*T+x)/SMALL)+floor_error < 14
    short, rate = (size+ey)*(1 << 19), nearest(3*T << 37, SMALL)
    assert max(short, rate, nearest(LARGE << 22, T)) < LIMIT
    assert short*rate+(1 << 56) < 1 << 63
    mass = sum(v_caps)+2154+28
    assert mass < R
    for q in FIRST:
        assert mass*(q//2) < min(LIMIT*q, 1 << 63)
    print("T caps", v_caps, "output mass", mass, "y", float(y))
    print("Lift error, floor error", float(lift_error), float(floor_error))
    forward_range(pair_mass)
    return v_caps


def first_group_obstruction():
    """A fixed linear weight cannot replace the first group's signed products."""
    checked = 0
    for name in ("one", "four"):
        for j, q in enumerate(FIRST):
            scale = R**5*pow((N//8)*S_PARTS[j], -1, q)
            for i in range(8):
                for sign in (1, SIGNS[j], -SIGNS[j]):
                    w = center(scale*pow(RADICES[name], -1-i, q)*sign, q)
                    quotient = nearest(w*R, q)
                    # Cross one rounding threshold, including negative ties.
                    z = LIMIT//abs(quotient)+1
                    assert 1 < z < LIMIT
                    delta = times(z, w, q)-z*times(1, w, q)
                    assert abs(delta) == q and delta & 1
                    assert all(delta % other for other in SECOND)
                    checked += 1
    print("Nonlinear S inverse witnesses", checked)


def replay(radix, a, caps, rng):
    """Guarded integer coefficients, an actual wrapped predecessor and both signs."""
    edge = int(GUARD*Q)
    coeff = [-edge, 1-edge, -1, 0, 1, edge-1, edge]
    coeff.extend(rng.randint(-edge, edge) for _ in range(128-len(coeff)))
    columns = []
    for q, part in zip(FIRST, S_PARTS, strict=True):
        u = divide(coeff, radix, q)
        columns.append([signed_word(z*pow(part, -1, q), q, rng) for z in u])
    us = list(zip(*columns, strict=True))
    k = [dot(u, S_PARTS) for u in us]
    d = []
    for c, current, prior in zip(coeff, k, shift(k), strict=True):
        digit, rem = divmod(c-radix*current+prior, S)
        assert not rem
        d.append(digit)

    changes = Counter()
    columns = []
    for j, q in enumerate(SECOND):
        inv = pow(S*T_PARTS[j], -1, q)
        row = [center(R*R*m*inv, q) for m in S_PARTS]
        ps = [montgomery(paired(u, row), q) for u in us]
        vs = []
        for i, prev in enumerate(shift(ps)):
            beta = (1, SIGNS[j+6], -SIGNS[j+6])[i % 3]
            w = center(BACK[j]*beta, q)
            raw = center(R*coeff[i]*inv*pow(w, -1, q), q)
            # Stress representatives near both signed edges.
            raw += ((LIMIT-1-raw)//q if i % 2 else -((LIMIT+raw)//q))*q
            assert -LIMIT <= raw < LIMIT
            z = ps[i]*center(-radix, q)+prev
            old = montgomery(z+times(raw, w, q), q)
            v = montgomery(z+raw*w, q)
            assert abs(v) <= caps[j] and (v*T_PARTS[j]-d[i]) % q == 0
            assert (v-old) % q == 0
            changes["signed v"] += old != v
            changes["missing back"] += (raw*(w-1)) % q != 0
            vs.append(v)
        columns.append(vs)
    vs = list(zip(*columns, strict=True))
    lifts, corrections = [], []
    for i, v in enumerate(vs):
        parity = (coeff[i]+sum(us[i-1])) & 1
        draw = (2, TABLE-2, 4*rng.randrange(TABLE//4)+2)[i % 3]
        lift, h, _ = lift_and_round(us[i], v, parity, radix, a, draw)
        assert dot(v, T_PARTS)+lift*T == d[i]
        lifts.append(lift)
        corrections.append(h)
    output = [a*z-radix*h+prior for z, h, prior in zip(d, corrections, shift(corrections), strict=True)]
    assert max(map(abs, output)) <= radix
    modulus = radix**len(output)+1
    assert (value(output, radix)*S-a*value(coeff, radix)) % modulus == 0
    for j, q in enumerate(FIELDS):
        inv = pow(R, -1, q)
        emit = [center(a*m*inv, q) for m in (*T_PARTS, T)]
        adjust = [center(-radix*inv, q), center(inv, q)]
        for i, prior in enumerate(shift(corrections)):
            h = corrections[i]
            assert (output[i] ^ coeff[i] ^ sum(us[i-1]) ^ prior) & 1 == 0
            if j < 6:
                body = paired((*vs[i], lifts[i]), emit)+paired((h, prior), adjust)
                word = montgomery(body, q)
                assert abs(word) < q and (R*R*word-output[i]) % q == 0
                beta = (1, SIGNS[j], -SIGNS[j])[i % 3]*pow(radix, i & 7, q)
                weighted = [center(w*beta, q) for w in emit+adjust]
                dot6 = paired((*vs[i], lifts[i]), weighted[:6])
                fused = montgomery(dot6+paired((h, prior), weighted[6:]), q)
                assert abs(fused) < q and (R*R*fused-beta*output[i]) % q == 0
                changes["signed S output"] += fused != times(word, center(beta, q), q)
                continue
            v = vs[i][j-6]
            weights = [emit[j-6], *adjust]
            beta = (1, SIGNS[j], -SIGNS[j])[i % 3]
            fused = [center(w*beta, q) for w in weights]
            word = montgomery(dot((v, h, prior), fused), q)
            assert abs(word) <= q//2+(q*(q//2)+LIMIT)//R
            assert (R*R*word-beta*output[i]) % q == 0
            ordinary = montgomery(dot((v, h, prior), weights), q)
            old = ordinary if beta == 1 else times(ordinary, center(beta, q), q)
            changes["signed weighted output"] += word != old
            changes["unweighted h"] += (h*(fused[1]-weights[1])) % q != 0
            changes["unweighted predecessor"] += (prior*(fused[2]-weights[2])) % q != 0
    assert len(changes) == 6 and all(changes.values())
    return changes


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable weight checks")
    limits = envelope()
    first_group_obstruction()
    rng = Random(2026122122)
    for point, radix in RADICES.items():
        for multiplier in (1, 3):
            print(point, multiplier, dict(replay(radix, multiplier, limits, rng)))
