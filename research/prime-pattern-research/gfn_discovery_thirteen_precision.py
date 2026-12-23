"""Range proof and physical-width replay of both mixed-radix carry projections."""

from fractions import Fraction
from math import ceil, prod
from random import Random

from flint import arb, ctx

from gfn_discovery_smooth_twist import HEIGHT, LOW
from gfn_discovery_thirteen_binary import (
    BANK, FIRST, K, PRIMES, R, S, SECOND, T, WORD, centered, mont, samples, scale_at,
)


def nearest(x, y):
    return (x+y//2)//y


def certificate():
    with ctx.workprec(160):
        small = arb(2)**(arb(LOW)/(4*R))/210
        large = 210*arb(2)**(arb(HEIGHT)/(4*R))
        assert small > 2**170 and small*360 > T and large < 184*T
        print("A and 1/A ceilings", float(large/T), float(T/small))
    u_cap = sum(3*p//4 for p in FIRST)
    v_caps = []
    projections = []
    for p in SECOND:
        first = u_cap*(p//2)
        projected = ceil(Fraction(first, WORD)+Fraction(p, 2))
        second = 3*p//4+projected*(p//2+1)
        v = ceil(Fraction(second, WORD)+Fraction(p, 2))
        assert max(first, second) < 1 << 63 and projected < 1 << 31
        assert 4*v <= 3*p
        projections.append(projected)
        v_caps.append(v)
    print("Max projection, max v, sum v", max(projections), max(v_caps), sum(v_caps))
    # Shared operand pairs use a signed data word plus a signed weight.
    reciprocal = max(nearest(1 << 60, p) for p in BANK)
    assert 3*max(BANK)//4+max(reciprocal, max(BANK)//2) < 1 << 31
    epsilon = Fraction(11, 10**9)
    for fields in (FIRST, SECOND):
        terms = sum((3*p//4)*nearest(1 << 60, p) for p in fields)
        assert terms < 1 << 63 and terms >> 33 < 1 << 30
        assert Fraction(sum(3*p//4 for p in fields), 2**61)+Fraction(1, 2**27) < epsilon
    x, y = Fraction(21, 4), Fraction(9, 2)
    # Lambda is the unique integer of its parity within one of the approximation.
    lift_error = Fraction(99, 100)+x/T+185*epsilon+(x+epsilon)/2**23
    assert lift_error < 1
    bound_lambda = ceil(Fraction(99, 100)+x/T+184*x+y)
    bound_value = 1+184*x
    assert 184*(1 << 22) < 1 << 31
    assert (185 << 52) < 1 << 63
    assert (bound_value+1)*(1 << 20) < 1 << 31
    assert 61*360*(1 << 16) < 1 << 31
    fractional_error = epsilon+Fraction(1, 2**20)
    error = 61*360*fractional_error+(bound_value+fractional_error)/2**17
    h = ceil(61*(x+360)+1)
    assert error+Fraction(h, 2**170) < Fraction(1, 16)
    mass = sum(v_caps)+bound_lambda+2*h
    assert mass < WORD and mass*(max(BANK)//2) < 1 << 63
    print("Lift error, lift cap, rounding error, quotient cap, final mass",
          float(lift_error), bound_lambda, float(error), h, mass)


def paired(values, weights):
    # Audit the operand-pair identity even when intermediate words wrap.
    assert len(values) == len(weights)
    total = 0
    for j in range(1, len(values), 2):
        x, y = values[j-1:j+1]
        a, b = weights[j-1:j+1]
        assert max(abs(x+b), abs(y+a)) < 1 << 31
        total += (x+b)*(y+a)-x*y-a*b
    if len(values) % 2:
        total += values[-1]*weights[-1]
    signed = centered(total, 1 << 64)
    assert signed == sum(x*y for x, y in zip(values, weights))
    return signed


def reciprocal(values, fields):
    dot = paired(values, [nearest(1 << 60, q) for q in fields])
    return dot >> 33


def replay(powers, rng):
    # The chosen radices have physical widths. The tested carry inputs can be
    # any in-range coefficient vector, including ones that are not squares.
    positions = list(range(32))+[rng.randrange(R) for _ in range(32)]+list(range(R-32, R))
    radices = [prod(q**((-i*(e << (K-2)))//R-(-(i+1)*(e << (K-2)))//R)
                      for q, e in zip(PRIMES, powers)) for i in positions]
    inputs = []
    for j in range(len(positions)):
        if j % 4 < 2:
            inputs.append([(-1)**j*(3*p//4) for p in FIRST])
        else:
            inputs.append([rng.randint(-(3*p//4), 3*p//4) for p in FIRST])
    k = [sum(x*(S//p) for p, x in zip(FIRST, row)) for row in inputs]
    raw = []
    divided = []
    for j, radix in enumerate(radices):
        previous = k[j-1] if j else -k[-1]
        carry = radix*k[j]-previous
        limit = 99*S*T//100
        desired = (limit, -limit, 0, rng.randint(-limit, limit))[j % 4]
        d = (desired-carry)//S
        if d*S+carry < -limit:
            d += 1
        c = d*S+carry
        assert abs(c) <= limit
        raw.append(c)
        divided.append(d)

    projected = {}
    for p in SECOND:
        scale = WORD**2*pow(S*(T//p), -1, p)
        weights = [centered(scale*(S//q), p) for q in FIRST]
        projected[p] = [mont(paired(row, weights), p) for row in inputs]
    lifted = []
    for j, radix in enumerate(radices):
        values = []
        for p in SECOND:
            t = centered(WORD*raw[j]*pow(S*(T//p), -1, p), p)
            prior = projected[p][j-1] if j else -projected[p][-1]
            v = mont(t+projected[p][j]*centered(-radix, p)+prior, p)
            assert (v*(T//p)-divided[j]) % p == 0
            values.append(v)
        bit = (raw[j]+radix*sum(inputs[j])+sum(inputs[j-1])+sum(values)) % 2
        x27 = reciprocal(inputs[j], FIRST)
        y27 = reciprocal(values, SECOND)
        low = (-x27*nearest(radix << 22, T)-(y27 << 22)) >> 49
        offset = low+(bit-low) % 2
        total = sum(x*(T//p) for x, p in zip(values, SECOND))
        assert total+offset*T == divided[j]
        assert total+(low+(1-bit-low) % 2)*T != divided[j]
        lifted.append((values, offset, (y27 >> 7)+(offset << 20)))

    for scalar in (1, 11, 31, 61):
        quotient = []
        for (_, _, m), radix in zip(lifted, radices):
            a = nearest((scalar*T) << 16, radix)
            assert max(abs(m), a) < 1 << 31
            quotient.append((m*a+(1 << 35)) >> 36)
        for j, (values, offset, _) in enumerate(lifted):
            previous = quotient[j-1] if j else -quotient[-1]
            e = scalar*divided[j]-radices[j]*quotient[j]+previous
            assert 16*abs(e) <= 9*radices[j]
            for p in BANK:
                w = scale_at(positions[j], powers, K-2, R, p)
                unit = WORD*w
                if p in FIRST:
                    weights = [centered(unit*scalar*(T//q), p) for q in SECOND]
                    z = paired(values+[offset], weights+[centered(unit*scalar*T, p)])
                else:
                    z = values[SECOND.index(p)]*centered(unit*scalar*(T//p), p)
                z += paired([quotient[j], previous], [centered(-unit*radices[j], p), centered(unit, p)])
                out = mont(z, p)
                assert abs(out) < p and (out-w*e) % p == 0
    return len(positions)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable range assertions")
    certificate()
    rng = Random(20261221989)
    n = sum(replay(powers, rng) for _, powers in samples(rng))
    print("Lifts, altered parity, digits, field outputs", n, n, n*4, n*4*len(BANK))
