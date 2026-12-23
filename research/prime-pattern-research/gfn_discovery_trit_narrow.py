"""A 17-field cubic step with a one-dot projection and a single adjusted exit word."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from random import Random

from flint import arb, ctx, fmpz

from gfn_aligned_carry import paired
from gfn_discovery_direct_gain import mont
from gfn_discovery_parity_check import LOW, N, R, RATIO
from gfn_discovery_parity_grid import PRIMES, VARIABLE
from gfn_discovery_trits import HEIGHT, convolve, encode, first, second
from gfn_discovery_trits_check import apply_h, auxiliary, evaluate, multiply
from gfn_discovery_trit_guard import DRAW
from gfn_dither import center, dot, nearest, shift, square


SMALL = (270532609, 274726913, 447741953, 463470593, 469762049, 576716801)
FIXED = PRIMES[:6]
EXTRA = SMALL[1:] + (FIXED[1],)
RIGHT = (SMALL[0], FIXED[0]) + FIXED[2:]
T = prod(RIGHT)
PARTS = [T//q for q in RIGHT]
M = 1 << 15
UNIT = 1 << 48
LIMIT = R//2


def bounds():
    # Original grid condition (product of the five base fields)*prod(FIXED) >= 5450 B^2.
    assert len(set(FIXED + SMALL)) == 12 and not set(SMALL).intersection(VARIABLE)
    assert all(fmpz(q).is_prime() and (q-1) % (N//2) == 0 for q in SMALL)
    assert all(q % M == 1 for q in RIGHT)
    assert gcd(T, prod(EXTRA)) == 1 and RATIO == 5450
    with ctx.workprec(320):
        upper = int((arb(2)**(arb(HEIGHT)/N)).ceil().unique_fmpz())
    volume = F(RATIO*prod(SMALL), upper)
    mu = F(9*T, LOW)
    lift = F(15*N, 2)/volume + F(11*(upper+1), 2*T)
    alpha = int(lift*M + 3)
    assert alpha < M//2 and 8*upper < T
    print("Upper radix, Q/B^3 lower, |d/T| upper, alpha", upper, float(volume), float(lift), alpha)

    # Signed dot bounds. Center all eleven inverse S coefficients.
    input_mass = sum(q//2 for q in EXTRA + VARIABLE[:5])
    p_bound = (input_mass*(max(RIGHT)//2)+LIMIT*max(RIGHT))//R
    assert input_mass*(max(RIGHT)//2) < 2**63 and p_bound < LIMIT
    for q in RIGHT:
        p = (input_mass*(q//2)+LIMIT*q)//R
        numerator = (q//2)*p+p+q//2
        assert numerator < 2**63
        v = (numerator+LIMIT*q)//R
        assert v < q
    mass = sum(q//2 for q in RIGHT)
    max_weight = int(mu*UNIT/(M*min(RIGHT)))+1
    low = mass*max_weight+UNIT
    h = int(mu*lift)+2
    assert max_weight < LIMIT and low < 2**63
    assert alpha*(1 << 31)+(low+65535)//65536 < 2**63
    assert alpha*(int(mu/M)+1)+h < LIMIT
    error = F(mass, 2*UNIT)+F(alpha, 2*R)+mu/(LOW-1)
    assert error < F(1, 2*DRAW)
    # Every final paired product uses one data value plus one centered weight.
    largest = max(FIXED)
    adjusted = RIGHT[0]//2+3*RIGHT[0]
    assert max(largest//2, h, adjusted) + largest//2 < LIMIT
    assert largest//2+2*h < R
    assert mass+3*RIGHT[0] < R
    print("Mass into p, |p|, |psi|, low, |h|, projection error",
          input_mass, p_bound, max_weight, low, h, float(error))
    print("Adjusted word, exit mass, paired headroom",
          adjusted, mass+3*RIGHT[0], LIMIT-adjusted-largest//2)
    return upper, alpha, h


def adjust(words):
    correction = center(sum(words), 8)
    assert abs(correction) <= 3
    return [words[0]-correction*RIGHT[0], *words[1:]], correction


def project(words, base, a, draw):
    alpha = center(sum(words), M)
    slope = nearest(a*T*R, base*M)
    whole = nearest(slope, R)
    fraction = slope-whole*R
    psi = [nearest(-a*part*UNIT, base*M) for part in PARTS]
    assert max(map(abs, psi)) < LIMIT and -LIMIT <= fraction < LIMIT
    residual = dot(psi, words)
    extra = (residual+draw)//65536
    h = alpha*whole+(alpha*fraction+extra)//R
    exact = (alpha*T-dot(words, PARTS))//M
    assert (alpha*T-dot(words, PARTS)) == M*exact
    scaled = alpha*slope*65536+residual
    assert abs(scaled*base-a*exact*UNIT)*(2*DRAW) < base*UNIT
    assert h == (scaled+draw)//UNIT
    return exact, alpha, h


def emission(v, h, previous, a, base):
    words = []
    for q, part, value in zip(RIGHT, PARTS, v, strict=True):
        weights = [center(8*a*R*pow(M, -1, q), q), center(8*R*base*pow(part, -1, q), q),
                   center(-8*R*pow(part, -1, q), q)]
        numerator = paired([h, previous], weights[1:])+value*weights[0]
        assert numerator == dot(weights, (value, h, previous))
        x = mont(numerator, q)
        assert abs(x) < q
        words.append(center(x, q))
    return words


def step(x, base, fields, a, rng, counts, max_alpha, max_h):
    modulus = base**len(x)+1
    s = prod(fields)
    c = convolve(square(x), x)
    assert c == multiply(multiply(x, x), x)
    assert gcd(s*T, modulus) == 1
    k = auxiliary(c, base, modulus, fields, s)
    target = [v-h for v, h in zip(c, apply_h(k, base), strict=True)]
    p_rows = []
    for kval in k:
        u = [center(kval*pow(s//q, -1, q), q) for q in fields]
        assert dot(u, [s//q for q in fields]) == kval
        row = []
        for q, part in zip(RIGHT, PARTS, strict=True):
            factor = R**2*M*pow(s*part, -1, q)
            weights = [center(factor*(s//r), q) for r in fields]
            numerator = paired(u[:-1], weights[:-1])+u[-1]*weights[-1]
            assert numerator == dot(u, weights)
            row.append(mont(numerator, q))
        p_rows.append(row)
    lifted = []
    for i, row in enumerate(p_rows):
        v = []
        for j, (q, part) in enumerate(zip(RIGHT, PARTS, strict=True)):
            previous = p_rows[i-1][j] if i else -p_rows[-1][j]
            t = center(-R*M*c[i]*pow(s*part, -1, q), q)
            numerator = center(base, q)*row[j]-previous+t
            value = mont(numerator, q)
            if i == 0 and j == 0:
                damaged = mont(numerator+2*previous, q)
                assert (damaged-value) % q != 0
                counts["bad wrap"] += 1
            assert abs(value) < q
            v.append(center(value, q))
        draw = (2*rng.randrange(DRAW)+1)*(UNIT//(2*DRAW))
        exact, alpha, h = project(v, base, a, draw)
        assert s*exact == target[i] and abs(alpha) <= max_alpha and abs(h) <= max_h
        if alpha < 0:
            wrong = ((alpha % M)*T-dot(v, PARTS))//M
            assert wrong-exact == T
            counts["unsigned lift"] += 1
        lifted.append((exact, v, h))

    out = []
    for (d, v, h), previous in zip(lifted, shift([entry[2] for entry in lifted]), strict=True):
        digit = a*d-base*h+previous
        assert abs(digit) <= base
        words = emission(v, h, previous, a, base)
        assert words == [center(-8*digit*pow(p, -1, q), q)
                         for p, q in zip(PARTS, RIGHT, strict=True)]
        adjusted, correction = adjust(words)
        counts["adjustments"] += int(correction != 0)
        assert dot(adjusted, PARTS) == -8*digit
        assert (dot(words, PARTS) == -8*digit) == (correction == 0)
        for q in fields:
            weights = [center(-R*p*pow(8, -1, q), q) for p in PARTS]
            image = mont(paired(adjusted, weights), q)
            assert abs(image) < q and (image-digit) % q == 0
            counts["S outputs"] += 1
        out.append(digit)
        counts["coefficients"] += 1
    y = evaluate(out, base, modulus)
    assert y*s % modulus == a*pow(evaluate(x, base, modulus), 3, modulus) % modulus
    counts["steps"] += 1
    return out


def boundaries(base, max_alpha, max_h):
    cases = 0
    for d, a, draw in product((0, 1, -1, 41*T//100, -41*T//100),
                              (1, 3, 9), (UNIT//(2*DRAW), UNIT-UNIT//(2*DRAW))):
        v = [center(-M*d*pow(p, -1, q), q) for p, q in zip(PARTS, RIGHT, strict=True)]
        exact, alpha, h = project(v, base, a, draw)
        assert exact == d and abs(alpha) <= max_alpha and abs(h) <= max_h
        for previous in (-max_h, max_h):
            e = a*d-base*h+previous
            assert abs(e) <= base
            words = emission(v, h, previous, a, base)
            adjusted, _ = adjust(words)
            assert dot(adjusted, PARTS) == -8*e
            cases += 1
    # Opposite almost-half words produce every possible adjustment.
    for ell in range(-3, 4):
        sign = 1 if ell > 0 else -1
        words = [sign*(q//2) if i < 2*abs(ell) else 0 for i, q in enumerate(RIGHT)]
        words[-1] -= center(sum(words)-ell, 8)
        if abs(words[-1]) > RIGHT[-1]//2:
            words[-1] -= sign*8
        adjusted, correction = adjust(words)
        assert correction == ell
        value = dot(adjusted, PARTS)
        assert value % 8 == 0 and abs(value) <= 8*base
        assert dot(words, PARTS)-value == ell*T
    print("Boundary emissions, manufactured corrections", cases, list(range(-3, 4)))


def main():
    upper, max_alpha, max_h = bounds()
    rng = Random(20261223151)
    counts = Counter()
    for plan in (first(), second()):
        base = plan.radix
        rotations = tuple(q for q in VARIABLE if base % q == 0)
        fields = rotations+EXTRA
        assert len(rotations) == 5 and base <= upper
        assert prod(fields)*T >= RATIO*prod(SMALL)*base**2
        assert all(pow(base, N, q) != q-1 for q in fields+RIGHT)
        boundaries(base, max_alpha, max_h)
        for n in (2, 8, 16, 32):
            modulus = base**n+1
            for trits in ((0, 1, 2), (2, 1, 0), (1, 0, 2), (2, 2, 2)):
                initial = rng.randrange(1, modulus)
                x = encode(initial, base, n)
                ref = initial
                for t in trits:
                    x = step(x, base, fields, 3**t, rng, counts, max_alpha, max_h)
                    ref = pow(ref, 3, modulus)*3**t % modulus
                reset = pow(prod(fields), (3**len(trits)-1)//2, modulus)
                assert evaluate(x, base, modulus)*reset % modulus == ref
                assert evaluate(x, base, modulus)*(reset+1) % modulus != ref
                counts["reset faults"] += 1
    assert all(counts[k] for k in ("adjustments", "unsigned lift", "bad wrap", "reset faults"))
    print("Short rings", dict(counts))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable integer checks")
    main()
