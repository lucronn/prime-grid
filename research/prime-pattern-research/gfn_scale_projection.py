"""Test a single signed slope word and the directional error budgets at the real radices."""

from fractions import Fraction as F
from itertools import product
from math import factorial
from random import Random

from gfn_pair_envelope import (COFACTORS, FIELDS, GUARD, LARGE, MAX_BASE, MIN_BASE, N, Q, R,
                               SCALE, SMALL, SPAN_RISK, SPLIT, TABLE, UNIT, SignedCarry,
                               center, dot, four, montgomery, nearest, shift, square, value)
from gfn_packing_floor import paired_counts

LIMITS = [(q*R+q*q)//(2*R) for q in FIELDS]
MASS = sum(LIMITS)+7
ROOT_TWO = F(1414213563, 10**9)
HALF_PLUS = F(500000001, 10**9)


def choose():
    def error(u):
        b = (1 << 60)+u*R
        return F(sum(t*abs(center(b, q))*m
                     for t, q, m in zip(LIMITS, FIELDS, COFACTORS, strict=True)), b*Q)
    best, u = min((error(i), i) for i in range(-4096, 4097))
    b = (1 << 60)+u*R
    print("Selected offset, denominator, worst normalized error", u, b, float(best))
    for i in (0, u):
        print("Offset and total scalar errors", i,
              *(float(total_error((1 << 60)+i*R, error(i), ratio)) for ratio in (11200, 21216)))
    assert total_error(1 << 60, error(0), 11200) > F(2, TABLE)
    return b, best


def total_error(b, relative, ratio):
    # .501 includes lazy words beyond the clean guard. Fractional row uses 54 bits.
    return (3*ratio*relative+F(501*b, 1000 << 77)+F(1, UNIT)
            + F(MASS, 2*SCALE)+F(1, 10**10))


def word_bounds(b, relative):
    weights = [nearest(b, q) for q in FIELDS]
    top = dot(weights, LIMITS)
    assert max(weights)+max(LIMITS) < 1 << 31
    assert 5*max(weights)**2 < 1 << 63 and 6*max(LIMITS)**2 < 1 << 63
    assert top+(1 << 59) < 1 << 63
    assert (top+(1 << 59)) >> 60 <= 7
    bias = relative+F(top*abs(b-(1 << 60)), b << 60)
    assert bias+GUARD < F(1, 2)
    limit = (1 << 59)+7*abs(b-(1 << 60))
    assert limit < F(501*b, 1000)
    factor = nearest(3*Q << 76, b*SMALL**2)
    assert factor < R and (limit//R+2)*factor < 1 << 63
    assert 10953*LARGE**2 < Q < 21216*SMALL**2
    assert total_error(b, relative, 11200) < F(2, TABLE)
    assert total_error(b, relative, 21216) < F(4, TABLE)
    assert F(3*Q, SMALL**2*(SMALL-1)) < F(1, 10**10)
    correction = MASS*(UNIT//2+1)+(limit*factor >> 46)+UNIT+MASS
    assert correction < 1 << 63 and MASS*SPLIT < 1 << 63
    bound = correction//UNIT+1
    for q, t in zip(FIELDS, LIMITS, strict=True):
        numerator = MASS*(q//2)+bound
        z = (numerator+(R//2)*q)//R
        assert numerator < 1 << 63 and z < R//2
        assert t*(q//2)+z*(q//2+1) < (R//2)*q
    print("Top, operand, lift bias, fraction correction, largest multiplier",
          top, max(weights)+max(LIMITS), float(bias), bound, factor)
    return weights


def bernstein(label, terms, threshold, variance, amplitude):
    exponent = threshold**2/(2*variance+2*amplitude*threshold/3)
    assert threshold > 0
    arg = F(int(10000*exponent), 10000)
    upper = terms/sum(arg**i/factorial(i) for i in range(121))
    print(label, "T, exponent, risk upper", float(threshold), float(exponent), float(upper))
    assert upper < SPAN_RISK


def scalar_moments(draws, width):
    p = F(width, draws)
    second = F(1, 4)+F(1, draws**2)
    root = HALF_PLUS if draws == TABLE else F(1, 2)+F(1, draws**2)
    assert root**2 >= second
    mean = F(1, draws**2)+2*p*root+4*p**2
    return mean, (second+2*p*(1+p)**2)**2


def scalar_risk():
    for ratio, width in ((10953, 2), (11200, 4)):
        mean, moment = scalar_moments(TABLE, width)
        radius = 1+F(width, TABLE)
        incoming = N*radius**2*(F(2, SMALL)+F(1, SMALL**2))
        assert incoming < F(1, 10**10)
        threshold = GUARD*ratio-2*radius**2-N*mean-incoming
        bernstein("Scalar "+str(width), 2*N*(N//2+683),
                  threshold, 2*N*moment, 2*(radius**2+mean))


def finite_draws():
    checked = 0
    for draws, width in product((8, 16), (1, 2)):
        mean, moment = scalar_moments(draws, width)
        choices = []
        for r in range(8):
            x = r*draws//8
            choices.append([set(x-draws*((2*(x+u)+e)//(2*draws))
                                for e in (1-2*width, 0, 2*width-1)) for u in range(draws)])
        for left, right, sign in product(choices, choices, (-1, 1)):
            maxima = [max(sign*a*b for a, b in product(x, y)) for x, y in product(left, right)]
            assert abs(sum(maxima)) <= mean*draws**4
            assert sum(z*z for z in maxima) <= moment*draws**6
            checked += len(maxima)
    print("Scalar pair controls", checked)


def gaussian(b, relative):
    gmin, gmax = 85236581, 88550909
    low = (3990142**2*gmin) << 9
    high = (4154375**2*gmax) << 9
    offset = 1 << 29
    average = sum(t*(F(1, 2)+abs(F(offset, q)-F(1, 2)))/2
                  for t, q in zip(LIMITS, FIELDS, strict=True))
    fraction = ROOT_TWO*gmax**2*(average+F(7, 2)+GUARD*offset/2)/(1 << 96)
    slope = ROOT_TWO*(3*F(Q, low**4)*relative+F(501*b, 1000 << 77)+F(1, UNIT))
    rotation = F(2*33000, 1 << 41)
    error = F(5, 10000)
    assert 3*GUARD*Q < 32999*low**4
    assert fraction+slope+rotation+F(1, 10**10) < error
    print("Gaussian fractional error, slope error, total incl rotation and tail",
          float(fraction), float(slope), float(fraction+slope+rotation+F(1, 10**10)))
    m = N//2
    radius = 1+error
    s = F(1, 4)+F(2, TABLE**2)
    assert HALF_PLUS**2 > s
    either = 2*error+F(1, TABLE)
    directional = error+F(1, TABLE)
    mean = F(2, TABLE**2)+4*directional*HALF_PLUS+3*either**2
    second = 2*s**2+4*either*s*(1+2*error+2*HALF_PLUS)+24*radius**4*either**2
    threshold = GUARD*Q/high**4-4*radius**2-m*mean-F(1, 10**10)
    bernstein("Gaussian", 4*m*(m+683), threshold, 2*m*second, 2*(2*radius**2+mean))
    # Balance five positive and five negative CRT weights. Any choice has h=0.
    v = min(FIELDS)//2
    ratios = sorted(F(v, q) for q in FIELDS)
    assert sum(ratios[-5:])-sum(ratios[:5]) < GUARD
    for d, g, a in product((3990142, 4154375), (gmin, gmax), (1, 3)):
        p = (d**4*g**4) << 18
        errors = [center((a*m) << 96, p) for m in COFACTORS]
        # For arbitrary integer rounding, each error differs by a multiple of p.
        best = min(sum(abs(center(e-f, p)) for e in errors) for f in errors)
        failure = F(v*g*g*best, p << 96)
        assert failure > F(4, 2*TABLE)
        print("Corner D, G, a, lower error on balanced signs", d, g, a, float(failure))


def gaussian_controls(b, weights):
    from gfn_gaussian_scale_radix import add, conjugate, mul, norm, radix_for

    rng = Random(20261221635)
    scale = 1 << 96
    checked = shifts = 0
    for d, point, a in product((3990142, 4154375), ((7178, 6085), (9230, 209)), (1, 3)):
        radix = radix_for(point, d, 9)
        h = tuple(-x for x in conjugate(mul(mul(point, point), mul(point, point))))
        p = (d**4*norm(point)**4) << 18
        assert mul(radix, h) == (p, 0)
        c = norm(point)*d*d << 9
        c = c*c
        assert norm(radix) == c*c
        plan = SignedCarry(c, a)
        factor = nearest(a*Q << 76, b*c*c)
        rotor = [nearest(x << 40, c*c) for x in conjugate(mul(radix, radix))]
        choices = []
        for offset in (0, 1 << 29):
            cols = [nearest(a*m*scale*q+offset*p, p*q)
                    for m, q in zip(COFACTORS, FIELDS, strict=True)]
            cols.append(nearest(a*Q*scale, p)+offset)
            score = GUARD*offset+sum(t*abs(F(a*m*scale, p)+F(offset, q)-col)
                                     for t, m, q, col in zip(LIMITS, COFACTORS, FIELDS, cols[:-1],
                                                              strict=True))
            choices.append((score, offset, cols))
        _, offset, cols = min(choices)
        shifts += bool(offset)
        whole = [nearest(z, scale) for z in cols]
        fractional = [center(z, scale) for z in cols]
        limit = int(GUARD*Q)
        for _ in range(64):
            x = [rng.randint(-limit, limit) for _ in range(4)]
            words = [plan.lift(z, rng.getrandbits(11)) for z in x]
            u = [dot(t, whole) for t in words[:2]]
            f = [dot(t, fractional) for t in words[:2]]
            prev = [slope_word(transfer(t, b, weights), factor) for t in words[2:]]
            rotated = mul(rotor, prev)
            draw = [rng.randrange(TABLE) for _ in range(2)]
            approx = add(mul(h, f), tuple(z << 26 for z in rotated))
            short = [(z+v*(scale//TABLE))//scale for z, v in zip(approx, draw, strict=True)]
            actual = add(mul(h, u), short)
            exact = mul(add(mul(radix, x[:2]), x[2:]), conjugate(mul(radix, radix)))
            for z, y, v in zip(actual, exact, draw, strict=True):
                residual = F(a*y, c**4)+F(v, TABLE)-z
                assert F(-1, 2000) < residual < 1+F(1, 2000)
                checked += 1
    print("Gaussian perturbed coordinates, shifted panels", checked, shifts)


def transfer(vector, b, weights):
    words = vector[:-1]
    top = dot(words, weights)
    h = (top+(1 << 59)) >> 60
    assert h == -vector[-1]
    return top-h*b


def slope_word(v, factor):
    high, low = divmod(v, R)
    scaled = high*factor+((low*factor) >> 32)
    assert -(1 << 63) <= scaled < 1 << 63
    result = scaled >> 14
    assert result == (v*factor) >> 46
    return result


def scalar_tests(b, weights):
    rng = Random(20261221634)
    count = steps = changed = ties = 0
    damage = [0, 0, 0]
    limit = int(GUARD*Q)
    for base in (MIN_BASE, 16*four.ENDS[-1], 2*four.disjoint.RANKS[-1], MAX_BASE):
        c = base**4
        plans = {a: SignedCarry(c, a) for a in (1, 3)}
        allowance = 2 if Q <= 11200*c*c else 4
        for a, plan in plans.items():
            factor = nearest(a*Q << 76, b*c*c)
            for sign in (1, -1):
                t = plan.lift(sign*c*c, 0)
                selected = slope_word(transfer(t, b, weights), factor)
                assert abs(selected-sign*a*UNIT)*TABLE < allowance*UNIT
                ties += selected//UNIT != sign*a
            edges = [0, 1, -1, limit, -limit, limit-1, 1-limit]
            for x in edges+[rng.randint(-limit, limit) for _ in range(128)]:
                for mask in (0, 2047, rng.getrandbits(11)):
                    t = plan.lift(x, mask)
                    v = transfer(t, b, weights)
                    assert dot(t, (*COFACTORS, Q)) == x
                    approx = slope_word(v, factor)
                    assert abs(approx*c*c-UNIT*a*x)*TABLE < allowance*UNIT*c*c
                    damage[0] += abs(2*approx*c*c-UNIT*a*x)*TABLE >= allowance*UNIT*c*c
                    damage[1] += abs(-approx*c*c-UNIT*a*x)*TABLE >= allowance*UNIT*c*c
                    damage[2] += dot(t, (*COFACTORS, Q))+Q != x
                    count += 1
        for n in (2, 4, 8, 16):
            for initial in ([-1]+[0]*(n-1), [c//2]*n, [rng.randrange(c) for _ in range(n)]):
                draws = [rng.randrange(TABLE) for _ in range(n)]
                digits = initial[:]
                target = value(initial, c)
                for a in (1, 3, 3, 1)*2:
                    plan = plans[a]
                    factor = nearest(a*Q << 76, b*c*c)
                    raw = square(digits)
                    assert max(map(abs, raw)) < GUARD*Q
                    vectors = [plan.lift(x, rng.getrandbits(11)) for x in raw]
                    slopes = [slope_word(v, factor) for v in shift([transfer(t, b, weights)
                                                                    for t in vectors])]
                    quotients = []
                    residues = []
                    for i, (t, prev) in enumerate(zip(vectors, slopes, strict=True)):
                        frac = dot(t, [hi*SPLIT+lo for hi, lo in plan.fraction])
                        adjust = (frac+prev*SPLIT+draws[i]*(SCALE//TABLE))//SCALE
                        z = dot(t, plan.whole)+adjust
                        quotients.append(z)
                        residues.append([montgomery(dot(t, row)+adjust, q)
                                         for row, q in zip(plan.rows, FIELDS, strict=True)])
                        exact = a*(raw[i]*c+(raw[i-1] if i else -raw[-1]))*TABLE+draws[i]*c*c
                        diff = exact-z*c*c*TABLE
                        assert -allowance*c*c < diff < (TABLE+allowance)*c*c
                        changed += diff < 0 or diff >= c*c*TABLE
                    digits = [a*x+prev-c*z for x, prev, z in zip(raw, shift(quotients), quotients,
                                                                  strict=True)]
                    for i, digit in enumerate(digits):
                        for j, q in enumerate(FIELDS):
                            prev = residues[i-1][j] if i else -residues[-1][j]
                            out = montgomery(vectors[i][j]*plan.raw[j]+residues[i][j]*center(-c, q)+prev, q)
                            assert -q < out < q and (out*R**2-digit) % q == 0
                    target = a*target**2 % (c**n+1)
                    assert value(digits, c) == target
                    steps += 1
    assert all(damage) and ties
    print("Lifts, steps, changed floors, changed ties, scale/sign/lift damage",
          count, steps, changed, ties, damage)


def price():
    old = paired_counts(11)[0]+3*11*20+F(13*11, 2)
    # Drop one paired dot, high slope's exceptional product and reciprocal.
    # Restore one half for h times u and three for the signed scale operation.
    new = old-12-3-1+1+3
    saved = 100*(1-new/old)
    print("Count, shortened, saving %, speedup", old, new, float(saved), float(old/new))
    assert saved > F(85, 100)
    print("Gaussian with four projections and two literal rotations",
          new+12+11*2*(3+3-2)//2, "halves per scalar before long correction")


def main():
    b, relative = choose()
    weights = word_bounds(b, relative)
    scalar_risk()
    finite_draws()
    gaussian(b, relative)
    gaussian_controls(b, weights)
    scalar_tests(b, weights)
    price()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    main()
