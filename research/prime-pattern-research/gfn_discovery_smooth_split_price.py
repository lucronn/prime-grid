"""Exact scaled carry identities and operation-price sensitivity for mixed radices."""

from collections import Counter
from math import prod
from random import Random

from gfn_discovery_odd_fifteen import mul, power
from gfn_discovery_odd_price import carry
from gfn_discovery_odd_twist import root
from gfn_discovery_smooth_hermite import METHODS, best_plan
from gfn_discovery_smooth_joint import FIELDS, GROUP
from gfn_discovery_smooth_quadratic_cost import H, R, Count, campaign, prices
from gfn_discovery_smooth_square import bases, direct, errors, generator, matrices, multiplier, twist
from gfn_discovery_smooth_twist import FACTORS, K


FIRST, SECOND = FIELDS[:8], FIELDS[8:]
S, T = prod(FIRST), prod(SECOND)


def divide(pair, t, frequency, p):
    """Multiply by the fixed inverse of t-frequency using three scalar products."""
    x, y = pair
    real, imag = frequency
    a, b = t-real, imag
    inverse = pow(a*a+3*b*b, -1, p)
    u, v = a*inverse % p, b*inverse % p
    if not b:
        assert y == 0
        return u*x % p, 0
    shared = u*(x+y)
    result = (shared-(u+3*v)*y) % p, (shared+(v-u)*x) % p
    assert mul(result, (a, -b), p) == pair
    return result


def difference(row, radices):
    """Apply the integral carry matrix, with a negative wrap at position zero."""
    return [radix*row[i]-(row[i-1] if i else -row[-1]) for i, radix in enumerate(radices)]


def solve(coefficients, weights, radices, p):
    # Evaluating Hk=c over the integers gives (1+W_m)k_last = sum W_i*c_i.
    total = sum(w*x for w, x in zip(weights, coefficients))
    row = [0]*len(coefficients)
    row[-1] = total*pow(1+weights[-1], -1, p) % p
    for i in range(len(row)-1, 0, -1):
        row[i-1] = (radices[i]*row[i]-coefficients[i]) % p
    assert [x % p for x in difference(row, radices)] == [x % p for x in coefficients]
    return row


def check_spectrum(coefficients, solution, phase, base, gap, r, h, p):
    t = pow(base, (1 << gap)*pow(r, -1, p-1), p)
    w = [twist(row, r, p) for row in phase]
    shifted = w[1:]+[w[0]]
    forward, _ = matrices(r, h, p)

    def spectrum(values, scales):
        row = [x*y % p for x, y in zip(values, scales, strict=True)]
        return [tuple(sum(a*b for a, b in zip(axis, row)) % p for axis in pair)
                for pair in forward]

    original = spectrum(coefficients, w)
    expected = spectrum(solution, shifted)
    for pair, result, (real, imag) in zip(original, expected, forward, strict=True):
        frequency = real[1], imag[1]
        assert divide(pair, t, frequency, p) == result
    assert spectrum(solution, w) != expected
    return len(expected)


def centered(x, p):
    return (x+p//2) % p-p//2


def reduced(base, powers, r, h, gap, rng, totals):
    m = r*h
    weights = [prod(q**(-(-(i*(e << gap))//r)) for q, e in zip(FACTORS, powers))
               for i in range(m+1)]
    modulus = 1+weights[-1]
    assert modulus == base**(h << gap)+1
    radices = [b//a for a, b in zip(weights, weights[1:])]
    phase = [errors(r, powers, gap, i) for i in range(m)]
    factors = [[multiplier(a, b, r) for b in phase] for a in phase]
    digits = [rng.randint(-(v//2), v//2) for v in radices]
    square, parity = direct(digits, factors)
    assert 100*max(map(abs, square)) < 99*S*T

    def evaluate(row):
        return sum(w*x for w, x in zip(weights, row)) % modulus

    z = evaluate(digits)*pow(S, -1, modulus) % modulus
    assert evaluate(square) == (S*z)**2 % modulus
    lift = [0]*m
    for p in FIRST:
        solution = solve(square, weights, radices, p)
        totals["small frequencies"] += check_spectrum(square, solution, phase, base, gap, r, h, p)
        totals["bad shifts"] += 1
        cofactor = S//p
        inverse = pow(cofactor, -1, p)
        for i, x in enumerate(solution):
            lift[i] += cofactor*centered(x*inverse, p)
    numerator = [x-y for x, y in zip(square, difference(lift, radices))]
    assert all(x % S == 0 for x in numerator)
    divided = [x//S for x in numerator]
    assert evaluate(divided) == S*z*z % modulus

    # A second CRT sum recovers d up to a multiple of T. Use exact fractions
    # for this check, leaving finite-precision projections out of the price gate.
    partial = [0]*m
    for p in SECOND:
        cofactor = T//p
        inverse = pow(S*cofactor, -1, p)
        projected = [x*inverse % p for x in lift]
        correction = difference(projected, radices)
        for i, x in enumerate(square):
            v = centered(x*inverse-correction[i], p)
            assert (divided[i]-cofactor*v) % p == 0
            partial[i] += cofactor*v
    for i, (x, y) in enumerate(zip(divided, partial)):
        parity_bit = (parity[i]+radices[i]*lift[i]+lift[i-1]+y) % 2
        near = (-S*y-radices[i]*lift[i])//(S*T)
        offset = near+(parity_bit-near) % 2
        assert x == y+offset*T
        totals["exact lifts"] += 1
    for scalar in (1, 3):
        quotient = [(scalar*x+v//2)//v for x, v in zip(divided, radices)]
        output = [scalar*x-y for x, y in zip(divided, difference(quotient, radices))]
        assert all(16*abs(x) <= 9*v for x, v in zip(output, radices))
        assert evaluate(output) == scalar*S*z*z % modulus
        totals["scaled updates"] += 1


def physical(base, powers, rng, totals):
    m = R*H
    positions = [0, R-1, R, m-1]+[rng.randrange(m) for _ in range(28)]
    for p in FIELDS:
        z = generator(R, p)
        omega = root(2*H, p)
        t = pow(base, (1 << (K-2))*pow(R, -1, p-1), p)
        assert (pow(t, m, p)+1) % p
        for j in positions:
            w = twist(errors(R, powers, K-2, j), R, p)
            after = twist(errors(R, powers, K-2, (j+1) % m), R, p)
            radix = 1
            for q, e in zip(FACTORS, powers):
                b = e << (K-2)
                jump = (-j*b)//R - (-(j+1)*b)//R
                radix = radix*pow(q, jump, p) % p
            assert w*radix % p == t*after % p
            k = 0 if j == 0 else rng.randrange(1, R)
            frequency = mul((pow(omega, 2*rng.randrange(H)+1, p), 0), power(z, k, p), p)
            a = mul((radix*w, 0), power(frequency, j, p), p)
            b = mul((after if j+1 < m else -after, 0), power(frequency, (j+1) % m, p), p)
            row = tuple((x-y) % p for x, y in zip(a, b))
            actual = divide(row, t, frequency, p)
            assert actual == mul((after, 0), power(frequency, j, p), p)
            totals["physical probes"] += 1
            totals["wrong physical shifts"] += actual != mul((w, 0), power(frequency, j, p), p)


def checks():
    assert (len(FIRST), len(SECOND)) == (8, 6)
    assert all((p-1) % (2 << K) for p in FIELDS)
    totals = Counter()
    rng = Random(20261221988)
    samples = list(bases())
    for base, powers in samples:
        physical(base, powers, rng, totals)
    for r, gap in ((15, 1), (105, 4)):
        for h in (1, 2):
            for base, powers in samples:
                reduced(base, powers, r, h, gap, rng, totals)
            matrices.cache_clear()
    print("Division and scale checks", dict(totals))


PAIRS = len(FIRST)*H*((R-1)//2)
DIVISION = Count(len(FIRST)*H+3*PAIRS, 3*PAIRS)
OUTER_DC = Count(0, sum(R-R//q for q in GROUP))
SPLIT_WIDE = 7+7+6*4+8*4+2+12+15
SPLIT_ORDINARY = 2*(6+6+14)
SPLIT_SUMS = 14+6*8+8*6+14*2


def split_price(wide, fee, maps, variant):
    dense = carry(14, wide)+238*fee
    assert dense == 171*wide+57+238*fee
    split = SPLIT_WIDE*wide+SPLIT_ORDINARY+SPLIT_SUMS*fee
    # Remove the old twist once, then choose its replacement.
    weight = {"free": 0, "division": 0, "twist": wide, "unweight": 3, "both": 6}[variant]
    delta = (split-dense+14*(weight-wide))*R*H
    if variant != "free":
        delta += DIVISION.cost(fee)
    amount = prices(wide, fee, maps)[0]
    return campaign(wide, fee, amount+delta)


def break_even(wide, variant):
    # Find the exact map at the crossing by reselecting after each fixed-map solve.
    def plan(fee):
        return best_plan(fee, METHODS, True)[1]+OUTER_DC

    maps = plan(.25)
    for _ in range(10):
        low, high = .25, .5
        for _ in range(36):
            fee = (low+high)/2
            if split_price(wide, fee, maps, variant)[2] < 0:
                low = fee
            else:
                high = fee
        selected = plan(high)
        if maps == selected:
            assert abs(split_price(wide, high, maps, variant)[2]) < .00001
            for offset in (-.00001, .00001):
                fee = high+offset
                assert split_price(wide, fee, plan(fee), variant)[2]*offset > 0
            return high, maps
        maps = selected
    raise AssertionError("No stable map near the crossing")


def report():
    print("Wide, ordinary, sums, division", SPLIT_WIDE, SPLIT_ORDINARY, SPLIT_SUMS, DIVISION)
    for fee in (.5, .25):
        _, count = best_plan(fee, METHODS, True)
        for wide in (2, 1):
            for outer in (False, True):
                maps = count+OUTER_DC if outer else count
                for name in ("free", "division", "twist", "unweight", "both"):
                    _, fixed, best, other, depth = split_price(wide, fee, maps, name)
                    print(fee, wide, outer, name, round(fixed, 3), round(best, 3),
                          round(other, 3), round(depth, 6))
    for wide in (2, 1):
        for name in ("unweight", "both"):
            print("Break-even", wide, name, *break_even(wide, name))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the carry checks")
    checks()
    report()
