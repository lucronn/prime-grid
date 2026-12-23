"""Check twelve-field weighted Montgomery carry for a fifteen-term terminal."""

from fractions import Fraction
from math import gcd, isqrt, prod
from random import Random


R = 2**32
H = 2**17
N = 15*H
LIMIT = 1_103_626_241


def fields():
    primes = []
    for p in range(LIMIT, 1, -2*H):
        if p % 3 != 2 or p % 5 not in (1, 4):
            continue
        if p % 5 == 1 and pow(2, (p-1)//5, p) != 1:
            continue
        if all(p % j for j in range(3, isqrt(p)+1, 2)):
            primes.append(p)
            if len(primes) == 12:
                return primes
    raise ArithmeticError("insufficient fields")


def center(x, modulus):
    return (x + modulus//2) % modulus - modulus//2


def nearest(x, y):
    return (x + y//2)//y


def mont(x, p):
    assert -2**63 <= x < 2**63
    low = center((2-p)*x, R)
    assert (x - low*p) % R == 0
    return (x - low*p)//R


P = fields()
Q = prod(P)
M = [Q//p for p in P] + [Q]
ROOT = [pow(2, pow(15, -1, (p-1)//gcd(15, p-1)), p) for p in P]
BASE = 4_768_480_204_175
D = BASE**4
WEIGHT = [[pow(t, (-8*i) % 15, p) for t, p in zip(ROOT, P)] for i in range(15)]
RHO = [15*H * pow(R, -5, p) % p for p in P]
T = [(p*R+p*p)//(2*R) for p in P]
GUARD = 9*Q//10
MASS = sum(T) + 10
LOW = 2_176_510**2
HIGH = 2_234_380**2
DEN = 2**60 - 2_360_699*2**26
BETA = Fraction(502215, 1_000_000)
TIGHT = 9988*Q//10000
RECIPROCAL_ERROR = sum(Fraction(t*abs(center(DEN, p)), DEN*p) for t, p in zip(T, P))


def radices(d):
    return [d**4 << (((8*(i+1)+14)//15) - ((8*i+14)//15)) for i in range(15)]


def ranges():
    assert (BASE-2)**60 < 2**2527 <= BASE**60
    assert 2535*H >= 332_192_807
    assert all(pow(t, 15, p) == 2 for p, t in zip(P, ROOT))
    radix = radices(BASE)
    assert all(radix[i]*radix[i-1] >= 2*D**2 for i in range(15))
    assert 81*N*D**2 <= 64*GUARD
    assert 3*29*H + 1 < D//32
    print("Fields", P, "bound / Q", 81*N*D**2/(64*Q))
    slope = Fraction(3*Q, 2*D**2)
    error = slope*(Fraction(MASS, 2**60) + Fraction(1, 2**32))
    error += Fraction(1, 512) + Fraction(MASS, 2**43) + Fraction(2, 2**30)
    assert error < Fraction(1, 32)
    print("Projection error", float(error))
    for caps in (T, [(p+p//2)//2 for p in P]):
        mass = sum(caps) + 10
        total = sum(Fraction(t, p) for t, p in zip(caps, P))
        assert total + Fraction(mass, 2**60) < 10
        assert sum(t*nearest(2**59, p) for t, p in zip(caps, P)) < 2**63
        assert max(caps) + max(nearest(2**59, min(P)), 2**29) < 2**31
        assert mass*2**29 + mass + 2**54 < 2**63
        assert 2**31 * nearest(256*3*Q, 2*D**2) < 2**63
        assert mass*2048 < 2**63
        adjust = mass//2 + 2**23 + 3
        assert adjust + 2**30 < 3*2**31
        assert max(P)//2 + 2**30 < 2**31
        stages = []
        for t, p in zip(caps, P):
            numerator = (mass + 2**30)*(p//2) + 2*p
            quotient = (numerator + R//2*p)//R
            final = t*(p//2) + quotient*(p//2+1)
            assert numerator < 2**63 and quotient < 2**31
            assert final < R//2*p
            stages.append((numerator, quotient, (final + R//2*p)//R))
        print("Mass, adjustment, numerator, quotient, output", mass, adjust, *map(max, zip(*stages)))


def tight_ranges():
    error = RECIPROCAL_ERROR
    ratio = sum(Fraction(t, p) for t, p in zip(T, P))
    assert ratio < 8
    lift_error = error + 8*Fraction(2**60 - DEN, 2**60)
    assert Fraction(TIGHT, Q) + lift_error < 1
    assert sum(t*nearest(DEN, p) for t, p in zip(T, P)) < 2**63
    assert max(T)+max(nearest(DEN, min(P)), 2**29) < 2**31
    assert abs(8*2360699) < 2**31
    assert 4*DEN < 2**63
    assert MASS*2**19 < 2**63
    assert MASS*2**29 + 2**54 < 2**63
    scale_max = nearest(2**72*3*Q, DEN*2*LOW**8)
    assert nearest(scale_max, R) == 4
    eps = error*Fraction(3*Q, 2*LOW**8) + Fraction(2, 2**13)
    eps += Fraction(MASS, 2**51) + Fraction(3, 2**30)
    assert (Fraction(1, 2)+eps)*(1+Fraction(1, LOW**4)) + Fraction(3*29*H, LOW**4) < BETA
    assert 4*BETA**2*N*HIGH**8 < TIGHT
    print("Tight reciprocal, lift error, maximum K", float(error), float(lift_error), scale_max)
    print("Tight epsilon and worst fraction of Q", float(eps), float(4*BETA**2*N*HIGH**8/Q))
    for guard in (99*Q//100, TIGHT):
        largest = isqrt(isqrt(isqrt(guard*BETA.denominator**2//(4*N*BETA.numerator**2))))
        assert 4*BETA**2*N*largest**8 <= guard < 4*BETA**2*N*(largest+1)**8
        print("Greatest certified d for guard", guard/Q, largest)
    assert narrow_bound(LOW) < 1
    assert Fraction(2 + 3*29*H, LOW**4) < Fraction(1, 2**100)
    for d in (LOW, HIGH):
        beta = narrow_bound(d)
        worst = 4*beta**2*N*d**8
        assert worst < TIGHT
        print("One-word d, beta, fraction of Q", d, float(beta), float(worst/Q))


def narrow_bound(d):
    slope_error = RECIPROCAL_ERROR + Fraction(2**28, DEN)
    remainder = Fraction(1, 2**13) + Fraction(MASS, 2**51) + Fraction(3, 2**30)
    return Fraction(1, 2) + slope_error*Fraction(3*Q, 2*d**8) + remainder + Fraction(1, 2**100)


def slope_piece(predecessor, scale, direction, narrow):
    """The 33rd through 35th scale bits need only shifts and additions."""
    hi = nearest(scale, R)
    lo = scale - R*hi
    assert 0 <= hi <= 4 and -2**31 <= lo < 2**31
    signed = predecessor if narrow else nearest(predecessor, 2**29)
    x = direction*(signed << 29 if narrow else predecessor)
    high = (0, x, x << 1, x + (x << 1), x << 2)[hi]
    assert abs(signed) < 2**31 and abs(high) < 2**63
    return (high >> 10) + ((direction*signed*lo) >> 13)


def paired(inputs, weights):
    length = len(inputs)
    assert length == len(weights)
    result = inputs[-1]*weights[-1] if length % 2 else 0
    for j in range(0, length-1, 2):
        left = inputs[j] + weights[j+1]
        right = inputs[j+1] + weights[j]
        assert -2**31 <= left < 2**31 and -2**31 <= right < 2**31
        result += left*right - inputs[j]*inputs[j+1] - weights[j]*weights[j+1]
    assert result == sum(x*y for x, y in zip(inputs, weights))
    assert -2**63 <= result < 2**63
    return result


def plan(radix, multiplier, split):
    whole = [nearest(multiplier*m, radix) for m in M]
    frac = [nearest(2**30*split*(multiplier*m-a*radix), radix) for m, a in zip(M, whole)]
    high = [nearest(y, split) for y in frac]
    low = [y - split*x for x, y in zip(high, frac)]
    return whole, high, low


def replay(c, multiplier, mask, d, tight, narrow):
    bases = radices(d)
    denominator = DEN if tight else 2**59
    shift = 20 if tight else 12
    bound = BETA if tight else Fraction(9, 16)
    if narrow:
        bound = narrow_bound(d)
    words, slopes, raw_values = [], [], []
    bad_unweight = bad_phase = bad_high = 0
    for i, value in enumerate(c):
        assert abs(value) <= (TIGHT if tight else GUARD)
        lifted = []
        for j, p in enumerate(P):
            w = WEIGHT[i % 15][j]
            inverse = (value * RHO[j] * w) % p
            if (mask >> j) & 1:
                inverse -= p
            constant = center(R * pow(w*RHO[j]*M[j], -1, p), p)
            t = mont(inverse*constant, p)
            assert abs(t) <= T[j] and (t*M[j] - value) % p == 0
            bad_unweight += (t*w*M[j] - value) % p != 0
            lifted.append(t)
        total = paired(lifted, [nearest(denominator, p) for p in P])
        h = total//(2**60 if tight else 2**59)
        h += (value - sum(lifted) - h) % 2
        assert abs(h) <= 10
        lifted.append(-h)
        assert sum(x*y for x, y in zip(lifted, M)) == value
        residual = total - h*denominator
        assert abs(residual) < denominator
        slopes.append(nearest(residual, 2**29) if narrow else residual)
        words.append(lifted)
    quotients, carries = [], []
    for i, vector in enumerate(words):
        radix, prev = bases[i % 15], bases[(i-1) % 15]
        direction = 1 if i else -1
        whole, upper, lower = plan(radix, multiplier, 2**shift)
        if tight:
            scale = nearest(2**72*multiplier*Q, DEN*radix*prev)
            predecessor = slope_piece(slopes[i-1], scale, direction, narrow)
        else:
            scale = nearest(256*multiplier*Q, radix*prev)
            signed = nearest(slopes[i-1], 2**28)
            assert abs(signed) < 2**31
            predecessor = (direction*signed*scale) >> 9
        correction = (paired(vector, upper) + (paired(vector, lower) >> shift)
                      + predecessor + 2**29) >> 30
        z = sum(x*y for x, y in zip(vector, whole)) + correction
        target = multiplier*(c[i]*prev + direction*c[i-1])
        assert abs(z*radix*prev - target) <= bound*radix*prev
        high = nearest(correction, 2**31)
        low = correction - high*2**31
        assert abs(high) <= 2 and abs(low) <= 2**30
        row = []
        for j, p in enumerate(P):
            following = WEIGHT[(i+1) % 15][j]
            coefs = [center(following*x, p) for x in whole + [1]]
            numerator = paired(vector + [low], coefs)
            offset = center(high*2**31*following, p)
            y = mont(numerator + offset, p)
            assert (R*y - following*z) % p == 0 and abs(y) < 2**31
            bad_high += offset != 0
            bad_phase += (R*y - WEIGHT[i % 15][j]*z) % p != 0
            row.append(y)
        carries.append(row)
        quotients.append(z)
    for i, vector in enumerate(words):
        direction = 1 if i else -1
        digit = multiplier*c[i] - bases[i % 15]*quotients[i] + direction*quotients[i-1]
        assert abs(digit) <= bound*bases[i % 15]
        parity = (c[i] + quotients[i-1] + bases[i % 15]*quotients[i]) % 2
        assert parity == digit % 2
        for j, p in enumerate(P):
            w = WEIGHT[i % 15][j]
            diagonal = center(multiplier*w*M[j]*pow(R, -1, p), p)
            radix_weight = center(d**4*ROOT[j]**8, p)
            assert (bases[i % 15]*w - radix_weight*WEIGHT[(i+1) % 15][j]) % p == 0
            numerator = vector[j]*diagonal - radix_weight*carries[i][j] + direction*carries[i-1][j]
            out = mont(numerator, p)
            assert abs(out) < p and (out*R**2 - digit*w) % p == 0
        raw_values.append(digit)
    return raw_values, (bad_unweight, bad_phase, bad_high)


def fixtures(d, tight, narrow=False):
    bases = radices(d)
    guard = TIGHT if tight else GUARD
    rng = Random(202612220722)
    totals = [0, 0, 0]
    steps = 0
    for multiplier in (1, 3):
        aligned = []
        for i in range(30):
            radix = bases[i % 15]
            terms = [9*p//25 if center(multiplier*m, radix) >= 0 else -(9*p//25)
                     for p, m in zip(P, M)]
            aligned.append(center(sum(x*m for x, m in zip(terms, M)), Q))
        panels = [[c]*30 for c in (0, 1, -1, guard, -guard)]
        panels += [aligned, [rng.randint(-guard, guard) for _ in range(30)]]
        for panel in panels:
            for mask in (0, 4095, 1365):
                _, counts = replay(panel, multiplier, mask, d, tight, narrow)
                totals = [x+y for x, y in zip(totals, counts)]
                steps += 1
    assert min(totals) > 0
    print("Base, edge steps, words, bad recovery, phase, high correction", d, steps, steps*30*12, *totals)
    weights = [d**(4*i) << ((8*i+14)//15) for i in range(31)]
    modulus = weights[30] + 1
    digits = [rng.randint(-(radix//2), radix//2) for radix in bases*2]
    value = sum(x*y for x, y in zip(digits, weights)) % modulus
    for step, multiplier in enumerate((1, 3, 3, 1, 3, 1)):
        c = [0]*30
        for i, x in enumerate(digits):
            for j, y in enumerate(digits):
                pos = (i+j) % 30
                factor = weights[i]*weights[j]//(weights[pos]*(weights[30] if i+j >= 30 else 1))
                assert factor in (1, 2)
                c[pos] += x*y*factor*(1 if i+j < 30 else -1)
        digits, _ = replay(c, multiplier, 1365 if step % 2 else 2730, d, tight, narrow)
        value = multiplier*value**2 % modulus
        assert sum(x*y for x, y in zip(digits, weights)) % modulus == value
    print("Connected steps, words", 6, 6*30*12)


def prices():
    for w, base, reference in ((1, 1871708160, 2042757120), (2, 2160721920, 2383544320)):
        mapped = base + N*12*24*3//15
        for method, extra in (("explicit forward", 3*12*N), ("skip unit", 3*12*14*H),
                              ("unpaired", 12*w*N), ("paired", w*N)):
            price = mapped + extra
            print(w, method, price, 100*(1-price/reference), reference/price,
                  "headroom", (reference-price)/(N*12))


if __name__ == "__main__":
    ranges()
    tight_ranges()
    fixtures(BASE, False)
    fixtures(LOW, True)
    fixtures(HIGH, True)
    fixtures(LOW, True, True)
    fixtures(HIGH, True, True)
    prices()
