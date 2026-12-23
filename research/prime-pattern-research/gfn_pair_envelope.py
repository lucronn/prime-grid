"""Parity-free lift and conditional delivery bounds for signed GFN squaring."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import exp, factorial, prod
from random import Random

from gfn_dither import (DELTA, HIGH, LOW, N, SCALE, SPLIT, TABLE, UNIT,
                        center, dot, nearest, projection, shift, square, value)
from gfn_oriented import R, largest
from gfn_phase_transfer import budget, build, four

FIELDS = largest(11, (2*R+6)//7, N)
Q = prod(FIELDS)
COFACTORS = tuple(Q//q for q in FIELDS)
GUARD = F(495, 1000)
MIN_BASE, MAX_BASE = LOW << 8, HIGH << 8
SMALL, LARGE = MIN_BASE**4, MAX_BASE**4
SPAN_RISK = F(2, 10**11)
INFLATION = D("1.00000002")


def exponential_lower(x, degree):
    """Finite lower sum of exp(x) at a nonnegative rational x."""
    assert x >= 0
    return sum(x**k/factorial(k) for k in range(degree+1))


def envelope():
    delta = DELTA+F(64002, SMALL)
    limit = 1+delta
    assert delta < F(1, 2*TABLE)
    mean = 2*limit/TABLE+F(1, TABLE**2)
    second = F(1, 4)+F(1, TABLE**2)+limit**2/TABLE
    incoming = N*(2*limit/SMALL+F(1, SMALL**2))
    variance = 2*N*second**2
    bound = 2*(limit**2+mean)
    distance = GUARD*F(Q, LARGE**2)-2*limit**2-N*mean-incoming
    exponent = distance**2/(2*variance+2*bound*distance/3)
    assert distance > 5356 and exponent > F(5397, 100)
    slots = 2*N*((1 << 20)+683)
    assert slots/exponential_lower(F(5397, 100), 100) < SPAN_RISK
    print("T, exponent, modeled union per span", float(distance), float(exponent),
          slots*exp(-float(exponent)))

    # Exact Poisson upper bounds via integrating t^(r-1) exp(-t)/(r-1)!.
    first, second = budget.recovery.pool.ONE, budget.recovery.pool.TWO
    # The max over the two delivery laws includes the scaled first law.
    # Its incident-bearing probability and factorial allowance cover both.
    assert first > second > 0
    old = F(first)**3/6
    for lam, r in ((F(first), 3), (F(second), 2)):
        tail = sum((-1)**k*lam**(r+k)/((r+k)*factorial(k)*factorial(r-1))
                   for k in range(3))
        assert tail+SPAN_RISK < old
        print("Hardware mean, tail with guard, headroom", float(lam),
              float(tail+SPAN_RISK), float(old-tail-SPAN_RISK))
    larger = F(first)*F(INFLATION)
    assert (larger-F(first))*(1-larger) > SPAN_RISK


def small_envelopes():
    # Scale the two possible normalized digits by c, with perturbation ±1/c.
    c, draws = 32, 8
    supports = []
    for x in range(-1, c):
        choices = []
        for u in range(draws):
            y = x+u*(c//draws)
            choices.append({x-c*((y+e)//c) for e in (-1, 0, 1)})
        assert sum(len(a) > 1 for a in choices) <= 1
        supports.append(choices)
    count = 0
    m = F(c+1, c)
    for left, right, sign in product(supports, supports, (-1, 1)):
        highs = [max(sign*x*y for x, y in product(a, b))
                 for a, b in product(left, right)]
        assert abs(F(sum(highs), c**2*draws**2)) <= 2*m/draws+F(1, draws**2)
        moment = F(sum(x*x for x in highs), c**4*draws**2)
        assert moment <= (F(1, 4)+F(1, draws**2)+m*m/draws)**2
        count += 1
    print("Exact signed digit pairs, draw pairs", count, count*draws**2)


def word_bounds():
    assert 7*max(FIELDS) < 2*R
    assert 10953*LARGE**2 < Q < 21216*SMALL**2
    assert prod(FIELDS[-6:]) > 2*(LARGE*(1+DELTA)+64002)
    assert 3*Q+SMALL < 64000*SMALL*(SMALL-1)
    raw = [(q*R+q*q)//(2*R) for q in FIELDS]
    total = sum(F(t, q) for t, q in zip(raw, FIELDS, strict=True))
    mass = sum(raw)+7
    assert total < 7 and mass < 8_094_000_000 and F(mass, SCALE) < DELTA
    assert max(raw)+max(max(FIELDS)//2, UNIT//2+1) < R//2
    assert 6*max(raw)**2 < 1 << 63
    ceiling = 64000*UNIT
    assert ceiling/min(FIELDS)+1 < UNIT//2048
    # Quantization of each high word costs at most one unit. Add half
    # of the denominator before truncating for nearest-integer decoding.
    top = 7*ceiling+mass
    biased = top+ceiling//2+SPLIT
    error = F(mass+SPLIT+2, 10953*UNIT)+F(biased, 1 << 57)
    assert error < F(1, 2)-GUARD and total+error < F(15, 2)
    assert biased < 1 << 55 and nearest(1 << 56, 10953*UNIT) < R//2
    high = mass*(UNIT//2+1)+top+7*ceiling+UNIT+mass
    assert high < 1 << 63 and mass*SPLIT < 1 << 63
    correction = high//UNIT+1
    quotients = []
    for t, q in zip(raw, FIELDS, strict=True):
        numerator = mass*(q//2)+correction
        assert numerator < 1 << 63
        z = (numerator+R//2*q)//R
        assert z < R//2
        output = t*(q//2)+z*(q//2+1)
        assert output < min(1 << 63, R//2*q)
        quotients.append(z)
    print("Weight mass, sum of ratios, lift error, correction, peak |z|",
          mass, float(total), float(error), correction, max(quotients))


def montgomery(x, q):
    low = center(x*(2-q), R)
    result = (x >> 32)-((low*q) >> 32)
    assert result*R == x-low*q
    return result


class SignedCarry:
    """Model the signed output of the folded square and the next residue words."""

    def __init__(self, radix, multiplier):
        self.radix = radix
        self.a = multiplier
        scaled = [multiplier*x for x in (*COFACTORS, Q)]
        self.whole = [nearest(x, radix) for x in scaled]
        self.fraction = [projection(center(x, radix), radix) for x in scaled]
        self.slope = [projection(x, radix**2) for x in scaled]
        self.high = [h for h, _ in self.slope]
        self.reciprocal = nearest(1 << 56, self.high[-1])
        self.rows = [[center(x, q) for x in self.whole] for q in FIELDS]
        self.weights = [center(R**6*pow(m*(N//2), -1, q), q)
                        for m, q in zip(COFACTORS, FIELDS, strict=True)]
        self.raw = [center(self.a*m*pow(R, -1, q), q)
                    for m, q in zip(COFACTORS, FIELDS, strict=True)]
        self.scale = [(N//2)*pow(R, -5, q) % q for q in FIELDS]

    def lift(self, coefficient, signs):
        words = []
        for j, q in enumerate(FIELDS):
            word = coefficient*self.scale[j] % q
            if signs >> j & 1:
                word -= q
            words.append(montgomery(word*self.weights[j], q))
        top = dot(words, self.high[:-1])+self.high[-1]//2
        h = ((top >> 24)*self.reciprocal) >> 32
        assert abs(h) <= 7
        return [*words, -h]

    def step(self, digits, draws, rng):
        c = square(digits)
        assert max(map(abs, c)) < GUARD*Q
        vectors = [self.lift(x, rng.getrandbits(11)) for x in c]
        slopes = [dot(t, [h*SPLIT+l for h, l in self.slope]) for t in vectors]
        quotients, residues = [], []
        for t, previous, u in zip(vectors, shift(slopes), draws, strict=True):
            remainder = dot(t, [h*SPLIT+l for h, l in self.fraction])
            adjustment = (previous+remainder+u*(SCALE//TABLE))//SCALE
            quotients.append(dot(t, self.whole)+adjustment)
            residues.append([montgomery(dot(t, row)+adjustment, q)
                             for row, q in zip(self.rows, FIELDS, strict=True)])
        digits = [self.a*x+prev-self.radix*z
                  for x, prev, z in zip(c, shift(quotients), quotients, strict=True)]
        denominator = self.radix**2*TABLE
        for i, digit in enumerate(digits):
            before = 1 if i else -1
            target = (self.a*(c[i]*self.radix+before*c[i-1])*TABLE
                      +draws[i]*self.radix**2)
            residual = target-quotients[i]*denominator
            assert -denominator < (residual << 19) < (denominator << 19)+denominator
            assert abs(digit) <= self.radix*(1+DELTA)+64002
            for j, q in enumerate(FIELDS):
                out = montgomery(vectors[i][j]*self.raw[j]
                                 +residues[i][j]*center(-self.radix, q)
                                 +before*residues[i-1][j], q)
                assert -q < out < q and (out*R**2-digit) % q == 0
        return digits


def carry_controls():
    rng = Random(20261221095)
    lifts = steps = 0
    limit = int(GUARD*Q)
    for b in (MIN_BASE, 16*four.ENDS[-1], 2*four.disjoint.RANKS[-1], MAX_BASE):
        radix = b**4
        plans = {a: SignedCarry(radix, a) for a in (1, 3)}
        for plan in plans.values():
            edges = [0, 1, -1, limit, -limit, limit-1, 1-limit]
            for x in edges+[rng.randint(-limit, limit) for _ in range(1024)]:
                for signs in (0, 2047, rng.getrandbits(11)):
                    t = plan.lift(x, signs)
                    assert dot(t, (*COFACTORS, Q)) == x
                    lifts += 1
            assert plan.lift(Q, 0) == plan.lift(0, 0)
            damaged = plan.lift(1, 0)
            damaged[0] += 1
            assert dot(damaged, (*COFACTORS, Q)) != 1
        for n in (2, 4, 8, 16):
            for initial in ([-1]+[0]*(n-1), [radix//2]*n,
                            [rng.randrange(radix) for _ in range(n)]):
                draws = [rng.randrange(TABLE) for _ in range(n)]
                g = [(x*TABLE+u*radix)//(radix*TABLE)
                     for x, u in zip(initial, draws, strict=True)]
                digits = [x-radix*z+prev for x, z, prev in zip(initial, g, shift(g), strict=True)]
                target = value(initial, radix)
                for a in (1, 3, 3, 1)*4:
                    digits = plans[a].step(digits, draws, rng)
                    target = a*target**2 % (radix**n+1)
                    assert value(digits, radix) == target
                    steps += 1
    # Use just the top bit of each draw. After observing the draws set both
    # members of a pair i,n-1-i to C/2 if both draws are below 1/2, else zero.
    # All exact floors vanish, and these pairs add with positive sign.
    both_low = rng.getrandbits(N//2) & rng.getrandbits(N//2)
    adversarial = 2*both_low.bit_count()*(LARGE//2)**2
    assert adversarial > Q
    print("Lifts, connected steps, adaptive coefficient/Q", lifts, steps, adversarial/Q)


def quotas():
    recovery = budget.recovery
    with redirect_stdout(None):
        fees = budget.carry.prices()
    for shift, endpoints, supply in ((1, four.disjoint.RANKS, budget.FULL),
                                     (4, four.ENDS, four.PLAN)):
        widths = [budget.carry.HEIGHT-1-budget.order.length(d << shift) for d in endpoints]
        for density in (D(1), D(".99")):
            with redirect_stdout(None):
                plan = build(shift, density, fees)
            score, _, caps, _, _, fill, gross = budget.cycle(
                plan.n, density, widths, plan.old_price, supply)
            assert caps[0] == plan.retries
            p = budget.models.prime_rate(density)
            delivered, _ = recovery.delivery(plan.n, p, fill, gross, recovery.PAIRED,
                                             caps, scale=INFLATION)
            updated = delivered-recovery.RESIDUAL-budget.TAIL-D("1e-19")
            assert budget.FLOOR <= updated <= score
            print("Shift, density, jobs, new score, margin, score loss", shift, density,
                  plan.n, round(updated, 15), float(updated-budget.FLOOR), float(score-updated))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions for the lift checks")
    with localcontext() as context:
        context.prec = 60
        envelope()
        small_envelopes()
        word_bounds()
        carry_controls()
        quotas()
