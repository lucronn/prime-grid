"""Bounds for false hits on the wide-start, 25-bit norm panel."""

from decimal import Decimal as D, ROUND_CEILING, localcontext
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, prod

from gfn_theta_line_lift_price import DAY, LOG_H, TARIFF, YEAR
from gfn_theta_line_linear import BITS, EXECUTION, FLOOR, rate


OLD = (7, 11, 19, 43, 67, 163)
SINGLE = (5, 7, 11, 13, 19, 29, 37, 43, 67, 163)
SMALL = (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)
N = 2**23
Y = 2**25
SHIFT = 112_000_000
STARTS = 171_700_000
T = STARTS - 128
ROOT = (BITS+1)//2
SLOPE = F(".0224")
LOG_LOW = F(".69314")
LOG_HIGH = F(".69315")
EXTRA = 1 + F(1, 2**128)
SCALE = 10**12


def up(x):
    return F(-(-x.numerator*SCALE//x.denominator), SCALE)


@cache
def log_upper(ratio):
    assert ratio >= 1
    power = ratio.numerator.bit_length() - ratio.denominator.bit_length()
    if 2**power > ratio:
        power -= 1
    x = ratio / 2**power
    assert 1 <= x < 2
    t = (x-1)/(x+1)
    series = sum(2*t**i/i for i in range(1, 24, 2))
    return up(power*LOG_HIGH + series + 2*t**25/(25*(1-t*t)))


def exp_upper(x):
    # Taylor through degree 16 on the fractional part, then square back.
    assert x >= 0
    levels = 0
    while x > 1:
        x /= 2
        levels += 1
    bound = up(sum(x**i/factorial(i) for i in range(17)) + F(2, factorial(17)))
    for _ in range(levels):
        bound = up(bound**2)
    return bound


def conductors(odds):
    for j in range(len(odds)+1):
        q = 8*prod(odds[:j])
        classes = prod((p-1)//2 for p in odds[:j])
        yield q, classes, (q-1).bit_length(), 2**(j+1)


@cache
def small_band(odds, left, count_integers):
    right = left+1
    bounds = []
    for q, classes, bits, index in conductors(odds):
        if bits < left:
            bounds.append(log_upper(F(right-bits, left-bits))/index)
        if count_integers:
            bounds.append(classes*(LOG_HIGH/q + F(1, 2**left)))
    return up(min(bounds))


def cumulative(odds, low, high, weighted, count_integers):
    """Upper integral against the global prime count plus its final endpoint."""
    assert 25 <= low < high and high > 96
    total = F(0)
    for v in range(low, 96):
        term = small_band(odds, v, count_integers)
        if weighted:
            term *= F(T, T-v-1)
        total += term
    left = max(low, 96)
    _, _, bits, index = list(conductors(odds))[-1]
    assert bits < left
    ratio = F(high-bits, left-bits)
    endpoint = 1/(index*LOG_LOW*(high-bits))
    if weighted:
        ratio *= F(T-left, T-high)
        total += F(T, index*(T-bits))*log_upper(ratio)
        endpoint *= F(T, T-high)
    else:
        total += log_upper(ratio)/index
    return up(total+endpoint)


def estimate(odds, count_integers):
    cuts = (25, 1000, 100000, T//3+1)
    products = [exp_upper(cumulative(odds, a, T//2, False, count_integers)+F(1, Y))
                for a in cuts[:-1]] + [F(1)]
    weighted = [cumulative(odds, 25, b, True, count_integers) for b in (*cuts[1:], ROOT)]
    assert products == sorted(products, reverse=True)
    factor = 2*N*EXTRA/(SLOPE*T)
    coarse = factor*products[0]*weighted[-1]
    adjusted = weighted[-1] + sum((a-b)*j for a, b, j in zip(products, products[1:], weighted))
    # At a bad squared prime all other bad primes can still be sieved unless
    # another square occurs. The union charges below include the endpoints.
    wide = F(1, 2**64) + F(1, 2**192)
    multiple = F(1, Y**2) + F(1, 2**192)
    one = EXTRA*products[0]*(1+F(1, Y))/(Y*SLOPE*((T-128)//2))
    squares = N*(wide+multiple+one)
    return tuple(map(up, (products[0], weighted[-1], coarse, factor*adjusted, squares)))


def decimal(x):
    return D(x.numerator)/x.denominator


def net(rho, loss):
    mass = N*rate(25, rho)
    assert mass < D("1.2")
    return 1-(-mass).exp()-EXECUTION-D("1.2")**2/(Y-1)-D(2)**-127-decimal(loss)


def prices():
    assert LOG_H-26-SHIFT-48_402_919-3-1 >= STARTS
    assert 3*N-2 < Y and 2*ROOT >= BITS and 3*SHIFT > BITS+1
    assert ROOT+192 < STARTS and T-ROOT > 5_600_000
    assert F("1.782")*25*(1+1/(2*(25*LOG_LOW)**2))*SLOPE < 1
    assert 123_096_322 < ROOT
    print("No contamination", *(net(rho, F(0)) for rho in (D(1), D(".99"))))
    proof = 2*TARIFF*(2*BITS-SHIFT)
    for rho in (D(1), D(".99")):
        p = rate(25, rho)
        debit = EXECUTION+D("1.2")**2/(Y-1)+D(2)**-127
        quota = (1-FLOOR-debit).ln()/(1-p).ln()
        trials = int(quota.to_integral_value(rounding=ROUND_CEILING))
        assert 1-(1-p)**(trials-1)-debit < FLOOR <= 1-(1-p)**trials-debit
        direct = 75*DAY+(trials+1)*proof
        print("Direct density, quota, years", rho, trials, round(direct/YEAR, 6))
    for attempts in (1, 2):
        left = YEAR-75*DAY-(1+attempts)*proof
        print("Attempts, extraction allowance, per raw slot", attempts, left, left/N)
    all_squares = N*(2*F("1.25506")/(Y*25*LOG_LOW) - F(2_063_689, Y**2) + F(1, 2**192))
    print("Crude square debit", float(all_squares))
    assert all_squares < F(".020839")
    for label, odds in (("old8", OLD), ("single10", tuple(sorted((*OLD, 5, 13)))),
                        ("single11", SINGLE[:-1]), ("single12", SINGLE)):
        for sharpen in (False, True):
            product, weighted, coarse, comps, square = estimate(odds, sharpen)
            error = comps+square
            debit = 6 if label == "old8" else 2 if label == "single10" else 1
            floors = [net(rho, error/debit) for rho in (D(1), D(".99"))]
            print(label, sharpen, *(float(x) for x in (product, weighted, coarse, comps, square)),
                  *(round(v, 10) for v in floors))
            assert square < F(".0000002")
            if sharpen or label != "single11":
                assert min(floors) >= FLOOR
    for fields in range(2, 15):
        _, _, _, comps, square = estimate(SMALL[:fields-2], True)
        chance = net(D(".99"), comps+square)
        print("All classes", fields, float(comps+square), max(0, round(chance, 9)))
        if fields == 14:
            assert comps+square < F(".1")


def losses():
    for draws in (1, 2):
        worst = F(0)
        for primes in range(1, 25):
            for composites in range(1, 65):
                risk = F(comb(composites, draws), comb(composites+primes, draws))
                worst = max(worst, risk/composites)
        assert worst == F(1, 2 if draws == 1 else 6)
        print("Draws, worst risk per composite", draws, worst)
    # For a fixed number of slots, independent resampling can repeat a composite.
    assert F(1, 2)**2 > F(1, 6)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 45
        prices()
        losses()
