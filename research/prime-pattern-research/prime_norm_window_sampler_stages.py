"""Prices for progressively deeper Boolean screens on 15-bit XOR lines."""

from fractions import Fraction as F
from functools import cache
from itertools import product
from math import isqrt

from flint import arb, ctx

from prime_norm_window_sampler import PRIMARY, REPLAY, SQUARE
from prime_norm_window_sampler_bulk import LEVEL_BITS, START_BITS, WHEEL_BITS
from prime_norm_window_sampler_service import WIDTH, probability
from prime_norm_window_sampler_walk import STEP_BUDGET, WORDS

FIXED = F(1, 100)


def ball(x):
    return arb(x.numerator)/x.denominator


def bound_check():
    two = arb(2)
    eps = two**-122
    assert WIDTH < 2**WHEEL_BITS
    assert WIDTH*(1+2*LEVEL_BITS*two.log())*two**(2*LEVEL_BITS+24-START_BITS) < eps
    for r, level, limit, coefficient in ((3, 20, 36_000_000, 22),
                                        (2, 36_000_000, 54_000_000, 23),
                                        (F(3, 2), 54_000_000, 72_000_000, 26)):
        r = ball(r)
        assert limit*r <= LEVEL_BITS
        # For r=3/2 use even exponents, otherwise round down by one bit.
        a = level*two.log()
        assert 1/(a*a-arb('.5'))+two**-level < 2/a**2
        density = 2*r-1-r*r.log()
        # Retain a lower bound on Euler's constant below every log(r).
        assert arb('.4') < arb.const_euler() and arb('.4') < r.log()
        density -= (r.log()-arb('.4')+2*((r-1)*a+1)/a**2)/a
        value = (1+eps)/(arb('.04049846092781')*two.log()*density)
        if level == 54_000_000:
            value *= arb(level+1)/level
        assert value < coefficient
        print('level, max, constant upper, rounded', level, limit, float(value), coefficient)
    # A single explicit pass through the eligible primes already fails early.
    for exponent in (71, 73):
        cutoff = two**exponent
        bits = arb('.69')*cutoff/cutoff.log()-two**WHEEL_BITS
        seconds = bits/(8*320*10**9)
        assert seconds > (7_495_000 if exponent == 71 else 365*86400)
        print('one bit per prime, exponent, minimum seconds', exponent, float(seconds))


def survival(level):
    if level == WHEEL_BITS:
        return F(1)
    if level <= 36_000_000:
        return min(F(1), F(22, level))
    if level <= 54_000_000:
        return min(F(22, 36_000_000), F(23, level))
    assert level <= 72_000_000
    return min(F(23, 54_000_000), F(26, level))


def stages(limit, reuse):
    if reuse:
        # Quadratically spaced checkpoints, starting at exponent 20.
        return [16+4*j*j for j in range(1, isqrt((limit-17)//4)+1)]+[limit]
    # Geometric checkpoints, charging every level from scratch.
    checks = [limit]
    while checks[-1]//3 > WHEEL_BITS:
        checks.append(checks[-1]//3)
    return [WHEEL_BITS]+list(reversed(checks))


@cache
def coefficients(limit, reuse):
    levels = stages(limit, reuse)
    first = [arb(0), arb(0)]
    second = [arb(0), arb(0), arb(0)]
    full = [arb(0), arb(0)]
    for previous, current in zip(levels, levels[1:]):
        assert WHEEL_BITS <= previous < current <= limit
        p = ball(survival(previous))
        base = ball(FIXED)
        scale = arb(current-(previous if reuse else 0))/limit
        first[0] += p*base
        first[1] += p*scale
        second[0] += p*base*(base+2*full[0])
        second[1] += 2*p*(scale*(base+full[0])+base*full[1])
        second[2] += p*scale*(scale+2*full[1])
        full[0] += base
        full[1] += scale
    return first, second, full


def moments(limit, reuse, price):
    first, second, full = coefficients(limit, reuse)
    mean = first[0]+price*first[1]
    square = second[0]+price*(second[1]+price*second[2])
    return mean, square, full[0]+price*full[1]


def overflow(slots, available, width, mean, square, lam):
    margin = available/slots-mean
    if margin <= 0:
        return arb(1)
    # Maximize the Cantelli ratio over the unknown average actual mean.
    numerator = width*mean*margin-2*square
    deficit = arb(0)
    if numerator > 0:
        deficit = numerator/(width*(2*margin+mean))
    else:
        assert numerator <= 0
    variance = (1+lam)/(1-lam)*(square+width*deficit*(mean-deficit))
    return variance/(variance+slots*(margin+deficit)**2)


def schedule(limit, blocks, attempts, reuse, chosen):
    lam = arb(WORDS-1)/arb(2)**64
    slots = WIDTH*blocks
    assert slots <= 2**26
    # Keep the earlier arithmetic debit even though the bitmap is exact.
    floor = probability(limit, blocks, attempts, lam)
    available = 290*86400-10800-120-F(slots, 1000)-(blocks-1)*STEP_BUDGET
    available -= (attempts*PRIMARY+REPLAY)*SQUARE

    def net(price):
        mean, square, _ = moments(limit, reuse, price)
        return floor-overflow(slots, ball(available), WIDTH, mean, square, lam)

    low, high = 0, int(available)
    assert net(low) > arb('.5') > net(high)
    while high-low > 1:
        middle = (low+high)//2
        if net(middle) > arb('.5'):
            low = middle
        else:
            high = middle
    assert net(low) > arb('.5') > net(high)
    first, _, _ = coefficients(limit, reuse)
    levels = stages(limit, reuse)
    print('limit, blocks, proofs, reuse, stages, slots, seconds, net before load',
          limit, blocks, attempts, reuse, len(levels)-1, slots, float(available), float(floor))
    print('mean calls, expected last calls cap, expected normalized variable work, price crossing',
          float(first[0]*slots/ball(FIXED)), float(slots*survival(levels[-2])),
          float(slots*first[1]), low, float(net(low)), float(net(high)))
    mean, square, full = moments(limit, reuse, chosen)
    print('price, expected seconds cap, second cap, survivor seconds, net',
          chosen, float(mean*slots), float(square), float(full), float(net(chosen)))
    assert net(chosen) > arb('.5')


def miniature():
    # Check coefficient accumulation against a direct distribution on exit stages.
    for reuse in (False, True):
        levels = stages(2048, reuse)
        for price in (0, 1, 25, 100):
            mean = square = spent = F(0)
            for prior, now in zip(levels, levels[1:]):
                spent += FIXED+F(price*(now-(prior if reuse else 0)), levels[-1])
                exit_mass = survival(prior)-(survival(now) if now < levels[-1] else 0)
                mean += spent*exit_mass
                square += spent**2*exit_mass
            reference = moments(2048, reuse, price)
            assert all(x.overlaps(ball(y)) for x, y in zip(reference, (mean, square, spent)))

    # Uniform affine lines over F_7 give pairwise independent nested marks.
    table = [2, 3, 3, 6, 6, 6, 12]
    width = 5
    costs = [sum(table[(x+j*y) % 7] for j in range(width))
             for x, y in product(range(7), repeat=2)]
    mean = F(sum(table), 7)
    square = F(sum(x*x for x in table), 7)
    assert F(sum(costs), 49) == width*mean
    assert F(sum(x*x for x in costs), 49) == width*(square+(width-1)*mean**2)
    for bound in (mean, 2*mean):
        for cap in range(61):
            actual = F(sum(x > cap for x in costs), 49)
            upper = overflow(width, arb(cap), width, ball(bound), ball(square), arb(0))
            assert upper >= ball(actual)
    print('8 exit-price laws, 49 joint lines and 122 tail checks passed')


if __name__ == '__main__':
    with ctx.workprec(180):
        bound_check()
        miniature()
        for limit, blocks, attempts, restart, incremental in (
                (32_000_000, 320, 4, 5000, 11000), (32_000_000, 400, 4, 6500, 15000),
                (51_000_000, 333, 3, 32000, 80000), (72_000_000, 300, 3, 50000, 120000)):
            schedule(limit, blocks, attempts, False, restart)
            schedule(limit, blocks, attempts, True, incremental)
