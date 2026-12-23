"""Conditional arrival costs for two proof ranks on segmented cubic draws."""

from fractions import Fraction
from itertools import product
from math import comb

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler_bulk import START_BITS
from prime_norm_window_sampler_laddercost import (
    bands, calendar, constants, envelope, errors, first_wrap, transfer,
)
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import V_MIN, V_MAX
from prime_norm_window_sampler_rails import DENOM_BITS, JITTER_BITS, NUMERATOR_BITS, shift_bound
from prime_norm_window_sampler_stages import ball

WIDTH = 2048
COUNT = 12288
PLANS = (
    (70_000_000, 800),
    (70_000_000, 1030),
    (70_000_000, 1040),
    (61_000_000, 800),
    (57_300_000, 250),
)


def prices(level, slope, table, schedule=bands):
    """Moments of the complete stopped charge, before and after removing marks."""
    c = mean = square = wrap = visits = increase = arb(0)
    length = 0
    for u, v in schedule(level):
        length += 1
        rate = envelope(u, table)[0]
        price = arb('.01')+arb(slope)*(v-u)/10**6
        mean += rate*price
        square += rate*price*(2*c+price)
        visits += rate
        increase += rate*(v-u)
        wrap += first_wrap(u, v, 16)
        c += price
    m, low = envelope(level, table)
    tiny = arb(2)**-155
    d1, d2 = mean-low*c, square-low*c**2
    assert d1 > 0 and d2 > 0
    # Upper moments conditional on an empty segment.
    empty = 1-WIDTH*(m+tiny)
    upper = WIDTH*(d1+tiny*c)/empty
    second = (WIDTH*d2+WIDTH*(WIDTH-1)*d1**2+tiny*(WIDTH*c)**2)/empty
    # Upper moments of the residual charge given a leading prime or false mark.
    a, b, _, _, _, no_marks = transfer(WIDTH, level, table)
    p = 1/(arb(V_MAX)*H*arb(2).log())
    high = 1/(arb(V_MIN)*(H-34)*arb(2).log())
    f = m-p
    min_false = WIDTH*(low-high)-comb(WIDTH, 2)*m*f-WIDTH**3*arb(2)**-170
    assert 2*a > WIDTH*(high+tiny) and 2*min_false > WIDTH*(f+tiny)
    assert min_false > arb('.0001') and a > arb('.0001')
    other = 2*WIDTH*(mean+tiny*c)
    other_second = 2*(WIDTH*square+WIDTH*(WIDTH-1)*mean**2+tiny*(WIDTH*c)**2)
    stats = ((mean+tiny*c, c), (visits+tiny*length, length), (increase+tiny*level, level))
    return (a, b, no_marks), (c, upper, second, other, other_second), stats, wrap


def chance(left, second):
    if left < 0:
        return arb(0)
    assert left > 0
    return left**2/(left**2+second)


def arrival(rates, costs):
    a, b, _ = rates
    c, mu, second, other, other_second = costs
    first = calendar(1, 0, 1)-c-other
    later = calendar(2, 0, 1)-2*(c+other)
    per_segment = mu+arb('.031')*WIDTH+arb('1.25')
    zero, one = arb(1), arb(0)
    e = 1-a-b
    assert first > later > 0 and e > 0
    primary = retry = arb(0)
    for n in range(1, COUNT+1):
        residual = n*per_segment
        primary += zero*a*chance(first-residual, n*second+other_second)
        retry += one*a*chance(later-residual, n*second+2*other_second)
        zero, one = zero*e, one*e+zero*b
    return primary, retry


def expected(rates, stats, lam):
    """Ignore deadlines for an upper envelope of visits before ideal proof stopping."""
    _, b, e = rates
    none = (1-e**COUNT)/(1-e)
    single = b*(1-COUNT*e**(COUNT-1)+(COUNT-1)*e**COUNT)/(1-e)**2
    reached = none+single+COUNT*(COUNT-1)*lam/4
    totals = [WIDTH*(reached*mean+COUNT*lam*cap/4) for mean, cap in stats]
    print('expected slots, late seconds, band replies, increments',
          *map(float, (WIDTH*reached, *totals)))


def check():
    constants()
    assert WIDTH**3+WIDTH**2+WIDTH+1 < 2**44 and COUNT <= 2**16
    assert 3+110_730_949+2**21+START_BITS+60 < H-30
    bits = DENOM_BITS+4*(NUMERATOR_BITS+JITTER_BITS)
    tape = (4*START_BITS+(COUNT-1)*bits)//8
    assert bits == 732*8 and tape <= 120_000_000
    lam = shift_bound()
    total_clocks = 2+sum(int(calendar(k, 0, 1).floor().unique_fmpz()) for k in (1, 2))
    hybrid = (COUNT-1)*(total_clocks*lam/4+4*arb(2)**-128)
    print('slots, input bytes, clock states, movement loss', WIDTH*COUNT, tape,
          total_clocks, float(hybrid))
    table = errors()
    for level, slope in PLANS:
        rates, costs, stats, wrap = prices(level, slope, table)
        primary, retry = arrival(rates, costs)
        wraps = wrap*WIDTH*COUNT
        net = primary+retry-hybrid-wraps-ball(LOSS+DEBIT)
        print('level, slope, charges', level, slope, *map(float, costs))
        print('primary, retry, wraps, net', *map(float, (primary, retry, wraps, net)))
        expected(rates, stats, lam)
        if slope == 1040:
            assert net < arb('.50')
        else:
            assert net > arb('.50')


def controls():
    # Test both pessimistic symbol changes on the rank-dependent terminal award.
    def award(row):
        failures = 0
        for i, value in enumerate(row):
            if value == 1:
                return (10-i) if not failures else max(0, 5-i)
            if value == 2:
                failures += 1
                if failures == 2:
                    break
        return 0

    weighted = replacements = 0
    for row in product(range(3), repeat=6):
        power = 2**row.count(0)
        weighted += power*award(row)
        for i, value in enumerate(row):
            if value == 2:
                continue
            lower = row[:i]+(0 if value else 2,)+row[i+1:]
            assert award(row) >= award(lower)
            replacements += 1
    reference = sum(Fraction(10-i, 4*2**i)+Fraction(i*max(0, 5-i), 8*2**i)
                    for i in range(6))
    assert reference == Fraction(weighted, 4**6)
    print('weighted words, downward changes', 3**6, replacements)


if __name__ == '__main__':
    with ctx.workprec(192):
        controls()
        check()
