"""Conditional probability bounds and cost ceilings for two Selberg draws."""

from fractions import Fraction as F
from math import factorial

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_gap import D_EXP, G_EXP
from prime_norm_window_turns import ANCHOR_BITS
from quadratic_line_radius_strip_ternary_line import SQUARE

LIGHT_BITS = 221_461_850
LIGHT_LEVEL = 110_730_880
PANEL_LEVEL = 85_999_000
PRIMARY = 2*(H-110_730_948-2)+3*(D_EXP-1)
REPLAY = 2*H


def calendar(draws, width, bits):
    slots = draws*width
    squares = draws*PRIMARY+REPLAY
    remaining = 290*86400-10800-120-F(slots, 1000)-squares*SQUARE
    print('draws, slots, packed bytes, squares', draws, slots, (draws*bits+7)//8, squares)
    print('proof time, remaining, remaining per slot',
          float(squares*SQUARE), float(remaining), float(remaining/slots))
    return remaining


def endpoints():
    two = arb(2)
    log2 = two.log()
    d = D_EXP*arb(3).log()/log2
    y = 3+G_EXP*arb(3).log()/log2
    light = d+arb(56).log()/log2
    upper = y+(1+two**(light+LIGHT_BITS-y)).log()/log2
    assert 110_730_948 < d < 110_730_949
    assert 99_999_999*arb(10).log() < y*log2
    assert light+LIGHT_BITS < y and upper < y+1 < H < 3*d
    assert 3+d+49_000_000+ANCHOR_BITS < y-450_000
    assert H//2+30+180 < min(LIGHT_BITS, ANCHOR_BITS)
    print('log2 light modulus, Y, light upper, D^3', *map(float, (light, y, upper, 3*d)))
    print('primary, replay, loss', PRIMARY, REPLAY, float(LOSS))


def prime_density(v):
    return 1/(v*H*arb(2).log())-arb(2)**-180


def light_wheel():
    two = arb(2)
    v = two/7
    rho = prime_density(v)
    logz = LIGHT_LEVEL*two.log()
    g = v*logz
    gap = two**(LIGHT_BITS-2*LIGHT_LEVEL)
    epsilon = (1+2*logz)/gap
    assert rho > two**-27 and epsilon < two**-62
    success = rho*g/(1+epsilon)
    radius = 2**18
    assert 3+arb(radius).log() < 16
    # Bound the Gram matrix of discarded packet tails before normalizing.
    diagonal = 2/(arb.pi()**2*(radius-1))
    assert radius*34 < gap
    tail_row = 34*epsilon
    tv = ((diagonal+tail_row)/(1-epsilon)).sqrt()
    assert tail_row < two**-56 and tv < arb('.00088')
    exact = 1-(1-success)**2
    net = 1-(1-success+tv)**2-arb(LOSS.numerator)/LOSS.denominator
    assert success > arb('.33333313') and net > arb('.55')
    print('light rho, G, one exact, two exact, TV, packet net',
          *map(float, (rho, g, success, exact, tv, net)))
    zeta3_upper = 1+two**-3+arb(1)/27+two**-6+two**-5
    assert arb.pi()**2*zeta3_upper/6 < 2
    sparse = 2*(1+110*two.log())+2*(1+110*two.log())/two**43
    sparse_odds = sparse/(1-epsilon)*(1/(v*(H-34)*two.log())+two**-180)
    assert sparse < 156 and sparse_odds < arb('.0000025')
    assert arb(1)/7-(arb(1)/25+arb(1)/10-arb(1)/49) > arb(1)/64+arb('.006')
    print('sparse G, sparse odds upper, min rejection work',
          float(sparse), float(sparse_odds), float(g/(1+epsilon)))
    assert int(calendar(2, 1, LIGHT_BITS)) == 11_869_853


def panel_floor(width, delta, draws):
    two = arb(2)
    high = arb('.03247138845')
    low = arb('.03225094861')
    rho = prime_density(high)
    logz = PANEL_LEVEL*two.log()
    epsilon = (1+2*logz)*two**(2*PANEL_LEVEL-ANCHOR_BITS+22)
    assert epsilon < two**-1950 and rho > two**-27
    assert width <= 2**23 and 0 <= delta < arb('.5')
    cost = (width-1)*(1+epsilon)/((1-2*delta)**2*logz)
    simple = width*rho/(1+cost/low)
    shared = width*rho/(1+cost/high)
    # Integer mark counts imply a stronger affine minorant for the reciprocal.
    u = cost/high
    left = int(u.floor().unique_fmpz())+1
    discrete = width*rho*(2*left-u)/(left*(left+1))
    assert 0 < simple <= shared <= discrete < 1
    loss = arb(LOSS.numerator)/LOSS.denominator+draws*two**-105
    net = 1-(1-discrete)**draws-loss
    print('slots, delta', width, float(delta), 'single simple, shared, integer',
          *map(float, (simple, shared, discrete)))
    print('gross simple, net simple, net integer',
          *map(float, (1-(1-simple)**draws, 1-(1-simple)**draws-loss, net)))
    return net


def panels():
    print('panel rho, G', float(prime_density(arb('.03247138845'))),
          float(arb('.03225094861')*PANEL_LEVEL*arb(2).log()))
    for count, width, margin in ((3, 2**23, '0'), (3, 2**23, '.004'),
                                 (4, 2**23, '.075'), (4, 2**22, '.01'),
                                 (4, 3*2**20, '.01'), (5, 2**23, '0')):
        net = panel_floor(width, arb(margin), count)
        remaining = calendar(count, width, 2*ANCHOR_BITS+128)
        assert (remaining > 0) == (count < 5)
        assert net > arb('.5')


def sparse_marks():
    """Even nonlinear thresholds on a fixed short list see many prime ties."""
    two = arb(2)
    t = 150*two.log()
    inverse = arb('1.782')*(t+1/(2*t))*arb('.03247138845')
    assert 1/inverse > arb('.16') and inverse.log() < 2
    # Bonferroni at degrees 31 and 32, counting endpoints on every conditional coset.
    assert two**32/factorial(32) < two**-80
    assert 32*150+6+22-ANCHOR_BITS < -100
    assert PANEL_LEVEL < 2**27
    assert two**94*(two**-150+two**(22-ANCHOR_BITS)) < two**-55
    rho_upper = 1/(arb('.03225094861')*(H-34)*two.log())+two**-180
    width = 3*2**20
    variance = 1/(4*arb(width))+two**-53
    upper = variance/arb('.06')**2+10*rho_upper
    assert 4*upper < arb('.0001')
    print('clean lower, sparse panel ceiling per draw, four draws',
          float(1/inverse-two**-54), float(upper), float(4*upper))


if __name__ == '__main__':
    with ctx.workprec(240):
        endpoints()
        light_wheel()
        panels()
        sparse_marks()
