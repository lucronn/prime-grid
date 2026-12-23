"""Randomly isolate odd mark subsets and select by masked parity only."""

from collections import Counter
from itertools import combinations, product
from math import comb
from random import Random

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler import PRIMARY, REPLAY, SQUARE, prime_density
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import V_MIN, V_MAX
from prime_norm_window_sampler_rotate import FIXED_ENERGY, binomial8, integer_bound, mixing
from prime_norm_window_sampler_stages import ball

UNIT = 1 << 22
TRIES = 16
EXTRA = 32


def gate():
    """Check signed Lucas evaluation, including widened windows and exact edges."""
    rng = Random(539013)
    checked = 0
    for unit in (8, 16, 32, 64, UNIT):
        for length in (1, unit//8):
            order = 2*unit-length
            shift = unit-(length+1)//2
            scores = range(-5*unit, 5*unit)
            if unit == UNIT:
                scores = [rng.randrange(-2**64, 2**64) for _ in range(256)]
                for j in range(-7, 8, 2):
                    for edge in (j*unit-length//2, j*unit+(length-1)//2):
                        scores.extend((edge-1, edge, edge+1))
            for score in scores:
                r = score % (2*unit)
                expected = unit-length//2 <= r <= unit+(length-1)//2
                n = score+shift
                assert (n & order == order) == expected
                if unit == UNIT:
                    assert binomial8(n, order) % 2 == expected
                else:
                    value = comb(n, order) if n >= 0 else (-1)**order*comb(order-1-n, order)
                    assert value % 2 == expected
                checked += 1
    print('signed parity gates', checked)


def miniature():
    """Exhaust quadratic masks and invertible orders on the three-bit cube."""
    slots = range(8)
    monomials = [0, 1, 2, 4, 3, 5, 6]
    features = [sum(1 << j for j, m in enumerate(monomials) if i & m == m)
                for i in slots]
    masks = [sum(((i & seed).bit_count() % 2) << j for j, i in enumerate(features))
             for seed in range(128)]
    orders = []
    for matrix in product(range(8), repeat=3):
        keys = [sum(((i & v).bit_count() % 2) << j for j, v in enumerate(matrix))
                for i in slots]
        if len(set(keys)) == 8:
            orders.append([sum(1 << i for i in slots if not keys[i] & bit)
                           for bit in (4, 2, 1)])
    assert len(orders) == 168
    outcomes = {}
    for subset in range(256):
        if subset.bit_count() % 2 == 0:
            continue
        choices = Counter()
        for order in orders:
            current = subset
            for mask in order:
                left = current & mask
                current = left if left.bit_count() % 2 else current ^ left
            assert current.bit_count() == 1 and current & subset
            choices[current] += 1
        if subset.bit_count() <= 3:
            assert set(choices.values()) == {len(orders)//subset.bit_count()}
        outcomes[subset] = choices
    for j in range(1, 8):
        for marked in combinations(slots, j):
            full = sum(1 << i for i in marked)
            law = Counter(full & mask for mask in masks)
            assert len(law) == 2**j and set(law.values()) == {2**(7-j)}
            choices = Counter()
            for subset in law:
                if subset in outcomes:
                    choices.update(outcomes[subset])
            for i in marked:
                assert 3*choices[1 << i] >= (3+comb(j-1, 2))*len(orders)
        lhs = 3+comb(j-1, 2)
        rhs = 3*2**(j-1)
        assert lhs*j >= rhs if j <= 4 else lhs*16 >= (8-j)*rhs
    print('quadratic masks, orders, odd-subset searches, marked sets',
          len(masks), len(orders), len(orders)*len(outcomes), 254)


def plan(rows, width, length, bias, abort):
    two = arb(2)
    dimension = (width-1).bit_length()
    rho = prime_density(arb(V_MAX))
    high = 1/(arb(V_MIN)*(H-34)*two.log())+two**-180
    energy = arb(FIXED_ENERGY)*(1+two**-20)*(1+two**-107)
    energy /= (1-arb(length//2)/UNIT)**2
    mean = 1+(width-1)*energy*high/rho
    gross = integer_bound(rows, width*rho, mean, 8)
    loss = (rows-1)*(bias/4+abort+two**-149)+(rows+1)*two**-40
    loss += rows*(two**-TRIES+two**-EXTRA)+ball(LOSS+DEBIT)
    net = gross-loss
    assert net > arb('.50033657' if rows == 3 else '.50944532')
    bits = TRIES*(1+dimension+comb(dimension, 2))+dimension*(dimension+EXTRA)
    calls = rows*(TRIES+dimension)
    seconds = 290*86400-10_800-120-(rows*PRIMARY+REPLAY)*SQUARE
    seconds -= rows*width/1000
    degree = 2*UNIT-length
    print('rows, width, degree, mean bound, net, extra bytes, parity cap, seconds each, dense bytes',
          rows, width, degree, float(mean), float(net), (rows*bits+7)//8,
          calls, int(seconds/calls), width*((degree+8)//8))


if __name__ == '__main__':
    ctx.prec = 192
    gate()
    miniature()
    walk = mixing()
    plan(3, 6_700_000, 1, *walk)
    plan(4, 2**22, UNIT//8, *walk)
