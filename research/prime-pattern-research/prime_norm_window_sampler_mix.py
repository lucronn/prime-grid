"""Finite upper and lower sifting bounds for the shared-step comparison."""

from itertools import combinations, product
from math import comb, factorial

import numpy as np
from flint import arb, ctx

from prime_norm_prefix import LOSS, H
from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import V_MIN, V_MAX
from prime_norm_window_sampler_rotate import integer_bound
from prime_norm_window_sampler_smooth import effective, integrals
from prime_norm_window_sampler_stages import ball

LIMIT = 218_999_000
ROUNDS = 12
MESH = 1024
SCALE = 10**7
END = 80*MESH


def constants():
    two = arb(2)
    a = LIMIT*two.log()/2**ROUNDS/80
    gamma = arb.const_euler()
    assert a > 460
    delta = 1/(2*a*a-1)
    assert delta < arb('3e-6')
    assert arb(4).log()+2/a**2 < 2
    error = (1/a+4/a**2)*arb(8)/3+10*(4*a+1)/a**2+2*(4*a+1)*(-a).exp()
    assert error+(-2*a).exp() < arb('.1')
    for r, bound in [(2, '1.105'), (4, '1.002')]:
        terms = integrals(arb(r))
        main = r+sum((-1)**j*i for j, (i, _) in enumerate(terms, 1))
        shift = 1+sum((-1)**j*t for j, (_, t) in enumerate(terms, 1))
        assert shift > 0
        assert gamma.exp()/((1-delta)*(main-arb('.1')/a)) < arb(bound)
    assert gamma.exp()/(1-delta) < arb('1.782')
    min_product = (1-delta)*(-gamma).exp()/(arb(V_MAX)*LIMIT*two.log())
    assert -min_product.log() < 17
    assert arb(17)**79/factorial(79) < min_product/SCALE
    assert 20**ROUNDS*(2+2*LIMIT) < 2**90
    assert (1+two**-14)*two**(LIMIT+90+40-219000000+24) < two**-800
    print('minimum log, relative product error, smooth loss, Bonferroni',
          *map(float, (a, delta, error, arb(17)**79/factorial(79)/min_product)))


def bounds():
    # Arrays store nonnegative relative errors at grid points as integer ceilings.
    i = np.arange(MESH, END+1, dtype=np.int64)
    high = (3564*(SCALE//1000)*MESH+i-1)//i-SCALE
    high[i >= 2*MESH] = 782*(SCALE//1000)
    high[i >= 4*MESH] = 105*(SCALE//1000)
    high[i >= 8*MESH] = 2*(SCALE//1000)
    low = np.full_like(high, SCALE)
    assert 3*SCALE*END*1_000_100 < 2**63

    def advance(original, other):
        # j=2*MESH,...,END-1 maps to the child j-MESH.
        j = i[MESH:-1]
        weights = other[:-MESH-1]
        sums = np.cumsum(weights[::-1])[::-1]
        numerator = 1_000_003*(END+sums)+6*j*weights
        denominator = 999_997*j
        out = original.copy()
        out[MESH:-1] = np.minimum(original[MESH:-1], (numerator+denominator-1)//denominator)
        out[-1] = 1
        assert np.all(out[:-1] >= out[1:]) and np.min(out) >= 0
        # Directly integrate the largest possible mass for each descending
        # step height with integer endpoints. Compare to the summed form.
        for start in (2*MESH, 3100, 4097, 8*MESH, 33*MESH, END-1):
            values = weights[start-2*MESH:]
            jumps = np.flatnonzero(np.diff(values))+1
            stops = [start+int(j) for j in jumps]+[END]
            base = start*999_997
            cost = 1_000_003*END
            for stop in stops:
                limit = stop*1_000_003
                cost += (limit-base)*int(values[stop-start-1])
                base = limit
            assert cost == numerator[start-2*MESH]
        return out

    for _ in range(ROUNDS):
        high, low = advance(high, low), advance(low, high)
    return high


def miniature():
    """All binary hit patterns for one small nested expansion."""
    checks = 0
    for word in product((0, 1), repeat=9):
        for pivot in range(10):
            left = 1-int(any(word[:pivot]))
            branches = sum(word[j]*(1-int(any(word[:j]))) for j in range(pivot, 9))
            assert left-branches == 1-int(any(word))
            # Bonferroni brackets of orders two and three for the prefix.
            terms = [sum(all(word[i] for i in indices)
                         for indices in combinations(range(pivot), order))
                     for order in range(4)]
            upper = terms[0]-terms[1]+terms[2]
            lower = upper-terms[3]
            assert lower <= left <= upper
            checks += 1
    print('least-hit and anchor controls, direct grid integrals', checks, 12*ROUNDS)


def rates(table):
    two = arb(2)
    lo = prime_density(arb(V_MAX))
    hi = 1/(arb(V_MIN)*(H-34)*two.log())+two**-180
    for rows, slots, modulus in ((4, 2**22, 6), (3, 7_000_000, 10), (3, 6_700_000, 8),
                                  (3, 6_000_000, 8), (2, 2**26, 64)):
        debit = ball(LOSS+DEBIT)+(rows-1)*(arb('.000052415')/4+two**-139)
        debit += (rows+1)*two**-40+rows*slots*two**-128
        for million in range(60 if rows == 2 else 38, 76):
            h = million*10**6
            j = LIMIT*MESH//h
            rel = arb(int(table[j-MESH]))/SCALE
            v = arb(V_MIN)*h*two.log()
            raw = (1+rel)*(-arb.const_euler()).exp()/(v*(1-1/(2*(h*two.log())**2)))
            rate = (1+two**-20)*raw+two**-800
            mean = 1+(slots-1)*rate*hi/lo
            if mean >= modulus//2:
                continue
            net = integer_bound(rows, slots*lo, mean, modulus)-debit
            if net > arb('.5'):
                old = (1+two**-20)*(1+two**-107)/(arb(V_MIN)*effective(h)*two.log())
                previous = integer_bound(rows, slots*lo, 1+(slots-1)*old*hi/lo, modulus)-debit
                assert previous < arb('.5')
                print('rows, sites, modulus, cutoff in millions, relative, old rate, new rate, mean, previous net, net',
                      rows, slots, modulus, million, *map(float, (rel, old, rate, mean, previous, net)))
                break
        else:
            raise AssertionError('no feasible crossing')


if __name__ == '__main__':
    miniature()
    with ctx.workprec(192):
        constants()
        rates(bounds())
