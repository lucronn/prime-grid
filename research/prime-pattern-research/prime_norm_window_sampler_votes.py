"""Price repeated conditional decisions after TF32 and check a persistent-error control."""

from fractions import Fraction as F
from itertools import product
from math import comb

from flint import arb, ctx

from prime_norm_prefix import H, LOSS
from prime_norm_window_sampler_cubic import supply
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import BLOCKS, SLOTS, V_MIN, WIDTH, interval
from prime_norm_window_sampler_order import P, endpoints
from prime_norm_window_sampler_spacing import calendar
from prime_norm_window_sampler_stages import ball

WIN = F(int(P.numerator), int(P.denominator))
LINE_CAP = 20_963
CAP = BLOCKS*LINE_CAP
FIRST_COST = F(3, 100)*SLOTS
TAPE = F(1, 10**9)
OVERRUN = F(23, 10**12)
LOSSES = LOSS+DEBIT+TAPE+F(BLOCKS, 10**6)+OVERRUN


def inputs():
    endpoints()
    assert BLOCKS == 300 and WIDTH == 32767 and supply() < ball(TAPE)
    assert arb('-24.5').exp() < ball(OVERRUN)
    low, high = interval(32)
    order = 1100
    moment = comb(WIDTH, order)*(high**order+arb(2)**-65536)
    assert moment*10**6 < comb(LINE_CAP+1, order)
    assert low > arb('.62440060') and WIDTH*high < 20_502
    assert WIDTH*(high*(1-low)+(WIDTH-1)*arb(2)**-351) < arb('87.76')**2
    assert 1/(arb(V_MIN)*(H-34)*arb(2).log())+arb(2)**-180 < arb('1.073e-7')


def gross(x):
    return sum((-1)**(j+1)*comb(BLOCKS, j)*x**j for j in range(1, 5))


def vote_cap(q, a, b):
    """Least N with expected signed progress at least M*a+b+7*sqrt(N)."""
    drift = 2*q-1
    target = CAP*a+b

    def passes(n):
        gap = n*drift-target
        return gap >= 0 and gap**2 >= 49*n

    low, high = 0, 1
    while not passes(high):
        high *= 2
    while low+1 < high:
        middle = (low+high)//2
        if passes(middle):
            high = middle
        else:
            low = middle
    assert not passes(high-1) and passes(high)
    return high


def upper_exit(p, a, b):
    """Solve the two-boundary recurrence for iid upward probability p."""
    # With u(0)=0 and u(1)=1, store n**(i-1)*u(i) to avoid fractions.
    n, d = p.numerator, p.denominator
    scaled = [0, 1]
    for i in range(1, a+b):
        scaled.append(d*scaled[i]-n*(d-n)*scaled[i-1])
    return F(n**b*scaled[a], scaled[a+b])


def plans():
    budgets = [calendar(BLOCKS, k)-FIRST_COST for k in (1, 3)]
    print('post-TF32 seconds at one and three primaries', *map(float, budgets))
    print('q, a, b, votes, votes per allowed slot, floor, ms at one and three primaries')
    for percent in (51, 55, 60, 70, 80, 90):
        q = F(percent, 100)
        r = (1-q)/q
        b = 1
        while CAP*r**b > F(1, 10**7):
            b += 1
        debit = LOSSES+CAP*r**b
        a = 1
        while gross(WIN*(1-r**a))-debit < F(1, 2):
            a += 1
        floor = gross(WIN*(1-r**a))-debit
        assert 1-upper_exit(q, a, b) <= r**a
        assert upper_exit(1-q, a, b) <= r**b
        votes = vote_cap(q, a, b)
        rates = [1000*budget/votes for budget in budgets]
        print(percent, a, b, votes, votes/CAP, float(floor), *map(float, rates))


def persistent():
    variance = F('87.76')**2
    fourth = BLOCKS*20_502**2*variance+6*comb(BLOCKS, 2)*variance**2
    minimum = 5_500_000
    tail = fourth/(SLOTS*F('.62440060')-minimum)**4
    bound = TAPE+tail+F(3, 2)*SLOTS*F('1.073e-7')/minimum
    assert tail < F('5.962e-9') and bound < F('2.95e-7')
    print('persistent lower tail and discovery upper', float(tail), float(bound))


def adaptive():
    """Exact finite scans with correctness 4/5 or 9/10 depending on history."""
    size, a, b, horizon = 3, 1, 3, 16
    r = F(1, 4)
    target = size*a+b
    tail = sum(comb(horizon, i)*4**i for i in range((horizon+target)//2+1))
    tail = F(tail, 5**horizon)
    cases = 0
    for truth in product((0, 1), repeat=size):
        live = {(0, 0, 0): 1}
        missed = false = 0
        for step in range(1, horizon+1):
            following = {}
            for (slot, score, signed), mass in live.items():
                good = 8+int(score > 0)
                for correct, weight in ((1, good), (-1, 10-good)):
                    total = signed+correct
                    value = score+correct*(2*truth[slot]-1)
                    ways = mass*weight
                    if value == b:
                        if not truth[slot]:
                            false += ways*10**(horizon-step)
                        continue
                    if value == -a and slot+1 == size:
                        missed += ways*10**(horizon-step)
                        continue
                    key = (slot+1, 0, total) if value == -a else (slot, value, total)
                    assert total <= target
                    following[key] = following.get(key, 0)+ways
                    cases += 1
            live = following
        assert F(missed, 10**horizon) <= r**(a*sum(truth))
        assert F(false, 10**horizon) <= (size-sum(truth))*r**b
        assert F(sum(live.values()), 10**horizon) <= tail
    print('adaptive label vectors and continuing transitions', 2**size, cases)


def miniature():
    # Average over every ordering of each multiset of true labels. For each
    # order enumerate every persistent prediction vector with its exact weight.
    cases = 0
    for m in range(1, 8):
        hits = [0]*(m+1)
        for truth in product((0, 1), repeat=m):
            for votes in product((0, 1), repeat=m):
                cases += 1
                if any(votes) and truth[votes.index(1)]:
                    correct = sum(x == y for x, y in zip(votes, truth))
                    hits[sum(truth)] += 3**correct*2**(m-correct)
        for count, mass in enumerate(hits):
            chance = F(mass, comb(m, count)*5**m)
            assert chance <= F(3*count, 2*m)
    # Check Bonferroni pointwise on the full block count range.
    for count in range(BLOCKS+1):
        partial = sum((-1)**(j+1)*comb(count, j) for j in range(1, 5))
        assert partial <= int(count > 0)
    print('persistent cases and count checks', cases, BLOCKS+1)


if __name__ == '__main__':
    with ctx.workprec(180):
        inputs()
        miniature()
        adaptive()
        plans()
        persistent()
