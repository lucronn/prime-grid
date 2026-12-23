"""Fixed row rankings, aggregate recall, and sharp four-wise error bounds."""

from fractions import Fraction as F
from math import comb, prod

from flint import arb, ctx, fmpq, fmpq_mat

from prime_norm_prefix import LOSS
from prime_norm_window_sampler import prime_density
from prime_norm_window_sampler_cubic import supply
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_occupancy import BLOCKS, SLOTS, V_MAX, WIDTH
from prime_norm_window_sampler_order import success, verify_grid
from prime_norm_window_sampler_spacing import calendar
from prime_norm_window_sampler_stages import ball
from prime_norm_window_sampler_votes import FIRST_COST, TAPE

LIMITS = (1024, 32, 1)
WIN = fmpq(286204, 10**8)
LOSSES = LOSS+DEBIT+TAPE

# Each support gives the equality cases for a degree-four lower bound.
BASE = [(0, 1), (1, 0), (0, 0), (9, 40), (2, 1), (1, 3), (0, 5),
        (3, 3), (5, 0), (8, 34), (4, 0), (4, 5), (0, 4), (3, 4), (4, 1)]
CROSSING = [(0, 1), (1, 0), (3, 9), (3, 3), (2, 1), (1, 3), (0, 5),
            (4, 13), (5, 0), (4, 2), (1, 4), (0, 2), (3, 10), (0, 4), (6, 0)]
STRESS = [(0, 1), (1, 0), (3, 9), (3, 3), (2, 1), (1, 3), (0, 5),
          (6, 0), (5, 0), (4, 2), (1, 4), (0, 2), (1, 1), (0, 6), (2, 3)]


def cascade(survivors, scores, accept, limits=LIMITS):
    """Yield each shortlist and the final zero-or-one nomination for one row."""
    live = list(survivors)
    for score, limit in zip(scores, limits, strict=True):
        live = sorted(live, key=score, reverse=True)[:limit]
        yield live
    assert len(live) <= 1
    yield live if live and accept(live[0]) else []


def inputs():
    assert WIDTH == 32_767 and BLOCKS == 300 and supply() < ball(TAPE)
    lower = WIDTH*prime_density(arb(V_MAX))*(arb(19)/20)**4
    assert lower > arb(WIN)
    calls = [SLOTS]+[BLOCKS*limit for limit in LIMITS]
    prices = [F(1, 20), 2, 60, 18_000]
    cost = sum(count*price for count, price in zip(calls, prices, strict=True))
    budget = calendar(BLOCKS, 3)-FIRST_COST
    assert cost == 7_081_905 and cost < budget
    print('row win lower, calls, seconds, unused seconds',
          float(lower), calls, cost, float(budget-cost))


def iid(f):
    """Comparison only. Condition on zero, one, two or at least three nominees."""
    q = WIN+f
    mass = [comb(BLOCKS, k)*q**k*(1-q)**(BLOCKS-k) for k in range(3)]
    mass.append(1-sum(mass))
    return sum(weight*(1-(f/q)**k) for k, weight in enumerate(mass))


def check_support(support, rates):
    basis = [(i, d-i) for d in range(5) for i in range(d+1)]
    assert len(set(support)) == len(basis)
    assert all(0 <= a <= BLOCKS-b <= BLOCKS for a, b in support)
    matrix = fmpq_mat([[comb(a, i)*comb(b, j) for i, j in basis] for a, b in support])
    hits = fmpq_mat([[success(a, b)] for a, b in support])
    coeff = matrix.solve(hits)
    assert matrix*coeff == hits
    verify_grid(basis, coeff.entries())
    results = []
    for f in rates:
        moments = fmpq_mat([[comb(BLOCKS, i)*comb(BLOCKS-i, j)*WIN**i*f**j]
                            for i, j in basis])
        mass = matrix.transpose().solve(moments)
        assert min(mass.entries()) >= 0 and sum(mass.entries()) == 1
        assert matrix.transpose()*mass == moments
        gross = (moments.transpose()*coeff)[0, 0]
        assert gross == (mass.transpose()*hits)[0, 0]
        net = gross-fmpq(LOSSES.numerator, LOSSES.denominator)
        results.append(net)
        print('false row mass, gross, net, independent net',
              float(f), float(gross), float(net), float(iid(f)-gross+net))
    return results


def miniature():
    """Compare the clipped rankings with full sorts using the previous tie keys."""
    size = 8
    counts = [0]*5
    rows = accepted = false = 0
    for mask in range(1 << size):
        truth = {i for i in range(size) if mask >> i & 1}
        for shift in range(size):
            # Inject a fixed shared defect into the synthetic scores at all stages.
            votes = [(i in truth) ^ ((i-shift) % size < 2) for i in range(size)]
            scores = [lambda i: votes[i], lambda i: (i+shift) % 3,
                      lambda i: votes[i]+(i % 2)]
            eligible = [i for i in range(size) if i in truth or (i+shift) % 4]
            stages = list(cascade(eligible, scores, votes.__getitem__, (4, 2, 1)))
            direct = eligible
            counts[0] += len(truth)
            for stage, limit in enumerate((4, 2, 1)):
                keys = scores[:stage+1][::-1]
                direct = sorted(direct, key=lambda i: tuple(-key(i) for key in keys)+(i,))
                direct = direct[:limit]
                assert stages[stage] == direct
                counts[stage+1] += len(truth.intersection(direct))
            assert stages[-1] == [i for i in direct if votes[i]]
            rows += 1
            accepted += len(stages[-1])
            false += len(set(stages[-1])-truth)
            counts[-1] += len(truth.intersection(stages[-1]))
    recall = prod(F(y, x) for x, y in zip(counts, counts[1:]))
    assert 0 < false < accepted and counts[-1] == accepted-false
    assert F(counts[-1], rows) == size*F(counts[0], rows*size)*recall
    # A raw composite score can have mean one and always equal 200 on the winner.
    peak = [0]*200
    for j in range(200):
        scores = [200*int(i == j) for i in range(200)]
        assert max(scores) == 200
        for i, value in enumerate(scores):
            peak[i] += value
    assert set(peak) == {200}
    print('synthetic rows, positives by stage, false, biased selections',
          rows, counts, false, len(peak))


if __name__ == '__main__':
    with ctx.workprec(180):
        inputs()
        miniature()
        base, = check_support(BASE, [fmpq(5, 1000)])
        high, low = check_support(CROSSING, [fmpq(6481, 10**6), fmpq(6482, 10**6)])
        stress, = check_support(STRESS, [fmpq(7, 1000)])
        assert base > fmpq(52167, 100000) > high > fmpq(1, 2) > low > stress
        assert stress+fmpq(LOSSES.numerator, LOSSES.denominator) < fmpq(1, 2)
