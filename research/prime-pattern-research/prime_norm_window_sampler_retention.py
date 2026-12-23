"""Two rankings with fixed marginal accuracy and variable overlap by failure depth."""

from itertools import product

from flint import arb, ctx

from prime_norm_prefix import LOSS
from prime_norm_window_sampler_laddercost import bands, calendar, envelope
from prime_norm_window_sampler_log import DEBIT
from prime_norm_window_sampler_stages import ball
from prime_norm_window_sampler_thin import errors

LEVEL = 70_000_000
GATES = tuple(bands(LEVEL))
PREFIX = 624*16_384
WHOLE = PREFIX+320*32_768


def demand():
    table = errors()
    survival = [envelope(u, table)[0] for u, v in GATES]
    survival.append(envelope(LEVEL, table)[0])
    assert len(GATES) == 313 and all(x > y for x, y in zip(survival, survival[1:]))
    # Couple the two .20 marginal false passes maximally on the last fifth of misses.
    rate = arb(1)/5
    mass = [x-y for x, y in zip(survival, survival[1:])]
    left = rate*sum(mass)
    late = [arb(0)]*len(mass)
    for i in reversed(range(len(mass))):
        if mass[i] > left:
            late[i] = rate*left
            print('split gate, fraction in latest fifth', GATES[i], float(left/mass[i]))
            break
        late[i] = rate*mass[i]
        left -= mass[i]
    assert abs(sum(late)-rate**2*sum(mass)) < arb(2)**-150
    return survival, mass, late


def outcomes(data, percent, price):
    survival, mass, late = data
    s, q = survival[0], survival[-1]
    hit = arb('.99')
    rate = arb('.2')
    eligible = q*hit**2
    overlap = arb(percent)/100
    # Fail opening, fail first score, fail second score, or fail an exact later gate.
    base = arb('.031')
    score = base+arb('.010')
    both = score+arb('.500')
    rejected = [(1-s, base),
                ((s-q)*(1-rate)+q*(1-hit), score),
                ((s-q)*rate*(1-rate)+q*hit*(1-hit), both)]
    cost = both
    for (u, v), fail, hard in zip(GATES, mass, late):
        cost += arb('.01')+arb(price)*(v-u)/10**6
        keep = (1-overlap)*rate**2*fail+overlap*hard
        rejected.append((keep, cost))
    assert abs(sum(w for w, x in rejected)+eligible-1) < arb(2)**-150
    return eligible, cost, rejected


def stopped_series(rank, count, ratio):
    """Sum (j+1 if rank=2 else 1)*ratio**j over 0 <= j < count."""
    if rank == 1:
        return (1-ratio**count)/(1-ratio)
    return (1-ratio**count*(1+count*(1-ratio)))/(1-ratio)**2


def lower(rank, n, budget, model, tilt):
    q, c, rejected = model
    z = arb(tilt)/c
    weighted = sum(w*(z*x).exp() for w, x in rejected)
    count = n-rank+1
    unrestricted = q**rank*stopped_series(rank, count, 1-q)
    late = q**rank*((rank*c-budget)*z).exp()*stopped_series(rank, count, weighted)
    assert 0 < late < unrestricted < 1
    return unrestricted-late, late


def ceiling(model, theta):
    q, c, rejected = model
    mu = sum(w*x for w, x in rejected)/(1-q)
    moment = sum(w*x*x for w, x in rejected)/(1-q)
    time = calendar(2, 0, 1)
    t = (time-2*c+moment/mu)/mu
    decay = -(1-q).log()
    tail = (-decay*t).exp()
    value = 1-tail*(1+q*t)
    slope = tail*(decay*(1+q*t)-q)
    assert t > 2/decay-1/q and slope > 0 and value-t*slope > 0
    print('nonmark mean, renewal bound, tangent intercept', *map(float, (mu, t, value-t*slope)))
    return theta+theta*(1-theta)*value


def counts(data, model):
    """Expected screen work per complete potential prefix, before stopping for proofs."""
    survival = data[0]
    eligible, _, rejected = model
    reach = eligible
    retained = [None]*len(GATES)
    for i in reversed(range(len(GATES))):
        reach += rejected[3+i][0]
        retained[i] = reach
    for cut in (32, 1_000_000, 50_000_000):
        j = next(i for i, (u, v) in enumerate(GATES) if u >= cut)
        visits = []
        for law in (survival, retained):
            slots = sum(law[j:len(GATES)])*PREFIX
            increments = PREFIX*sum(law[i]*(v-u) for i, (u, v) in enumerate(GATES) if i >= j)
            visits.extend((slots, increments))
        print('depth, original visits and bits, retained visits and bits', GATES[j][0], *map(float, visits))


def examples():
    data = demand()
    s, q = data[0][0], data[0][-1]
    theta = arb('1.072372817422421e-7')/q
    first = calendar(1, 0, 944)
    second = calendar(2, 0, 624)
    print('first and second clocks, mark success', *map(float, (first, second, theta)))
    print('expected score A and B calls', float(PREFIX*s), float(PREFIX*(q*99+(s-q)*20)/100))
    for price, overlap, tilt1, tilt2 in (
        (6000, 0, '5', '4.95'),
        (6000, 35, '4.65', '2.45'),
        (6000, 60, '3.75', '1.05'),
        (6000, 100, '2.25', '.35'),
        (3750, 100, '4.05', '1.70'),
        (8800, 0, '5', '3.55'),
    ):
        model = outcomes(data, overlap, price)
        print('price, overlap, eligible, full cost', price, overlap, *map(float, model[:2]))
        a, debit1 = lower(1, WHOLE, first, model, tilt1)
        b, debit2 = lower(2, PREFIX, second, model, tilt2)
        net = theta*(a+(1-theta)*b)-ball(LOSS+DEBIT)
        upper = ceiling(model, theta)
        print('debits, net, ceiling', *map(float, (debit1, debit2, net, upper)))
        if price == 6000 and overlap >= 60:
            assert upper < arb('.50')
        else:
            assert net > arb('.50')
        if price == 6000:
            counts(data, model)


def controls():
    # Individual score rates at each depth and overall joint outcomes stay fixed.
    pairs = []
    for coupled in (False, True):
        table = {}
        for d, u, v in product(range(5), repeat=3):
            a = u == 0
            b = v == 0
            if coupled:
                b = u == int(d != 4)
            table[d, u, v] = (a, b)
        for d in range(5):
            block = [table[d, u, v] for u, v in product(range(5), repeat=2)]
            assert sum(a for a, b in block) == sum(b for a, b in block) == 5
        pairs.append(sorted(table.values()))
        selected = [d for (d, u, v), flags in table.items() if all(flags)]
        assert sum(selected) == (20 if coupled else 10)
    assert pairs[0] == pairs[1]

    # Brute-force serial probabilities and tilted late losses for five iid openings.
    q = arb(1)/4
    prices = (3, 1, 2)
    model = (q, arb(3), [(q, arb(1)), (2*q, arb(2))])
    cases = 0
    for rank in (1, 2):
        z = arb('.45')/3
        exact = weighted = arb(0)
        budget = 10
        for row in product(range(3), repeat=5):
            if row.count(0) < rank:
                continue
            end = [i for i, v in enumerate(row) if v == 0][rank-1]+1
            probability = arb(2)**row.count(2)/4**5
            cost = sum(prices[v] for v in row[:end])
            exact += probability*int(cost <= budget)
            weighted += probability*((cost-budget)*z).exp()
            cases += 1
        bound, debit = lower(rank, 5, budget, model, '.45')
        assert bound < exact and abs(debit-weighted) < arb(2)**-140
    print('score patterns and eligible deadline paths', 2*5**3, cases)


if __name__ == '__main__':
    with ctx.workprec(192):
        controls()
        examples()
