"""Ordinary suffix inventory, cyclic local tests and the price of starting early."""

from collections import Counter
from decimal import Decimal as D, ROUND_CEILING
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import exp, sqrt

import prime_norm_window_wheel_caps as caps
from prime_norm_window_wheel_caps import (
    CHARGED, ERRORS, OCC_PAIR, PAD, YEAR, moments, risk, tangent,
)


PANELS = 16
ROUND = D(2)**-96
REFERENCE = (335872, 352256)


@cache
def data(length):
    gross, alpha, beta = tangent(PANELS, length)
    mean, variance = moments([length]*PANELS)
    return gross-ERRORS-PAD, mean, variance, alpha, beta


def cutoff(mean, variance, room):
    # Threshold for the continuous majorant of (1-C/K)_+.
    shock = variance*(1/room-1)
    gap = shock/((mean**2+3*shock).sqrt()+mean)
    return 2*(mean+gap)**2/(2*mean+3*gap+variance/gap)


def bill(length, local=D(1)):
    net, mean, variance, alpha, beta = data(length)
    weight = 1+1/local
    if net <= D(".5")+ROUND:
        return None
    threshold = cutoff(mean, variance, (net-D(".5")-ROUND)/weight)
    # In units of a suffix call. For local=1/4 each remaining unit buys four checks.
    if local == 1:
        units = (2*threshold).to_integral_value(rounding=ROUND_CEILING)
        charged = units/2
    else:
        charged = threshold.to_integral_value(rounding=ROUND_CEILING)
        units = (1+local)*charged+max(D(0), local-1)
    total = units+PANELS
    return total, length, charged, net, mean, variance, alpha, beta


def audit(row, local=D(1)):
    total, length, charged, net, mean, variance, alpha, beta = row
    weight = 1+1/local
    after = net-ROUND-weight*risk(charged, mean, variance, True)
    prior = charged-(D(".5") if local == 1 else 1)
    previous = net-ROUND-weight*risk(prior, mean, variance, True)
    assert previous < D(".5") <= after
    print("inventory", length, "local", local, "cost", total, "C", charged,
          "mu,var", float(mean), float(variance), "tangent", alpha, float(beta),
          "net", float(net), "post", float(after), "prior", float(previous),
          "seconds", float((YEAR-CHARGED)/total))


def optimize():
    grid = set(range(320000, 380001, 1000)).union(REFERENCE)

    def best(local=D(1)):
        return min(row for length in grid if (row := bill(length, local)))

    for width, step in ((1000, 50), (50, 1)):
        center = best()[1]
        grid.update(range(center-width, center+width+1, step))
    winner = best()
    center = winner[1]
    for length in (*REFERENCE, center-1, center, center+1):
        audit(bill(length))
    for local in (D(".25"), D(4), D(10)):
        audit(best(local), local)
    priority = []
    for length in grid:
        net, mean, variance, _, _ = data(length)
        fee = D(PANELS*length)*(PANELS*length-1)/2**129
        if net > D(".5")+fee:
            price = cutoff(mean, variance, net-D(".5")-fee)
            priority.append((PANELS+2*int(price.to_integral_value(rounding=ROUND_CEILING)), length))
    print("grid", len(grid), "best priority", min(priority),
          "inventory bytes", 3*(int(winner[0])-PANELS))
    assert winner[0] < 4700
    return center


def early(tested):
    # Binary floats used for the screening grid only. Round the winner again below.
    for length in tested:
        net, mean, var, _, _ = data(length)
        mu, variance = float(mean), float(var)
        room = float(net-D(".5"))
        winner = None
        for d in range(4, 513, 4):
            positions = PANELS*(length+d-1)
            pairs = float(OCC_PAIR)*PANELS*d*(d-1)*(3*length-d-1)/6
            for attempts in range(16, 513, 16):
                def loss(c):
                    # Use a looser positive-part expectation with denominator c.
                    t = c-mu
                    excess = (sqrt(variance+t*t)-t)/(2*c)
                    a = attempts*d*c/positions
                    reject = exp(-a)+8*exp(-2)*pairs/(a*d*c)
                    return excess+pairs/(2*d*c)+reject
                # The analytic bound is decreasing, including below the mean.
                lo, hi = 1, 4000
                if loss(hi) > room:
                    continue
                while lo+1 < hi:
                    mid = (lo+hi)//2
                    if loss(mid) <= room:
                        hi = mid
                    else:
                        lo = mid
                candidate = (2*hi+attempts+PANELS+1, hi, d, attempts)
                if winner is None or candidate < winner:
                    winner = candidate
        assert winner
        calls, cap, d, attempts = winner
        pairs = OCC_PAIR*PANELS*d*(d-1)*(3*length-d-1)/6
        for c in (cap, cap-1):
            t = c-mean
            a = D(attempts*d*c)/(PANELS*(length+d-1))
            loss = ((var+t*t).sqrt()-t)/(2*c)+pairs/(2*d*c)
            loss += (-a).exp()+8*D(-2).exp()*pairs/(a*d*c)
            # Each uniform position is drawn by scaling a 128-bit word.
            post = net-loss-D(attempts*PANELS*(length+d-1))/2**128
            assert (post >= D(".5")) == (c == cap)
            if c == cap:
                print("early", length, winner, "post", float(post))


def inventory(flags, lengths, budget, word, size):
    # Each head call exhausts the remainder or returns one occupied index.
    indices = []
    start = calls = 0
    for length in lengths:
        pos, end = start, start+length
        while True:
            if calls >= budget:
                return [], calls
            calls += 1
            while pos < end and not flags[pos]:
                pos += 1
            if pos == end:
                break
            # Even if later panels are empty, reaching this many heads leaves no local call.
            if len(indices)+1+len(lengths) >= budget:
                return [], calls
            indices.append(pos)
            pos += 1
        start = end
    k = len(indices)
    if not k:
        return [], calls
    first = word*k//size
    selected = (indices[first:]+indices[:first])[:budget-calls]
    return selected, calls+len(selected)


def small_inventory():
    stats = Counter()
    for n in range(2, 9):
        lengths = [n//2, n-n//2]
        for flags in product((0, 1), repeat=n):
            k = sum(flags)
            for budget in range(2, 2*n+3):
                tries = 16
                counts = Counter()
                for word in range(tries):
                    selected, calls = inventory(flags, lengths, budget, word, tries)
                    assert calls <= budget and len(selected) == len(set(selected))
                    assert all(flags[j] for j in selected)
                    counts.update(selected)
                extent = max(0, min(k, budget-2-k))
                assert counts.total() == tries*extent
                for j, flag in enumerate(flags):
                    if flag:
                        assert abs(counts[j]*k-tries*extent) < k
                        stats["wrong half budget"] += counts[j] < tries and 2*k == budget-1
                        stats["biased"] += counts[j]*k != tries*extent
                stats["budgets"] += 1
    assert stats["biased"] and stats["wrong half budget"]
    print("inventory checks", dict(stats))


def small_windows():
    stats = Counter()
    for length in range(2, 9):
        for flags in product((0, 1), repeat=length):
            occupied = [i for i, flag in enumerate(flags) if flag]
            k = len(occupied)
            if not k:
                continue
            for d in range(1, length+1):
                windows = [tuple(i for i in occupied if left <= i < left+d)
                           for left in range(1-d, length)]
                hits = [w[0] for w in windows if w]
                mass = len(hits)
                pairs = sum(max(d-(j-i), 0) for i, j in combinations(occupied, 2))
                assert sum(map(len, windows)) == d*k
                assert sum(len(w)**2 for w in windows) == d*k+2*pairs
                assert mass*(d*k+2*pairs) >= (d*k)**2
                stats["biased starts"] += len(set(Counter(hits).values())) > 1
                for cap in range(1, k+1):
                    # Designate any one prime. The worst of its bad cyclic starts is enough.
                    weights = [hits.count(i) for i in occupied]*2
                    worst = max(sum(weights[j:j+k-cap]) for j in range(k))
                    assert worst*k*d*k <= (k-cap)*(d*k+2*pairs)*mass
                    assert worst*2*d*cap*k <= mass*(2*d*cap*(k-cap)+pairs*k)
                    stats["prime sets"] += 1
                stats["windows"] += 1
    assert stats["biased starts"]
    print("window checks", dict(stats))


def stream():
    stats = Counter()
    for k in range(1, 13):
        for budget in range(k+1, 2*k+1):
            half = budget//2
            limit = F(half, half+2*k-budget)
            assert F(budget-k, k) <= limit <= 1
            for r in range(k+1):
                for subset in combinations(range(1, k+1), r):
                    if not r or r+subset[-1] > budget:
                        continue
                    charge = r+(half-budget+k)*(subset[-1] == k)
                    assert charge <= half
                    stats["admissible paths"] += 1
            stats["caps"] += 1
    print("one stream", dict(stats))


def constraints(g, x):
    """(intercept, slope, curvature, multiplier) in the centered comparison."""
    y = 1-(1-x)**g
    z = g*(1-x)**(g-1)
    curvature = g*(g-1)//2
    rows = []
    for k in (1, 2):
        xk = x/(k+1)
        yk = 1-(1-xk)**g
        zk = g*(1-xk)**(g-1)/(k+1)
        rows.append((y-yk, z-zk, type(x)(curvature)/(k+1)**2, k))
    rows.append((y, z, 0, 3))
    return rows


def penalty(rows, x, alpha, decimal):
    lower = 0
    for delta, linear, curvature, k in rows:
        a = alpha-curvature
        gap = a*x*x+linear*x-delta
        if gap <= 0:
            return None
        root = (a*gap).sqrt() if decimal else sqrt(a*gap)
        lower = max(lower, (linear+2*a*x-2*root)/k)
    return lower


def float_rule(g, length):
    x = length*float(caps.PL)
    var = (length*float(caps.PRIME_DEV))**2
    pair = length*(length-1)*float(caps.PRIME_PAIR)
    rows = constraints(g, x)
    curvature = g*(g-1)//2

    def score(a):
        beta = penalty(rows, x, a, False)
        if beta is None:
            return float("inf"), a
        return a*var+beta*pair, a

    _, alpha = min(score(round(curvature*j/20)) for j in range(20, 121))
    width = (curvature+39)//40+1
    loss, alpha = min(score(a) for a in range(max(curvature, alpha-width), alpha+width+1))
    return rows[-1][0]-loss-float(ERRORS), alpha


def certify(g, length, alpha):
    x = length*caps.PL
    rows = constraints(g, x)
    y, z, _, _ = rows[-1]
    beta = penalty(rows, x, alpha, True)+D("1e-35")
    assert alpha >= g*(g-1)//2 and beta > 0
    assert y+z*(1-x)-alpha*(1-x)**2 < 0 and z < 2*alpha*(1-x)
    for delta, linear, curvature, k in rows:
        a = alpha-curvature
        c = delta-linear*x-a*x*x
        b = linear+2*a*x-k*beta
        assert c < 0 and (b <= 0 or b*b < -4*a*c)
    pair = length*(length-1)*caps.PRIME_PAIR
    penalty_cost = alpha*(length*caps.PRIME_DEV)**2+beta*pair
    return y-penalty_cost-ERRORS-PAD, beta


def screen(g, length):
    net, alpha = float_rule(g, length)
    if net <= .5:
        return []
    mean, variance = map(float, moments([length]*g))
    out = []
    for weight in (1, 2):
        room = (net-.5)/weight
        shock = variance*(1/room-1)
        t = shock/(sqrt(mean**2+3*shock)+mean)
        limit = 2*(mean+t)**2/(2*mean+3*t+variance/t)
        out.append((weight, (g+2*limit, g, length, alpha)))
    return out


def refinement():
    best = {}
    for g in range(12, 33):
        for total in range(5180000, 5540001, 2000):
            for weight, row in screen(g, total//g):
                for key in ((weight, g), (weight, 0)):
                    best[key] = min(row, best.get(key, row))
    winners = {}
    for weight in (1, 2):
        for fixed in (16, 0):
            _, g, length, _ = best[weight, fixed]
            radius = 2000//g+2
            row = min(dict(screen(g, j))[weight] for j in range(length-radius, length+radius+1))
            _, g, length, alpha = row
            winners[g, length] = alpha
            print("screen", weight, fixed, row)
    for length in (*REFERENCE, 337726):
        winners[16, length] = float_rule(16, length)[1]
    for (g, length), alpha in sorted(winners.items()):
        lower, beta = certify(g, length, alpha)
        mean, var = moments([length]*g)
        n = length*g
        tape = (166096644+4096*60+3*(g+1)*166+7)//8
        assert g <= 32 and length < 2**19 and n < 2**23
        print("certified", g, length, alpha, float(beta), float(lower),
              "mean,var", float(mean), float(var))
        for weight in (1, 2):
            fee = ROUND if weight == 2 else D(n)*(n-1)/2**129
            step = D(1)/weight
            c = cutoff(mean, var, (lower-fee-D(".5"))/weight)
            c = (c/step).to_integral_value(rounding=ROUND_CEILING)*step
            post = lower-fee-weight*risk(c, mean, var, True)
            prev = lower-fee-weight*risk(c-step, mean, var, True)
            assert prev < D(".5") <= post
            calls = int(2*c+g)
            seed = tape+(12 if weight == 2 else 16*n)
            print("cost", weight, calls, float(post), float(prev), seed,
                  "seconds", float((YEAR-CHARGED)/calls))


def matched():
    # At the same 16 panels, count and winner criterion as the original ordinary scan.
    length = 352256
    old = bill(length)[0]
    net, mean, variance, _, _ = data(length)
    c = 2645
    assert net-risk(c, mean, variance, False) > D(".5")
    assert net-risk(c-1, mean, variance, False) < D(".5")
    base = 2*c+PANELS
    for count in (old, 4654, 4548):
        print("compared to", base, "calls", count, "variable savings",
              float(100*(1-D(count)/base)), "fixed unit",
              float(100*(1-(CHARGED+count)/(CHARGED+base))),
              "per call ceiling", float((YEAR-CHARGED)/count))


def tangent_checks():
    stats = Counter()
    for g, length in ((12, 440000), (16, 337726), (32, 167000)):
        x = length*float(caps.PL)
        y = 1-(1-x)**g
        slope = g*(1-x)**(g-1)
        _, alpha = float_rule(g, length)
        _, beta = certify(g, length, alpha)
        for m_int in range(101):
            m = m_int/100
            bound = y+slope*(m-x)-alpha*(m-x)**2
            for v in range(41):
                u = m*v/10
                hit = max((2*k*m-u)/(k*(k+1)) for k in (1, 2, 3))
                actual = 1-(1-max(0, hit))**g
                assert actual+1e-12 >= bound-float(beta)*u
                stats["moment pairs"] += 1
        for n in range(1, 12):
            for pos in range(1, 33):
                m = F(pos*n, 32)
                u = m*(n-1)
                lower = max((2*k*m-u)/(k*(k+1)) for k in (1, 2, 3))
                assert lower <= F(pos, 32)
                stats["tight"] += lower == F(pos, 32)
                stats["improved"] += lower > max(0, m-u/2)
    print("tangent controls", dict(stats))


if __name__ == "__main__":
    tested = (*REFERENCE, optimize())
    refinement()
    tangent_checks()
    matched()
    early(tested)
    small_inventory()
    small_windows()
    stream()
