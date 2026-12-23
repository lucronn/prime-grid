"""Ordinary suffix stopping under the shared two-band draw."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as F
from itertools import product
from math import comb, sqrt

import prime_norm_window_wheel_caps as caps
import prime_norm_window_wheel_anchor as anchor


def root(value):
    return value.sqrt() if isinstance(value, D) else sqrt(value)


def rates(number, exponent=61):
    q = D(2)**exponent
    count = 2*q/(2*q).ln()-D("1.25506")*q/q.ln()
    weight = D("1.00001")*((caps.R+128+exponent+1)//exponent)/count
    d1 = 2*weight+5/q
    d2 = 2*root(weight)+5/q
    failure = (1-2*count/q)**4096+363*2*q/D(2)**166
    assert failure + caps.N*D(2)**-86 < D(2)**-59
    if exponent == 61:
        assert d1 < caps.DELTA1 and d2 < caps.DELTA2
        d1, d2 = caps.DELTA1, caps.DELTA2

    def constants(lo, hi):
        padded = hi*(1+D(2)**-91)
        return lo, hi, hi-lo+d2*root(padded), padded*(hi+d1)

    values = (*constants(caps.PL, caps.PU), *constants(caps.OL, caps.OU),
              d1, caps.ERRORS+caps.PAD)
    return tuple(number(value) for value in values)


def parameters(g, length, values):
    pl, pu, dp, ep, ol, ou, do, eo, delta, errors = values
    x, u = length*pl, length*pu
    prob = 1-(1-x)**g
    slope = g*(1-x)**(g-1)
    penalty = prob-slope*x
    spread = length*dp
    pair = length*(length-1)*ep
    w = x+spread**2/pair
    alpha = penalty/(2*x*x)*(1+w/root(w*w-x*x))
    alpha = max(comb(g, 2), alpha)
    beta = slope/2+alpha*x-root(alpha*(alpha*x*x-penalty))
    if isinstance(x, D):
        beta += D("1e-35")
        assert beta > 0
        assert (slope+2*alpha*x-2*beta)**2 < 4*alpha*(alpha*x*x-penalty)
        assert prob+slope*(1-x)-alpha*(1-x)**2 < 0
        assert slope < 2*alpha*(1-x)
    net = prob-alpha*spread**2-beta*pair-errors
    n = g*length
    within = n*(length-1)
    cross = n*(n-length)
    mean = n*ou
    var = mean+within*(eo-ol**2)+cross*(ou**2+do**2-ol**2)
    drift = length*ol
    fluctuation = length*do
    padding = 1+D(2)**-91 if isinstance(ou, D) else 1.0
    mixed = padding*(ou*pu+delta*root(ou*pu))
    terminal = u+length*(length-1)*mixed/2
    bias = g*fluctuation*root(u**2+spread**2)
    covariance = g*fluctuation*spread
    return dict(g=g, length=length, net=net, mean=mean, var=var,
                x=x, u=u, spread=spread, drift=drift, terminal=terminal,
                bias=bias, covariance=covariance, alpha=alpha, beta=beta,
                fluctuation=fluctuation, pair=pair, refined=False)


def refine(row, alpha=None):
    g, length = row["g"], row["length"]
    if alpha is None:
        curvature = comb(g, 2)
        constraints = anchor.constraints(g, row["x"])
        options = []
        for j in range(20, 61):
            candidate = round(curvature*j/20)
            beta = anchor.penalty(constraints, row["x"], candidate, False)
            if beta is not None:
                cost = candidate*row["spread"]**2+beta*row["pair"]
                options.append((cost, candidate))
        cost, alpha = min(options)
        row["net"] = constraints[-1][0]-cost-float(caps.ERRORS)
    else:
        row["net"], row["beta"] = anchor.certify(g, length, alpha)
        row["net"] += alpha*((length*caps.PRIME_DEV)**2-row["spread"]**2)
        row["net"] += row["beta"]*(length*(length-1)*caps.PRIME_PAIR-row["pair"])
    row["refined"] = True
    row["alpha"] = alpha
    return row


def debit(row, cap):
    diff = row["mean"]-cap
    moment = root(row["var"]+diff**2)
    upper = row["u"]
    rms = root(upper**2+row["spread"]**2)
    weighted = ((upper if diff >= 0 else row["x"])*diff
                + row["covariance"] + rms*moment)/2
    numerator = weighted+row["terminal"]
    drift = row["drift"]
    if not row["refined"]:
        return (numerator+row["bias"])/drift
    multiplier = row["g"]*row["x"]/drift
    linear = row["g"]*row["spread"]+multiplier*row["fluctuation"]
    norm = (linear+root(linear**2+4*multiplier*numerator))/2
    return (numerator+row["fluctuation"]*norm)/drift


def optimize(rows):
    best = {}
    for row in rows:
        room = row["net"]-.5
        if room <= 0:
            continue
        g = row["g"]
        start = int(row["mean"]-1)
        end = 2700
        if start >= end:
            continue
        if debit(row, start) <= room:
            start = 0
        if debit(row, end) > room:
            continue
        while end > start+1:
            mid = (end+start)//2
            if debit(row, mid) <= room:
                end = mid
            else:
                start = mid
        assert debit(row, end-1) > room >= debit(row, end)
        key = (2*end+g, end, g, row["length"], row["alpha"] if row["refined"] else 0)
        for label in ("all", "original" if g == 16 else "extra"):
            if label not in best or key < best[label]:
                best[label] = key
    return best


def verify(label, key, exponent=61):
    calls, cap, g, length, alpha = key
    row = parameters(g, length, rates(D, exponent))
    if alpha:
        refine(row, alpha)
    post = row["net"]-debit(row, cap)
    assert row["net"]-debit(row, cap-1) < D(".5") <= post
    assert 0 < length <= caps.LENGTH and g*length <= caps.N
    if exponent == 61:
        assert caps.moments([length]*g) == (row["mean"], row["var"])
    tape = (166096644+4096*(exponent-1)+3*(g+1)*166+7)//8
    free = caps.YEAR-caps.CHARGED
    endpoint = int(row["mean"]+root(row["var"]*(1/(row["net"]-D(".5"))-1)))
    assert caps.risk(endpoint, row["mean"], row["var"], False) <= row["net"]-D(".5")
    previous = row["net"]-debit(row, cap-1)
    print(label, key, "post", float(post), "previous", float(previous),
          "tape", tape, "seconds", float(free/calls), "Cantelli", 2*endpoint+g,
          "setup per panel", float((free-(g-1)*9400)/calls))
    print({k: float(row[k]) for k in ("net", "mean", "var", "alpha", "beta", "terminal")})


def occupancy(tape):
    return sum(bool(x) for x in tape)


def direct(tapes, cap):
    marks = [v for tape in tapes for v in tape if v]
    return 1 in marks[:cap]


def suffix(tapes, cap):
    used = calls = 0
    for tape in tapes:
        i = 0
        while i < len(tape) and used < cap:
            i = next((j for j in range(i, len(tape)) if tape[j]), len(tape))
            calls += 1
            if i == len(tape):
                break
            calls += 1
            used += 1
            if tape[i] == 1:
                return True, calls
            i += 1
    return False, calls


def small_controls():
    stats = Counter()
    panels = list(product(range(3), repeat=2))
    for tapes in product(panels, repeat=3):
        for cap in range(7):
            result, calls = suffix(tapes, cap)
            assert result == direct(tapes, cap) and calls <= 2*cap+len(tapes)
            stats["suffix"] += 1
            stats["repeated panels"] += len(set(tapes)) < len(tapes)
    laws = [((0, 0), (2, 1)), ((1, 0), (2, 2)), ((1, 1), (2, 1)),
            ((0, 0), (2, 2)), ((2, 0), (0, 1)), ((2, 1), (1, 2))]
    g = 3
    mixtures = []
    for law in laws:
        drift = F(sum(map(occupancy, law)), len(law))
        success = F(sum(1 in panel for panel in law), len(law))
        for cap in range(7):
            actual = missed = excess = lost_drift = no_prefix = 0
            for tapes in product(law, repeat=g):
                actual += any(1 in p for p in tapes) and not direct(tapes, cap)
                scores = list(map(occupancy, tapes))
                totals = [sum(scores[:i]) for i in range(g+1)]
                for terminal in law:
                    if 1 not in terminal:
                        continue
                    z = occupancy(terminal[:terminal.index(1)+1])
                    stop = next((j for j in range(g) if totals[j]+z > cap), g)
                    missed += g-stop
                    excess += max(0, totals[-1]+z-cap)
                    lost_drift += totals[-1]-totals[stop]
                    no_prefix += sum(totals[i] > cap for i in range(g))
            assert actual*len(law) <= missed
            assert missed*drift == lost_drift <= excess
            mixtures.append((F(missed, len(law)**(g+1)), success))
            stats["stops"] += 1
            stats["dropped prefix"] += actual*len(law) > no_prefix
            for other in laws:
                other_drift = F(sum(map(occupancy, other)), len(other))
                other_success = F(sum(1 in panel for panel in other), len(other))
                joint = (drift*success+other_drift*other_success)/2
                independent = (drift+other_drift)*(success+other_success)/4
                stats["shared dependence"] += joint > independent
        terminal_cost = sum(occupancy(p) for p in law if 1 in p)
        stats["independent cost"] += terminal_cost > len(law)*success*drift
    for (left, p), (right, q) in product(mixtures, repeat=2):
        x = (p+q)/2
        second = (left**2+right**2)/2
        rest = second-g*x*(left+right)/2
        assert rest <= 0 or rest**2 <= g*g*(p-q)**2*second/4
        stats["drift"] += 1
    assert all(stats[k] for k in ("dropped prefix", "independent cost", "shared dependence"))
    print(dict(stats))


if __name__ == "__main__":
    small_controls()
    values = rates(float)
    rows = (parameters(g, int(target/(g*values[5])), values)
            for g in range(16, 97) for target in range(2150, 2451, 2))
    first = optimize(rows)
    for label in ("all", "original"):
        verify(label, first[label])
    prior = (parameters(16, length, values)
             for length in range(4096, caps.LENGTH+1, 4096))
    verify("prior lengths", optimize(prior)["all"])
    def search(panel_counts, targets, distribution):
        return optimize(refine(parameters(g, int(target/(g*distribution[5])), distribution))
                        for g in panel_counts for target in targets)

    for exponent in (61, 62, 63, 64, 66, 70, 75, 80):
        distribution = rates(float, exponent)
        coarse = search(range(16, 121, 4), range(2170, 2321, 5), distribution)
        _, _, g, length, _ = coarse["all"]
        center = round(g*length*distribution[5])
        assert 16 < g < 120
        fine = search(range(g-4, g+5), range(center-6, center+7), distribution)
        verify(f"b={exponent}", fine["all"], exponent)
    earlier = (refine(parameters(g, length, values))
               for g, length in ((84, 64377), (16, 335872), (16, 352256), (16, 361582)))
    control = optimize(earlier)
    verify("84 control", control["extra"])
    verify("16 control", control["original"])
