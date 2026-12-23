"""Closed-form price of the active panel constraint and matched gap controls."""

from decimal import Decimal as D, ROUND_CEILING, getcontext
from math import comb

import prime_norm_window_wheel_anchor as anchor
import prime_norm_window_wheel_caps as caps
import prime_norm_window_wheel_ordered as ordered
import prime_norm_window_wheel_suffix as suffix


getcontext().prec = 65


def optimize_rule(row):
    g, x = row["g"], row["x"]
    constraints = anchor.constraints(g, x)
    delta, linear, curvature, _ = constraints[0]
    h = delta-linear*x
    assert h > 0
    ratio = row["spread"]**2/(2*row["pair"])
    w = x+ratio
    # Avoid subtracting two nearly equal squares for wide denominators.
    a = h/(2*x*x)*(1+w/ordered.root(ratio*(w+x)))
    return max(g*(g-1)//2, a+curvature)


def uniform(g, length, rates, exact):
    row = ordered.parameters(g, length, rates)
    alpha = optimize_rule(row)
    if exact:
        ordered.refine(row, alpha)
        x = row["x"]
        constraints = anchor.constraints(g, x)
        beta = anchor.penalty(constraints, x, alpha, True)
        assert abs(row["beta"]-beta) < D("1e-32")
        net = constraints[-1][0]-alpha*row["spread"]**2-row["beta"]*row["pair"]-rates[-1]
        assert abs(net-row["net"]) < D("1e-40")
        delta, linear, curvature, _ = constraints[0]
        h = delta-linear*x
        a = alpha-curvature

        def derivative(u):
            return row["spread"]**2+row["pair"]*(
                2*x-(2*u*x*x-h)/(u*(u*x*x-h)).sqrt())

        if alpha > comb(g, 2):
            assert derivative(a*D(".999999")) < 0 < derivative(a*D("1.000001"))
        else:
            assert derivative(a) >= 0
        row["active"] = anchor.penalty(constraints[:1], x, alpha, True) == beta
    else:
        constraints = anchor.constraints(g, row["x"])
        beta = anchor.penalty(constraints, row["x"], alpha, False)
        row["net"] = constraints[-1][0]-alpha*row["spread"]**2-beta*row["pair"]-rates[-1]
    return row


def floor_cost(row, weight, exact):
    n = row["g"]*row["length"]
    fee = anchor.ROUND if weight == 2 else D(comb(n, 2))/2**128
    room = (row["net"]-.5)/weight if not exact else (row["net"]-D(".5")-fee)/weight
    if room <= 0:
        return float("inf")
    mu, variance = row["mean"], row["var"]
    if not exact:
        shock = variance*(1/room-1)
        t = shock/(ordered.root(mu**2+3*shock)+mu)
        return row["g"]+4*(mu+t)**2/(2*mu+3*t+variance/t)
    c = anchor.cutoff(mu, variance, room)
    cap = (c*weight).to_integral_value(rounding=ROUND_CEILING)/weight
    result = row["net"]-fee-weight*caps.risk(cap, mu, variance, True)
    prior = row["net"]-fee-weight*caps.risk(cap-1/D(weight), mu, variance, True)
    assert result >= D(".5") > prior
    return int(row["g"]+2*cap), result, prior


def grid(exponent):
    rates = ordered.rates(float, exponent)
    best = {}
    for g in range(12, 37):
        for target in range(2170, 2291, 2):
            length = int(target/(g*rates[5]))
            row = uniform(g, length, rates, False)
            for weight in (1, 2):
                proposed = floor_cost(row, weight, False), g, length
                best[weight] = min(proposed, best.get(weight, proposed))
    for weight in (1, 2):
        _, g, length = best[weight]
        assert 12 < g < 36
        span = int(2/(rates[5]*g))+2
        for l in range(length-span, length+span+1):
            row = uniform(g, l, rates, False)
            best[weight] = min((floor_cost(row, weight, False), g, l), best[weight])
    return best


def obstruction(row, calls, exponent):
    g, length = row["g"], row["length"]
    n = g*length
    available = ordered.rates(D, exponent)
    assert available[6] <= caps.OCC_DEV and available[8] <= caps.DELTA1
    # Exact integer equalities of offsets have the full numerator atom bound.
    risk = D(comb(g, 2))*(2*length-1)*D(2)**(1-exponent)+D(2)**-120+D(2)**-59
    limit = 10**7
    low, high, width = suffix.empty_rates(limit)
    sd = suffix.weighted_deviation(g, high, width, high, length)
    chance = suffix.lower_tail(n*low, sd, calls)+risk
    low, high, width, second = suffix.weighted_rates(limit)
    scale = D(2*(limit-200))/(8*2**30)
    mu = scale*(n*low-calls)
    sd = scale*suffix.weighted_deviation(g, high, width, second, length)
    endpoint = mu-sd*((D(".5")+risk)/(D(".5")-risk)).sqrt()
    print("obstruction", float(chance), float(mu), float(sd), float(endpoint))
    assert chance < D(".01") and endpoint > 20


def main():
    for exponent in (61, 63, 64, 70, 80):
        winners = grid(exponent)
        rates = ordered.rates(D, exponent)
        baseline = uniform(22, 244475, rates, True)
        print("reference", exponent, floor_cost(baseline, 2, True)[0])
        for weight, (_, g, length) in winners.items():
            row = uniform(g, length, rates, True)
            calls, result, prior = floor_cost(row, weight, True)
            n = g*length
            assert length < 2**19 and n < caps.N
            seed = (166096644+4096*(exponent-1)+3*(g+1)*166+7)//8
            seed += 12 if weight == 2 else 16*n
            print(exponent, weight, g, length, calls, float(row["alpha"]), float(row["beta"]),
                  row["active"], float(row["net"]), float(result), float(prior), seed,
                  float((caps.YEAR-caps.CHARGED)/calls))
            if exponent == 63 and weight == 2:
                obstruction(row, calls, exponent)


if __name__ == "__main__":
    main()
