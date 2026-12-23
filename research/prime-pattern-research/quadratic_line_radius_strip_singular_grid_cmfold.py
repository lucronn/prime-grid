"""Aggregate one complete leading layer by a short binary recurrence."""

from collections import Counter, defaultdict
from math import comb
from time import process_time

from flint import nmod_poly

from quadratic_line_radius_strip_singular_grid_cmcheck import field_class, multiply, trace_polynomial
from quadratic_line_radius_strip_singular_grid_tracemode import coordinates, order


LAST = 15


def indices():
    table = defaultdict(list)
    for i in range(3, (1 << (LAST-3))+2, 2):
        s = i.bit_length()-1+3*(i.bit_count()-1)
        if s <= LAST:
            table[s].append(i)
    return table


def evaluate(a, mul, length):
    # Store the four latest squares, in a circular buffer.
    squares = [mul(a, a), 0, 0, 0]
    values = []
    for step in range(length):
        if step:
            g = squares[(step-1) % 4] ^ mul(a, squares[step % 4])
            squares[step % 4] = mul(g, g)
        values.append(mul(a, squares[step % 4]))
    return values


def quotient_traces(poly, length):
    d = poly.bit_length()-1
    modulus = nmod_poly([(poly >> i) & 1 for i in range(d, -1, -1)], 2)
    derivative = modulus.derivative()
    a = nmod_poly([0, 1], 2) % modulus
    squares = [a*a % modulus]+[nmod_poly([], 2)]*3
    result = []
    for step in range(length):
        if step:
            g = (squares[(step-1) % 4]+a*squares[step % 4]) % modulus
            squares[step % 4] = g*g % modulus
        trace_poly = a*squares[step % 4]*derivative % modulus
        result.append(int(trace_poly[d-1]))
    return result


def reference(parameters, mul, table):
    sums = Counter()
    unseen = set(parameters)
    while unseen:
        a = min(unseen)
        value = a
        length = 0
        while value in unseen:
            unseen.remove(value)
            length += 1
            value = mul(value, value)
        assert value == a
        powers = [a]
        for _ in range(LAST-3):
            powers.append(mul(powers[-1], powers[-1]))
        for layer in table.values():
            for i in layer:
                value = 1
                for j in range(i.bit_length()):
                    if i >> j & 1:
                        value = mul(value, powers[j])
                for _ in range(length):
                    sums[i] ^= value
                    value = mul(value, value)
    assert set(sums.values()) <= {0, 1}
    return sums


def period_checks(a, mul, n, stats):
    denominator = [1]
    conjugate = a
    for _ in range(n):
        denominator.append(0)
        for i in range(len(denominator)-1, 0, -1):
            denominator[i] ^= mul(denominator[i-1], conjugate)
        conjugate = mul(conjugate, conjugate)
    assert conjugate == a and set(denominator) <= {0, 1}
    lags = [n+3*i for i, value in enumerate(denominator) if value]
    powers = {0}
    for d in range(1, 5):
        powers ^= {i+(1 << d)-1 for i in powers}
    assert max(powers) == 26
    values = evaluate(a, mul, 27*n)
    stats["too short"] += values[:n] != values[n:2*n]
    for j in range(n):
        residual = 0
        for power in powers:
            residual ^= values[j+n*power]
        stats["common recurrence errors"] += residual != 0
    for j in range(4*n, len(values)):
        residual = values[j]
        for lag in lags:
            residual ^= values[j-lag]
        assert not residual
        stats["recurrence checks"] += 1


def census(n, table):
    classes, mul = field_class(n)
    stats = Counter()
    products = defaultdict(lambda: 1)
    parents = defaultdict(Counter)
    width = 1 << (n-2)
    units = coordinates(width)
    moments = Counter()
    timings = Counter()
    for x, params in classes.items():
        label = (4 << n)-x*x
        start = process_time()
        polynomial, _ = trace_polynomial(label, stats)
        timings["CM"] += process_time()-start
        start = process_time()
        exact = reference(params, mul, table)
        timings["power enumeration"] += process_time()-start
        start = process_time()
        aggregate = quotient_traces(polynomial, LAST-3)
        timings["fold"] += process_time()-start
        period_checks(params[0], mul, n, stats)
        stats["classes"] += 1
        for r in range(n-1):
            address = r, x % (4 << r)
            products[address] = multiply(products[address], polynomial)
        for s, layer in table.items():
            expected = sum(exact[i] for i in layer) % 2
            value = aggregate[s-4]
            assert value == expected
            stats["individual checks"] += 1
            stats["largest errors"] += exact[layer[-1]] != value
            if value:
                moments[s] ^= units[x % (4*width)]
            for r in range(n-1):
                address = r, x % (4 << r)
                parents[address][s] ^= expected
    for key, product in products.items():
        assert quotient_traces(product, LAST-3) == [parents[key][s] for s in range(4, LAST+1)]
    stats["parent checks"] = len(parents)*len(table)
    stats["odd answers"] = sum(sum(v.values()) for v in parents.values())
    for s in range(4, min(LAST, n+2)+1):
        max_weight = 1+s//4
        zeros = s % 4
        ways = comb(s//4-1+zeros, zeros)
        leading = n-max_weight
        assert order(moments[s]) >= leading
        assert (order(moments[s]) == leading) == bool(ways % 2)
        stats["leading checks"] += 1
        stats["leading cancellations"] += ways % 2 == 0
    print(n, dict(stats), "CPU", {k: round(v, 6) for k, v in timings.items()})
    return stats


if __name__ == "__main__":
    table = indices()
    print("Layer cardinalities", [len(table[s]) for s in range(4, LAST+1)])
    total = sum((census(n, table) for n in (5, 7, 9, 11)), Counter())
    print("Total", dict(total))
    assert total["too short"] and total["common recurrence errors"]
    assert total["largest errors"] and total["leading cancellations"]
    n = 332_192_845
    s = 166_096_397
    degree = 1+s//4
    assert s % 4 == 1 and (s//4) % 2
    print("Production maximal weight, order, four-register bytes",
          degree, n-degree, 4*((n+7)//8))
