"""A complete Dirichlet logarithm, final linear panel sums, and their price."""

from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, gcd, isqrt, lcm, prod
from time import process_time

import prime_norm_window_wheel_caps as caps
import prime_norm_window_wheel_concurrent as concurrent
import prime_norm_window_wheel_ordered as ordered
from prime_norm_window_sampler_implicit import product as convolve


getcontext().prec = 65
SCALE = lcm(*range(1, 11))
MAXIMUM = factorial(10)//2
MODULUS = MAXIMUM//3
RING = SCALE*MODULUS
COEFF = [0] + [(-1)**(j-1)*(SCALE//j) for j in range(1, 11)]


def circuit(x, multiply, unit, reduce=True):
    """Four products, with all remaining combinations coefficientwise linear."""
    def combine(*terms):
        values = [sum(weight*row[i] for weight, row in terms) for i in range(len(x))]
        return [v % RING for v in values] if reduce else values

    u = multiply(x, x)
    v = multiply(u, u)
    block = multiply(combine((4, v), (-2383, u), (3666, x)),
                     combine((-7, v), (350, u), (11448, x)))
    q = combine((1, block), (-10842037, v), (-41968362, u), (16820372248, x))
    last = multiply(q, combine((9, u), (-10, x), (5823, unit)))
    return combine((1, last), (67729879077, v), (168203686282, u), (-97945027597584, x))


def formal():
    def ordinary(x, y):
        out = [0]*11
        for i in range(11):
            for j in range(11-i):
                out[i+j] += x[i]*y[j]
        return out

    x = [0, 1] + [0]*9
    assert circuit(x, ordinary, [1]+[0]*10, reduce=False) == COEFF
    allowed = [MAXIMUM//k for k in range(1, 5) if MAXIMUM % k == 0 and MAXIMUM//k > caps.LENGTH]
    assert allowed == [1814400, 907200, 604800]
    assert SCALE == 2520 and RING < 2**31 and SCALE*MAXIMUM > 2**32
    for modulus in allowed:
        for prime, degree in ((2, 8), (3, 9), (5, 5), (7, 7)):
            def order(n):
                v = 0
                while n % prime == 0:
                    n //= prime
                    v += 1
                return v
            assert order(modulus) > order(factorial(degree-1))
    print("formal ring and three admissible moduli", RING, allowed)


def ordered_tuples(singles, doubles=0, cubes=0):
    weak = [t**singles * comb(t+1, 2)**doubles * comb(t+2, 3)**cubes for t in range(11)]
    return [sum((-1)**(j-t)*comb(j, t)*weak[t] for t in range(j+1)) for j in range(11)]


def profiles():
    def score(row, degree):
        return sum(F((-1)**(j-1)*row[j], j) for j in range(1, degree+1))

    rows = [[1]+[0]*10]
    for _ in range(122):
        prev = rows[-1]
        rows.append([0]+[j*(prev[j]+prev[j-1]) for j in range(1, 11)])
    stats = Counter()
    for singles in range(1, 121):
        row = ordered_tuples(singles)
        doubled = ordered_tuples(singles, 1)
        assert row == rows[singles]
        assert all(2*x == y+z for x, y, z in zip(doubled, rows[singles+2], rows[singles+1]))
        for counts, expected in ((row, int(singles == 1)), (doubled, 0)):
            total = score(counts, 10)
            assert total.denominator == 1 and total % MAXIMUM == expected
            stats["admissible"] += 1
            stats["degree nine"] += score(counts, 9) % MAXIMUM != expected
            stats["full factorial"] += total % (2*MAXIMUM) != expected
        for name, counts in (("two doubles", ordered_tuples(singles, 2)),
                             ("cube", ordered_tuples(singles, 0, 1))):
            stats[name] += score(counts, 10) % MAXIMUM != 0
    assert score(ordered_tuples(9, 1), 10) == -MAXIMUM
    assert score(ordered_tuples(0, 0, 1), 10) == F(1, 3)
    assert all(stats[k] for k in ("degree nine", "full factorial", "two doubles", "cube"))
    for degree in range(2, 11):
        stirling = [1]
        for j in range(degree+1):
            stirling = [a-j*b for a, b in zip([0]+stirling, stirling+[0])]
        assert stirling[1] == (-1)**degree*factorial(degree)
        assert sum(stirling) == 0
        for index in range(1, degree+1):
            assert sum(c*r[index] for c, r in zip(stirling, rows)) == 0
        common = gcd(*(int(score(ordered_tuples(k), degree)) for k in range(2, 30)))
        assert common == factorial(degree)
        for k in range(1, 30):
            common = gcd(common, int(score(ordered_tuples(k, 1), degree)))
        assert common == factorial(degree)//2
        stats["signed Stirling"] += degree
    print("profiles and negative controls", dict(stats))


def table(limit, wheel):
    x = [int(i >= 2 and gcd(i, wheel) == 1) for i in range(limit+1)]
    unit = [0, 1]+[0]*(limit-1)
    started = process_time()
    values = circuit(x, lambda a, b: convolve(a, b, RING), unit)
    circuit_time = process_time()-started
    started = process_time()
    power = x
    direct = [SCALE*b for b in x]
    for j in range(2, 11):
        power = convolve(power, x, RING)
        direct = [(a+COEFF[j]*b) % RING for a, b in zip(direct, power)]
    direct_time = process_time()-started
    assert values == direct
    # Independent ordered factorizations, with the scale applied before reduction.
    checked = [0]*(limit+1)
    visits = 0
    def visit(number, depth):
        nonlocal visits
        if depth:
            visits += 1
            checked[number] += COEFF[depth]
        if depth == 10:
            return
        for factor in range(2, limit//number+1):
            if x[factor]:
                visit(number*factor, depth+1)
    visit(1, 0)
    assert values == [v % RING for v in checked]
    print("limit, wheel, tuple visits, four and nine product CPU ms",
          limit, wheel, visits, round(circuit_time*1000, 3), round(direct_time*1000, 3))
    return values


def trial(n):
    return n > 1 and all(n % i for i in range(2, isqrt(n)+1))


def panel_checks(values):
    labels = [161+360*i for i in range(61)]
    clean = []
    stats = Counter()
    for n in labels:
        powers = concurrent.factor(n)
        good = max(powers.values()) <= 2 and sum(e == 2 for e in powers.values()) <= 1
        clean.append(good)
        if good:
            assert values[n] == SCALE*trial(n)
            stats["valid"] += 1
            stats["wrong divisor sum"] += sum(values[d] for d in range(2, n+1) if n % d == 0) % RING != values[n]
        else:
            stats["discarded"] += 1
    for length, slope, start in product((3, 4, 5), (1, 2, 3, 5, 7, 11), range(len(labels))):
        last = start+(length-1)*slope
        if last >= len(labels) or not all(clean[start:last+1:slope]):
            continue
        panel = labels[start:last+1:slope]
        output = sum((i+1)*values[n] for i, n in enumerate(panel)) % RING
        reference = [i+1 for i, n in enumerate(panel) if trial(n)]
        assert output == SCALE*(sum(reference) % MODULUS)
        if len(reference) == 1:
            assert output//SCALE == reference[0]
        stats["panel"] += 1
        stats["multihit"] += len(reference) > 1
        step = 360*slope
        if gcd(step, panel[0]) > 1:
            assert not reference
            stats["nonprimitive"] += 1
            continue
        pairs = set()
        for d in range(2, isqrt(panel[-1])+1):
            if gcd(d, step) != 1:
                continue
            rank = -panel[0]*pow(step, -1, d) % d
            if rank < length and d*d < panel[rank]:
                pairs.add((rank, d, panel[rank]//d))
        expected = {(i, d, n//d) for i, n in enumerate(panel)
                    for d in range(2, isqrt(n)+1) if n % d == 0}
        assert pairs == expected
        stats["primitive"] += 1
    assert all(stats[k] for k in ("valid", "wrong divisor sum", "multihit", "nonprimitive", "primitive"))
    ends = (1, caps.LENGTH, MODULUS-caps.LENGTH)
    for addresses in ((), (ends[0],), (ends[1],), ends[1:], ends):
        assert (sum(SCALE*i for i in addresses) % RING)//SCALE == sum(addresses) % MODULUS
    assert sum(ends[1:]) % MODULUS == 0 and sum(ends) % MODULUS == 1
    assert ((SCALE*caps.LENGTH) % MODULUS)//SCALE != caps.LENGTH
    print("passing affine panel checks", dict(stats))


def mixtures():
    checked = biased = 0
    # Conditional count law in each state has three equiprobable offsets.
    laws = list(product(range(3), repeat=3))
    for left, right in product(laws, repeat=2):
        m = [F(sum(law), 3) for law in (left, right)]
        s = [F(law.count(1), 3) for law in (left, right)]
        b = [1-F(law.count(0), 3) for law in (left, right)]
        x, single = sum(m)/2, sum(s)/2
        loss = sum(F(sum(k*(k-1) for k in law), 3) for law in (left, right))/2
        assert x-single <= loss
        if x <= loss:
            continue
        sp2 = (m[0]-m[1])**2/4
        rs2 = sum((t-x)**2 for t in s)/2
        assert rs2 <= x*loss or (rs2-x*loss)**2 <= rs2*sp2
        for panels in (2, 3, 5):
            def continuation(t):
                return sum(max(0, 1-t)**j for j in range(panels))
            exact = sum(si*continuation(bi) for si, bi in zip(s, b))/2
            weighted = sum(si*mi for si, mi in zip(s, m))/(2*single)
            assert exact >= single*continuation(weighted)
            biased += exact < single*continuation(sum(b)/2)
            checked += 1
    assert biased
    print("panel mixtures, marginal substitutions failed", checked, biased)


def prices():
    rates = ordered.rates(D, 63)
    pl, pu, dp, ep = rates[:4]
    length = caps.LENGTH
    x = length*pl
    h = length*(length-1)*ep
    spread = length*dp
    root = (spread+(spread**2+4*x*h).sqrt())/2
    t = length*pu+root*spread/(x-h)
    repeat = D(2)**-27 + D(2)**-215
    print("x, ordered collision, continuation, repeat debit", x, h, t, repeat)
    for g in (10, 11):
        gross = (x-h)*sum((1-t)**j for j in range(g))
        floor = gross-rates[-1]-repeat
        same = concurrent.first(g, length, (*rates[:4], *rates[:4], *rates[8:]), True)
        assert abs(floor+repeat-same) < D("1e-50")
        assert (floor >= D(".50")) == (g == 11)
        print("panels, positions, gross and net", g, g*length, gross, floor)
    assert caps.R*D(2).ln() < 2**27
    assert D(1)-D("1.25506")*caps.R/(2*(caps.R-1)) > D(".37")
    assert D(".37")*2**29 > caps.R*D(2).ln()+1
    print("remaining seconds, per sum, per rank",
          caps.YEAR-caps.CHARGED, (caps.YEAR-caps.CHARGED)/11, (caps.YEAR-caps.CHARGED)/(11*length))


if __name__ == "__main__":
    formal()
    profiles()
    table(1024, 1)
    panel_checks(table(21761, 30))
    mixtures()
    prices()
