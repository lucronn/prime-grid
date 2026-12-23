"""Cost and range of four-block deterministic and recoded prime screens."""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product
from math import prod
from random import Random

from flint import fmpz_mat

import prime_norm_window_wheel_quarticprice as q
from prime_norm_window_wheel_carrywidth import factors
from prime_norm_window_wheel_quarticrows import SIGNS, cycle, norm
from prime_norm_window_wheel_randomcarry import recode


UNIT = 1 << 14
SHORT = 96*UNIT
SMOOTH = 405 << 12
WIDE = 108*UNIT
BUDGET = 80
RATE = D(320_000_000_000)
UNIT_TIME = q.PRICE*128/(144*92)


def additions(n):
    return sum(p-1 for p in factors(n))


def frontier():
    # Enumerate nondecreasing prime factors, charging the remaining addition budget.
    def shapes(n, cost, minimum, limit):
        yield n, cost
        for p in q.primes_to(limit-cost+1):
            if p >= minimum:
                yield from shapes(n*p, cost+p-1, p, limit)

    choices = list(shapes(1, 0, 2, 26))
    assert all(additions(n) == c for n, c in choices)
    for start in (90*UNIT, SHORT, SHORT+1, 100*UNIT):
        best = min((n*c, n, c) for n, c in choices if n >= start)
        assert best[0] < 27*start
        print("lower endpoint, minimizing width, direct cost",
              start/UNIT, best[1]/UNIT, best[0]/UNIT)
    print("factorizations", len(choices))
    assert [additions(n) for n in (SHORT, SMOOTH, WIDE)] == [21, 24, 22]


def row_bounds(sequence):
    squared = directional = sign = 0
    for h in (0, 1):
        matrix = [sequence[i+h:i+h+4] for i in range(4)]
        squared = max(squared, sum(x*x for r in matrix for x in r))
        for vertex in SIGNS:
            image = [q.dot(r, vertex) for r in matrix]
            directional = max(directional, sum(x*x for x in image))
            sign = max(sign, sum(map(abs, image)))
    assert sign == norm(sequence) and directional <= min(sign*sign, 4*squared)
    return sign, squared, directional


def decimal(x):
    return D(x.numerator)/x.denominator


def range_test(capacity, a, bounds, bits, budget=BUDGET):
    eps = F(1, 2**(bits+1))
    eta = F(1, 2**52)
    rho = F(2, SHORT)
    half = 8*budget*rho*(1+eps**2)/3
    allowance = 4*eps**2+8*rho+4*(2*eta+eta**2)+half
    height = cycle(SHORT, 2*a)
    worst = D(0)
    for sign, squared, directional in bounds:
        radicand = (sign*half)**2+F(9*budget, 2*SHORT)*(squared+8*eps**2*directional)
        gap = F(capacity, height)-sign*allowance
        load = (decimal(sign*allowance)+decimal(radicand).sqrt())*height/capacity
        assert (gap > 0 and gap*gap > radicand) == (load < 1)
        worst = max(worst, load)
    return worst


def analytic_check(plans):
    wide = 102*UNIT
    cuts = {2*q.START, 2*(q.END-1)}
    for n in (SHORT, wide):
        cuts.update(range((2*q.START//n+1)*n, 2*q.END, n))
    ratio = max(F(cycle(SHORT, z), cycle(wide, z)) for z in cuts)
    assert ratio == F(127632512, 1586953) < 81
    for v, (costs, base) in plans.items():
        cap = costs[1]
        for w in base:
            s, squared, _ = row_bounds(q.row(w, 1, v))
            assert s <= cap and 4*squared <= cap*cap
            if abs(v) <= 25:
                assert s <= 58 and squared <= 1364
            else:
                assert 90*s <= 66*cap and 8100*squared <= 1812*cap**2
    eps, rho, eta = F(1, 32), F(2, SHORT), F(1, 2**52)
    for h in (80, 125):
        half = 8*h*rho*(1+eps**2)/3
        offset = 4*eps**2+8*rho+4*(2*eta+eta**2)+half
        variance = F(9*h, 2*SHORT)*(1+32*eps**2)
        if h == 80:
            tests = [(81, 1, F(1, 4), F(963, 1000))]
        else:
            tests = [(F(cycle(SHORT, 2*(q.END-1)), 2**128), 58, 1364, F(916, 1000)),
                     (81, F(66, 90), F(1812, 8100), F(996, 1000))]
        for height, sign, squared, cap in tests:
            gap = cap/height-sign*offset
            radicand = (sign*half)**2+variance*squared
            assert gap > 0 and gap*gap > radicand
            print("uniform cap", h, float(height*(float(sign*offset)+float(radicand)**.5)))


def layouts(widths, plans):
    catalog = q.split_catalog(405)
    checks = 0
    stats = Counter()
    loads = {k: [] for k in (3, 4, 5)}
    for v in q.VS:
        costs, base = plans[v]
        fields = catalog[v]
        assert len(fields) == 2
        cap = prod(p for p, *_ in fields)
        small, medium, large = widths[v][:3]
        assert cap*1000 > 996*2**128
        assert 0 <= small <= medium <= large
        for j, length in enumerate((medium, large), 1):
            low = q.START+length-1
            stats["smooth misses", j] += costs[-1]*cycle(SMOOTH, 2*low) >= cap
            assert costs[1]*cycle(WIDE, 2*low) < cap
        stats["wide all"] += costs[1]*cycle(WIDE, 2*(q.END-1)) < cap
        for t in (-1, 1):
            forms = q.transform(base, t)
            bounds = [row_bounds(q.row(w, t, v)) for w in forms]
            for bits in loads:
                a = q.START+large-1
                loads[bits].append((range_test(cap, a, bounds, bits), v, t))
            for n, length in ((SHORT, large), (SMOOTH, medium), (WIDE, large)):
                for p, order, root, values in fields:
                    for value, a in product(values, (q.START, q.START+length-1)):
                        q.twist(p, root, order, n, a, value*t%p)
                        checks += 1
    print("width checks", checks, dict(stats))
    assert not stats["smooth misses", 1]
    assert stats["wide all"] == len(q.VS)
    assert q.START//SHORT >= 52 and q.START//WIDE >= 46 and (q.END-1)//SHORT <= 54
    assert 4*127*(2**55+1)+4*4096 < 2**65
    assert 6*(4*2**128+2**65)+2**87+2**55 < 2**(46+87)
    assert 63*2**87+2**48+2**56 < 2**(46+48)
    for k, tests in loads.items():
        ratio, v, t = max(tests)
        print("bits, max load, v, t, signed failures",
              k, f"{ratio:.10f}", v, t, sum(x[0] >= 1 for x in tests))
    return min(k for k in loads if max(loads[k])[0] < 1)


def mini_step(v, t, n, a, top, bits, base, rng, stats):
    x = 1 << a
    modulus = x**4+t*x**3+v*x*x+1
    e = [(i*a+n-1)//n for i in range(8*n)]
    radices = [1 << (e[i+1]-e[i]) for i in range(4*n)]
    digits = [rng.randrange(-r//2, r//2) for r in radices]
    table = [rng.randrange(1 << bits) for _ in digits]
    data, trit = recode(digits, top, radices, bits, table)

    def represented(d, h):
        return sum(z << e[i] for i, z in enumerate(d))+h*x**4

    before = represented(digits, top)
    assert before == represented(data, trit)
    stats["changed digits"] += sum(a != b for a, b in zip(digits, data))
    stats["trit two"] += abs(trit) == 2
    raw = q.old.raw(data, e)
    parity = [0]*(8*n)
    stale = parity.copy()
    for i, z in enumerate(data):
        if e[2*i] == 2*e[i]:
            parity[2*i] = z%2
            stale[2*i] = digits[i]%2
    forms = q.transform(base, t)
    inverse = fmpz_mat(forms).inv()
    rows = [q.row(w, t, v) for w in forms]
    native = [q.row(w, t, v) for w in q.IDENTITY]
    high = q.reduce_poly([0]*6+[1], t, v)
    result = [0]*(4*n)
    for site in range(n):
        values = [q.dot(r, raw[site::n]) for r in rows]
        residues = [[z%p for z in values] for p in (65537, 65539)]
        bit = [q.dot(r, parity[site::n])%2 for r in rows]
        assert q.lift(residues, [65537, 65539], bit) == values
        stats["stale parity rows"] += sum((q.dot(r, stale[site::n])%2) != b
                                           for r, b in zip(rows, bit))
        actual = [int(z) for z in (inverse*fmpz_mat(4, 1, values)).entries()]
        assert actual == [q.dot(r, raw[site::n]) for r in native]
        for i, r in enumerate(native):
            correction = 2*trit*q.dot(r[4:], data[site::n])
            if site == 0:
                correction += trit*trit*high[i]
            result[i*n+site] = actual[i]+correction
    stats["stale trit errors"] += (represented(data, top)**2-before**2)%modulus != 0
    for scale in (1, 3, 6):
        first, carry = q.old.scan([scale*z for z in result], radices)
        first[0] -= carry
        first[2*n] -= v*carry
        first[3*n] -= t*carry
        output, h = q.old.scan(first, radices)
        assert (represented(output, h)*x*x-scale*before**2)%modulus == 0
        stats["steps"] += 1


def miniatures(plans, bits):
    rng = Random(20261220358)
    stats = Counter()
    for v, t, n, top in product(q.VS, (-1, 1), (3, 4), (-1, 0, 1)):
        a = 7*n+(1 if n == 3 else -1)
        mini_step(v, t, n, a, top, bits, plans[v][1], rng, stats)
    assert min(stats.values()) > 0
    print("toy checks", dict(stats))


def seconds(n, direct):
    price = UNIT_TIME*n/UNIT
    return price*additions(n)/33 if direct else price


def compare(bins, plan, bits):
    w = q.WIDTHS[plan]
    totals = [q.breakdown(bins, i, q.STAGES[-1]) for i in range(plan+1)]
    groups = totals[plan]
    cutoff = q.horizon(groups, D(1))
    assert q.last(cutoff) == {101: 84473609, 102: 84297481}[w]
    miss = D(1)
    work = Counter()
    starts = Counter()
    for j in range(cutoff+1):
        a = q.last(j)
        miss *= (1-17*q.EULER/(4*a+1))**groups[j][0]
        previous = 0
        for i, rows in enumerate(totals):
            launches = rows[j][0]-previous
            assert launches >= 0
            previous = rows[j][0]
            n = q.WIDTHS[i]*UNIT
            work[n] += launches*(4*a-1)
            starts[n] += launches
    risk = D(2)**78*D(-BUDGET).exp()
    score = 1-miss-q.LOST-risk
    assert score >= D(".5")
    print("list, score after recoding risk, risk", w, f"{score:.14f}", f"{risk:.6e}")
    print("by width, counts", dict(starts), "primary squares", dict(work))
    original = q.calendar(groups, cutoff, w, 17)
    replay = 4*q.last(cutoff)-1
    primary = sum(work.values())
    fixed = original-seconds(w*UNIT, False)*(primary+replay)
    assert primary < 2**53 and sum(starts.values()) < 2**24
    assert all(q.last(j)*4 < 2**29 for j in range(len(groups)))
    table = D(4*SHORT*bits//8)
    table_read = table/RATE
    for direct in (False, True):
        common = fixed+replay*seconds(w*UNIT, direct)
        control = common+primary*seconds(w*UNIT, direct)
        mixed = common+sum(steps*seconds(n, direct) for n, steps in work.items())
        alternatives = {
            "original": control,
            "narrowest": mixed+1000*(len(work)-1),
            "wide": common+primary*seconds(WIDE, direct)+1000,
        }
        if w == 101:
            alternatives["smooth"] = common+primary*seconds(SMOOTH, direct)+1000
            alternatives["100/smooth"] = (common+work[100*UNIT]*seconds(100*UNIT, direct)
                                           +work[101*UNIT]*seconds(SMOOTH, direct)+2000)
        # Include table setup and upload once, plus the read on every primary square.
        recoded = common+primary*(seconds(SHORT, direct)+table_read)+1000+1+table_read
        best = min(alternatives, key=alternatives.get)
        ref = alternatives[best]
        print("cost model, best deterministic", "direct" if direct else "linear", best)
        print("years by layout", {key: round(float(cost/q.YEAR), 4)
                                  for key, cost in alternatives.items()})
        break_even = (ref-recoded)/primary
        transpose = D(32*4*SHORT)/RATE
        print("recoded years, vs best pct, speed, break-even us, plus pass years",
              *(f"{x:.6f}" for x in (recoded/q.YEAR, 100*(1-recoded/ref),
                ref/recoded, break_even*10**6, (recoded+transpose*primary)/q.YEAR)))
        print("recoded vs original pct, speed", f"{100*(1-recoded/control):.6f}",
              f"{control/recoded:.6f}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        frontier()
        widths = q.prepare()
        plans = {v: q.optimize(v) for v in q.VS}
        analytic_check(plans)
        bits = layouts(widths, plans)
        miniatures(plans, bits)
        bins = q.census(widths)
        for plan in (1, 2):
            compare(bins, plan, bits)

