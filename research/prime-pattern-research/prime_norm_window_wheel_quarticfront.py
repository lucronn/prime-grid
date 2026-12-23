"""Deterministic quartic geometry frontier and a five-field weighted lift."""

from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import accumulate, combinations, product
from json import loads
from math import prod
from random import Random

import numpy as np

from prime_norm_window_wheel_quartictriple import (
    CACHE, CHARGES, DIRECT, END, KEY, READ, ROWS, WORD, calendar, charges, m, original,
    q, reserve, triangle,
)


CAP = max(triangle(q.row(w, t, v)) for v, t, w in product(ROWS, (-1, 1), q.IDENTITY))
REFERENCE = 4032*m.UNIT
FIVE = 36*m.UNIT


def minimum(fields, product_per_mille):
    bits = 64*fields
    capacity = (product_per_mille << bits)//1000
    limit = (capacity-1)//2-(1 << (bits-64))
    low, high = 1, END
    while low < high:
        n = (low+high)//2
        if CAP*m.cycle(n, 2*END) <= limit:
            high = n
        else:
            low = n+1
    assert CAP*m.cycle(low, 2*END) <= limit < CAP*m.cycle(low-1, 2*END)
    return low


def shapes(budget):
    def visit(n, cost, first):
        yield n, cost
        for p in q.primes_to(budget-cost+1):
            if p >= first:
                yield from visit(n*p, cost+p-1, p)
    return list(visit(1, 0, 2))


def scan(low, fields):
    # Independent interval sieve. Large omitted factors make the residual exceed one.
    cap = REFERENCE//(fields*low)
    high = REFERENCE//(fields*(low-1).bit_length())
    if high < low:
        return None
    residual = np.arange(low, high+1, dtype=np.int64)
    cost = np.zeros(len(residual), dtype=np.int16)
    for p in q.primes_to(cap+1):
        power = p
        while power <= high:
            start = (-low)%power
            residual[start::power] //= p
            cost[start::power] += p-1
            power *= p
    i = np.flatnonzero(residual == 1)
    n = low+i
    price = fields*n*cost[i]
    if not len(i) or price.min() > REFERENCE:
        return None
    j = price.argmin()
    return int(price[j]), int(n[j]), int(cost[i[j]])


def frontier():
    budget = max(REFERENCE//(r*minimum(r, 1000)) for r in range(1, 17))
    options = shapes(budget)
    print("triangle cap, max cost, shapes", CAP, budget, len(options))
    lines = []
    for r in range(1, 17):
        results = []
        for factor in (1000, 999):
            low = minimum(r, factor)
            eligible = [(r*n*c, n, c) for n, c in options if n >= low and r*n*c <= REFERENCE]
            best = min(eligible, default=None)
            assert best == scan(low, r)
            results.append(best)
        assert results[0] == results[1]
        if not results[0]:
            print("no eligible geometry", r)
            continue
        direct, n, cost = results[0]
        planes = ((END+n-1)//n+31)//32
        products = r*(r-1)*n
        print("r, width, A, direct, field bytes, digit bytes, products/u", r, n/m.UNIT,
              cost, direct/m.UNIT, 32*n*r, 16*n*planes, products/m.UNIT)
        # Include suboptimal direct shapes which may trade width for a lower product count.
        lines.extend((d, r*(r-1)*width, r, width) for d, width, c in eligible)
    # Remove all dominated slopes then intersect adjacent supporting lines.
    envelope = []
    for line in sorted(lines, key=lambda x: (-x[1], x[0])):
        direct, slope, r, n = line
        if envelope and envelope[-1][1][1] == slope:
            continue
        while envelope:
            previous, (d, s, _, _) = envelope[-1]
            start = F(direct-d, s-slope)
            if start > previous:
                break
            envelope.pop()
        envelope.append((start if envelope else F(0), line))
    for start, (d, s, r, n) in envelope:
        assert all(d+s*start <= a+b*start for a, b, _, _ in lines)
        print("envelope from", str(start), r, n/m.UNIT, d/m.UNIT, s/m.UNIT)


def complementary(n, a, site, row, modulus):
    e = [(i*a+n-1)//n for i in range(8*n)]
    carry = int(site+1 < n-site-1)
    pairs = [(i, site+carry*n-i) for i in range(n) if i < site+carry*n-i < n]
    assert len(pairs) >= 2
    block_sum = row+2-carry
    left = block_sum//2
    right = block_sum-left
    base = 1 << (a//n-3)
    assert modulus < base*base
    digits = [0]*(4*n)
    for (i, j), lo, hi in zip(pairs, (1, base), (modulus%base, modulus//base)):
        i += left*n
        j += right*n
        weight = 1 << (e[i]+e[j]-e[i+j])
        digits[i] = 2*lo//weight
        digits[j] = hi
    assert max(digits) < 1 << (a//n-1)
    raw = q.old.raw(digits, e)[site::n]
    assert raw[row+2] == sum(raw) == 4*modulus
    values = [q.dot(q.row(w, -1, 239), raw) for w in q.IDENTITY]
    assert values[row] == sum(map(abs, values)) == 4*modulus
    return carry


def reads():
    stats = Counter()
    for r, physical in ((3, 1 << 20), (5, FIVE)):
        width = q.START//physical
        assert 64*(r-1) < 2*(width-3)
        for n in (11, 12):
            a = n*width+n//3
            for site, row in product(range(n), range(4)):
                stats[r, complementary(n, a, site, row, 2**(64*(r-1))-12345)] += 1
    print("local witnesses", dict(stats))


def elementary(nodes):
    constants = []
    for i in range(5):
        other = nodes[:i]+nodes[i+1:]
        constants.append([sum(prod(group) for group in combinations(other, k)) for k in range(5)])
    return list(zip(*constants))


def recover(coefficients, offsets, capacity):
    totals = [sum(x*y for x, y in zip(row, coefficients)) for row in offsets]
    for z, bits in zip(totals, (67, 82, 97, 109, 121)):
        assert 0 <= z < 1 << bits
    rank = (totals[0]+2**63) >> 64
    base = WORD-1-2**34
    value = totals[0]
    for k in range(1, 5):
        term = (-9)**k*totals[k]
        assert abs(term) < 2**134
        value = (base*value+(term << (33*k))) % 2**320
    centered = (value-rank*capacity) % 2**320
    if centered >= 2**319:
        centered -= 2**320
    return centered


def five():
    catalog = q.split_catalog(36, ROWS, count=5, attempts=12000, limit=512)
    height = m.cycle(FIVE, 2*END)
    assert height == 683538 << 284
    assert q.START//FIVE == 140 and (END+FIVE-1)//FIVE == 143
    assert CAP*height < 2**313
    assert 2*479*2**142+239**2+239+1 < 2**152
    assert 6*(2**313+2**152)+2**176+2**143 < 2**316
    assert 239*2**176+2**44+2**143 < 2**184
    stats = Counter()
    rng = Random(20261220382)
    largest = 0
    for v, fields in catalog.items():
        assert len(fields) == 5
        primes = [f[0] for f in fields]
        capacity = prod(primes)
        assert capacity*10000 > 9997*2**320
        nodes = [(WORD-1-p)//(9 << 33) for p in primes]
        assert all(p == WORD-1-((2+9*j) << 33) for p, j in zip(primes, nodes))
        assert 0 <= min(nodes) <= max(nodes) < 12000
        largest = max(largest, max(nodes))
        center = min(max(abs(z-j) for z in nodes) for j in nodes)
        stats["radius 1024"] += center <= 1024
        stats["span 2048"] += max(nodes)-min(nodes) <= 2048
        for p, order, root, roots in fields:
            for x, t, a in product(roots, (-1, 1), (q.START, END)):
                q.twist(p, root, order, FIVE, a, t*x%p)
                stats["twists"] += 1
        weights = [pow(capacity//p, -1, p) for p in primes]
        constants = elementary(nodes)
        for row, bits in zip(constants[1:], (16, 30, 43, 55)):
            assert max(row) < 2**bits
        values = [0, 1, -1, CAP*height, -CAP*height, 2**313-1, 1-2**313]
        values += [rng.randrange(-2**313, 2**313) for _ in range(16)]
        for x in values:
            c = [x*w%p for w, p in zip(weights, primes)]
            reconstructed = recover(c, constants, capacity)
            assert x == reconstructed
            assert (sum(a*(capacity//p) for a, p in zip(c, primes))-x)%capacity == 0
            stats["signed lifts"] += 1
    print("five fields, max j, checks", largest, dict(stats))


def calendars():
    counts = next(c for mode, k, raw, c in loads(CACHE.read_text()) if (mode, k) == KEY)
    uniform, ramp = original([0]+list(accumulate(counts)))
    direct = DIRECT*3600/3840
    print("five-field direct ms", direct*1000)
    for ns in (.8, 1):
        for label, plan in (("uniform", uniform), ("19", ramp), ("12", reserve())):
            triple = calendar(plan, ns, charges(DIRECT))[0]
            price, setup, handoff = charges(direct)
            five_charges = price, setup+2000, handoff
            elapsed = calendar(plan, ns, five_charges)[0]
            lo, hi = D(0), DIRECT-direct
            for _ in range(32):
                extra = (lo+hi)/2
                if calendar(plan, ns, (price+extra, setup+2000, handoff))[0] <= triple:
                    lo = extra
                else:
                    hi = extra
            print(label, ns, "triple, five, saving %, margin us", round(triple, 5),
                  round(elapsed, 5), round(100*(1-elapsed/triple), 6), round(lo*10**6, 6))


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        frontier()
        reads()
        five()
        calendars()
