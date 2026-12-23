"""Predictive ceiling for strike records with adaptive information on the inputs."""

from collections import Counter, defaultdict
from decimal import Decimal as D
from fractions import Fraction as F
from itertools import product
from math import ceil, gcd, isqrt, lcm, prod

import prime_norm_window_wheel_buchstab as law


BANDS = (68, 128, 256, 512, 1000, 1223, 1631)
EXPENSES = (0, 50_000_000, 100_000_000, 150_000_000, 165_000_000)
BUDGET = law.V_BITS
LOG2 = D(2).ln()
Y = 2**25


def support(g, b):
    length = law.caps.N//g
    cost = ceil(F(1065*length*(b-23), 1000)) if b > 25 else 0
    mass = length*((D(b)/25).ln()+D(".02")) if b > 25 else 0
    amplification = ceil(4*mass/LOG2)+160
    return 3*cost+amplification+96


def price(g, b, degree):
    assert b <= degree <= 2**27
    exposed = BUDGET-support(g, b)-2*degree
    inverse = D("1.782")*b*(1+1/(2*(b*LOG2)**2))
    retained = 1-D(BUDGET)/(b*2**b)
    diagonal = degree*retained/inverse
    assert diagonal > 1
    # Uniform slack for all overflow, long-record, and product errors.
    return exposed, 8/diagonal+D(2)**-52


def physical():
    assert D("1.25506")/LOG2 < D("1.82")
    assert (D(68+26)*Y+68+2)/2**68 < D(".001")
    assert D(2)*(25+1/LOG2)/Y < D(".001")
    assert 6*((D(2**27)/25).ln()+D(".02"))/LOG2 < 150
    assert 23-8*25-3 == -180
    assert law.SLOPE_BITS+1 < law.V_BITS
    assert 110730965+5+48402918+BUDGET-law.H == -36
    for g in (192, 256):
        length = law.caps.N//g
        tail = D(length)*(68-23)/68*(D("1.065")*D("1.065").ln()-D(".065"))/LOG2
        assert tail > 64
        assert g*D(2)**-63+D(2)**-179+D(2)**-80 < D(2)**-52
        print("panels", g, "minimum tail exponent", f"{tail:.4f}")
        print("b, exposure at 30b, ceiling, exposure at 2^20, ceiling, fixed exposures")
        for b in BANDS:
            small, low = price(g, b, 30*b)
            large, high = price(g, b, 2**20)
            assert low < D(".5")
            if small < 0:
                print(b, "exceeds full budget")
                continue
            assert small+1+support(g, b)+60*b > BUDGET
            fixed = []
            for bits in EXPENSES:
                degree = (BUDGET-support(g, b)-bits)//2
                if degree < 30*b:
                    fixed.append("-")
                    continue
                ceiling, result = price(g, b, degree)
                assert bits <= ceiling <= bits+1
                fixed.append(f"{result:.9g}")
            print(b, small, f"{low:.10f}", large, f"{high:.10f}" if large >= 0 else "-",
                  *fixed)
            if b == 68:
                assert small > 165_000_000
                print("max prefix+suffix", small+23+110730966)
        print("no-strike ceilings", *[
            f"{price(g, 25, (BUDGET-support(g, 25)-bits)//2)[1]:.10g}"
            for bits in EXPENSES])


def digit_controls():
    # 18DP = 6D(3P). The increment at rank zero is strictly less than one step.
    assert law.H-(110730965+48402919+BUDGET) == 40
    length = max(law.caps.N//g for g in (192, 256))
    assert 2*length < 2**17
    fraction = F(3, 4)*(1+F(1, 2**63))
    for f in (37, 38, 39):
        breaks = int(fraction*2**f/2**38)
        assert 1+length*breaks <= 2**(f-23)
    assert F(1, 4)+length*fraction < 2**15
    checks = Counter()
    for step, odd_gap in product((6, 18, 30), (1, 3, 5)):
        # All labels are above a fixed leading power, and the step has 2-order one.
        labels = [[2**20+1+step*(v+i*odd_gap) for i in range(7)] for v in range(89)]
        for f in range(1, 22):
            runs = [tuple(n >> (21-f) for n in row) for row in labels]
            changes = 1+sum(a != b for a, b in zip(runs, runs[1:]))
            assert changes == len(set(runs))
            assert changes <= 1+sum(b-a for a, b in zip(runs[0], runs[-1]))
            checks["prefixes"] += 1
        for d in range(1, 22):
            codes = {}
            for v, row in enumerate(labels):
                residue = v%2**(d-1)
                key = tuple(n%2**d for n in row)
                assert codes.setdefault(residue, key) == key
                checks["trailing"] += 1
            assert len(set(codes.values())) == len(codes)
    print(checks)


def primes(limit):
    return [p for p in range(2, limit+1) if all(p%d for d in range(2, isqrt(p)+1))]


def harmonic():
    ps = primes(100)
    counts = Counter()
    for z, m in product((3, 5), (1, 7, 11, 49, 77, prod(ps))):
        avoid = [p for p in ps if p <= z or m%p == 0]
        density = prod(F(p-1, p) for p in avoid)
        h = diag = F(0)
        for n in range(1, 101):
            h += F(1, n)
            if all(n%p for p in avoid) and all(n%(p*p) for p in ps if p*p <= n):
                diag += prod(F(1, p-1) for p in ps if n%p == 0)
            assert diag >= h*density
            counts["harmonic"] += 1
            counts["omitted support"] += diag < h*prod(F(p-1, p) for p in ps if p <= z)
    assert counts["omitted support"]
    print(counts)


def valuations(v, step, p, cap):
    row = [101+2*(v+i*step) for i in range(3)]
    return tuple(sum(n%p**j == 0 for j in range(1, cap+1)) for n in row)


def cylinders():
    counts = Counter()
    for step, p in product((1, 3, 5), (3, 5)):
        period = p**3
        records = [valuations(v, step, p, 3) for v in range(period)]
        for power in range(4):
            m = p**power
            for record, residue in set((r, v%m) for v, r in enumerate(records)):
                e = max(record)
                possible = [r for v, r in enumerate(records)
                            if v%m == residue and tuple(min(k, e) for k in r) == record]
                assert possible
                q = F(possible.count(record), len(possible))
                if power > e or e == 3:
                    assert q == 1
                    counts["known"] += 1
                else:
                    assert 1-q <= F(record.count(e), p)
                    counts["lifts"] += 1
                if record.count(e) > 1 and e:
                    counts["common"] += 1
                actual = F(possible.count(record), period)
                independent = F(records.count(record), period*m)
                counts["independence fails"] += actual != independent
                counts["clipping loses"] += any(tuple(min(t, 1) for t in r)
                    == tuple(min(t, 1) for t in record) and r != record for r in possible)
    assert min(counts.values()) > 0
    print(counts)


def projection_check():
    # Two old requirements and a separate target sieve. Each square omits the pair.
    ps = (3, 5, 7, 11)
    product_mod = prod(ps)
    counts = Counter()
    for step in (1, 3):
        bans = [{(-i*step)%p for i in range(2)} for p in ps[:2]]+[{0}, {0}]
        q = [1-F(len(block), p) for block, p in zip(bans, ps)]
        diag1 = 1+sum(1/a-1 for a in q[:2])
        diag2 = 1+sum(1/a-1 for a in q[2:])
        total = hits = 0
        for v in range(product_mod):
            good = [v%p not in block for p, block in zip(ps, bans)]
            x = [ok/a-1 for ok, a in zip(good, q)]
            score = ((1+x[0]+x[1])*(1+x[2]+x[3])/(diag1*diag2))**2
            assert score >= int(all(good))
            total += score
            hits += all(good)
            counts["scores"] += 1
        assert total == product_mod/(diag1*diag2)
        assert hits == product_mod*prod(q)
        assert total > hits
    print(counts)


def records(v, step):
    return valuations(v, step, 3, 2), valuations(v, step, 5, 1)


def paths(observed, size):
    # A profinite assignment fixes all records and residue replies.
    # Partition intervals by all such replies, with variable arity and order.
    steps = (3, 5)
    data = [records(v, s) for v, s in zip(observed, steps)]
    first = int(data[0] < data[1])
    other = 1-first
    m = 3 if any(data[first][0]) else 5
    residue = observed[first]%m
    split = [0, 1, size] if residue%2 else [0, 2, 5, size]
    for start, end in zip(split, split[1:]):
        q = 9 if start else 5
        m2 = lcm(m, q)
        k = 3 if observed[first]%q else 5
        cut = 1+(observed[other]%k)
        for left, right in ((0, cut), (cut, size)):
            lengths = [0, 0]
            cost = [0, 0]
            moduli = [0, 0]
            lengths[first], lengths[other] = right-left, end-start
            moduli[first], moduli[other] = m2, k
            cost[first], cost[other] = 2*m2, (len(split)-1)*k
            key = (tuple(data), residue, start, observed[first]%q, observed[other]%k, left)
            yield key, lengths, moduli, cost, (left <= observed[first] < right
                                           and start <= observed[other] < end)


def adaptive():
    size, period = 13, 45
    actual = Counter()
    ideal = Counter()
    corrected = Counter()
    for observed in product(range(period), repeat=2):
        sums = [F(0)]*4
        for key, lengths, moduli, cost, reached in paths(observed, size):
            assert max(cost) <= 90
            if reached:
                actual[key] += F(1, size*size)
            for mask in range(4):
                value = prod(F(moduli[j], 90) if mask >> j & 1 else F(lengths[j], size)
                             for j in range(2))
                sums[mask] += value
            ideal[key] += F(prod(lengths), size*size*period**2)
            # A full period per panel suffices for all local data in the toy law.
            corrected[key] += prod(F(h, size)+F(period, size) for h in lengths)/period**2
        assert sums[0] == 1 and max(sums) <= 1
    assert sum(actual.values()) == sum(ideal.values()) == 1
    assert all(mass <= corrected[key] for key, mass in actual.items())
    assert any(mass > ideal[key] for key, mass in actual.items())
    print("adaptive leaves", len(ideal), "actual", len(actual),
          "endpoint necessary", sum(mass > ideal[key] for key, mass in actual.items()))


def paths_check():
    # Binary outcomes may be correlated. Follow the chosen policy only on failures.
    count = Counter()
    for a, b in product(range(10), repeat=2):
        prime = (a%3 == 0, b%3 == 0, a%3 == 0, a%3 != 0)
        first = (a%2)+2*(b%2)
        second = (first+2)%4
        count["paths"] += 1
        count["success"] += prime[first] or prime[second]
        count["first"] += prime[first]
        count["second"] += prime[second]
        count["union"] += prime[first]+prime[second]
    assert count["success"] <= count["union"]
    miss1 = 1-F(count["first"], count["paths"])
    miss2 = 1-F(count["second"], count["paths"])
    assert count["success"] != count["paths"]*(1-miss1*miss2)
    print(count)


if __name__ == "__main__":
    physical()
    digit_controls()
    harmonic()
    cylinders()
    projection_check()
    adaptive()
    paths_check()
