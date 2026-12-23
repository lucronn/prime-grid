"""Per-candidate rounding, replay costs and a narrow-transform obstruction."""

from decimal import Decimal as D, localcontext
from itertools import accumulate, product
from json import loads
from math import comb, prod, sqrt

from prime_norm_window_wheel_quarticramp import CHARGES, KEY, calendar, fifo, verify
from prime_norm_window_wheel_quarticreserve import CACHE, original
from prime_norm_window_wheel_quarticrecheck import widths
from prime_norm_window_wheel_quarticwide import LENGTH, VALUES, bounds_for, m, q
from prime_norm_window_wheel_randomcarry import recode


EXTRA_PROOFS = 80
STEPS = 4*(q.START+LENGTH-1)-1
DIGITS = 4*m.SHORT


def price_frontiers():
    # Dynamic programming over a factor and the budget still available.
    products = [{1}]+[set() for _ in range(26)]
    for cost in range(1, 27):
        for p in q.primes_to(cost+1):
            products[cost].update(p*value for value in products[cost-p+1])
    assert all(m.additions(n) == cost for cost, row in enumerate(products) for n in row)
    for bits, target, max_width, base, minimum in ((128, 2016, 81, 2**20, 62),
                                                    (192, 1280, 54, 2**19, 93)):
        largest = max(n for cost, row in enumerate(products) for n in row
                      if n*cost < target*m.UNIT)
        assert largest == max_width*m.UNIT and 27*largest >= target*m.UNIT
        assert q.START//largest == minimum
        # Each interval expands by at most P on each side. P/alpha < 1.
        alpha = 1 << (2*minimum-1)
        perturb = largest*2*(2**(minimum+1)+1)
        assert perturb*2**36 < alpha
        chains = (2**bits+perturb)//alpha+1
        pairs = base//2-2
        bound = chains/sqrt(3*(pairs//2)+1)
        print("field bits, max cheaper width, chains, uniform large-n chance",
              bits, max_width, chains, bound)
        assert bound < .21
        assert 2*(q.START//base)-1 > bits+1


def toy_signs():
    cases = 0
    for n in range(6, 14):
        a = 12*n+n//3
        e = [(a*j+n-1)//n for j in range(2*n)]
        radices = [1 << (e[j+1]-e[j]) for j in range(n)]
        pairs = [(j, n-1-j) for j in range(1, n//2-1)]
        active = [i for pair in pairs for i in pair]
        digits = [-r//2 if j in active else 0 for j, r in enumerate(radices)]
        bucket = {}
        for choices in product(range(2), repeat=len(active)):
            table = [1]*n
            for i, flag in zip(active, choices):
                table[i] = flag
            recoded, top = recode(digits, 0, radices, 1, table)
            assert top == 0
            raw = q.old.raw(recoded, e)
            value = raw[n-1]
            signs = [1-2*t for t in table]
            pattern = tuple(signs[i]*signs[j] for i, j in pairs)
            bucket[pattern] = bucket.get(pattern, 0)+1
            ideal = sum(s*(radices[i]*radices[j]//2) * 2**(e[i]+e[j]-e[n-1])
                        for s, (i, j) in zip(pattern, pairs))
            assert abs(value-ideal) <= 2*n*(2**13+1) and value%2 == 0
            assert raw[2*n-1] == 0
            cases += 1
        assert len(bucket) == 2**len(pairs) and set(bucket.values()) == {2**len(pairs)}
    print("recoded sign cases", cases)


def coverage():
    fields = q.split_catalog(27, VALUES)
    caps = widths(fields)
    settings = [(80, 6), (68, 5), (67, 5), (66, 5), (48, 4), (48, 5), (48, 6)]
    results = {key: [] for key in settings}
    for v, length in caps.items():
        bounds = bounds_for(v, q.IDENTITY)
        capacity = prod(record[0] for record in fields[v])
        for h, k in settings:
            results[h, k].append(m.range_test(capacity, q.START+length-1, bounds, k, h))
    for key, ratios in results.items():
        print("budget, bits, maximum load and uncovered rows",
              key, round(max(ratios), 10), sum(x >= 1 for x in ratios))
    assert max(results[80, 6]) < 1
    return [key for key, ratios in results.items() if max(ratios) < 1]


def chance(counts, plan, risk):
    return verify(counts, plan)[0]+fifo.LOSS-q.LOST-risk


def price(counts, plan, h, bits):
    primary, fixed, handoff = CHARGES
    reserve = EXTRA_PROOFS if h == 48 else 0
    n = sum(x[2] for x in plan)
    per_candidate = 4*DIGITS*STEPS*D(-h).exp()
    max_attempts = n+plan[-1][3]-sum(row[2] for row in plan if row[0] == 58)
    if reserve:
        mean = max_attempts*per_candidate
        threshold = D(reserve+1)
        independent = (threshold-mean-threshold*(threshold/mean).ln()).exp()
        limited = D(comb(max_attempts, 32))*per_candidate**32/comb(reserve+1, 32)
        print("per path, independent tail, 32-wise tail", per_candidate, independent, limited)
        risk = per_candidate+limited
    else:
        risk = per_candidate*max_attempts
    k, end, used, quota = plan[-1]

    def extended(extra):
        return plan[:-1]+[(k, end, used+extra, quota)]

    lo, hi = -1, max_attempts-n
    if chance(counts, extended(hi), risk) < D(".5"):
        print("insufficient quota", h, bits)
        return
    while lo+1 < hi:
        mid = (lo+hi)//2
        if chance(counts, extended(mid), risk) < D(".5"):
            lo = mid
        else:
            hi = mid
    table = D(DIGITS*bits//8)/m.RATE
    old_table = D(DIGITS*6//8)/m.RATE
    replay = m.seconds(m.WIDE, False)*m.additions(m.WIDE)/24
    fixed += reserve*(D("1.120")+STEPS*replay)
    draws = n+hi if reserve else 1
    fixed += draws*(1+table)-(1+old_table)
    charges = primary+table-old_table, fixed, handoff
    elapsed = calendar(extended(hi), .8, charges)[0]
    baseline = calendar(plan, .8)[0]
    print(h, bits, "extra, years, saved %, speed, score", hi, round(elapsed, 6),
          round(100*(1-elapsed/baseline), 7), round(baseline/elapsed, 7),
          round(chance(counts, extended(hi), risk), 12))


def study():
    counts = next(c for mode, k, raw, c in loads(CACHE.read_text()) if (mode, k) == KEY)
    plan = original([0]+list(accumulate(counts)))[1]
    assert sum(row[2] for row in plan) == 2262988
    baseline = calendar(plan, .8)[0]
    primary, fixed, handoff = CHARGES
    read = D(6*DIGITS//8)/m.RATE
    ideal = calendar(plan, .8, (primary-read, fixed-1-read, handoff))[0]
    print("baseline, ideal read deletion, saved %", baseline, ideal, 100*(1-ideal/baseline))
    for h, bits in coverage():
        price(counts, plan, h, bits)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 44
        price_frontiers()
        toy_signs()
        study()
