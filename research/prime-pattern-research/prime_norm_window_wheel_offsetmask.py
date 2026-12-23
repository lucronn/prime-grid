"""Independent short offsets around one long intercept and one long slope."""

from collections import Counter
from decimal import Decimal as D
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from math import ceil, expm1, gcd, isqrt, log1p

import prime_norm_window_wheel_buchstab as draw
import prime_norm_window_wheel_caps as caps
import prime_norm_window_wheel_repack as repack


def offset_error():
    q = D(2)**63
    count = 2*q/(2*q).ln() - D("1.25506")*q/q.ln()
    w = D("1.00001")*((draw.SLOPE_BITS + 64)//63)/count
    failure = 256*((1 - 2*count/q)**4096 + 3*D(2)**-102)
    assert failure + caps.N*D(2)**-86 < D(2)**-59
    assert caps.N * 2**19 <= 2**42
    return 2*w + 5/q, 2*w.sqrt() + 5/q


ERROR = offset_error()
BASE_DEBIT = caps.ERRORS + draw.EXTRA + caps.PAD + D(2)**-86


@lru_cache(None)
def rate_sd(shared):
    return caps.PU - caps.PL + ERROR[shared]*(draw.PADDING*caps.PU).sqrt()


@lru_cache(None)
def geometry(g, b):
    length = caps.N // g
    if b == 25:
        return [(0, length, caps.PL)]
    low, high = repack.survival(b)
    assert low > D(".5")
    mean = 1 + (length - 1)*(high + repack.EPS)
    var = (length - 1)*low*(1 - low) + 3*length**2*repack.EPS
    sd = var.sqrt()
    cells = []
    for j in range(-4, 5):
        pad = min(length, max(1, ceil(length*high + j*sd)))
        delta = mean - pad
        denominator = pad + (delta + (delta**2 + var).sqrt())/2
        assert pad > D(".61")*length and denominator < D("1.025")*pad
        cells.append((j, pad, length*(caps.PL - D(2)**-60)/denominator))
    return cells


def coefficients(g, b, pad, rate, shared, cyclic):
    length = caps.N // g
    repeats = g * repack.repeat(b, "norm")
    base = BASE_DEBIT + (length * repeats if b > 25 else 0)
    slope = repeats if b == 25 else D(0)
    raw = length * (length - 1) * draw.PADDING * caps.PU**2
    if cyclic and b > 25:
        rate -= raw/pad
        penalty = D(0)
    else:
        penalty = raw/(pad*(pad - 1))
    x = length*caps.PU/pad
    sd = length*rate_sd(shared)/pad
    return rate, penalty, x, sd*(x + sd), base, slope


def net(g, k, coeff):
    a, d, x, y, base, extra = coeff
    clean = a - (k - 1)*d
    t = k*(x + y/clean)
    assert 0 < k*clean <= t < 1
    return k*clean*(1 - (1 - t)**g)/t - base - k*extra


def cap(g, pad, coeff):
    # Fast monotone screening. Re-evaluate both sides of each winner in Decimal.
    a, d, x, y, base, extra = map(float, coeff)
    def passes(k):
        clean = a - (k - 1)*d
        t = k*(x + y/clean)
        return -k*clean*expm1(g*log1p(-t)) >= (.5 + base + k*extra)*t
    if not passes(pad):
        return None
    low, high = 0, pad
    while high - low > 1:
        mid = (high + low)//2
        if passes(mid):
            high = mid
        else:
            low = mid
    return high


@lru_cache(None)
def cost(g, b, shared, cyclic):
    count = g*(caps.N//g)
    words = (1 if shared else g)*4096*62 + 3*166*g
    tape = (draw.V_BITS + draw.SLOPE_BITS + words + 7)//8
    if b > 25:
        tape += 16*(g if cyclic else count)
    reserve, _ = draw.calendar(g, 1, False)
    other = D(tape)/10**9 + D(tape + count*8 + (count+7)//8 + 3*g)/repack.TRANSPORT
    other += count*repack.PER_RANK*(1 + int(b > 25 and not cyclic))
    batch = handling = D(0)
    jobs = 0
    if b > 25:
        visits = (repack.PRIME_COUNTS[b] - repack.PI_WHEEL
                  if b in repack.PRIME_COUNTS else repack.visits(b)[1])
        jobs = (visits + 65535)//65536
        batch = jobs*(D("8.015529") + 65536*(3*D(".000009622") + g*D(".000001"))
                      + D(tape)/repack.TRANSPORT)
        handling = D(g)
    return reserve - other - handling - batch, batch, other, tape, jobs


def best_cell(g, b, shared=False, cyclic=False):
    best = None
    for j, pad, rate in geometry(g, b):
        coeff = coefficients(g, b, pad, rate, shared, cyclic)
        k = cap(g, pad, coeff)
        if k and (best is None or k < best[0]):
            best = k, j, pad, coeff
    return best


def report(g, b, shared=False, cyclic=False, double=False):
    k, j, pad, coeff = best_cell(g, b, shared, cyclic)
    lower, upper = net(g, k-1, coeff), net(g, k, coeff)
    assert lower < D(".5") <= upper
    cash, batch, other, tape, jobs = cost(g, b, shared, cyclic)
    cash -= batch*double
    print("g b common cyclic double K j M bounds", g, b, shared, cyclic, double, k, j, pad,
          f"{lower:.13f}", f"{upper:.13f}")
    print("retained tape batches batch-cost other cash rate", g*k, tape, jobs,
          f"{batch:.5f}", f"{other:.5f}", f"{cash:.5f}", f"{cash/(g*k):.10f}")
    if (g, b) == (35, 34):
        print("previous cap", f"{net(g, 115372, coeff):.13f}")
    return cash, g*k


def grid():
    chosen = {}
    for g in range(16, 257):
        for b in range(25, 41):
            cash, batch, *_ = cost(g, b, False, False)
            if cash <= 0:
                continue
            k, j, pad, coeff = best_cell(g, b)
            for key, available in (("unmasked" if b == 25 else "masked", cash),
                                   ("twice", cash - batch)):
                candidate = (available/(k*g), g, b)
                chosen[key] = max(candidate, chosen.get(key, candidate))
    print("grid", chosen)
    fixed = ((35, 34), (50, 36))
    for g, b in dict.fromkeys((*fixed, chosen["unmasked"][1:], chosen["masked"][1:])):
        report(g, b)
        if b > 25:
            report(g, b, shared=True)
            report(g, b, cyclic=True)
    report(*chosen["twice"][1:], double=True)
    rate, g, b = chosen["masked"]
    cash = cost(g, b, False, False)[0]
    total = g*best_cell(g, b)[0]
    for panels, bits, number in ((34, 25, 155380), (35, 34, 115372)):
        control = repack.quote(panels, bits, number)
        saved = cash - total*control[0]
        print("old", panels, bits, "calendar saved percent speedup", f"{saved:.3f}",
              f"{100*saved/caps.YEAR:.7f}", f"{caps.YEAR/(caps.YEAR-saved):.9f}")
    print("controls at same g b, cash, K")
    for bits in (25, b):
        cap_old = repack.least_cap(g, bits)
        print(bits, repack.quote(g, bits, cap_old))
    matched(g, b)


def matched(g, b):
    k, _, pad, coeff = best_cell(g, b)
    cash, batch, other, tape, jobs = cost(g, b, False, False)
    n = g*(caps.N//g)
    trials = g*k
    old_tape = (g*(draw.V_BITS + draw.SLOPE_BITS) + 7)//8 + 16*n
    extra = D(old_tape - tape)*(D("1e-9") + D(1 + jobs)/repack.TRANSPORT)
    extra += jobs*65536*(2*g - 2)*D(".000009622")
    a, d, x, y, base, slope = coeff
    # With fresh wide inputs per panel, raw rates are already unconditional.
    assert net(g, k, (a, d, x, 0, base, slope)) >= net(g, k, coeff)
    assert net(g, k, coeff) > D(".5")
    print("matched independent tape, cost, rate, saved %, speedup", old_tape,
          float(cash-extra), float((cash-extra)/trials), float(100*extra/caps.YEAR),
          float(caps.YEAR/(caps.YEAR-extra)))
    print("winning clean, t, gamma, checks", k*(a-(k-1)*d),
          k*(x+y/(a-(k-1)*d)), D(k)/pad, batch+other+g)


def checks():
    repack.check_bounds()
    tally = Counter()
    phases = []
    for q in (11, 17, 23):
        histogram = Counter()
        for h, u in product(range(1, q), range(q)):
            r = 2**13
            t, e = divmod(h*r + u, q)
            assert 0 < t+1 < r
            histogram[(t+1) % 7] += min(h, q-h)
            for p in (5, 7):
                assert (t+1) % p == (1 + (h*(r % p) + u-e)*pow(q, -1, p)) % p
                tally["residues"] += 1
            tally["exact"] += e == 0
        assert sum(histogram.values()) == q*(q*q-1)//4
        phases.append(Q(histogram[0], sum(histogram.values())))
    # One sampled denominator per panel versus one denominator for both.
    assert (sum(phases)/3)**2 < sum(v*v for v in phases)/3
    for size in range(1, 8):
        for pad in range(1, 8):
            z = max(size, pad)
            for k in range(1, pad+1):
                rows = list(combinations(range(z), k))
                assert Q(sum(0 in r for r in rows), len(rows)) == Q(k, z)
                if size > 1:
                    assert Q(sum(0 in r and 1 in r for r in rows), len(rows)) == Q(k*(k-1), z*(z-1))
                tally["subsets"] += len(rows)
    # Cyclic toy lines, distinct ranges with unit anchors and complete slope periods.
    for start in (17, 17017):
        period = 7*11
        for i in range(5):
            for y in range(period):
                n = start + 30*y
                if not all(n % j for j in range(2, isqrt(n)+1)):
                    continue
                counts = [sum(gcd(n + 30*(j-i)*(1+2*t), period) == 1 for j in range(5))
                          for t in range(period)]
                mean = Q(sum(counts), period)
                var = sum((x-mean)**2 for x in counts)/period
                assert mean == 1 + 4*Q(60, 77)
                assert var <= 4*Q(60, 77)*Q(17, 77)
                kept = sum(Q(2, max(x, 3)) for x in counts)/period
                assert float(kept) >= 2/(3 + (float(mean-3) + float(var + (mean-3)**2)**.5)/2)
                tally["anchors"] += 1
    for a, b, c, d in product(range(1, 5), repeat=4):
        if a > b or c > d:
            continue
        s, u, t, v = (Q(x, 5) for x in (a, b, c, d))
        mean = (s+t)/2
        weighted = (s*u+t*v)/(s+t)
        x = (u+v)/2
        sigma = abs(u-v)/2
        bound = x + sigma*(x+sigma)/mean
        def continuation(p):
            return sum(max(Q(0), 1-p)**j for j in range(6))
        exact = (s*continuation(u)+t*continuation(v))/2
        assert exact >= mean*continuation(weighted) >= mean*continuation(bound)
        tally["mixtures"] += 1
        tally["marginal failures"] += exact < mean*continuation(x)
    assert min(tally.values()) and tally["marginal failures"]
    print("checks", dict(tally), "errors", *map(float, ERROR))


if __name__ == "__main__":
    checks()
    grid()
