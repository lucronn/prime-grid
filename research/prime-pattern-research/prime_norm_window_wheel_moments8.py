"""Local affine constraints and a cumulative cap for signed-norm inversions."""

from collections import Counter
from dataclasses import replace
from decimal import Decimal as D
from itertools import product
from random import Random
from time import process_time_ns

from prime_norm_window_wheel_bandpilot import coefficients, norm
from prime_norm_window_wheel_emptybox import Input, origin
from prime_norm_window_wheel_rowinverse import Budget, inverse_reader
from prime_norm_window_wheel_slopebatch import base, interval_upper, price
from prime_norm_window_wheel_slopepilot import batches, plant


PARITY = (((-1, 0, 1, 0, 0, 0), 0, 2), ((0, -1, 0, 0, 1, 0), 0, 2))


def moments(coeffs, h):
    _, u, v, a, cross, c = coeffs
    u, v = u % 8, v % 8
    # Normalize the odd vertical component to one. Its square is one mod 8.
    half = (cross//2) % 8
    l, r = (1, half) if a % 2 else (half, 1)
    assert (a-l*l) % 8 == (cross-2*l*r) % 8 == (c-r*r) % 8 == 0
    assert (u*r-v*l) % 2
    vertical = (l, r, 0, 0, 0, 0)
    square = (0, 0, l*l, 2*l*r, r*r, 0)
    mixed = (0, 0, l*u, l*v+r*u, r*v, 0)
    other = (0, 0, u*u, 2*u*v, v*v, 0)
    columns = list(zip(vertical, square, mixed, other))
    second = tuple((s-z) % 2 for z, s, _, _ in columns)
    third = tuple((h*z-t-s) % 2 for z, s, t, _ in columns)
    fourth = tuple((w+2*h*s-6*(h*z-t)+11*s-6*z) % 8 for z, s, t, w in columns)
    return ((second, 0, 2), (third, 0, 2), (fourth, h*h % 8, 8))


def satisfies(cuts, point):
    return all(sum(a*x for a, x in zip(row, point)) % modulus == rhs
               for row, rhs, modulus in cuts)


def local_checks():
    counts = Counter()
    for h in range(8):
        for l, s, t, w in product(range(8), repeat=4):
            cube = h*l-t
            fourth = w-h*h+2*h*s
            true = (s == l*l % 8 and t == l*(h-s) % 8 and w == (h-s)**2 % 8)
            valid = (s-l) % 2 == (cube-s) % 2 == 0
            counts[h, "omit"] += valid
            valid &= (fourth-6*cube+11*s-6*l) % 8 == 0
            counts[h, "full"] += valid
            counts[h, "true"] += true
            assert valid or not true
            if true:
                counts["wrong sign"] += (fourth-4*h*s-6*cube+11*s-6*l) % 8 != 0
        assert (counts[h, "omit"], counts[h, "full"], counts[h, "true"]) == (1024, 128, 8)
    assert counts["wrong sign"]
    print("8 carries, omit 1024, full 128, true 8 per carry, sign failures", counts["wrong sign"])


def compute(data, panels, name, budget=None, collect=True):
    query = data.query()
    if name == "moments":
        assert data.r**2 % 8 == 0
        coeffs = query[0]
        h = (panels[0][0]-coeffs[0]) % 8
        assert all((digit-coeffs[0]) % 8 == h for digit, _, _ in panels)
        cuts = moments(coeffs, h)
    elif name == "parity":
        cuts = PARITY
    else:
        cuts = ()
    return inverse_reader(data, panels, lazy=True, cuts=cuts, budget=budget,
                          collect=collect, query=query)


def tiny():
    counts = Counter()
    cases = []
    for u, z0, period, plant in product((16, 32), (0, 3, 7, 11), (7, 11), (False, True)):
        start = norm(u//3, z0) if plant else 12*u*u+17+u
        offset = 0 if plant else ((1+z0 % 4-17-72*start)*pow(72*16*u*u, -1, 5)) % 5
        seed = 0 if plant else (z0+4) % period
        slope = (3*z0+2) % period
        data = Input(u, z0, period, start, seed, slope, offset, 1 if z0 else 2, 4)
        panels = [(0, offset, seed)]
        coeffs, bounds, modulus, target, step = data.query()
        _, (ox, oz, p, q, s, t) = coefficients(u, z0, start)
        h = (target-coeffs[0]) % 8
        cuts = moments(coeffs, h)
        counts["odd first"] += coeffs[3] % 2
        expected, actual = set(), set()
        by_value = {}
        for i in range(5):
            value = 16*(offset+5*((seed+i*slope) % period))
            by_value.setdefault(value, []).append(i)
        for x, y, xx, xy, yy in product(*(range(lo, hi+1) for lo, hi in bounds[:5])):
            direct = norm(ox+u*(p*x+s*y), oz+u*(q*x+t*y))
            energy = (direct-start)//(u*u)
            energy += coeffs[3]*(xx-x*x)+coeffs[4]*(xy-x*y)+coeffs[5]*(yy-y*y)
            for i in by_value.get(energy, ()):
                point = (x, y, xx, xy, yy, i)
                assert (energy-target-step*i) % modulus == 0
                expected.add((0, point))
                if (xx, xy, yy) == (x*x, x*y, y*y):
                    assert direct == start+u*u*energy
                    actual.add((0, point))
                    counts["wrong carry"] += not satisfies(moments(coeffs, (h+1) % 8), point)
        if plant:
            assert actual
        for method, rules in (("plain", ()), ("parity", PARITY), ("moments", cuts)):
            found, _, stats = compute(data, panels, method)
            assert found == {entry for entry in expected if satisfies(rules, entry[1])}
            assert actual <= found
            counts[method] += len(found)
            counts[method+" tuples"] += stats["tuples"]
        counts["sites"] += len(actual)
        cases.append((data, panels))
    assert counts["wrong carry"] and 0 < counts["odd first"] < len(cases)
    print("tiny", dict(counts))
    return cases, counts["moments tuples"]


def capped(cases, limit):
    budget = Budget(limit)
    toggles = set()
    try:
        for word, (data, panels) in enumerate(cases):
            _, parity, _ = compute(data, panels, "moments", budget=budget, collect=False)
            toggles.symmetric_difference_update((word, p, i) for p, i in parity)
    except OverflowError:
        assert budget.failed and budget.used <= limit
        return None, budget.used
    assert not budget.failed and budget.used <= limit
    return toggles, budget.used


def budget_checks(cases, count):
    # Each of these separate tiny laws gets a distinct output namespace.
    expected, used = capped(cases, count)
    assert expected and used == count
    assert capped(cases, count-1)[0] is None and capped(cases, 0) == (None, 0)
    print("budget", count, "partial runs discarded", count-1, 0)


def matched():
    rng = Random(318)
    for data, _, planted, hit in batches():
        digit = planted[8][0]
        inverse = pow(72*(data.r*data.u)**2, -1, 5)
        digits = rng.sample(range(data.r**2//8-1), 17)
        plain = []
        for k in digits:
            shift = 8*(k+(k >= digit//8))+digit % 8
            start = data.start+data.u**2*shift
            offset = ((rng.randrange(1, 5)-17-72*start)*inverse) % 5
            plain.append((shift, offset, rng.randrange(data.period)))
        paired = list(plain)
        paired[8] = planted[8]
        yield data, plain, paired, hit


def timed():
    cases = list(matched())
    methods = ("plain", "parity", "moments")
    for reverse in (False, True):
        for plant in (False, True):
            ns, work = Counter(), Counter()
            for j, (data, ordinary, paired, hit) in enumerate(cases):
                panels = paired if plant else ordinary
                shift = j % 3
                order = methods[shift:]+methods[:shift]
                if reverse != plant:
                    order = order[::-1]
                baseline = None
                for method in order:
                    start = process_time_ns()
                    found, parity, counts = compute(data, panels, method)
                    ns[method] += process_time_ns()-start
                    sites = {(panel, point) for panel, point in found
                             if point[2:5] == (point[0]**2, point[0]*point[1], point[1]**2)}
                    if baseline is None:
                        baseline = sites, parity
                    assert baseline == (sites, parity)
                    if plant:
                        assert hit in sites
                    work[method] += counts["tuples"]
            print("reverse", reverse, "plant", plant, dict(ns), dict(work))
        cases.reverse()


def matched_scales():
    rng = Random(1318)
    for b in (7, 11, 15, 19):
        v = 1 << (10*b+35)
        r = 1 << (b+1)
        u = v//r
        period, start, _ = origin(u, r)
        assert v.bit_length()-8 == 10*b+28
        for z in (2*u//13, 5*u//17):
            data = Input(u, z, period, start, 0, rng.randrange(period), 0, 0, r, 491714)
            planted, hit = plant(data, [(-1, 0, 0)]*20)
            anchor, offset, seed = planted[8]
            data = replace(data, start=start+anchor*u*u)
            inverse = pow(72*v*v, -1, 5)
            ordinary = []
            for k in rng.sample(range(1, r*r//32), 20):
                digit = (anchor+32*k) % (r*r)-anchor
                number = 17+72*(data.start+digit*u*u)
                ordinary.append((digit, ((rng.randrange(1, 5)-number)*inverse) % 5,
                                 rng.randrange(period)))
            companion = list(ordinary)
            companion[8] = (0, offset, seed)
            old = [replace(data, u=2*u, r=r//2, z0=z+delta, ranks=476494)
                   for delta in (0, u)]
            yield data, old, ordinary, companion, hit


def coordinates(data, found):
    _, (ox, oz, p, q, s, t) = coefficients(data.u, data.z0, data.start)
    return {(panel, i, ox+data.u*(p*x+s*y), oz+data.u*(q*x+t*y))
            for panel, (x, y, xx, xy, yy, i) in found
            if panel < 17 and i < 476494 and (x*x, x*y, y*y) == (xx, xy, yy)}


def exchange():
    pairs = list(matched_scales())
    for reverse in (False, True):
        for planting in (False, True):
            costs = Counter()
            for j, (data, old, ordinary, companion, hit) in enumerate(pairs):
                panels = companion if planting else ordinary
                prior = [(d//4, h, a) for d, h, a in panels[:17]]
                assert all(d % 32 == 0 for d, _, _ in panels)
                baseline = None
                order = ("plain", "moments") if (j % 2 == 0) != reverse else ("moments", "plain")
                for method in order:
                    requests = [(data, panels)] if method == "moments" else [(x, prior) for x in old]
                    sites = set()
                    for case, batch in requests:
                        start = process_time_ns()
                        found, _, stats = compute(case, batch, method)
                        costs[method+" ns"] += process_time_ns()-start
                        costs[method+" tuples"] += stats["tuples"]
                        if planting and method == "moments":
                            assert hit in found
                        sites.update(coordinates(case, found))
                    if baseline is None:
                        baseline = sites
                    assert baseline == sites and (sites or not planting)
                costs["common sites"] += len(baseline)
            print("exchange reverse", reverse, "planted", planting, dict(costs))
        pairs.reverse()


def first(g, risk):
    # Stay in the proven convex range even for the largest g.
    maximum = min(524287, int(2/((g+1)*base.LOW)))
    pending = [(1, maximum)]
    def bound(lo, hi):
        return interval_upper(1, g, True, lo, hi)+D(2)**-22-D(2)**-risk

    while pending:
        lo, hi = pending.pop()
        if bound(lo, hi) < D(".5")-D("1e-18"):
            continue
        if lo == hi:
            assert bound(lo-1, lo-1) < D(".5") < bound(lo, lo)
            return lo, bound(lo-1, lo-1), bound(lo, lo)
        mid = (lo+hi)//2
        pending.extend(((mid+1, hi), (lo, mid)))
    return None


def physical():
    assert 2*11073092 < 110730935-11073092
    assert 221459963-2*(110730935-11073090) > 3
    assert (1+7/167+2**-60)**6 < 1.28
    results = []
    for g in range(17, 33):
        for risk in range(9, 2, -1):
            answer = first(g, risk)
            if answer is None:
                continue
            h, before, after = answer
            room, tape, storage, proof = price(1, g, h, True)
            for b in (11073090, 11073091, 11073092):
                mean = (D(2048)/32*D(".000017188316")*g*h*D(2)**(10*b-110730928)
                        *(1+D(2)**-40)/(1-D(2)**-40))
                cap = mean*2**risk
                results.append((b, g, h, risk, mean, cap, before, after, room, tape, storage))
    for b in (11073090, 11073091, 11073092):
        group = [row for row in results if row[0] == b]
        passing = [row for row in group if row[5] <= 1]
        chosen = min(passing) if passing else min(group, key=lambda row: row[5])
        _, g, h, risk, mean, cap, before, after, room, tape, storage = chosen
        print("b", b, "passing", len(passing), "g H 17+", g, h, "loss", risk, "mean, cap",
              f"{mean:.12g}", f"{cap:.12g}", "positions", g*h, "net",
              f"{before:.13f}", f"{after:.13f}", "room, tape, array",
              f"{room:.6f}", tape, storage)
        if b == 11073091:
            previous = min(r[5] for r in group if r[1] < g)
            print("previous best cap", previous, "coarse", cap*D("1.28"), "proof", proof,
                  "room/position", room/(g*h))


if __name__ == "__main__":
    local_checks()
    budget_checks(*tiny())
    timed()
    exchange()
    physical()
