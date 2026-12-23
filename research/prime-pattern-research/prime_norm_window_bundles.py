"""Conditional nomination bounds on the guarded 56-quartet draw."""

from collections import Counter
from cmath import exp, pi
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil, gcd, isqrt, prod


def mean(values):
    values = list(values)
    return sum(values) / len(values)


def character(x):
    return exp(2j*pi*(x % 1))


def correlation(row):
    return [mean(a*row[(k+d) % len(row)] for k, a in enumerate(row))
            for d in range(len(row))]


def square_checks():
    stats = Counter()
    for primes, cutoff in [((3, 5, 7), 15), ((5, 7, 11), 35), ((3, 7, 11, 13), 39)]:
        period = prod(primes)
        factors = {d: [p for p in primes if d % p == 0]
                   for d in range(1, period+1) if period % d == 0}
        phi = {d: prod(p-1 for p in ps) for d, ps in factors.items()}

        def ramanujan(d, x):
            return prod(p*(x % p == 0)-1 for p in factors[d])

        support = [d for d in factors if d <= cutoff]
        weights = {d: Q((-1)**len(factors[d]), phi[d]) for d in support}
        mass = sum(map(abs, weights.values()))
        square = []
        for x in range(period):
            total = sum(w*ramanujan(d, x) for d, w in weights.items())
            if gcd(x, period) == 1:
                assert total == mass
                stats["survivors"] += 1
            square.append((total/mass)**2)
        assert mean(square) == 1/mass
        for p in primes:
            conditional = sum(abs(w) for d, w in weights.items()
                              if d*p > cutoff and d % p)/mass**2
            assert mean(square[::p]) == conditional <= 1/mass
            stats["conditionals"] += 1
        coeff = {}
        for d, ps in factors.items():
            coeff[d] = mean(square[x]*ramanujan(d, x) for x in range(period))/phi[d]
            assert abs(coeff[d])*mass*phi[d] <= 3**len(ps)
            if d > cutoff**2:
                assert coeff[d] == 0
            for p in ps:
                assert abs(coeff[d]) <= (Q(1, p)+Q(1, p-1))/mass
            stats["rational classes"] += 1
        for x in range(period):
            assert sum(c*ramanujan(d, x) for d, c in coeff.items()) == square[x]
            stats["reconstructions"] += 1

        for step, start, size in [(2, 1, 16), (4, 5, 32), (8, 11, 64)]:
            wave = [float(square[(start+step*i) % period]) for i in range(size)]
            hits = [int(gcd(start+step*i, period) == 1) for i in range(size)]
            assert all(x <= y for x, y in zip(hits, wave))
            off, transformed = 0, []
            frequencies = [(a*step % period, float(coeff[period//gcd(a, period)]) *
                            character(a*start/period)) for a in range(period)
                           if coeff[period//gcd(a, period)]]
            for k in range(size):
                direct = mean(x*character(-k*i/size) for i, x in enumerate(wave))
                estimate, wrong = 0j, 0j
                for a, weight in frequencies:
                    delta = (a*size-k*period) % (period*size)
                    theta = delta/(period*size)
                    kernel = (1-character(size*theta))/(size*(1-character(theta))) if delta else 1
                    estimate += weight*kernel
                    wrong += weight*(delta == 0)
                assert abs(estimate-direct) < 1e-9
                stats["broken period"] += abs(wrong-direct) > 1e-8
                stats["wrong sign"] += abs(estimate-direct.conjugate()) > 1e-8
                stats["cyclic coefficients"] += 1
                if k:
                    off = max(off, abs(direct))
                transformed.append(mean(x*character(-k*i/size) for i, x in enumerate(hits)))
            energy = mean(x*x for x in correlation(hits))
            density = mean(hits)
            assert abs(energy-sum(abs(x)**4 for x in transformed)) < 1e-9
            assert energy <= mean(wave)*density**3+off*density**2+1e-9
            stats["energies"] += 1
    assert stats["broken period"] and stats["wrong sign"]
    print("square", dict(stats))


def capacities(patterns, size, cap, stats):
    """Exact filled union mass and optimal real coverage at each list length."""
    s = Q(2*cap, size)
    rows = []
    for left, right in patterns:
        trimmed = [set(sorted(slot)[:cap]) for slot in (left, right)]
        stats["trimmed"] += sum(len(slot) for slot in (left, right))-sum(map(len, trimmed))
        stats["duplicates"] += len(trimmed[0] & trimmed[1])
        union = set.union(*trimmed)
        fill = Q(2*cap-len(union), size-len(union))
        rows.append(([Q(1) if i in union else fill for i in range(size)], trimmed))
        stats["padding"] += fill != 0
    records = []
    for relative in product(range(size), repeat=len(rows)-1):
        shifts = (0,)+relative
        shifted = [row[d:]+row[:d] for (row, _), d in zip(rows, shifts)]
        capacity = 1-mean(prod(1-a for a in col) for col in zip(*shifted))
        sets = [{(i-d) % size for i in slot}
                for (_, slots), d in zip(rows, shifts) for slot in slots]
        best = [Q(0)]
        for count in range(1, len(sets)+1):
            best.append(Q(max(len(set.union(*choice)) for choice in combinations(sets, count)), size))
            assert best[-1] <= min(capacity, Q(count*cap, size))
            stats["list lengths"] += 1
        records.append((capacity, best))
        stats["relative shifts"] += 1
        for x in range(size):
            stats["missed wraps"] += any(x+d >= size and row[(x+d) % size]
                                         for (row, _), d in zip(rows, shifts))
    actual = [c for c, _ in records]
    b = len(patterns)
    assert mean(actual) == 1-(1-s)**b
    functions = [correlation(row) for row, _ in rows]
    second = mean(prod(1-2*s+j for j in values) for values in zip(*functions))
    assert mean((1-c)**2 for c in actual) == second
    assert second <= mean(mean((1-2*s+j)**b for j in values) for values in functions)
    stats["omitted shift"] += (1-actual[0])**2 != second
    return records


def selection_checks():
    stats = Counter()
    pairs = [({1, 4}, {1}), ({0}, {3}), (set(), {2})]
    blocks = [capacities(pairs[:b], 8, 1, stats) for b in (3, 2, 1)]
    allocations = [cost for cost in product(range(5), range(5), range(3)) if sum(cost) == 4]
    total = Q(1, 2)
    for records in product(*blocks):
        best = max(1-prod(1-row[i] for (_, row), i in zip(records, cost)) for cost in allocations)
        excess = max(Q(0), max(c for c, _ in records)-total/2)
        assert best <= total-total**2/4+excess**2
        stats["optimal lists"] += 1
    # The eight possible singleton locations cover the entire absolute word.
    singletons = [{i} for i in range(8)]
    assert max(map(len, singletons)) == 1
    assert all(any(i in slot for slot in singletons) for i in range(8))
    for j, high, h in product(range(3), range(3), (1, 2, 3)):
        width = 1 << h
        for low, top, offset in product(range(1 << j), range(1 << high), range(width)):
            values = [low+(((x+offset) % width)+top*width)*(1 << j) for x in range(width)]
            assert sorted(values) == [low+(x+top*width)*(1 << j) for x in range(width)]
            stats["word permutations"] += 1
            stats["wrong carry"] += values[-1] != low+(width-1+offset+top*width)*(1 << j)
    assert all(stats[key] for key in ("duplicates", "padding", "trimmed", "omitted shift",
                                      "missed wraps", "wrong carry"))
    print("selection", dict(stats))


def sqrt_upper(x):
    scale = 10**24
    return Q(isqrt(x.numerator*scale**2//x.denominator)+1, scale)


def physical():
    r, support = 166096404, 26000000
    length = 221229713-(48518972-2*116054)
    bits = 61979578
    hidden = length-bits
    s = Q(17569, 1000000)
    p = s/2**17
    wheel = Q(3240017066179, 10**14)
    log_two_low = Q(693147180559945, 10**15)
    assert hidden > 4*support+6000000
    assert 67+2*r-221229684-length+bits == -80
    assert (1+Q(1, 2**40))/(wheel*2*r*log_two_low) < p
    assert Q(1, support)/(wheel*log_two_low) < 13*p-Q(1, 2**80)
    assert 14*s**4+Q(13, 2**22)*s**3 < 15*s**4
    debit = Q(56*2**17, 2**40)+Q(1, 2**100)
    assert debit < Q(1, 2**17)
    total = 32*s

    def moments(b, energy):
        a = 1-(1-s)**b-total/2
        base = (1-2*s)**b+b*s**2*(1-2*s)**(b-1)
        tail = (1-s)**b-(1-2*s)**b-b*s*(1-2*s)**(b-1)
        v = base+energy*tail/s**2-(1-s)**(2*b)
        assert v >= 0
        return a, v

    def upper(b, c, energy):
        a, v = moments(b, energy)
        d, w = moments(c, energy)
        radical = (v+w+(a+d)**2)*(v+w+(a-d)**2)
        return total-total**2/4+(a*a+d*d+v+w+sqrt_upper(radical))/2

    def outward(x):
        return f"{ceil(x*10**12)/10**12:.12f}"

    print("width", length, hidden, "trimming", outward(debit))
    for b in (1, 23, 24):
        full, residual = divmod(32, b)
        print("mass", b, outward(1-(1-b*s)**full*(1-residual*s)+debit))
    assert 1-(1-23*s)*(1-9*s)+debit < Q(1, 2)
    assert 1-(1-24*s)*(1-8*s) > Q(1, 2)
    for b in (27, 28, 29, 30):
        c = min(b, 56-b)
        coarse = upper(b, c, s**3)
        fine = upper(b, c, 15*s**4)
        print("capacity", b, c, outward(coarse+debit), outward(fine),
              outward(fine+debit))
        assert (fine+debit < Q(1, 2)) == (b <= 29)
        assert (coarse+debit < Q(1, 2)) == (b <= 27)
    print("21, unrestricted", outward(16*s+debit))


def denominator_checks():
    stats = Counter()
    for primes in ((3, 5, 7), (3, 5, 7, 11), (5, 7, 11, 13)):
        period = prod(primes)
        by_scale = {}
        for q in range(2, period+1):
            if period % q:
                continue
            factors = [p for p in primes if q % p == 0]
            small = [d for d in range(1, q+1) if q % d == 0 and d**3 <= q*q]
            choices = sum(2**sum(d % p == 0 for p in factors) for d in small)
            assert 3**len(factors) <= 3*choices
            stats["denominators"] += 1
            for d in small:
                index = q.bit_length()-1, d
                by_scale.setdefault(index, []).extend(a*(period//q) for a in range(1, q)
                                                        if gcd(a, q) == 1)
        for (power, d), numerators in by_scale.items():
            numerators.sort()
            wrap = numerators[1:]+[numerators[0]+period]
            gap = min(b-a for a, b in zip(numerators, wrap))
            assert (gap << (2*power+2)) >= d*period
            stats["spacing"] += len(numerators)
    for p in (3, 5, 7, 11, 13):
        for left, right in ((1, 0), (0, 1), (1, 1)):
            row = [Q(p*(x == 0)-1, p-1)**(left+right) for x in range(p)]
            for k in range(1, p):
                value = mean(a*character(k*x/p) for x, a in enumerate(row))
                expected = Q(1, p-1) if left != right else Q(p-2, (p-1)**2)
                assert abs(value-expected) < 1e-9
                stats["local factors"] += 1
    print("denominators", dict(stats))


def endpoint_checks():
    stats = Counter()
    price = Q(48, 100)
    for n in range(10, 29):
        t = Q(n, 50)
        for used in range(n+1):
            x = Q(used, 50)
            for hits in range((n+1)//2, used+1):
                y = Q(hits, 50)
                d = max(Q(0), (y-price*x)/(1-price))
                left = t-(t/2)**2+max(0, d-t/2)**2
                right = price*t+(1-price)*d
                exact = y+(1-y)*(t-x)
                assert exact <= max(left, right)
                assert exact <= left+max(Q(0), t+price-1)**2/4
                stats["packed"] += 1
                stats["linear wins"] += right > left
                stats["quadratic fails"] += exact > left
    assert stats["quadratic fails"]
    print("endpoint", dict(stats))


def enlarged_cutoff():
    s = Q(17569, 1000000)
    p = s/2**17
    h = 110963271
    wheel = Q(3240017066179, 10**14)
    log_two_low = Q(693147180559945, 10**15)
    total = 32*s
    half = total/2
    for support, ratio in [(26000000, 13), (51700000, Q(643, 100)), (55480000, Q(6))]:
        assert Q(1, support)/(wheel*log_two_low) < ratio*p-Q(1, 2**80)
        assert ratio*Q(1, 2**22) < s/100
    assert Q(107, 100)*2*51700000+120 < h
    assert 3+27+29-Q(512, 3) < -100
    assert 3+27+87+2*55480000-h < -100
    assert 110960000 < 2**27 and Q(110960000, 25*(2**25-1)) < log_two_low

    def moments(b, energy):
        q = 1-2*s
        first = q**b+b*s*s*q**(b-1)
        return first+energy*s*s*((1-s)**b-q**b-b*s*q**(b-1))

    def limit(b, ratio, energy, price):
        r = (1-s)**(b-1)
        base = (1-2*s)**(b-1)
        var = ratio*(moments(b-1, energy)-base+Q(1, 2**22))-r*r+base
        positive = (r-price+sqrt_upper((r-price)**2+var))/2
        d = (1-(1-s)**b-b*s*r+b*s*positive)/(1-price)
        if b == 56:
            return price*total+(1-price)*d
        x = d-half
        v = b*s*s/8
        if b >= 40:
            assert half <= d < 1-price
            extra = (total+price-1)**2*v/(4*((1-price-d)**2+v))
            return total-half**2+x*x+v+extra
        assert price <= 1-total
        c = 56-b
        y = 1-(1-s)**c-half
        v += moments(c, energy)-(1-s)**(2*c)
        cross = sqrt_upper(((x+y)**2+v)*((x-y)**2+v))
        return total-half**2+(x*x+y*y+v+cross)/2

    for ratio, energy in [(Q(643, 100), Q(65, 10)), (Q(6), Q(601, 100))]:
        for b in [*range(35, 42), 56]:
            price = Q(437, 1000) if b < 40 else Q(48, 100)
            if b == 56:
                price = Q(36, 100)
            bound = limit(b, ratio, energy, price)+Q(1, 2**17)
            assert (bound < Q(1, 2)) == (b <= (40 if ratio == 6 else 39))
            print("refined", ratio, b, ceil(bound*10**12))


def ranking_checks():
    # At each step expose a common new column, with a public stopping rule.
    size = 16
    stats = Counter()
    cells = {}
    forbidden = Counter()
    for words in product(range(size), repeat=3):
        j = high = 0
        while j+2*high < 3:
            low = [w % (1 << j) for w in words]
            top = [w >> (4-high) for w in words]
            branch = (sum(low)+sum(top)+j) % 3
            if branch == 2:
                break
            if branch == 1 and j+2*high <= 1:
                high += 1
            else:
                j += 1
        width = size >> (j+high)
        edges = tuple((w % (1 << j), w >> (4-high)) for w in words)
        middle = [(w >> j) % width for w in words]
        offset = tuple((v-middle[0]) % width for v in middle)
        key = (j, high, edges, offset)
        cells.setdefault(key, []).append(words)
        forbidden[(words[0] % 2, words[0])] += 1
        stats["draws"] += 1
    for (j, high, edges, offset), actual in cells.items():
        width = size >> (j+high)
        expected = [tuple(low+(((z+d) % width)+top*width)*(1 << j)
                          for (low, top), d in zip(edges, offset)) for z in range(width)]
        assert sorted(expected) == actual
        stats["cells"] += 1
        stats["early"] += j+2*high < 3
        good = [set(range(0, 11, 3)), {0, 3, 6, 12}, {5, 9, 11, 12, 15}]
        counts = [sum(row[i] in good[i] for row in actual) for i in range(3)]
        order = sorted(range(3), key=lambda i: (-counts[i], i))
        stats["ties"] += len(set(counts)) < 3
        excess = [max(0, x-width//4) for x in counts]
        for k in (1, 2, 3):
            hits = sum(row[i] in good[i] for row in actual for i in order[:k])
            assert hits == sum(counts[i] for i in order[:k])
            assert max(0, hits-k*(width//4))**2 <= k*sum(x*x for x in excess)
            stats["cutoffs"] += 1
    # If the decision to stop at the root depends on a hidden bit,
    # words in the root cell no longer have uniform low bit.
    assert all(forbidden[0, i] == 0 for i in range(1, size, 2))
    assert stats["early"] and stats["ties"]
    print("adaptive", dict(stats))

    p = Q(17569, 1000000*2**17)
    baseline = (1-Q(1, 10**6))/(Q(3240017066179, 10**14)*332192809*
                                   Q(693147180559946, 10**15))
    count = 56*2**17
    upper_log = 332192809*Q(693147180559946, 10**15)
    upper_wheel = Q(3240017180909, 10**14)
    assert 166096404+32-172942849+28 < -100
    main_ratio = (1+Q(1, 2**40))*Q(332192809, 332192808)
    for budget, adaptive in ((61979500, True), (61979578, False),
                             (61979595, False), (61979596, False)):
        variance = Q(budget+2 if adaptive else 1, 2**(61979658-budget))
        for k in (1, 2**22, count):
            deviation = sqrt_upper(count*variance/k)
            rate = p+deviation
            ratio = rate/baseline
            same_wheel = (main_ratio+upper_wheel*upper_log*deviation)/(1-Q(1, 2**100))
            if adaptive:
                assert ratio < Q(1000002, 1000000)
                assert same_wheel < 1+Q(4, 10**9)
            if k == 1:
                assert (ratio < 10) == (budget <= 61979595)
            print("rank", budget, k, "rate x1e18", ceil(rate*10**18),
                  "lift x1e12", ceil(ratio*10**12), "matched x1e12", ceil(same_wheel*10**12))


if __name__ == "__main__":
    square_checks()
    selection_checks()
    physical()
    denominator_checks()
    endpoint_checks()
    enlarged_cutoff()
    ranking_checks()
