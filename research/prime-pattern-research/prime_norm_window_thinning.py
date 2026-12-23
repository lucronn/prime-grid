"""Small checks and calendar for omitting one dyadic progression."""

from collections import Counter
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt, lcm, perm, prod

getcontext().prec = 65


def norm_checks():
    # One sign from each pair of opposite generators of a principal ideal.
    counts = Counter()
    for x, y in product(range(-32, 33), repeat=2):
        counts[x*x + 2*y*y] += 1
    for n in range(1, 1025):
        rho = sum((0, 1, 0, 1, 0, -1, 0, -1)[d % 8]
                  for d in range(1, n + 1) if n % d == 0)
        assert counts[n] == 2*rho

    # Check both polarizations of primes and the extraneous semiprime marks.
    stats = Counter()
    for n in range(17, 20000, 144):
        sites = []
        for v in range(-8, 9):
            q = 9*v - 1
            remainder = n - 8*q*q
            if remainder < 0:
                continue
            p = isqrt(remainder // 9)
            if 9*p*p == remainder:
                assert p % 2 == 1
                sites.append(q % 2)
        factors = [d for d in range(2, isqrt(n)+1) if n % d == 0]
        if not factors:
            assert len(sites) == 1
            stats["prime odd" if sites[0] else "prime even"] += 1
        elif len(factors) == 1:
            d = factors[0]
            if d != n//d and d % 8 == (n//d) % 8 == 3:
                assert sorted(sites) == [0, 1]
                stats["split semiprime"] += 1
    assert len(stats) == 3
    print("norm coefficients", 1024, "branch tests", dict(stats))


def sieve_checks():
    primes = (5, 7, 11, 13, 17, 19, 23)
    local = {}
    for p in primes:
        zero = sum((x*x + 2*y*y) % p == 0 for x, y in product(range(p), repeat=2))
        chi = 1 if p % 8 in (1, 3) else -1
        local[p] = F(zero, p*p)
        assert local[p] == 1 - F((p-1)*(p-chi), p*p)

    def density(d):
        return prod((local[p] for p in primes if d % p == 0), start=F(1))

    for cutoff in (7, 35, 80, 200):
        indices = {prod(ps): (-1)**size for size in range(len(primes)+1)
                   for ps in combinations(primes, size) if prod(ps) <= cutoff}
        h = {d: prod((local[p]/(1-local[p]) for p in primes if d % p == 0),
                     start=F(1)) for d in indices}
        total = sum(h.values())
        weights = {d: sign*sum(h[r] for r in indices if r % d == 0)/(density(d)*total)
                   for d, sign in indices.items()}
        assert weights[1] == 1 and max(map(abs, weights.values())) == 1
        assert sum(weights[d]*weights[e]*density(lcm(d, e))
                   for d, e in product(indices, repeat=2)) == 1/total
    print("local zero densities", len(primes), "exact Selberg forms", 4)


def bucket_checks():
    # Three quartets, each with a possible prime and a possible false mark.
    # The 3-bit index splits into a 2-bit bucket and 1-bit tag.
    stats = Counter()
    for states in product(range(4), repeat=3):
        marks = [2*i+j for i, state in enumerate(states) for j in range(2)
                 if state & (1 << j)]
        true = sum(x % 2 == 0 for x in marks)
        if not true:
            continue
        ideal = 1 - F(len(marks)-true, len(marks))**2
        expected = F(0)
        for column in range(4):
            buckets = [[] for _ in range(4)]
            for x in marks:
                buckets[(x >> 1) ^ ((x & 1)*column)].append(x)
            odd = [i for i, entries in enumerate(buckets) if len(entries) % 2]
            good = set()
            for i in odd:
                tag = sum(x & 1 for x in buckets[i]) % 2
                decoded = 2*(i ^ (tag*column)) + tag
                assert decoded == buckets[i][0]
                if decoded % 2 == 0:
                    good.add(i)
            choices = list(combinations(odd, min(2, len(odd))))
            wins = sum(bool(good.intersection(choice)) for choice in choices)
            actual = F(wins, len(choices))
            if column == 0 and actual < ideal*(1-F(len(marks)-1, 4)):
                stats["fixed-hash failures"] += 1
            expected += actual/4
            stats["hash draws"] += 1
        assert expected >= ideal*(1-F(len(marks)-1, 4))
    assert stats["fixed-hash failures"] > 0
    print("bucket tests", dict(stats))


def singleton_fractions(buckets, trials, cap):
    """Expected number of selected singletons divided by trials."""
    common = lcm(*range(1, buckets+1))
    shares = [common//max(trials, j+1) for j in range(buckets)]
    counts = [1] + [0]*(buckets-1)
    result = [F(0)]
    for size in range(1, cap+1):
        weighted = sum(a*b for a, b in zip(counts, shares))
        result.append(F(size*weighted, common*buckets**(size-1)))
        following = [0]*buckets
        for odd, ways in enumerate(counts):
            if odd:
                following[odd-1] += odd*ways
            if odd < buckets-1:
                following[odd+1] += (buckets-1-odd)*ways
        counts = following
    return result


def singleton_credit(size, true, buckets, trials, fractions):
    if size > trials+1:
        win = 1 - F(comb(size-true, trials), comb(size, trials))
        return fractions[size]*win
    # Inclusion-exclusion on the true singleton events.
    misses = sum((-1)**d*comb(true, d)*perm(buckets, d)*(buckets-d)**(size-d)
                 for d in range(true+1))
    loss = F(misses, buckets**size)
    if size == trials+1 and true == 1:
        loss += F(perm(buckets, size), size*buckets**size)
    return 1-loss


def independent_checks():
    trials = 2
    cases = assignments = 0
    for buckets in (3, 4):
        fractions = singleton_fractions(buckets, trials, 5)
        for size in range(1, 6):
            wins = [F(0) for _ in range(size+1)]
            selected = F(0)
            for draws in product(range(buckets), repeat=size):
                assignments += 1
                counts = Counter(draws)
                odd = sum(a % 2 for a in counts.values())
                take = min(odd, trials)
                single = 0
                for true, bucket in enumerate(draws, 1):
                    single += counts[bucket] == 1
                    wins[true] += 1-F(comb(odd-single, take), comb(odd, take))
                selected += F(single*take, max(1, odd))
            assert selected == fractions[size]*trials*buckets**size
            for true in range(1, size+1):
                lower = singleton_credit(size, true, buckets, trials, fractions)
                actual = wins[true]/buckets**size
                assert actual >= lower
                if size <= trials+1:
                    assert actual == lower
                cases += 1
    print("independent assignments, credits", assignments, cases)


def supporting_line(x, y, trials):
    return 1 - (x/(1+x))**trials - trials*x**(trials-1)*(y-x)/(1+x)**(trials+1)


def tangent_checks():
    cases = 0
    for trials in (2, 3, 8):
        for x, y in product(range(trials-1, trials+5), range(25)):
            assert supporting_line(F(x), F(y), trials) <= 1-F(y, y+1)**trials
            cases += 1
    assert supporting_line(F(1), F(0), 8) > 1
    # Enumerate dependent prime/omission outcomes with the same prime marginal.
    for false_when_empty, false_when_good in product(range(4), repeat=2):
        samples = list(product((0, 1), repeat=5))
        for w in range(1, 6):
            totals = [sum(false_when_good if bit else false_when_empty for bit in sample)
                      for sample in samples if sum(sample) == w]
            assert sum(totals) == len(totals)*(w*false_when_good+(5-w)*false_when_empty)
            cases += 1
    print("tangent and conditional checks", cases)


def independent_debit(s, mu_upper, groups, trials, tangents):
    buckets, cap = 32, 142
    gamma = (-69, -11, 22, 89, 154, 215, 271, 320, 363, 402, 436, 467)
    beta = F(".015")
    fractions = singleton_fractions(buckets, trials, cap)
    weighted = F(0)
    tail = 1-(1-s)**groups
    checks = 0
    for w, bound in enumerate(gamma, 1):
        mass = comb(groups, w)*s**w*(1-s)**(groups-w)
        tail -= mass
        x = tangents[w]
        intercept = supporting_line(x, F(0), trials)
        slope = intercept-supporting_line(x, F(1), trials)
        # With M > cap the affine penalty alone suffices, even for zero credit.
        worst = intercept-(cap+1-w)*min(slope/w, beta)
        for size in range(w, cap+1):
            candidates = range(w, size+1) if size <= trials+1 else (w, size)
            for true in candidates:
                credit = singleton_credit(size, true, buckets, trials, fractions)
                loss = intercept-slope*(size-true)/w - credit-beta*(true-w)
                worst = max(worst, loss)
                checks += 1
        assert F(bound-1, 1000) < worst <= F(bound, 1000)
        weighted += mass*F(bound, 1000)
    print("finite endpoint checks, weighted, tail", checks, float(weighted), float(tail))
    return weighted+tail+beta*groups*(mu_upper-s)


def calendar():
    two = D(2)
    ln2 = two.ln()
    r, a, low = 166096404, 110730965, 221229712
    height = 2*r + 1
    top = 2*r - a - 20
    groups, n, trials = 128, 32768, 8
    buckets, tag = 1024, 14
    slots = groups*4*n
    assert slots == buckets*2**tag
    sieve_sum = D(".029")*(1000000-4)*ln2/4
    assert sieve_sum > 5025
    assert D(2)/9 * D("1.3504") * (3*D(".03240017066179")) > D(".029")
    mu = 4*n/(D(".03240017066179")*height*ln2)
    # Use rational outward bounds in every probability sum.
    u = F(4*n, 2**20)
    s = F(".01568393")
    mu_upper = F(".0175691")
    assert D(".01568393") < D(".999999")*mu - D("12.052")*mu**2/2 - D(1)/40000
    assert D("1.000001")*mu < D(".0175691")
    bounds = [F(0), F(0)]
    tangents = {}
    for w in range(1, groups+1):
        mass = comb(groups, w)*s**w*(1-s)**(groups-w)
        empty = u*(groups-w)/((1-s)*w)
        good = u/s
        x = max(F(trials-1), F(".59")*empty + F(".41")*good)
        tangents[w] = x
        for j, y in enumerate((empty, good)):
            bounds[j] += mass*supporting_line(x, y, trials)

    true = groups*mu_upper
    false = groups*u
    collision = (true+false)*(1-(false/(true+false))**trials)/buckets
    # The carry term 2^(49116055+21-a) is smaller than 2^-86.
    assert 49116055+21-a < -86
    guard = groups*(two**(height-3*a) + 2*two**-86) + trials*two**-96
    digits = groups*2**28*(2*65535*(-two*154500**2/low).exp()
                            + 18*(-two*5000**2/(top-low)).exp())
    assert guard < two**-75 and digits < two**-250
    false_marks = groups*mu_upper/2**23
    net = min(bounds) - collision - false_marks - F(".002002") - F(1, 2**74)
    assert net > F(".50543")
    print("sieve, mu, s", *map(float, (sieve_sum, mu, s)))
    print("tangent endpoints", *map(float, bounds))
    print("bucket, false marks, net", *map(float, (collision, false_marks, net)))

    products = top//2 + 154500 + 5000 + 8
    primary = 1 + (height-2)*D(".0066899224") + products*D(".002")
    replay = primary + products*D(".001")
    budget = (D(31557600) - 75*86400 - 4*groups*4700 - slots*D(".0010003")
              - 1 - trials*primary - replay)
    queries = buckets+trials*tag
    start_bytes = groups*((low+1+86+7)//8)
    extra_bytes = (10*tag + trials*96*10 + 7)//8
    assert queries == 1136 and D(546392) < budget < D(546393)
    print("input bytes", start_bytes, extra_bytes, "response bits", queries)
    print("primary, replay, remaining, per bit", *map(float, (primary, replay, budget, budget/queries)))

    debit = independent_debit(s, mu_upper, groups, trials, tangents)
    independent_net = min(bounds) - debit - false_marks - F(".002002") - F(1, 2**74)
    assert independent_net > F(".51365045")
    responses = 32+trials*24
    byte_count = start_bytes + slots + trials*96*5//8
    print("independent correction, net", float(debit), float(independent_net))
    print("independent bytes, bits, s/bit", byte_count, responses, float(budget/responses))


if __name__ == "__main__":
    norm_checks()
    sieve_checks()
    bucket_checks()
    independent_checks()
    tangent_checks()
    calendar()
