"""Bounds for prescribed polynomial observations on a GFN suffix."""

from collections import Counter
from math import gcd, log, prod

from flint import arb, ctx

from gfn_discovery_triple_exit import CAMPAIGNS, K, SIGNS
from gfn_shift_four import axis
from gfn_suffix_units import L, SCALE, SLOW, YEAR, positive_parts, upward
from structure import primes_through


GAPS = (2, 4, 8, 12, 16, 20)
WHEEL = primes_through(37)


def menu_degree(gap):
    total = 4*sum((j-1)*((1 << j)-1) for j in range(2, gap+1))
    assert total == 4*((gap-2)*(1 << (gap+1))+4-gap*(gap-1)//2)
    return total


def coprime_part(k, base):
    common = gcd(k, base)
    while common > 1:
        k //= common
        common = gcd(k, base)
    return k


def root_checks():
    counts = Counter()
    failure = None
    for q in primes_through(401):
        for order in (4, 8, 16):
            if (q-1) % order:
                continue
            k = (q-1)//order
            units = list(range(1, q))
            nonsquares = [x for x in units if pow(x, (q-1)//2, q) == q-1]
            # Precompute on the entire field, then restrict to each image.
            events = []
            for end in range(2, 5):
                for middle in range(1, end):
                    for s, t in SIGNS:
                        degree = (1 << end)-1
                        roots = {x for x in units if (x+s*pow(x, 1 << middle, q)
                                                      +t*pow(x, 1 << end, q)) % q == 0}
                        assert len(roots) <= degree
                        events.append((degree, roots))
            assert sum(degree for degree, _ in events) == menu_degree(4)
            for d in (1, 5, 7, 35, 55):
                h = d**(order//2)//d
                n = coprime_part(k, 2*d)
                for inputs in (units, nonsquares):
                    for j in (0, 1, 3, 7, 13):
                        image = Counter(pow(a, h << j, q) for a in inputs)
                        assert len(set(image.values())) == 1 and len(image) % n == 0
                        counts["images"] += 1
                        hit = set()
                        for degree, roots in events:
                            common = image.keys() & roots
                            assert n*len(common) <= degree*len(image)
                            if k*len(common) > degree*len(image) and failure is None:
                                failure = q, order, d, len(inputs), j, k, n, len(image), degree, len(common)
                            hit.update(common)
                            counts["polynomials"] += 1
                        assert n*len(hit) <= menu_degree(4)*len(image)
                        counts["positive"] += bool(hit)
                        for width in range(2, 5):
                            roots = set().union(*(event for degree, event in events
                                                  if degree < (1 << width)))
                            assert all(q-x in roots for x in roots)
                            assert 2*n*len(image.keys() & roots) <= menu_degree(width)*len(image)
                            counts["signed"] += 1
    assert failure and counts["positive"]
    print("Field checks, counterexample replacing n by k", dict(counts), failure)


def wheel_checks():
    checks = 0
    assert len(WHEEL) == 12
    for d in (1, 5, 7, 35, 55):
        for size in (1, 3, 4, 12):
            primes = WHEEL[:size]
            density = prod(1-1/p for p in primes)
            modulus = prod(primes)
            for r in (1, 2*d, 4*d*d):
                allowed = []
                for n in range(1, 513):
                    admitted = all(n % p if 2*d % p == 0 else (1+16*r*n) % p for p in primes)
                    if gcd(n, 2*d) == 1 and gcd(1+16*r*n, modulus) == 1:
                        assert admitted
                    if admitted:
                        allowed.append(n)
                for start in (1, 5, 47, 200):
                    selected = [n for n in allowed if n >= start]
                    assert abs(len(selected)-density*(513-start)) <= 2**size
                    for budget in (1, 12, 60):
                        ratio = budget/start
                        integral = ratio if ratio <= 1 else 1+log(ratio)
                        exact = sum(min(1, budget/n)/n for n in selected)
                        assert exact <= density*integral+2**size/start
                        checks += 1
    print("Weighted wheel controls", checks)


def remaining_checks():
    checks = 0
    for length in range(1, 65):
        for overhead in (0, 1, 7, 100):
            for cutoff in (1, 3, 11, 65):
                # Evenly weight all possible first hits, including missed positions.
                direct = sum(overhead+length-j for j in range(min(length, cutoff)))
                prefix = overhead*min(cutoff, length)+sum(min(i, cutoff) for i in range(1, length+1))
                assert direct == prefix
                checks += 1
    print("Remaining checks", checks)


def sorted_costs(rows, alpha, valuation):
    primes = {p for row in rows for p in row if p != 2}
    factors = {p: 1/(1-arb(p)**(alpha-1)) for p in primes}
    weights = []
    for row in rows:
        cost = valuation[row.count(2)]
        for p in set(row):
            if p != 2:
                cost = cost*factors[p]
        weights.append(upward(SCALE*cost))
    return sorted(weights)


def signed_valuation(alpha, block):
    overhead = 60_000+arb(str(SLOW))
    fixed = overhead+4*block/(1+alpha)
    slope = block/((1+alpha)*fixed)
    valuation = [(1+arb(v)/4)**alpha*(1+slope*v) for v in range(4)]
    for v in range(4):
        for w in range(4):
            if v == 0 or w == 0:
                # The first inequality is an identity with one zero valuation.
                if v == w == 0:
                    continue
            else:
                actual = (1+arb(v+w)/4)**alpha*(overhead+(4+v+w)*block/(1+alpha))
                assert fixed*valuation[v]*valuation[w] > actual
            assert (60_000+4*block)*valuation[v]*valuation[w] > 60_000+(4+v+w)*block
    return fixed, valuation


def pricing():
    left = axis(237377, 247389)[1]
    right = axis(219468, 228725)[1]
    block = arb(str(SLOW))*L
    fixed = 60_000+4*block
    ordinary = [1+v*block/fixed for v in range(4)]
    density = prod(arb(p-1)/p for p in WHEEL)
    best = {}
    for percent in range(55, 91):
        alpha = arb(percent)/100
        x = sorted_costs(left, alpha, ordinary)
        y = sorted_costs(right, alpha, ordinary)
        signed_fixed, valuation = signed_valuation(alpha, block)
        signed_left = sorted_costs(left, alpha, valuation)
        signed_right = sorted_costs(right, alpha, valuation)
        denominator = SCALE**2*YEAR*(1-arb(2)**(alpha-1))
        for jobs, _ in CAMPAIGNS:
            envelope = positive_parts(x, y, jobs)*fixed/denominator
            paired = positive_parts(signed_left, signed_right, jobs)/denominator
            for cut in (1 << 55, K):
                for gap in GAPS:
                    budget = menu_degree(gap)*10*L
                    basic = (1+1/alpha)*arb(budget)**alpha
                    main = density*(alpha-1).exp()/alpha
                    error = 2**len(WHEEL)
                    wheel = main*arb(budget)**alpha+error
                    signed = main*arb(menu_degree(gap)*2*L)**alpha*signed_fixed+error*fixed
                    for mode, total in (("all", basic*envelope), ("wheel", wheel*envelope),
                                        ("paired", signed*paired)):
                        bound = total/arb(cut)**alpha
                        key = cut, gap, mode, jobs
                        candidate = upward(bound*10**6), percent
                        best[key] = min(best.get(key, candidate), candidate)
    for cut in (1 << 55, K):
        passed = {"wheel": [], "paired": []}
        for gap in GAPS:
            for mode in passed:
                ceilings = []
                for jobs, cost in CAMPAIGNS:
                    basic = best[cut, gap, "all", jobs]
                    micro, percent = best[cut, gap, mode, jobs]
                    years = arb(micro)/10**6
                    fraction = years/arb(cost)
                    ceilings.append(fraction)
                    print(cut, gap, jobs, "basic", basic, mode, micro, percent,
                          "percent, seconds/job", upward(fraction*10**10)/10**8,
                          upward(years*YEAR*100/jobs)/100)
                if max(ceilings) < arb(".0001"):
                    passed[mode].append(gap)
        print("Both below .01% at cut", cut, passed)


if __name__ == "__main__":
    with ctx.workprec(160):
        root_checks()
        wheel_checks()
        remaining_checks()
        pricing()
