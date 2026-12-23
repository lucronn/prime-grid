"""Check sparse shift compression, Bonferroni signs, and the unit-law envelope."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import fsum, gcd, log, prod

from prime_norm_window_wheel_quarticindex import order, preimages, primes_to, sign


WHEELS = (1, 3, 8, 12, 30, 60, 210, 2310)
MULTIPLIERS = (-238, 14, 239)


def divisors(n):
    return [i for i in range(1, n+1) if n%i == 0]


def power_counts(p, exponent, roots, period):
    # The exponent may be compressed independently from the list of shifts.
    histogram = Counter(pow(z, exponent, p) for z in range(1, p))
    return [sum(histogram[x*pow(-2, -b, p)%p] for x in roots) for b in range(period)]


def compare_maps(p, wheel, v, stats):
    r = order(p)
    index = (p-1)//r
    d = gcd(wheel, p-1)
    roots = [x for x in range(1, p) if (x**4+sign(v)*x**3+v*x*x+1)%p == 0]
    # Direct enumeration of powers over the entire orbit. Each shift b
    # visits exactly those j that are b modulo gcd(r,W).
    size = gcd(r, wheel)
    hits = Counter()
    x = 1
    for j in range(r):
        if (x*x*(x*(x+sign(v))+v)+1)%p == 0:
            hits[j%size] += 1
        x = -2*x%p
    for i in divisors(index):
        full = power_counts(p, wheel*i, roots, min(wheel, r))
        reduced = power_counts(p, d*i, roots, d)
        values = [full[b%r] for b in range(wheel)]
        assert values == [reduced[b%d] for b in range(wheel)]
        assert max(values) <= 4*d*i
        if i == index:
            assert values == [hits[b%size]*size*index for b in range(wheel)]
            stats["true shifts"] += wheel
        for length in {1, wheel//2+1, wheel}:
            repeats, remainder = divmod(length, d)
            total = sum(values[:length])
            assert total == repeats*sum(reduced)+sum(reduced[:remainder])
            unique = reduced[:min(d, length)]
            stats["lost multiplicity"] += total*len(unique) != length*sum(unique)
            stats["groups"] += 1
        stats["all shifts"] += wheel
    return values[-1], roots, index


def brackets(wheel):
    # Each layer counts unweighted intersections of omitted events.
    primes = [ell for ell in primes_to(wheel) if wheel%ell == 0]
    result = {}
    for d in divisors(wheel):
        active = [ell for ell in primes if (wheel//d)%ell == 0]
        result[d] = [[d*prod(s) for s in combinations(active, j)] for j in range(5)]
    return result


def check_wheels():
    stats = Counter()
    for wheel in WHEELS:
        layers = brackets(wheel)
        for p in primes_to(251)[1:]:
            cases = [compare_maps(p, wheel, v, stats) for v in MULTIPLIERS]
            # Sum the lower bracket on the true index, using each d's own
            # surrogate for the single shift W-1, including at incorrect d.
            lower = {2: 0, 4: 0}
            for d, terms in layers.items():
                counts = [sum((p-1)%m == 0 for m in layer) for layer in terms]
                exact = int(gcd(wheel, p-1) == d)
                proxy = 0
                if counts[0]:
                    for truth, roots, index in cases:
                        kernel = gcd(d*index, p-1)
                        scale = pow(-2, -((wheel-1)%d), p)
                        z = kernel*sum(pow(x*scale, (p-1)//kernel, p) == 1 for x in roots)
                        if exact:
                            assert z == truth
                        proxy += z
                for k in (2, 4):
                    lo = sum((-1)**j*counts[j] for j in range(k))
                    hi = lo+counts[k]
                    assert lo <= exact <= hi
                    assert lo*proxy <= exact*proxy <= hi*proxy
                    lower[k] += lo*proxy
                    assert hi-lo == sum((p-1)%m == 0 for m in terms[k])
                    stats["brackets"] += 1
                    stats["shared prime"] += gcd(d, wheel//d) > 1
                    stats["negative lower"] += lo < 0
                    stats["positive width", k] += bool(counts[k])
            total = sum(z for z, _, _ in cases)
            for k, value in lower.items():
                assert value <= total
                stats["strict lower", k] += value < total
    roots = [x for x in range(1, 5) if (x**4+x**3+14*x*x+1)%5 == 0]
    rows = preimages(5, 3, 4, roots)
    wrong = [sum(row[b] for row in rows.values()) for b in (0, 1)]
    assert order(5) == 4 and wrong == [0, 4]
    assert stats["lost multiplicity"] and stats["negative lower"]
    assert all(stats["positive width", k] for k in (2, 4))
    print(dict(stats))
    print("invalid index", wrong)


def valuation(n, p):
    result = 0
    while n%p == 0:
        n //= p
        result += 1
    return result


def distribution(wheel):
    laws = []
    for p in primes_to(wheel):
        if wheel%p:
            continue
        height = valuation(wheel, p)
        tail = [1]+[Fraction(1, (p-1)*p**(k-1)) for k in range(1, height+1)]+[0]
        laws.append([(p**k, tail[k]-tail[k+1]) for k in range(height+1)])
    return {prod(x for x, _ in terms): prod(y for _, y in terms) for terms in product(*laws)}


def expectations(wheel):
    units = [r for r in range(wheel) if gcd(r, wheel) == 1]
    hist = Counter(gcd(wheel, r-1) for r in units)
    law = distribution(wheel)
    assert sum(law.values()) == 1 and set(hist) <= set(law)
    assert all(hist[d] == len(units)*weight for d, weight in law.items())
    excess = []
    for bound in (3, 17, 2**17):
        u = log(log(bound))
        mean = fsum(weight*max(0, log(d)-u) for d, weight in law.items())
        direct = fsum(max(0, log(gcd(wheel, r-1))-u) for r in units)/len(units)
        assert abs(mean-direct) < 1e-13
        excess.append(round(mean, 8))

    radius = int(log(3*wheel))
    primes = primes_to(radius)
    constant = prod(Fraction(p-1, p) for p in primes)
    for m in range(1, radius+1):
        mass = prod(Fraction(p-1, p**(1+valuation(m, p))) for p in primes)
        assert mass == Fraction(constant, m)
    print("wheel, units, positive bins, excess, geometric cutoff",
          wheel, len(units), len(hist), excess, radius)


if __name__ == "__main__":
    check_wheels()
    for w in (*WHEELS, 27720):
        expectations(w)
