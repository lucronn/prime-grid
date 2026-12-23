"""Bound the nonexceptional annual-list replacement debit by exact sums."""

from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations, product
from math import gcd

from structure import primes_through, progression_primes


SCALE = 10**24
TAIL = 1 << 17
TRIPLE = 13**3
MASS = Fraction(71, 100)
LOW = 77_137_917 << 5
HIGH = 90_999_999 << 5


def ceil_ratio(a, b):
    return (a+b-1)//b


def root(n, p):
    low, high = 1, 1 << ceil_ratio(n.bit_length(), p)
    while high-low > 1:
        middle = (low+high)//2
        if middle**p <= n:
            low = middle
        else:
            high = middle
    assert low**p <= n < high**p
    return low


def neighbor_caps(limit):
    """For each divisor r, bound the possible third products at fixed first two."""
    caps = [0]+[limit]*limit
    caps[1] = 0
    for p in primes_through(limit):
        if p <= 13:
            diameter = root(HIGH//5, p)+1-root(LOW//5, p)
            cap = (p-1)**2*((diameter+4)//3)
        else:
            cap = 14*15//2-1
        for r in range(p, limit+1, p):
            caps[r] = min(caps[r], cap)
    print("Third-neighbor prime caps", [caps[p] for p in primes_through(17)])
    return caps


def charges(positions, power, limit):
    """Upper bounds on sums of gcd(d,k)/(k-1)^power, including all tail k."""
    weights = [0]*TAIL
    for k in positions:
        weights[k] = ceil_ratio(SCALE, (k-1)**power)
    phi = list(range(limit+1))
    for p in primes_through(limit):
        for i in range(p, limit+1, p):
            phi[i] -= phi[i]//p
    partial = [0]*(limit+1)
    total = [0]*(limit+1)
    components = [0]*(limit+1)
    for r in range(1, limit+1):
        first = r*ceil_ratio(TAIL, r)-1
        tail = ceil_ratio(SCALE, first**power)
        tail += ceil_ratio(SCALE, (power-1)*r*first**(power-1))
        finite = sum(weights[r::r])
        components[r] = phi[r]*(finite+tail)
        for d in range(r, limit+1, r):
            partial[d] += phi[r]*finite
            total[d] += components[r]
    worst = max(range(1, limit+1), key=total.__getitem__)
    for d in {1, 2, 6, 13, 120, 169, worst, limit}:
        assert partial[d] == sum(gcd(d, k)*weights[k] for k in positions)
    print("Power, limit, worst index, unit and worst charges",
          power, limit, worst, total[1]/SCALE, total[worst]/SCALE)
    return total, components


def local_controls():
    """Check all targets at small orders, with every proper subset uniform."""
    targets = dependent = 0
    for k in range(2, 9):
        for d in (1, 2, 3, 6, None):
            if d is None:
                size = 4
                observations = Counter(
                    ((a+c) % k, (a+e) % k, (b+c) % k, (b+e) % k)
                    for a, b, c, e in product(range(k), repeat=size))
                index = k
            else:
                size = 3
                observations = Counter(
                    (a, b, (a+b+d*c) % k)
                    for a, b, c in product(range(k), repeat=size))
                index = gcd(k, d)
            for subset in combinations(range(size), size-1):
                projected = Counter()
                for vector, count in observations.items():
                    projected[tuple(vector[i] for i in subset)] += count
                assert len(projected) == k**(size-1) and set(projected.values()) == {k}
            for target in product(range(k), repeat=size):
                hits = observations[target]
                assert hits in (0, index)
                if size == 3:
                    assert abs(hits-1) <= index-1
                else:
                    assert abs(hits-1) <= k
                # Proper subsets have exactly the independent intersection counts.
                survivors = (k-1)**size+(-1)**size*(hits-1)
                assert 0 <= survivors <= (k-1)**size+(1 if size == 3 else 4*k)
                dependent += hits != 1
                targets += 1
    assert 0 < dependent < targets
    print("Targets, nonindependent full intersections", targets, dependent)


def pair_check(positions):
    """Use the same divisor partition in both terms of the pair envelope."""
    pair, _ = charges(positions, 2, 169)
    cost = [Fraction(c, SCALE-c+pair[1]) for c in pair]
    small = Fraction(0)
    for g in range(2, 14):
        diameter = root(HIGH//5, g)+1-root(LOW//5, g)
        units = sum(gcd(i, g) == 1 for i in range(g))
        small += (units*((diameter+4)//3)-1)*cost[g]
    # For coincident supports count all admissible remaining exponent tuples.
    partial = [5]
    counts = []
    for p in primes_through(31)[3:]:
        products = []
        for start in partial:
            value = start*p
            while value <= HIGH:
                products.append(value)
                value *= p
        counts.append(len(products))
        partial = products
    assert counts == [10, 34, 64, 65, 35, 9, 1, 0]
    large = (max(counts)-1)*max(cost[14:])
    print("Pair small, large, sum", float(small), float(large), float(small+large))
    assert small+large < Fraction(2796, 10_000)
    return small+large


def price_check():
    """Check adjacent rows at conservative rounded period-195 constants."""
    supply = 6_151_504
    with localcontext() as ctx:
        ctx.prec = 48
        target = Decimal(".504091771761")
        risk = Decimal(".000018350449")
        for density, baseline in [("1", 4_100_443), (".99", 4_141_861)]:
            p = Decimal("1.781072417990197")*32*Decimal(density)/333_192_839
            margins = []
            for n in range(baseline-1, baseline+2):
                assert n*p <= Decimal(".71")
                assert 1-(n-2)*supply*p/(supply-2) > Decimal(".282")
                debit = Decimal(".282")*n*(n-1)*p*p/(2*(supply-1))+Decimal("1.45e-9")
                gross = 1-(1-p)**n
                margins.append(gross-debit-risk-target)
            assert margins[0] < 0 < margins[-1]
            print("Density, adjacent conservative margins", density, [float(x) for x in margins])


def estimates():
    positions = [q >> 23 for q in progression_primes(1 << 23, 1 << 40) if q >= 1 << 32]
    assert len(positions) == 9704 and min(positions) >= 512 and max(positions) < TAIL
    triples, components = charges(positions, 3, TRIPLE)
    triple_bound = Fraction(max(triples), SCALE-triples[1])*MASS**3/6
    print("Triple debit at np <= .71", float(triple_bound))
    assert triple_bound < Fraction(1, 10**6)
    caps = neighbor_caps(TRIPLE)
    row = sum(c*w for c, w in zip(caps, components))
    pair_extra = Fraction(row, SCALE-triples[1])*MASS/3
    unit = Fraction(triples[1], SCALE-triples[1])*MASS**3/6
    print("Triple excess row charge, pair-normalized coefficient, residual",
          row/SCALE, float(pair_extra), float(unit))
    assert pair_extra < Fraction(219, 100_000)
    assert unit < Fraction(815, 10**11)
    four = Fraction(512, 511)*Fraction(triples[1], SCALE-5*triples[1])*MASS**4/24
    print("Four-survivor residual", float(four))
    assert four < Fraction(146, 10**11)
    assert pair_check(positions)+pair_extra < Fraction(282, 1000)
    price_check()


if __name__ == "__main__":
    local_controls()
    estimates()
