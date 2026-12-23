"""Singleton strike entropy and geometric coverage of first-backup gates."""

from collections import Counter, defaultdict
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb, isqrt

from structure import primes_through


N = 2**20
SLOTS = 5*N


def strikes(p):
    masks = []
    for a, b in product(range(p), repeat=2):
        masks.append(sum(1 << i for i in range(4) if (a+b*i) % p in (1, p-1)))
    counts = Counter(masks)
    assert counts[15] == 2
    assert all(counts[1 << i] == 2*(p-4) for i in range(4))
    for available in range(16):
        sizes = [(available & m).bit_count() if m != 15 else 0 for m in masks]
        mu = F(sum(sizes), p*p)
        assert mu == available.bit_count()*F(2*(p-1), p*p)
        assert F(sum(x*x for x in sizes), p*p)-mu*mu <= F(2*available.bit_count(), p)
    return masks


def singleton_controls():
    groups = defaultdict(Counter)
    trials = 0
    for x, y in product(strikes(5), strikes(7)):
        known = tuple(m if m.bit_count() != 1 else -1 for m in (x, y))
        fixed = max(0, known[0]) | max(0, known[1])
        for allowed in range(16):
            free = allowed & ~fixed
            active = free & (x | y)
            groups[known, free, active.bit_count()][active] += 1
            trials += 1
    for (_, free, k), counts in groups.items():
        assert len(counts) == comb(free.bit_count(), k)
        assert len(set(counts.values())) == 1
    # p=5 has one primary strike at index 1. p=7 and both backups are constant 0.
    assert strikes(5)[1] == 2 and strikes(7)[0] == strikes(5)[0] == 0
    print("Singleton trials, conditional distributions", trials, len(groups))


def intersection_controls():
    q = 37
    stats = Counter()
    for a in range(q):
        sites = [(1+2*(a+i)) % q for i in range(4)]
        if len(set(sites+[-y % q for y in sites])) != 8:
            continue
        lookup = {sign*y % q: (i, sign) for i, y in enumerate(sites) for sign in (1, -1)}
        for first, step in product(range(q), repeat=2):
            hits = []
            for t in range(4):
                y = (first+step*t) % q
                if y in lookup:
                    hits.append((t, *lookup[y]))
            stats["pieces"] += 1
            if len(hits) < 3 or not step:
                continue
            if len({row[2] for row in hits}) > 1:
                stats["mixed sign exceptions"] += 1
                continue
            dt = hits[1][0]-hits[0][0]
            di = hits[1][1]-hits[0][1]
            assert all((t-hits[0][0], i-hits[0][1]) == (j*dt, j*di)
                       for j, (t, i, _) in enumerate(hits))
            stats["full intersections"] += 1
    assert stats["mixed sign exceptions"] and stats["full intersections"]
    print("Folded short pieces", dict(stats))


def shapes(n):
    yield from ((i,) for i in range(n))
    for start in range(n):
        for step in range(1, n-start):
            indices = tuple(range(start, n, step))
            for length in range(2, len(indices)+1):
                yield indices[:length]


def small_sums():
    # Packed coordinates in GF(4), with t^2=t+1.
    times = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
    families = {}
    for indices in shapes(5):
        rows = {0}
        for start, ratio in product(range(1, 4), repeat=2):
            value, packed = start, 0
            for i in indices:
                packed |= value << (2*i)
                value = times[value][ratio]
            rows.add(packed)
        families[indices] = rows
    stats = Counter()
    for first, second in combinations_with_replacement(families, 2):
        supports = set()
        for a, b in product(families[first], families[second]):
            mask = sum(1 << i for i in range(5) if ((a ^ b) >> (2*i)) & 3)
            supports.add(mask)
            stats["evaluations"] += 1
            stats["cancellations"] += bool(a and b and not mask)
        for size, amount in Counter(mask.bit_count() for mask in supports).items():
            assert amount <= len(first)*len(second)*comb(size+3, 3)
            stats["fixed-size bounds"] += 1
        stats["shape pairs"] += 1
    whole = families[tuple(range(5))]
    assert all(not row or all((row >> (2*i)) & 3 for i in range(5)) for row in whole)
    assert stats["cancellations"]
    print("GF(4) pieces", dict(stats))


def multiple_mass():
    limit = 2**24
    length = (limit-N)//8
    small = primes_through(isqrt(limit))[1:]
    scaled = count = 0
    for offset in (1, 7):
        first = N+offset
        flags = bytearray([1])*length
        for p in small:
            start = -first*pow(8, -1, p) % p
            flags[start::p] = bytes((length-1-start)//p+1)
        count += flags.count(1)
        scaled += sum(2**77//(first+8*j)**2 for j, alive in enumerate(flags) if alive)
    assert count == 497_762
    known = D(scaled+count)/2**56
    tail = (D(".265")-D(".18215"))/16
    assert known+tail < D(".070")
    print("Multiple-hit mass through 24, tail and total upper", known, tail, known+tail)


def tail(t, variance):
    return (-t*t/(2*(variance+2*t/3))).exp()


def binomial_bits(n, k):
    """Log base two of the entropy upper bound for a binomial."""
    def term(t):
        return t*D(t).ln()
    return (term(n)-term(k)-term(n-k))/D(2).ln()


def production():
    lower, upper = D(".76936"), D(".76937")
    lam = D(".265")
    m = int(D(".765")*N)
    active, inactive = int(D(".117")*N), int(D(".585")*N)
    ta, tm = D(".003")*N, D(".002")*N
    assert m*(1-upper-lam/N)-ta-m*D(".070")-tm >= active
    assert m*lower-ta >= inactive
    singular = 10*lam/N
    backup = tail(N*lower-m-100, N*lam)
    edge = D(comb(N, 2))*(D(2)**-27+D(2)**-100)**2/comb(100, 2)
    primary = 2*tail(ta, m*lam)
    multiple = tail(tm, 2*m*D(".070"))
    depth = SLOTS*(1-lower)**30
    fail = singular+5*(backup+edge+primary+multiple)+depth+D(2)**-90
    assert fail < D(".000003")
    print("Singular, small backup, edge, primary, multiple, depth, union upper",
          singular, backup, edge, primary, multiple, depth, fail)
    log2 = D(2).ln()
    gates = 5*(binomial_bits(active+inactive, active)-D(active+inactive+1).ln()/log2)
    count = 48*N**2
    weight = 3*N**3
    assert N.bit_length() == 21 and D(N).ln() < 14
    assert SLOTS+comb(SLOTS, 2)+5*N**2*7 < count
    assert SLOTS**2+D("2.5")*N**2*(N-2+14) < weight
    r, aligned = 42_000, 75_000
    free_bits = r*(1+(D(weight+r*N)/r).ln())/log2+binomial_bits(5*active+2*r, 2*r)
    aligned_bits = aligned*(1+(1+(D(count+aligned)/aligned).ln())/log2)
    assert gates-free_bits > 20_000 and gates-aligned_bits > 4_800
    print("Core subset, variable, fixed zero, gate bits lower, arbitrary and aligned upper",
          m, active, inactive, gates, free_bits, aligned_bits)
    square, k = D(".0066899224"), 83_048_208
    for doubling in (D(0), D(".001"), square):
        path = (4*k-1)*square+2*k*doubling
        for layers in (2, 30):
            cost = 290*86400-2*path-D(layers*SLOTS)/1000
            print("Doubling, nominal layers, seconds per arbitrary and aligned piece",
                  doubling, layers, round(cost/(r+1), 5), round(cost/(aligned+1), 5))


if __name__ == "__main__":
    getcontext().prec = 42
    singleton_controls()
    intersection_controls()
    small_sums()
    multiple_mass()
    production()
