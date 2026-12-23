"""Finite checks on the pooled square shifts, free sieve and ternary involution."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, e, gcd, isqrt, log, log2, prod

from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpull import positive_pairs
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarymoment import label


WITNESSES = {
    1: [1, 25],
    2: [25, 49],
    4: [1, 49, 73],
    8: [1, 25, 97, 121, 145, 169, 241, 265],
    16: [1, 25, 49, 73, 97, 121, 145, 169, 193, 265, 313, 337, 433, 457, 505, 529, 697, 889],
}


def centers(n, scales, stats):
    for scale in scales:
        common = gcd(n, scale)
        for d in range(1, common+1):
            if common % d == 0:
                stats["extra terms"] += d > 1
                yield scale*n//(d*d)


def shifts(center, j):
    return {center-24*(j*s)**2 for s in range(1, isqrt(center//24)//j+1, 2)}


@cache
def ordinary(n):
    assert n % 24 == 7
    count = 1
    p = 5
    while p*p <= n:
        if n % p == 0:
            multiplicity = 0
            while n % p == 0:
                n //= p
                multiplicity += 1
            count *= multiplicity+1
        p += 2
    if n > 1:
        count *= 2
    return count//2 % 2


def pooled():
    stats = Counter()
    for j, scales in WITNESSES.items():
        actual = set()
        expected = 0
        for i in (*range(64), 1, 1, 5, 5):
            n = 7+24*i
            word = set()
            for center in centers(n, scales, stats):
                visit = shifts(center, j)
                stats["visits"] += len(visit)
                word ^= visit
            bit = len(positive_pairs(n, 1, 6)) % 2
            assert sum(map(ordinary, word)) % 2 == bit
            stats["norms"] += 1
            actual ^= word
            expected ^= bit
        assert sum(map(ordinary, actual)) % 2 == expected
        stats["after pool"] += len(actual)
        stats["odd pools"] += expected
    print("Pools", dict(stats), "unique addresses", ordinary.cache_info().currsize)


def collisions():
    stats = Counter()
    groups = []
    for j in (1, 2, 4):
        for n in (7, 31, 55, 175):
            for c in centers(n, (1, 25, 49, 97), stats):
                groups.append((c, j, shifts(c, j)))
    for (a, j, left), (b, k, right) in combinations(sorted(groups, reverse=True), 2):
        delta = (a-b)//24
        assert 24*delta == a-b
        common = left & right
        if not delta:
            assert common == (left if j == k else set())
            stats["equal centers"] += 1
            continue
        found = set()
        for d in range(1, isqrt(delta)+1):
            if delta % d or (delta//d-d) % 2:
                continue
            x, y = (delta//d+d)//2, (delta//d-d)//2
            if x % (2*j) == j and y % (2*k) == k and a > 24*x*x:
                found.add(a-24*x*x)
        assert common == found
        stats["unequal centers"] += 1
        stats["hits"] += len(found)
    print("Collisions", dict(stats))


def local_sieve():
    stats = Counter()
    for bound in (19, 29):
        primes = [p for p in (5, 7, 11, 13, 17, 19, 23, 29) if p <= bound]
        for j, scales in WITNESSES.items():
            for n in (7, 31, 55, 175):
                center = scales[-1]*n
                step = 24*j*j
                classes = [sum((center-step*s*s) % p == 0 for s in range(p)) for p in primes]
                assert max(classes) <= 2
                density = prod(1-a/p for a, p in zip(classes, primes))
                hits = Counter(sum((center-step*s*s) % p == 0 for p in primes)
                               for s in range(1, 512, 2))
                for depth in (3, 5):
                    lower = sum((-1)**i*comb(h, i)*count for i in range(depth+1)
                                for h, count in hits.items())
                    assert lower <= hits[0]
                    stats["strict"] += lower < hits[0]
                    terms = list(zip(classes, primes))
                    estimate = 0
                    errors = 0
                    for i in range(depth+1):
                        for chosen in combinations(terms, i):
                            roots = prod(a for a, p in chosen)
                            modulus = prod(p for a, p in chosen)
                            estimate += (-1)**i*256*roots/modulus
                            errors += roots
                    assert abs(lower-estimate) <= errors and estimate <= 256*density+1e-8
                    stats["bounds"] += 1
    k, log_scale = 166490646, 111490500
    mass = 2*(log(1+1000000*log(2))+2)
    assert mass < 32 and 32*(5/3)/log(2) < 77
    tail = 156*log2(e*32/156)
    assert tail < -120
    assert 156*1000001 < k-160
    assert 29*65536+log_scale/16 < 9000000
    assert 29*65536+(2*k+log_scale)/16 < 30000000
    assert log_scale+132 < 111490646 and log_scale+39000000+24 < k-160
    print("Sieve", dict(stats), "mass", mass, "log2 tail", tail)


def signed(limit):
    return [v if v % 4 == 1 else -v for v in range(1, isqrt(limit)+1, 2)]


def contracted(p, nu, mask):
    # Direct finite lookup of the oriented square root at the small test periods.
    signs = range(1, p, 4)
    s = p//2
    roots = {x*x % (2*p): x for x in signs}
    step = {y: roots[(nu-6*y*y) % (2*p)] for y in signs}
    fixed, = [y for y in signs if step[y] == y]
    def f(y):
        return (mask >> label(step[y], y, p)) & 1
    offset = 1 ^ f(fixed) ^ bool(fixed & (s//2))
    u = {x: offset ^ bool(x & (s//2)) for x in signs}
    g = {}
    for y in signs:
        t = y
        g[y] = 0
        for _ in range(p.bit_length()-3):
            g[y] ^= f(t) ^ 1 ^ u[step[t]]
            t = step[t]
        assert t == fixed
    h = {x: 1 ^ g[x] ^ u[x] for x in signs}
    for y in signs:
        assert g[y] ^ g[(y+s) % p] == 1
        assert h[step[y]] ^ g[y] == f(y)
    return g, h, u


def triples(limit):
    values = signed(limit)
    for x in values:
        if x % 3 == 0:
            continue
        for y in values:
            partial = x*x+3*y*y
            if partial > limit:
                break
            for z in values:
                n = partial+3*z*z
                if n > limit:
                    break
                yield n, x, y, z


def ternary():
    limit = 4095
    stats = Counter()
    for j in (2, 4, 8, 16):
        p = 8*j
        s = p//2
        for selector in (0, (1 << j)-1, (1 << j)//3, (1 << j)-2):
            mask = ((1 << j)-1) ^ selector ^ (selector << j)
            tables = {nu: contracted(p, nu, mask) for nu in range(7, 2*p, 8)}
            rows = {n: Counter() for n in range(7, limit+1, 24)}
            for n, x, y, z in triples(limit):
                g, h, u = tables[n % (2*p)]
                row = rows[n]
                ordered = h[x % p] ^ g[y % p]
                edge = g[y % p] ^ g[z % p]
                if y < z:
                    assert edge ^ ordered ^ h[x % p] ^ g[z % p] == 0
                    row["all"] ^= edge
                    if (y-z) % p == s:
                        assert edge == 1
                        row["first"] ^= edge
                if (x-y) % p == s:
                    assert ordered == u[x % p]
                    assert u[x % p] ^ u[(x-3*((x-y)//2)) % p] == 1
                    row["second"] ^= ordered
                if x == y:
                    row["boundary"] ^= ordered
                if y == z:
                    row["diag"] ^= ordered
                row["all"] ^= ordered
                stats["triples"] += 1
            for n, row in rows.items():
                expected = sum((mask >> label(x, y, p)) & 1 for x, y in positive_pairs(n, 1, 6)) % 2
                assert row["diag"] == row["all"] == expected
                for key, weight in (("first", 24), ("second", 12)):
                    shifted = sum(ordinary(n-weight*j*j*v*v)
                                  for v in range(1, isqrt(n//weight)//j+1, 2))
                    assert row[key] == shifted % 2
                stats["ungated"] += row["second"]
                stats["no boundary"] += row["boundary"]
                stats["top only"] += (row["first"] ^ row["second"]) != expected
                stats["comparisons"] += 1
    for b in range(7, 13):
        j = 1 << b
        t, = [v for v in range(1, 12, 2) if (v*v-j*j) % 13 == 0]
        examples = [12*j*j+79*v*v for v in (t, 26-t, 26+t) if v % 3]
        assert len(examples) == 2
        assert any(n % 13 == 0 and n % 169 and not positive_pairs(n, 1, 6) for n in examples)
        assert all(n < 24*j*j and ordinary(n-12*j*j) == 1 for n in examples)
        stats["obstructions"] += 1
    print("Ternary", dict(stats))


if __name__ == "__main__":
    pooled()
    collisions()
    local_sieve()
    ternary()
