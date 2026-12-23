"""Bound and check sparse probes around rational anchors of the sixfold grid."""
from itertools import combinations, product
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from grid_order_new_theta36_chunks import LIMIT, N
from grid_order_new_theta36_thinpair import wheel
from grid_strip_holdout import small_primes


UNITS = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def norm(x, y):
    return x*x+x*y+y*y


def times(a, c, x, y):
    return a*x-c*y, a*y+c*x+c*y


def permitted(d, radius, cutoff):
    # d²(1/√3+radius)² <= cutoff, without floating-point rounding.
    left = 3*cutoff-(1+3*radius**2)*d*d
    return left >= 0 and left*left >= 12*radius*radius*d**4


def count_centers(top, torus):
    if torus:
        counts = [d*d for d in range(top+1)]
    else:
        counts = [0]+[(d-1)*(d-2)//2 for d in range(1, top+1)]
    for d in range(1, top//2+1):
        for multiple in range(2*d, top+1, d):
            counts[multiple] -= counts[d]
    if torus:
        assert all(v % 6 == 0 for v in counts[5:])
        return sum(counts[5:])//6
    return sum(counts)


def width_bound(radius):
    # Four times the maximum squared length of h(error+offset)-alpha.
    # alpha lies in the unit triangle and error in [-1/2,1/2]^2.
    corners = ((0, 0), (1, 0), (0, 1))
    upper = 0
    for (a, c), (x, y), (u, v) in product(corners, product((-1, 1), repeat=2), UNITS):
        m, n = times(-1, 2, x+2*radius*u, y+2*radius*v)
        upper = max(upper, norm(m-2*a, n-2*c))
    return upper


def sector(top):
    """Nonzero Eisenstein points up to this norm, one per rotation orbit."""
    return sum((isqrt(4*top-3*c*c)-c)//2 for c in range(isqrt(top)+1))


def shell(low, high, d):
    assert 4*high < d*d and d < low < high < 2*low
    support = [p for p in small_primes(d) if d % p == 0]
    size = 0
    for k in range(len(support)+1):
        for group in combinations(support, k):
            square = prod(group)**2
            size += (-1)**k*(sector(high//square)-sector(low//square))
    return size


def bounds():
    # Distinct rational centers stay disjoint, including their probe neighborhoods.
    assert 22_000 < LIMIT and (20*22_000**2)**2 < 2**100 and N > 100
    for cutoff in (LIMIT, 158_000_000):
        for weight, radius in ((0, 0), (2, 0), (2, 4)):
            d = max(x for x in range(5, 22_000) if permitted(x, weight+radius, cutoff))
            assert not permitted(d+1, weight+radius, cutoff)
            size = 1+3*radius*(radius+1)
            print("Period: cutoff, rings, radius, max denominator, probes",
                  cutoff, weight, radius, d, size*count_centers(d, True))
            coefficient = width_bound(weight+radius)
            d = isqrt(4*cutoff//coefficient)
            print("Width: cutoff, rings, radius, coefficient, max denominator, probes",
                  cutoff, weight, radius, coefficient, d, size*count_centers(d, False))
    size = shell(LIMIT, 158_000_000, 25_200)
    assert size == 3_032_424
    print("Distant shell per candidate", size)


def torus_centers(d, k):
    for a, c in product(range(d), repeat=2):
        if gcd(a, c, d) > 1:
            continue
        orbit = {(m % d, j % d) for m, j in (times(a, c, *u) for u in UNITS)}
        assert len(orbit) == 6
        if (a, c) != min(orbit):
            continue
        x, y = times(1-k, 2*k, a, c)
        near = product((x//d, x//d+1), (y//d, y//d+1))
        u, v = min(near, key=lambda t: norm(d*t[0]-x, d*t[1]-y))
        assert 3*norm(d*u-x, d*v-y) <= d*d
        yield a, c, u, v


def width_centers(d, k):
    for a in range(1, d):
        for c in range(1, d-a):
            if gcd(a, c, d) == 1:
                yield a, c, (k*a+d//2)//d, (k*c+d//2)//d


def reduced(b, torus):
    k = 2*3**28*wheel(97)*b
    n = 1+3*k*k
    zeta = (1+3*k+n)//2
    assert bool(fmpz(n).is_prime()) == (b == 11)
    assert (zeta*zeta-zeta+1) % n == 0
    unit_values = [pow(zeta, i, n) for i in range(6)]
    first = next((p for p in small_primes(200) if n % p == 0), None)
    assert first == (None if b == 11 else 109)
    seen = set()
    centers = torus_centers if torus else width_centers
    offsets = ((0, 0),)+UNITS
    shifts = offsets+tuple((2*x, 2*y) for x, y in UNITS)
    top = 24
    coefficient = width_bound(3)
    hits = masked = 0
    for d in range(5 if torus else 3, top+1):
        for a, c, x, y in centers(d, k):
            ax, ay = times(1-k, 2*k, a, c)
            for dx, dy in offsets:
                site = (x+dx+(y+dy)*zeta) % n
                key = min(site*u % n for u in unit_values)
                assert key and key not in seen
                seen.add(key)
                marked = False
                for sx, sy in shifts:
                    r, s = d*(x+dx+sx), d*(y+dy+sy)
                    if not torus:
                        r, s = times(-1, 2, r, s)
                    r, s = r-ax, s-ay
                    height = norm(r, s)
                    assert height > 0
                    if torus:
                        assert not permitted(d, 3, height-1)
                    else:
                        assert 4*height <= coefficient*d*d
                    direct = gcd(n, site+sx+sy*zeta)
                    assert direct == gcd(n, r+s*zeta)
                    if direct > 1:
                        assert height % direct == 0 and first and height >= first
                        marked = True
                    masked += height <= 97
                hits += marked
    assert len(seen) == len(offsets)*count_centers(top, torus)
    assert (hits > 0) == (b == 13)
    print("Reduced: b, period anchors, unique sites, marked, subchecks through 97",
          b, torus, len(seen), hits, masked)
    if torus:
        size = 0
        marked_norms = []
        for a, c, x, y in torus_centers(top, k):
            ax, ay = times(1-k, 2*k, a, c)
            height = norm(top*x-ax, top*y-ay)
            if 97 < height <= 139:
                size += 1
                if gcd(n, x+y*zeta) > 1:
                    marked_norms.append(height)
        assert size == shell(97, 139, top)
        assert sorted(marked_norms) == [p for p in small_primes(139) if n % p == 0]
        print("Reduced shell size and marked norms", size, marked_norms)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    started = process_time()
    bounds()
    for b in (11, 13):
        for torus in (True, False):
            reduced(b, torus)
    print("CPU seconds", round(process_time()-started, 3))
