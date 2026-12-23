"""Two lists of local translations for a clipped signed norm graph."""

from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import gcd, prod

from prime_norm_half_batch import positive_count
from prime_norm_half_hybrid_check import affine, kernel
from prime_norm_half_images import norm_residue
from prime_norm_half_jump import address, first, second
from structure import primes_through


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]


def basis(x, y, size):
    row, other, _ = kernel(4*x+1+2*size, 48*y+9, 0, 4*size)
    a, b = [(size*u, 2*size*v) for u, v, _ in (row, other)]
    while True:
        if dot(a, a) > dot(b, b):
            a, b = b, a
        length = dot(a, a)
        inner = dot(a, b)
        if 2*abs(inner) <= length:
            break
        multiple = (2*inner+length)//(2*length)
        b = b[0]-multiple*a[0], b[1]-multiple*a[1]
    if a[0]*b[1] < b[0]*a[1]:
        a, b = b, a
    assert a[0]*b[1]-a[1]*b[0] == 8*size**3
    return (a, b), ((b[1], -b[0]), (-a[1], a[0]))


def local_lifts(target, prime):
    pairs = []
    mod = prime**2
    for r, s in product(range(prime), repeat=2):
        rhs, rem = divmod(target-first(r)-second(s), prime)
        if rem:
            continue
        opposite = (-pow(2, -1, mod)-r) % prime, (-3*pow(8, -1, mod)-s) % prime
        if (r, s) > opposite:
            continue
        assert (r, s) != opposite
        u, v = affine(4*r+1, 48*s+9, rhs, prime)
        x, y = r+prime*u, s+prime*v
        rx, ry = (-pow(2, -1, mod)-x) % mod, (-3*pow(8, -1, mod)-y) % mod
        assert (first(rx)+second(ry)-target) % mod == 0
        pairs.append(((x, y), (rx-x, ry-y)))
    assert 2*len(pairs) == prime-(1 if prime % 3 == 1 else -1)
    return pairs


def translations(target, dyadic, primes):
    """Stream one base and one increment per prime in scaled physical units."""
    size = dyadic*prod(primes)
    modulus = 4*size**2

    def coefficient(m):
        other = modulus//m
        return other*pow(other, -1, m)

    local = [local_lifts(target, l) for l in primes]
    factors = [coefficient(l*l) for l in primes]
    even = coefficient(4*dyadic**2)
    for x in range(dyadic):
        y = address(target, x, dyadic.bit_length()-1)
        carry = (target-first(x)-second(y))//dyadic
        y += dyadic*(carry*pow(48*y+9, -1, 4*dyadic) % (4*dyadic))
        for choices in product(*local):
            r, s = even*x, even*y
            changes = []
            for ((a, b), (da, db)), scale in zip(choices, factors):
                r += scale*a
                s += scale*b
                changes.append((scale*da % modulus, 2*(scale*db % modulus)))
            r, s = r % modulus, s % modulus
            assert (first(r)+second(s)-target) % modulus == 0
            yield (r, 2*s), changes


def offsets(start, changes, dual, period):
    result = [tuple(dot(row, start) % period for row in dual)]
    for change in changes:
        a, b = (dot(row, change) for row in dual)
        result += [((x+a) % period, (y+b) % period) for x, y in result]
    return result


def windows(center, radius, modulus):
    if 2*radius+1 >= modulus:
        return [(0, modulus-1)]
    left, right = (center-radius) % modulus, (center+radius) % modulus
    if left <= right:
        return [(left, right)]
    return [(left, modulus-1), (0, right)]


class RangeTree:
    """Sort by the first coordinate and store the second on canonical intervals."""

    def __init__(self, points):
        ordered = sorted((x, y, i) for i, (x, y) in enumerate(points))
        self.x = [x for x, _, _ in ordered]
        self.n = len(ordered)
        self.nodes = [[] for _ in range(2*self.n)]
        for j, (_, y, i) in enumerate(ordered, self.n):
            self.nodes[j].append((y, i))
        for j in range(self.n-1, 0, -1):
            self.nodes[j] = sorted(self.nodes[2*j]+self.nodes[2*j+1])

    def query(self, horizontal, vertical):
        a = self.n+bisect_left(self.x, horizontal[0])
        b = self.n+bisect_right(self.x, horizontal[1])
        selected = []
        while a < b:
            if a % 2:
                selected.append(a)
                a += 1
            if b % 2:
                b -= 1
                selected.append(b)
            a //= 2
            b //= 2
        for node in selected:
            entries = self.nodes[node]
            lo = bisect_left(entries, (vertical[0], -1))
            hi = bisect_right(entries, (vertical[1], self.n))
            for j in range(lo, hi):
                yield entries[j][1]


def join(left, right, radii, period, unit=1):
    tree = RangeTree(left)
    def scaled_windows(x, radius):
        for lo, hi in windows(-x, radius, period):
            first_grid = -(-lo//unit)
            if first_grid <= hi//unit:
                yield first_grid, hi//unit

    for j, (x, y) in enumerate(right):
        for h, v in product(scaled_windows(x, radii[0]), scaled_windows(y, radii[1])):
            for i in tree.query(h, v):
                yield i, j


def compare_compressed(base, shifts, primes, cut, dual, period, radii, stats):
    left = offsets((0, 0), shifts[:cut], dual, period)
    right = offsets(base, shifts[cut:], dual, period)
    small = prod(primes[:cut])
    unit = period//(small*small)
    compressed = [(x//unit, y//unit) for x, y in left]
    assert all(x % unit == y % unit == 0 for x, y in left)
    for change, prime in zip(shifts, primes):
        u, v = (dot(row, change) for row in dual)
        assert period//gcd(period, u, v) == prime**2
        stats["orders"] += 1
    pairs = list(join(compressed, right, radii, period, unit))
    assert sorted(pairs) == sorted(join(left, right, radii, period))
    # Truncate the stored coordinates to multiples of 1/small.
    coarse = [(x//small, y//small) for x, y in compressed]
    dropped = set(pairs)-set(join(coarse, right, radii, period, unit*small))
    stats["compressed pairs"] += len(pairs)
    stats["truncated misses"] += len(dropped)
    return dropped


def lift_values(value, limit, period):
    return range(-limit+(value+limit) % period, limit+1, period)


def recover(target, size, side, base, shifts, primes, cut, stats):
    vectors, dual = basis(base[0] % size, base[1]//2 % size, size)
    period = 8*size**3
    radii = [side//2*(abs(a)+abs(b)) for a, b in dual]
    left = offsets(base, shifts[:cut], dual, period)
    right = offsets((0, 0), shifts[cut:], dual, period)
    dropped = compare_compressed(base, shifts, primes, cut, dual, period, radii, stats)
    stats["entries"] += len(left)+len(right)
    stats["nonunit"] += gcd(24*base[1]+9, size) > 1
    stats["skew"] += max(dot(x, x) for x in vectors) > 4*min(dot(x, x) for x in vectors)
    for i, j in join(left, right, radii, period):
        stats["pairs"] += 1
        z = [u+v for u, v in zip(left[i], right[j])]
        ranges = [lift_values(d, h, period) for d, h in zip(z, radii)]
        assert all(ranges)
        stats["multiple"] += any(len(r) > 1 for r in ranges)
        for a, b in product(*ranges):
            x, u = divmod(a*vectors[0][0]+b*vectors[1][0], period)
            y, v = divmod(a*vectors[0][1]+b*vectors[1][1], 2*period)
            assert not u and not v and x*x+4*y*y <= 2*side*side
            diff = first(x)+second(y)-target
            assert diff % (4*size**2) == 0
            stats["lifts"] += 1
            if -side//2 <= x < side//2 and -side//4 <= y < side//4:
                stats["inside"] += 1
                stats["exact"] += not diff
                stats["sign loss"] += not diff and (i != 0 or j != 0)
                stats["wrap loss"] += not diff and (a != z[0] or b != z[1])
                stats["truncated exact loss"] += not diff and (i, j) in dropped
                yield x, y


def direct(target, side, modulus):
    lookup = defaultdict(list)
    for s in range(-side//4, side//4):
        lookup[second(s) % modulus].append(s)
    return {(r, s) for r in range(-side//2, side//2)
            for s in lookup[(target-first(r)) % modulus]}


def panels():
    stats = Counter()
    for dyadic, primes, side in ((4, (), 64), (4, (5,), 256), (4, (7,), 512),
                                 (4, (5, 7), 512), (4, (7, 13), 1024),
                                 (4, (5, 7, 11), 1024)):
        size = dyadic*prod(primes)
        target0 = next(t for t in range(0, 3*size, 3) if (t+1) % dyadic == 0
                       and all((32*t+31) % p == norm_residue(p) for p in primes))
        for target in (target0, target0+3*size, target0+12*size):
            truth = direct(target, side, 4*size**2)
            exact = sum(first(x)+second(y) == target for x, y in truth)
            assert exact == positive_count(32*target+31)
            for cut in sorted({0, len(primes)//2, len(primes)}):
                seen = set()
                for base, shifts in translations(target, dyadic, primes):
                    stats["groups"] += 1
                    for point in recover(target, size, side, base, shifts, primes, cut, stats):
                        assert point not in seen
                        seen.add(point)
                assert seen == truth
                stats["panels"] += 1
    print("signed replays", dict(stats))
    assert all(stats[key] for key in ("multiple", "skew", "nonunit", "sign loss", "wrap loss"))
    assert stats["truncated exact loss"] and stats["pairs"] == stats["compressed pairs"]


def controls():
    stats = Counter()
    for period in (7, 16, 31):
        points = [(i, i*i % period) for i in range(period)]+[(0, 0), (0, 0)]
        for radii in product((0, 1, period//2, period+2), repeat=2):
            got = list(join(points, points, radii, period))
            expected = {(i, j) for i, p in enumerate(points) for j, q in enumerate(points)
                        if all(min((a+b) % period, (-a-b) % period) <= h
                               for a, b, h in zip(p, q, radii))}
            assert len(got) == len(expected) and set(got) == expected
            stats["rectangles"] += 1
            stats["reports"] += len(got)
    print("range controls", dict(stats))


def physical():
    k = 166_096_420
    h = 2_063_687
    mu = Q("1.103")
    # Bound T by consecutive powers of two. Use the former for the cap,
    # the latter for the lists. Entries and lifts are scaled separately.
    for b in (0, 8, 20, 24, 32, 48, 64, 128, 1024, h//2):
        j = (2*k+b+10+2)//3
        assert 2*(j-48_574_163) > k-48_000_000
        assert j < 117_521_795
        assert 2*j+2-117_521_795 < k+400-450
        entries = 23+j-b
        lists = mu*(1+(Q(2)**(2*b-h) if h-2*b < 64 else Q(1, 2**64)))
        lifts = 23+12+2*k-5-2*j
        charged = 9*mu*Q(2)**(lifts-entries)
        total = lists+charged
        bound = entries
        while total >= 1:
            total /= 2
            bound += 1
        if b == h//2:
            assert bound <= 110_043_080
        print("stored exponent, j, work exponent", b, j, bound,
              "payload bytes per point", (2*(3*j+3)+7)//8)
        if b <= 32:
            small = prod(primes_through(200)[2:2+b])
            byte_count = (2*(small**2-1).bit_length()+7)//8
            print("stored coordinates", byte_count, "bytes, total", byte_count*2**b)
    assert Q(".5024741660")-Q(1, 2**12) > Q(".5022300253")


if __name__ == "__main__":
    controls()
    panels()
    physical()
