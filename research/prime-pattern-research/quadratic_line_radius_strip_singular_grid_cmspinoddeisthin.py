"""Exact small controls for the projected quartic and linear dyadic schedules."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import reduce
from itertools import combinations, product
from math import isqrt
from operator import xor
from random import Random

from quadratic_line_radius_strip_singular_grid_cmspinoddeislist import (
    EDGE, POWERS, SHIFT, TagField, normalize,
)
from theta_decode import Field, locator, split_roots


def xsum(values):
    return reduce(xor, values, 0)


def sketch(field, tags):
    return tuple(xsum(field.power(x, e) for x in tags) for e in POWERS)


def trace(field, x):
    total = 0
    for _ in range(field.degree):
        total ^= x
        x = field.mul(x, x)
    assert total < 2
    return total


def check_fiber(field, sums):
    """Group all roots by b directly, then verify every split quartet."""
    size = field.order+1
    d, e, t, _ = normalize(field, sums)
    assert t
    fibers = defaultdict(list)
    for x in range(size):
        y = field.mul(x, x) ^ d
        if y != x:
            b = y ^ field.mul(t, field.inverse(y ^ x))
            fibers[b].append(x)
    quartets = {b: set(roots) for b, roots in fibers.items() if len(roots) == 4}
    differences = defaultdict(set)
    for b, roots in quartets.items():
        assert quartets[b ^ 1] == {x ^ 1 for x in roots}
        assert sketch(field, roots)[:3] == sums[:3]
        assert reduce(field.mul, roots) == e ^ field.mul(b, d)
        for x, y in combinations(roots, 2):
            h = x ^ y
            assert h not in (0, 1)
            differences[h].add(b)
            u = field.mul(h, h ^ 1)
            value = field.mul(t, field.inverse(u))
            z = field.mul(value, field.inverse(field.mul(u, u)))
            assert field.mul(b, b) ^ b == d ^ field.mul(u, u) ^ value
            assert not trace(field, z)
            assert not trace(field, field.mul(field.mul(h, h), z))
            assert not trace(field, d ^ value)
        flat = roots | quartets[b ^ 1]
        directions = {x ^ min(roots) for x in flat}
        assert len(directions) == 8
        for other, points in quartets.items():
            if other in (b, b ^ 1):
                continue
            for length in (1, 2, 3):
                excluded = flat if length % 2 else directions
                assert all(xsum(c) not in excluded for c in combinations(points, length))
    assert all(len(v) == 2 for v in differences.values())
    assert 3*len(quartets) == len(differences)
    assert 24*len(quartets) <= size-2+7*(6*isqrt(size)+3)
    return {tuple(sorted(roots)) for roots in quartets.values()}


def fields():
    small = Field(4)
    groups = defaultdict(set)
    for tags in combinations(range(16), 4):
        if xsum(tags) == 1:
            groups[sketch(small, tags)[:3]].add(tags)
    for key, roots in groups.items():
        assert check_fiber(small, key+(0,)) == roots

    larger = Field(8)
    counts = []
    for a, b, c in ((0, 2, 4), (5, 66, 141), (23, 77, 173), (128, 143, 191)):
        tags = tuple(sorted((a, b, c, 1 ^ a ^ b ^ c)))
        roots = check_fiber(larger, sketch(larger, tags))
        assert tags in roots
        counts.append(len(roots))
    assert max(counts) >= 4
    print("Normalized GF(16) groups, quartets and GF(256) list sizes",
          len(groups), sum(map(len, groups.values())), counts)


def random_basis(rng):
    pivots = {}
    columns = []
    while len(columns) < 26:
        x = r = rng.getrandbits(26)
        while r and r.bit_length() in pivots:
            r ^= pivots[r.bit_length()]
        if r:
            columns.append(x)
            pivots[r.bit_length()] = r
    shift = rng.getrandbits(26)
    return lambda w: shift ^ xsum(columns[j] for j in range(26) if w >> j & 1)


def planted():
    rng = Random(231359)
    field = TagField()
    for left, right in ((-EDGE, -1), (1, EDGE)):
        for count in range(1, 5):
            affine = random_basis(rng)
            indices = rng.sample(range(left//3+1, right//3), count)
            tags = {affine(3*i+SHIFT) for i in indices}
            sums = sketch(field, tags)
            assert 0 not in tags and sums[0]
            if count < 4:
                assert set(split_roots(field, locator(field, sums[:3]))) == tags
                continue
            multiplier = rng.randrange(1, field.order+1)
            projected = field.mul(multiplier, sums[3]) >> 13
            for low in (0, 1, 8191, field.mul(multiplier, sums[3]) & 8191):
                ninth = field.mul(field.inverse(multiplier), projected << 13 | low)
                d, e, t, num = normalize(field, sums[:3]+(ninth,))
                b = field.quadratic_root(field.mul(num, field.inverse(t)))
                roots = None if b is None else split_roots(field, [e ^ field.mul(b, d), b ^ d, b, 1, 1])
                if roots is None:
                    assert ninth != sums[3]
                    continue
                first = {field.mul(sums[0], x) for x in roots}
                second = {x ^ sums[0] for x in first}
                assert sketch(field, first) == sketch(field, second) == sums[:3]+(ninth,)
                assert (tags in (first, second)) == (ninth == sums[3])
    cube = {63*(a+64*b+4096*c) for a, b, c in product((0, 1), repeat=3)}
    assert max(cube) < EDGE and all(i % 21 == 0 for i in cube)
    chosen = {0, 63, 63*64, 63*4096}
    assert xsum(chosen)
    assert sketch(field, [i+SHIFT for i in chosen]) == sketch(field, [i+SHIFT for i in cube-chosen])
    print("Signed planted controls, forced cube", 8, sorted(cube))


def energy(items):
    pairs = Counter(a ^ b for a in items for b in items)
    return sum(count**2 for count in pairs.values())


def segment(n):
    if not n:
        return 0
    part = 1 << (n.bit_length()-1)
    return part**3+6*part*(n-part)**2+segment(n-part)


def check_energy():
    for mask in range(256):
        items = [i for i in range(8) if mask >> i & 1]
        assert energy(items) <= segment(len(items))
    for n in range(33):
        assert energy(range(n)) == segment(n)
    print("Energy controls", 256, 33)


def wheels():
    tests = 0
    for p in (17, 23, 31, 41):
        for j in (19, 37):
            slots = [i for i in range(-j, j+1) if i % 3 in (0, 1)]
            n = len(slots)
            density = F(6, 7)*F(p-2, p)
            total = squares = 0
            pair_sums = Counter()
            for v in range(7*p):
                live = [i for i in slots if (i+v) % 7 and (i+v) % p not in (1, p-1)]
                total += len(live)
                squares += len(live)**2
                for depth in (1, 2, 3):
                    bins = Counter(i % (1 << depth) for i in live)
                    pair_sums[depth] += sum(x*x for x in bins.values())
            assert F(total, 7*p) == n*density
            assert F(squares, 7*p)-(n*density)**2 <= 2*n
            for depth, total_pairs in pair_sums.items():
                assert F(total_pairs, 7*p) <= n*(F(n, 1 << depth)+2)*density**2+2*n
                tests += 1
    print("Wheel and depth controls", tests)


def linear_credit(tags, depth):
    """Exhaust both fair choices when the two odd children are nonempty."""
    parity, total = len(tags) % 2, xsum(tags)
    for level in range(depth):
        first = tuple(x for x in tags if not (x >> level & 1))
        a = (parity ^ (total >> level & 1), xsum(first))
        b = (parity ^ a[0], total ^ a[1])
        assert a[0] == len(first) % 2
        if any(a) and any(b):
            if parity:
                return int((a if a[0] else b)[1] in tags)
            if a[0]:
                return F(int(a[1] in tags)+int(b[1] in tags), 2)
        if any(a):
            tags, (parity, total) = first, a
        else:
            tags, (parity, total) = tuple(x for x in tags if x >> level & 1), b
    return int(parity and total in tags)


def linear():
    tested = 0
    for size in range(1, 5):
        for tags in combinations(range(1, 17), size):
            if size == 4 and not xsum(tags):
                continue
            for depth in (2, 3, 4):
                clash = len({i % (1 << depth) for i in tags}) != size
                target = F(1, 2) if size == 4 else F(1)
                assert linear_credit(tags, depth) >= target-int(clash)
                tested += 1
    print("Linear controls", tested)


def price():
    n, q, B = 43498705, 1 << 26, 1 << 20
    G = F("2.35570087076")
    A, D, debit, Q = map(F, ("1.560503555", "2.847288660", ".003562818", ".000938885"))
    base, slope = (3*A-D)/4-debit, (D-A)/8-Q
    initial, half = 11812120, 1 << 23
    assert n*G*F(".115274") < initial
    assert F(265801708855961769+1978665, 1 << 61) < F(".115274")
    assert F(265801708855961769, 1 << 61)*F("8.676") > 1
    assert 1978665*26+3500000 < 54999925
    assert 9328**2 >= 2*n
    excess1 = 9328+F(11*n, 10*B)
    excess2 = 4*n+F(22*n*n, 10*B)
    assert excess1 < 9374 and excess2 < 4144000000
    bound = half**3+6*half*(initial-half)**2+(initial-half)**3
    assert segment(initial) <= bound
    assert (q-2+7*(6*isqrt(q)+3)) < 24*2810540
    for bits in range(12, 15):
        theta = F(2810540, (1 << bits)*(q-32)**3)
        a = 1/(2+theta*bound)
        loss = 4*theta*a*a*(initial**2*9374+(2*initial+n)*4144000000)
        floor = base+slope*a-loss-F(8, q)-F(1, 1 << bits)-F(1, 1 << 200)
        for z in range(16):
            lower = (F(3, 4)-a/8)*z-(F(1, 4)-a/8)*z*(z-1)
            assert lower <= (1 if 1 <= z <= 3 else a if z == 4 else 0)
        assert (floor > F(1, 2)) == (bits >= 13)
        print("Quadratic bits, quartet credit, excess charge and floor",
              bits+78, float(a), float(loss), float(floor))
    gamma = F(".6232")*F(".6931")/2
    scale = F("1.154")/(gamma*(74000000-40)*(1-F(1, B)))
    for d in range(10, 13):
        pairs = (n*(F(n, 1 << d)+2)*G**2+2*n*F("8.676")**2)*scale**2+F(1, 1 << 200)
        floor = base+slope/2-pairs
        capped = floor-F(d*101576554, 1 << 37)
        assert (capped > F(1, 2)) == (d >= 11)
        print("Linear calls, bits, pair debit, shared and repeated floors",
              d+1, 27+sum(26-j for j in range(1, d+1)), float(pairs), float(floor), float(capped))
    seconds = F(52*1978665, 10**6)+F(10*(1 << 25), 10**9)
    seconds += F(50, 10**9)*(2*1978665+F("2.77")*(2*EDGE+1))
    print("TF26 assumed seconds", float(seconds))


if __name__ == "__main__":
    price()
    fields()
    planted()
    check_energy()
    wheels()
    linear()
