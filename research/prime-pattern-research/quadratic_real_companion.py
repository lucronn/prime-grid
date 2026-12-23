"""Orbit and singleton checks in the three quadratic extensions over Q(sqrt(2))."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from flint import fmpz

from probe import LO
from quadratic_gaussian import norm_pairs, oriented
from quadratic_one_direction import members
from structure import primes_through


def add(x, y):
    return x[0]+y[0], x[1]+y[1]


def neg(x):
    return -x[0], -x[1]


def conj(x):
    return x[0], -x[1]


def mul(x, y):
    a, b = x
    c, d = y
    return a*c+2*b*d, a*d+b*c


def positive(x):
    a, b = x
    if b <= 0:
        return a > 0 and a*a > 2*b*b
    return a >= 0 or 2*b*b > a*a


def times(x, y):
    u, v = x
    w, z = y
    return add(mul(u, w), mul((2, 1), mul(v, z))), add(mul(u, z), mul(v, w))


def inverse_sign(x):
    return x[0], neg(x[1])


def orient(x):
    u, v = x
    return x if positive(u) else (neg(u), neg(v))


def unit_grid():
    unit = ((1, 0), (0, 0))
    eta = ((1, -2), (2, -2))
    nu = ((1, 2), (2, 0))
    powers = []
    for t in (eta, nu):
        assert times(t, inverse_sign(t)) == unit
        powers.append({-2: inverse_sign(times(t, t)), -1: inverse_sign(t),
                       0: unit, 1: t, 2: times(t, t)})
    return {(i, j): times(powers[0][i], powers[1][j])
            for i, j in product(range(-2, 3), repeat=2)}


def same_ideal(x, y, label):
    # x/y = x*tau(y)*conjugate(label) / norm(label).
    a, d = label
    n = a*a-2*d*d
    return all(t % n == 0 for z in times(x, inverse_sign(y)) for t in mul(z, conj(label)))


def region(point, label):
    """Return membership in the big, full-ideal and paired-ideal domains."""
    u, v = point
    w, z = conj(u), conj(v)
    data = []
    for r, s, alpha in ((u, v, label), (w, z, conj(label))):
        square = mul(r, r)
        if not positive(add(mul((4, 2), alpha), neg(square))):
            return False, False, False
        inside = positive(add(mul((4, -2), alpha), neg(square)))
        data.append((inside, positive(mul(r, s))))
    (inside1, right1), (inside2, right2) = data
    below2 = inside2 or not right2
    full = (not inside1 and not right1) or (inside1 and below2)
    sq = mul(u, u)
    first = positive(add(mul((0, 1), label), neg(sq)))
    second = positive(add(mul((1, 1), label), neg(sq)))
    half = right1 and second and (first or below2)
    return True, full, half


def cones(point):
    u, v = point
    if not positive(u) or not positive(v):
        return False
    w, z = conj(u), conj(v)
    if not positive(w):
        w, z = neg(w), neg(z)
    inner = positive(add(u, neg(mul((2, 1), v))))
    upper = mul((1, 1), w)
    twice = add(z, z)
    return (positive(add(mul((-1, 1), u), neg(v))) and
            positive(add(upper, twice)) and
            positive(add(upper if inner else w, neg(twice))))


def odd_range(limit):
    r = isqrt(limit)
    return range(-r+(r+1) % 2, r+1, 2)


def real_points(limit, special=None):
    groups = defaultdict(set)
    probes = 0
    for b in odd_range(7*limit//2):
        for i in odd_range(3*limit):
            for j in odd_range(3*limit-i*i):
                base = 2*(b*b-i*i-j*j)
                lo = max(1, (special[0] if special else 1)-base)
                hi = min(limit-base, 7*limit-2*b*b)
                if lo > hi:
                    continue
                first = isqrt(lo-1)+1
                for a in range(first+(first+1) % 2, isqrt(hi)+1, 2):
                    probes += 1
                    height = a*a+base
                    d = 2*a*b-i*i-2*i*j+j*j
                    if d <= 0 or d % 8 or 2*d*d >= height*height or gcd(height, d) > 1:
                        continue
                    label = (height, d)
                    if special and label != special:
                        continue
                    point = orient(((a, b), (i-j, j)))
                    assert times(point, inverse_sign(point)) == (label, (0, 0))
                    if region(point, label)[0]:
                        groups[label].add(point)
    print("Height, positive-a trials, box after sign, represented labels",
          limit, probes, sum(map(len, groups.values())), len(groups))
    return groups


def compare_orbits(groups):
    units = unit_grid()
    half_counts = {}
    stats = Counter()
    for label, records in groups.items():
        full = set()
        halves = set()
        for x in records:
            orbit = {y for y in records if same_ideal(x, y, label)}
            by_unit = set()
            for indices, unit in units.items():
                y = orient(times(unit, x))
                if region(y, label)[0]:
                    assert sum(i*i for i in indices) <= 1
                    by_unit.add(y)
                stats["translations"] += 1
            assert orbit == by_unit and len(orbit) <= 2
            assert sum(region(y, label)[1] for y in orbit) == 1
            pair = orbit | {inverse_sign(y) for y in orbit}
            assert pair <= records and len(pair) == 2*len(orbit)
            assert sum(region(y, label)[2] for y in pair) == 1
            stats["size "+str(len(orbit))] += 1
            if region(x, label)[1]:
                full.add(x)
            if region(x, label)[2]:
                halves.add(x)
            assert cones(x) == region(x, label)[2]
        assert len(full) == 2*len(halves)
        half_counts[label] = len(halves)
    print("Box checks", dict(stats), "paired records", sum(half_counts.values()))
    return half_counts


def ideal_counts(n):
    factors = [(int(p), e) for p, e in fmpz(n).factor()]
    counts = []
    for extra in (9, 7, 15):
        value = prod(e+1 if p % 16 in (1, extra) else int(e % 2 == 0)
                     for p, e in factors)
        assert value % 2 == 0
        counts.append(value//2)
    return counts


def joint(limit=255):
    alias = (1439, 816)
    real = compare_orbits(real_points(limit))
    real.update(compare_orbits(real_points(alias[0], alias)))
    alternate = Counter((a, abs(d)) for a, d, _ in members(alias[0]) if a <= limit or
                        (a, abs(d)) == alias)
    pairs = norm_pairs(alias[0])
    stats = Counter()
    first = None
    for a in [*range(7, limit+1, 8), alias[0]]:
        old = oriented(a, pairs, Counter())
        for d in range(8, isqrt((a*a-1)//2)+1, 8):
            label = (a, d)
            if gcd(a, d) != 1 or (a > limit and label != alias):
                continue
            n = a*a-2*d*d
            values = [len(old[d]), alternate[label], real.get(label, 0)]
            assert values == ideal_counts(n)
            prime = bool(fmpz(n).is_prime())
            assert (values == [1, 1, 1]) == prime
            if label == alias:
                print("Alias", label, n, values)
                assert n == 769*31**2 and values == [1, 1, 3]
                continue
            stats["labels"] += 1
            stats["primes"] += prime
            for j in (1, 2, 3):
                stats[f"false after {j}"] += values[:j] == [1]*j and not prime
            if values[:2] == [1, 1] and not prime and first is None:
                first = (a, d, n, values)
    print("Joint", dict(stats), "first shared composite", first)


def convolution():
    checked = 0
    for x, y in product((-1, 1), repeat=2):
        def count(sign, n):
            return sum(sign**j for j in range(n+1)) if n >= 0 else 0
        for e in range(13):
            value = 0
            for j in range(e//2+1):
                for k, weight in enumerate((1, -x-y, x*y)):
                    h = e-2*j-k
                    value += (x*y)**j*weight*count(x, h)*count(y, h)
            assert value == count(x*y, e)
            checked += 1
    print("Euler coefficient checks", checked)


def pell_lines():
    n = 83_048_208
    for sign in (1, -1):
        for p in primes_through(1000):
            if p % 8 not in (1, 7):
                continue
            k = pow(2, n, p)
            if pow(k*k+(k+sign)**2, (p-1)//2, p) == p-1:
                print("Line sign, first split obstruction", sign, p)
                break
        else:
            raise AssertionError("no obstruction in the pilot range")
    visits = 0
    for e in range(8, 16):
        k = 2**e
        a, j = 2*k+1, k+1
        h = e-5
        step = 2**h
        hits = []
        for b in range(-k//4, -k//8):
            d = 2*k*b-b*b+j*j
            height = 2*k*k-1
            point = ((a, b), (b-j, j))
            assert times(point, inverse_sign(point)) == ((height, d), (0, 0))
            assert d > 0 and cones(point) and region(point, (height, d))[2]
            assert (d-(1-b*b)) % (4*step) == 0
            if b % step == 1+step//2:
                assert d % (2*step) == step
                hits.append(d)
            visits += 1
        assert hits == sorted(set(hits)) and len(hits) == 4
    print("Dyadic line points", visits)


def rotations():
    checks = 0
    for t in range(1, 66):
        for r in range(-t, t+1):
            for s in range(-t, t+1):
                if r*r+s*s != t*t or gcd(r, s) != 1:
                    continue
                lead = r*r-2*r*s-s*s
                mixed = r*r+2*r*s-s*s
                assert t % 2 and lead % 2 and mixed % 2
                for a, v in ((7, 3), (9, 5), (2, 2), (3, 1)):
                    linear = a*t*t-mixed*v
                    disc = linear**2+(lead*v)**2
                    for h in range(1, 9):
                        mod = 2**h
                        roots = 0
                        for b in range(mod):
                            i, j = r*b+s*v, -s*b+r*v
                            assert i*i+j*j == t*t*(b*b+v*v)
                            label = 2*a*b*t*t-i*i-2*i*j+j*j
                            assert lead*label == disc-(lead*b-linear)**2
                            roots += label % mod == 0
                            checks += 1
                        assert roots <= 2**(h//2+1)
                        if a*v % 2:
                            assert disc % 2 and roots <= 4
    print("Rotation checks", checks)


def hyperbola():
    tests = 0
    for p in (2, 3, 5, 7, 11, 13):
        for c in range(-100, 101):
            if p == 2 and c % 4 != 1:
                continue
            q = 1
            mass = 0
            for e in range(1, 9):
                if q*p > 2048:
                    break
                q *= p
                roots = sum((b*b+c) % q == 0 for b in range(q))
                mass = p*mass+roots
                assert mass*(p-1) <= 2*q
                tests += 1
    n = 166_096_417
    proper = sum(n//p for p in (67, 751, 3301))
    assert 4*n*2**50 > 3**50
    penalty = 2**50/(4*n*LO)
    assert n+proper+penalty < 50*3_426_000
    assert 83_048_210*7 < 10*(2**26-1)
    one = 83_048_210+59+24-86_502_886
    all_pell = one+3+3_426_000
    assert all_pell < -28_500
    print("Root sums, divisor bits, log probability per a and all Pell",
          tests, float((n+proper+penalty)/50), one, all_pell)


if __name__ == "__main__":
    start = process_time()
    joint()
    convolution()
    pell_lines()
    rotations()
    hyperbola()
    print("CPU", process_time()-start)
