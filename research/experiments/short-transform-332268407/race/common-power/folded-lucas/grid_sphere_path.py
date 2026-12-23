"""Paths between incidences of x²+6y²+z²=2^e, starting at lifted Prime Grid primes."""
from collections import Counter
from math import gcd, isqrt, prod
from random import Random
from sys import argv
from time import process_time

from flint import acb, arb, ctx, fmpz

from grid_sphere_tree import child, viewer
from grid_strip_holdout import small_primes
from mersenne_grid_selection import LAST

CUTOFF = 251
PRIMES = [p for p in small_primes(CUTOFF) if p % 8 in (1, 7)]
WHEEL = prod(PRIMES)
D = 27
K = 12_303_439
CHECK = (1 << 61)-1


def pivots():
    turns = {}
    for p in PRIMES:
        if p % 3 != 1:
            continue
        for b in range(1, isqrt(p//6)+1):
            a = isqrt(p-6*b*b)
            if a*a+6*b*b == p:
                turns[p] = a*a-6*b*b, 2*a*b
                break
        assert p in turns
    return turns


TURNS = pivots()


def incidence(d, word):
    """Low bit chooses the end. The other bits choose the unordered edge."""
    u, v, w = 1, 1, -3
    for i in range(1, (d-1)//2):
        u, v, w = child((u, v, w), 1 if word >> i & 1 else -1)
    s = 2*u if word & 1 else -2*u
    return abs(w+s), abs(v), abs(w-s)


def source(d):
    """Visible primes with their unique positive (x,y) pair on this sphere."""
    total = 1 << (d+2)
    traces = [t for t in range(1, isqrt(total)+1, 2) if t % 3 and total-t*t <= LAST]
    flags = viewer(d+2, traces)
    assert all(bool(flag) == fmpz(total-t*t).is_prime() for t, flag in zip(traces, flags))
    wanted = {t for t, flag in zip(traces, flags) if flag and total-t*t > CUTOFF}
    result = []
    for word in range(1 << ((d-1)//2)):
        a, b, t = incidence(d, word)
        assert a*a+6*b*b+t*t == total
        if t in wanted:
            result.append((t, a, b))
    assert len(result) == len(wanted) == len({row[0] for row in result})
    return sorted(result)


def lifted(d, k, t, modulus=None):
    """Return V_k,U_k for the quadratic with trace t and norm 2^d."""
    q = 1 << d
    u, following = 0, 1
    for bit in bin(k)[2:]:
        even = u*(2*following-t*u)
        odd = following*following-q*u*u
        u, following = (even, odd) if bit == '0' else (odd, t*odd-q*even)
        if modulus:
            u %= modulus
            following %= modulus
    v = 2*following-t*u
    return (v % modulus if modulus else v), u


def turn(x, y):
    """Choose a prime of exact valuation one and a rotation integral at it."""
    n = x*x+6*y*y
    for p, (a, b) in TURNS.items():
        if n % p or n % (p*p) == 0:
            continue
        if (a*y+b*x) % p:
            b = -b
        assert (a*y+b*x) % p == (a*x-6*b*y) % p == 0
        return p, a, b
    return None


def step(point, rotation):
    """Rotate the first two coordinates and cross to the next vertex."""
    x, y, z = point
    p, a, b = rotation
    return p*z, b*x+a*y, a*x-6*b*y


def advance(point, rotation):
    p = rotation[0]
    result = step(point, rotation)
    assert all(c % p == 0 for c in result)
    return tuple(c//p for c in result)


def walk(point):
    """Literal integer version. Check each rotation against its inverse."""
    path = []
    while (rotation := turn(*point[:2])):
        x, y, z = point
        point = advance(point, rotation)
        moved = point[2], point[1], z
        reverse = turn(*moved[:2])
        assert reverse == (rotation[0], rotation[1], -rotation[2])
        assert advance(moved, reverse) == (z, y, x)
        if abs(point[2]) == abs(x):
            return moved, path, True
        path.append(rotation)
    return point, path, False


def ready(point):
    x, y, _ = point
    return gcd(x*x+6*y*y, WHEEL) == 1


def direct(d, k, seed):
    t, a, b = seed
    v, u = lifted(d, k, t)
    assert v*v+(a*a+6*b*b)*u*u == 1 << (d*k+2)
    assert not turn(a*u, b*u)
    return v, b*u, a*u


def reduced(seeds):
    """Use every eligible viewer source, then check the frozen selection by FLINT."""
    rng = Random(332192841)
    stats = Counter()
    for k in (3, 5, 7, 9, 11, 13):
        counts = Counter()
        picked = set()
        for d, group in seeds.items():
            end = d*k
            for seed in group:
                start = direct(d, k, seed)
                point, path, fixed = walk(start)
                counts['sources'] += 1
                counts['steps'] += len(path)
                counts['fixed'] += fixed
                n = (1 << (end+2))-point[2]**2
                assert n == point[0]**2+6*point[1]**2
                if ready(point):
                    assert not fixed
                    if n in picked:
                        counts['duplicates'] += 1
                    else:
                        picked.add(n)
                        counts['walk'] += 1
                        counts['walk primes'] += bool(fmpz(n).is_prime())
                        if not path:
                            counts['direct'] += 1
                            counts['direct primes'] += bool(fmpz(n).is_prime())
                # Uniform incidence controls with the identical final screen.
                for _ in range(2):
                    control = incidence(end, rng.getrandbits((end-1)//2))
                    x, y, z = control
                    assert x*x+6*y*y+z*z == 1 << (end+2)
                    if ready(control):
                        counts['control'] += 1
                        counts['control primes'] += bool(fmpz(x*x+6*y*y).is_prime())
        stats.update(counts)
        print(k, dict(counts))
    assert (stats['sources'], stats['duplicates'], stats['steps']) == (13500, 0, 18506)
    assert (stats['walk'], stats['walk primes']) == (11010, 1015)
    assert (stats['control'], stats['control primes']) == (9129, 817)
    print("All", dict(stats))


def residue_point(d, k, seed, path):
    """A single lift at precision P times all denominators consumed so far."""
    t, a, b = seed
    denominator = prod(move[0] for move in path)
    base = WHEEL**2*CHECK
    v, u = lifted(d, k, t, denominator*base)
    point = v, b*u, a*u
    for rotation in path:
        point = advance(point, rotation)
    return tuple(c % base for c in point)


def compact_walk(d, k, seed):
    path = []
    while True:
        point = residue_point(d, k, seed, path)
        rotation = turn(*point[:2])
        if not rotation:
            return point, path
        # Distinct residues certify that this incidence is not fixed after signs.
        before = point[0]
        after = advance(point, rotation)[2]
        assert (before*before-after*after) % CHECK
        path.append(rotation)


def verify_walk(d, k, seed, path, point):
    """Use independent binary powering of t+sqrt(-P) and exact linear forms."""
    t, a, b = seed
    p = a*a+6*b*b
    denominator = prod(move[0] for move in path)
    base = WHEEL**2*CHECK
    modulus = denominator*base
    v, u = 1, 0
    for bit in bin(k)[2:]:
        v, u = (v*v-p*u*u) % modulus, (2*u*v) % modulus
        if bit == '1':
            v, u = (t*v-p*u) % modulus, (v+t*u) % modulus
    scale = pow(2, 1-k, modulus)
    v, u = v*scale % modulus, u*scale % modulus
    assert (v*v+p*u*u-pow(2, d*k+2, modulus)) % modulus == 0
    x, y, z = v, b*u, a*u
    divisor = 1
    for prime, c, s in path:
        n = (x*x+6*y*y)//(divisor*divisor)
        assert prime == next(q for q in PRIMES if n % q == 0 and n % (q*q))
        assert c*c+6*s*s == prime*prime
        x, y, z = prime*z, s*x+c*y, c*x-6*s*y
        divisor *= prime
        assert x % divisor == y % divisor == z % divisor == 0
    assert tuple(w//denominator % base for w in (x, y, z)) == point
    n = pow(2, d*k+2, base)-point[2]**2
    assert all(n % q or n % (q*q) == 0 for q in PRIMES)
    assert ready(point) == (gcd(n, WHEEL) == 1)


def scaled_size(d, k, seed, path):
    """Enclose N / 2^(dk+2) with ball arithmetic."""
    t, a, b = seed
    root = arb(a*a+6*b*b).sqrt()
    w = (acb(t, root)/arb(1 << (d+2)).sqrt())**k
    u = w.imag/root
    x, y, z = w.real, b*u, a*u
    for p, c, s in path:
        x, y, z = z, (s*x+c*y)/p, (c*x-6*s*y)/p
    assert (x*x+6*y*y+z*z).contains(1)
    return 1-z*z


def prize(group):
    stats = Counter()
    lengths = Counter()
    keys = set()
    precision = Counter()
    minimum = 1.0
    longest = (0, None)
    e = D*K+2
    assert e == 332_192_855 and arb(2)**(e-32) > arb(10)**100_000_000
    for seed in group:
        point, path = compact_walk(D, K, seed)
        verify_walk(D, K, seed, path, point)
        lengths[len(path)] += 1
        n = (pow(2, e, CHECK)-point[2]**2) % CHECK
        assert n not in keys
        keys.add(n)
        ratio = scaled_size(D, K, seed, path)
        assert ratio > arb(2)**-32
        minimum = min(minimum, float(ratio))
        if ready(point):
            precision[trace_precision(seed, path)] += 1
        stats['positions'] += 1
        stats['rotations'] += len(path)
        stats['ready'] += ready(point)
        stats['direct'] += ready(point) and not path
        stats['max denominator bits'] = max(stats['max denominator bits'],
                                           prod(move[0] for move in path).bit_length())
        if ready(point) and len(path) > longest[0]:
            longest = len(path), (seed, path, n)
    print("Target exponent, distinct, min ratio, histogram", e, len(keys), minimum, sorted(lengths.items()))
    print("Target walk", dict(stats))
    print("Valuation of N+1 on survivors", sorted(precision.items()))
    print("Longest surviving path", longest)
    assert len(keys) == 1447 and stats['rotations'] == 2253
    assert stats['ready'] == 1194 and stats['direct'] == 343
    assert max(precision) == 11 and max(lengths) == 14


def pairing_check():
    """The path matching preserves uniform measure on all open incidences."""
    totals = Counter()
    for d in range(3, 28, 2):
        points = set(incidence(d, i) for i in range(1 << ((d-1)//2)))
        assert len(points) == 1 << ((d-1)//2)
        mates = {}
        for point in points:
            x, y, z = point
            rotation = turn(x, y)
            if rotation and abs(advance(point, rotation)[2]) != x:
                continue
            end, path, fixed = walk((z, y, x))
            mate = tuple(map(abs, end))
            assert mate in points and mate != point
            mates[point] = mate
            totals["fixed"] += fixed
            totals["turns"] += len(path)
        assert all(mates[m] == p for p, m in mates.items())
        totals["incidences"] += len(points)
        totals["open"] += len(mates)
    print("Small graph checks", dict(totals))


def controls(seeds):
    """Replay matched paths using exact coordinates at two extension lengths."""
    checked = 0
    for d, group in seeds.items():
        for k in (3, 7):
            for seed in group:
                result, steps, fixed = walk(direct(d, k, seed))
                point, path = compact_walk(d, k, seed)
                assert not fixed and path == steps
                assert tuple(c % (WHEEL**2*CHECK) for c in result) == point
                checked += 1
    print("Integer paths matching compressed paths", checked)


def trace_precision(seed, path):
    modulus = 1 << 32
    t, a, b = seed
    v, u = lifted(D, K, t, modulus)
    x, y, z = v, b*u, a*u
    for move in path:
        inv = pow(move[0], -1, modulus)
        x, y, z = (value*inv % modulus for value in step((x, y, z), move))
    bits = (1-z*z) % modulus
    assert bits != 0
    return (bits & -bits).bit_length()-1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    ctx.prec = 160
    start = process_time()
    groups = {d: source(d) for d in (25, 27)}
    pairing_check()
    controls(groups)
    prize(groups[D])
    if "--scaled" in argv:
        reduced(groups)
    print("CPU seconds excluding Node", round(process_time()-start, 4))
