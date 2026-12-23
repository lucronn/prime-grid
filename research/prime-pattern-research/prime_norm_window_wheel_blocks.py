"""Read enlarged-wheel blocks by a mixed modulus and a lifted equality."""

from collections import Counter, defaultdict
from math import gcd, isqrt


A, E, W, D, T = 8, 35, 385, 140, 1400
K = A*W
RANKS = 4


def energy(x, z):
    return 2*x*x+x+9*z*z-2*z


def dot(u, v):
    return u[0]*v[0]+u[1]*v[1]


def det(u, v):
    return u[0]*v[1]-u[1]*v[0]


def add(u, c, v):
    return u[0]+c*v[0], u[1]+c*v[1]


def nearest(a, b):
    return (2*a+b)//(2*b)


def reduce_pair(u, v):
    while True:
        if dot(v, v) < dot(u, u):
            u, v = v, u
        cross = dot(u, v)
        if 2*abs(cross) <= dot(u, u):
            break
        v = add(v, -nearest(cross, dot(u, u)), u)
    if det(u, v) < 0:
        v = (-v[0], -v[1])
    assert det(u, v) == D
    return u, v


def lattice(x, z, stats):
    left, right = 4*x+1, 18*z-2
    slope = next(s for s in range(D) if gcd(left+s*right, D) == 1)
    inv = pow(left+slope*right, -1, D)
    second = -inv*right % D
    u, v = reduce_pair((D, slope*D), (second, slope*second+1))
    for vector in (u, v):
        assert (left*vector[0]+right*vector[1]) % D == 0
    stats["nonunit horizontal"] += slope != 0
    stats["coarse cells"] += 1
    return u, v, slope, inv


def center(x, z, t, u, v, slope, inv):
    a = ((t-energy(x, z))//D)*inv % D
    point = (x+D*a, z+D*slope*a)
    first = nearest(det(point, v), D*D)
    last = nearest(det(u, point), D*D)
    point = add(add(point, -D*first, u), -D*last, v)
    assert (energy(*point)-t) % (D*D) == 0
    assert max(abs(det(point, v)), abs(det(u, point)))*2 <= D*D
    return point


def linear(origin, direction):
    x, z = origin
    value = (4*x+1)*direction[0]+(18*z-2)*direction[1]
    assert value % D == 0
    return value//D


def quad(u):
    return 2*u[0]**2+9*u[1]**2


def roots(a, b, c):
    discriminant = b*b-4*a*c
    if discriminant < 0:
        return []
    root = isqrt(discriminant)
    if root*root != discriminant:
        return []
    return [n//(2*a) for n in {-b+root, -b-root} if n % (2*a) == 0]


def read_cell(origin, u, v, targets, stats):
    h, j = (isqrt(9*T*T//(D*D*dot(direction, direction))) for direction in (u, v))
    assert h*j*D**3 <= 9*T*T
    left, right = linear(origin, u), linear(origin, v)
    cross = 4*u[0]*v[0]+18*u[1]*v[1]
    base = energy(*origin)
    checks = defaultdict(list)
    if j == 0:
        stats["thin cells"] += 1
        for t in targets:
            for a in roots(quad(u), left, (base-t)//(D*D)):
                if abs(a) <= h:
                    checks[t].append((a, 0))
    else:
        stats["thick cells"] += 1
        pairs = defaultdict(list)
        for a in range(-h, h+1):
            for b in range(-j, j+1):
                pairs[left*a+right*b].append((a, b))
        corner = add(add(origin, D, u), D, v)
        wrong = base+D*D*(left+right+quad(u)+quad(v))
        assert energy(*corner) == wrong+D*D*cross
        stats["missing cross"] += wrong != energy(*corner)
        for aa in range(h*h+1):
            for ab in range(-h*j, h*j+1):
                part = quad(u)*aa+cross*ab
                for bb in range(j*j+1):
                    rest = part+quad(v)*bb
                    for t in targets:
                        for a, b in pairs.get((t-base)//(D*D)-rest, ()):
                            stats["relaxed"] += 1
                            if (aa, ab, bb) == (a*a, a*b, b*b):
                                checks[t].append((a, b))
                            else:
                                stats["spurious"] += 1
    for t, pairs in checks.items():
        for a, b in pairs:
            x, z = add(add(origin, D*a, u), D*b, v)
            assert energy(x, z) == t
            if -T//2 <= min(x, z) and max(x, z) < T//2:
                yield t, (x, z)


def direct(t):
    result = set()
    for z in range(-T//2, T//2):
        disk = 1+8*(t-energy(0, z))
        if disk < 0:
            continue
        w = isqrt(disk)
        if w*w == disk:
            x = ((w if w % 4 == 1 else -w)-1)//4
            result.add((x, z))
    return result


def replay(stats):
    bases = []
    for low in range(D*D//A):
        t = 5+A*low
        if all(gcd(72*(t+q*D*D)+17, W) == 1 for q in range(3)):
            bases.append(t)
            if len(bases) == 2:
                break
    assert len(bases) == 2
    for base in bases:
        hits = defaultdict(set)
        for x in range(D):
            for z in range(D):
                if (energy(x, z)-base) % D:
                    continue
                u, v, slope, inv = lattice(x, z, stats)
                for i in range(RANKS):
                    start = base+i*K
                    origin = center(x, z, start, u, v, slope, inv)
                    targets = [start+q*D*D for q in range(3)]
                    for t, pair in read_cell(origin, u, v, targets, stats):
                        assert pair not in hits[t]
                        hits[t].add(pair)
        for q in range(3):
            start = base+q*D*D
            expected = []
            recovered = []
            for i in range(RANKS):
                t = start+i*K
                assert t < T*T//32
                exact = direct(t)
                assert exact == hits[t]
                assert all((energy(x % 11, z % 11)-t) % 11 == 0 for x, z in hits[t])
                stats["sites"] += len(exact)
                stats["rank sets"] += 1
                stats["wrong step"] += exact != direct(start+i*A*E)
                expected.append(len(exact) % 2)
                recovered.append(len(hits[t]) % 2)
            for mask in range(1 << RANKS):
                ranks = [i for i in range(RANKS) if mask >> i & 1]
                assert sum(expected[i] for i in ranks) % 2 == sum(recovered[i] for i in ranks) % 2
                stats["mask bits"] += 1
    for key in ("thin cells", "thick cells", "nonunit horizontal", "missing cross",
                "spurious", "wrong step", "sites"):
        assert stats[key], key


def physical():
    r = 166_096_404
    a = 110_730_963
    h = (a+1)//2
    cutoff = 99_657_860
    assert cutoff-h < 48_000_000 and 2*h >= a
    assert 3**5*9**4 < 1 << 21
    exponent = 21+23+6*r-10*cutoff+4
    slots = 32*262144+131072+2*65536
    assert slots == 8_650_752 and 12*slots < 1 << 27
    calls = cutoff+25+27
    assert 2*r-22 == 221_461_823+a
    assert exponent <= -128 and calls < 100_000_000
    print("conditional relaxed ratio exponent, block-rank exponent", exponent, calls)


if __name__ == "__main__":
    stats = Counter()
    replay(stats)
    physical()
    print(dict(stats))
