"""Exact signed panel keys, reduced lifts and local rectangle checks."""

from cmath import exp
from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt, log, pi, sqrt


def f(x):
    return 2*x*x+x


def g(z):
    return 9*z*z-2*z


def tau(n):
    return sum(1+(i*i != n) for i in range(1, isqrt(n)+1) if n % i == 0)


def ordered_collisions(rows, modulus):
    sizes = Counter(value % modulus for value in rows.values())
    return sum(n*(n-1) for n in sizes.values())


def integer_panels():
    stats = Counter()
    for t, a, p, w, n in ((512, 2, 5, 7, 8), (1024, 4, 5, 15, 8),
                           (2048, 8, 7, 21, 8), (2048, 4, 35, 17, 4)):
        h = a*p
        step = h*w
        xs = {x: f(x) for x in range(-t//2, t//2) if f(x) < t*t//32}
        zs = {z: g(z) for z in range(-t//2, t//2) if g(z) < t*t//32}
        collisions = ordered_collisions(xs, step)+ordered_collisions(zs, step)
        assert collisions*step <= 52*t*t*tau(step)
        stats["ordered collisions"] += collisions
        vertical = defaultdict(list)
        for z, value in zs.items():
            vertical[value % step].append(z)
        for off in (0, 1, 3, 9):
            base = t*t//72+off*h
            assert base+(n-1)*step < t*t//32
            expected = set()
            for i, z in product(range(n), zs):
                value = base+i*step-zs[z]
                if value < 0:
                    continue
                root = isqrt(8*value+1)
                for u in (root, -root):
                    if u*u == 8*value+1 and u % 4 == 1:
                        expected.add((i, (u-1)//4, z))
            found = set()
            for x, value in xs.items():
                for z in vertical[(base-value) % step]:
                    level = value+zs[z]
                    i, rem = divmod(level-base, step)
                    assert not rem
                    if not 0 <= i < n:
                        stats["missing annulus"] += 1
                        continue
                    found.add((i, x, z))
                    u, x0 = divmod(x, h)
                    v, z0 = divmod(z, h)
                    low = f(x0)+g(z0)
                    linear = (4*x0+1)*u+(18*z0-2)*v
                    assert level == low+h*linear+h*h*(2*u*u+9*v*v)
                    stats["lost mixed"] += 4*x0*u+18*z0*v != 0
                    stats["first"] += i == 0
                    stats["last"] += i == n-1
                    stats["negative"] += x < 0 or z < 0
            assert expected == found
            for mask in range(n):
                assert sum(i & mask == mask for i, _, _ in found) % 2 == sum(
                    i & mask == mask for i, _, _ in expected) % 2
            stats["panels"] += 1
            stats["sites"] += len(found)
    assert all(stats.values())
    print("signed checks", dict(stats))


def partial():
    stats = Counter()
    # Ample integer strips, with high bits taken on the divided energy.
    for h in (320, 448, 640):
        p = 5 if h % 5 == 0 else 7
        t = 8*h
        for k in (0, 1, 2):
            modulus = h << k
            for high in (-1, 0, 1):
                left = defaultdict(set)
                right = defaultdict(set)
                for x in range(high*h, (high+1)*h):
                    key = (x % p, f(x) % modulus)
                    left[key].add(x)
                for z in range(0, h//2, 4):
                    key = (z % p, g(z) % modulus)
                    right[key].add(z)
                assert all(len(v) == 1 for v in (*left.values(), *right.values()))
                stats["injective keys"] += len(left)+len(right)
            other = Counter((z % p, g(z) % modulus) for z in range(h//2))
            stats["unrestricted duplicates"] += sum(n-1 for n in other.values())
            size = 1 << (h.bit_length()-1)
            for side, residual in product((1, -1), range(0, 48, 3)):
                target = (t*t//72//h//size+1)*size*h+residual
                if side == -1:
                    target += (size-1)*h
                center = (isqrt(1+8*target)-1)//4
                for x, z in product(range(center-32, center+33), range(0, h//4, 4)):
                    gap = f(x)+g(z)-target
                    if gap*side <= 0 or abs(gap) >= h*size//2:
                        continue
                    if gap % modulus == 0:
                        assert (target+gap)//(h*size) == target//(h*size)
                        stats["upper" if side == 1 else "lower"] += 1
                    stats["dropped low bit"] += gap % modulus == modulus//2
    assert all(stats[name] > 0 for name in ("upper", "lower", "dropped low bit",
                                           "unrestricted duplicates", "injective keys"))
    print("partial checks", dict(stats))


def incidence():
    tested = same_horizontal = 0
    for a, p in ((16, 5), (64, 5), (256, 7)):
        h = a*p
        inverse = {f(i) % a: i for i in range(a)}
        base = [(inverse[(11-g(z)) % a]+a*i, z) for z in range(h) for i in range(p)]
        for dx, dz in product(range(-2, 3), repeat=2):
            if not dx and not dz:
                continue
            line = Counter(4*dx*x+18*dz*z for x, z in base)
            assert max(line.values()) <= 16*p*sqrt(a)
            for x, z in base[:11]:
                change = f(x+h*dx)-f(x)+g(z+h*dz)-g(z)
                assert change//h == (4*dx*x+18*dz*z+dx-2*dz+h*(2*dx*dx+9*dz*dz))
            same_horizontal += dx == 0
            tested += 1
    assert same_horizontal
    print("difference lines, zero horizontal", tested, same_horizontal)


def local_sums():
    checks = stationary = 0
    for p in (5, 7, 11, 13, 17):
        waves = [exp(2j*pi*j/p) for j in range(p)]
        conics = defaultdict(list)
        for x, y in product(range(p), repeat=2):
            conics[(f(x)+g(4*y)) % p].append((x, y))
        for label, pairs in conics.items():
            if (72*label+17) % p == 0:
                continue
            assert abs(len(pairs)-p) == 1
            for a, b in product(range(p), repeat=2):
                if a or b:
                    total = sum(waves[(a*x+b*y) % p] for x, y in pairs)
                    assert abs(total) <= 2*sqrt(p)+1e-8
                    checks += 1
    for depth in (4, 5, 6, 11, 12, 14):
        power = 1 << depth
        inverse = {f(x) % power: x for x in range(power)}
        xs = [inverse[(7-g(4*y)) % power] for y in range(power)]
        roots = [exp(2j*pi*j/power) for j in range(power)]
        low = 1 << (depth//2)
        high = power//low
        probes = range(power) if depth <= 6 else (0, 1, 2, 3, 8, 24, 56, 120, 248, 504)
        for a, b in product(probes, repeat=2):
            if not (a | b) & 1:
                continue
            active = [y for y in range(high)
                      if (b*(4*xs[y]+1)-a*(288*y-8)) % low == 0]
            assert len(active) <= 32*high//low
            full = sum(roots[(a*x+b*y) % power] for y, x in enumerate(xs))
            short = low*sum(roots[(a*xs[y]+b*y) % power] for y in active)
            assert abs(short-full) < 1e-7
            assert abs(full) <= 64*sqrt(power)+1e-7
            stationary += 1
    print("odd sums, dyadic grouped sums", checks, stationary)


def rectangles():
    n = 80
    roots = [exp(2j*pi*j/n) for j in range(n)]
    pairs = [(x, y) for x, y in product(range(n), repeat=2)
             if (f(x)+g(4*y)-7) % n == 0]
    assert (72*7+17) % 5 and len(pairs) == 96
    spectrum = {(a, b): sum(roots[(a*x+b*y) % n] for x, y in pairs)
                for a, b in product(range(n), repeat=2)}
    tests = 0
    for start, length in ((-7, 31), (1, 76), (11, 53), (13, 3)):
        xs = {i % n for i in range(start, start+length)}
        ys = {i % n for i in range(0, 61)}
        ax = [sum(roots[-a*x % n] for x in xs)/n for a in range(n)]
        ay = [sum(roots[-b*y % n] for y in ys)/n for b in range(n)]
        count = sum(x in xs and y in ys for x, y in pairs)
        value = sum(ax[a]*ay[b]*v for (a, b), v in spectrum.items())
        assert abs(value-count) < 1e-7
        weighted = sum(abs(ax[a]*ay[b])*sqrt(gcd(n, a, b))
                       for a, b in spectrum if a or b)
        bound = 3*(1+log(n))**2*sum(1/sqrt(d) for d in range(1, n+1) if n % d == 0)
        assert weighted < bound
        tests += 1
    print("completed rectangles", tests)


def physical():
    r, a, primes = 166096404, 110730963, 2063687
    h_low, h_high = a+48402916, a+48402918
    assert r-a-48402916 == 6962525
    divisor_bits = 27+primes+28*2**16+(r+129+15)//16
    collided = 6+2*r+divisor_bits-(h_low+r+67)
    assert collided < 22000000
    assert collided+23+2-a//2-240 < -33000000
    same_pair = 4*6962527+46+4+h_high-a//2-r-240
    assert same_pair < -34000000
    assert 2**27 > a+1 and r+130 < 2**28
    assert 1+h_high+47000000 < 2**28
    assert 2+2*sqrt(2**25)/.69 < 16800
    lower = 2*h_low-r-15
    error2 = h_high+2*(primes+16800+64)
    assert 2*lower-error2-3*47000000 > 46000
    pairs = lower-3*47000000//2-2
    keys = pairs-2*primes-3
    fixed = pairs-48402919
    assert pairs > 81000000 and keys > 77000000 and fixed > 33000000
    print("log2 bounds, collisions, same-pair probability, pairs, keys, fixed",
          collided, same_pair, pairs, keys, fixed)


if __name__ == "__main__":
    physical()
    integer_panels()
    partial()
    incidence()
    local_sums()
    rectangles()
