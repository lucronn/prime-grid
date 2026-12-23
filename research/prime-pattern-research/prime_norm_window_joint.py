"""Exact signed-block rows, displacements, private witnesses and toy controls."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt, lcm
from random import Random

from prime_norm_half_jump import rank
from prime_norm_window_bilateral import POLYS, R, psi, shift_code, triangle
from prime_norm_window_blocks import inner, mixed_basis, sphere
from prime_norm_window_triangular import SMALL


def value(i, v):
    return triangle(i)+psi(v)


def even_root(target, modulus):
    """Invert T_(2x) by doubling. The derivative 4x+1 is odd."""
    x, width = 0, 2
    while True:
        x -= (triangle(2*x)-target)*pow(4*x+1, -1, width)
        x %= width
        if width == modulus:
            break
        width = min(modulus, width*width)
    assert triangle(2*x) % modulus == target % modulus
    return 2*x


def labels(base, q, b, n):
    last = q*(b*((n-1)//2)+1)
    top = base+triangle(last)//3
    return {j: top-triangle(q*(b*j+1))//3 for j in range(-(n//2), (n+1)//2)}


def tag(points, b, sign):
    result = 0
    for _, _, j in points:
        exponent = sign*(j+(b == 2))
        code = 1
        for _ in range(abs(exponent)):
            code = shift_code(code, 1 if exponent > 0 else -1, POLYS[13 if b == 2 else 16])
        result ^= code
    return result


def direct(targets):
    """Read all sites independently from the positive square root."""
    found = set()
    for j, target in targets.items():
        limit = (isqrt(9*target+1)+1)//9
        for v in range(-limit, limit+1):
            square = 8*(target-psi(v))+1
            if square < 1:
                continue
            root = isqrt(square)
            if root*root == square:
                i = (root-1)//2
                found.add((i if i % 2 == 0 else -i-1, v, j))
    return found


def charts():
    stats = Counter()
    for m in (8, 16, 32):
        for b, n in ((4, 3), (2, 4)):
            q = 3*m
            step = b*q//6
            for base in (0, 1, 7, 22):
                targets = labels(base, q, b, n)
                extent = max(targets.values())
                widths = (isqrt(2*extent)//(2*m)+2, isqrt(9*extent+1)//(9*m)+2, n//2)
                found = set()
                for v0 in range(m):
                    i0 = even_root(targets[0]-psi(v0), m)
                    coeff = (2*i0+1, 18*v0-2, step//m)
                    rhs = (targets[0]-value(i0, v0))//m
                    data = mixed_basis(coeff, m, widths)
                    before = stats["nodes"]
                    hits = 0
                    for u, t, j in sphere(data, rhs, stats):
                        if j not in targets:
                            continue
                        i, v = i0+2*m*u, v0+m*t
                        assert (value(i, v)-targets[j]) % (m*m) == 0
                        if value(i, v) == targets[j]:
                            found.add((i, v, j))
                            hits += 1
                            stats["missing carry"] += rhs % m != (targets[0]//m) % m
                    stats["multi"] += hits > 1
                    stats["rows"] += 1
                    # In the enlarged box, solve the unit coordinate by progression.
                    a, d, e = coeff
                    upper = 5*widths[0]
                    inverse = pow(a, -1, m)
                    count = 0
                    for t in range(-5*widths[1], 5*widths[1]+1):
                        for j in range(-5*widths[2], 5*widths[2]+1):
                            start = ((rhs-d*t-e*j)*inverse+upper) % m
                            count += (2*upper-start)//m+1
                    assert stats["nodes"]-before <= 4+3*count
                expected = direct(targets)
                assert found == expected
                stats["tags"] += 1
                stats["sites"] += len(found)
                stats["bad sign"] += tag(found, b, -1) != tag(expected, b, 1)
                other = labels(base, q+6, b, n)
                stats["bad spacing"] += any((x-other[0]) % m for x in other.values())
    assert min(stats[k] for k in ("multi", "bad sign", "bad spacing", "missing carry"))
    print("exact", dict(stats))


def nearest(data, rhs):
    common, _, factors, lift, basis, gram = data
    assert common == 1
    point = [x*rhs for x in lift]
    for row, (normal, length) in reversed(list(zip(basis, gram))):
        step = round(inner(point, normal)/length)
        point = [x-step*y for x, y in zip(point, row)]
    assert all(x % scale == 0 for x, scale in zip(point, factors))
    return tuple(x//scale for x, scale in zip(point, factors))


def private_rows():
    """Use planted short lifts and compare with full sphere enumeration."""
    rng = Random(254)
    stats = Counter()
    widths = (32, 16, 8)
    scale = lcm(*widths)
    for s in (13, 24, 31):
        m = 1 << s
        target0 = (-pow(9, -1, m)*2) % m
        for row in range(72):
            v = rng.randrange(m)
            i = even_root(target0-psi(v), m)
            a, b = 2*i+1, 18*v-2
            assert (9*a*a+2*b*b) % m == 1
            coeff = a, b, 1 << (s//3)
            data = mixed_basis(coeff, m, widths)
            planted = tuple(rng.randint(-w, w) for w in widths)
            rhs = inner(coeff, planted) % m
            first = data[4][0]
            if inner(first, first) <= (8*scale)**2:
                stats["short"] += 1
                continue
            assert nearest(data, rhs) == planted
            assert list(sphere(data, rhs, Counter())) == [planted]
            stats["unique"] += 1
            random_rhs = rng.randrange(m)
            possible = list(sphere(data, random_rhs, Counter()))
            assert len(possible) <= 1
            projected = nearest(data, random_rhs)
            scaled = [x*f for x, f in zip(projected, data[2])]
            assert possible == ([projected] if inner(scaled, scaled) <= 3*scale**2 else [])
            stats["empty"] += not possible
    assert all(stats[key] for key in ("short", "unique", "empty"))
    print("nearest", dict(stats))


def conics():
    stats = Counter()
    for s in range(4, 10):
        m = 1 << s
        target = -2*pow(9, -1, m)
        rows = [(2*even_root(target-psi(v), m)+1, 18*v-2) for v in range(m)]
        assert len({-(b//2)*pow(a, -1, m) % m for a, b in rows}) == m
        for u in range(-4, 5):
            for t in range(-4, 5):
                if u == t == 0:
                    continue
                scale = gcd(gcd(u, t), m)
                x, y, mod = u//scale, t//scale, m//scale
                det = 2*x*x+9*y*y
                assert gcd(det, mod) <= 2
                counts = Counter()
                for a, b in rows:
                    c = (a*x+b*y) % mod
                    z = (9*y*a-2*x*b) % mod
                    assert (z*z+18*c*c-det) % mod == 0
                    counts[c, z] += 1
                    stats["incidences"] += 1
                assert max(counts.values()) <= 64*scale
                for c, z in counts:
                    signed = c if c <= mod//2 else c-mod
                    if det == 18*signed*signed:
                        stats["tangent"] += 1
                    if c % 2 == 0:
                        assert (det-18*c*c) % 2
                stats["directions"] += 1
    assert stats["tangent"]
    print("conics", dict(stats))


def words():
    stats = Counter()
    for m in (64, 128, 256):
        for b, n in ((4, 3), (2, 4)):
            table = defaultdict(list)
            for high in range(16):
                targets = labels(4+high*m*m, 3*m, b, n)
                for i, v, j in direct(targets):
                    table[v % m].append((high, i, v, j))
            private = {v: group[0][0] for v, group in table.items() if len(group) == 1}
            base = [sum(1 << v for v, h in private.items() if h == high) for high in range(16)]
            for transcript in (0, 1):
                cols = [base[h] for h in range(16) if base[h].bit_count() % 2 == transcript]
                if not cols:
                    continue
                occupied = sum(bool(word) for word in cols)
                assert rank(cols) == occupied
                shifted = [word ^ cols[0] for word in cols]
                assert rank(shifted) >= occupied-1 and not shifted[0]
                stats["cells"] += 1
                stats["private columns"] += occupied
                stats["translated rank"] += rank(shifted)
            projected = Counter(v % (m//4) for v in private)
            assert len(projected)*4 >= len(private)
            stats["rows"] += len(private)
            stats["projected"] += len(projected)
    assert stats["rows"] > stats["projected"] > 0
    print("high words", dict(stats))


def bonferroni(primes, roots, order):
    """Exact odd-order lower fraction and total worst integer rounding loss."""
    sums = [Fraction(1)]+[Fraction(0)]*order
    errors = [1]+[0]*order
    for p in primes:
        for k in range(order, 0, -1):
            sums[k] -= sums[k-1]*roots/p
            errors[k] += errors[k-1]*roots
    return sum(sums), sum(errors)


def wheel_counts():
    split = [p for p in SMALL if pow(-2, (p-1)//2, p) == 1]
    all_rate, all_error = bonferroni(SMALL, 1, 5)
    short_rate, short_error = bonferroni(split, 2, 3)
    long_rate, long_error = bonferroni(split, 2, 5)
    t_max, h_max = 2**37, 2**39
    count_t = all_rate*t_max-all_error
    size = h_max//6
    count_h = 2*(size*short_rate-short_error-3*(size//1024+2))
    raw = Fraction(2**148, 3*(h_max**2+18*t_max**2))-1
    count_x = 4*(long_rate*raw-long_error)
    assert count_t > Fraction(t_max, 5) and count_h > Fraction(h_max, 48)
    assert count_t*count_h > 2**68 and count_x > 2**67
    print("wheel, split, rates, errors", len(SMALL), len(split),
          *(float(rate) for rate in (all_rate, short_rate, long_rate)),
          all_error, short_error, long_error)


def rotations():
    stats = Counter()
    q, base = 480, 2**36+3*2**11+1
    for b, n in ((4, 127), (2, 128)):
        top = base+12*q*(b*((n-1)//2)+1)*(q*(b*((n-1)//2)+1)+1)
        values = sorted((top-12*k*(k+1), k) for k in (q*(b*j+1) for j in range(-3, 4)))
        for index, (n1, k1) in enumerate(values):
            for n2, k2 in values[index+1:]:
                gap = n2-n1
                w = next(sign*(1 << d)*(1+k1+k2) for d in (2, 3, 4)
                         for sign in (-1, 1) if sign*(1 << d)*(1+k1+k2) % 9 == 5)
                delta = gap//(2*w)
                v1, v2 = (w-delta)//2, (w+delta)//2
                assert v1 % 18 == v2 % 18 == 16 and 2*(v2*v2-v1*v1) == gap
                sign = -1 if v2 > 0 else 1
                for h, t in ((7, 1), (11, 1), (13, 2), (23, 3), (1, 1), (5, 2)):
                    p = h*h+18*t*t
                    a = h*h-18*t*t
                    direction = 1 if a > 0 else -1
                    assert gcd(p, 6*a) == 1
                    exponent, thin = 5, 3
                    mod = 1 << exponent
                    root = next(x for x in range(mod) if (x*x+2*v1*v1-n1) % mod == 0)
                    start = root+mod*((-root*pow(mod, -1, 3)) % 3)
                    start += 3*mod*((direction*12*h*t*sign*v2-a*start)*pow(3*mod*a, -1, p) % p)
                    step = 3*mod*p
                    upper = isqrt(n1-2*v1*v1)
                    lower = isqrt(n1-(n1 >> thin)-2*v1*v1-1)+1
                    seen = set()
                    for x in range(lower+(start-lower) % step, upper+1, step):
                        y = (a*direction*x-12*h*t*sign*v2)//p
                        z = (6*h*t*sign*direction*x+a*v2)//p
                        assert x % 6 == y % 6 == 3 and z % 18 == 16 and y > 0
                        error = n1-x*x-2*v1*v1
                        assert n2-y*y-2*z*z == error and 0 <= error <= n1 >> thin
                        assert error % mod == 0
                        u, v = y-x, z-v1
                        if direction > 0:
                            assert h*sign*u+6*t*v == -6*t*w
                        else:
                            assert 3*t*sign*u-h*v == h*(v1-v2)
                            stats["negative"] += 1
                        seen.add((u, v))
                    assert len(seen) == (upper-start)//step-(lower-1-start)//step
                    stats["lines"] += 1
                    stats["points"] += len(seen)
                stats["pairs"] += 1
    print("rotations", dict(stats))


def prices():
    for shrink in (0, 1):
        bounds = {}
        for d in range(8, 21):
            exponent = 3*d-26+2*shrink
            extra = Fraction(3003, 2**exponent) if exponent >= 0 else 3003*2**-exponent
            bounds[d] = (4+extra)*2**d
        best = min(bounds, key=bounds.get)
        print("tag, excess bits, relative nodes", 16-3*shrink, best, float(bounds[best]))
    d = 72
    s = 2*R//3+d
    h = R-s+10
    special = R-1428-s
    assert 2*(h+3)-s < -180
    assert special > h+3-special+20 and s-special < 2*h-20
    # The short-vector test uses the balanced box (H,H,2^15), scale H.
    # A short rank difference is bounded by 8*2^15. Use 2^20 gaps.
    bad = 12+2*(h+3)+20
    p = R-177-s
    loss = bad+24+2*h+2-p-(R+166)
    hidden = 2*(R-s)-1424
    assert loss < -90 and hidden-129 > 110729000
    print("row bits, short-row bound bits, panel loss exponent, hidden, rank exponent",
          s, bad, loss, hidden, hidden-129)


if __name__ == "__main__":
    prices()
    wheel_counts()
    rotations()
    conics()
    charts()
    private_rows()
    words()
