"""Compare the zero-carry basis, centered products and unary sums on near squares."""

from collections import Counter, defaultdict
from math import gcd, isqrt

from quadratic_line_radius_strip_singular_grid_quartet_check import is_prime
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonpair import generator, nearest, solve
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonturn import conic_points, multiply, norm, ordinary


def eisenstein(n):
    for y in range(1, isqrt(n//3)+1):
        x = isqrt(n-3*y*y)
        if x and x*x+3*y*y == n:
            yield (x if x % 3 == 2 else -x), y


def inverse(length, x, y):
    m, h = length-x, 3*y
    c, d = generator(m, h)
    assert norm(c, d) == m
    e, u = (c*h-6*d)//m, (d*h+c)//m
    assert c*u-e*d == 1 and e % 3 == 0 and norm(e, u) == 3*(length+x)
    a, b = length-2*(u*u+3*d*d), u*e//3+d*c
    assert norm(a, b) == length*length-2 and (length-a) % 4 == 2
    assert multiply((a, b), multiply((c, -d), (e, -u))) == (length*h, x)
    assert multiply((a, b), multiply((c, -d), (c, -d))) == (length*m-2, y)
    assert gcd(a, b) == gcd(x, y)
    return abs(a), abs(b)


def theta(limit):
    # Enumerate the unary series by residue class, without computing the norm set.
    rows = defaultdict(list)
    for u in range(1, 2*limit, 6):
        for s in range(1, 2*u, 2):
            if (3*s*s+2) % u:
                continue
            constant, rem = divmod(u*u+3*s*s+2-6*u, 12*u)
            assert not rem and constant >= 0
            j = 0
            while True:
                index = u*j*j+s*j+constant
                length = 6*index+3
                if length > limit:
                    break
                rows[length].append((length-u, s+2*u*j))
                j += 1
    return rows


def check_centered(length, n, points, stats, carries):
    limit = isqrt(256*n)+1
    roots = Counter()
    for h in range(-limit, limit+1):
        real = nearest(n, h)
        product = h*h+6
        rem = n*product-real*real
        if rem < 0 or rem % 6:
            continue
        v = isqrt(rem//6)
        if 6*v*v != rem:
            continue
        ell, odd = divmod(real-length*h, 2)
        assert not odd and abs(ell) <= 7
        for imag in {v, -v}:
            assert (h+length*ell)**2+3*imag**2 == (ell*ell+3)*n
            images = solve(n, h, real, imag, stats)
            stats["signed roots"] += 1
            assert len(images) <= 1
            for key, z in images.items():
                m = key[0]
                level, rest = divmod(length*m-key[1], 2)
                assert not rest and 1 <= level <= 7 and (ell*ell+3) % level == 0
                assert m*(length*product-h*real+6*imag) == 2*level*product
                assert ell in (-5, -3, -2, -1, 0, 1, 2)
                assert ell <= 0 or level == ell*ell+3
                assert (imag < -length) == (ell > 0) and imag < length
                common = gcd(product, n, real, imag)
                assert common in (1, 7)
                x, y = points[z]
                first = h+length*ell
                factors = []
                for sy in (y, -y):
                    r, rr = divmod(first*x-3*imag*sy, n)
                    s, rs = divmod(first*sy+imag*x, n)
                    if not rr and not rs:
                        assert r*r+3*s*s == ell*ell+3
                        factors.append((r, s))
                assert factors
                roots[z] += 1
                carries[ell] += 1
                stats["shared seven accepted"] += common == 7
    assert roots == Counter(points.keys())


def compare():
    series = theta(771)
    counts = Counter()
    stats = Counter()
    carries = Counter()
    for length in range(3, 772, 6):
        n = length*length-2
        points = list(eisenstein(n))
        assert sorted(points) == sorted(series[length])
        converted = {inverse(length, x, y): (x, y) for x, y in points}
        assert len(converted) == len(points) and set(converted) == set(conic_points(n))
        assert len(points) % 2 == ordinary(n)
        check_centered(length, n, converted, stats, carries)
        primitive = sum(gcd(x, y) == 1 for x, y in points)
        assert primitive == sum(gcd(a, b) == 1 for a, b in converted)
        prime = is_prime(n)
        two_part = (n+1) & -(n+1)
        if n < (two_part-1)**3:
            assert primitive % 2 == prime
            counts["certifiable"] += 1
            counts["certifiable primes"] += prime
        counts["labels"] += 1
        counts["primes"] += prime
        counts["points"] += len(points)
        counts["imprimitive"] += len(points)-primitive
        counts["gcd bit changes"] += primitive % 2 != len(points) % 2
        counts["sign changes"] += len(points) % 2
        counts["short unary errors"] += sum(length-abs(x) <= 7 for x, _ in points) % 2 != len(points) % 2
    assert sum(gcd(x, y) == 1 for x, y in eisenstein(7**3)) % 2 == 1
    print("All panels", dict(counts))
    print("Cross terms", dict(stats), "carries", sorted(carries.items()))


def positive_one():
    w0, v0 = (97, 8), (303, 25)
    assert w0[0]*v0[1]-w0[1]*v0[0] == 1
    length = (3*norm(*w0)+norm(*v0))//6
    x = length-norm(*w0)
    y = multiply((w0[0], -w0[1]), v0)[0]//3
    z = inverse(length, x, y)
    w = (-w0[0]-v0[0], -w0[1]-v0[1])
    v = w0
    h, det = multiply((w[0], -w[1]), v)
    real, imag = multiply(z, multiply((w[0], -w[1]), (v[0], -v[1])))
    assert det == 1 and real-length*h == 2
    answers = solve(length*length-2, h, real, imag, Counter())
    assert list(answers.values()) == [z]
    print("Positive one", length, x, y, z, h, real, imag)


if __name__ == "__main__":
    compare()
    positive_one()
