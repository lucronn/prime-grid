"""Collect all reset histories, then replace all slopes by a real norm count."""

from collections import Counter
from functools import cache
from math import gcd, isqrt
from time import process_time

from flint import ctx, fmpz

from proth_diffusion_ordered import children, seeds
from proth_diffusion_slope import direct, known_point
from proth_diffusion_walk import EXPONENT


def dot(u, v, d=1):
    return u[0]*v[0]+d*u[1]*v[1]


def reduce_pair(u, v, d=1):
    """Gauss reduction with squared length x^2+d y^2."""
    while True:
        if dot(u, u, d) > dot(v, v, d):
            u, v = v, u
        p, q = dot(u, u, d), dot(u, v, d)
        if 2*abs(q) <= p:
            return u, v
        shift = (2*q+p)//(2*p)
        v = (v[0]-shift*u[0], v[1]-shift*u[1])


def gram(u, v):
    return dot(u, u), dot(u, v), dot(v, v)


def slope(x, y, j):
    return y//2*pow((x+1)//2, -1, j) % j


@cache
def forms(d, bound):
    """Both signs of AC are allowed in a reduced basis."""
    entries = []
    for b in range(-bound, bound+1):
        for c in range(-bound, bound+1):
            if c and (d-b*b) % c == 0:
                entries.append(((d-b*b)//c, b, c))
    return entries


def lattice_hits(d, j, h):
    n = 1+4*d*j*j
    u, v = reduce_pair((1, h), (0, j))
    p, q, s = gram(u, v)
    assert p*s-q*q == j*j and 2*abs(q) <= p <= s
    bound = isqrt((isqrt(n)+2)**2//(3*j*j))
    hits = []
    for a, b, c in forms(d, bound):
        if a*p+2*b*q-c*s != 1:
            continue
        lead = a*u[0]**2+2*b*u[0]*v[0]-c*v[0]**2
        mid = a*u[0]*u[1]+b*(u[0]*v[1]+u[1]*v[0])-c*v[0]*v[1]
        x, y = 2*lead-1, 2*mid
        assert x % 4 == 1 and x*x+y*y == n and slope(x, y, j) == h
        hits.append((x, y))
    return hits


def literal(r, d):
    """Keep the vectors, point and sign in every branch of the original walk."""
    paths = [((1, 0), (0, 2), 1)]
    for _ in range(1, r):
        following = []
        for u, v, weight in paths:
            diff = (u[0]-v[0], u[1]-v[1])
            for index, (first, second) in enumerate(((u, v), (diff, v), (diff, u))):
                mult = -2 if dot(first, second) < 0 else 2
                last = (mult*second[0], mult*second[1])
                assert gram(first, last) == children(gram(u, v))[index]
                following.append((first, last, -weight if index == 2 else weight))
        paths = following
    base = seeds(d)
    counts = Counter()
    j = 1 << r
    for u, v, weight in paths:
        p, q, s = gram(u, v)
        h = u[1]*pow(u[0], -1, j) % j
        for (a, b, c), sign in base.items():
            if a*p+2*b*q-c*s == 1:
                counts[h] += weight*sign
    return {h: count for h, count in counts.items() if count}


def product(alpha, beta):
    x, y = alpha
    u, v = beta
    return x*u+58*y*v, x*v+y*u


def norm(pair):
    x, y = pair
    return x*x-58*y*y


def canonical(x, y, n):
    """Fold a norm-n generator into the open half period."""
    x, y = abs(x), abs(y)
    assert norm((x, y)) == n
    while 58*y*y > 9801*n:
        x, y = product((x, y), (19603, -2574))
        y = abs(y)
    assert x > 0 and y > 0 and 58*y*y < 9801*n
    return x, y


def real_from_circle(j, point):
    """Compute the norm representative directly from one Gaussian orbit."""
    x, y = point
    g = gcd(x, y)
    n = 1+232*j*j
    assert x*x+y*y == n
    m = n//(g*g)
    z = (x//g)*pow(2*j*(y//g), -1, m) % m
    assert (z*z-58) % m == 0
    alpha, _ = reduce_pair((m, 0), (z, 1), 58)
    k, rem = divmod(norm(alpha), m)
    assert not rem and abs(k) in (1, 6, 7)
    if abs(k) > 1:
        a, b = (8, 1) if abs(k) == 6 else (23, 3)
        for sign in (-1, 1):
            u, v = product(alpha, (a, sign*b))
            if u % k == 0 and v % k == 0:
                alpha = (u//abs(k), v//abs(k))
                break
    if k < 0:
        alpha = product(alpha, (99, 13))
    u, v = canonical(*alpha, m)
    assert gcd(u, v) == 1
    return (g*u, g*v), k


def circle_from_real(j, pair):
    x, y = pair
    g = gcd(x, y)
    n = 1+232*j*j
    assert norm(pair) == n
    m = n//(g*g)
    i = 2*j*(x//g)*pow(y//g, -1, m) % m
    assert (i*i+1) % m == 0
    (u, v), _ = reduce_pair((m, 0), (i, 1))
    assert u*u+v*v == m
    if u % 2 == 0:
        u, v = v, u
    u *= g
    return u if u % 4 == 1 else -u, abs(v)*g


def windows(n):
    """Cover a half-period with three multipliers, scanning shared |y| once."""
    result = []
    checked = 0
    for c, a, b, limit in ((1, 1, 0, (16*n-1)//33),
                           (3, 61, 8, (16*n-1)//33),
                           (7, 457, 60, (9*n-1)//58)):
        checked += isqrt(limit)
        for y in range(1, isqrt(limit)+1):
            xx = 58*y*y+c*c*n
            x = isqrt(xx)
            if x*x != xx:
                continue
            for signed in (y, -y):
                if c == 1 and signed < 0:
                    continue
                if ((c == 3 and signed > 0) or (c == 7 and signed < 0)) and 33*y*y >= 4*n:
                    continue
                u, v = product((a, b), (x, signed))
                if u % (c*c) or v % (c*c):
                    continue
                u, v = u//(c*c), v//(c*c)
                assert u > 0 and v > 0 and 58*v*v < 9801*n and norm((u, v)) == n
                result.append((u, v))
    assert len(result) == len(set(result))
    return set(result), checked


def controls():
    cases = paths = slopes = points = opposite = 0
    for d in (2, 6, 10, 14, 58, 70, 94):
        for r in range(2, 9):
            j = 1 << r
            n = 1+4*d*j*j
            expected = {(x, v) for x, y in direct(n) for v in (y, -y)}
            got = []
            signed = Counter()
            for h in range(0, j, 2):
                for x, y in lattice_hits(d, j, h):
                    got.append((x, y))
                    signed[h] += 1 if x > 0 else -1
                slopes += 1
            assert sorted(got) == sorted(expected)
            assert literal(r, d) == {h: value for h, value in signed.items() if value}
            opposite += sum(1 for x, _ in got if x < 0)
            paths += 3**(r-1)
            points += len(got)
            cases += 1
    print("Checks, literal paths, lattices, signed points, negative X",
          cases, paths, slopes, points, opposite)


def scaled():
    counts = Counter()
    for r in range(1, 16):
        j = 1 << r
        n = 1+232*j*j
        start = process_time()
        real, checks = windows(n)
        elapsed = process_time()-start
        start = process_time()
        expected = direct(n)
        direct_time = process_time()-start
        recovered = set()
        for point in expected:
            alpha, k = real_from_circle(j, point)
            assert circle_from_real(j, alpha) == point
            counts[k] += 1
            recovered.add(alpha)
        assert len(recovered) == len(expected) and real == recovered
        if r in (5, 11, 12, 14, 15):
            print("r, orbits, window probes and CPU vs direct", r, len(real),
                  checks, round(elapsed, 5), round(direct_time, 5))
    print("Small-scale norm quotients", sorted(counts.items()))


def controls_large():
    for r, point in ((12, known_point(27, 29)), (20, known_point(43, 29)),
                     (27, known_point(57, 29)), (38, (-3450888265703, 2370821495188)),
                     (45, known_point(93, 29)), (194, known_point(391, 29))):
        j = 1 << r
        n = 1+232*j*j
        x, y = point
        h = slope(x, y, j)
        assert lattice_hits(58, j, h) == [point]
        alpha, k = real_from_circle(j, point)
        assert circle_from_real(j, alpha) == point
        g = gcd(*alpha)
        assert g == gcd(x, y) == (31 if r == 38 else 1)
        if r in (20, 27):
            assert k == (-6 if r == 20 else 6)
        if r == 38:
            assert n % (31*31) == 0 and fmpz(n//(31*31)).is_prime()
        print("Given slope and point, r, k, gcd, norm coordinate sizes",
              r, k, g, tuple(v.bit_length() for v in alpha))


def sieve_limits():
    # Test local density at multiple prime powers, including divisors of C.
    checks = 0
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        divisor = {2: 2, 3: 27, 5: 5, 7: 5, 29: 1}.get(p, 3)
        modulus = p
        while modulus <= 2048:
            squares = {i*i % modulus for i in range(modulus)}
            for r in (1, 3, 5, 12, 38, 45, (EXPONENT-3)//2):
                n = (1+232*pow(4, r, modulus)) % modulus
                if n % p == 0:
                    continue
                for c in (1, 3, 7, 9, 11, 21, 49, 77):
                    assert c % p or pow(58, (p-1)//2, p) == 1
                    count = sum((58*y*y+c*c*n) % modulus in squares for y in range(modulus))
                    assert count*divisor >= modulus, (p, modulus, c, r, count)
                    checks += 1
            modulus *= p
    r = (EXPONENT-3)//2
    assert (99+13*isqrt(58)) > 3**4
    # For Q <= 4J, at most 2^19 odd primes below 2^20 and at most
    # floor((r+2)/20) larger primes divide Q. Use 3^5 < 2^8.
    prime_limit = (1 << 19)+(r+2)//20
    assert 3**5 < 2**8 and 2*27*5**2 < 2**11
    loss = 11+(8*prime_limit+4)//5
    print("Target slope count exponent, continuous width exceeds two to", r-1, r+3)
    print("Local sieve checks, prime count bound, surviving probe exponent",
          checks, prime_limit, r+2-loss)


if __name__ == "__main__":
    ctx.threads = 1
    started = process_time()
    controls()
    scaled()
    controls_large()
    sieve_limits()
    print("CPU seconds", round(process_time()-started, 4))
