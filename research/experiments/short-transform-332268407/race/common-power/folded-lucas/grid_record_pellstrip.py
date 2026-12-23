"""Reconstruct Pell representatives two ways and test the strip-conjugation obstruction."""
from collections import Counter
from itertools import product
from math import gcd, isqrt, prod
from time import process_time

from flint import ctx, fmpz

from grid_record_neighbor import SHIFTED_P, SHIFTED_S


def mul(u, v):
    x, y = u
    a, b = v
    return x*a+2*y*b, x*b+y*a


def generator(q):
    """Nearest-coefficient Euclidean division in Z[sqrt(2)]."""
    root = int(fmpz(2).sqrtmod(q))
    a, b = (q, 0), (root, 1)
    while b != (0, 0):
        x, y = b
        norm = x*x-2*y*y
        r, s = mul(a, (x, -y))
        quotient = ((2*r+norm)//(2*norm), (2*s+norm)//(2*norm))
        r, s = mul(quotient, b)
        a, b = b, (a[0]-r, a[1]-s)
    x, y = a
    assert abs(x*x-2*y*y) == q
    return a if x*x-2*y*y > 0 else mul(a, (1, 1))


def representatives(y0, factors):
    units = [(1, 1)]
    for q, e in factors:
        a, b = generator(q)
        choices = []
        for j in range(e+1):
            value = (1, 0)
            for i in range(e):
                value = mul(value, (a, b if i < j else -b))
            choices.append(value)
        units = [mul(u, v) for u in units for v in choices]
    counts = Counter()
    for x, y in units:
        if y < 0:
            x, y = -x, -y
        while abs(x) > y:
            x, y = mul((x, y), (3, -2 if x > 0 else 2))
        assert 0 < abs(x) < y and 2*y*y-x*x == 2*y0*y0-1
        counts[abs(x), y] += 1
    assert set(counts.values()) == {2}
    assert 2*len(counts) == prod(e+1 for _, e in factors)
    return set(counts)


def direct(y0):
    n = 2*y0*y0-1
    result = set()
    for y in range(y0, isqrt(n)+1, 2):
        x = isqrt(2*y*y-n)
        if 2*y*y-x*x == n:
            result.add((x, y))
    return result


def basis(x, y, y0):
    top = 2*(y+y0)
    left, right = gcd(top, x-1), gcd(top, x+1)
    r, c = top//left, -(x-1)//left
    s, d = -top//right, (x+1)//right
    assert r*d-c*s == 1 and r*s == -y-y0 and 2*c*d == y0-y
    assert abs(r) > 2*abs(c) and abs(s) > 2*abs(d)
    assert (r*r-2*c*c)*(s*s-2*d*d) == 2*(2*y0*y0-1)
    return (r, c), (s, d)


def compare(source, target, m, bound):
    """All conjugators up to overall sign, with both eigenvalue orientations."""
    (r, c), (s, d) = source
    for (u, v), sign in product((target, target[::-1]), (1, -1)):
        x, y = u
        z, w = (sign*v[0], sign*v[1])
        a, b = x*d-z*c, z*r-x*s
        f, g = y*d-w*c, w*r-y*s
        assert abs(a*g-b*f) == 1
        size = max(min(value % m, -value % m) for value in (a, b, f, g))
        normal = (a*b-2*f*g) % m == (b*b-2*g*g+2*(a*a-2*f*f)) % m == 0
        assert not (normal and size <= bound)


def replay(p, s, limit, check_direct):
    m = ((1 << p)-1) << ((s-1)//2)
    bound = isqrt((m-1)//(432*limit*limit))
    assert check_direct or bound >= 1
    stored = []
    cells = primes = pairs = 0
    for a in range(3, limit+1, 6):
        y0 = m*a
        n = 2*y0*y0-1
        factors = [(int(q), int(e)) for q, e in fmpz(n).factor()]
        points = representatives(y0, factors)
        if check_direct:
            assert points == direct(y0)
        assert (1, y0) in points
        is_prime = bool(fmpz(n).is_prime())
        assert (len(points) == 1) == is_prime
        assert sum(gcd(x, y) == 1 for x, y in points) == 1 << (len(factors)-1)
        for x, y in points:
            if x > 1:
                b = y-y0
                assert x < m*b
                assert x*x == 1+4*m*a*b+2*b*b
        cells += len(points)
        primes += is_prime
        if check_direct or min(q for q, _ in factors) <= limit:
            continue
        current = [basis(x, y, y0) for x, y in points if x != 1]
        for left, right in product(stored, current):
            compare(left, right, m, bound)
            pairs += 1
        stored.extend(current)
    print("M, labels, representatives, primes, screened nontrivial, conjugators",
          m, len(range(3, limit+1, 6)), cells, primes, len(stored), 4*pairs)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    assert SHIFTED_P+(SHIFTED_S-1)//2-1 == 166096404
    assert 2*83048168+58+(432).bit_length() < 166096404
    assert 17**2 > 2*12**2 and 29**65 < (1 << 83)*12**65
    replay(5, 7, 117, True)
    replay(19, 23, 127, False)
    print("CPU seconds", round(process_time()-start, 3))
