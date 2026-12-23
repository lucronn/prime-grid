"""An independent parity observable at the one-direction coset of squared length eight."""

from collections import Counter
from itertools import combinations, product
from math import gcd, isqrt, prod
from time import process_time

from flint import fmpz

from quadratic_cube import direct_product
from quadratic_gaussian import norm_pairs, oriented
from quadratic_reverse import norm
from quadratic_small_gram import dot, sigma
from quadratic_theta_block import theta


def form(point):
    w, x, y, z = point
    return w*w+2*(x*x+y*y+z*z), y*y+2*y*z-z*z-2*w*x


def members(limit):
    bound = isqrt(limit)
    values = [i for i in range(-bound, bound+1) if i % 4 == 1]
    for point in product(values, repeat=4):
        a, d = form(point)
        if a <= limit:
            yield a, d, point


def reflection(point):
    w, x, y, z = point
    image = (4*x, -4*y, -4*z, 2*w, -2*w)
    normal = (1, 1, 1, -1, 0)
    result = tuple(i-j*(dot(normal, image)//2) for i, j in zip(image, normal))
    assert dot(result, (1, 1, 1, 1, 2)) == 0
    assert norm(result) == 8*form(point)[0]
    assert tuple(i % 16 for i in result) == (11, 3, 3, 3, 6)
    h, j, k, u, v = result
    assert (h+u+v, j+u+v, k+u+v, -v, v) == image


def primitive_minors(point):
    w, x, y, z = point
    # Multiplication by sqrt(2) sends (a,b) to (2b,a).
    columns = ((w, -x), (-2*x, w), (y-z, z), (2*z, y-z))
    return gcd(*(a*d-b*c for (a, b), (c, d) in combinations(columns, 2))) == 1


def allocate(n):
    factors = [(int(p), e) for p, e in fmpz(n).factor()]
    assert all(p % 16 in (1, 7, 9, 15) for p, _ in factors)
    signed = 0 if any(p % 16 in (9, 15) and e % 2 for p, e in factors) else (
        prod(e+1 for p, e in factors if p % 16 in (1, 7))//2)
    primitive = 0 if any(p % 16 in (9, 15) for p, _ in factors) else 2**(len(factors)-1)
    prime = len(factors) == 1 and factors[0][1] == 1
    return signed, primitive, prime, len(factors) == 1


def replay(limit=1023):
    counts = Counter()
    total = Counter()
    labels = Counter()
    signed = Counter()
    primitive = Counter()
    first = []
    pairs = norm_pairs(limit)
    for a, d, point in members(limit):
        w, x, y, z = point
        assert a % 8 == 7 and d % 8 == 0
        assert 2*d*d < a*a
        total[a] += 1
        labels[a, abs(d)] += 1
        if a % 32 == 31:
            reflection(point)
            counts["coset"] += 1
        signs = Counter()
        for eps in product((-1, 1), repeat=4):
            height, z0 = form(tuple(j*k for j, k in zip(point, eps)))
            assert height == a
            if z0 % 8 == 0:
                signs[z0] += 1
                signed[a, z0] += 1
        assert signs == Counter((d,)*4+(-form((w, x, z, y))[1],)*4)
        counts["signs"] += 16
        counts["repeated"] += y == z
        if gcd(a, d) != 1:
            continue
        n = a*a-2*d*d
        unit = gcd(n, a*x+d*w) == 1
        assert unit == primitive_minors(point)
        counts["gcd checks"] += 1
        primitive[a, abs(d)] += unit

    for a in range(7, limit+1, 8):
        if (a+1) & a == 0 and a.bit_length() % 2:
            assert 8*total[a] == sigma(a)
            counts["odd Mersenne shells"] += 1
        if a % 32 == 31 and 8*total[a] != sigma(a):
            counts["other scalar mismatches"] += 1
        original = oriented(a, pairs, Counter())
        for d in range(0, isqrt((a*a-1)//2)+1, 8):
            new = labels[a, d]*(1 if d else 2)
            for z in {d, -d}:
                assert signed[a, z] == 4*new
                assert (len(original[z])-new) % 2 == 0
                counts["signed parity bins"] += 1
            if gcd(a, d) != 1:
                counts["nonunit bins"] += 1
                continue
            n = a*a-2*d*d
            actual = len(theta(n))
            predicted, prim, prime, prime_power = allocate(n)
            assert new == predicted and prim == primitive[a, d]
            assert len(original[d]) == actual
            assert (prim % 2 == 1) == prime_power
            assert not prime or new == prim == 1
            counts["eligible"] += 1
            counts["integer differences"] += actual != new
            counts["primes"] += prime
            counts["false parity"] += new % 2 and not prime
            counts["prime powers"] += prim % 2 and not prime
            if a % 32 == 31:
                counts["restricted bins"] += 1
                counts["restricted differences"] += actual != new
            if actual != new and len(first) < 3:
                first.append((a, d, n, actual, new))
    assert total[63] == 7 and sigma(63) == 104
    print("Canonical points, controls", sum(total.values()), dict(counts))
    print("A, D, N, original, alternate", first)
    return {(a, d) for (a, d), n in labels.items() if n % 2}


def theta_units(limit, absolute):
    """Store pairs of coefficients of 1 and sqrt(2), truncating on the first."""
    def square_classes(scale):
        # For scale=4+2 sqrt(2), the height is 2u²+2(u+2v)².
        series = [set() for _ in range(4)]
        radius = isqrt(limit)
        for u in range(-radius, radius+1):
            if u % 4 != 1:
                continue
            for v in range(-radius, radius+1):
                n, d = u*u+2*v*v, 2*u*v
                if scale:
                    n, d = 4*n+4*d, 2*n+4*d
                if n <= limit:
                    series[v % 4].add((n, d))
        return series

    f0, f1, f2, f3 = square_classes(False)
    scaled = square_classes(True)
    diagonal = scaled[0] ^ scaled[2]
    paired = direct_product(f0, f1, limit) ^ direct_product(f2, f3, limit)
    assert diagonal == paired
    h = direct_product(f3, diagonal, limit)
    canonical = Counter((a, d) for a, d, _ in members(limit))
    assert h == {key for key, n in canonical.items() if n % 2}
    combined = h ^ {(a, -d) for a, d in h}
    original = direct_product(f2, {(2*a, 2*d) for a, d in f1 ^ f3}, limit)
    assert combined == original
    assert {(a, d) for a, d in combined if d > 0} == {
        (a, d) for a, d in absolute if d > 0}
    print("Theta terms, diagonal, H, conjugate sum", list(map(len, (f0, f1, f2, f3))),
          len(diagonal), len(h), len(combined))


def local_counts():
    for p in (7, 17):
        hist = Counter()
        for point in product(range(p), repeat=4):
            a, d = form(point)
            if a % p:
                hist[1, d*pow(a, -1, p) % p] += 1
            a, b, c, d = point
            q = norm(point)
            if q % p:
                old = a*(b-d)+c*(b+d)
                hist[0, old*pow(q, -1, p) % p] += 1
        for k in (0, 1):
            split = p == 17 or k == 1
            for d in range(p):
                zero = (1-2*d*d) % p == 0
                if split:
                    expected = (2*p-1)*(p-1) if zero else (p-1)**2
                else:
                    expected = (p+1) if zero else (p+1)**2
                assert hist[k, d] == (p-1)*expected
        print("Local prime, original and alternate zero-label counts per unit",
              p, hist[0, 0]//(p-1), hist[1, 0]//(p-1))


if __name__ == "__main__":
    start = process_time()
    theta_units(1023, replay())
    local_counts()
    print("One-direction CPU", process_time()-start)
