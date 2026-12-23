"""Exact checks of the wide-center crossing and its simultaneous lifts."""

from collections import Counter
from math import gcd, isqrt, prod

from quadratic_line_radius_strip_crossing import positive, reflect, witness
from structure import primes_through


def primitive(a, b, e):
    x, z = 1, 0
    for _ in range(2*e+1):
        x, z = a*x-12*b*z, a*z+b*x
    return (x if x % 4 == 1 else -x), abs(z)


def excluded(p, v, e, stats):
    B = p+3*v*v
    assert 2*v < p and 3*v*v > p and B % 16 == 8
    A = p**(2*e)*B
    target = p**e*v
    odd = []
    for u in range(p, isqrt(A//3)+1, 2*p):
        n = A-3*u*u
        crossings = 0
        for x, z in positive(n):
            first, other = reflect(x, u)
            assert first*first+3*other*other+12*z*z == A
            assert reflect(first, other) == (x, u)
            assert bool(other % p) == bool(x % p)
            crossings += other % p != 0
            stats["excluded triples"] += 1
        if crossings % 2:
            odd.append(u)
        if u == target:
            assert crossings == 1
        stats["excluded rows"] += 1
        stats["crossings"] += crossings
    assert odd == [target]


def local_seven(stats):
    for p in range(1, 49, 7):
        power = pow(p, 11, 49)
        roots = [k for k in range(49) if (3*k*k+power) % 49 == 0]
        assert len(roots) == 2
        for x in range(49):
            for z in range(49):
                if (x*x+12*z*z-power) % 49:
                    continue
                assert any((k+x) % 7 for k in roots)
                for k in roots:
                    u = (x+k)*25 % 49
                    hits = -3*u*u % 49 == 2
                    assert hits == (p == 22 and z % 7 == 0 and (k-3*x) % 7 == 0)
                    stats["seven tuples"] += 1
                    stats["seven hits"] += hits


def certified_generator(p):
    # The known 3-part is larger than sqrt(p). A successful test proves p.
    assert (p-1) % 3**17 == 0 and 3**34 > p
    for base in (2, 3, 5, 7, 11, 13):
        root = pow(base, (p-1)//3, p)
        if root == 1:
            continue
        if root**3 % p != 1 or gcd(root-1, p) > 1:
            return None
        t = (2*root+1) % p
        assert (t*t+3) % p == 0
        first, second = p, min(t, p-t)
        while second*second > p:
            first, second = second, first % second
        b = isqrt((p-second*second)//12)
        assert second*second+12*b*b == p
        return second, b, base
    return None


def lift(start, prime, digits, polynomial, derivative):
    root = start % prime
    assert polynomial(root) % prime == 0
    precision = 1
    while precision < digits:
        precision = min(2*precision, digits)
        modulus = prime**precision
        root = (root-polynomial(root)*pow(derivative(root), -1, modulus)) % modulus
        assert polynomial(root) % modulus == 0
    return root


def simultaneous(p, x):
    def equation(k):
        return 4*((p**11-1)//3)+(3*k+x)*(k-x)

    def derivative(k):
        return 6*k-2*x

    k3 = lift(x, 3, 4, equation, derivative)
    assert [j for j in range(81) if equation(j) % 81 == 0] == [k3]
    first5, = [j for j in (1, 4) if equation(j) % 5 == 0]
    k5 = lift(first5, 5, 2, equation, derivative)
    v7 = lift(3*x, 7, 6, lambda v: p+3*v*v, lambda v: 6*v)
    if (p+3*v7*v7) % 7**7 == 0:
        v7 += 7**6
    periods = 8, 81, 25, 7**7
    residues = 1, k3*pow(p**5, -1, 81), k5*pow(p**5, -1, 25), v7
    period = prod(periods)
    value = 0
    for modulus, residue in zip(periods, residues):
        other = period//modulus
        value += residue*other*pow(other, -1, modulus)
    return value % period, period


def lifted(stats):
    radius = 3**178
    X = radius*radius
    step = 4*3**17*35
    lower = 2**48
    upper = 7*lower//5
    primes = primes_through(65536)
    first_even = None
    for c in range(lower//step, upper//step+1):
        p = 1+step*c
        if not lower < p <= upper or p % 16 != 5 or p % 49 != 22:
            continue
        stats["auxiliary trials"] += 1
        generator = certified_generator(p)
        if not generator:
            continue
        a, b, base = generator
        stats["certified p"] += 1
        x, z = primitive(a, b, 5)
        assert x*x+12*z*z == p**11 and x % p and x % 4 == 1
        if z % 7:
            continue
        stats["suitable p"] += 1
        residue, period = simultaneous(p, x)
        lo = 51*radius//(100*p**5)+1
        hi = (54*radius-1)//(100*p**5)
        for v in range(lo+(residue-lo) % period, hi+1, period):
            k = p**5*v
            A = p**11+3*k*k
            assert 51*radius < 100*k < 54*radius and 2*v < p and 3*v*v > p
            assert v % 8 == 1 and v % 3 and A % 16 == 8
            assert A % 7**6 == 0 and A % 7**7
            assert (3*A) % 5 in (2, 3) and (3*(A-1)) % 5 in (1, 4)
            U = (x+k)//2
            N = A-3*U*U
            assert (3*k-x)**2+48*z*z == 4*N
            assert U > 0 and gcd(U, 2*3*7*p) == 1
            assert X//2 < N < X and N % 8 == 5
            assert N % (3**5*25) == 1 and N % 49 == 2
            stats["lifted images"] += 1
            factors = witness(N, primes)
            if factors:
                stats["proved even"] += 1
                if first_even is None:
                    first_even = p, base, a, b, v, N, factors
    assert first_even
    print("Example p, witness base, norm pair, v, N, factors", first_even)


if __name__ == "__main__":
    counts = Counter()
    for triple in ((37, 17, 1), (37, 17, 2), (109, 11, 1), (757, 49, 1)):
        excluded(*triple, counts)
    points = list(positive(13**11))
    assert len(points) == 6
    assert [(x, z) for x, z in points if x % 13] == [tuple(map(abs, primitive(1, 1, 5)))]
    local_seven(counts)
    lifted(counts)
    print("Wide crossing controls", dict(counts))
