"""Cyclic cubic equations testing all divisor profiles against the input profile."""

from functools import cache
from itertools import combinations
from math import gcd, prod
from time import process_time

from flint import ctx, fmpz, fmpz_mod_poly_ctx, fmpz_poly

MODULI = (7, 9, 13, 19, 31, 37, 43)
B = 1 << 24


def logarithms(q):
    order = 6 if q == 9 else q-1
    generator = next(a for a in range(2, q) if gcd(a, q) == 1 and
                     len({pow(a, j, q) for j in range(order)}) == order)
    return {pow(generator, j, q): j % 3 for j in range(order)}


LOGS = tuple(logarithms(q) for q in MODULI)


def profile(n):
    return tuple(logs[n % q] for logs, q in zip(LOGS, MODULI))


def equations(vector):
    pivot = next((i for i, v in enumerate(vector) if v != 0), len(vector)-1)
    for i, value in enumerate(vector):
        if i == pivot:
            continue
        if value == 0:
            yield ((i, 1),)
        else:
            assert pivot < i
            yield ((pivot, 1), (i, -vector[pivot]*value % 3))


def residue(form, x):
    return sum(c*LOGS[i][x % MODULI[i]] for i, c in form) % 3


def forms():
    for i in range(len(MODULI)):
        yield ((i, 1),)
    for i, j in combinations(range(len(MODULI)), 2):
        for k in (1, 2):
            yield ((i, 1), (j, k))


@cache
def period(form):
    """Multiply the three period conjugates exactly over the integers."""
    d = prod(MODULI[i] for i, _ in form)
    phi = fmpz_poly.cyclotomic(d)
    rows = [[0]*d for _ in range(3)]
    for a in range(d):
        if gcd(a, d) == 1:
            rows[residue(form, a)][a] = 1
    x, y, z = [fmpz_poly(row) % phi for row in rows]
    terms = [(-x*y*z) % phi, (x*y+y*z+z*x) % phi, -(x+y+z)]
    assert all(g.degree() <= 0 for g in terms)
    c, b, a = [int(g[0]) for g in terms]
    assert c and max(abs(c), abs(b), abs(a)) < B
    f = fmpz_poly([c, b, a, 1])
    disc = int(-f.resultant(f.derivative()))
    assert disc > 0 and fmpz(disc).is_square()
    return d, (c, b, a, 1), disc


def test_at_prime(poly, p):
    """Read the number of distinct roots by powering in the cubic algebra."""
    ring = fmpz_mod_poly_ctx(p)
    x = ring.gen()
    f = ring(list(poly))
    return (x.pow_mod(p, f)-x).gcd(f).degree()


def prepare():
    bad = set()
    largest = 0
    for form in forms():
        d, poly, disc = period(form)
        for p, _ in fmpz(d*abs(poly[0])*disc).factor():
            bad.add(int(p))
        largest = max(largest, *(abs(c) for c in poly))
    assert max(bad) < B
    print("Equations, largest coefficient, exclusions", period.cache_info().currsize, largest, sorted(bad))
    return prod(bad)


def aligned(p, vector):
    v = profile(p)
    if not any(vector):
        return not any(v[:-1])
    return all((a*d-b*c) % 3 == 0 for (a, b), (c, d) in combinations(zip(vector, v), 2))

def adversarial():
    """Find a two-prime counterexample, forcing the first profile to vanish."""
    u = 64
    for p in range(B+1, B+2_000_000, 2):
        if gcd(p, prod(MODULI)) > 1 or any(profile(p)):
            continue
        if not fmpz(p).is_prime() or fmpz(-58).jacobi(p) != 1:
            continue
        r = int(fmpz(-pow(58, -1, p) % p).sqrtmod(p))
        first = 1+6*((r*pow(2, -u, p)-1)*pow(6, -1, p) % p)
        for i in range(256):
            s = first+6*i*p
            n = 1+58*(s << u)**2
            q, rem = divmod(n, p)
            assert rem == 0
            if not fmpz(q).is_prime():
                continue
            assert p != q and q > B and profile(n) == profile(q)
            assert 29*s*s < 1 << (2*u+1)
            assert pow(3, (n-1)//2, n) != n-1
            rules = list(equations(profile(n)))
            for rule in rules:
                poly = period(rule)[1]
                assert test_at_prime(poly, p) == test_at_prime(poly, q) == 3
            print("False pass, u, index step, s, bits, p, q, vector", u, i, s, n.bit_length(),
                  p, q, profile(n))
            return
    raise AssertionError("No counterexample in range")

def in_range():
    """Use the same first factor and vary the exponent inside the index budget."""
    p = 17_135_747
    assert not any(profile(p)) and fmpz(p).is_prime()
    r = int(fmpz(-pow(58, -1, p) % p).sqrtmod(p))
    for u in range(64, 80):
        for sign in (1, -1):
            start = (sign*r*pow(2, -u, p)-3073)*pow(6, -1, p) % p
            for i in range(start, 1 << 26, p):
                s = 3073+6*i
                n = 1+58*(s << u)**2
                q, rem = divmod(n, p)
                assert not rem
                if not fmpz(q).is_prime():
                    continue
                assert 29*s*s < 1 << (2*u+1) and pow(3, (n-1)//2, n) != n-1
                assert (u, i) == (71, 14_240_471) and q > B
                for rule in equations(profile(n)):
                    poly = period(rule)[1]
                    assert test_at_prime(poly, p) == test_at_prime(poly, q) == 3
                print("Within range, u, i, s, bits, q, vector", u, i, s, n.bit_length(), q, profile(n))
                return
    raise AssertionError("No in-range example")


def overlap():
    """Check the two ordinary nonzero quadratics, both with and without unit masks."""
    comparisons = 0
    for form in forms():
        _, poly, disc = period(form)
        c, b, a, _ = poly
        for n in (17, 23, 25, 35, 55, 77, 91):
            if gcd(n, c*disc) != 1:
                continue
            roots = sum(((x+a)*x*x+b*x+c) % n == 0 for x in range(n))
            raw = units = 0
            for x in range(n):
                for y in range(n):
                    first = y-x*x
                    second = x*y+a*x*x+b*x+c
                    raw ^= int(first % n != 0 and second % n != 0)
                    units ^= int(gcd(first*second, n) == 1)
            assert raw == units == roots % 2
            comparisons += 1
    print("Direct quadratic comparisons", comparisons)


def profiles(bad, u, offset, size):
    control = []
    prime_count = repeated = 0
    start = process_time()
    for i in range(offset, offset+size):
        s = 3073+6*i
        n = 1+58*(s << u)**2
        if gcd(n, bad) != 1:
            continue
        assert 29*s*s < 1 << (2*u+1)
        factors = [(int(p), e) for p, e in fmpz(n).factor()]
        assert n == prod(p**e for p, e in factors)
        prime = bool(fmpz(n).is_prime())
        assert prime == (len(factors) == 1 and factors[0][1] == 1)
        repeated += any(e > 1 for p, e in factors)
        prime_count += prime
        control.append((n, factors, prime))
    prepared = process_time()
    assert all((pow(3, (n-1)//2, n) == n-1) == prime for n, _, prime in control)
    proth = process_time()
    calls = 0
    counts = [0]*6
    for n, factors, prime in control:
        vector = profile(n)
        accepted = True
        for j, form in enumerate(equations(vector)):
            poly = period(form)[1]
            roots = prod(test_at_prime(poly, p) for p, _ in factors)
            assert roots in (0, 3**len(factors))
            assert bool(roots) == all(residue(form, p) == 0 for p, _ in factors)
            assert roots or not prime
            calls += accepted
            accepted = accepted and bool(roots)
            counts[j] += int(accepted and not prime)
        assert accepted == all(aligned(p, vector) for p, _ in factors)
    print("u, eligible, prime, repeated, remaining composites, early calls",
          u, len(control), prime_count, repeated, counts, calls)
    print("CPU prep with factors, Proth, all cubic checks", prepared-start,
          proth-prepared, process_time()-proth)


def direct():
    """Factor-free reference on smaller Proth inputs. Sum every cubic explicitly."""
    for u in (5, 6, 7):
        n = 1+58*4**u
        data = [period(form)[1] for form in equations(profile(n))]
        start = process_time()
        counts = [sum((((x+a)*x+b)*x+c) % n == 0 for x in range(n))
                  for c, b, a, _ in data]
        done = process_time()
        for _ in range(2000):
            prime = pow(3, (n-1)//2, n) == n-1
        power = (process_time()-done)/2000
        factors = fmpz(n).factor()
        assert all(prod(test_at_prime(poly, int(p)) for p, _ in factors) == count
                   for poly, count in zip(data, counts))
        assert prime == bool(fmpz(n).is_prime())
        assert all(counts) or not prime
        print("n, direct counts, seconds, Proth seconds", n, counts, done-start, power)


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    bad = prepare()
    overlap()
    adversarial()
    in_range()
    direct()
    profiles(bad, 18, 0, 4096)
    profiles(bad, 23, 58_117, 1024)
    print("Total CPU", process_time()-start)
