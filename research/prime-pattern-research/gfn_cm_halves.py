"""Can signs of rational halves reject a square-predecessor composite?"""

from collections import Counter

from flint import fmpz, fmpz_poly
from gmpy2 import jacobi

from gfn_cm_points import killed
from structure import primes_through


def division_checks():
    h = fmpz_poly([0, 1])
    psi3 = 3*h**2 - 6*h - 1
    psi5 = 32*h*(h-1)**2*(h**3-5*h**2-5*h+1) - psi3**3
    assert psi3 == 3*(h-1)**2 - 4
    assert psi5 == (5*h**2-2*h+1)*((h-3)**4-80*(h-1)**2)
    for q, expected in ((5, [2, 4, 16, 18]), (13, [2, 16, 36, 50])):
        for a in range(-4, 5):
            for b in range(-4, 5):
                if a*a + b*b != q:
                    continue
                norms = []
                for x, y in ((a, -b), (-a, b), (b, a), (-b, -a)):
                    norms.append((a-x)**2 + (b-y)**2)
                assert sorted(norms) == expected
    print("Gaussian norms and division-polynomial identities passed")


def coordinates(zeta, m, p):
    assert zeta*zeta % p == m and m*m % p == p-1
    s = zeta*(1-m) % p
    assert s*s % p == 2
    xs = {0, 1, p-1, m, p-m}
    xs.update((a+b*s) % p for a in (-1, 1) for b in (-1, 1))
    assert len(xs) == 9
    return s, xs


def fifth_values(m, p):
    translates = {(1 + a*m) % p for a in (-2, 2)}
    eigen = {pow(h, -1, p) for h in translates}
    assert len(translates | eigen) == 4
    return eigen, translates


def signed_tests(c, n):
    zeta = c**(n//4)
    m = zeta*zeta
    p = m*m + 1
    s, xs = coordinates(zeta, m, p)
    tests = [value for x in xs for value in (x, x-1, x+1, 1-x*x) if value % p]
    assert len(tests) == 31
    assert (1+zeta)**2 % p == zeta*s*(1+s) % p
    eigen, translates = fifth_values(m, p)
    if m % 5 == 0:
        for h in eigen | translates:
            tests.extend((h, 1-h))
    else:
        assert m % 5 == 1 and jacobi(1+2*m, p) == -1 and jacobi(1-2*m, p) == 1
    signs = [jacobi(value, p) for value in tests]
    assert 0 not in signs
    return p, s, len(signs), -1 in signs


def panels():
    small = {q: {x*x % q for x in range(q)} for q in primes_through(1024) if q % 16 == 1}
    local = []
    for n in (8, 16, 32, 64):
        counts = Counter()
        for c in range(2, 513, 2):
            if c % 3 == 0:
                continue
            p, s, tests, rejected = signed_tests(c, n)
            prime = bool(fmpz(p).is_prime())
            counts["prime" if prime else "composite"] += 1
            counts["queries"] += tests
            counts["eligible5"] += int(c % 5 == 0)
            counts["rejected"] += int(rejected)
            assert not rejected
            if n == 8:
                for q, squares in small.items():
                    if q >= p or p % q:
                        continue
                    radicand = (1-(1+s)**2) % q
                    missing = radicand not in squares
                    assert missing == (jacobi(radicand, q) == -1)
                    if missing:
                        assert not prime and (1+s) % q not in squares
                        local.append((c, p, q, s % q, radicand))
        print("n", n, dict(counts))
    assert local
    print("Local failures (pairs, distinct C), first (C, P, q, s, radicand)",
          len(local), len({row[0] for row in local}), local[0])


def group_checks():
    for zeta in (4, 16):
        m = zeta*zeta
        p = m*m+1
        _, predicted = coordinates(zeta, m, p)
        squares = {x*x % p for x in range(p)}
        actual = set()
        halves = Counter()
        for x in range(p):
            y2 = x*(x*x-1) % p
            if y2 not in squares:
                continue
            if killed(4, x, m, p):
                actual.add(x)
            if killed(8, x, m, p):
                if y2 == 0:
                    halves[None] += 1
                else:
                    double = (x*x+1)**2 * pow(4*y2, -1, p) % p
                    halves[double] += 2
        assert actual == predicted and set(halves) == actual | {None}
        assert halves.pop(None) == 3  # Infinity itself accounts for the fourth.
        assert all(count == (4 if x in (0, 1, p-1) else 8) for x, count in halves.items())
        print("Field, finite four-torsion x, halves of finite points", p, len(actual), halves.total())

    fields = total = 0
    for m in range(20, 201, 20):
        p = m*m+1
        if not fmpz(p).is_prime():
            continue
        fields += 1
        roots = {x*x % p: x for x in range(p)}
        eigen, translates = fifth_values(m, p)
        for h in eigen | translates:
            x = roots[h]
            assert x*(x*x-1) % p in roots
            assert killed(10, x, m, p) and not killed(2, x, m, p)
            assert killed(5, x, m, p) == (h in eigen)
            total += 1
    assert fields
    print("Order-five fields, squared abscissas verified", fields, total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    division_checks()
    panels()
    group_checks()
