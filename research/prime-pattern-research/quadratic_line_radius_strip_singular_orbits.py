"""Small exact checks for the singular divisibility condition on odd parameters."""

from collections import Counter
from functools import lru_cache
from itertools import product
from math import isqrt


@lru_cache(None)
def bit(n):
    # Every input here is a nonsquare.
    assert isqrt(n)**2 != n
    return sum(n % j == 0 for j in range(1, isqrt(n)+1)) % 2


def direct_counts(c, limit):
    pairs = Counter()
    for z in range(1, isqrt(limit//c)+1, 2):
        for x in range(1, isqrt(limit-c*z*z)+1, 2):
            pairs[x*x+c*z*z] += 1
    return pairs


def gaussian_descent(A):
    answer = 0
    for s in range(isqrt((A//8-1)//6)+1):
        r = A//8-6*s*s
        if r % 4 == 1 and (s == 0 or s % 3):
            answer ^= bit(r)
    return answer


def orbits(A, R, lam, stats):
    def select(u):
        if u % R:
            return 0
        return 1 | (2*(6*u*u < A))

    answer = 0
    M = A//4
    for z in range(1, isqrt(M//lam)+1, 2):
        rest = M-lam*z*z
        for d in range(int(lam == 3), isqrt(rest//3)+1, 2):
            a = isqrt(rest-3*d*d)
            if a*a+3*d*d != rest:
                continue
            assert a and a % 2 == int(lam == 1)
            if lam == 3:
                if d > z:
                    continue
                ends = [a-d, a+d]
                if d < z:
                    ends.extend([a-z, a+z])
            else:
                assert a != z
                if a > z:
                    continue
                ends = [a-d, z-d]
                if d:
                    ends.extend([a+d, z+d])
            masks = [select(u) for u in ends]
            stats[lam, "orbits"] += 1
            stats[lam, "short orbits"] += len(ends) == 2
            stats[lam, "singleton"] += sum(bool(m) for m in masks) == 1
            for m in masks:
                answer ^= m
    return answer


def rows():
    limit = 2**15
    counters = {lam: direct_counts(4*lam, limit) for lam in (1, 3)}
    stats = Counter()
    for b in range(1, 4):
        R = 3**b
        cases = Counter()
        example = None
        for A in range(8, limit, 16):
            if A % (R*R) != 1:
                continue
            answer = 0
            for u in range(R, isqrt((A-1)//3)+1, 2*R):
                n = A-3*u*u
                for pairs in counters.values():
                    assert pairs[n] % 2 == bit(n)
                if bit(n):
                    answer ^= 1 | (2*(2*n > A))
                cases["positions"] += 1
            for lam in (1, 3):
                assert orbits(A, R, lam, stats) == answer
            lower = gaussian_descent(A)
            if b == 1:
                assert lower == answer % 2
            if A == 568 and b == 2:
                assert lower == 0 and answer == 3
                assert A-3*9**2 == 13*5**2
                assert all(541 % j for j in range(2, isqrt(541)+1))
            cases["centers"] += 1
            cases["odd"] += answer % 2
            cases["cut odd"] += answer >> 1
            cases["changed at cut"] += answer in (1, 2)
            cases["changed from first depth"] += lower != answer % 2
            if answer % 2 and example is None:
                example = (A, lower, answer)
        print("Depth, census, first odd (A, first depth, mask)", b, dict(cases), example)
    print("Orbits", dict(stats))


def singular_lines(lam):
    counts = []
    for R in (3, 9, 27, 81):
        solutions = [(x, z) for x in range(R) for z in range(R)
                     if (x*x+4*lam*z*z-1) % R == 0]
        assert len(solutions) == (2*R if lam == 3 else 4*R//3)
        # Projective lines, with a unit first or a unit second coefficient.
        lines = [(1, v) for v in range(R)]+[(v, 1) for v in range(0, R, 3)]
        for r, s in lines:
            assert sum((r*x+s*z) % R == 0 for x, z in solutions) <= 2
        counts.append((R, len(solutions), len(lines)))
    print("Ternary powers", lam, counts)


def normals(c, m, q):
    # One primitive isotropic direction suffices for a higher-power check.
    for z in range(m):
        for u in range(m):
            if (1+c*z*z+3*u*u) % m == 0:
                yield (1, c*z, 3*u)
                if m > q:
                    return
    if m == q:
        for u in range(m):
            if (c+3*u*u) % m == 0:
                yield (0, c, 3*u)


def planes(lam):
    c = 4*lam
    checked = Counter()
    for q, m in ((5, 5), (7, 7), (11, 11), (13, 13), (5, 25), (7, 49), (5, 125)):
        norms = Counter((x*x+c*z*z) % m for x in range(m) for z in range(m))
        symbol = 1 if pow(-c, (q-1)//2, q) == 1 else -1
        expected = (q-symbol)*m//q
        assert all(norms[n] == expected for n in range(m) if n % q)
        shell = [sum(norms[(A-3*u*u) % m] for u in range(m) if (A-3*u*u) % q)
                 for A in range(m)]
        checked["shells"] += m
        directions = list(normals(c, m, q))
        assert len(directions) == (q+1 if q == m else 1)
        for dx, dz, du in directions:
            values, kept = Counter(), Counter()
            inv = pow(dx or dz, -1, m)
            free = dz if dx else dx
            for v, u in product(range(m), repeat=2):
                pivot = -inv*(free*v+du*u) % m
                x, z = (pivot, v) if dx else (v, pivot)
                n = x*x+c*z*z
                A = (n+3*u*u) % m
                values[A] += 1
                if n % q:
                    kept[A] += 1
            coefficient = next(a for a in values if a % q)
            squares = Counter(coefficient*t*t % m for t in range(m))
            assert values == {a: m*count for a, count in squares.items()}
            for A in range(m):
                if A % q:
                    assert m*kept[A]**2 <= (1 if q > 7 else 4)*shell[A]**2
                else:
                    assert m*(q-1)**4*kept[A]**2 <= q**4*shell[A]**2
                checked["plane answers"] += 1
            checked["directions"] += 1
    print("Odd primes", lam, dict(checked))


def dyadic(lam):
    row_count = 0
    for x, z, d in product(range(4), repeat=3):
        if (x % 2 == z % 2 == d % 2 == 0) or (3*x*x+(3//lam)*z*z+d*d) % 4:
            continue
        assert (x*(lam == 1)+z+d*(lam == 3)) % 2
        row_count += 1
    print("Dyadic primitive rows", lam, row_count)


if __name__ == "__main__":
    rows()
    for model in (1, 3):
        dyadic(model)
        singular_lines(model)
        planes(model)
