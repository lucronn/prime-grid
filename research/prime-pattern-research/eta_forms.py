"""Compare imaginary quadratic form counts with local ideal factors."""

from collections import Counter
from itertools import combinations_with_replacement
from math import gcd, isqrt, prod

from character import jacobi
from overlap_check import factor
from structure import primes_through


def reduced_forms(d):
    """All proper reduced representatives, with d the negative discriminant."""
    for a in range(1, isqrt(-d//3)+1):
        for b in range(-a, a+1):
            c, rem = divmod(b*b-d, 4*a)
            if rem or c < a or gcd(a, b, c) != 1:
                continue
            if b < 0 and (b == -a or a == c):
                continue
            yield a, b, c


def points(n, d, forms):
    """Use one positive-Y sector per inverse pair, retaining unit multiplicity."""
    for a, b, c in forms:
        if b < 0:
            continue
        bound = 4*a*n
        for y in range(1, isqrt(bound//(-d))+1):
            square = bound+d*y*y
            root = isqrt(square)
            if root*root != square:
                continue
            assert root > 0  # q does not divide aN
            for x in (root,) if b in (0, a) else (root, -root):
                u, rem = divmod(x-b*y, 2*a)
                if not rem:
                    assert a*u*u+b*u*y+c*y*y == n
                    yield gcd(u, y) == 1


def ideal_counts(parts, d):
    """Count integral ideals and those divisible by no rational integer > 1."""
    ordinary = primitive = 1
    for p, e in parts:
        symbol = pow(d, (p-1)//2, p)
        assert symbol in (1, p-1)
        if symbol == 1:
            ordinary *= e+1
            primitive *= 2
        else:
            if e % 2:
                ordinary = 0
            primitive = 0
    assert ordinary % 2 == primitive % 2 == 0
    return ordinary//2, primitive//2


def check(values, fields):
    primes = primes_through(isqrt(max(values)))
    stats = Counter()
    for n in values:
        parts = factor(n, primes)
        assert n % 8 == 7 and all(p > 89 for p, _ in parts)
        half_tau = prod(e+1 for _, e in parts)//2
        stats["values"] += 1
        stats["primes"] += parts == [(n, 1)]
        stats["proper prime powers"] += len(parts) == 1 and parts[0][1] > 1
        for q, (d, forms) in fields.items():
            if jacobi(q, n) != -1:
                continue
            flags = list(points(n, d, forms))
            ordinary, primitive = ideal_counts(parts, d)
            units = 3 if q == 3 else 1
            assert (len(flags), sum(flags)) == (units*ordinary, units*primitive), (n, q)
            assert len(flags) % 2 == half_tau % 2, (n, q)
            assert sum(flags) % 2 == (len(parts) == 1), (n, q)
            stats["pairs"] += 1
            stats["q=3"] += q == 3
            stats["zero ordinary"] += ordinary == 0
            stats["multiple ordinary"] += ordinary > 1
            stats["imprimitive present"] += ordinary > primitive
            stats["ordinary points"] += len(flags)
            stats["primitive points"] += sum(flags)
    print(dict(stats))


def main():
    fields = {}
    for q in primes_through(89)[1:]:
        d = -q if q % 4 == 3 else -4*q
        forms = set(reduced_forms(d))
        for a, b, c in forms:
            assert (a == c) == (q == 3)
            if 0 < abs(b) < a:
                assert (a, -b, c) in forms
        fields[q] = d, forms
    print("fields, reduced forms", len(fields), sum(len(f) for _, f in fields.values()))
    check([n for n in range(7, 4096, 8) if all(n % q for q in fields)], fields)
    # The first sieve excludes every composite below 4096.
    larger = [p for p in primes_through(127) if p > 89]
    products = [prod(row) for size in (2, 3)
                for row in combinations_with_replacement(larger, size)]
    check([n for n in products if n % 8 == 7], fields)

    # Without the sieve, both inverse classes can have their only hits at Y=0.
    d, forms = fields[89]
    assert jacobi(89, 7) == -1 and {(7, -6, 14), (7, 6, 14)} <= forms
    assert not list(points(7, d, forms))
    assert ideal_counts([(7, 1)], d) == (1, 1)


if __name__ == "__main__":
    main()
