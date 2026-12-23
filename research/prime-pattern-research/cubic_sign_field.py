"""Frobenius witnesses and finite square-class certificates for shifted cubic periods."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod
from time import perf_counter

from character import jacobi
from cubic_lift import cubic, determinant, fields, matrix, roots
from cubic_pivot import conj, generator, sample, symbol
from cubic_resolvent import norm, product_eis, split_root
from cubic_sign import extract, signs
from structure import primes_through


def witness():
    m, x, y, labels = next(fields())
    assert m == 7
    tags = primes_through(257)[2:]
    for a in range(64):
        value = -cubic(a, 1, m, x)
        good = [q for q in tags if m*y % q and value % q == 0 and value % (q*q)]
        if good:
            break
    assert good and labels[good[0] % m] == 0
    seen = {}
    for p in primes_through(65535):
        if p % 24 != 7 or labels[p % m] != 0 or value*m*y % p == 0:
            continue
        w = split_root(p)
        codes = tuple(symbol(t, p, w) for t in (2, 3, 5, 7))
        key = (p % 840, jacobi(value, p), min(codes, tuple(-c % 3 for c in codes)))
        status, _ = extract(signs(a, p, m, x), p, m, x)
        if key in seen and seen[key][1] != status:
            print("witness m, x, y, a, norm, tag, key", m, x, y, a, value, good[0], key)
            for q, state in (seen[key], (p, status)):
                us = roots(q, m, x)
                row = tuple(jacobi(u-a, q) for u in us)
                assert len(us) == 3 and prod(row) == key[1]
                assert state == ("constant" if len(set(row)) == 1 else "mixed")
                print("witness p, roots, signs", q, us, row)
            return
        seen[key] = p, status
    raise AssertionError("no paired witness")


def insert(basis, row):
    while row:
        bit = (row & -row).bit_length()-1
        if bit not in basis:
            basis[bit] = row
            return
        row ^= basis[bit]


def kernel(basis):
    for col in range(16):
        if col in basis:
            continue
        row = 1 << col
        for bit in sorted(basis, reverse=True):
            if (row & basis[bit]).bit_count() % 2:
                row ^= 1 << bit
        assert all((row & other).bit_count() % 2 == 0 for other in basis.values())
        yield row


def sign_rows(us, squares):
    p = len(squares)
    vectors = [sum(squares[(u-a) % p] << (2*a) for a in range(8)) for u in us]
    for j in range(3):
        u, v, w = vectors[j:]+vectors[:j]
        yield (u ^ v) | ((v ^ w) << 1)


def certificate(m, x, y, primes, squares):
    assert x*x+3*y*y == 4*m
    split = good = 0
    basis = {}
    depth = None
    for i, p in enumerate(primes):
        if not m*y % p:
            continue
        good |= 1 << i
        slope = 3*m % p
        constant = m*x % p
        u = next((a for a in range(p) if (a*(a*a-slope)-constant) % p == 0), None)
        if u is None:
            continue
        split |= 1 << i
        if len(basis) == 16:
            continue
        # Orient by the same square root of the discriminant at every ideal.
        delta = 3*m*y*pow(u*u-m, -1, p) % p
        us = [u, (delta-u)*((p+1)//2) % p, (-delta-u)*((p+1)//2) % p]
        assert len(set(us)) == 3 and all(cubic(t, 1, m, x) % p == 0 for t in us)
        if min(us) < 8:
            continue
        for row in sign_rows(us, squares[p]):
            insert(basis, row)
        if len(basis) == 16:
            depth = p
    assert good ^ split and len(basis) % 2 == 0
    return good, split, depth, tuple(kernel(basis))


def bank_fields():
    fixed = [(1, 0)]
    for p in primes_through(163):
        if p % 3 == 1:
            a = generator(p, split_root(p))
            fixed.extend((a, conj(a)))
    assert len(fixed) == 37
    for _, _, d in sample()[:20]:
        for pivot in fixed:
            u = product_eis(d, pivot)
            yield norm(u), 2*u[0]-u[1], u[1]


def relation_square(m, x, y, relation):
    """Construct a numerator and denominator whose quotient squares to the relation."""
    def multiply(a, b):
        return tuple(sum(c*d for c, d in zip(row, b)) for row in matrix(a, m, x))

    conjugates = [(0, 1, 0)]
    for sign in (1, -1):
        conjugates.append((Q(-2*m*sign, y), Q(-y-sign*x, 2*y), Q(sign, y)))
    value = (1, 0, 0)
    for j in range(16):
        if relation & (1 << j):
            for a, b, c in conjugates[j % 2:j % 2+2]:
                value = multiply(value, (a-j//2, b, c))
    if value[1:] == (0, 0):
        rational = Q(value[0])
        return (rational >= 0 and isqrt(rational.numerator)**2 == rational.numerator
                and isqrt(rational.denominator)**2 == rational.denominator)
    rows = matrix(value, m, x)
    trace = sum(rows[i][i] for i in range(3))
    middle = sum(rows[i][i]*rows[j][j]-rows[i][j]*rows[j][i]
                 for i, j in combinations(range(3), 2))
    det = determinant(rows)
    assert all(a == int(a) for a in (trace, middle, det))
    trace, middle, det = map(int, (trace, middle, det))
    s = isqrt(det)
    assert s*s == det

    def quartic(t):
        return (t*t-trace)**2-8*t*s-4*middle

    limit = 3*(2*isqrt(m)+9)**relation.bit_count()
    for p in primes_through(509)[2:]:
        starts = [i for i in range(p) if quartic(i) % p == 0]
        if all((4*i*(i*i-trace)-8*s) % p for i in starts):
            break
    else:
        raise AssertionError("no simple reduction of the trace equation")
    for t in starts:
        modulus = p
        while modulus <= 2*limit:
            modulus *= p
            derivative = 4*t*(t*t-trace)-8*s
            t = (t-quartic(t)*pow(derivative, -1, modulus)) % modulus
        if t > limit:
            t -= modulus
        if quartic(t):
            continue
        a, b, c = value
        numerator = (t*a+s, t*b, t*c)
        denominator = (a+Q(t*t-trace, 2), b, c)
        if multiply(numerator, numerator) == multiply(value, multiply(denominator, denominator)):
            return True
    return False


def certificates():
    primes = primes_through(509)[2:]
    squares = {}
    for p in primes:
        table = [1]*p
        for a in range(p):
            table[a*a % p] = 0
        squares[p] = table
    for dataset in ("small", "bank"):
        start = perf_counter()
        forms = list(bank_fields()) if dataset == "bank" else [field[:3] for field in fields()]
        results = [certificate(*form, primes, squares) for form in forms]
        depths = [result[2] for result in results if result[2]]
        unresolved = [(i, j) for (i, (g, s, _, _)), (j, (h, t, _, _))
                      in combinations(enumerate(results), 2) if not g & h & (s ^ t)]
        print(dataset, "count, ranks, max full rank prime, undistinguished, seconds",
              len(forms), dict(Counter(16-len(r[3]) for r in results)),
              max(depths, default=None), len(unresolved), perf_counter()-start)
        missing = [(form, r[3]) for form, r in zip(forms, results) if r[3]]
        assert not unresolved
        if dataset == "bank":
            assert not missing and len(forms) == 740
        else:
            for form, relations in missing:
                for relation in relations:
                    assert relation_square(*form, relation), (form, relation)
            print("confirmed square basis size", sum(len(r) for _, r in missing))


if __name__ == "__main__":
    witness()
    certificates()
