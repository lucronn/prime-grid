"""Independent root, carry-box and rotation checks for the mixed-digit solver."""

from collections import Counter
from itertools import product
from math import gcd
from random import Random

from cubic_lift import centered, pool
from character import jacobi
from root_mixed import BinomialField, DigitSolver, arguments, patterns
from root_radix import carry_vector, terms
from structure import primes_through


def reference_mul(a, b, p, constant):
    # Direct multiplication followed by polynomial long division.
    size = len(a)
    coefficients = [0]*(2*size-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            coefficients[i+j] += x*y
    for i in reversed(range(size, len(coefficients))):
        coefficients[i-size] += constant*coefficients.pop()
    return tuple(x % p for x in coefficients)


def norm(a, p, constant):
    while len(a) > 1:
        other = tuple(x if j % 2 == 0 else -x for j, x in enumerate(a))
        values = reference_mul(a, other, p, constant)
        assert not any(values[1::2])
        a = values[::2]
    return a[0]


def field_checks():
    rng = Random(20261216)
    counts = Counter()
    for p in (5, 13, 17, 29):
        constant = next(i for i in range(2, p) if jacobi(i, p) == -1)
        for degree in (2, 4, 8, 16):
            field = BinomialField(p, degree, constant, counts)
            if p == 5 and degree <= 4:
                values = list(product(range(p), repeat=degree))
                squares = {reference_mul(v, v, p, constant) for v in values}
            else:
                values = [tuple(rng.randrange(p) for _ in range(degree)) for _ in range(6)]
                squares = None
                values.extend([reference_mul(v, v, p, constant) for v in values])
            for v in values:
                root = field.square_root(v)
                assert (root is None) == (jacobi(norm(v, p, constant), p) == -1)
                if squares is not None:
                    assert (root is not None) == (v in squares)
                    counts["exhaustive"] += 1
                if root is not None:
                    assert reference_mul(root, root, p, constant) == v
                for step in field.actions:
                    assert field.power(v, p**step) == field.frobenius(v, step)
                    counts["action checks"] += 1
                counts["values"] += 1
    print("field checks", dict(counts))


def digit_checks():
    counts = Counter()
    primes = [p for p in primes_through(509) if p >= 17]
    for candidate, (n, k) in pool().items():
        source = arguments(candidate, primes, counts)
        for _ in range(5):
            ell = next(source)
            d = ell*jacobi(ell, candidate)
            for degree in (2, 4):
                solver = DigitSolver(n, k, d, degree, 1, counts)
                digits = list(terms(n, degree, (-1, 0, 1)))
                witnesses = {}
                for x, a in digits:
                    for y, b in digits:
                        counts["literal pairs"] += 1
                        if (x*x-d*y*y) % candidate or gcd(y, candidate) != 1:
                            continue
                        key = tuple(carry_vector(n, k, d, a, b))
                        witnesses.setdefault(key, set()).add((a, b))
                for key in witnesses.keys() | set(patterns(degree)):
                    result = solver.solve(key)
                    counts["compared"] += 1
                    assert bool(result) == (key in witnesses)
                    if result:
                        a, b = result
                        assert witnesses[key] == {(tuple(s*x for x in a), tuple(t*x for x in b))
                                                  for s, t in product((1, -1), repeat=2)}
                        counts["classes"] += 1
    # At ell=5 the allowed centered interval is [-2,2]. The next digit
    # aliases -2 with 3 in the first slot while the second slot is fixed.
    assert (3-(-2)) % 5 == 0
    assert (3, 1) != (2, -1)
    print("exact digit controls", dict(counts))


def rotation():
    counts = Counter()
    for n, k, p in ((7, 10, 17), (9, 7, 13), (11, 13, 29), (17, 7, 1013)):
        c = k << n
        if jacobi(c, p) != -1:
            lower = 1000 if n == 17 else 5
            p = next(v for v in primes_through(lower+100) if v >= lower and v % 4 == 1
                     and jacobi(c, v) == -1)
        for m in (4, 8, 16):
            field = BinomialField(p, m, pow(c, -1, p), counts)
            shifts = [j*n//m for j in range(m)]
            cache = {}
            leading = {}
            for row in patterns(m):
                i = next(t for t, x in enumerate(row) if abs(x) == 2)
                j = next(t for t, x in enumerate(row) if abs(x) == 1)
                r = j-i
                l = (i-1)//2
                delta = shifts[i]-2*shifts[l]-shifts[1]
                assert 0 <= delta <= 2
                w = shifts[j]-shifts[i]-1
                key = (r, w, row[j]*row[i]//2)
                offset = row[i]//2*(1 << delta)
                # Base radicand is (1-z)(1+rho*z^r)*T_1/k, z=alpha^-1.
                if key not in cache:
                    v = [0]*m
                    rho = key[-1]*pow(2, w, p)
                    for index, value in ((0, 1), (1, -1), (r, rho), (r+1, -rho)):
                        wrap, slot = divmod(index, m)
                        v[slot] += value*pow(c, -wrap, p)
                    v = tuple(x*pow(k, -1, p)*(1 << shifts[1]) % p for x in v)
                    cache[key] = field.square_root(v)
                    counts["rotation groups"] += 1
                seam = (*row, k*row[0])
                positions = [x << s for x, s in zip(seam, shifts+[n])]
                literal = tuple((y-x)*pow(2*k, -1, p) % p
                                for x, y in zip(positions, positions[1:]))
                base = cache[key]
                direct = field.square_root(literal)
                assert (base is None) == (direct is None)
                if base is not None:
                    shift = 0 if jacobi(offset, p) == 1 else m//2
                    scalar = offset*(c if shift else 1) % p
                    root = next(x for x in range(p) if x*x % p == scalar)
                    rotated = [0]*m
                    for pos, value in enumerate(base):
                        wrap, slot = divmod(pos+shift+l, m)
                        rotated[slot] = value*root*(1 << shifts[l])*pow(c, -wrap, p) % p
                    assert tuple(rotated) in (direct, tuple(-x % p for x in direct))
                    counts["rotated"] += 1
                    if p > 16*k:
                        # Multiplication by f/u_l moves digit l to slot zero.
                        f = 1 << ((delta % 2+2-delta)//2)
                        first = centered(direct[l]*f*pow(2, -shifts[l], p), p)
                        group = key, row[i], delta % 2
                        assert leading.setdefault(group, abs(first)) == abs(first)
                        counts["normalized"] += 1
                        if abs(first) > 8*k:
                            assert abs(centered(direct[l]*pow(2, -shifts[l], p), p)) > 2
                            counts["one digit rejects"] += 1
                counts["patterns"] += 1
            counts["normalized groups"] += len(leading)
            counts["excluded groups"] += sum(value > 8*k for value in leading.values())
    print("rotation", dict(counts))


def wide():
    counts = Counter()
    primes = [p for p in primes_through(509) if p >= 17]
    for candidate, (n, k) in pool().items():
        source = arguments(candidate, primes, counts)
        for _ in range(5):
            ell = next(source)
            d = ell*jacobi(ell, candidate)
            reached = False
            for m in (2, 4):
                solver = DigitSolver(n, k, d, m, ell//2, counts)
                for row in patterns(m):
                    if solver.solve(row):
                        reached = True
            counts["served"] += reached
    print("wide box", dict(counts))
    counts = Counter()
    examples = {}
    for n, k in product((3, 5, 7, 9, 11, 13), range(1, 32, 3)):
        candidate = (k << n)-1
        for ell in arguments(candidate, primes_through(97), counts):
            d = ell*jacobi(ell, candidate)
            for m in (2, 4):
                if m > n:
                    continue
                solver = DigitSolver(n, k, d, m, ell//2, counts)
                for row in patterns(m):
                    result = solver.solve(row)
                    if result:
                        counts["degree "+str(m)] += 1
                        examples.setdefault((m, d < 0), (n, k, d, row, result))
    print("extra", dict(counts), examples)


if __name__ == "__main__":
    field_checks()
    digit_checks()
    rotation()
    wide()
