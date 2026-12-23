"""Consecutive chirp ranks and the adaptive shifted-minor obstruction."""

from collections import Counter
from itertools import permutations
from math import factorial, prod
from random import Random

from binomial_rank import rank
from dyadic import N_BITS
from signed_root import factors
from structure import strong_prime_check


def field(n):
    p = next(k*n+1 for k in range(2, 200, 2) if k*n > 13 and strong_prime_check(k*n+1))
    divisors = [q for q, _ in factors(n)]
    for a in range(2, p):
        root = pow(a, (p-1)//n, p)
        if all(pow(root, n//q, p) != 1 for q in divisors):
            assert pow(root, n, p) == 1
            return p, root
    raise AssertionError("missing primitive root")


def entry(n, x, y):
    m = (n+1)//3
    return int(m <= x*y % n < 2*m)


def intervals():
    rng = Random(20261217)
    counts = Counter()
    for n in (5, 11, 17, 23, 35, 65, 77, 143, 257):
        p, root = field(n)
        for width in range(1, 6):
            for mode in range(4):
                phases = [(rng.randrange(n), rng.randrange(n)) for _ in range(width)]
                if mode == 1:
                    phases = [(0, b) for _, b in phases]
                if mode == 2:
                    phases = [(a % 2, b) for a, b in phases]
                if mode == 3 and width > 1:
                    phases[-1] = phases[0]
                rows = [[pow(root, (a*x*x+b*x) % n, p) for a, b in phases] for x in range(n)]
                r = rank(rows, p)
                length = min(n, sum(factorial(j) for j in range(1, r+1)))
                if len({a for a, b in phases}) == 1:
                    length = r
                twice = rows+rows
                for start in range(n):
                    assert rank(twice[start:start+length], p) == r
                    if r > 1 and rank(twice[start:start+r], p) < r:
                        counts["short failures"] += 1
                    counts["intervals"] += 1
                counts["dependent"] += r < width
                counts["systems"] += 1
        size = max(x for x in range(1, n) if 3*x*x < n)
        columns = [(n+3*x-1)//(3*x) for x in range(1, size+1)]
        matrix = [[entry(n, x, y) for y in columns] for x in range(1, size+1)]
        assert rank(matrix, 3) == size
        counts["jumps"] += size
    print("chirps", dict(counts))


def det(rows, p):
    total = 0
    for permutation in permutations(range(len(rows))):
        inversions = sum(i > j for k, i in enumerate(permutation) for j in permutation[k+1:])
        total += (-1)**inversions*prod(row[j] for row, j in zip(rows, permutation))
    return total % p


def shifted_minor(n, p, root, step, x, phases, column):
    rows = []
    for j in range(len(phases)+1):
        z = x-j*step
        row = [pow(root, (a*(z*z-x*x)+b*(z-x)) % n, p) for a, b in phases]
        rows.append(row+[column(z) % p])
    return det(rows, p)


def planted():
    # The second phase coincides with the first for even y. The third
    # then forces the first top cofactor at the jump to vanish.
    n = 19607
    p, root = field(n)
    s, step = 3, 7
    bound = (s+1)*step
    size = bound+1
    assert n > max(3*step*size*(size+1), 3*size*(s*step+1))
    columns = {}
    points = []
    counts = Counter()
    for y in range(1, size+1):
        first = (n+3*y-1)//(3*y)
        phases = [(0, 0), (0, y % 2*(y*y+2)), (1, 3*step-2*first)]
        basis = list(dict.fromkeys(phases))
        columns[y] = phases, basis
        for x in range(first, first+step):
            top = shifted_minor(n, p, root, step, x, basis, lambda z: int(z == x))
            if top:
                assert y % 2 or x > first
                points.append(x)
                counts["delayed"] += x > first
                counts[len(basis)] += 1
                break
        else:
            raise AssertionError("zero cofactor over a full window")
    triangle, errors = [], []
    for x in points:
        target_row, error_row = [], []
        for y, (phases, basis) in columns.items():
            def error(z):
                return (z**3-z+4)*(y*y+1)

            def planted_column(z):
                return error(z)+sum((y+i)*pow(root, (a*z*z+b*z) % n, p)
                                    for i, (a, b) in enumerate(phases))

            def minor(column):
                return shifted_minor(n, p, root, step, x, basis, column)

            target_row.append(minor(lambda z: entry(n, z, y)))
            error_row.append(minor(planted_column))
            assert error_row[-1] == minor(error)
        triangle.append(target_row)
        errors.append(error_row)
    assert all(row[i] and not any(row[:i]) for i, row in enumerate(triangle))
    actual = rank(triangle, p)
    residual = rank(errors, p)
    assert actual == size and residual <= bound
    print("adaptive minors, n, field, target, planted, ceiling", n, p, actual, residual,
          bound, dict(counts))


def target():
    # U <= (s+1)^s or U <= (1+s(s+1)/2)^(g-1) after removing one curvature.
    for s, g, bits in ((4_800_000, 4_800_000, 23*4_800_000),
                       (2**64, 865_000, 128*865_000)):
        assert min(s*s.bit_length(), (g-1)*(s*(s+1)//2).bit_length()) <= bits
        # R <= 2^64, s+1 < 2^65, Y+1 < 2^(bits+130).
        assert 3*bits+262 < N_BITS
        print("phase count, curvature count, sufficient bits", s, g, 3*bits+262)


if __name__ == "__main__":
    intervals()
    planted()
    target()
