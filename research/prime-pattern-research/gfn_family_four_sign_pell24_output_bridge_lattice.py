"""Independent four-product check on the two Pell bridge census files.

Python 3.12+, standard library. Pass the pair file, then the triple file.
The eleven output columns match the default C++ four-product checker.
Each 4 means at most four products. Each 5 means five are required.

Search the integer normals to each particular target in its own field.
Four independent box words have squared lengths <= 10, so their vector
of complementary minors has squared length <= 10,000 by Hadamard. Rank
four survives mod q. Any smaller independent set extends with unit words.
Thus some primitive normal h in that ball must annihilate the target
mod q and at least four independent admissible words over the integers.
Conversely those words span the kernel of h over the field, certifying
the target. This test uses neither a precomputed catalog nor a rational
lift of the four-product target.
"""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod, sumprod
from pathlib import Path
import sys


SOURCES = (2070, 2067, 2049, 2015, 2010)
FIELDS = (2105, 2102, 2097, 2090, 2084, 2081)
NORM_LIMIT = 10_000


def box_words():
    # Five nonzero units exceed the signed word budget. A coefficient
    # of magnitude four can occur only on an imprimitive single axis.
    words = []
    for row in product(range(-3, 4), repeat=5):
        if row > (0,)*5 and gcd(*row) == 1 and sumprod(map(abs, row), SOURCES) <= 8191:
            words.append(row)
    assert len(words) == 225 and max(sumprod(w, w) for w in words) == 10
    return words


def has_four_words(normal, words):
    """Fraction-free elimination on all box words perpendicular to normal."""
    pivots = {}
    for row in words:
        if sumprod(row, normal):
            continue
        for i, pivot in pivots.items():
            if row[i]:
                row = [pivot[i]*x-row[i]*y for x, y in zip(row, pivot, strict=True)]
        if any(row):
            column = next(i for i, x in enumerate(row) if x)
            pivots[column] = row
            if len(pivots) == 4:
                return True
    return False


def normal_basis(target, q):
    """Solve for the first coordinate, leaving four free integer coordinates."""
    basis = [[q, 0, 0, 0, 0]]
    inverse = pow(target[0], -1, q)
    for i in range(1, 5):
        row = [-target[i]*inverse % q, 0, 0, 0, 0]
        row[i] = 1
        basis.append(row)

    # Sort and subtract integer multiples to shorten the enumeration.
    # Each replacement strictly decreases the sum of squared lengths
    # and preserves the entire lattice regardless of the final shape.
    changed = True
    while changed:
        changed = False
        basis.sort(key=lambda row: sumprod(row, row))
        for j in range(1, 5):
            for i in range(j-1, -1, -1):
                length = sumprod(basis[i], basis[i])
                projection = sumprod(basis[i], basis[j])
                if 2*abs(projection) > length:
                    nearest = (2*projection+length)//(2*length)
                    basis[j] = [x-nearest*y for x, y in zip(basis[j], basis[i], strict=True)]
                    changed = True
    assert all(sumprod(target, row) % q == 0 for row in basis)
    return basis


def orthogonalize(basis):
    """Exact Gram–Schmidt lengths squared and lower triangular coefficients."""
    directions, lengths, coefficients = [], [], []
    for row in basis:
        weights = [Fraction(sumprod(row, u), size)
                   for u, size in zip(directions, lengths, strict=True)]
        for weight, direction in zip(weights, directions, strict=True):
            row = [x-weight*y for x, y in zip(row, direction, strict=True)]
        directions.append(row)
        lengths.append(sumprod(row, row))
        coefficients.append(weights)
    return lengths, coefficients


def normals(target, q):
    basis = normal_basis(target, q)
    lengths, weights = orthogonalize(basis)
    assert prod(lengths) == q*q
    columns = list(zip(*basis, strict=True))
    coefficients = [0]*5

    def visit(j, remaining):
        # After fixing the later coefficients, the next squared cost
        # is lengths[j] * (coefficient - center)^2. Clear the denominator
        # before integer square root to keep exact endpoints.
        center = -sum((weights[i][j]*coefficients[i] for i in range(j+1, 5)), Fraction())
        num, den = center.numerator, center.denominator
        radius = isqrt(remaining*den*den//lengths[j])
        lower = -((radius-num)//den)
        upper = (radius+num)//den
        for value in sorted(range(lower, upper+1), key=lambda x: abs(den*x-num)):
            coefficients[j] = value
            if j:
                yield from visit(j-1, remaining-lengths[j]*(value-center)**2)
            elif coefficients > [0]*5 and gcd(*coefficients) == 1:
                # A primitive normal must have primitive coefficients
                # in any integral basis. Either orientation suffices.
                h = tuple(sumprod(column, coefficients) for column in columns)
                assert sumprod(h, h) <= NORM_LIMIT and sumprod(h, target) % q == 0
                yield h

    yield from visit(4, NORM_LIMIT)


def witness(kappa, t, words):
    q = 1+(t << 19)
    target = [k*pow(t-p, -1, q) % q for k, p in zip(kappa, SOURCES, strict=True)]
    return next((h for h in normals(target, q) if has_four_words(h, words)), None)


def read(path, count):
    rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()]
    assert len(rows) == len(set(rows)) == count
    assert all(len(k) == 5 and min(k) > 0 and sum(k) <= 2235 and gcd(*k) == 1 for k in rows)
    return rows


def check(rows, words):
    counts = Counter()
    for kappa in rows:
        hits = tuple(t for t in FIELDS if witness(kappa, t, words) is not None)
        counts[hits] += 1
        print(*kappa, *(4 if t in hits else 5 for t in FIELDS))
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pairs", type=Path)
    parser.add_argument("triples", type=Path)
    args = parser.parse_args()
    pairs, triples = read(args.pairs, 106), read(args.triples, 42)
    assert set(pairs).isdisjoint(triples)
    for t in FIELDS:
        q = 1+(t << 19)
        assert all(q % d for d in range(2, isqrt(q)+1))
    words = box_words()
    pair_counts = check(pairs, words)
    triple_counts = check(triples, words)
    assert pair_counts == {
        (2105, 2081): 52, (2105, 2084): 22, (2105, 2097): 9, (2105, 2090): 9,
        (2105, 2097, 2081): 11, (2105, 2084, 2081): 2, (2105, 2090, 2084): 1,
    }
    assert triple_counts == {(2105, 2097, 2081): 38, (2105, 2097, 2090, 2081): 4}
    print("Fields admitting at most four products, pairs", dict(pair_counts), file=sys.stderr)
    print("Fields admitting at most four products, triples", dict(triple_counts), file=sys.stderr)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
