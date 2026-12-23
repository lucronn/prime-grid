"""Independent finite enumerations for common multipliers, digit pairs and dual boxes."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, prod
from random import Random

from character import jacobi
from root_adaptive import compressed, reduce_pairs, weight_at
from root_adaptive_filter import filtered
from root_mixed import DigitSolver
from root_radix import terms
from root_scale import (carry_slopes, lifted_basis, pair_search, projective_search,
                        scale_search, seam_weight, volume_bounds)
from root_scale_lattice import box, dual_box, graph, lower_count, reduce_basis
from structure import primes_through


def determinant(rows):
    """Rational elimination independent of the Gram updates."""
    work = [list(map(Fraction, row)) for row in rows]
    size = len(rows)
    for j in range(size):
        pivot = next(i for i in range(j, size) if work[i][j])
        work[j], work[pivot] = work[pivot], work[j]
        for i in range(j+1, size):
            ratio = work[i][j]/work[j][j]
            if ratio:
                work[i] = [x-ratio*y for x, y in zip(work[i], work[j])]
    return abs(prod(row[i] for i, row in enumerate(work)))


def symmetric(x, p):
    return (x+p//2) % p-p//2


def boxes():
    rng = Random(20261216)
    counts = Counter()
    for p in primes_through(97)[2:]:
        for length in range(2, 9):
            slopes = [1]+[rng.randrange(p) for _ in range(length-1)]
            bounds = [rng.randint(1, p//2) for _ in slopes]
            expected = []
            for x in range(-bounds[0], bounds[0]+1):
                word = tuple(symmetric(x*c, p) for c in slopes)
                if all(abs(v) <= b for v, b in zip(word, bounds)):
                    expected.append(word)
            rows = graph(slopes[1:], p)
            reduced, _, _ = reduce_basis(rows, counts)
            assert determinant(reduced) == p**(length-1)
            assert all(all((y-c*row[0]) % p == 0 for y, c in zip(row, slopes)) for row in reduced)
            assert sorted(box(rows, bounds, counts)) == expected
            assert sorted(dual_box(slopes, p, bounds, counts)) == expected
            assert (len(expected)-1)//2 >= lower_count(bounds[0], bounds[1:], p)
            counts["literal boxes"] += 1
            counts["nonzero"] += len(expected)-1
    slopes, bounds = [1, 2, 0], [2, 4, 1]
    for result in (box(graph(slopes[1:], 11), bounds, counts),
                   dual_box(slopes, 11, bounds, counts)):
        assert sorted(result) == [(x, 2*x, 0) for x in range(-2, 3)]
    assert box(graph([2, 0], 11), bounds, counts, 1) is None
    assert dual_box(slopes, 11, bounds, counts, 1) is None
    print("box audit", dict(counts))


def pairs():
    counts = Counter()
    for p in primes_through(97):
        if p % 4 != 1:
            continue
        nonresidue = next(x for x in range(2, p) if jacobi(x, p) == -1)
        digit = min(5, p//2)
        for m in (4, 8, 16):
            n = 3*m+1
            k = 4 if m == 8 else 1
            for t in (0, m//2-1, m-1):
                h = 1 if m == 4 else 2
                weight = weight_at(n, k, m, t, h)
                slopes = carry_slopes(n, k, m, t, h, p)
                bounds = [p//2-j % (p//2) for j in range(2*h)]
                expected = []
                for a, b in product(range(1, digit+1), range(-digit, digit+1)):
                    if (a+b*weight) % p:
                        continue
                    _, word = compressed(n, k, m, t, h, a, b, p)
                    if all(abs(y) <= r for y, r in zip(word.values(), bounds)):
                        expected.append((a, b))
                before = counts["box points"]
                assert pair_search(weight, digit, slopes, p, bounds, counts) == expected
                triples, words = volume_bounds(digit, bounds, p)
                assert counts["box points"]-before-1 >= triples
                actual_words = sum(all(abs(symmetric(c*x, p)) <= b for c, b in zip(slopes, bounds))
                                   for x in range(1, p))
                assert actual_words >= words
                assert projective_search(weight, digit, slopes, p, bounds, nonresidue, counts) == expected
                rows = lifted_basis(weight, slopes, p)
                reduced, _, _ = reduce_basis(rows, counts)
                assert determinant(reduced) == p**(3+2*h)
                for x, y, z, *row in reduced:
                    assert (y+weight*z) % p == (x+2*weight*y+weight**2*z) % (p*p) == 0
                    assert all((v-c*x) % p == 0 for v, c in zip(row, slopes))
                (a, b), _ = reduce_pairs(weight, p)
                direct = []
                for s in range(1, 9):
                    _, word = compressed(n, k, m, t, h, s*a, s*b, p)
                    if all(abs(y) <= r for y, r in zip(word.values(), bounds)):
                        direct.append(s)
                assert scale_search(a, 8, slopes, p, bounds, counts) == direct
                counts["profiles"] += 1
                counts["pairs"] += len(expected)
                counts["scales"] += len(direct)
    print("pair audit", dict(counts))


def weights():
    checks = 0
    for m, k in product((4, 8, 16, 32), (1, 4, 7)):
        for n in range(3*m+1, 4*m, 2):
            for r in range(m):
                total = 0
                for i in range(m):
                    j = (r-i) % m
                    delta = (i+j)*n//m-i*n//m-j*n//m
                    total += 2**(1-delta)*(k if i+j < m else 1)
                if r == m-1:
                    total //= k
                assert total == seam_weight(n, m, r, k)
                checks += 1
    print("folded weights", checks)


def dense_controls():
    counts = Counter()
    trial = [p for p in primes_through(97) if p % 4 == 1]
    value = 2**31-1
    for d, a, b, limit in ((-12941, 13, 101, 4), (2238749, 29, 17490, 8)):
        p = abs(d)
        slopes = carry_slopes(31, 1, 4, 0, 1, p)
        assert scale_search(a, 8, slopes, p, [p//2]*2, counts) == list(range(1, 9))
        solver = DigitSolver(31, 1, d, 4, limit, counts)
        requests = {((a+128*b)*s)**2 % value: s for s in range(1, 9)}
        assert len(requests) == 8
        found = Counter()
        for den, digits in terms(31, 4, range(-limit, limit+1)):
            counts["denominators"] += 1
            s = requests.get(d*den**2 % value)
            if s and gcd(den, value) == 1:
                found[s] += 1
        recovered = [s for s in range(1, 9) if filtered(solver, trial, 0, s*a, s*b, counts)]
        assert recovered == sorted(found) and found == {3 if d < 0 else 1: 2}
        print("dense control", d, dict(found))
    print("denominator audit", dict(counts))


if __name__ == "__main__":
    boxes()
    pairs()
    weights()
    dense_controls()
