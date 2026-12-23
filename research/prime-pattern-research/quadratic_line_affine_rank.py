"""Rank of offset tables for one sampled affine matrix and every address subset."""

from collections import Counter
from itertools import product
from random import Random

import numpy as np

from quadratic_line_bch import linear
from quadratic_line_cartier import ideal_points
from quadratic_line_cubes import INDEX_BITS
from quadratic_line_fourth import even_lines
from smooth import row_rank


def rank(bits, rows, cols):
    mask = (1 << rows)-1
    return row_rank([(bits >> i) & mask for i in range(0, rows*cols, rows)])


def small_tables():
    indices = np.arange(8)
    flags = (np.arange(256)[:, None] >> indices) & 1
    ranks = np.array([rank(i, 4, 2) for i in range(256)])
    shifts = np.stack([flags[:, indices ^ u] @ (1 << indices) for u in indices], axis=1)
    assert np.array_equal(ranks[shifts], np.broadcast_to(ranks[:, None], shifts.shape))
    return ranks, shifts


def bad_fibers(ranks, shifts):
    stats = Counter()
    for h in range(256):
        shifted = ranks[shifts ^ h]
        for threshold in range(3):
            bad = shifted <= threshold
            count = bad.sum(axis=1)
            assert np.all((ranks-4*threshold)*count <= 8)
            stats["thresholds"] += len(count)
            stats["tight"] += np.count_nonzero((ranks-4*threshold)*count == 8)
            if threshold:
                continue
            for g in np.flatnonzero(count):
                fiber = bad[g].reshape(2, 4)
                fixed = int(fiber.sum(axis=1).argmax())
                points = np.flatnonzero(fiber[fixed])
                dimension = row_rank([int(v ^ points[0]) for v in points])
                assert ranks[g] <= 1 << (2-dimension)
                stats["nonempty zero fibers"] += 1
    # The identity has a full-rank translation orbit with many low-rank hits at t=1.
    size = 16
    identity = sum(1 << ((size+1)*i) for i in range(size))
    assert rank(identity, size, size) == size
    bad = 0
    for row, col in product(range(size), repeat=2):
        shifted = sum(1 << ((i ^ row)+size*(i ^ col)) for i in range(size))
        difference = identity ^ 1 ^ shifted
        bad += rank(difference, size, size) <= 1
    assert bad == size
    print("Fiber controls, nonzero threshold hits", dict(stats), bad)


def subsets(mask):
    child = mask
    while True:
        yield child
        if child == 0:
            return
        child = (child-1) & mask


def pivot_controls(shifts):
    polynomials = []
    for table in range(256):
        polynomial = 0
        for support in range(8):
            coefficient = sum(table >> i & 1 for i in subsets(support)) % 2
            polynomial |= coefficient << support
        polynomials.append(polynomial)
    checks = strict = 0
    for i, j in product(range(256), repeat=2):
        a, b = polynomials[i], polynomials[j]
        if a.bit_length() == b.bit_length():
            b ^= a
        pivots = [v.bit_length()-1 for v in (a, b) if v]
        assert len(pivots) == row_rank([i, j])
        for step in (1, 2, 4):
            actual = row_rank([x ^ int(shifts[x, step]) for x in (i, j)])
            lower = sum(bool(v & step) for v in pivots)
            assert actual >= lower
            strict += actual > lower
            checks += 1
    assert strict
    print("Derivative pivot checks, strict cases", checks, strict)


def multipliers(k):
    """Pick a smallest-degree term after translating the variables by one."""
    n = 1 << k
    result = {}
    mistakes = 0
    for mask in range(1, 1 << n):
        coefficients = 0
        for point in range(n):
            if mask >> point & 1:
                for monomial in subsets(point):
                    coefficients ^= 1 << monomial
        support = [i for i in range(n) if coefficients >> i & 1]
        chosen = min(support, key=int.bit_count)
        complement = (n-1) ^ chosen
        result[mask] = list(subsets(complement))
        for term in support:
            product_mask = 0
            rest = (n-1) ^ term
            for j in support:
                if not j & rest:
                    product_mask ^= 1 << (j | rest)
            if term == chosen:
                assert product_mask == 1 << (n-1)
            mistakes += product_mask != 1 << (n-1)
    assert mistakes
    print("Address bits, formal subsets, failures on arbitrary terms", k, len(result), mistakes)
    return result


def miniature_law(ranks, shifts):
    multipliers(3)
    inverse = multipliers(2)
    full = [0, 1, 2, 3]
    stats = Counter()
    for u, v in product(range(8), repeat=2):
        offsets = np.array([0, u, v, u ^ v])
        whole = np.bitwise_xor.reduce(shifts[:, offsets], axis=1)
        stats["nonzero full"] += np.count_nonzero(whole)
        stats["lost ranks"] += np.count_nonzero(ranks[whole] < ranks)
        for mask, multiplier in inverse.items():
            support = [j for j in full if mask >> j & 1]
            query = np.bitwise_xor.reduce(shifts[:, offsets[support]], axis=1)
            recovered = np.bitwise_xor.reduce(shifts[query][:, offsets[multiplier]], axis=1)
            assert np.array_equal(whole, recovered)
            assert np.all(ranks[whole] <= len(multiplier)*ranks[query])
            if len(support) % 2:
                source = np.bitwise_xor.reduce(shifts[query][:, offsets[support]], axis=1)
                assert np.array_equal(source, np.arange(256))
                stats["odd inversions"] += len(query)
            stats["recoveries"] += len(query)
    assert stats["nonzero full"] and stats["lost ranks"]
    # The empty set always produces zero. Choosing the singleton anew at each offset
    # can also hide each one of the point mass while the fixed full sum is nonzero.
    for x in range(8):
        selected = int(x == 0)
        assert (x ^ selected) != 0
    assert (1 ^ 2 ^ 4 ^ 8) != 0
    print("Complete two-direction law", dict(stats))


def positive_lines():
    rng = Random(20261218)
    stats = Counter()
    for a, z, start, period in even_lines():
        bits = 0
        for x in range(period):
            norm = a*a-2*(z*(start+18*x))**2
            parity = sum(y % 2 for _, y in ideal_points(norm)) % 2
            bits |= parity << x
            stats["flags acquired"] += 1
        rows = 1 << ((period.bit_length()-1)//2)
        for _ in range(4):
            columns = [rng.randrange(period) for _ in range(3)]
            table = []
            for v in range(8):
                adjustment = linear(columns, v)
                table.append(sum(((bits >> (x ^ adjustment)) & 1) << x for x in range(period)))
            sums = [0]
            for word in table:
                sums.extend([word ^ past for past in sums])
            ranks = [rank(word, rows, period//rows) for word in sums]
            for mask in range(1, 256):
                assert ranks[-1] <= 8*ranks[mask]
                if mask.bit_count() % 2:
                    assert ranks[0] == 0 and ranks[1] <= mask.bit_count()*ranks[mask]
                stats["rank checks"] += 1
                stats["nonzero sums"] += bool(sums[mask])
            stats["positive full ranks"] += ranks[-1] > 0
    print("Previous positive lines", dict(stats))


def target():
    row_bits = 22*1_895_195
    assert row_bits < INDEX_BITS//2
    assert 6*row_bits < 2*2**27
    base = 1_339_972
    directions = 21
    full = base-27*directions
    simultaneous = full-directions
    failure = 3*sum(1 << (27*j) for j in range(directions))
    assert failure < 1 << (base-1_339_430)
    assert simultaneous > 1_339_300
    assert 8*320*10**9*366*86400 < 2**67
    print("Full rank, all nonempty subsets, one-pass year exponents",
          full, simultaneous, simultaneous-67)
    for loss, codimension in ((10, 480_000), (12, 1_075_000), (25, 1_339_408)):
        minimum = base-(directions-1)*loss
        assert row_bits*(2*loss+1) < (minimum-codimension)*(1 << loss)
        print("Loss, rank and inverse failure exponents",
              loss, base-directions*(loss+1), codimension-5)


if __name__ == "__main__":
    all_ranks, translations = small_tables()
    bad_fibers(all_ranks, translations)
    pivot_controls(translations)
    miniature_law(all_ranks, translations)
    positive_lines()
    target()

