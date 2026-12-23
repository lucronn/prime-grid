"""Check exact ranks and power reductions for marked-graph degree histograms."""

from functools import cache
from itertools import product
from math import comb, prod
from time import process_time


def rank(rows):
    """Eliminate rows of a binary matrix stored as integers."""
    pivots = {}
    for row in rows:
        while row:
            column = row.bit_length() - 1
            if column not in pivots:
                pivots[column] = row
                break
            row ^= pivots[column]
    return len(pivots)


def check_uncapped():
    """Directly multiply the mark and edge factors at z=1, including all labels."""
    checked = 0
    for size in range(2, 7):
        strides = [(size+1)**i for i in range(size)]
        polynomial = 1
        for i, left in enumerate(strides):
            polynomial ^= polynomial << left
            for right in strides[i+1:]:
                polynomial ^= polynomial << (left+right)
        for past in range(1, size//2+1):
            width = (size+1)**(size-past)
            mask = (1 << width) - 1
            rows = ((polynomial >> (i*width)) & mask for i in range((size+1)**past))
            assert rank(rows) == comb(size, past)
            checked += 1
    print("Uncapped labelled cuts checked", checked)


@cache
def graph(counts):
    """Full cost polynomial by vertex deletion, with no block reductions."""
    if not any(counts):
        return 1
    degree = max(i for i, count in enumerate(counts, 1) if count)
    rest = list(counts)
    rest[degree-1] -= 1
    choices = [[k for k in range(min(degree, count)+1) if not k & ~count]
               for count in rest]
    result = 0
    for neighbors in product(*choices):
        edges = sum(neighbors)
        mark = degree-edges
        if mark not in (0, 1):
            continue
        child = [n-k for n, k in zip(rest, neighbors)]
        for i in range(1, degree):
            child[i-1] += neighbors[i]
        result ^= graph(tuple(child)) << (8*edges+mark)
    return result


def add(left, right):
    return tuple(a+b for a, b in zip(left, right))


def check_stable_rank(cap):
    """Use every histogram from the old equal-block bound on each side."""
    block = 1 << cap.bit_length()
    labels = list(product(range(block), repeat=cap))
    rows = []
    for left in labels:
        row = 0
        for i, right in enumerate(labels):
            polynomial = graph(add(left, right))
            row |= (polynomial.bit_count() % 2) << i
        rows.append(row)
    predicted = 1 << (3*cap - 2*cap.bit_count())
    assert rank(rows) == predicted
    print("Cap, old bound, rank at z=1", cap, len(labels), predicted)
    return labels


def parameters(cap, degree):
    odd = degree // (degree & -degree)
    return odd, 1 << (cap//odd).bit_length()


def norm_terms(cap, degree):
    """Coefficient in the determinant of multiplication by E(tU) modulo U^odd-1."""
    odd, _ = parameters(cap, degree)
    terms = set()
    counts = [0]*cap

    def expand(row, used, remaining):
        if row == odd:
            if remaining == 0:
                terms.symmetric_difference_update([tuple(counts)])
            return
        for index in range(remaining+1):
            column = (row+index) % odd
            if (used >> column) & 1:
                continue
            if index:
                counts[index-1] += 1
            expand(row+1, used | (1 << column), remaining-index)
            if index:
                counts[index-1] -= 1

    expand(0, 0, degree)
    return terms


def check_relations(cap, contexts):
    """Evaluate each proposed zero against independent graph polynomials."""
    checks = 0
    for degree in range(1, cap+1):
        odd, block = parameters(cap, degree)
        norm = norm_terms(cap, degree)
        assert tuple(int(j == degree) for j in range(1, cap+1)) in norm
        terms = [tuple(block*n for n in term) for term in norm]
        for counts in contexts:
            value = graph(counts)
            difference = (value << (4*degree*block)) ^ (value << ((4*degree-3*odd)*block))
            for term in terms:
                difference ^= graph(add(counts, term))
            assert difference == 0
            checks += 1
    return checks


def main():
    check_uncapped()
    checks = 0
    for cap in range(1, 8):
        if cap <= 3:
            contexts = check_stable_rank(cap)
        else:
            contexts = [(0,)*cap] + [tuple(int(i == j) for i in range(cap))
                                     for j in range(cap)]
        checks += check_relations(cap, contexts)
        graph.cache_clear()
    print("Polynomial relations checked", checks)
    for cap in range(1, 65):
        bounds = [parameters(cap, j)[1] for j in range(1, cap+1)]
        exponent = 3*cap - 2*cap.bit_count()
        assert prod(bounds) == 1 << exponent
        if cap in (3, 4, 5, 8, 16, 64):
            print("Cap, sufficient labels, old and new log2 dimensions",
                  cap, sum(b-1 for b in bounds), cap*cap.bit_length(), exponent)


if __name__ == "__main__":
    started = process_time()
    main()
    print("CPU seconds", round(process_time()-started, 5))
