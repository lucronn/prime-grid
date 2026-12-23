"""Common side sites for many shifts, with or without prime constraints."""
from collections import Counter
from itertools import combinations
from math import comb

from prime_thirteen_swaps import N, FULL, templates


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length()-1
        mask ^= bit


def matching(left, right, offsets):
    """At shift j, row x+j on the left conflicts with z+w-j on the right."""
    w = offsets[-1]
    neighbors = {x: [x+2*j-w for j in offsets if 0 <= x+2*j-w < N
                     and right >> (x+2*j-w) & 1] for x in bits(left)}
    partner = {}

    def augment(x, seen):
        for z in neighbors[x]:
            if z in seen:
                continue
            seen.add(z)
            if z not in partner or augment(partner[z], seen):
                partner[z] = x
                return True
        return False

    for x in neighbors:
        augment(x, set())
    # By the bipartite matching theorem the minimum vertex cover has this size.
    return left.bit_count()+right.bit_count()-len(partner)


def all_optima(offsets):
    """Directly try each left subset, keeping every compatible right site."""
    w = offsets[-1]
    limit = 1 << (N-w)
    best = 0
    answers = set()
    for left in range(limit):
        right = limit-1
        for j in offsets:
            right &= ~((left << (2*j)) >> w)
        k = left.bit_count()+right.bit_count()
        if k > best:
            best = k
            answers.clear()
        if k == best:
            answers.add((left, right))
    assert best == matching(limit-1, limit-1, offsets)
    return best, answers


def equality(offsets, k):
    """Predicted exact equality sets, for at least three shifts."""
    m, w = len(offsets), offsets[-1]
    g = w+1-m
    low = (1 << k)-1
    even = sum(1 << i for i in range(0, k, 2))
    if g == 0:
        odd = low ^ even
        if k % 2:
            return {(low, 0), (0, low), (even, odd), (odd, even)}
        return {(low, 0), (0, low), (even, even), (odd, odd)}
    sizes = (m//2, (m+1)//2)
    if not any(offsets == tuple(range(r))+tuple(range(r+g, w+1)) for r in sizes):
        return set()
    s = k//2
    base = (1 << s)-1
    if k % 2 and g == s:
        pairs = {(base, base*2+1), (base*2+1, base*2)}
        return pairs if w-2*offsets[m//2] == g else {(b, a) for a, b in pairs}
    if k % 2:
        return set()
    if g == s:
        return {(base, base)}
    if g == s-1:
        return {(base-1+a+((1-b)<<s), base-1+b+((1-a)<<s))
                for a in (0, 1) for b in (0, 1)}
    return set()


def leading(x, y, degree):
    """Coefficient of t^degree in (1+t)^(-x) (1-t)^(-y)."""
    def term(a, n):
        return comb(a+n-1, n) if a else int(n == 0)
    return sum((-1)**i*term(x, i)*term(y, degree-i) for i in range(degree+1))


def geometry():
    for n in range(1, 102, 2):
        for k in range(1, n+1):
            for x in range(k+1):
                assert leading(x, k-x, n-k+1)
    assert leading(1, 1, 1) == 0
    shapes = Counter()
    sites = Counter()
    mixed = Counter()
    for mask in range(1, 1 << (N-1)):
        offsets = (0, *[i+1 for i in bits(mask)])
        m = len(offsets)
        k, solutions = all_optima(offsets)
        assert k+m <= N+1
        optimal = k+m == N+1
        if m >= 3:
            expected = equality(offsets, N+1-m)
            assert expected == (solutions if optimal else set()), (offsets, expected, k, solutions)
        if optimal:
            key = (m, offsets[-1]+1-m)
            shapes[key] += 1
            sites[key] += len(solutions)
            mixed[key] += sum(bool(x and y) for x, y in solutions)
    for m, g in sorted(shapes):
        print("m gap shapes site-sets mixed", m, g, shapes[m, g], sites[m, g], mixed[m, g])
    print("Equality totals", shapes.total(), sites.total(), mixed.total())


def triangles():
    """Represent available left and right primes by disjoint bit ranges."""
    pairs = templates()
    for a, b in combinations(sorted(pairs), 2):
        if a+b in pairs:
            assert (a, b) in ((1, 2), (1, 6))
    assert {a for a in pairs if 2*a in pairs} == {1, 3}
    for a, b in ((1, 1), (1, 2), (3, 3), (1, 6)):
        w = a+b
        # A left site has index row-j+w. A right site has index row+j.
        def sites(j, word):
            return (word << (w-j)) | ((FULL ^ word) << (N+w+j))

        def edges(i, j):
            return {sites(i, x) | sites(j, y) for x, y in pairs[j-i]}

        first, second, last = edges(0, a), edges(a, w), edges(0, w)
        masks = [sites(j, 0) | sites(j, FULL) for j in (0, a, w)]
        best = 3*N
        examples = set()
        for start in {x | y for x in first for y in second}:
            for finish in last:
                union = start | finish
                doubles = sum((union & mask).bit_count()-N for mask in masks)
                if doubles < best:
                    best = doubles
                    examples.clear()
                if doubles == best:
                    examples.add(union)
        print("Triangle jumps, minimum doubles, minimum masks", a, b, best, len(examples))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions")
    geometry()
    triangles()
