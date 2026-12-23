"""Capacity checks for additive counters on a bucket of quartic-root tags."""
from collections import Counter
from itertools import combinations, product
from math import comb
from time import process_time


def difference_check(tags, plus, minus, zero, involutions):
    """Require unique sums of distinct pairs, then verify the difference bounds."""
    size = len(tags)
    assert len({plus(a, b) for a, b in combinations(tags, 2)}) == comb(size, 2)
    counts = Counter(minus(a, b) for a in tags for b in tags if a != b)
    assert max(counts.values(), default=0) <= 2
    repeated = [g for g, times in counts.items() if times == 2]
    order_two = sum(plus(g, g) == zero for g in repeated)
    assert order_two <= involutions - 1
    assert len(repeated) - order_two <= 2*size
    assert len(counts) >= size*(size-1) - (involutions - 1) - 2*size
    return set(counts)


def small_groups():
    """Enumerate all translated examples (one tag fixed at zero) up to order 16."""
    for moduli in ((4, 2), (4, 4), (4, 2, 2), (2, 2, 2, 2)):
        group = list(product(*(range(m) for m in moduli)))
        index = {v: i for i, v in enumerate(group)}
        add = {}
        sub = {}
        for i, a in enumerate(group):
            for j, b in enumerate(group):
                add[i, j] = index[tuple((x+y) % m for x, y, m in zip(a, b, moduli))]
                sub[i, j] = index[tuple((x-y) % m for x, y, m in zip(a, b, moduli))]
        checked = 0
        for size in range(2, len(group)+1):
            if comb(size, 2) > len(group):
                break
            for others in combinations(range(1, len(group)), size-1):
                tags = (0,) + others
                if len({add[a, b] for a, b in combinations(tags, 2)}) != comb(size, 2):
                    continue
                difference_check(tags, lambda a, b: add[a, b], lambda a, b: sub[a, b],
                                 0, 1 << len(moduli))
                checked += 1
        print("Moduli and translated examples", moduli, checked)
    # Four normalized tags in Z/4 x Z/2, raw moduli 16 and 8.
    tags = [(0, 0), (1, 0), (2, 0), (0, 1)]
    pairs = {((x+y) % 4, (a+b) % 2) for (x, a), (y, b) in combinations(tags, 2)}
    assert len(pairs) == 6


def anchor_check():
    """Use a full 32-label example with separate count in the Witt group itself."""
    size = 32

    def multiply(x, y):
        # GF(32) in the polynomial basis with X^5+X^2+1.
        result = 0
        while y:
            if y & 1:
                result ^= x
            x <<= 1
            if x & size:
                x ^= 0b100101
            y >>= 1
        return result

    def plus(a, b):
        return (a[0]+b[0]) % 4, a[1] ^ b[1], a[2] ^ b[2] ^ multiply(a[1], b[1])

    def minus(a, b):
        inverse = (-b[0] % 4, b[1], b[2] ^ multiply(b[1], b[1]))
        return plus(a, inverse)

    zero = (0, 0, 0)
    tags = [(1, x, 0) for x in range(size)]
    for x in range(1, size):
        assert len({multiply(x, y) for y in range(size)}) == size
    difference_check(tags, plus, minus, zero, 2*size)
    # The three anchor doubles give independent vectors over F2.
    for anchors in (tags[:3], tags[2:5], [tags[0], tags[9], tags[31]]):
        sums = [zero]
        for a in anchors:
            doubled = plus(a, a)
            sums += [plus(v, doubled) for v in sums]
        assert len(set(sums)) == 8
        rest = [tag for tag in tags if tag not in anchors]
        differences = difference_check(rest, plus, minus, zero, 2*size)
        offsets = [zero]
        for a in anchors:
            offsets.append(plus(offsets[-1], a))
        copies = [{plus(d, offset) for d in differences} for offset in offsets]
        intersections = [len(a & b) for a, b in combinations(copies, 2)]
        assert max(intersections) <= 4*len(rest)
        union = len(set.union(*copies))
        assert union >= 4*len(differences)-sum(intersections)
        print("Anchor indices, difference count, intersections, union",
              [a[1] for a in anchors], len(differences), intersections, union)


def widths():
    for m in range(3, 24):
        n = 1 << m
        assert n*n//4 < comb(n, 2) <= n*n//2
        assert n*(n-1) > n*n//2 - 1 + n - 1 + 2*n
        possible = [(a, b) for a in range(m+1) for b in range(2*m+1)
                    if 4*a+3*b < 4*m and (1 << (2*a+b)) >= comb(n, 2)]
        assert possible == [(m-1, 1)]
        if m >= 5:
            classes = sum(comb(n-i, 2) for i in range(4))
            assert classes == 2*n*n-8*n+10 > n*n
            joint = [(a, b) for a in range(m+1) for b in range(2*m+2)
                     if 4*a+3*b < 4*m+4 and (1 << (2*a+b)) >= classes]
            assert joint == [(m, 1)]
            assert n*n > 4*(5*n-2)
            left = n-3
            lower = 4*(left*(left-1) - (2*n-1) - 2*left) - 6*4*left
            assert lower == 4*n*n - 68*n + 148 > 2*n*n
            if m in (5, 22, 23):
                print("m, lower union, forbidden capacity, raw bits with count",
                      m, lower, 2*n*n, 4*m+4)
        if m >= 11:
            # Allow every recorded exclusion to lie in this one bucket.
            survivors = n-514
            assert 2*survivors**2 - 8*survivors + 10 > n*n
            assert survivors**2 > 4*(survivors+4*n-2)
            left = survivors-3
            lower = 4*left**2 - 36*left - 8*n + 4
            assert lower > 2*n*n
            if m in (11, 22, 23):
                print("m, survivors, lower union after exclusions", m, survivors, lower)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    start = process_time()
    small_groups()
    anchor_check()
    widths()
    print("Single-thread CPU seconds after imports", process_time()-start)
