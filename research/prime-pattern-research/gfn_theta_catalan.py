"""Test the low/high coefficient table for the shifted odd squares over GF(2)."""

from collections import Counter
from math import isqrt

from gfn_theta_join import odd_squares, terms, theta
from gfn_theta_walk import multiply, power, valuation
from gfn_theta_weights import inverse_coordinate, rank, substitution


def inverse_catalan(limit):
    return terms((1 << i)-1 for i in range(1, (limit+1).bit_length()))


def positive_sums(n):
    # Each sign assignment corresponds to a different subset to subtract twice.
    subset = 0
    while 2*subset < n:
        yield n-2*subset
        subset = (subset-n) & n


def check_tree(k, raw):
    last = k//4
    neighbors = [set() for _ in range(last+1)]
    for r in range(1, k, 2):
        ends = [i for i in range(last+1) if raw[i] >> r & 1]
        if r % 8 not in (1, 7):
            assert not ends
            continue
        x, = (x for x in range(1, k//4, 2) if (x*x) % k in (r, k-r))
        s, t = ends
        assert s == x*x//k + (r % 8 == 7) and t-s == last-x
        neighbors[s].add(t)
        neighbors[t].add(s)
    assert sum(map(len, neighbors)) == 2*last
    visited = set()
    queue = [last]
    while queue:
        i = queue.pop()
        if i not in visited:
            visited.add(i)
            queue.extend(neighbors[i])
    assert len(visited) == last+1
    total = 0
    for mask in raw[:last+1]:
        total ^= mask
    assert not total


def signed_table(k, count):
    """A square at Ks ± r can use either orientation of the low signs."""
    roots = {x*x for x in range(1, isqrt(k*count)+1, 2)}
    rows = [tuple(positive_sums(b)) for b in range(1, k, 2)]
    raw = []
    for s in range(count):
        marks = [r for r in range(1, k, 2) if k*s+r in roots or k*s-r in roots]
        raw.append(terms(marks))
    check_tree(k, raw)
    marked = [sum((sum(value >> r & 1 for r in row) % 2) << (2*i+1)
                  for i, row in enumerate(rows)) for value in raw]
    table = [marked[0]]
    for q in range(1, count):
        word = 0
        for s in positive_sums(q):
            word ^= marked[s]
        table.append(word)
    return table


def blocks(poly, k, count):
    mask = (1 << k)-1
    return [(poly >> (k*i)) & mask for i in range(count)]


def pure_tables(counts):
    limit = (1 << 15)-1
    change = substitution(inverse_catalan(limit), limit)
    delta = change(odd_squares(1, limit))
    change.cache_clear()
    for m in range(3, 9):
        k = 1 << m
        table = signed_table(k, k//2)
        assert table == blocks(delta, k, len(table))
        last = k//4
        extra = 0
        for i in range(last.bit_length()):
            extra ^= table[last-(1 << i)]
        assert extra == table[last]
        counts["transformed dependencies"] += 1
        for size in range(1, k//4+1):
            assert rank(table[:size]) == size
            counts["prefix ranks"] += 1
        assert rank(table) == k//4
        counts["signed cells"] += len(table)*k//2
    return delta


def corrected(delta, inverse, index, limit):
    mask = (1 << (limit+1))-1
    exponent = -index % (1 << limit.bit_length())
    return multiply(delta, power(inverse >> 1, exponent, mask), mask)


def true_tables(pure, counts):
    for r in range(2, 12):
        a = 1 << r
        limit = 2*a-1
        change = inverse_coordinate(a, limit)
        inverse = change(2)
        assert inverse ^ inverse_catalan(limit) == 1 << limit
        delta = change(odd_squares(1, limit))
        assert valuation(delta ^ pure) == limit
        counts["in-range odd indices"] += a-1
        counts["boundary failures"] += 1
        for m in range(3, (r+2)//2+1):
            k = 1 << m
            width = k//4
            end = k*width-1
            base = k*k*a*(1 << (r % 2))
            half = m//2
            odd = (isqrt(k*k*a) >> half) + 1
            smallest = ((odd | 1) << half)**2
            assert smallest > k*k*a and (2*smallest) % k == 0
            for index in (base, 9*base, smallest):
                value = corrected(delta, inverse, index, end)
                counts["changed unit bits"] += (value ^ (delta & ((1 << (end+1))-1))).bit_count()
                assert rank(blocks(value, k, width)) == width
                counts["true ranks"] += 1
        change.cache_clear()
    assert counts["changed unit bits"]


def exact_coefficients(counts):
    limit = 64**2
    mask = (1 << (limit+1))-1
    for a in (4, 16, 64):
        change = inverse_coordinate(a, limit)
        inverse = change(2)
        angles = theta(a, limit)
        series = multiply(change(odd_squares(1, limit)), change(terms(angles)), mask)
        for root in range(2, 65, 2):
            index = root*root
            truth = sum(isqrt(index-n)**2 == index-n for n in angles
                        if n < index and n % 2) % 2
            actual = corrected(series, inverse, index, index) >> index
            assert actual == truth
            counts["scalar checks"] += 1
            counts["scalar changes"] += truth ^ (series >> index & 1)
        change.cache_clear()
    assert counts["scalar changes"]


def physical():
    h = 100_663_296
    x_floor = 166_096_403
    for j in (32_966_563, 1 << 25, 55_532_139, 55_532_140):
        r = 2*j-2
        m = min((r+2)//2, 2*h-2*j+1, x_floor-r-1)
        assert 2*m-2 <= r and m <= r and m <= 2*h-2*j+1
        assert 2*m+r <= 2*x_floor-2*j
        print("j, log K, log rank", j, m, m-2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    physical()
    totals = Counter()
    pure = pure_tables(totals)
    true_tables(pure, totals)
    exact_coefficients(totals)
    print(dict(totals))
