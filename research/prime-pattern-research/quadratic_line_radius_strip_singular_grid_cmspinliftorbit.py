"""Test dyadic copy symmetries on the actual signed Farey sums."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd, prod

from quadratic_line_radius_strip_singular_grid_cmspindivstrip import chi
from quadratic_line_radius_strip_singular_grid_cmspinjoin import spin
from quadratic_line_radius_strip_singular_grid_cmspinpanels import log_table
from quadratic_line_radius_strip_singular_grid_cmspintail import factors
from quadratic_line_radius_strip_singular_grid_cmspinwordlift import (
    MATRICES, RULE, cycle, matrix, multiply,
)


def cascade(word, levels):
    """Read each old copy through the successive two-fold transducers."""
    states = ["H"]*levels
    for u in range(1 << levels):
        pieces = word
        for layer in range(levels):
            current = states[layer]
            output = []
            for letter in pieces:
                emitted, current = RULE[current, letter]
                output.append(emitted)
            states[layer] = current
            pieces = "".join(output)
        yield u, pieces
    assert states == ["H"]*levels


def slope_table(unit, size):
    a, b, c, d = unit
    x, y = 0, 1
    slopes = []
    for _ in range(size):
        slopes.append(x*pow(y, -1, size) % size)
        x, y = (a*x+c*y) % size, (b*x+d*y) % size
    assert len(set(slopes)) == size and x == 0
    for u, s in enumerate(slopes):
        assert s ^ slopes[u ^ (size//2)] == size//2
    return slopes


def records(scale, levels, stats):
    """Recut at real midpoints in log coordinates using integer signs only."""
    size = 1 << levels
    bound = 2*scale**2
    old, _ = cycle(scale)
    unit = matrix(old)
    a, b, c, d = unit
    inverse = d, -b, -c, a
    slopes = slope_table(unit, size)
    word, data = cycle(scale*size)
    offset = sector = 0
    basis = (1, 0, 0, size)
    seen = set()
    for copy, piece in cascade(old, levels):
        assert word.startswith(piece, offset)
        for letter in piece:
            x, r, y, t = basis
            first, second, z = data[offset]
            assert x*x-bound*y*y == first and bound*t*t-r*r == second
            assert bound*y*t-x*r == z and x*t-y*r == size
            if z % 2:
                assert x*r+bound*y*t > 0
                assert (slopes[sector]*x+y) % size == 0
                assert (slopes[sector]*r+t) % size == 0
                seen.add((sector, first, second, z))
                stats["odd vertices"] += 1
                stats["recut vertices"] += sector != copy
                yield sector, copy, first, second, z, slopes
            offset += 1
            basis = multiply(basis, MATRICES[letter])
            while True:
                x, r, y, t = after = multiply(inverse, basis)
                if x*r+bound*y*t < 0:
                    break
                basis = after
                sector += 1
    assert offset == len(word) and sector == size and basis == (1, 0, 0, size)
    assert all((size-1-u, d, e, -z) in seen for u, d, e, z in seen)
    stats["copies"] += size


def slope_symmetry(support, size, stats):
    """Only a single affine exchange of the two parity classes is possible."""
    half = len(support)//2
    assert half % 2 and sum(s % 2 for s in support) == half
    center = sum(support)*pow(half, -1, size) % size
    exchange = all((center-s) % size in support for s in support)
    stats["affine slope exchanges"] += exchange
    if size <= 32:
        actual = {(a, b) for a in range(1, size, 2) for b in range(size)
                  if all((a*s+b) % size in support for s in support)}
        expected = {(1, 0)}
        if exchange:
            expected.add((size-1, center))
        assert actual == expected
        stats["exhaustive affine checks"] += 1


def odd_leaf(support, parity, size):
    choices = [s for s in support if s % 2 == parity]
    bit = 2
    while bit < size:
        value = bit*(sum(bool(s & bit) for s in choices) % 2)
        choices = [s for s in choices if s & bit == value]
        bit *= 2
    assert len(choices) == 1
    return choices[0]


def projective(support, size, stats, key):
    """Classify cyclic multiplier symmetries with the two forced axes."""
    even = odd_leaf(support, 0, size)
    odd = odd_leaf(support, 1, size)
    charts = []
    for p, q in ((even, odd), (odd, even)):
        charts.append({(s-p)*pow(s-q, -1, size) % size
                       for s in support if (s-p) % 2 == 0})

    def preserves(a):
        # The inverse has the same orbits on the reciprocal chart.
        return all(a*x % size in chart for chart in charts for x in chart)

    # On even chart entries the effective modulus for a is size/2.
    # Each candidate represents a cyclic subgroup, including the identity.
    positive = [1+(1 << t) for t in range(2, size.bit_length()-2)]
    possible = [1, -1]+positive+[-a for a in positive]
    best = min(gcd(a-1, size//2) for a in possible if preserves(a))
    if size <= 64:
        direct = min(gcd(a-1, size//2) for a in range(1, size//2, 2) if preserves(a))
        assert best == direct
        stats["exhaustive multiplier checks"] += 1
    if len(charts[0]) == 1:
        stats["singleton pairs"] += 1
        return
    stats["multiple pairs"] += 1
    stats["negation"] += preserves(-1)
    stats["two fixed"] += best == 2
    stats["no compression"] += best == size//2
    if best == size//2 and stats["no compression"] == 1:
        print("First full-cost case", key, "axes", even, odd, "even chart", sorted(charts[0]))


def check(k, scale, stats):
    levels = k+1-(scale.bit_length()-1)
    size = 1 << levels
    logs = log_table(k+1)
    by_label = defaultdict(list)
    for sector, copy, d, e, z, slopes in records(scale, levels, stats):
        label = z if z % 4 == 1 else -z
        selected = d*e % 5 in (2, 3)
        g = gcd(d, e)
        ordinary = chi(d)
        weight = ordinary*selected*prod(1-chi(p) for p, _ in factors(g))
        by_label[label].append((sector, copy, z == label, weight, selected and g == 1,
                                ordinary, selected))
    truth = Counter()
    for signs in product((1, -1), repeat=k):
        a, z, b = spin(signs, False)
        truth[z] += gcd(a, b) == 1
        stats["spin words"] += 1

    for j in range(1, k+2):
        stride = 2 << j
        parents = 1 << (j-1)
        geometric = defaultdict(Counter)
        emitted = defaultdict(Counter)
        parity = defaultdict(set)
        control = Counter()
        unfiltered, ordinary = Counter(), Counter()
        for label, vertices in by_label.items():
            y = logs[label % (8 << k)]
            parent = y % parents
            index = (label-pow(5, parent, 2*stride))//stride
            sign = 1-2*(index % 2)
            control[parent] += (1-2*(y//parents % 2))*truth[label]
            for u, copy, chosen, weight, coprime, char, selected in vertices:
                geometric[parent][u] += sign*weight
                if coprime:
                    parity[parent].symmetric_difference_update((u,))
                if chosen:
                    emitted[parent][copy] += sign*weight
                    ordinary[parent] += sign*char*selected
                    unfiltered[parent] += sign*char

        for parent in range(parents):
            value = control[parent]
            f, raw, bits = geometric[parent], emitted[parent], parity[parent]
            assert all(f[size-1-u] == w for u, w in f.items())
            assert sum(w for u, w in f.items() if u % 2 == 0) == sum(raw.values()) == value
            assert bits == {u for u, w in f.items() if w % 2}
            assert sum(u % 2 for u in bits) % 2 == value % 2
            stats["parents"] += 1
            stats["selector changes"] += (unfiltered[parent]-ordinary[parent]) % 2
            stats["gcd changes"] += (ordinary[parent]-value) % 2
            if value % 2:
                stats["odd differences"] += 1
                stats["odd zero parents"] += parent == 0
                stats["odd late parents"] += j >= k-3
                assert any(u ^ (size//2) not in bits for u in bits)
                assert any((w-raw[u ^ (size//2)]) % 2 for u, w in raw.items())
                support = {slopes[u] for u in bits}
                slope_symmetry(support, size, stats)
                projective(support, size, stats, (k, scale, j, parent))


if __name__ == "__main__":
    for heights in (range(3, 7), range(7, 11)):
        counts = Counter()
        for height in heights:
            for old_scale in (2, 4):
                check(height, old_scale, counts)
        print(heights, dict(counts))
