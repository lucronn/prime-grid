"""Cut both constant cycles and check the resulting first-return determinant."""
from collections import Counter, defaultdict

from quadratic_line_radius_strip_singular_grid_cmbilateral import normalized, order
from quadratic_line_radius_strip_singular_grid_cmcycle import (
    graph, mobius, mult, shift, valuation,
)
from quadratic_line_radius_strip_singular_grid_cmdyadic import multiply
from quadratic_line_radius_strip_singular_grid_cmslope import translate


def first_returns(rows, leading, length, stats):
    """Record destination, total length, minus count, return count, Y exponent."""
    period = 2*len(rows)
    other = 1-leading
    states = sorted({rows[row[leading][0]][other][0] for row in rows})
    assert states == list(range(states[0], len(rows), 4))
    assert len(states) == len(rows)//4
    edges = [[] for x in states]
    for degree in range(2, length+1):
        for p in range(degree-1):
            word = [other]*p+[leading]*(degree-1-p)+[other]
            for i, x in enumerate(states):
                power = 0
                for sign in word:
                    x, jump = rows[x][sign]
                    power += jump
                assert x % 4 == states[0]
                if i == 0:
                    base = power
                else:
                    unit = min(period, 8*(i & -i)*(1 << word.index(0)))
                    assert (power-base) % unit == 0
                    assert unit == period or (power-base) % (2*unit)
                    stats["weight differences"] += 1
                edges[i].append((x//4, degree, word.count(0), 1, power % period))
    scalar = {(0, 0, 0): 1}
    for sign in (0, 1):
        fixed, = [row[sign][1] for i, row in enumerate(rows) if row[sign][0] == i]
        for (d, a, r), value in list(scalar.items()):
            scalar[d+1, a+(1-sign), r] = shift(value, fixed, period)
    return edges, scalar


def convolve(left, right, period, cutoff):
    result = Counter()
    for (d, a, r), x in left.items():
        for (e, b, s), y in right.items():
            if d+e <= cutoff:
                result[d+e, a+b, r+s] ^= mult(x, y, period)
    return +result


def determinant(edges, period, cutoff):
    """Schur borders as first returns to the least remaining vertex."""
    result = {(0, 0, 0): 1}
    for start in reversed(range(len(edges))):
        border = Counter({(0, 0, 0): 1})
        visits = [Counter() for _ in range(cutoff+1)]
        visits[0][start, 0, 0] = 1
        for d, paths in enumerate(visits):
            for (i, a, r), value in paths.items():
                if not value:
                    continue
                for j, e, b, s, power in edges[i]:
                    if j < start or d+e > cutoff:
                        continue
                    term = shift(value, power, period)
                    if j == start:
                        border[d+e, a+b, r+s] ^= term
                    elif d+e < cutoff:
                        visits[d+e][j, a+b, r+s] ^= term
        result = convolve(result, +border, period, cutoff)
    return result


def collapse(poly):
    result = Counter()
    for (d, a, r), word in poly.items():
        result[d, a] ^= word
    return +result


def sections(poly, scalar, period, cutoff):
    even = Counter()
    odd = Counter()
    for (d, a, r), word in poly.items():
        (odd if d % 2 else even)[d//2] ^= word
    linear = scalar[1, 1, 0] ^ scalar[1, 0, 0]
    quadratic = scalar[2, 1, 0]
    result = []
    for j in range(cutoff+1):
        same, other = (odd, even) if j % 2 else (even, odd)
        k = j//2
        result.append(same[k] ^ mult(quadratic, same[k-1], period)
                      ^ mult(linear, other[k-1+j%2], period))
    return result


def bilateral(columns, period, stats):
    """Build K_j in the group basis, using reflection Y -> 1/Y."""
    reverse = []
    for word in columns:
        reverse.append(sum(1 << (-i % period) for i in range(period) if word >> i & 1))
    parts = {}
    for j in range(-5, 6):
        value = 0
        for a, x in enumerate(columns):
            if 0 <= a-j < len(columns):
                value ^= mult(x, reverse[a-j], period)
        parts[j] = translate(value)
    assert parts[0] % 2
    for j, value in parts.items():
        precision = min(period, 32, order(len(columns)))-order(j)
        if precision <= 0:
            continue
        mask = (1 << min(16, precision))-1
        expected = multiply(parts[0], normalized(0, j), mask)
        assert (value >> order(j)) & mask == expected
        stats["bilateral units"] += 1


def minor_bounds(size):
    costs = sorted(i-i//(2*((i+1) & -(i+1))) for i in range(size))
    return [16*sum(costs[:r]) for r in range(size+1)]


def check(depths, cutoff):
    stats = Counter()
    orders = defaultdict(set)
    for h in depths:
        rows = mobius(h)
        period = 2*len(rows)
        cone = [[(j, 1, a, 0, power) for a, (j, power) in enumerate(row)]
                for row in graph(h)]
        reference = collapse(determinant(cone, period, cutoff))
        # In this chart the minus letter lands on odd states.
        tagged = [[(j, 1, 1-sign, int(sign == 1 and i % 2), power)
                   for sign, (j, power) in enumerate(row)] for i, row in enumerate(rows)]
        marked = determinant(tagged, period, cutoff)
        bounds = minor_bounds(len(rows)//4)
        for leading in (0, 1):
            edges, scalar = first_returns(rows, leading, cutoff, stats)
            reduced = determinant(edges, period, cutoff)
            expanded = convolve(reduced, scalar, period, cutoff)
            assert collapse(expanded) == reference
            assert expanded == marked
            stats["tagged monomials"] += len(marked)
            for (d, a, r), word in reduced.items():
                lower = bounds[r]
                assert lower >= 16*(r*r//4)
                actual = valuation(word, period)
                assert actual >= min(period, lower)
                if r:
                    orders[h, r].add(actual)
                    stats["nonzero minors"] += 1
            columns = sections(reduced, scalar, period, cutoff)
            for j, column in enumerate(columns):
                for a in range(j+1):
                    column ^= reference[j, a]
                    stats["letter columns"] += 1
                assert column == 0
            bilateral(columns, period, stats)
            stats["omitted scalars"] += collapse(reduced) != reference
            short = [row[:1] for row in edges]
            frozen = [[(*edge[:-1], base[-1]) for edge, base in zip(row, edges[0])]
                      for row in edges]
            for key, variant in (("short only", short), ("frozen", frozen)):
                alt = convolve(determinant(variant, period, cutoff), scalar, period, cutoff)
                diff = collapse(alt)
                for index, word in reference.items():
                    diff[index] ^= word
                if +diff:
                    stats[key] += 1
                    stats[key, min(valuation(word, period) for word in diff.values())] += 1
    print("Depths", list(depths), "controls and equalities", dict(stats))
    print("Minimum orders", {index: min(values) for index, values in orders.items()})


if __name__ == "__main__":
    check(range(2, 5), 10)
    check(range(5, 7), 12)
    check(range(7, 8), 16)
