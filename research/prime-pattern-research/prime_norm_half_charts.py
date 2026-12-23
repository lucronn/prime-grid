"""Check projective frequency charts and exact character counts on their fibers."""

from cmath import exp, pi
from collections import Counter, defaultdict
from functools import cache
from itertools import product

from prime_norm_half_rays import split_slope
from prime_norm_half_uniform import graph, stationary


def valuation(x):
    return (x & -x).bit_length()-1 if x else 1000


def image_ray(matrix, m, slope):
    a, b, c, d = matrix
    x, y = a*slope+b, c*slope+d
    order = min(m, valuation(x), valuation(y))
    if order == m:
        return order, 0, 0
    scale = 2**order
    mod = 2**(m-order)
    x, y = x//scale, y//scale
    unit = x if x % 2 else y
    factor = pow(unit, -1, mod)
    return order, x*factor % mod, y*factor % mod


def depth(matrix, m, order):
    a, b, c, d = matrix
    rho = min(valuation(a), valuation(c))
    if rho >= m:
        return 2
    sigma = min(m, valuation(a*d-b*c)-rho)
    if order == sigma:
        return max(2, m-rho)
    return max(2, order-rho+max(1, m-sigma))


@cache
def roots(m, target):
    return graph(m, target)


@cache
def spectrum(m, j, slope, target):
    """Characters on the whole packet, directly from the graph points."""
    q = 2**m
    step = 2**(m-j)
    table = Counter()
    for r, s in enumerate(roots(m, target)):
        z = (s+slope*r) % q
        table[r % step, z % (q//2)] += 1 if z < q//2 else -1
    return {key: val for key, val in table.items() if val}


def kernel(matrix, m):
    a, b, c, d = matrix
    q = 2**m
    return [(x, y) for y in range(0, q, 2) for x in range(y % 4, q, 4)
            if (a*x+b*y) % q == (c*x+d*y) % q == 0]


def projected_rank(support, aliases, slope, q):
    return len({tuple((x*r+y*(z-slope*r)) % q for x, y in aliases)
                for r, z in support})


def radial_row(matrix, slope, order):
    for a, b in (matrix[:2], matrix[2:]):
        if valuation(a*slope+b) == order:
            s = min(valuation(a), valuation(b))
            return s, order-s
    raise AssertionError("missing radial coordinate")


def check_ranks(matrix, m, k, parts, stats):
    q = 2**m
    aliases = kernel(matrix, m)
    total = 0
    for order, j, slope in parts:
        first = spectrum(m, j, slope, 0)
        second = spectrum(m, j, slope, 3)
        combined = first.copy()
        for point, value in second.items():
            combined[point] = combined.get(point, 0)-value
        combined = {point: value for point, value in combined.items() if value}
        assert combined
        rank = projected_rank(first, aliases, slope, q)
        if j <= k:
            size = 2**(m-2*j+2)
            assert len(first) == size and first.keys().isdisjoint(second)
            assert set(map(abs, first.values())) == {2**j}
            s, w = radial_row(matrix, slope, order) if order < m else (0, 0)
            assert w < j
            paired = size > 1 and w == j-1 and s <= j-2 and order < m
            assert rank == size//(1+paired)
            stats["coarse"] += 1
            stats["twofold"] += paired
            stats["nontrivial full"] += size > 1 and not paired
            stats["second coordinate separates"] += size > 1 and w == j-1 and not paired
        else:
            assert len(first) == 1+m % 2
            expected = 1+(m % 2 and any(y % 4 for _, y in aliases))
            assert rank == expected
            stats["fine"] += 1
        if j <= k:
            assert projected_rank(combined, aliases, slope, q) >= rank
        stats["mixed"] += 1
        total += rank
    assert total >= 2**(k-2)
    stats["partitions"] += 1


def charts():
    stats = Counter()
    for k in (4, 5, 6):
        for m in (2*k-2, 2*k-1):
            q = 2**m
            matrices = {(0, 0, 0, 0), (0, 4, 0, 2), (1, 0, 0, 1), (2**(m-1), -1, 0, 0)}
            for j in range(2, k+1):
                for s in (0, j-2, j-1):
                    scale = 2**s
                    matrices.add((scale, -scale*(1+2**(j-1)), 0, 0))
                    matrices.add((scale, -scale, 2*scale, -2*scale+2**(m-2)))
            if k == 4:
                matrices.update(product(range(4), repeat=4))
            for matrix in sorted(matrices):
                images = defaultdict(list)
                for slope in range(1, q, 4):
                    images[image_ray(matrix, m, slope)].append(slope)
                parts = []
                for (order, _, _), slopes in images.items():
                    j = depth(matrix, m, order)
                    assert slopes == list(range(slopes[0] % 2**j, q, 2**j))
                    parts.append((order, j, slopes[0]))
                    stats["packets"] += 1
                    stats["orders lost"] += order == m
                if k == 4:
                    check_ranks(matrix, m, k, parts, stats)
                stats["matrices"] += 1
    assert stats["twofold"] and stats["nontrivial full"] and stats["second coordinate separates"]
    print("charts", dict(stats))


def angular():
    stats = Counter()
    for k in (4, 5, 6):
        for m in (2*k-2, 2*k-1):
            q = 2**m
            e = [exp(2j*pi*x/q) for x in range(q)]
            for target, b in product((0, -7), (1, -3)):
                ys = roots(m, target)
                phases = [sum(count*e[z] for z, count in stationary(m, target, a*b, b).items())
                          for a in range(1, q, 4)]
                for j in range(2, k+1):
                    step = q >> j
                    for slope in range(1, 2**j, 4):
                        column = phases[slope//4::2**(j-2)]
                        support = 0
                        for r in range(step):
                            actual = sum(x*e[(-b*r*u*2**j) % q] for u, x in enumerate(column))/step
                            present = slope == split_slope(m, j, r, ys[r])
                            expect = 2**j*e[(b*(slope*r+ys[r])) % q] if present else 0
                            assert abs(actual-expect) < 1e-8
                            support += present
                            stats["coefficients"] += 1
                            if m % 2 == 0 and j == k:
                                plain = (4*r+1-slope*(48*ys[r]+9)) % 2**j == 0
                                stats["secant errors"] += plain != present
                        assert support == 2**(m-2*j+2)
                opposite = roots(m, target+q//2)
                assert all((u-v) % q == q//2 for u, v in zip(ys, opposite))
                stats["opposite points"] += q
    assert stats["secant errors"]
    print("angular", dict(stats))


if __name__ == "__main__":
    charts()
    angular()
