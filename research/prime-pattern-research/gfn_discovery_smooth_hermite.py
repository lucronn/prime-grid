"""Order-five projection with a repeated interpolation node, trit and sign tests."""

from collections import Counter
from functools import cache
from itertools import product
from math import prod
from random import Random

from flint import nmod_mat

from gfn_discovery_odd_fifteen import mul, power
from gfn_discovery_odd_twist import root
from gfn_discovery_smooth_joint import FIELDS, GROUP, kernel_axis, signed_table
from gfn_discovery_smooth_quadratic import channels
from gfn_discovery_smooth_quadratic_cost import (
    PARTITIONS, R, Count, choose, core, prices, shapes,
)
from gfn_discovery_smooth_square import generator


@cache
def interpolation(p):
    # Rows return the seven Hermite coordinates of a degree-six product.
    points = [[0]*6+[1], [1]*7, [(-1)**i for i in range(7)], [1]+[0]*6,
              [0, 1]+[0]*5, [1, 0, -1, 0, 1, 0, -1], [0, 1, 0, -1, 0, 1, 0]]
    return nmod_mat([[x % p for x in row] for row in points], p).transpose().inv()


def five(row):
    a, b, c, d = [x-row[4] for x in row[:4]]
    even = a+c
    odd = b+d
    return d, even+odd, even-odd, a, b, a-c, b-d


def five_matrix(kernel, sign, p, omit=False):
    h = [x*sign**i % p for i, x in enumerate(kernel)]
    constant = sum(h)*pow(5, -1, p) % p
    moments = [(h[j % 5]-constant) % p for j in range(7)]
    weights = interpolation(p)*nmod_mat(7, 1, moments, p)
    top, plus, minus, a, b, real, imag = map(int, weights.entries())
    if omit:
        b = 0
    columns = []
    for i in range(5):
        u, v, w, x, y, z, t = five([int(i == j) for j in range(5)])
        columns.append([sign**i*c % p for c in (1, u, v, w, x, y, z, t)])
    transform = nmod_mat(columns, p)
    block = nmod_mat(8, 8, p)
    for i, value in enumerate((constant, top, plus, minus, a, 0, real, -real % p)):
        block[i, i] = value
    block[4, 5] = block[5, 4] = b
    block[6, 7] = block[7, 6] = imag
    return transform*block*transform.transpose()


def fifth_root_matrix(kernel, sign, p, damage=False):
    """Use the scalar at 1, then 1, lambda, z, lambda*z at a primitive fifth root."""
    rows = ((1, 1, 1, 1, 1), (1, 0, -1, 0, 0), (0, 0, 0, -1, 1),
            (0, 1, 0, 0, -1), (0, 0, 1, -1, 0))
    transform = nmod_mat([[x*sign**i % p for i, x in enumerate(row)] for row in rows], p)
    h = transform.transpose().solve(nmod_mat(5, 1, kernel, p))
    dc, a, b, c, d = map(int, h.entries())
    # z² = lambda*z-1 and lambda² = 1-lambda. Each block is symmetric.
    moments = []
    for u, v in ((a, b), (c, d), (d-a, c-d-b)):
        moments.extend((u % p, v % p, (u-v) % p))
    inputs, weights = channels(2, p)
    diagonal = (weights*nmod_mat(9, 1, moments, p)).entries()
    if damage:
        transform[4, 3] = sign % p
    first, *rest = transform.tolist()
    constant = nmod_mat([first], p)
    projected = inputs*nmod_mat(rest, p)
    scaled = nmod_mat([[x*w for x in row] for row, w in zip(projected.tolist(), diagonal)], p)
    return dc*(constant.transpose()*constant)+projected.transpose()*scaled


def trit_five(kernel, signs, p, project):
    # Change only the trit basis, indexing each 5-vector consecutively.
    first, second = signs
    tri = ((1, first, 1), (1, 0, -1), (0, first, -1))
    rows = [[x % p for x in row] for row in tri]
    functional = nmod_mat(rows, p).transpose().solve(nmod_mat(3, 5, kernel, p))
    dc, a, b = [project(list(map(int, h)), second, p) for h in functional.tolist()]
    zero = nmod_mat(5, 5, p)
    blocks = ((dc, zero, zero), (zero, a, b), (zero, b, -a-b))
    central = nmod_mat([[blocks[i//5][j//5][i % 5, j % 5] for j in range(15)] for i in range(15)], p)
    transform = nmod_mat([[rows[i//5][j//5] if i % 5 == j % 5 else 0 for j in range(15)]
                          for i in range(15)], p)
    return transform.transpose()*central*transform


def merge_check(p):
    omega = generator(3, p)
    omega2 = power(omega, 2, p)
    i = root(4, p)
    for j in range(4):
        a, b, c, d = (int(j == k) for k in range(4))
        t = c-d
        merged = ((a-d, b+t), (a-t, b-c))
        for (x, y), eta in zip(merged, (omega, omega2)):
            result = ((x+omega[0]*y) % p, omega[1]*y % p)
            assert result == [(1, 0), omega, eta, mul(omega, eta, p)][j]
        # Both negative binary axes at once. Index c/d along the second axis.
        s = i*(b+c)
        t = i*(b-c)
        values = [a-d+s, a-d-s, a+d+t, a+d-t]
        roots = [(i, i), (-i, -i), (i, -i), (-i, i)]
        assert [v % p for v in values] == [(a+x*b+y*c+x*y*d) % p for x, y in roots]


def line_check(d, n, p, rng):
    points = tuple(product(range(d), repeat=n))
    values = [rng.randint(-(p//2), p//2) for _ in points]
    z = generator(d, p)
    powers = [power(z, k, p) for k in range(d)]
    seen = set()
    planes = {}
    if n == 3:
        # The four planes through the first coordinate line.
        for a, b in ((1, 0), (1, 1), (1, 2), (0, 1)):
            plane = [[0]*d for _ in range(d)]
            for (x, y, t), value in zip(points, values):
                plane[x][(a*y+b*t) % d] += value
            planes[a, b] = plane
    for normal in points[1:]:
        if next(i for i in normal if i) != 1:
            continue
        fibers = [0]*d
        if n == 3:
            a, b, c = normal
            scale = b or c
            unit = pow(scale, -1, d) if scale else 1
            plane = planes[(b*unit % d, c*unit % d) if scale else (1, 0)]
            for x, y in product(range(d), repeat=2):
                fibers[(a*x+scale*y) % d] += plane[x][y]
        else:
            for (x, y), value in zip(points, values):
                fibers[(normal[0]*x+normal[1]*y) % d] += value
        for j in range(1, d):
            freq = tuple(x*j % d for x in normal)
            assert freq not in seen
            seen.add(freq)
            for side in (0, 1):
                image = sum(v*powers[j*k % d][side] for k, v in enumerate(fibers))
                expected = sum(v*powers[sum(a*b for a, b in zip(freq, point)) % d][side]
                               for v, point in zip(values, points))
                assert image % p == expected % p
    assert len(seen) == d**n-1
    return len(seen)


def checks():
    rng = Random(20261221987)
    totals = Counter()
    for p in FIELDS:
        merge_check(p)
        for d, n in ((3, 2), (3, 3), (5, 2)):
            totals["line frequencies"] += line_check(d, n, p, rng)
        for sign in (1, -1):
            table = signed_table((5,), (sign,))
            kernels = [[int(i == j) for i in range(5)] for j in range(5)]
            kernels.extend((kernel_axis(11, sign, p), [rng.randrange(p) for _ in range(5)]))
            for h in kernels:
                result = five_matrix(h, sign, p)
                truth = nmod_mat(5, 5, [s*h[j] % p for s, j in table], p)
                assert result == truth
                assert fifth_root_matrix(h, sign, p) == truth
                totals["five matrices"] += 1
                totals["difference changed"] += fifth_root_matrix(h, sign, p, True) != truth
                totals["derivative changed"] += five_matrix(h, sign, p, True) != truth
                totals["wrong sign changed"] += five_matrix(h, -sign, p) != truth
            assert five_matrix(h, sign, p, True) != truth and five_matrix(h, -sign, p) != truth
            assert fifth_root_matrix(h, sign, p, True) != truth
            for eps in (1, -1):
                signs = (eps, sign)
                table = signed_table((3, 5), signs)
                h = [rng.randrange(p) for _ in range(15)]
                truth = nmod_mat(15, 15, [s*h[j] % p for s, j in table], p)
                for project in (five_matrix, fifth_root_matrix):
                    assert trit_five(h, signs, p, project) == truth
                totals["tensor matrices"] += 1
    print("Field checks", dict(totals))


def quint(k, method):
    """Non-DC part of a single five-point map with k other paired factors."""
    if method == "scaled":
        return Count(4, 28)*(1 << k)+core(k+1)*2
    if method == "fifth":
        return Count(0, 8)*(1 << k)+core(k+2)
    assert method == "derivative"
    # 10 forward, 13 transposed with a shared DC, one derivative-block addition.
    return Count(0, 24)*(1 << k)+core(k)*6+core(k+1)


def terminal(k, fives, methods, dc, fee):
    if not fives:
        return core(k)
    lines = (5**fives-1)//4
    fibers = (5**fives-5)*lines
    choices = []
    for name in methods:
        extra = 0
        if dc:
            extra = 1 if name == "scaled" else 4
        conversion = Count(0, 2*(fibers+extra)*(1 << k))
        choices.append(conversion+core(k)+quint(k, name)*lines)
    return choose(choices, fee)


@cache
def sector(twos, threes, fives, negative, methods, dc, fee):
    size = 2**twos*3**threes*5**fives
    # Tensor products of two trit pairs split with five sums per quartet.
    n = 3**threes
    merged = 5*(threes*2*n//3-(n-1))//4
    prior = 4*threes*n//3+merged
    charge = Count(0, 2*(prior*(size//n)+(twos-bool(negative))*size))
    for k, copies in ((0, 1), (1, (n-1)//2)):
        if copies == 0:
            continue
        width = (1 << k)*5**fives
        split = terminal(k, fives, methods, dc, fee)
        if negative:
            separated = split*2+Count(width, 2*width)*2
            retained = terminal(k+1, fives, methods, dc, fee)
            split = choose((separated, retained), fee)
        charge += split*(copies << (twos-bool(negative)))
    return charge


@cache
def group_cost(group, methods, dc, fee):
    cost = Count(-prod(3 if q == 3 else 2 for q in group))
    for shape, copies in shapes(group).items():
        cost += sector(*shape, methods, dc, fee)*copies
    return cost


@cache
def best_plan(fee, methods, dc):
    plans = []
    for part in PARTITIONS:
        count = sum((group_cost(g, methods, dc, fee)*(R//prod(g)) for g in part), Count())
        plans.append((count.cost(fee), part, count))
    _, part, count = min(plans)
    return part, count


METHODS = ("scaled", "derivative", "fifth")


def report():
    for fee in (.25, .5, 1):
        for methods in (("scaled",), ("derivative",), METHODS[:2], ("fifth",), METHODS):
            for dc in (False, True):
                part, count = best_plan(fee, methods, dc)
                for wide in (1, 2):
                    _, fixed, best, other, depth = prices(wide, fee, count)
                    explicit = count+Count(0, sum(R-R//q for q in GROUP))
                    print(fee, wide, methods, dc, part, count.constants, count.sums,
                          "fixed, optimized, unfused, depth, explicit DC", round(fixed, 3),
                          round(best, 3), round(other, 3), round(depth, 5),
                          round(prices(wide, fee, explicit)[2], 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the signed and interpolation checks")
    checks()
    report()
