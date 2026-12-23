"""Exact moment and toy reader checks for two translated subset-sum cubes."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, isqrt


M = 173058889
LOW = F(13404079617, 10**17) * F(999999, 10**6)
HIGH = F(13404080092, 10**17) * F(1000001, 10**6)


def root_up(x):
    scale = 10**18
    return F(isqrt(x.numerator * scale**2 // x.denominator) + 1, scale)


def rectangles(dimension):
    return (6**dimension - 2 * 4**dimension + 2**dimension) // 8


def projection_error(words):
    failures = {}
    sums = {1: F(17, 2 * M) + F(2**23, 2**64)}
    for exponent in range(2, words + 1):
        sums[exponent] = F(2**exponent, (2 * M)**exponent) + F(2**(exponent - 1 + 23), 2**(64 * exponent))
    for rank in range(1, 5):
        failures[rank] = sum(sums[k] for k in range(words - rank + 1, words + 1))
    return [sum(failures[j] / LOW**(r - j + 1) for j in range(1, r + 1))
            for r in range(1, 5)]


def bounds(dimension, errors):
    e1, e2, e3, e4 = errors
    n = 2**dimension
    mu_low, mu = n * LOW, n * HIGH
    pairs, triples = comb(n, 2), comb(n, 3)
    t_low = (1 - e1) * pairs * LOW**2
    t_high = (1 + e1) * pairs * HIGH**2
    g_low = (1 - e2) * triples * LOW**3
    g_high = (1 + e2) * triples * HIGH**3
    fourth = (1 + e3) * comb(n, 4) * HIGH**4 + (1 + e2) * rectangles(dimension) * HIGH**3
    singleton = mu_low - 2 * t_high + 3 * g_low - 4 * fourth
    single_upper = mu - 2 * t_low + 3 * g_high
    even = 1 - mu + 2 * t_low - 4 * g_high
    parallel = (6**dimension - 4**dimension) // 2
    rank_three = 18 * 24**dimension + 11**4 * 16**dimension
    rank_two = 12 * 10**dimension + 5**4 * 8**dimension
    var_t = (e2 + 2 * e1) * (pairs * HIGH**2)**2 + (1 + e1) * parallel * HIGH**3
    var_g = (e4 + 2 * e2) * (triples * HIGH**3)**2
    var_g += ((1 + e3) * rank_three * HIGH**5 + (1 + e2) * rank_two * HIGH**4) / 36
    dt, dg = root_up(var_t), root_up(var_g)
    spread = 2 * dt + 3 * dg
    ds = (spread + root_up(spread**2 + 16 * single_upper * fourth)) / 2
    loss = F(2002, 10**6) + 2 * n * F(13404080092, 10**17) / 2**23
    loss += F(1, 2**60) + F(1, 2**259)
    independent = singleton * (1 + even) - loss
    halves = singleton * (2 - mu + mu**2 / 2) - loss
    shared = independent - ds * (2 * dt + 4 * dg)
    loose = independent - mu / 2 * (2 * dt + 4 * dg)
    print("dimension, inflation", dimension, [float(e) for e in errors])
    print("singleton, even, fourth, parallelograms", float(singleton), float(even),
          float(fourth), rectangles(dimension))
    print("sigma(t,g,s)", [float(value) for value in (dt, dg, ds)])
    if not e4:
        print("independent, common halves", float(independent), float(halves))
    print("loose shared, shared", float(loose), float(shared))
    if dimension == 22:
        assert shared > F(1, 2)
        if e4 == 0:
            assert halves > F(1, 2)
    else:
        any_prime = (2 * mu - (1 - e1) * comb(2 * n, 2) * LOW**2
                     + (1 + e2) * comb(2 * n, 3) * HIGH**3)
        print("any prime ceiling", float(any_prime))
        assert any_prime < F(434, 1000)


def physical():
    assert all(M % j for j in range(2, isqrt(M) + 1))
    assert 2 * M + 1 > 2**28 and M < 28 * 2**23
    errors = projection_error(5)
    assert max(errors) < F(1, 10**7)
    for dimension in (21, 22):
        bounds(dimension, [F(0)] * 4)
    bounds(22, errors)
    bounds(22, projection_error(4))
    powers = 2 * (1 + 332192807 * F(66899224, 10**10)) + 110909660 * F(5, 1000)
    room = 31557600 - 75 * 86400 - 1 - powers - 2**23 * F(10003, 10**7)
    for seeds in (46, 25, 24, 7, 6):
        size = seeds * ((M + 7) // 8) + (22 * 8 * (seeds - 2) if seeds < 8 else 0)
        print("seeds, packed input bytes, residual seconds", seeds, size, float(room - seeds * 4700))
    print("proof and replay, 64-bit limb updates", float(powers), 88 * ((M + 63) // 64))


def rank_mod(matrix, prime):
    rows = [list(row) for row in matrix]
    leading = 0
    for column in range(len(rows[0])):
        pivot = next((i for i in range(leading, len(rows)) if rows[i][column] % prime), None)
        if pivot is None:
            continue
        rows[leading], rows[pivot] = rows[pivot], rows[leading]
        inverse = pow(rows[leading][column], -1, prime)
        for i in range(leading + 1, len(rows)):
            scale = rows[i][column] * inverse % prime
            rows[i] = [(x - scale * y) % prime for x, y in zip(rows[i], rows[leading])]
        leading += 1
    return leading


def differences(vertices):
    return [tuple(a - b for a, b in zip(vertex, vertices[0])) for vertex in vertices[1:]]


def shape_checks():
    columns = Counter((b - a, c - a) for a, b, c in product((0, 1), repeat=3))
    linear = {}
    for u, v in product(range(-5, 6), repeat=2):
        if u or v:
            weights = Counter()
            for (a, b), multiplicity in columns.items():
                weights[u * a + v * b] += multiplicity
            linear[(u, v)] = weights
    counts = Counter()
    for (u, v), a in linear.items():
        for (x, y), b in linear.items():
            if gcd(u, v, x, y) != 1 or (u, v) < (0, 0):
                continue
            counts[sum(amt * b[value] for value, amt in a.items())] += 1
    assert counts[24] == 18 and max(set(counts) - {24}) <= 16
    graphs = Counter()
    for a, b, c, d in product(range(-2, 3), repeat=4):
        if abs(a * d - b * c) == 1:
            size = sum(weight * columns[a * i + b * j, c * i + d * j]
                       for (i, j), weight in columns.items())
            graphs[size] += 1
    assert graphs[10] == 12 and max(set(graphs) - {10}) <= 8
    print("hyperplanes and graphs", sorted(counts.items()), sorted(graphs.items()))
    bad_even = 0
    for dim in (2, 3, 4):
        vertices = list(product((0, 1), repeat=dim))
        for triple in combinations(vertices, 3):
            assert rank_mod(differences(triple), 3) == 2
        exceptional = 0
        for quartet in combinations(vertices, 4):
            matrix = differences(quartet)
            rank = rank_mod(matrix, 17)
            planar = any(all(a + b == c + d for a, b, c, d in zip(
                quartet[0], quartet[j], *[quartet[i] for i in range(1, 4) if i != j]))
                         for j in range(1, 4))
            assert (rank == 2) == planar and rank_mod(matrix, 3) == rank_mod(matrix, 5) == rank
            bad_even += int(rank_mod(matrix, 2) != rank)
            exceptional += int(planar)
        assert exceptional == rectangles(dim)
        if dim == 3:
            triples = [differences(t) for t in combinations(vertices, 3)]
            ranks = Counter(rank_mod(left + right, 17) for left in triples for right in triples)
            assert sum(ranks.values()) == comb(len(vertices), 3)**2
            assert 36 * ranks[2] <= sum(amount * size**dim for size, amount in graphs.items())
            assert 36 * ranks[3] <= sum(amount * size**dim for size, amount in counts.items())
            print("paired triple ranks", sorted(ranks.items()))
    assert bad_even
    print("even modulus failures", bad_even)


def projection_checks():
    # Project three original slopes onto two seeds modulo a composite period.
    modulus = 35
    failures = [0, 0]
    examples = {}
    for entries in product(range(4), repeat=6):
        a, b, c, d, e, f = entries
        rows = ((a - c, b - d), (a - e, b - f))
        bad_one = gcd(*rows[0], modulus) > 1
        determinant = rows[0][0] * rows[1][1] - rows[0][1] * rows[1][0]
        bad_two = gcd(determinant, modulus) > 1
        failures[0] += int(bad_one)
        failures[1] += int(bad_two)
        examples[(bad_one, gcd(determinant, modulus))] = rows
    assert failures[0] <= 4**6 * F(2, 4**2)
    assert failures[1] <= 4**6 * (F(2, 4**2) + F(2, 4))
    for (bad_one, common), rows in examples.items():
        image = Counter(((rows[0][0] * a + rows[0][1] * b) % modulus,
                         (rows[1][0] * a + rows[1][1] * b) % modulus)
                        for a, b in product(range(modulus), repeat=2))
        assert len(set(image.values())) == 1
        assert (len(image) == modulus**2) == (common == 1)
        assert (len({a for a, b in image}) < modulus) == bad_one
    print("projected matrices, nested failures, image checks", 4**6, failures, len(examples))


def multiply_shift(mask, shift, period):
    moved = {(i + shift) % period for i in mask}
    return mask ^ moved


def product_masks(weights, period):
    whole = {0}
    for w in weights:
        whole = multiply_shift(whole, w, period)
    selected = []
    for bit in range(len(weights)):
        omitted = {0}
        for j, w in enumerate(weights):
            if j != bit:
                omitted = multiply_shift(omitted, w, period)
        selected.append(whole ^ omitted)
    suffix = [{0} for _ in range(len(weights) + 1)]
    for j in reversed(range(len(weights))):
        suffix[j] = multiply_shift(suffix[j + 1], weights[j], period)
    prefix = {0}
    for j, weight in enumerate(weights):
        omitted = set()
        for left in prefix:
            omitted ^= {(left + right) % period for right in suffix[j + 1]}
        assert selected[j] == whole ^ omitted
        prefix = multiply_shift(prefix, weight, period)
    return whole, selected


def panel_checks():
    totals = Counter()
    for dimension, period in ((2, 15), (3, 5)):
        end = 7 + period * 4
        tape = [0] * period
        for x, z in product(range(-end, end + 1), repeat=2):
            index = 2 * x * x + x + 9 * z * z - 2 * z
            if 7 <= index < end and (index - 7) % 4 == 0:
                tape[(index - 7) // 4] ^= 1
        assert 0 < sum(tape) < period
        n = 2**dimension
        p = F(sum(tape), period)
        totals_by_order = [0] * 5
        count_slopes = period**dimension
        for weights in product(range(period), repeat=dimension):
            whole, selected = product_masks(weights, period)
            replies = []
            for offset in range(period):
                hits = [i for i in range(n) if tape[(offset + sum(w for j, w in enumerate(weights)
                                                                if (i >> j) & 1)) % period]]
                word = 0
                for i in hits:
                    word ^= i
                parity = sum(tape[(offset + i) % period] for i in whole) % 2
                reversed_sign = sum(tape[(offset - i) % period] for i in whole) % 2
                totals["wrong sign"] += int(reversed_sign != parity)
                address = sum((sum(tape[(offset + i) % period] for i in mask) % 2) << j
                              for j, mask in enumerate(selected))
                assert parity == len(hits) % 2 and address == word
                for order in range(1, 5):
                    totals_by_order[order] += comb(len(hits), order)
                replies.append((hits, parity, address))
                totals["arm replies"] += 1
            moments = [F(sum(comb(len(entry[0]), k) for entry in replies), period)
                       for k in range(1, 5)]
            s = F(sum(len(entry[0]) == 1 for entry in replies), period)
            o = F(sum(entry[1] for entry in replies), period)
            mu, t, g, h = moments
            assert mu == n * p and mu - 2 * t + 3 * g - 4 * h <= s <= mu - 2 * t + 3 * g
            assert o <= mu - 2 * t + 4 * g
            wins = 0
            for left, right in product(replies, repeat=2):
                chosen = left if left[1] else right
                if len(chosen[0]) == 1:
                    wins += 1
                    assert chosen[0][0] == chosen[2]
                    totals["zero address"] += int(chosen[2] == 0)
                totals["paired replies"] += 1
            assert F(wins, period**2) == s * (2 - o)
        for k in range(1, 4):
            assert F(totals_by_order[k], period * count_slopes) == comb(n, k) * p**k
        assert F(totals_by_order[4], period * count_slopes) <= (
            comb(n, 4) * p**4 + rectangles(dimension) * p**3)
    assert totals["wrong sign"] and totals["zero address"]
    print("tape controls", dict(totals))


if __name__ == "__main__":
    physical()
    shape_checks()
    projection_checks()
    panel_checks()
