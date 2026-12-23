"""Two projective directions from the ends of the ternary sphere walk."""

from collections import Counter, defaultdict
from itertools import product
from math import gcd
from time import process_time

from flint import arb, ctx, fmpz, fmpz_mat, nmod_mat

from grid_parallel_sqjointmoment import orientation
from grid_parallel_sqjointword import ROOT, branch_step, flip, reflect, slope, third


def combine(a, b, modulus, front):
    if front:
        return 2 * (a + b) * pow(2 - 3 * a * b, -1, modulus) % modulus
    return (a + b) * pow(1 - a * b, -1, modulus) % modulus


def multiples(modulus, front):
    generator = 1 if front else 3
    order = modulus if front else modulus // 3
    values = [0]
    for _ in range(1, order):
        values.append(combine(values[-1], generator, modulus, front))
    assert len(set(values)) == order
    assert combine(values[-1], generator, modulus, front) == 0
    return values, {v: i for i, v in enumerate(values)}


def tail_value(word, modulus):
    column = (1, 1, 1)
    for branch in word:
        column = branch_step(column, branch)
    return column[2] * pow(column[1], -1, modulus) % modulus


def phase_removed(value, modulus):
    return (value - 1) * pow(value + 1, -1, modulus) % modulus


def lift_square(unit, modulus):
    """One of the two square roots, by Newton iteration from 1 modulo 3."""
    root = 1
    precision = 3
    assert unit % 3 == 1
    while precision < modulus:
        precision = min(precision**2, modulus)
        root = (root + unit * pow(root, -1, precision)) * pow(2, -1, precision) % precision
    assert (root**2 - unit) % modulus == 0
    return root


def joint_norm(u, v, modulus):
    """Try the first LLL vector. Only return a small primitive exact identity."""
    square = modulus**2
    unit = (2 + 3 * u**2) * pow(1 + v**2, -1, square) % square
    a = lift_square(unit, square)
    correction = 3 * u * pow(a, -1, modulus) % modulus
    basis = [(u, 1, a, a * v),
             (modulus, 0, modulus * correction, 0),
             (0, 0, -modulus * v, modulus),
             (0, 0, square, 0)]
    rows = [[z, z, z, d, d, x, y] for z, d, x, y in basis]
    reduced = fmpz_mat(rows).lll()
    z, d, x, y = (int(reduced[0, i]) for i in (0, 3, 5, 6))
    norm = x*x + y*y
    if norm != 3*z*z + 2*d*d or 2 * norm >= square:
        return None
    assert gcd(z, d, x, y) == 1 and d % 3 and x % 3
    assert (u * d - z) % modulus == (v * x - y) % modulus == 0
    return norm


def root_log(value, h, order):
    """Find one solution of h*j=value. All solutions agree at lower precision."""
    factor = gcd(h, order)
    assert value % factor == 0
    return (value // factor) * pow(h // factor, -1, order // factor) % (order // factor)


def incidences(depth):
    layer = [(ROOT, ())]
    for _ in range(depth):
        layer = [(branch_step(point, i), word + (i,))
                 for point, word in layer for i in range(3)]
    for (t, x, y), word in layer:
        assert orientation(x, y) == (-1)**(1 + word.count(0))
        assert orientation(x, y) == (-1)**((depth + 1 + (t - 1)//2) % 2)
        g = gcd(x, y)
        a, b = x // g, y // g
        normal = (0, b, -a)
        for branch in reversed(word):
            normal = third(flip(reflect(normal), branch))
        z, d = normal[2], normal[0] - normal[2]
        norm = a*a + b*b
        assert norm == 3*z*z + 2*d*d
        assert (3**(depth + 1)*z*a + t*b*d) % norm == 0
        yield t, word, norm, z, d, a, b


def control(depth):
    modulus = 3**depth
    front, front_log = multiples(modulus, True)
    back, back_log = multiples(modulus, False)
    circles = defaultdict(list)
    counts = Counter()
    for t, word, norm, z, d, a, b in incidences(depth):
        u = slope(word)
        v = tail_value(word[1:], modulus)
        assert (z - d*u) % modulus == (b - a*v) % modulus == 0
        circles[t].append((norm, front_log[u], back_log[phase_removed(v, modulus)]))
        counts["points"] += 1
    for t, rows in circles.items():
        count = len(rows)
        if count % 2 == 0:
            continue
        factors = {int(p): v for p, v in fmpz(6*modulus**2 - t*t).factor()}
        p, = (q for q in factors if factors[q] % 2)
        h = (factors[p] + 1) // 2
        for q in factors:
            if q % 8 == 1:
                h *= factors[q] + 1
        assert count % h == 0
        (original_u, original_v), = [(u, v) for n, u, v in rows if n == p]
        sign = 1 if (count - h) % 4 == 0 else -1
        u = sum(row[1] for row in rows) % modulus
        v = sum(row[2] for row in rows) % (modulus // 3)
        assert (u - sign*h*original_u) % modulus == 0
        assert (v - sign*h*original_v) % (modulus // 3) == 0
        counts["marks"] += 1
        counts["multiple representations"] += count > 1
        counts["3 divides h"] += h % 3 == 0
        precision = modulus // gcd(h, modulus)
        if 2 * p < precision**2:
            first = front[root_log(u, h, modulus)] % precision
            last = back[root_log(v, h, modulus // 3)] % precision
            last = combine(last, sign, precision, False)
            assert joint_norm(first, last, precision) == p
            counts["decoded"] += 1
            counts["decoded with nonunit h"] += h % 3 == 0
    if depth >= 3:
        for row in (1, 19):
            entries = [entry for t, terms in circles.items() if t % 36 == row
                       for entry in terms]
            direct_front = front[sum(r[1] for r in entries) % modulus] % 27
            direct_back = back[sum(r[2] for r in entries) % (modulus // 3)] % 27
            assert endpoint_logs(3, depth, row) == (direct_front, direct_back)
            counts["direct row comparisons"] += 1
    return counts


def cone():
    points = [v for v in product((1, 4, 7), repeat=3)
              if sum(a*a for a in v) % 9 == 0]
    def move(point, i):
        return points.index(tuple(x % 9 for x in branch_step(point, i)))
    maps = [[move(point, i) for point in points] for i in range(3)]
    first = [move(ROOT, i) for i in range(3)]
    return points, maps, first


def transitions(maps, signed):
    matrix = [[0]*9 for _ in range(9)]
    for i, branch in enumerate(maps):
        for x, y in enumerate(branch):
            matrix[x][y] += -1 if signed and i == 0 else 1
    return matrix


def endpoint_logs(k, depth, row):
    """Read both angular products using separate endpoint counts modulo 3^k."""
    points, maps, first = cone()
    modulus = 3**k
    front, front_log = multiples(modulus, True)
    back, back_log = multiples(modulus, False)
    target = [i for i, point in enumerate(points) if point[0] == row % 9]
    mid = depth - k
    totals = [0, 0]
    for signed in (False, True):
        matrix = nmod_mat(transitions(maps, signed), modulus) ** mid
        multiplier = pow(2, -1, modulus)
        if signed:
            multiplier *= (-1)**((depth + (row - 1)//2) % 2)
        to_end = [sum(int(matrix[i, j]) for j in target) for i in range(9)]
        initial = [(-1 if signed and i == 0 else 1) for i in range(3)]
        from_start = [sum(initial[i] * int(matrix[first[i], j]) for i in range(3))
                      for j in range(9)]
        for word in product(range(3), repeat=k):
            state = first[word[0]]
            for i in word[1:]:
                state = maps[i][state]
            weight = -1 if signed and word.count(0) % 2 else 1
            totals[0] += multiplier * weight * to_end[state] * front_log[slope(word)]
        for word in product(range(3), repeat=k-1):
            destinations = list(range(9))
            for i in word:
                destinations = [maps[i][state] for state in destinations]
            count = sum(from_start[i] for i, j in enumerate(destinations) if j in target)
            weight = -1 if signed and word.count(0) % 2 else 1
            value = phase_removed(tail_value(word, modulus), modulus)
            totals[1] += multiplier * weight * count * back_log[value]
    return front[totals[0] % modulus], back[totals[1] % (modulus // 3)]


def check_symmetry():
    states = {(tuple(x % 8 for x in ROOT), 0)}
    while True:
        children = {(tuple(x % 8 for x in branch_step(point, i)), 1 - parity)
                    for point, parity in states for i in range(3)}
        if children <= states:
            break
        states.update(children)
    assert len(states) == 16
    for (t, x, y), parity in states:
        assert orientation(x, y) == (-1)**((parity + 1 + (t - 1)//2) % 2)
    points, maps, first = cone()
    unsigned = nmod_mat(transitions(maps, False), 3)
    signed = nmod_mat(transitions(maps, True), 3)
    assert unsigned**3 == unsigned*0
    assert signed**6 == signed**3
    swap = fmpz_mat([[int((t, y, x) == target) for target in points]
                     for t, x, y in points])
    for signed in (False, True):
        matrix = fmpz_mat(transitions(maps, signed))
        initial = [0]*9
        for i, state in enumerate(first):
            initial[state] += -1 if signed and i == 0 else 1
        difference = fmpz_mat([initial]) * (matrix**0 - swap)
        assert matrix * swap == swap * matrix
        assert difference * matrix**2 == -3 * difference


def split_rows():
    """Ternary cone modulo 9, t modulo 8, x modulo 4 and y fixed at 2 modulo 4."""
    points, maps, _ = cone()
    states = list(product(range(9), (1, 3, 5, 7), (1, 3)))
    matrix = []
    for state, t, x in states:
        row = [0]*len(states)
        for i in range(3):
            a, b, _ = branch_step((t, x, 2), i)
            row[states.index((maps[i][state], a % 8, b % 4))] += 1
        matrix.append(row)
    initial = [0]*len(states)
    for i in range(3):
        point = branch_step(ROOT, i)
        state = points.index(tuple(x % 9 for x in point))
        initial[states.index((state, point[0] % 8, point[1] % 4))] += 1
    def distribution(modulus, start, period):
        operator = nmod_mat(matrix, modulus)
        source = nmod_mat([initial], modulus)
        base = source * operator**(start - 1)
        assert base * operator**period == base
        depth = (pow(3, 201_326_595, 2 * period) - 1) // 2
        offset = (depth - start) % period
        return list(map(int, (base * operator**offset).entries()))
    counts = distribution(4, 1, 24)
    trits = distribution(3, 7, 6)
    for row, target in ((1, (1, 3)), (37, (0, 6)), (19, (0, 3)), (55, (0, 6))):
        count = value = 0
        for j, (state, t, _) in enumerate(states):
            a, x, y = points[state]
            if (row % 9, row % 8) == (a, t):
                count += counts[j]
                value += trits[j] * phase_removed(y * pow(x, -1, 9) % 9, 9)
        assert (count % 4, value % 9) == target
        print("t mod 72, count mod 4, phase-removed back mod 9", row, *target)


def giant():
    depth_bound = (arb(3)**201_326_595 - 1) / 2
    trits_lost = (2*depth_bound + 2)/7 + (2*depth_bound + 2).log()/arb(3).log()
    assert depth_bound/3 - 1 - trits_lost > 209_590_328
    assert 73**2 > 3**7
    for k in (3, 4, 5, 6, 7):
        modulus = 3**k
        depth = 4 * modulus + (modulus - 1)//2
        if depth % 2 == 0:
            depth += modulus
        a, b = endpoint_logs(k, depth, 1)
        c, d = endpoint_logs(k, depth, 19)
        assert (a + c) % modulus == 0 and b == d == 0
        v = combine(b, 1, modulus, False)
        assert joint_norm(a, v, modulus) is None
        print("k, row 1 front, phase-removed back, back", k, a, b, v)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.prec = 160
    ctx.threads = 1
    start = process_time()
    cap = arb(10)**200_000_000
    assert arb(9)**209_590_327 < 2*cap < arb(9)**209_590_328
    total = Counter()
    for depth in range(1, 10):
        total.update(control(depth))
    print("Sphere checks", dict(total))
    check_symmetry()
    split_rows()
    giant()
    print("CPU seconds", process_time() - start)
