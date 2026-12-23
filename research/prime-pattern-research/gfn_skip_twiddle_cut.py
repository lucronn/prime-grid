"""Exact scalar-product counts on a four-layer generalized Fermat butterfly block."""

from collections import Counter
from random import Random


# Multipliers of 2^19 in the eleven primes of gfn_skip_layers.
FIELDS = tuple(1 + k * (1 << 19) for k in
               (2105, 2102, 2097, 2090, 2084, 2081, 2070, 2067, 2049, 2015, 2010))


def angle(order, level, group):
    reverse = int(f"{group:0{level}b}"[::-1], 2)
    return (8 >> level) + reverse * (order >> level)


def constraints(order, parity):
    """Each row has two variable endpoints, their offsets and two fixed values."""
    # First layer, whose outputs feed the two children at level one.
    for pair in (0, 1):
        for side in (0, 1):
            yield 2*pair, 2*pair+1, 4*side, (4+order//2)*side, (0, -8)
    # Third layer, whose outputs feed the fixed final butterflies.
    for branch in (0, 1):
        for side in (0, 1):
            group = 2*branch+side
            targets = tuple(parity*angle(order, 3, 2*group+k) for k in (0, 1))
            yield branch, branch+2, 0, -angle(order, 2, group), targets


def solve(order, parity, full=False):
    """Eliminate levels zero and two and minimize over the residual four-cycle."""
    rows = list(constraints(order, parity))
    domains = [set() for _ in range(4)]

    def spread(i, value, seen):
        domains[i].add(value % order)
        for a, b, x, y, _ in rows:
            if i == a and b not in seen:
                spread(b, value+x-y, seen | {b})
            if i == b and a not in seen:
                spread(a, value+y-x, seen | {a})

    for a, b, x, y, fixed in rows:
        for value in fixed:
            spread(a, value-x, {a})
            spread(b, value-y, {b})
    if full:
        domains = [range(order)]*4

    costs = Counter()
    for a, b, x, y, fixed in rows:
        for i in domains[a]:
            for j in domains[b]:
                labels = [(i+x) % order, (j+y) % order, *(v % order for v in fixed)]
                costs[a, b, i, j] += 4-max(labels.count(v) for v in labels)
    best = 100
    for i in domains[0]:
        for last in domains[3]:
            upper = min(costs[0, 1, i, j]+costs[1, 3, j, last] for j in domains[1])
            lower = min(costs[0, 2, i, k]+costs[2, 3, k, last] for k in domains[2])
            best = min(best, upper+lower)
    return best, max(map(len, domains))


def schedule(q, root, order):
    """Rescale each pair of outputs by root^phase, retaining the unscaled final map."""
    quarter = order//4
    phases = (
        (0, 1+quarter, 0, 3, -8, -8, -8, -8),
        (0, 1+quarter, 0, 3)*2,
        (0, 1, 0, 1+quarter, 0, 1+quarter, 0, 1+quarter),
        (0,)*8,
    )
    counts = []
    steps = []
    previous = [0]*16
    for level, new in enumerate(phases):
        span = 8 >> level
        current = [None]*16
        cost = 0
        for pair, phase in enumerate(new):
            group, offset = divmod(pair, span)
            i = 2*group*span+offset
            j = i+span
            current[i] = current[j] = phase
            a = pow(root, phase-previous[i], q)
            b = pow(root, phase-previous[j]+angle(order, level, group), q)
            cost += int(a not in (1, q-1))+int(b not in (1, q-1))
            steps.append((i, j, a, b, pow(a, -1, q), pow(b, -1, q)))
        counts.append(cost)
        previous = current
    assert counts == [10, 8, 7, 6]
    return steps


def check(q, root, order, rng):
    assert pow(root, order, q) == q-1
    steps = schedule(q, root, order)
    points = [pow(root, 1+int(f"{i:04b}"[::-1], 2)*(order//8), q) for i in range(16)]
    assert len(set(points)) == 16 and all(pow(p, 16, q) == pow(root, 16, q) for p in points)
    for k in range(17):
        values = [int(i == k) for i in range(16)] if k < 16 else [rng.randrange(q) for _ in range(16)]
        data = values.copy()
        for i, j, a, b, _, _ in steps:
            left, right = a*data[i], b*data[j]
            data[i], data[j] = (left+right) % q, (left-right) % q
        expected = []
        for point in points:
            acc = 0
            for value in reversed(values):
                acc = (acc*point+value) % q
            expected.append(acc)
        assert data == expected
        for i, j, _, _, a, b in reversed(steps):
            data[i], data[j] = a*(data[i]+data[j]) % q, b*(data[i]-data[j]) % q
        assert data == [16*x % q for x in values]


def main():
    rng = Random(20261221)
    tested = 0
    for depth in range(15):
        order = 16 << depth
        costs = [solve(order, p) for p in (0, 1)]
        assert [x for x, _ in costs] == [12, 19]
        if order <= 64:
            assert [solve(order, p, full=True)[0] for p in (0, 1)] == [12, 19]
        for q in FIELDS:
            g = next(x for x in range(2, 128) if pow(x, q//2, q) == q-1)
            unit = pow(g, (q-1)//(2*order), q)
            for power in sorted({1, max(1, (1 << (depth+1))-1)}):
                check(q, pow(unit, power, q), order, rng)
                tested += 1
        print("Depth, costs and maximum domain sizes", depth, *costs)
    print("Fields, blocks, forward and inverse words each", len(FIELDS), tested, tested*17*16)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic checks")
    main()
