"""Synthesize and replay shared integer circuits for the signed Rader sectors."""

from collections import Counter
from itertools import product
from math import log2, prod
from random import Random

from flint import fmpz_mat

from gfn_discovery_odd_189_cost import B, EARLY_YEARS, optimum, reference
from gfn_discovery_smooth_joint import FIELDS, GROUP, PARTS, REDUCED, evaluation, maps
from gfn_discovery_smooth_joint_cost import bill, bits, charge, gram_minor, possible_units
from gfn_discovery_smooth_maps import CONTROL, phi
from gfn_discovery_smooth_twist import ADOPTED, HALF, K, ODD, arithmetic, late_bill


def synthesize(rows):
    """Use signed 1-based wire indices. Share equal subexpressions up to sign."""
    inputs = len(rows[0])
    edges = []
    seen = {}

    def add(x, y):
        if not x or not y:
            return x or y
        if abs(x) > abs(y):
            x, y = y, x
        sign = 1 if x > 0 else -1
        key = (sign*x, sign*y)
        if key not in seen:
            edges.append(key)
            seen[key] = inputs+len(edges)
        return sign*seen[key]

    def plane(values):
        while len(values) > 1:
            if len(values) % 2:
                values.append(0)
            values = [add(x, y) for x, y in zip(values[::2], values[1::2])]
        return values[0]

    def wire(row):
        # Nonadjacent signed binary digits reduce the number of active inputs.
        columns = row
        low_to_high = []
        while any(columns):
            digits = [2-x % 4 if x % 2 else 0 for x in columns]
            low_to_high.append(plane([digit*(j+1) for j, digit in enumerate(digits)]))
            columns = [(x-d)//2 for x, d in zip(columns, digits)]
        result = 0
        for value in reversed(low_to_high):
            result = add(add(result, result), value)
        assert result
        return result

    outputs = [wire(row) for row in rows]
    return edges, outputs


def signed(values, wire):
    return values[wire] if wire > 0 else -values[-wire]


def run(inputs, edges, outputs, reduce):
    values = [0]+inputs
    for x, y in edges:
        values.append(reduce(signed(values, x)+signed(values, y)))
    return [signed(values, index) for index in outputs]


def transpose(row, inputs, edges, outputs, reduce):
    """Reverse each edge and accumulate all contributions reaching a wire."""
    size = inputs+len(edges)
    values = [None]*(size+1)
    additions = 0

    def scatter(i, x):
        nonlocal additions
        j = abs(i)
        value = x if i > 0 else -x
        if values[j] is None:
            values[j] = value
        else:
            values[j] = reduce(values[j]+value)
            additions += 1

    for index, value in zip(outputs, row, strict=True):
        scatter(index, value)
    for j in range(size, inputs, -1):
        assert values[j] is not None
        x, y = edges[j-inputs-1]
        scatter(x, values[j])
        scatter(y, values[j])
    assert all(x is not None for x in values[1:inputs+1])
    assert additions == len(edges)+len(outputs)-inputs
    return values[1:inputs+1]


def volume(projection, joint, orders):
    determinant = int((joint.transpose()*joint).det())
    expected = int(projection.det())**2
    for d in orders:
        n = phi(d)
        e = evaluation(n, n-1)
        value = int((e.transpose()*e).det())
        assert bits(value) >= gram_minor(n)
        expected *= value
    assert expected == determinant


def check_growth(width, edges):
    """G stores three times the current Gram matrix, starting at 4I."""
    identity = [[int(i == j) for i in range(width)] for j in range(width)]
    wires = [[0]*width]+identity
    gram = fmpz_mat(identity)*4
    det = gram.det()
    for x, y in edges:
        w = [(a if x > 0 else -a)+(b if y > 0 else -b)
             for a, b in zip(wires[abs(x)], wires[abs(y)])]
        wires.append(w)
        row = fmpz_mat([w])
        gram += 3*row.transpose()*row
        new = gram.det()
        assert 4*new <= (16 if abs(x) == abs(y) else 11)*det
        det = new
    return len(edges)


def replay(rows, edges, outputs, p, rng):
    """Prove the integer coefficient matrices with carry-free packed basis vectors."""
    width = len(rows[0])
    height = len(rows)
    stride = 48

    def packed(k):
        return [1 << (stride*j) for j in range(k)]

    def verify(result, expected_rows):
        for value, row in zip(result, expected_rows, strict=True):
            assert value == sum(x << (stride*j) for j, x in enumerate(row))

    # Replacing every sign by + bounds every intermediate coefficient in both circuits.
    positive = [(abs(i), abs(j)) for i, j in edges]
    targets = list(map(abs, outputs))
    unchanged = int
    limit = 1 << (stride-1)
    assert max(run([1]*width, positive, targets, unchanged)) < limit
    assert max(transpose([1]*height, width, positive, targets, unchanged)) < limit
    assert max(abs(x) for row in rows for x in row) < limit
    verify(run(packed(width), edges, outputs, unchanged), rows)
    verify(transpose(packed(height), width, edges, outputs, unchanged), zip(*rows))

    def center(value):
        assert abs(value) < p < 1 << 31
        return (value+p//2) % p-p//2

    x = [rng.randint(-(p//2), p//2) for _ in range(width)]
    y = [rng.randint(-(p//2), p//2) for _ in range(height)]
    result = run(x, edges, outputs, center)
    back = transpose(y, width, edges, outputs, center)
    expected = [sum(a*b for a, b in zip(row, x)) % p for row in rows]
    assert [a % p for a in result] == expected
    assert [a % p for a in back] == [sum(a*b for a, b in zip(row, y)) % p for row in zip(*rows)]
    if edges:
        # The last gate has no downstream cancellation and is directly observed.
        a, b = edges[-1]
        changed = [*edges[:-1], (a, -b)]
        assert run(x, changed, outputs, center) != result
    return int(bool(edges))


def validate(group, rng):
    sums = Counter()
    for signs in product((0, 1, -1), repeat=len(group)):
        lengths = tuple((p-1)//2 if sign else 1 for p, sign in zip(group, signs))
        projection, joint, orders = maps(lengths, signs)
        rows = [[int(x) for x in row] for row in joint.tolist()]
        size = prod(lengths)
        edges, outputs = synthesize(rows)
        volume(projection, joint, orders)
        coordinate_rows = sum(sum(map(bool, row)) == 1 for row in rows)
        if len(orders) == 1:
            sums["possible units"] += size
            assert coordinate_rows <= size
        else:
            assert coordinate_rows == 0
        sums["entries"] += len(rows)*size
        nonzero = sum(bool(x) for row in rows for x in row)
        sums["unshared"] += 2*nonzero-size-len(rows)
        sums["pre"] += len(edges)
        sums["post"] += len(edges)+len(rows)-size
        sums["mutations"] += replay(rows, edges, outputs, max(FIELDS), rng)
        if size <= 6:
            sums["growth"] += check_growth(size, edges)
    assert sums["possible units"] == possible_units(group)
    assert sums["unshared"] >= bill((group,), "unshared")[1]
    lower = bill((group,), "ordered")[1]
    cost = sums["pre"]+sums["post"]
    assert cost >= lower
    print("Group, counts, lower", group, dict(sums), lower)
    return cost


def report():
    rng = Random(20261221986)
    repeated = [(j, j) for j in range(2, 66)]+[(1, 66), (66, -67)]
    assert check_growth(2, repeated) == 66
    part = ((3,), *PARTS)
    r = prod(GROUP)
    additions = sum(validate(group, rng)*(r//prod(group)) for group in part)
    for p in ODD:
        for sign in (-1, 1):
            volume(*maps(((p-1)//2,), (sign,)))
    for signs in product((0, 1, -1), repeat=len(REDUCED)):
        lengths = tuple((p-1)//2 if sign else 1 for p, sign in zip(REDUCED, signs))
        volume(*maps(lengths, signs))
    constants, lower = bill(part, "ordered")
    print("Constants, addition count, round trip per word", constants, additions, 2*additions/r)
    work = float(arithmetic())
    extra = float(late_bill(4*HALF)-late_bill(HALF))
    base = float(ADOPTED)-EARLY_YEARS-float(late_bill(HALF))
    scale = (44+log2(HALF))/B
    old, _ = optimum(base*scale, 1, 21)
    layout = (GROUP, 2, FIELDS, None, None)
    for wide, fee in product((1, 2), (.25, .5, 1)):
        cost = charge(layout, wide, fee, "ordered", part)[0]
        cost += 2*fee*(additions-lower)*len(FIELDS)*4
        control = reference(wide)-11*CONTROL+fee*CONTROL*(88+36*11)
        change = work*(cost/control-1)
        best, depth = optimum((base+change)*scale, 1, K)
        print("Wide, fee, fixed and optimized gaps, depth", wide, fee,
              round(change+extra, 3), round(best-old, 3), round(depth, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable circuit checks")
    report()
