"""Odd strike modules coupled to one or two signed low address bits."""

from collections import Counter
from itertools import combinations

from flint import nmod_mat

from quadratic_line_radius_strip_singular_grid_cmspinoddcommute import (
    compose, elements, local, operator, permutations, restrict,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddneighbor import (
    act, basis, neighbors, pair, physical, signed,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddskip import (
    action, consecutive, reduce_poly, relation, square,
)


def multiply(a, b):
    total = 0
    for i in elements(a):
        total ^= b << i
    return total


def minimal(rows):
    entries = [[(row >> i) & 1 for i in range(len(rows))] for row in rows]
    return sum(int(c) << i for i, c in enumerate(nmod_mat(entries, 2).minpoly()))


def xor(left, right):
    return [a ^ b for a, b in zip(left, right)]


def commuting_replay():
    for q in (7, 17):
        points = local(q)[0]
        reflect = permutations(q, 1)[1]
        tau = [1 << j for j in reflect]
        fixed = {max(i, j): (1 << i) | (1 << j) for i, j in enumerate(reflect)}
        mask = sum(int((2-physical(v)[1]**2) % q != 0) << i for i, v in enumerate(points))
        for kind in (1, 0):
            actions = {}
            for p in (3, 11, 13, 19):
                rows = operator(q, p)
                cross = correction(p, q, kind)
                assert compose(tau, cross) == compose(cross, tau)
                assert compose(tau, rows) == compose(rows, tau)
                actions[p] = rows, cross
                fixed_poly = restrict(rows, fixed).minpoly()
                reduced = sum(int(c) << i for i, c in enumerate(fixed_poly))
                r = relation(rows, mask)[0]
                g = residual(rows, cross, r, mask)
                extra = relation(rows, g)[0]
                assert reduce_poly(reduced, extra) == 0
                print("Fixed and extra", q, kind, p, hex(reduced), hex(extra))
            for (a, b), (c, d) in combinations(actions.values(), 2):
                assert compose(a, c) == compose(c, a)
                assert xor(compose(a, d), compose(b, c)) == xor(compose(c, b), compose(d, a))
            if q == 7:
                rows, cross = actions[19]
                projector = compose(compose(rows, rows), rows)
                assert compose(projector, projector) == projector
                assert not action(projector, mask)
                for _ in range(3):
                    rows, cross = compose(rows, rows), xor(compose(rows, cross), compose(cross, rows))
                assert rows == projector
                assert xor(compose(rows, cross), compose(cross, rows)) == cross
                assert action(cross, mask)
                print("Leaked entries", action(cross, mask).bit_count())


def joint_orbit(p, primes):
    # Every translate is indexed by the image of its distinguished projective pole.
    starts = []
    actions = []
    for q in primes:
        points, index = local(q)
        root = next(t for t in range(q) if t*t % q == 2)
        pole = next(v for v in points if physical(v)[1] % q in (root, q-root)
                    and physical(v)[0] % q == physical(v)[2] % q == 0)
        starts.append(index[pole])
        actions.append(permutations(q, p))
    first = tuple(starts)
    seen = {first}
    queue = [first]
    steps = list(zip(*actions))
    for state in queue:
        for maps in steps:
            other = tuple(perm[i] for perm, i in zip(maps, state))
            if other not in seen:
                seen.add(other)
                queue.append(other)
    return len(seen)


def translate_check(q):
    points = local(q)[0]
    matrix = [sum((int((4-pair(v, w)**2) % q != 0) << j)
                  for j, w in enumerate(points)) for v in points]
    assert compose(matrix, matrix) == [1 << i for i in range(len(points))]


def representative(kind):
    return basis(1, 1 if kind else 5, 1)


def correction(p, q, kind):
    start = representative(kind)
    offset = physical(start)[1]
    rows = [0]*len(local(q)[0])
    for matrix, perm in zip(neighbors(p, kind), permutations(q, p)):
        x = physical(act(matrix, start))[1]*pow(signed(p), -1, 8)
        assert (x-offset) % 4 == 0
        if (x-offset) % 8:
            for i, j in enumerate(perm):
                rows[i] ^= 1 << j
    return rows


def shift_exists(rows, cross, flip):
    # Can a point-dependent exchange of the two bins remove the correction?
    if any(c & ~r for c, r in zip(cross, rows)):
        return False
    color = {}
    for start in range(len(rows)):
        if start in color:
            continue
        color[start] = 0
        queue = [start]
        for i in queue:
            for j in elements(rows[i]):
                value = color[i] ^ ((cross[i] >> j) & 1) ^ flip
                if j in color and color[j] != value:
                    return False
                if j not in color:
                    queue.append(j)
                    color[j] = value
    return True


def residual(rows, cross, r, f):
    # The constant coefficient after applying r to X*f.
    value, lower = f, 0
    result = 0
    while r:
        if r & 1:
            result ^= lower
        lower = action(rows, lower) ^ action(cross, value)
        value = action(rows, value)
        r >>= 1
    return result


def mixed_relation(p, q, kind, bits, mask):
    # Independent full product replay. Pack all address indicators together.
    modulus = 4 << bits
    inv = pow(signed(p), -1, modulus)
    first = representative(kind)
    points = [first]
    table = {tuple(x % modulus for x in physical(first)): 0}
    local_size = len(local(q)[0])
    records = []
    for v in points:
        images = []
        for matrix in neighbors(p, kind):
            output = tuple(x*inv % modulus for x in act(matrix, v))
            key = tuple(x % modulus for x in physical(output))
            if key not in table:
                table[key] = len(points)
                points.append(output)
            images.append(table[key])
        records.append(images)
    rows = []
    initial = 0
    width = 1 << bits
    for v, images in zip(points, records):
        address = ((physical(v)[1]-1)//4) % width
        for i in range(local_size):
            row = 0
            for j, perm in zip(images, permutations(q, p)):
                row ^= 1 << (j*local_size + perm[i])
            if mask >> i & 1:
                initial |= 1 << (len(rows)*width+address)
            rows.append(row)
    # Each row acts on all the indicators stored in one width-bit block.
    pivots = {}
    state = initial
    for degree in range(len(rows)+1):
        test, poly = state, 1 << degree
        while test:
            key = test.bit_length()-1
            if key not in pivots:
                pivots[key] = test, poly
                break
            other, multiplier = pivots[key]
            test ^= other
            poly ^= multiplier
        if not test:
            return poly
        output = 0
        for j, row in enumerate(rows):
            word = 0
            for i in elements(row):
                word ^= state >> (width*i)
            output |= (word & ((1 << width)-1)) << (width*j)
        state = output
    raise AssertionError("no simultaneous mixed relation")


def replay(p, q, stats):
    rows = operator(q, p)
    points = local(q)[0]
    f = sum(int((2-physical(v)[1]**2) % q != 0) << i for i, v in enumerate(points))
    r = relation(rows, f)[0]
    full = minimal(rows) if q != 11 else 2
    if q != 11:
        assert joint_orbit(p, (q,)) == len(rows)
    assert reduce_poly(full, r) == 0
    line = [p, q, hex(r), hex(full)]
    for kind in (1, 0):
        cross = correction(p, q, kind)
        g = residual(rows, cross, r, f)
        extra = relation(rows, g)[0]
        exact = multiply(r, extra)
        mixed = mixed_relation(p, q, kind, 1, f)
        assert mixed == exact
        stats["shift"] += shift_exists(rows, cross, 0)
        stats["flip"] += shift_exists(rows, cross, 1)
        stats["one bit"] += 1
        stats["strict"] += extra != full
        line.append(hex(mixed))
        bound = multiply(r, full)
        cheaper = square(r)
        for bits in range(1, 3 if q == 7 else 2):
            if bits == 2:
                mixed = mixed_relation(p, q, kind, bits, f)
                bound = multiply(bound, square(full))
                cheaper = square(cheaper)
                line.append(hex(mixed))
            assert reduce_poly(bound, mixed) == 0
            stats["relations"] += 1
            stats["cheap failures"] += bool(reduce_poly(cheaper, mixed))
            for exponent in (1 << 20, 1150000):
                u, v = consecutive(exponent, mixed)
                stats["identity"] += u ^ v == 1
                stats["zero"] += not reduce_poly(u << 1, mixed)
    print(*line)


if __name__ == "__main__":
    for prime in (7, 17):
        translate_check(prime)
    for probes in ((3, 11), (13, 19)):
        totals = Counter()
        for p in probes:
            print("Joint orbit", p, joint_orbit(p, (7, 17)))
            for q in (7, 17, 11):
                if p != q:
                    replay(p, q, totals)
        print(dict(totals))
