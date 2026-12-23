"""Binary Hecke commutation bounds on projective strike spaces."""

from functools import cache
from itertools import combinations, product

from flint import nmod_mat
from quadratic_line_radius_strip_singular_grid_cmspinoddneighbor import (
    act, neighbors, pair, physical, signed,
)
from quadratic_line_radius_strip_singular_grid_cmspinoddskip import (
    consecutive, evaluate, reduce_poly, relation,
)


def canonical(v, q):
    return min(tuple(i % q for i in v), tuple(-i % q for i in v))


@cache
def local(q):
    points = [v for v in product(range(q), repeat=3)
              if (pair(v, v)-2) % q == 0 and v == canonical(v, q)]
    return points, {v: j for j, v in enumerate(points)}


def reflect(v, i):
    a, b, c = v
    other = -a-b-c
    return (other, b, c) if i == 0 else (a, other, c)


@cache
def permutations(q, p):
    points, index = local(q)
    if p == 1:
        return tuple(tuple(index[canonical(reflect(v, i), q)] for v in points)
                     for i in range(2))
    inv = pow(signed(p), -1, q)
    return tuple(tuple(index[canonical((a*inv % q, b*inv % q, c*inv % q), q)]
                       for a, b, c in map(lambda v: act(matrix, v), points))
                 for matrix in neighbors(p, 1))


def operator(q, p):
    perms = permutations(q, p)
    rows = []
    for images in zip(*perms):
        x = 0
        for j in images:
            x ^= 1 << j
        rows.append(x)
    return rows


def elements(bits):
    while bits:
        i = (bits & -bits).bit_length()-1
        yield i
        bits &= bits-1


def times(columns, vector):
    result = 0
    for j in elements(vector):
        result ^= columns[j]
    return result


def compose(first, second):
    return [times(first, v) for v in second]


def insert(pivots, v):
    while v:
        i = v.bit_length()-1
        if i not in pivots:
            pivots[i] = v
            return
        v ^= pivots[i]


def restrict(columns, pivots):
    basis = sorted(pivots)
    result = []
    for i in basis:
        image = times(columns, pivots[i])
        col = []
        for j in reversed(basis):
            value = (image >> j) & 1
            if value:
                image ^= pivots[j]
            col.append(value)
        assert not image
        result.append(col[::-1])
    return nmod_mat(result, 2).transpose()


def symmetries(q):
    s, t = permutations(q, 1)
    cycle = [s[t[i]] for i in range(len(t))]
    proj = [(1 << i) ^ (1 << c) ^ (1 << cycle[c]) for i, c in enumerate(cycle)]
    parts = [{}, {}]
    for i, j in enumerate(t):
        if i <= j:
            v = (1 << i) | (1 << j)
            w = times(proj, v)
            insert(parts[0], w)
            insert(parts[1], v ^ w)
    full_fixed = {}
    for v in proj:
        insert(full_fixed, v)
    return *parts, full_fixed


def metadata(matrix):
    factors = matrix.charpoly().factor()[1]
    result = []
    for poly, exponent in factors:
        size = matrix.nrows()
        identity = nmod_mat([[int(i == j) for j in range(size)] for i in range(size)], 2)
        value = identity
        for coeff in reversed(list(poly)[:-1]):
            value = value*matrix
            if coeff:
                value += identity
        power = identity
        smaller = 0
        blocks = []
        while smaller < exponent:
            power = power*value
            nullity = size-power.rank()
            assert nullity % poly.degree() == 0
            count = nullity//poly.degree()
            assert smaller < count <= exponent
            blocks.append(count-smaller)
            smaller = count
        assert all(a >= b for a, b in zip(blocks, blocks[1:]))
        equal = [a-b for a, b in zip(blocks, blocks[1:]+[0])]
        code = sum(int(coeff) << i for i, coeff in enumerate(poly))
        result.append((code, poly.degree(), tuple(equal)))
    return sorted(result)


def possibilities(data):
    return {j for _, degree, counts in data for number in range(1, max(counts)+1)
            for j in range(1, degree*number+1) if (degree*number) % j == 0}


def longest_primary(data):
    return max(sum(i*m for i, m in enumerate(counts, 1)) for _, _, counts in data)


def xor(a, b):
    return [x ^ y for x, y in zip(a, b)]


def bounds(q, probes):
    w0, w1, v0 = symmetries(q)
    assert len(v0)+2*len(w1) == len(local(q)[0])
    print("Prime, W0, W1, V0", q, len(w0), len(w1), len(v0))
    first = probes[3]
    if q == 7:
        data = metadata(restrict(first, w0))
        assert data == [(2, 1, (2,)), (3, 1, (0, 1, 1))]
        # D_3 kills the constant in this exceptional two-dimensional block.
        assert not times(first, (1 << len(first))-1)
        data = metadata(restrict(first, w1))
        assert possibilities(data) == {1}
        field = 2
        standard = longest_primary(data)
        fixed = longest_primary(metadata(restrict(probes[11], v0)))
    else:
        a, b = xor(first, probes[11]), xor(first, probes[13])
        data = metadata(restrict(a, w1))
        choices = [possibilities(info) for info in
                   (metadata(restrict(a, w0)), data, metadata(restrict(b, w1)))]
        assert choices == [{1, 2, 3, 6}, {1, 2, 3, 4, 6}, {1, 2, 3, 6, 9}]
        print("Root degrees", [sorted(s) for s in choices])
        field = 64
        standard = longest_primary(data)
        fixed = longest_primary(metadata(restrict(a, v0)))
    power = max(standard, (fixed+1)//2)
    print("Largest standard, fixed, field, power", standard, fixed, field, power)
    assert (standard, fixed, power) == ((5, 6, 5) if q == 7 else (16, 24, 16))
    return field, power


def verify(q):
    all_mats = {p: operator(q, p) for p in (3, 11, 13, 19, 29, 37, 41)}
    steps = [[1 << j for j in perm] for perm in permutations(q, 1)]
    for p, matrix in all_mats.items():
        assert all(row.bit_count() % 2 == 0 for row in matrix)
        assert all(matrix[j] >> i & 1 for i, row in enumerate(matrix) for j in elements(row))
        if p % 4 == 1:
            assert all(not (row >> j & 1) for j, row in enumerate(matrix))
        for step in steps:
            assert compose(step, matrix) == compose(matrix, step)
    for a, b in combinations(all_mats.values(), 2):
        assert compose(a, b) == compose(b, a)
    single = [1 << j for j in permutations(q, 3)[0]]
    assert compose(single, all_mats[11]) != compose(all_mats[11], single)
    field, power = bounds(q, all_mats)
    exponent = 3*2**18 if q == 7 else 4095*256
    state = sum(1 << i for i, v in enumerate(local(q)[0]) if (2-physical(v)[1]**2) % q)
    for p in (29, 37, 41):
        matrix = all_mats[p]
        frobenius = matrix
        for _ in range(field.bit_length()-1):
            frobenius = compose(frobenius, frobenius)
        nil = xor(frobenius, matrix)
        result = nil
        for _ in range(power-1):
            result = compose(nil, result)
        assert not any(result)
        poly, chain = relation(matrix, state)
        for a in (1 << 20, exponent):
            u, v = consecutive(a, poly)
            plain = evaluate(u ^ v, chain) ^ state
            strike = evaluate(reduce_poly(u << 1, poly), chain)
            if a == exponent:
                assert plain == strike == 0
            else:
                print("Control prime, polynomial, old changes", p, hex(poly),
                      plain.bit_count(), strike.bit_count())


if __name__ == "__main__":
    verify(7)
    verify(17)
