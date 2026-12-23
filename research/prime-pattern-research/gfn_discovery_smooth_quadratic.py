"""Signed Rader kernels using scalar and two-coordinate field projections."""

from collections import Counter
from functools import cache
from itertools import product
from math import gcd, prod
from random import Random

from flint import nmod_mat

from gfn_discovery_odd_fifteen import power
from gfn_discovery_odd_twist import root
from gfn_discovery_smooth_joint import (
    FIELDS, GROUP, PARTS, REDUCED, kernel_axis, reduced, signed_table,
)
from gfn_discovery_smooth_maps import orders_for, phi
from gfn_discovery_smooth_square import generator


def check_counts(group, p):
    """Cross-check fixed characters and conjugate orbits by cyclotomic order."""
    g = prod(group)
    scalar = prod(1+gcd(p-1, q-1) for q in group)
    counts = Counter()
    for order, copies in orders_for(group).items():
        assert (p*p-1) % order == 0
        size = 1 if (p-1) % order == 0 else 2
        counts[size] += copies*(phi(order)//size)
    assert counts[1] == scalar and counts[2] == (g-scalar)//2
    return counts


@cache
def scales(p):
    z = generator(5, p)
    delta = (1+4*z[0]) % p
    c = (2*z[0]) % p
    assert delta**2 % p == 5 and (c*c+c-1) % p == 0
    return delta, c, (1, 4*z[1] % p, 4*power(z, 2, p)[1] % p)


def elementary(row, p, signed_two=False):
    """Return DC, then real/sine coordinate pairs for positive odd frequencies."""
    def add(x, y):
        assert abs(x+y) < p < 1 << 31
        return (x+y+p//2) % p-p//2

    def scale(c, x):
        assert abs(c*x) < 1 << 63
        return (c*x+p//2) % p-p//2

    if len(row) == 2:
        x, y = row
        if signed_two:
            y = scale(root(4, p), y)
        return add(x, y), add(x, -y)
    if len(row) == 3:
        x, a, b = row
        s = add(a, b)
        return add(x, s), add(add(x, x), -s), add(a, -b)
    x, a, b, d, e = row
    delta, c, _ = scales(p)
    s, t, u, v = add(a, e), add(b, d), add(a, -e), add(b, -d)
    z = add(s, t)
    twice = add(x, x)
    base = add(add(twice, twice), -z)
    diff = scale(delta, add(s, -t))
    offset = scale(c, v)
    return (add(x, z), add(base, diff), add(u, offset),
            add(base, -diff), add(add(u, -v), -offset))


def elementary_check(p, rng):
    rows = 0
    for length in (2, 3, 5):
        for sign in ((1, -1) if length == 2 else (1,)):
            tests = [[int(i == j) for i in range(length)] for j in range(length)]
            tests.extend([[x]*length for x in (p//2, -(p//2))])
            tests.extend([rng.randint(-(p//2), p//2) for _ in range(length)] for _ in range(4))
            for row in tests:
                values = elementary(row, p, sign == -1)
                assert max(map(abs, values)) < 1 << 63
                if length == 2:
                    assert all(sum(x*pow(z, j, p) for j, x in enumerate(row)) % p == value % p
                               for z, value in zip((1, -1) if sign == 1 else (root(4, p), -root(4, p)),
                                                   values, strict=True))
                else:
                    assert values[0] % p == sum(row) % p
                    for i in range(1, (length+1)//2):
                        z = generator(length, p)
                        if length == 3 and 2*z[1] % p != 1:
                            z = power(z, 2, p)
                        assert length != 3 or 2*z[1] % p == 1
                        real, imag = [sum(x*power(z, i*j, p)[a] for j, x in enumerate(row)) % p
                                      for a in (0, 1)]
                        mu = 1 if length == 3 else scales(p)[2][i]
                        assert values[2*i-1] % p == (length-1)*real % p
                        assert mu*values[2*i] % p == (length-1)*imag % p
                rows += 1
    return rows


def parts(lengths, signs):
    """Split X^a=sign into coprime radices with a signed permutation."""
    factors = []
    for a, sign in zip(lengths, signs):
        assert a in (1, 2, 3, 5, 6, 15)
        for d in (2, 3, 5):
            if a % d == 0:
                factors.append((d, d == 2 and sign < 0))
    columns = []
    for exponents in product(*(range(a) for a in lengths)):
        phase = 1
        positions = []
        for a, sign, j in zip(lengths, signs, exponents):
            if sign < 0:
                phase *= (-1)**(j//2 if a % 2 == 0 else j)
            positions.extend(j % d for d in (2, 3, 5) if a % d == 0)
        columns.append((phase, positions))
    assert len({tuple(row) for _, row in columns}) == prod(lengths)
    return factors, columns


@cache
def local_rows(d, signed_two, p):
    tests = [[int(i == j) for i in range(d)] for j in range(d)]
    rows = list(zip(*(elementary(row, p, signed_two) for row in tests)))
    if d == 2:
        return [(0, [row]) for row in rows]
    mus = [1] if d == 3 else scales(p)[2][1:]
    result = [(0, [rows[0]])]
    for j, mu in enumerate(mus):
        result.append((mu, rows[2*j+1:2*j+3]))
    return result


def join(rows, mus, p):
    """Combine conjugate factors by the two parity Walsh transforms."""
    k = len(mus)
    if k == 0:
        return rows
    even, odd = [], []
    for mask, row in zip(product((0, 1), repeat=k), rows, strict=True):
        weight = sum(mask)
        scale = (-3)**(weight//2)*prod(mu for bit, mu in zip(mask, mus) if bit)
        bucket = odd if weight % 2 else even
        bucket.append([value*scale % p for value in row])
    # Lexicographic mask order within each parity is the order of its first k-1 bits.
    for bucket in (even, odd):
        for j in range(k-1):
            step = 1 << j
            for i in range(len(bucket)):
                if i & step:
                    continue
                x, y = bucket[i], bucket[i+step]
                bucket[i] = [(a+b) % p for a, b in zip(x, y)]
                bucket[i+step] = [(a-b) % p for a, b in zip(x, y)]
    return [row for pair in zip(even, odd) for row in pair]


def projection(lengths, signs, p, split):
    factors, columns = parts(lengths, signs)
    matrix, groups = [], []
    for choice in product(*(local_rows(d, neg, p) for d, neg in factors)):
        mus = [mu for mu, _ in choice if mu]
        rows = []
        for selected in product(*(rows for _, rows in choice)):
            rows.append([phase*prod(row[j] for row, j in zip(selected, pos)) % p
                         for phase, pos in columns])
        if split and len(mus) > 1:
            rows = join(rows, mus, p)
            groups.extend([(-3,)]*(len(rows)//2))
        else:
            groups.append(tuple(-3*mu*mu % p for mu in mus))
        matrix.extend(rows)
    assert sum(1 << len(group) for group in groups) == len(matrix) == prod(lengths)
    return nmod_mat(matrix, p), groups


@cache
def channels(k, p):
    """Three rank-one terms per pair and the map from moments to weights."""
    inputs = ((1, 0), (0, 1), (1, 1))
    weights = ((1, -1, 0), (0, -1, 1), (0, 1, 0))

    def tensor(matrix):
        columns = list(product(range(len(matrix[0])), repeat=k))
        return nmod_mat([[prod(row[i] for row, i in zip(choice, column)) % p for column in columns]
                         for choice in product(matrix, repeat=k)], p)
    return tensor(inputs), tensor(weights)


def reconstruct(matrix, groups, kernel, p):
    """Derive weights from the functional alone, without reading its Hankel matrix."""
    size = len(kernel)
    coeff = matrix.transpose().solve(nmod_mat(size, 1, kernel, p)).entries()
    rows = matrix.tolist()
    result = nmod_mat(size, size, p)
    start = invalid = 0
    for squares in groups:
        k = len(squares)
        stop = start+(1 << k)
        scale = int(rows[start][0])
        assert scale and all(not row[0] for row in rows[start+1:stop])
        values = []
        for powers in product((0, 1, 2), repeat=k):
            mask = 0
            value = pow(scale, -1, p)
            for power_index, square in zip(powers, squares):
                mask = 2*mask+(power_index == 1)
                if power_index == 2:
                    value = value*square % p
            values.append(value*int(coeff[start+mask]) % p)
        inputs, weights = channels(k, p)
        diagonal = (weights*nmod_mat(len(values), 1, values, p)).entries()
        invalid += diagonal.count(0)
        local = inputs*nmod_mat(rows[start:stop], p)
        weighted = nmod_mat([[a*x for x in row] for row, a in zip(local.tolist(), diagonal)], p)
        result += local.transpose()*weighted
        start = stop
    assert start == size
    return result, invalid


def sector_test(group, split):
    counts = Counter()
    transforms = {}
    for signs in product((0, 1, -1), repeat=len(group)):
        lengths = tuple((q-1)//2 if s else 1 for q, s in zip(group, signs))
        size = prod(lengths)
        table = signed_table(lengths, signs)
        for p in FIELDS:
            factors = [kernel_axis(q, sign, p) for q, sign in zip(group, signs)]
            kernel = [prod(row) % p for row in product(*factors)]
            matrix, groups = projection(lengths, signs, p, split)
            actual, zeros = reconstruct(matrix, groups, kernel, p)
            target = nmod_mat(size, size, [s*kernel[j] % p for s, j in table], p)
            assert actual == target
            counts["matrices"] += 1
            counts["entries"] += size*size
            counts["zero constants"] += zeros
            if split:
                for shape in groups:
                    counts[1 << len(shape)] += 1
            if size > 1:
                damaged = actual.tolist()
                damaged[0], damaged[1] = damaged[1], damaged[0]
                assert nmod_mat(damaged, p) != target
                counts["bad return"] += 1
            if group == REDUCED:
                transforms[p, signs] = actual
    if split:
        assert all(counts[d] == check_counts(group, FIELDS[0])[d]*len(FIELDS) for d in (1, 2))
    print("Sector, split, checks", group, split, dict(counts))
    if transforms:
        reduced(transforms)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable projection and mutation checks")
    rng = Random(20261221985)
    counts = [check_counts(GROUP, p) for p in FIELDS]
    assert all(p % 120 == 89 and count == counts[0] for p, count in zip(FIELDS, counts))
    print("Full counts and elementary checks", counts[0], sum(elementary_check(p, rng) for p in FIELDS))
    for split in (True, False):
        for group in (*PARTS, REDUCED):
            sector_test(group, split)
