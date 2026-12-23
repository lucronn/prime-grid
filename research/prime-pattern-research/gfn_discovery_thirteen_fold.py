"""Move the signed Rader DC links into the trivial projected coordinates."""

from collections import Counter
from functools import cache
from itertools import product
from math import prod
from random import Random

import numpy as np
from flint import nmod_mat

from gfn_discovery_odd_fifteen import power
from gfn_discovery_odd_twist import root
from gfn_discovery_smooth_joint import axis_rows, generator, kernel_axis, signed_table
from gfn_discovery_smooth_quadratic import parts
from gfn_discovery_thirteen_guard import FIELDS


@cache
def lines(d, n):
    """Rows indexed by a projective direction, then a basis coordinate."""
    if d == 3:
        basis = ((1, 0, -1), (0, 1, -1))
    else:
        basis = ((1, 0, -1, 0, 0), (0, 0, 0, -1, 1),
                 (0, 1, 0, 0, -1), (0, 0, 1, -1, 0))
    points = tuple(product(range(d), repeat=n))
    result = [(points[0], (), (1,)*len(points))]
    for v in points[1:]:
        if next(i for i in v if i) != 1:
            continue
        fibers = [sum(x*y for x, y in zip(v, point)) % d for point in points]
        for row, bits in zip(basis, product((0, 1), repeat=(d-1)//2), strict=True):
            result.append((v, bits, tuple(row[i] for i in fibers)))
    assert len(result) == d**n
    return tuple(result)


def marginal_checks():
    tested = 0
    for d, m in ((3, 3), (5, 2)):
        for n in range(1, m+1):
            rows = {v for _, _, v in lines(d, n)}
            for axis in range(n):
                for _, _, row in lines(d, n-1):
                    values = np.reshape(row, (d,)*(n-1))
                    projected = np.repeat(np.expand_dims(values, axis), d, axis=axis)
                    assert tuple(projected.flat) in rows
                    tested += 1
    return tested


def geometry(group, signs):
    lengths = tuple((q-1)//2 if s else 1 for q, s in zip(group, signs))
    factors, columns = parts(lengths, signs)
    axes = {d: [i for i, (size, _) in enumerate(factors) if d == size] for d in (2, 3, 5)}
    assert len(axes[2]) <= 1
    binary = axes[2]
    negative = binary and factors[binary[0]][1]
    coords = []
    for phase, exponents in columns:
        binary_index = exponents[binary[0]] if binary else 0
        a, b = [sum(exponents[i]*d**t for t, i in enumerate(reversed(axes[d]))) for d in (3, 5)]
        coords.append((phase, binary_index, a, b))
    descriptors, vectors = [], []
    for direction in range(2 if binary else 1):
        for u, x, row in lines(3, len(axes[3])):
            for v, y, col in lines(5, len(axes[5])):
                bits = (direction,) if negative and not axes[5] else ()
                label = (0 if bits else direction, u, v)
                descriptors.append((label, bits+x+y))
                vec = []
                for phase, i, a, b in coords:
                    scalar = int(i == direction) if negative else (-1)**(direction*i)
                    vec.append(phase*scalar*row[a]*col[b])
                vectors.append(vec)
    return lengths, np.array(vectors, dtype=np.int64), descriptors, bool(negative and axes[5])


def pair_input(q, s):
    if s == 0:
        return np.eye(1, q, dtype=np.int64)
    return np.asarray(axis_rows(q)[s], dtype=np.int64)


def prepare(group):
    """Reference maps before coupling, then the exact sparse links between sectors."""
    sectors = {}
    basis = {}
    offset = 0
    for signs in product((0, 1, -1), repeat=2):
        lengths, rows, labels, split = geometry(group, signs)
        pairs = np.kron(*(pair_input(q, s) for q, s in zip(group, signs)))
        basis[signs] = rows@pairs
        sectors[signs] = (offset, lengths, rows, labels, split)
        offset += len(rows)
    assert offset == prod(group)
    links = []
    for j in range(len(group)):
        for signs, (target, shape, rows, _, _) in sectors.items():
            if signs[j]:
                continue
            source_signs = list(signs)
            source_signs[j] = 1
            start, full, matrix, _, _ = sectors[tuple(source_signs)]
            index = {tuple(row): i for i, row in enumerate(matrix)}
            for i, row in enumerate(rows):
                wanted = np.repeat(row.reshape(shape), full[j], axis=j).ravel()
                links.append((target+i, start+index[tuple(wanted)]))
    assert len(links) == sum(offset//q for q in group)
    return sectors, np.vstack(list(basis.values())), links


def matrix(data, p):
    return nmod_mat((data % p).tolist(), p)


def middles(group, sectors, p, totals):
    """Check each projected central form is a tensor of symmetric two-by-two forms."""
    result = []
    for signs, (offset, lengths, rows, labels, split) in sectors.items():
        values = [kernel_axis(q, s, p) for q, s in zip(group, signs)]
        kernel = [prod(v) % p for v in product(*values)]
        h = nmod_mat(len(rows), len(rows), [s*kernel[i] % p for s, i in signed_table(lengths, signs)], p)
        transform = matrix(rows, p)
        if split:
            half = len(rows)//2
            unit = root(4, p)
            rotation = np.kron([[1, unit], [1, -unit]], np.eye(half, dtype=np.int64))
            rotation = matrix(rotation, p)
            transform = rotation*transform
        inverse = transform.inv()
        central = inverse.transpose()*h*inverse
        moments = {}
        for (label, bits), row in zip(labels, central.tolist()):
            for (other, rest), value in zip(labels, row):
                if label != other:
                    assert not value
                else:
                    key = (label, tuple(x+y for x, y in zip(bits, rest, strict=True)))
                    assert moments.setdefault(key, value) == value
                totals["central entries"] += 1
        if split:
            central = rotation.transpose()*central*rotation
        result.append((offset, signs.count(-1), central))
    return result


def apply(row, basis, links, blocks, p):
    projected = [int(x) for x in (basis*row).entries()]
    for target, source in links:
        projected[target] = (projected[target]+projected[source]) % p
    outputs = [[0]*len(projected) for _ in range(2)]
    for i, degree, block in blocks:
        end = i+block.nrows()
        image = block*nmod_mat(end-i, 1, projected[i:end], p)
        outputs[degree % 2][i:end] = [(-3)**(degree//2)*int(x) % p for x in image.entries()]
    for target, source in reversed(links):
        for out in outputs:
            out[source] = (out[source]+out[target]) % p
    return basis.transpose()*nmod_mat(outputs, p).transpose()


def direct(group, row, p):
    """Separable Fourier evaluation at the two independently chosen roots."""
    real = nmod_mat(*group, row, p)
    imag = nmod_mat(*group, p)
    for q in group:
        z = generator(q, p)
        powers = [power(z, i, p) for i in range(q)]
        a, b = [nmod_mat([[powers[i*j % q][k] for j in range(q)] for i in range(q)], p)
                for k in (0, 1)]
        real, imag = (a*real-3*(b*imag)).transpose(), (a*imag+b*real).transpose()
    return nmod_mat([[x, y] for x, y in zip(real.entries(), imag.entries())], p)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable matrix checks")
    print("Repeated direction marginals", marginal_checks())
    rng = Random(20261221989)
    for group in ((5, 7), (7, 13), (5, 11), (11, 31)):
        sectors, basis, links = prepare(group)
        totals = Counter()
        for p in FIELDS[:13]:
            blocks = middles(group, sectors, p, totals)
            values = [rng.randrange(p) for _ in range(prod(group))]
            row = nmod_mat(len(values), 1, values, p)
            transform = matrix(basis, p)
            expected = direct(group, values, p)
            assert apply(row, transform, links, blocks, p) == expected
            damaged = apply(row, transform, [], blocks, p)
            changed = sum(a != b for a, b in zip(expected.tolist(), damaged.tolist()))
            assert changed
            totals["frequencies"] += len(values)
            totals["omitted links"] += changed
        print(group, "links each way", len(links), dict(totals))
