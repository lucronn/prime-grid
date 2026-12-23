"""Finite certificate for all translated bilinear terms of the four-height triangle."""

from functools import cache
from time import process_time

from flint import ctx

from proth_diffusion_fareycross import HEIGHTS, edges, rows
from proth_diffusion_fareylayers import mixed
from proth_diffusion_fareysymbol import S, T, representatives, step

WIDTH = 128
LIMIT = (1 << WIDTH)-1
RESIDUES = [(i, j) for i in range(0, 32, 2) for j in range(1, 32, 4)]


def index(i, j):
    """Choose a signed rotation with even first entry and second entry 1 mod 4."""
    if i % 2:
        i, j = j, -i
    if j % 4 == 3:
        i, j = -i, -j
    return 8*((i % 32)//2)+(j % 32)//4


def path(k, W):
    if W == 0:
        return 0
    result = 0
    for _, i, _, j in edges(k, W):
        result ^= 1 << index(i, j)
    return result


def tables():
    """Four matrices of mixed crossings, one row stored as a bit set."""
    result = {p: [0]*WIDTH for p in HEIGHTS}
    for i, (x, y) in enumerate(RESIDUES):
        for j, (z, w) in enumerate(RESIDUES[:i+1]):
            for p in HEIGHTS:
                mark = 0
                for A, B, C, D in rows(p):
                    base = A*y*w+B*x*z
                    delta = C*y*z-D*x*w
                    mark ^= (base+delta) % 32 in (1, 31)
                    mark ^= (base-delta) % 32 in (1, 31)
                if mark:
                    assert i != j
                    result[p][i] |= 1 << j
                    result[p][j] |= 1 << i
    return result


def apply(v, table):
    result = 0
    while v:
        bit = v & -v
        result ^= table[bit.bit_length()-1]
        v ^= bit
    return result


def translated(v, table):
    """Apply the same linear map in each of the eight 128-bit blocks."""
    return sum(apply((v >> shift) & LIMIT, table) << shift
               for shift in range(0, 8*WIDTH, WIDTH))


@cache
def dilation(t):
    return [1 << index(t*i, t*j) for i, j in RESIDUES]


def rotation(v):
    return (v >> WIDTH) | ((v & LIMIT) << (7*WIDTH))


def stack(a, c):
    assert c % 256 == 0 and a % 2
    return sum(path(a+j*(c//8), c) << (j*WIDTH) for j in range(8))


def generators():
    matrices = {step(r, s, 256)[1] for r in representatives(256) for s in (S, T)}
    return [(a, stack(a, c)) for a, b, c, d in sorted(matrices)]


def add(basis, x):
    while x:
        pivot = x.bit_length()
        if pivot not in basis:
            basis[pivot] = x
            return
        x ^= basis[pivot]


def belongs(basis, x):
    while x:
        pivot = x.bit_length()
        if pivot not in basis:
            return False
        x ^= basis[pivot]
    return True


def dot(x, y):
    return (x & y).bit_count() % 2


def chi(a):
    return int(a % 8 in (3, 5))


def certificate(tables):
    gens = generators()
    span = {}
    for a, v in gens:
        for t in range(1, 16, 2):
            add(span, translated(v, dilation(t)))
    basis = list(span.values())
    assert len(basis) == 175
    # A nonsingular pair supplies the two coordinates of the alternating form.
    duals = [translated(v, tables[1]) for v in basis]
    i, j = next((i, j) for i, w in enumerate(duals)
                for j, v in enumerate(basis) if dot(w, v))
    choices = (duals[i], duals[j], duals[i] ^ duals[j])
    beta = next(b for b in choices if all(dot(b, v) == chi(a) for a, v in gens))
    alpha = next(a for a in choices if a != beta)
    for v in basis:
        x, y = dot(alpha, v), dot(beta, v)
        rot = rotation(v)
        assert belongs(span, rot)
        assert (dot(alpha, rot), dot(beta, rot)) == (x ^ y, y)
        for t in range(1, 16, 2):
            scaled = translated(v, dilation(t))
            assert belongs(span, scaled)
            assert (dot(alpha, scaled), dot(beta, scaled)) == (x, y)
        for p in HEIGHTS:
            col = translated(v, tables[p])
            if p == 1:
                col ^= (x*beta) ^ (y*alpha)
            assert all(dot(col, z) == 0 for z in basis)
    print("Generators, dimension, ordered bilinear checks", len(gens), len(basis),
          4*len(basis)**2)


def correlations(z, tables):
    """Direct sum of translated path products, independent of the rank argument."""
    W = 1 << z
    vectors = [path(pow(t, -1, W), W) for t in range(1, W, 4)]
    duals = {p: [apply(v, tables[p]) for v in vectors] for p in HEIGHTS}
    checks = 0
    for r in range(2, z-1):
        g = 1 << r
        shift = g//4
        other = vectors[shift:]+vectors[:shift]
        for p in HEIGHTS:
            actual = sum(dot(a, b) for a, b in zip(duals[p], other)) % 2
            if z <= 7:
                assert actual == mixed(p, g, W) % 2
            if z >= 5:
                assert actual == (p == 1 and g == 8)
            checks += 1
    return checks


if __name__ == "__main__":
    ctx.threads = 1
    start = process_time()
    matrices = tables()
    certificate(matrices)
    checks = sum(correlations(z, matrices) for z in range(4, 15))
    print("Path correlations", checks, "including 40 direct positive-product counts")
    print("CPU seconds", round(process_time()-start, 4))
