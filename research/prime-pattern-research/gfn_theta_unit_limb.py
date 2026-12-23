"""Compare the compiled packed terminal join to an independent integer oracle."""

import ctypes as ct
import subprocess
from collections import defaultdict
from math import prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from flint import fmpz

from gfn_progression_t4 import axes, compile_axis


R, T, W, D, L = 1 << 87, 1 << 96, 1 << 128, 1 << 31, 1 << 23
CONTROL = ((1375362613249, 42, 2830), (43980666437633, 1, 2875),
           (5902958103587190734849, 0, 2773), (377789318629571751313409, 0, 2826),
           (12089258196146291830947841, 0, 2867), (16924961474604808512995329, 0, 2907))
U = ct.c_uint32


def array(values):
    return (U*len(values))(*values)


def pack(values, width=29):
    mask = (1 << width)-1
    return array([(x >> shift) & mask for x in values for shift in (0, width, 2*width)])


def unroll(words, width=32):
    return sum(word << (width*i) for i, word in enumerate(words))


def split(code):
    return [(code >> j) & 1023 for j in (0, 10, 20) if (code >> j) & 1023]


def plan(axis, reverse):
    seeds, _, codes, outputs, values = compile_axis(axis, reverse)
    bases = [0]+[(code & 65535) << (4 if code >> 31 else 0)
                 for code in codes[1:seeds+1]]
    for code in codes[seeds+1:]:
        bases.append(prod(bases[j] for j in split(code)))
    rows = list(map(split, outputs))
    cover = defaultdict(set)
    for i, row in enumerate(rows):
        for j in row:
            cover[j].add(i)
        assert prod(bases[j] for j in row) == values[i] << (4 if reverse else 0)
    selected, indices = [], [-1]*len(rows)
    while cover:
        j = min(cover, key=lambda key: (-len(cover[key]), key))
        for i in tuple(cover[j]):
            indices[i] = len(selected)
            for key in set(rows[i]):
                cover[key].remove(i)
                if not cover[key]:
                    del cover[key]
            rows[i].remove(j)
        selected.append(j)
    assert min(indices) == 0 and len(selected) <= 416
    live = set().union(*rows)
    if not reverse:
        live.update(range(1, seeds+1))
    ordinary = len(live) + (0 if reverse else 136)
    footprint = (2048+2400)*4 + max(12288, 12*ordinary+16*len(selected))
    print("reverse, selected, reused, ordinary, bytes, diagonal residuals",
          reverse, len(selected), len(live.intersection(selected)), ordinary,
          footprint, sum(len(set(row)) < len(row) for row in rows))
    assert footprint <= 32768
    return ([bases[j] for j in selected], [prod(bases[j] for j in row) for row in rows],
            indices, list(values))


def operands(plans, q):
    xs, ys, indices, keys = [], [], [], []
    for (left, rest, slots, values), exponent, factor in zip(plans, (L, -L), (1, 16)):
        keys.append([pow(factor*v, exponent, q) for v in values])
        indices.extend(len(xs)+i for i in slots)
        xs.extend(R*pow(base, exponent, q) % q for base in left)
        ys.extend(R*pow(base, exponent, q) % q for base in rest)
    for i, y, key in zip(indices, ys, keys[0]+keys[1], strict=True):
        assert (xs[i]*y-R*R*key) % q == 0
    exact = defaultdict(list)
    for i, key in enumerate(keys[0]):
        exact[key].append(i)
    target = {(i, j) for j, key in enumerate(keys[1]) for i in exact.get(q-key, ())}
    return xs, ys, indices, target


def check(lib, q, parameter, mode, xs, ys, indices):
    fixed = mode == 1
    scale = parameter*q % T if mode == 2 else parameter
    assert len(indices) == len(ys) and 0 <= scale < T and q < 1 << 84
    p = (U*(4 if fixed else 7))()
    weights, tags, counts = (U*(4*len(xs)))(), (U*len(ys))(), (U*6)()
    lib.screen(pack([q], 32), pack([parameter], 32), mode, len(xs), pack(xs),
               len(ys), pack(ys), array(indices), p, weights, tags, counts)
    assert unroll(p) == (pow(q, -1, W) if fixed else scale*pow(q, -1, T*W) % (T*W))
    assert list(counts[:2]) == ([15, 9], [6, 6], [15, 6])[mode]
    assert list(counts[2:]) == [(6 if fixed else 15)*len(xs), 3*len(xs), 6*len(ys), 3*len(ys)]
    inv = pow(q, -1, T)
    us = []
    for i, x in enumerate(xs):
        raw = scale*x
        u = (raw-q*(raw*inv % T))//T+q
        assert 0 < u < 2*q and (not fixed or u == x)
        assert scale >= q or 4096*u < 4097*q
        assert (unroll(weights[4*i:4*i+4])*q-u) % W == 0
        us.append(u)
    for i, y, t in zip(indices, ys, tags, strict=True):
        raw = us[i]*y
        z = (raw-q*(raw*inv % T))//T
        assert -q < z and 2048*z < q and t == z*inv % D
    return list(tags), sum(counts)


def join(lib, left, right, rotation, bits=31):
    pairs, stats = (U*4096)(), (U*3)()
    lib.probe(array(left), len(left), array(right), len(right), rotation, bits,
              pairs, len(pairs), stats)
    checks, walks, extra = stats
    assert checks <= len(pairs)
    seen = {(pair & 4095, pair >> 12) for pair in pairs[:checks]}
    assert len(seen) == checks
    return seen, walks, extra


def fractional(lib, q, seed, xs, ys, indices):
    b = 1 << 29
    p, weights, raw = (U*7)(), (U*(4*len(xs)))(), (U*len(ys))()
    lib.fractional(pack([q]), pack([seed]), len(xs), pack(xs), len(ys),
                   pack(ys), array(indices), p, weights, raw)
    remainder = -seed*q % R
    exact = -remainder*pow(q, -1, b**7) % b**7
    scale, residue = divmod(exact*q+remainder, b**7)
    assert not residue and 0 <= scale <= q and unroll(p, 29) == exact
    assert max(p) < b and max(weights) < b and exact % R == seed
    for i, x in enumerate(xs):
        omitted = (x % b)*(exact % (b*b)) + (x//b % b)*(exact % b)*b
        v = ((x*exact-omitted)//R+2) % b**4
        assert v == unroll(weights[4*i:4*i+4], 29)
    for i, y, value in zip(indices, ys, raw, strict=True):
        a, c, d, e = weights[4*i:4*i+4]
        f, g, h = y % b, y//b % b, y//(b*b)
        upper = sum(8*z//b for z in (a*h, c*g, d*f))
        expected = upper + 8*(c*h+d*g+e*f) + 4*(a+c+f+g)//b + 6
        assert value == expected % (1 << 32)
        error = (value*q-(scale*xs[i]*y << 32)) % (q << 32)
        assert 0 < error < 16*q
    return [value >> 5 for value in raw]


def fractional_edges(lib):
    b = 1 << 29
    counts = {0: 0, (1 << 27)-1: 0}
    for q in (CONTROL[0][0], CONTROL[-2][0], CONTROL[-1][0], (1 << 84)-(1 << 24)+1):
        values = sorted({x for x in (1, b-1, b, b+1, b*b-1, b*b, q//2, q-b, q-1)
                         if 0 < x < q})
        xs = values+[q-x for x in values]
        indices = [i for i in range(len(xs)) for _ in values]
        for seed in (0, 1, b-1, b, b*b, R-1):
            tags = fractional(lib, q, seed, xs, values*len(xs), indices)
            half = len(tags)//2
            for x, y in zip(tags[:half], tags[half:], strict=True):
                total = (x+y) % (1 << 27)
                if not counts[total]:
                    assert join(lib, [x], [y], y, 27) == ({(0, 0)}, 1, 1)
                counts[total] += 1
    assert all(counts.values())
    print("Fraction complementary tag sums", counts)


def edges(lib):
    checked = 0
    for q in (1+(1 << 40), (1 << 64)+1, (1 << 84)-(1 << 24)+1, *(row[0] for row in CONTROL)):
        values = sorted({x for bit in (0, 24, 29, 32, 58, 64, 80, 83)
                         for x in ((1 << bit)-1, 1 << bit, (1 << bit)+1, q-(1 << bit))
                         if 0 < x < q})
        indices = [i for i in range(len(values)) for _ in values]
        ys = values*len(values)
        for scale in (0, 1, q-1, T % q, (T << 64) % q, (1 << 32)-1):
            check(lib, q, scale, False, values, ys, indices)
            checked += len(ys)
        check(lib, q, T % q, True, values, ys, indices)
        checked += len(ys)
        for seed in (T-1, -pow(q, -1, T) % T):
            check(lib, q, seed, 2, values, ys, indices)
            checked += len(ys)
    for q, _, _ in CONTROL[-2:]:
        for x, expected in ((1, D-1), (1 << 48, 0)):
            for fixed in (False, True):
                (a, b), _ = check(lib, q, T % q, fixed, [x, q-x], [x, x], [0, 1])
                assert (a+b) % D == expected
                seen, walks, extra = join(lib, [a, a], [b], b)
                assert seen == {(0, 0), (1, 0)} and (walks, extra) == (2, 1)
                # The second record was given a copied tag for the different input x+1.
                assert {i for i, _ in seen if ((x+i)*x+(q-x)*x) % q == 0} == {0}
    print("Boundary terminal cases, forced joins", checked, 8)


def run(lib):
    edges(lib)
    fractional_edges(lib)
    plans = [plan(axis, bool(i)) for i, axis in enumerate(axes())]
    assert [len(p[0]) for p in plans] == [242, 262]
    tests = list(CONTROL)
    for start, bits in ((11, (73, 78, 84)), (13, (74, 80, 83))):
        for b in bits:
            q = (start << (b-4))+1
            while not fmpz(q).is_prime():
                q += 1 << 24
            tests.append((q, None, None))
    rng = Random(202612212924)
    source = Random(202612213041)
    seed, offset = source.getrandbits(96), source.getrandbits(31)
    fraction_rng = Random(202612215282)
    initial, turn = fraction_rng.getrandbits(87), fraction_rng.getrandbits(27)
    for position, (q, expected, reference_walks) in enumerate(tests):
        xs, ys, indices, truth = operands(plans, q)
        if position < len(CONTROL):
            tags = fractional(lib, q, initial, xs, ys, indices)
            seen, walks, extra = join(lib, tags[:2400], tags[2400:], turn, 27)
            hits = {(i, j) for i, j in seen
                    if pow(16*plans[0][3][i]*plans[1][3][j], L, q) == q-1}
            assert hits == truth
            print("Fraction q, hits, false, walks, extra, products",
                  q, len(hits), len(seen)-len(hits), walks, extra, 21+15*len(xs)+6*len(ys))
        random_scale, rotation = rng.randrange(q), rng.randrange(D)
        variants = [(2, seed, offset)]
        if position < 9:
            variants += [(0, random_scale, rotation), (1, T % q, rotation)]
        for mode, parameter, shift in variants:
            tags, cost = check(lib, q, parameter, mode, xs, ys, indices)
            assert 10*cost <= 7*24*len(ys)
            seen, walks, extra = join(lib, tags[:2400], tags[2400:], shift)
            hits = {(i, j) for i, j in seen
                    if pow(16*plans[0][3][i]*plans[1][3][j], L, q) == q-1}
            assert hits == truth
            if expected is not None and mode == 0:
                assert (len(hits), walks) == (expected, reference_walks)
            print("q, mode, hits, false, walks, extra, products",
                  q, mode, len(hits), len(seen)-len(hits), walks, extra, cost)
            if mode == 1 and (walks > 16881+len(hits) or len(seen)-len(hits) > 1):
                print("Fixed scale failed pilot threshold", q)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with TemporaryDirectory() as directory:
        library = Path(directory)/"limbs.so"
        subprocess.run(["clang++", "-std=c++17", "-O2", "-shared", "-fPIC",
                        "-Wall", "-Wextra", "-fsanitize=undefined", "-fsanitize-trap=undefined",
                        Path(__file__).with_suffix(".cpp"), "-o", library], check=True)
        native = ct.CDLL(str(library))
        pointer = ct.POINTER(U)
        native.screen.argtypes = [pointer, pointer, U, U, pointer, U, pointer, pointer,
                                  pointer, pointer, pointer, pointer]
        native.fractional.argtypes = [pointer, pointer, U, pointer, U, pointer,
                                      pointer, pointer, pointer, pointer]
        native.probe.argtypes = [pointer, U, pointer, U, U, U, pointer, U, pointer]
        native.screen.restype = native.probe.restype = native.fractional.restype = None
        run(native)
