"""One scalar recurrence per depth from closed quaternion words."""

import ctypes as ct
from math import isqrt
from tempfile import TemporaryDirectory
from time import process_time

import gmpy2 as gp
import numpy as np
from flint import ctx, nmod_poly

from grid_scalar_double import compile_native
from grid_sphere_hurwitzproof import D
from grid_sphere_three import binary_relation, fold

LETTERS = ((1, 1, 0, -1), (1, -1, 1, 0), (1, 0, -1, 1))


def root(d):
    """Square root of -2 congruent to 1 at three."""
    q = 3
    x = 1
    for _ in range(1, d):
        x = next(v for v in (x, x + q, x + 2 * q) if (v * v + 2) % (3 * q) == 0)
        q *= 3
    return x


def matrix(h, l):
    a, b, c, d = h
    return (a + c - d * l, -b + c * l + d, b + c * l + d, a - c + d * l)


def action(m, q, w):
    a, b, c, d = m
    u = (a + b * w) % q
    dest = (c + d * w) * pow(u, -1, q) % q
    assert dest % 3 == 0
    return dest, fold(u, q)


def blocks(d):
    """Take the omega eigenspace, recording weights by powers of four."""
    q = 3**d
    n = q // 9
    l = root(d)
    omega = matrix(((q + 1) // 2,) * 4, l)
    letters = [matrix(h, l) for h in LETTERS]
    powers = {fold(pow(4, j, q), q): j for j in range(3 * n)}
    assert len(powers) == 3 * n
    rows = []
    for src in range(0, q, 9):
        for h in letters:
            dest, z = action(h, q, src)
            j = 0
            while dest % 9:
                dest, x = action(omega, q, dest)
                z = z * x % q
                j += 1
                assert j <= 2
            rows.append((src // 9, dest // 9, (powers[fold(z, q)] - j * n) % (3 * n)))
    return rows


def bind(folder):
    lib = ct.CDLL(compile_native(folder, "grid_sphere_hurwitz", "-shared", "-fPIC"))
    method = lib.powers
    method.argtypes = [
        ct.c_int,
        np.ctypeslib.ndpointer(dtype=np.int32, ndim=2, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS"),
    ]
    method.restype = None
    return method


def generate(method, d):
    n = 3 ** (d - 2)
    result = np.empty(4 * n * n, dtype=np.uint8)
    rows = np.array(blocks(d), dtype=np.int32)
    assert rows.shape == (3 * n, 3)
    method(n, rows, result)
    return result


def fit(seq):
    """Packed binary_relation with GMP storage for the longest streams."""
    history = gp.mpz(0)
    current = previous = gp.mpz(1)
    length = 0
    gap = 1
    for i, bit in enumerate(seq.tolist()):
        history = (history << 1) | bit
        if (history & current).bit_count() & 1:
            old = current
            current ^= previous << gap
            if 2 * length <= i:
                previous = old
                length = i + 1 - length
                gap = 0
        gap += 1
    return nmod_poly(list(map(int, current.digits(2).zfill(length + 1))), 2)


def trace(poly, degree):
    """Trace of the given power from the monic characteristic polynomial."""
    if poly.degree() == 0:
        return 0
    x = nmod_poly([0, 1], 2)
    return int(((pow(x, degree, poly) * poly.derivative()) % poly)[poly.degree() - 1])


def symmetric_difference(p, r):
    return (p * r) // (p.gcd(r) ** 2)


def closed_trace(depth, degree):
    """Uncompressed trace at every unit class for reduced controls."""
    q = 3**depth
    l = root(depth)
    h = [matrix(u, l) for u in LETTERS]
    omega = matrix(((q + 1) // 2,) * 4, l)
    bits = 0
    for w in range(0, q, 3):
        state = {action(omega, q, w)}
        for _ in range(degree):
            nxt = set()
            for x, z in state:
                for letter in h:
                    y, u = action(letter, q, x)
                    nxt.symmetric_difference_update([(y, fold(z * u, q))])
            state = nxt
        for dest, z in state:
            if dest == w:
                bits ^= 1 << z
    return bits


def rotations(t, y, x):
    """The dual ternary sphere with t and y active."""
    return (
        (t - 4 * y, 2 * t + y, 3 * x),
        (x - 4 * y, 2 * x + y, 3 * t),
        (-x - 4 * y, -2 * x + y, 3 * t),
    )


def sphere(depth, terms):
    """Independent finite transfer, starting at the actual level zero."""
    q = 3**depth

    def norm(t, y, x):
        if t % 3 == 2:
            t, y = -t, -y
        return t % q, y % q, fold(x, q)

    points = [norm(1, -1, 3)]
    idx = {points[0]: 0}
    edges = []
    for v in points:
        row = []
        for child in rotations(*v):
            point = norm(*child)
            if point not in idx:
                idx[point] = len(points)
                points.append(point)
            row.append(idx[point])
        edges.append(row)
    from grid_sphere_three import iterate

    states = iterate(np.array(edges, dtype=np.intp), terms)
    mask = sum(1 << i for i, (t, _, _) in enumerate(points) if fold(t, q) == 1)
    return [int((v & mask).bit_count() % 2) for v in states], len(points)


def direct(k):
    total = 12 * 9**k
    result = []
    for t in range(1, isqrt(total) + 1, 2):
        if t % 3 == 0:
            continue
        n = total - t * t
        count = 0
        for y in range(1, isqrt(n // 2) + 1, 2):
            x = isqrt(n - 2 * y * y)
            if x * x + 2 * y * y == n:
                result.append((t, y, x))
                count += 1
        alt = sum(
            1
            for b in range(1, isqrt(n // 8) + 1)
            if 3 * isqrt((n - 8 * b * b) // 3) ** 2 + 8 * b * b == n
        )
        assert (count - alt) % 2 == 0
    return set(result)


def controls():
    points = [(1, -1, 3)]
    checks = triples = 0
    for k in range(7):
        actual = direct(k)
        assert len(actual) == len(points) == 3**k
        assert actual == {tuple(map(abs, p)) for p in points}
        triples += len(points)
        for depth in range(1, min(4, 2 * k + 1) + 1):
            bits = 0
            for t, _, _ in actual:
                bits ^= 1 << fold(t, 3**depth)
            assert bits == closed_trace(depth, 2 * k + 1)
            checks += 3 ** (depth - 1)
        points = [v for p in points for v in rotations(*p)]
    print("Positive triples and closed bins", triples, checks)


def scalar(method):
    linear = nmod_poly([1, 1], 2)
    accumulated = nmod_poly([1], 2)
    recurrences = {}
    start = process_time()
    for d, j in enumerate((0, 0, 1, 2, 0, 2), 2):
        n = 3 ** (d - 2)
        stream = (generate(method, d) >> j) & 1
        p = fit(stream)
        if d <= 5:
            assert p == binary_relation(stream.tolist())
        assert p.degree() == 2 * n * n - 2 * n + 1 and int(p(1)) == 0
        assert p.gcd(p.derivative()).degree() == 0
        # F_(2^(2n))-linearity forces 2n copies of the eigenvalue one.
        # Its even multiplicity leaves no contribution to the power trace.
        other = p // linear
        accumulated = symmetric_difference(accumulated, other)
        fixed = nmod_poly([1] + [0] * (3 * n - 1) + [1], 2)
        full = symmetric_difference(accumulated, fixed)
        assert int(full[0]) == 1
        recurrences[d] = full
        print(
            "Depth, field size in bits, projection degree, central degree, parity, cumulative CPU",
            d,
            2 * n,
            p.degree(),
            full.degree(),
            trace(full, D),
            process_time() - start,
        )
    return recurrences


def compare(recurrences):
    from grid_sphere_three import packed
    from grid_sphere_traceodd import apply

    start = process_time()
    for depth, poly in recurrences.items():
        if depth <= 5:
            terms = 3 + 3 ** (2 * depth - 2)
            stream, size = sphere(depth, terms)
            start_k = depth // 2
            method = binary_relation(stream[start_k:])
            assert method == poly
            assert len(stream) - start_k >= 2 * method.degree()
            powers = pow(nmod_poly([0, 1], 2), (D - 1) // 2 - start_k, method)
            value = apply(packed(powers), stream[start_k:])
            assert value == trace(poly, D)
            print(
                "Forward graph check", depth, size, terms, value, process_time() - start
            )
        else:
            stream, size = sphere(depth, 60)
            for k in (4, 5, 10, 31, 47, 59):
                assert trace(poly, 2 * k + 1) == stream[k]
            print("Forward spot checks", depth, size, process_time() - start)


if __name__ == "__main__":
    ctx.threads = 1
    controls()
    with TemporaryDirectory() as folder:
        recurrences = scalar(bind(folder))
    compare(recurrences)
