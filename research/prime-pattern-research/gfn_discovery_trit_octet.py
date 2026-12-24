"""Check all signed width-eight cubic arms and replay both archived 17-field banks."""

import ctypes
from collections import Counter
from itertools import product
from pathlib import Path
from random import Random
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

from gfn_discovery_trit_coset import EXTRA, FIXED, N, R, RIGHT, VARIABLE
from gfn_discovery_trit_narrow_price import fold
from gfn_discovery_trits import first, second
from gfn_discovery_trits_price import ordered_cube, root_of_order
from gfn_dither import center


LIMIT = 1 << 31
WIDE = 1 << 63
CASES = ((0, 28), (0, 29), (1, 30), (2, 29), (2, 30))


def variant(q):
    if q in RIGHT:
        return 0, 28 if q in RIGHT[:2] else 29
    if q in EXTRA:
        return 2, 30 if q in FIXED else 29
    assert q in VARIABLE
    return 1, 30


def edges(k):
    values = {-LIMIT, -1, 0, 1, LIMIT - 1}
    for j in range(-LIMIT // k, LIMIT // k + 1):
        for d in (-1, 0, 1):
            z = j * k + k // 2 + d
            if -LIMIT <= z < LIMIT:
                values.add(z)
    return sorted(values)


def bounds(q):
    kind, shift = variant(q)
    k = 1 << shift
    assert (q - 1)**2 % (2 * R) == 0
    assert (q - 1) % (N // 4) == 0
    assert (R - 1) * (q - 2) + q // 2 < WIDE

    def radius(z):
        assert z + LIMIT * q < WIDE
        return (z + LIMIT * q) // R

    h = fold(q, LIMIT, k)
    assert h == max(abs(z - ((z + k // 2) // k) * q) for z in edges(k))
    wrap = radius(h * (q // 2))
    assert 2 * max(h, wrap) < LIMIT
    p = [h * ((i + 1) * h + (3 - i) * wrap) for i in range(4)]
    t = [h * (i * h + (4 - i) * wrap) for i in range(4)]
    assert max(p) + max(t) < WIDE

    def mix(u, v):
        if shift == 30:
            # v in the biased finish is a signed half sum plus a raw square.
            return radius((u + 3 * v + 1) // 2 + q // 2)
        return radius(u) + 3 * radius(v)

    a = [mix(u, v) for u, v in zip(p, t, strict=True)]
    b = [mix(v, u) for u, v in zip(p, t, strict=True)]
    assert max(a + b) < LIMIT
    dots = [h * sum(row[:i + 1]) + wrap * sum(row[i + 1:])
            for i in range(4) for row in (a, b)]
    raw = max(dots) + (h * R if kind == 2 else 0)
    word = radius(raw)
    assert word < LIMIT
    constant = radius(word * (q // 2)) if kind else 0
    if shift == 28:
        result = word
    else:
        before = h + constant if kind == 2 else word
        assert before + k // 2 < LIMIT
        result = max(fold(q, before, k), constant)
    assert result <= q and 2 * result < LIMIT
    return h, wrap, max(a + b), raw + LIMIT * q, word, result


def all_bounds():
    for case in CASES:
        fields = [q for q in RIGHT + EXTRA + VARIABLE if variant(q) == case]
        maxima = tuple(map(max, zip(*(bounds(q) for q in fields), strict=True)))
        print("Kind, shift, fields, maxima", *case, len(fields), maxima)


def compile_library(directory, checked):
    header = Path(__file__).with_suffix(".cuh")
    path = Path(directory) / ("checked.so" if checked else "optimized.so")
    code = '#include "' + header.name + '"\n'
    for kind, shift in CASES:
        code += f"""
extern "C" void octet_{kind}_{shift}(int32_t* x, int n, int32_t q,
                                      int32_t twist, int32_t pos, int32_t neg) {{
    for (int i = 0; i < n; ++i)
        trit_octet::terminal<{kind}, {shift}>(x + 16*i, q, twist, pos, neg);
}}
"""
    flags = ["-O1", "-fsanitize=undefined", "-fsanitize-trap=undefined"] if checked else ["-O3"]
    run(["clang++", "-std=c++17", "-fPIC", "-shared", *flags, "-I", str(header.parent),
         "-x", "c++", "-", "-o", str(path)], input=code, text=True, check=True)
    library = ctypes.CDLL(str(path))
    for kind, shift in CASES:
        fn = getattr(library, f"octet_{kind}_{shift}")
        word = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
        fn.restype = None
        fn.argtypes = [word] + [ctypes.c_int32] * 5
    return library


def samples(q, shift, rng):
    k = 1 << shift
    endpoints = edges(k)
    ordered = sorted(endpoints, key=lambda z: z - ((z + k // 2) // k) * q)
    # Two monomials for isolated twist and divisor-weight faults.
    rows = [tuple(int(i == j) for i in range(8)) for j in (5, 0)]
    rows.extend(product((ordered[0], ordered[-1]), repeat=8))
    rows.extend((x,) * 8 for x in endpoints)
    rows.extend(tuple(rng.randrange(-LIMIT, LIMIT) for _ in range(8)) for _ in range(64))
    return np.array([x + (x if i < 2 else x[::-1]) for i, x in enumerate(rows)], dtype=np.int32)


def constants(kind, q, beta, base):
    def encode(z):
        return center(z * R, q)

    if kind == 2:
        power = pow(base, 8, q)
        return (encode(beta * pow(power, -1, q)),
                encode(power * pow(power - beta, -1, q)),
                encode(power * pow(power + beta, -1, q)))
    if kind == 1:
        assert base % q == 0
        inv = pow(beta, -1, q)
        return encode(beta), encode(-inv), encode(inv)
    return encode(beta), 0, 0


def compare(libraries, q, base, beta, rng):
    kind, shift = variant(q)
    counts = Counter()
    data = samples(q, shift, rng)
    twist, pos, neg = constants(kind, q, beta, base)

    def execute(lib, inputs, angle, plus, minus):
        x = inputs.copy()
        fn = getattr(lib, f"octet_{kind}_{shift}")
        fn(x, len(x), q, angle, plus, minus)
        return x

    checked, optimized = libraries
    output = execute(checked, data, twist, pos, neg)
    assert np.array_equal(output, execute(optimized, data, twist, pos, neg))
    assert np.max(np.abs(output.astype(np.int64))) <= bounds(q)[-1]
    wrong_root = execute(checked, data[:1], -twist, pos, neg)
    if kind:
        wrong_weight = execute(checked, data[1:2], twist, neg, pos)
    factor = 2 if shift == 30 else 1
    undo = [pow(base, -i, q) if kind == 2 else 1 for i in range(8)]
    scales = [R**2 * (pow(base, -i - 1, q) if kind == 2 else 1) % q for i in range(8)]

    for start, root in ((0, beta), (8, -beta)):
        def decode(row, multiple):
            y = [row[start + i] * multiple * scales[i] % q for i in range(8)]
            if not kind:
                return y
            return [(base * v - (y[i - 1] if i else root * y[-1])) % q for i, v in enumerate(y)]

        for j, (x, row) in enumerate(zip(data.tolist(), output.tolist(), strict=True)):
            original = [x[start + i] * undo[i] % q for i in range(8)]
            expected = ordered_cube(original, root, q)
            assert decode(row, factor) == expected
            counts["octets"] += 1
            if j == 0:
                assert decode(wrong_root[0].tolist(), factor) != expected
                counts["twist faults"] += 1
            if j == 1 and kind:
                assert decode(wrong_weight[0].tolist(), factor) != expected
                counts["weight faults"] += 1
            if j == 1 and factor == 2:
                assert decode(row, 1) != expected
                counts["scale faults"] += 1
    return counts


def main():
    assert len(VARIABLE) == 58 and len(EXTRA + RIGHT) == 12
    all_bounds()
    rng = Random(20261223334)
    results = Counter()
    with TemporaryDirectory() as folder:
        libraries = compile_library(folder, True), compile_library(folder, False)
        for plan in (first(), second()):
            base = plan.radix
            fields = tuple(q for q in VARIABLE if base % q == 0) + EXTRA + RIGHT
            assert len(fields) == len(set(fields)) == 17
            for q in fields:
                root = root_of_order(q, N // 4)
                for exponent in (3, 31):
                    results.update(compare(libraries, q, base, pow(root, exponent, q), rng))
    assert results["twist faults"] == 136 and results["weight faults"] == 96
    assert results["scale faults"] == 88
    print("Replay", dict(results), "coefficients per build", 8 * results["octets"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable range and oracle checks")
    main()
