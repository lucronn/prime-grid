"""Validate and compare just the two straight-dot carry loops on a single host thread."""

import ctypes
from math import prod
from pathlib import Path
from random import Random
from statistics import median
from subprocess import run
from tempfile import TemporaryDirectory
from time import process_time_ns

import numpy as np

import gfn_discovery_trit_coset as trial
import gfn_discovery_trit_narrow as old
from gfn_discovery_trits_check import apply_h, auxiliary
from gfn_dither import center, nearest


R = 1 << 32
SIZE = 8192
WORD = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")


def library(directory, checked):
    source = Path(__file__).with_suffix(".cpp")
    path = Path(directory) / ("checked.so" if checked else "timed.so")
    flags = ["-fsanitize=undefined", "-fsanitize-trap=undefined"] if checked else []
    run(["clang++", "-std=c++20", "-O3", "-fPIC", "-shared", *flags, str(source),
         "-o", str(path)], check=True)
    lib = ctypes.CDLL(str(path))
    for func in (lib.narrow, lib.coset):
        func.restype = None
        func.argtypes = [WORD, WORD, WORD, ctypes.c_int]
    return lib


def fixture(base, cube, draws, scheme):
    fields = tuple(q for q in trial.VARIABLE if base % q == 0) + scheme.EXTRA
    s = prod(fields)
    k = auxiliary(cube, base, base**SIZE + 1, fields, s)
    d = [(c - v) // s for c, v in zip(cube, apply_h(k, base), strict=True)]
    x = np.empty((SIZE, 18), dtype=np.int32)
    for i, q in enumerate(fields):
        inv = pow(s // q, -1, q)
        x[:, i] = [center(value * inv, q) for value in k]
    multiplier = -old.M if scheme is old else 1
    for j, (q, part) in enumerate(zip(scheme.RIGHT, scheme.PARTS, strict=True)):
        scale = R * multiplier * pow(s * part, -1, q)
        x[:, len(fields) + j] = [center(c * scale, q) for c in cube]
    x[:, 17] = draws
    return fields, x, d


def bank(base, a, scheme, fields):
    first = np.zeros((6, 12), dtype=np.int32)
    radix = np.zeros(6, dtype=np.int32)
    output = np.zeros((12, 6), dtype=np.int32)
    projection = np.zeros(12, dtype=np.int32)
    emission = np.zeros((6, 3), dtype=np.int32)
    if scheme is old:
        m = old.M
        slope = nearest(a * old.T * R, base * m)
        whole = nearest(slope, R)
        scalar = [whole, slope - whole * R, 0, 0]
        projection[:6] = [nearest(-a * v * old.UNIT, base * m) for v in old.PARTS]
    else:
        m = 1
        scalar = [center(base, 9), nearest(1 << 21, a), nearest(base << 14, a * trial.T), a]
        projection[:] = [nearest(-a << 55, q) for q in fields]
    for j, (q, part) in enumerate(zip(scheme.RIGHT, scheme.PARTS, strict=True)):
        radix[j] = center(base, q)
        first[j, :len(fields)] = [center(R**2 * m * pow(p * part, -1, q), q) for p in fields]
        if scheme is old:
            emission[j] = [center(8 * a * R * pow(m, -1, q), q),
                           center(8 * R * base * pow(part, -1, q), q),
                           center(-8 * R * pow(part, -1, q), q)]
        else:
            emission[j, 0] = center(R**2 * pow(a * part, -1, q), q)
    for i, q in enumerate(fields):
        if scheme is old:
            output[i] = [center(-R * v * pow(8, -1, q), q) for v in old.PARTS]
        else:
            output[i] = [center(a * R * v, q) for v in trial.PARTS] + [center(R * trial.T, q)]
    data = np.concatenate([fields + scheme.RIGHT, first.ravel(), radix, output.ravel(),
                           projection, emission.ravel(), scalar]).astype(np.int32)
    assert data.size == 201
    return data


def reference(base, a, scheme, fields, x, d):
    # Recover the represented digit with exact integers, then reduce it in each field.
    if scheme is old:
        weights = [-old.M * pow(v, -1, q) for v, q in zip(old.PARTS, old.RIGHT, strict=True)]
        carries = []
        for value, draw in zip(d, x[:, 17].tolist(), strict=True):
            words = [center(value * w, q) for w, q in zip(weights, old.RIGHT, strict=True)]
            exact, _, h = old.project(words, base, a, draw << 34)
            assert value == exact
            carries.append(h)
        factors = [-8 * pow(v, -1, q) for v, q in zip(old.PARTS, old.RIGHT, strict=True)]
    else:
        slopes = [nearest(-a << 55, q) for q in fields]
        carries = [(sum(u * w for u, w in zip(row[:12], slopes, strict=True))
                    + (row[17] << 41)) >> 55 for row in x.tolist()]
        factors = [pow(a * v, -1, q) for v, q in zip(trial.PARTS, trial.RIGHT, strict=True)]
    digits = [a * value - h for value, h in zip(d, apply_h(carries, base), strict=True)]
    assert max(map(abs, digits)) <= base
    result = np.empty((SIZE, 17), dtype=np.int32)
    for j, (q, weight) in enumerate(zip(fields + scheme.RIGHT, [1] * len(fields) + factors,
                                         strict=True)):
        result[:, j] = [(v * weight) % q for v in digits]
    return result


def elapsed(func, args):
    start = process_time_ns()
    for _ in range(4):
        func(*args)
    return (process_time_ns() - start) / (4 * SIZE)


def compare(base, a, fixtures, checked, timed):
    arms = []
    for scheme, name in ((old, "narrow"), (trial, "coset")):
        fields, x, d = fixtures[scheme]
        params = bank(base, a, scheme, fields)
        expected = reference(base, a, scheme, fields, x, d)
        output = np.empty_like(expected)
        args = params, x, output, SIZE
        for lib in (checked, timed):
            output.fill(0)
            getattr(lib, name)(*args)
            assert np.array_equal(output % params[:17], expected)
        arms.append((getattr(timed, name), args))

    samples = []
    for i in range(11):
        order = (1, 0) if i % 2 else (0, 1)
        values = [0, 0]
        for j in order:
            values[j] = elapsed(*arms[j])
        samples.append(values)
    ratios = [new / control for control, new in samples]
    print("Host a, old/new ns, median ratio, wins", a,
          *(round(median(row), 3) for row in zip(*samples)),
          round(median(ratios), 6), sum(r < 1 for r in ratios))


def main():
    rng = Random(20261223213)
    with TemporaryDirectory() as directory:
        checked = library(directory, True)
        timed = library(directory, False)
        for plan in (trial.first(), trial.second()):
            base = plan.radix
            cap = 15 * trial.N * base**3 // 2
            cube = [rng.randint(-cap, cap) for _ in range(SIZE)]
            draws = [2 * rng.randrange(trial.DRAW) + 1 for _ in cube]
            fixtures = {scheme: fixture(base, cube, draws, scheme) for scheme in (old, trial)}
            print("Fixture", plan.d)
            for a in (1, 3, 9):
                compare(base, a, fixtures, checked, timed)
    print("Host words per build", 2 * 3 * 2 * SIZE * 17)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
