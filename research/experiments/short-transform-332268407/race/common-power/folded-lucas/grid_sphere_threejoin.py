"""Validate and price the ternary target join on reduced prime searches."""

import ctypes as ct
from collections import Counter
from itertools import combinations
from math import isqrt
from statistics import median
from tempfile import TemporaryDirectory
from time import process_time

import flint.types.fmpz as flint_native
import numpy as np
from flint import ctx, fmpz

from grid_scalar_double import compile_native
from grid_sphere_three import direct, fold, sweep
from grid_sphere_threeproof import lift
from grid_sphere_threestay import valuation


def minor_checks():
    matrices = np.array(
        [
            [[-1, 4, 0], [-2, -1, 0], [0, 0, 3]],
            [[1, 0, -4], [2, 0, 1], [0, 3, 0]],
            [[1, 0, 4], [2, 0, -1], [0, -3, 0]],
        ],
        dtype=np.int64,
    )
    checks = 0
    for a, b, gap in ((1, 1, 0), (2, 2, 2), (3, 2, 1), (2, 3, 2)):
        prefixes = [np.array([5, 1, 3])]
        for _ in range(a):
            prefixes = [m @ v for v in prefixes for m in matrices]
        suffixes = [np.array([0, 1, 0])]
        for _ in range(b):
            suffixes = [w @ m for w in suffixes for m in matrices]
        middles = [np.eye(3, dtype=np.int64)]
        for _ in range(gap):
            middles = [m @ r for r in middles for m in matrices]
        for middle in middles:
            z = np.array(suffixes) @ middle @ np.array(prefixes).T
            assert np.all(z % 3 == 1)
            for i, j in combinations(range(len(suffixes)), 2):
                for u, v in combinations(range(len(prefixes)), 2):
                    determinant = int(z[i, u] * z[j, v] - z[i, v] * z[j, u])
                    assert valuation(determinant) == 1 + gap + valuation(
                        i - j
                    ) + valuation(u - v)
                    checks += 1
    print("Exact determinant valuations", checks)


def bind(folder):
    lib = ct.CDLL(compile_native(folder, "grid_sphere_threejoin", "-shared", "-fPIC"))
    run = lib.candidates
    run.argtypes = [
        ct.c_int,
        ct.c_int,
        ct.c_int64,
        ct.c_int,
        np.ctypeslib.ndpointer(dtype=np.int32, ndim=1, flags="C_CONTIGUOUS"),
        np.ctypeslib.ndpointer(dtype=np.uint8, ndim=1, flags="C_CONTIGUOUS"),
        ct.c_void_p,
        ct.c_bool,
    ]
    run.restype = ct.c_int64
    return run, ct.CDLL(flint_native.__file__).n_is_prime


def measure(native, c, depth, root, repeats=1, reference=None):
    run, prime = native
    k = 3 * c + 1
    total = 5 * 9**k
    q = 3**depth
    bound = isqrt(total // 2)
    assert root % 2 and 0 < root < q and root % 3
    if root % 3 == 2:
        root = -root
    limit = (bound + abs(root)) // (2 * q)
    counts = np.empty(2 * limit + 1, dtype=np.int32)
    flags = [np.empty(len(counts), dtype=np.uint8) for _ in range(2)]
    times = [[], []]
    pairs = 0
    for step in range(repeats):
        for arm in (1, 0) if step % 2 else (0, 1):
            start = process_time()
            actual = run(c, depth, root, limit, counts, flags[arm], prime, bool(arm))
            times[arm].append(process_time() - start)
            if arm:
                pairs = actual
        assert np.array_equal(*flags)
    labels = np.abs(root + 2 * q * np.arange(-limit, limit + 1, dtype=np.int64))
    eligible = (labels <= bound) & (labels % 5 != 0)
    assert not np.any((counts & 1)[~eligible])
    assert not np.any(flags[0][~eligible])
    if reference is not None:
        assert pairs == sum(
            n
            for t, n in reference.items()
            if fold(t, 3 ** (c + 1)) == fold(root, 3 ** (c + 1))
        )
        for j, t in enumerate(labels.tolist()):
            assert counts[j] == reference[t]
            assert flags[0][j] == (
                eligible[j] and bool(fmpz(total - 2 * t * t).is_prime())
            )
    direct_time, joined = map(median, times)
    return (
        k,
        depth,
        int(eligible.sum()),
        pairs,
        int(counts.sum()),
        int((counts & 1).sum()),
        int(flags[0].sum()),
        round(1e6 * direct_time, 3),
        round(1e6 * joined, 3),
        round(direct_time / joined, 3),
    )


def controls(native):
    calls = labels = 0
    for c in (1, 2, 3, 4):
        k = 3 * c + 1
        if k <= 7:
            reference = Counter(t for _, t, _ in direct(k))
        else:
            reference = Counter(np.abs(sweep(k)[1]).tolist())
        for d in range(c + 1, k + 2):
            roots = [int(lift(d)[0])]
            if k <= 7:
                roots = range(1, 3**d, 2)
            for root in roots:
                if root % 3:
                    labels += measure(native, c, d, root, reference=reference)[2]
                    calls += 1
    print("Independent target histograms, eligible label checks", calls, labels)


def bench(native):
    print("k d eligible pairs representations marks primes direct_us joined_us ratio")
    for c, depths, repeats in (
        (4, (5, 6, 7, 8, 11), 11),
        (5, (6, 7, 8, 10, 14), 7),
        (6, (7, 8, 9, 10, 15, 18), 5),
    ):
        for d in depths:
            print(*measure(native, c, d, int(lift(d)[0]), repeats=repeats))


if __name__ == "__main__":
    ctx.threads = 1
    minor_checks()
    with TemporaryDirectory() as folder:
        native = bind(folder)
        controls(native)
        bench(native)
