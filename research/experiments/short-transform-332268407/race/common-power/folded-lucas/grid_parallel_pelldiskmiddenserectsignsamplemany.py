"""Reuse a fixed set of binary selectors over all paired prime labels."""

from math import gcd, prod
from time import process_time

import numpy as np
from flint import fmpz, nmod_mat
from gmpy2 import mpz, powmod

from grid_parallel_pelldiskmiddenserectsignsample import D, grid, read_mask, requirement


def labels(cols, rows, addresses, d):
    items = []
    for s, q, sign in addresses:
        extra = requirement(cols[s], q)
        selected = (*rows[q], extra) if extra != 3 else rows[q]
        p = 3 * prod(selected)
        b = 3 * s * q
        u = sign * b**d
        n = u * u + u + 1
        items.append((b, sign, p, selected, u, n))
    return items


def batch(items, d, seed, verify=False):
    assert min(t[-1] for t in items) > 2 * max(abs(t[-2]) for t in items) + 1
    # Overlapping labels are necessarily composite. Retain only isolated moduli.
    all_product = prod(t[-1] for t in items)
    active = [t for t in items if gcd(t[-1], all_product // t[-1]) == 1]
    if not active:
        return 1
    mod = prod((t[-1] for t in active), start=mpz(1))
    weights = []
    for *_, n in active:
        other = mod // n
        weights.append(other * pow(other, -1, n))

    def lift(values):
        return sum(int(v) * w for v, w in zip(values, weights, strict=True)) % mod

    def exponent(x, exps):
        return lift(powmod(x, e, t[-1]) for e, t in zip(exps, active, strict=True))

    negative = lift(sign < 0 for b, sign, *_ in active)
    masks = [
        lift(b >> i & 1 for b, *_ in active)
        for i in range(max(t[0] for t in active).bit_length() - 1, 0, -1)
    ]

    def step(x):
        # The low bit of every B is one.
        y = (1 + masks[0] * (x - 1)) % mod
        for m in masks[1:]:
            y = y * y % mod * (1 + m * (x - 1) % mod) % mod
        return y * y % mod * x % mod

    base = 2 * seed**3
    z = exponent(base, (b // p for b, s, p, *_ in active))
    for _ in range(d - 1):
        z = step(z)
    saved = z
    for _ in range(d):
        z = step(z)
    z = z * (saved + negative * (pow(saved, -1, mod) - saved)) % mod
    if verify:
        for b, s, p, f, u, n in active:
            assert z % n == powmod(base, (n - 1) // p, n)
    target = lift(t[-2] for t in active)
    final = exponent(z, (p // 3 for b, s, p, *_ in active))
    good = gcd(mod, int(final - target))
    missing = lift(
        prod(powmod(z, p // e, n) - 1 for e in f) for b, s, p, f, u, n in active
    )
    return int(good) // gcd(int(good), int(missing))


def reference(items, seed):
    base = 2 * seed**3
    answer = 1
    for b, s, p, f, u, n in items:
        z = powmod(base, (n - 1) // p, n)
        if (
            powmod(z, p // 3, n) == u % n
            and prod(powmod(z, p // e, n) - 1 for e in f) % n
        ):
            answer *= n
    return answer


def full(cols, rows):
    raw = read_mask(cols, rows, [])
    cells = np.frombuffer(raw, np.uint8).reshape(len(rows), len(cols))
    grid_values = np.array(list(rows), np.int64)[:, None] * (
        3 * np.array(list(cols), np.int64)
    )
    b = np.concatenate([grid_values[cells & 1 != 0], grid_values[cells & 2 != 0]])
    n = len(b)
    m = int(np.count_nonzero(cells))
    width = int(b.max()).bit_length()
    assert width == 36 and np.all(b % 2 == 1)
    label_bits = 332192809
    product_bits = n * label_bits
    assert n == 3566711 and m == 2834528
    print("Labels, addresses, width, extrema", n, m, width, int(b.min()), int(b.max()))
    ones = [int(np.count_nonzero(b & (1 << i))) for i in range(1, width)]
    assert all(0 < v < n for v in ones)
    print("Least and most set addresses", min(ones), max(ones))
    generic = ((m - 1).bit_length()) * (product_bits // 2 - 1)
    specific = sum(max(v, n - v) * label_bits - 1 for v in ones)
    poly = m // 2
    coeff = label_bits - 36 * (poly - 1) - poly.bit_length() - 1
    print("Total bits, TB", product_bits, product_bits / 8e12)
    print(
        "Selectors, generic and specific TB",
        (m - 1).bit_length(),
        generic / 8e12,
        specific / 8e12,
    )
    print(
        "Single scalar bits, min degree, coefficient bits",
        (product_bits - 2) // (4 * D),
        poly,
        coeff,
    )
    print(
        "Long squares, min old, ratio",
        (2 * D - 1) * 35,
        n * (label_bits - 29),
        n * (label_bits - 29) / ((2 * D - 1) * 35),
    )
    denominator = 5 * 193**2
    numerator = denominator - 4 * 192**2
    assert n * numerator**45 * 2**80 < denominator**45
    assert coeff == 281171319 and specific > 2707 * 8e12 and generic > 1629 * 8e12
    print("Miss bound after 45 uniform seeds", n * (numerator / denominator) ** 45)
    # Check the interpolation rank numerically using actual distinct B values.
    prime = 1000000007
    values = sorted(set(map(int, b[:48])))
    for degree in range(1, 20):
        dim = 2 * (degree + 1)
        matrix = []
        for value in values[:dim]:
            left = [pow(value, j, prime) for j in range(degree + 1)]
            power = pow(2, value, prime)
            matrix.append(left + [(-power * q) % prime for q in left])
        assert nmod_mat(matrix, prime).rank() == dim


def controls(cols, rows):
    c = list(cols)
    r = list(rows)
    panels = [
        ([3, 4, 5, 8], 0),
        ([12, 19, 20, 23], 0),
        ([56, 57, 64, 196], 0),
        ([50, 51, 52, 53], 30),
        ([1234, 1235, 1236, 1237], 1444),
    ]
    total = 0
    overlap = 0
    times = [0, 0]
    jobs = 0
    multi = 0
    byseed = []
    for d in (3, 9):
        for indices, j in panels:
            addr = [
                (c[i], q, sign)
                for i in indices
                for q in r[j : j + 2]
                for sign in (1, -1)
            ]
            items = labels(cols, rows, addr, d)
            ns = [t[-1] for t in items]
            hits = [n for n in ns if fmpz(n).is_prime()]
            multi += len(hits) > 1
            total += len(hits)
            m = prod(ns)
            overlap += sum(gcd(n, m // n) > 1 for n in ns)
            recovered = 1
            counts = []
            for seed in (1, 3):
                start = process_time()
                found = batch(items, d, seed)
                middle = process_time()
                direct = reference(items, seed)
                end = process_time()
                assert found == direct == batch(items, d, seed, verify=True)
                assert prod(hits) % found == 0
                recovered = recovered * found // gcd(recovered, found)
                counts.append(sum(found % n == 0 for n in hits))
                times[0] += middle - start
                times[1] += end - middle
                jobs += 1
            assert recovered == prod(hits)
            byseed.append(counts)
    assert (total, multi, overlap, jobs) == (12, 4, 65, 20)
    assert [sum(values) for values in zip(*byseed, strict=True)] == [11, 11]
    print("Prime, multi, overlapped, jobs", total, multi, overlap, jobs)
    print("By seed", byseed)
    print("CPU seconds, ratio", times, times[0] / times[1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions for verification")
    cols, rows = grid()
    full(cols, rows)
    controls(cols, rows)
