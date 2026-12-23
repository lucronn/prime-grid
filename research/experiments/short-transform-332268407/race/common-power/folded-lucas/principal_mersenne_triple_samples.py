"""Replay the sparse-read sampling bound with exact histograms and small Fourier checks."""

from math import gcd, isqrt

import numpy as np


def survey(p):
    """Compare uniform squares with uniform residues at six specified bits."""
    n = (1 << p)-1
    v = (1 << ((p+1)//2))+1
    positions = [0, 1, (p+1)//2]
    def counts(y):
        other = y*v % n
        code = np.zeros(n, dtype=np.int64)
        for word in (y, other):
            for bit in positions:
                code = 2*code+((word >> bit) & 1)
        return np.bincount(code, minlength=64)

    raw = np.arange(n, dtype=np.int64)
    uniform = counts(raw)
    squared = counts(raw*raw % n)
    assert uniform.sum() == squared.sum() == n
    variation = int(abs(uniform-squared).sum())/(2*n)
    print("p, six-bit TV", p, round(variation, 9))


def adaptive(p):
    """Exhaust an adaptive three-query tree for both (x,x²) and independent (x,y)."""
    n = (1 << p)-1
    v = (1 << ((p+1)//2))+1
    axis = np.arange(n, dtype=np.int64)
    x, y = axis[:, None], axis[None, :]
    first = x <= n//3
    second = np.where(first, y, v*y % n) > n//2
    third = np.where(second, (2*y+3*x) % n, (y-x) % n) < n//4
    transcript = 4*first+2*second+third
    squares = axis*axis % n
    # Normalized transform of the graph, with positive frequencies.
    graph = np.zeros((n, n), dtype=np.float64)
    graph[axis, squares] = 1
    waves = np.fft.ifft2(graph)*n
    for s in range(n):
        d = gcd(s, n)
        expected = np.where(axis % d == 0, d/n, 0)
        assert np.max(abs(abs(waves[:, s])**2-expected)) < 1e-12
    for leaf in range(8):
        event = (transcript == leaf)
        gap = event[axis, squares].mean()-event.mean()
        coefficients = np.fft.fft2(event)/(n*n)
        # At s=0 the two distributions agree for every frequency on x.
        reconstructed = np.sum(coefficients[:, 1:]*waves[:, 1:])
        assert abs(gap-reconstructed) < 1e-12
    return n*n, 8


def progression_weights():
    checked = 0
    for p in (5, 7, 11, 13):
        n = (1 << p)-1
        axis = np.arange(-n//2+1, n//2+1)
        assert len(axis) == n
        divisors = [d for d in range(1, n+1) if n % d == 0]
        for cutoff in (1, 2, 4, 8, 16):
            large = axis[abs(axis) > cutoff]
            for d in divisors:
                weights = np.bincount(large % d, weights=0.5/abs(large), minlength=d)
                assert max(weights) <= 1/cutoff+(p+1)/d
                checked += d
    return checked


def prefix_pairs(p):
    """Exact average distance for the two leading-zero counts, retaining the multiplier."""
    n = (1 << p)-1
    raw = np.arange(n, dtype=np.int64)
    squares = raw**2 % n
    zeros = np.array([p-i.bit_length() for i in range(n)])
    total = tests = 0
    for u in range(1, n):
        if gcd(u, n) > 1:
            continue
        code = (p+1)*zeros + zeros[u*raw % n]
        grid = (p+1)**2
        observed = np.bincount(code[squares], minlength=grid)
        reference = np.bincount(code, minlength=grid)
        total += int(abs(observed-reference).sum())
        tests += 1
    print("p, units, mean joint prefix TV", p, tests, round(total/(2*n*tests), 9))


def bounds():
    lo, hi = 332_192_807, 500_000_000
    assert 2*lo > 1 << 29 and 1+hi < 1 << 30
    # 4/sqrt(58) < 2/3 < ln 2.
    assert 16*9 < 4*58
    for queries in (3, 6, 64, 1024):
        terms = 2*queries
        bits = lo//(3*terms)
        assert bits+30 < (lo-1)//2
        low = isqrt(2*terms-1)+1
        constant = low+4*queries
        saved = bits-30*queries-queries-(constant-1).bit_length()
        assert saved > 22_000
        print("queries, cutoff bits, TV ≤ 2^(-b), b", queries, bits, saved)
    assert 2*hi*1025+1 < 1 << 40
    k = 1024
    b = lo//(3*k)
    # 8*sqrt(2k)+4k < 2^13. Each path has at most 2^(40k) position lists.
    assert 8*(isqrt(2*k)+1)+4*k < 1 << 13
    print("public rotated multipliers, TV exponent", b-(40+30+1)*k-13)
    assert hi+1 < 1 << 29
    for coordinates in (2, 1024):
        saved = (lo-1)//2-4-59*coordinates
        print("zero-length coordinates, TV exponent", coordinates, saved)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    for exponent in (5, 7, 11, 13, 17, 19):
        survey(exponent)
    # p=9 also exercises nontrivial common divisors in the Gauss sum identity.
    print("joint Fourier checks and leaves", [adaptive(p) for p in (5, 7, 9)])
    print("residue class upper bounds", progression_weights())
    for exponent in (5, 7, 11):
        prefix_pairs(exponent)
    bounds()
