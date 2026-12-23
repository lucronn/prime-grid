"""Exact word counts, fixed-bin cuts and finite bounds for the ternary trace."""

from collections import Counter
from math import gcd, isqrt
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_sphere_hurwitz import LETTERS
from grid_sphere_hurwitzproof import COUNT, D, J, K, S


def words(length):
    """Quaternion products in lexicographic order, with three right extensions."""
    products = np.array([[1, 0, 0, 0]], dtype=np.int64)
    for _ in range(length):
        a, b, c, e = products.T
        children = np.empty((len(products), 3, 4), dtype=products.dtype)
        for i, (_, x, y, z) in enumerate(LETTERS):
            children[:, i, :] = np.column_stack(
                (
                    a - b * x - c * y - e * z,
                    b + a * x + c * z - e * y,
                    c + a * y + e * x - b * z,
                    e + a * z + b * y - c * x,
                )
            )
        products = children.reshape(-1, 4)
    assert np.all((products * products).sum(axis=1) == 3**length)
    return products


def normals(length):
    """Twice the conjugate of H Omega, so dotting with G gives the trace."""
    a, b, c, e = words(length).T
    vectors = np.column_stack(
        (a - b - c - e, -a - b - c + e, -a + b - c - e, -a - b + c - e)
    )
    assert np.all((vectors * vectors).sum(axis=1) == 4 * 3**length)
    assert np.all(vectors % 2) and np.all(np.any(vectors % 3, axis=1))
    return vectors


def classes(n):
    """Reduced forms of discriminant -n, counting all imprimitive forms."""
    total = primitive = 0
    for a in range(1, isqrt(n // 3) + 1):
        for b in range(1, a + 1, 2):
            c, rem = divmod(n + b * b, 4 * a)
            if rem or c < a:
                continue
            count = 1 if b == a or c == a else 2
            total += count
            primitive += count * (gcd(a, b, c) == 1)
    return total, primitive


def triple_checks():
    """Compare all words with positive triples and reduced quadratic forms."""
    checked = 0
    for degree in range(1, 10):
        full = 4 * 3**degree
        odds = np.arange(1, isqrt(full) + 1, 2, dtype=np.int64)
        squares = odds * odds
        pairs = np.bincount((squares[:, None] + squares).ravel(), minlength=full + 1)
        vectors = normals(degree)
        powers = Counter(map(abs, vectors[:, 0].tolist()))
        keep = np.gcd.reduce(abs(vectors[:, 1:]), axis=1) == 1
        coprime = Counter(map(abs, vectors[keep, 0].tolist()))
        characters = set()
        for s in map(int, odds):
            if s % 3 == 0:
                continue
            n = full - s * s
            triples = int(pairs[n - squares[squares < n]].sum())
            total, primitive = classes(n)
            assert n % 24 == 11 and triples == powers.pop(s) == 3 * total
            assert 0 < primitive <= total and coprime.pop(s) == 3 * primitive
            kernel = n
            for f in range(2, isqrt(n) + 1):
                while kernel % (f * f) == 0:
                    kernel //= f * f
            assert kernel not in characters
            characters.add(kernel)
            checked += 1
        assert not powers and not coprime
    print("Positive triples, forms, word counts and distinct kernels", checked)


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            leading = row.bit_length()
            if leading not in basis:
                basis[leading] = row
                break
            row ^= basis[leading]
    return len(basis)


def multiply(first, second):
    """Hamilton products with independent row per selected word."""
    a, b, c, d = first.T
    w, x, y, z = second.T
    return np.column_stack(
        (
            a * w - b * x - c * y - d * z,
            a * x + b * w + c * z - d * y,
            a * y - b * z + c * w + d * x,
            a * z + b * y - c * x + d * w,
        )
    )


def selected_words(k, modulus):
    """Build the one-bin matrix in small blocks, retaining only its support."""
    left, right = words(k), normals(k + 1)
    selected = {}
    for start in range(0, len(left), 64):
        traces = left[start : start + 64] @ right.T
        mask = np.abs(traces) % modulus
        for i, j in zip(*np.nonzero((mask == 1) | (mask == modulus - 1))):
            code = (start + int(i)) * len(right) + int(j)
            selected[code] = abs(int(traces[i, j]))
    indices = np.array(list(selected), dtype=np.int64)
    # Test the primitive filter independently on full products, before reflection.
    i, j = np.divmod(indices, len(right))
    product = multiply(left[i], right[j] * [1, -1, -1, -1])
    assert np.array_equal(abs(product[:, 0]), list(selected.values()))
    keep = np.gcd.reduce(abs(product[:, 1:]), axis=1) == 1
    print("Unfiltered and primitive hits", len(selected), int(keep.sum()))
    return {int(code): selected[code] for code in indices[keep]}


def orbit_reps(selected, degree):
    high = 3 ** (degree - 1)
    visited = set()
    representatives = []
    for index in selected:
        if index in visited:
            continue
        representatives.append(index)
        word = index
        length = 0
        while word not in visited:
            visited.add(word)
            digit, tail = divmod(word, high)
            word = 3 * tail + (digit + 1) % 3
            assert selected[index] == selected[word]
            length += 1
        assert word == index and 3 * degree % length == 0 and length % 2 == 1
    return representatives


def fixed(word, degree):
    dual = 0
    current = word
    for _ in range(degree):
        current, digit = divmod(current, 3)
        dual = 3 * dual + (-digit) % 3
    return word == dual


def cut(k):
    degree = 2 * k + 1
    modulus = 3 ** (k - 2)
    selected = selected_words(k, modulus)
    reps = orbit_reps(selected, degree)
    palindromes = [w for w in selected if fixed(w, degree)]
    total = 4 * 3**degree
    expected = Counter()
    for j in range(-15, 16):
        t = abs(1 + 2 * modulus * j)
        n = total - t * t
        assert n > 0
        for b in range(1, isqrt(n // 8) + 1):
            a = isqrt((n - 8 * b * b) // 3)
            if 3 * a * a + 8 * b * b == n and gcd(a, b) == 1:
                expected[t] += 1
        assert expected[t] % 2 == bool(fmpz(n).is_prime())
    assert Counter(selected[w] for w in palindromes) == expected
    assert len(palindromes) % 2 == len(selected) % 2 == len(reps) % 2
    statistics = []
    for support in (selected, reps, palindromes):
        rows = [0] * 3**k
        for word in support:
            row, col = divmod(word, 3 ** (k + 1))
            rows[row] |= 1 << col
        statistics.extend((len(support), rank(rows)))
    assert statistics[-1] == statistics[-2]
    print("k, hit counts and ranks for raw, cyclic, reflected", k, *statistics)


def prime_count(x):
    """Count primes by sieving the distinct integer quotients of x."""
    root = isqrt(x)
    args = [x // j for j in range(1, root + 1)] + list(range(x // root - 1, 0, -1))
    counts = {j: j - 1 for j in args}
    for p in range(2, root + 1):
        if counts[p] == counts[p - 1]:
            continue
        start = counts[p - 1]
        for value in args:
            if value < p * p:
                break
            counts[value] -= counts[value // p] - start
    return counts[x]


def bounds():
    ctx.prec = 128
    log2_3 = arb(3).log() / arb(2).log()
    log2_10 = arb(10).log() / arb(2).log()
    assert S == K - 15 and COUNT == 2 * J + 1 < 2**26
    assert D == 2 * K + 1 and 3 * D < 2**30
    assert 100000013 * log2_10 > 332192852
    assert 4 + D * log2_3 < 332192880
    assert 2 * 332192880 * arb(2).log() + 4 < 2**30
    assert 2 ** (-arb(191) / 2) - 2 ** (-arb(100)) > 2 ** (-arb(96))
    assert K * log2_3 / 2 > 83048218 and (K + 1) * log2_3 / 2 < 83048220
    assert 3**27 < 2 ** (16 + 27)
    assert 27 * arb(2) ** (arb(1) / 27) / (arb(2).log() * arb(1).exp()) < 16
    counts = [prime_count(1 << i) for i in range(16, 28)]
    divisor_bits = 4 * counts[0] + (332192880 + sum(counts[1:]) + 26) // 27
    slices = 55365483
    assert 1 + 4 * 2 ** (arb(83048220) - arb(83048219) / 3) < arb(2) ** slices
    total_bits = 332192852 // 2 - 96 - 2
    degree_bits = 27 + slices + 3 + divisor_bits
    print("Prime counts from 2^16 through 2^27", counts)
    print("Divisor, word, row/column exponents", divisor_bits, total_bits, degree_bits)
    print(
        "Rank exponents before and after twisted rotation",
        total_bits - 2 * degree_bits,
        total_bits - 30 - 2 * degree_bits,
    )
    print(
        "Reflection support cap and compression exponent",
        26 + divisor_bits,
        total_bits - 26 - divisor_bits,
    )


if __name__ == "__main__":
    begin = process_time()
    bounds()
    triple_checks()
    for level in range(3, 8):
        cut(level)
    print("CPU seconds", process_time() - begin)
