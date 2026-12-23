"""Check modular Proth witnesses and length bounds for repeated digit rules."""

from collections import Counter
from itertools import combinations, permutations, product
from math import gcd
from random import Random
from time import process_time

import numpy as np

from digit_sieve import M
from structure import primes_through


def correlation(coeff, n):
    d = len(coeff)
    assert d*n*n < 1 << 62
    star = np.r_[coeff[0], -coeff[:0:-1]]
    result = np.convolve(coeff, star)
    result[:d-1] -= result[d:]
    t = sum((-1 if i & 1 else 1)*int(v)**2 for i, v in enumerate(coeff))
    return result[:d] % n, t % n


def transfer(digits, n):
    """Compute every negacyclic shift by digit addition with a binary carry."""
    width = digits[0][0].shape[0]
    pairs = width**2
    assert 4*pairs*n*n < 1 << 62
    # Both boundary vectors consist of ones. The initial carry is zero.
    shifts = np.zeros((1, 2*pairs), dtype=np.int64)
    shifts[0, :pairs] = 1
    alternating = np.ones(pairs, dtype=np.int64)
    for j, (low, high) in enumerate(digits):
        same0 = np.kron(low, low)
        same1 = np.kron(high, high)
        same = (same0 + same1) % n
        upper = np.kron(high, low) % n
        lower = np.kron(low, high) % n
        zero = np.zeros_like(same)
        t0 = np.block([[same, zero], [upper, lower]])
        t1 = np.block([[upper, lower], [zero, same]])
        shifts = np.vstack((shifts @ t0, shifts @ t1)) % n
        signed = (same0 - same1) % n if j == 0 else same
        alternating = alternating @ signed % n
    answer = shifts[:, :pairs].sum(axis=1) - shifts[:, pairs:].sum(axis=1)
    return answer % n, int(alternating.sum()) % n


def word_controls():
    # Test noncommuting matrices too. The geometric witness uses diagonal ones.
    rng = Random(20261216)
    n = 673
    for _ in range(32):
        digits = [[np.array([rng.randrange(n) for _ in range(4)]).reshape(2, 2)
                   for _ in range(2)] for _ in range(5)]
        values = []
        for i in range(1 << len(digits)):
            row = np.ones(2, dtype=np.int64)
            for j, matrices in enumerate(digits):
                row = row @ matrices[i >> j & 1] % n
            values.append(int(row.sum()) % n)
        direct, t = correlation(np.array(values), n)
        shifts, signed = transfer(digits, n)
        assert t == signed and np.array_equal(direct, shifts)


def inputs():
    primes = primes_through(1 << 10)[1:]
    counts = Counter()
    for m in range(5, 11):
        d = 1 << (m-1)
        for k in range(d+1, 2*d, 2):
            n = (k << m) + 1
            prime = all(n % p for p in primes if p*p <= n)
            counts["primes" if prime else "composites"] += 1
            # Reciprocity: n == 1 mod 4, so (a/n)=(n/a) for odd prime a.
            a = next(p for p in primes if p < n and pow(n, p//2, p) != 1)
            if n % a == 0:
                assert not prime
                counts["direct_factors"] += 1
                continue
            g = pow(a, k, n)
            assert (pow(g, d, n) == n-1) == prime
            left, right = pow(g, -1, n), -g % n
            coeff = np.array([(pow(left, i, n) + pow(right, i, n)) % n
                              for i in range(d)], dtype=np.int64)
            direct, t = correlation(coeff, n)
            identity = np.eye(2, dtype=np.int64)
            digits = []
            for _ in range(m-1):
                digits.append((identity, np.diag([left, right])))
                left, right = left*left % n, right*right % n
            shifted, signed = transfer(digits, n)
            assert np.array_equal(direct, shifted) and signed == t
            counts["shifts"] += d
            assert (not direct.any() and gcd(t, n) == 1) == prime
            if prime:
                assert t == 2*d
                assert (coeff[0]*coeff[3] - coeff[1]*coeff[2]) % n
                counts["rank_two"] += 1
            elif not direct.any():
                counts["composite_product_only"] += 1
    print("Proth controls:", dict(counts))


def central_polynomial(x, y, p):
    d = len(x)
    powers = [np.eye(d, dtype=np.int64)]
    for _ in range(2*d-2):
        powers.append(powers[-1] @ x % p)
    signed = {}
    for order in permutations(range(d)):
        inversions = sum(u > v for i, u in enumerate(order) for v in order[i+1:])
        signed[order] = (-1)**inversions
    total = np.zeros_like(x)
    for first in signed:
        for second in signed:
            term = powers[first[0]]
            for j in range(d):
                exponent = second[j] + (first[j+1] if j+1 < d else 0)
                term = term @ y % p @ powers[exponent] % p
            total += signed[first]*signed[second]*term
    return total % p


def central_controls():
    rng = Random(20261216)
    p = 101
    for d in (1, 2, 3):
        eye = np.eye(d, dtype=np.int64)
        witness = central_polynomial(np.diag(np.arange(d)), np.roll(eye, 1, axis=1), p)
        assert witness[0, 0] and np.array_equal(witness, witness[0, 0]*eye)
        nonzero = 0
        for _ in range(32):
            x, y = [np.array([rng.randrange(p) for _ in range(d*d)]).reshape(d, d)
                    for _ in range(2)]
            value = central_polynomial(x, y, p)
            assert np.array_equal(value, value[0, 0]*eye)
            nonzero += int(value[0, 0] != 0)
        print("Central polynomial d, cyclic scalar, random nonzeros:", d, witness[0, 0], nonzero)


def small_spaces():
    """All reduced bases of dimension at most two in M_2(F_5)."""
    for dim in range(3):
        for pivots in combinations(range(4), dim):
            free = [(i, j) for i, col in enumerate(pivots)
                    for j in range(col+1, 4) if j not in pivots]
            for values in product(range(5), repeat=len(free)):
                rows = [[0]*4 for _ in pivots]
                for i, col in enumerate(pivots):
                    rows[i][col] = 1
                for (i, col), value in zip(free, values):
                    rows[i][col] = value
                yield tuple(map(tuple, rows))


def span(rows):
    basis = {}
    for row in rows:
        for i, other in basis.items():
            if row[i]:
                row = tuple((x - row[i]*y) % 5 for x, y in zip(row, other))
        if not any(row):
            continue
        pivot = next(i for i, x in enumerate(row) if x)
        inverse = pow(row[pivot], -1, 5)
        row = tuple(x*inverse % 5 for x in row)
        for i, other in basis.items():
            if other[pivot]:
                basis[i] = tuple((x - other[pivot]*y) % 5 for x, y in zip(other, row))
        basis[pivot] = row
    return tuple(basis[i] for i in sorted(basis))


def multiply(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return ((a*e+b*g) % 5, (a*f+b*h) % 5, (c*e+d*g) % 5, (c*f+d*h) % 5)


def has_unit(space):
    for weights in product(range(5), repeat=len(space)):
        if not any(weights):
            continue
        a, b, c, d = [sum(w*x for w, x in zip(weights, col)) for col in zip(*space)]
        if (a*d-b*c) % 5:
            return True
    return False


def periodic_controls():
    periods = Counter()
    latest = Counter()
    for generators in small_spaces():
        assert generators == span(generators)
        history = {}
        words = ((1, 0, 0, 1),)
        while words not in history:
            history[words] = len(history)
            words = span(multiply(x, y) for x in generators for y in words)
        first = history[words]
        unit = has_unit(generators)
        assert first <= (4 if unit else 98)
        latest[unit] = max(first, latest[unit])
        periods[len(history) - first] += 1
    assert periods.total() == 963
    print("Power-space periods, latest starts by invertibility:", dict(periods), dict(latest))


def target():
    for width in (2, 3, 4, 9, 10, 80, 81):
        size = 2*width**2
        initial = size**4 * (size**2 + size) + size
        general = 4*width**3 * (2*size**2 + size + 1) + size
        invertible = size**2
        assert (2*width)*(2*width+1) > 2*size
        print("Width, initial, refined, invertible, max cell lengths excluded:",
              width, initial, general, invertible, (M-1)//(general+1), (M-1)//(invertible+1))


if __name__ == "__main__":
    start = process_time()
    word_controls()
    inputs()
    central_controls()
    periodic_controls()
    target()
    print("CPU seconds:", process_time() - start)
