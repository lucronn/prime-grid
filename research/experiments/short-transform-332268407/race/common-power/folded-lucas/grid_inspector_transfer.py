"""Test order certificates built from squarefree products of listed primes."""

from heapq import heapify, heappop, heappush
from itertools import combinations
from math import gcd, prod
from time import process_time

import numpy as np
from flint import arb, ctx, fmpz

from grid_knownresidual import exponents

TARGET = 83_048_200
TRIAL_LIMIT = 4096
SMALL_V = (1, 7, 13, 19, 31, 37, 43, 61, 67, 73, 79, 97)


def subset_sums(indices):
    sums = np.empty(1 << len(indices), np.int32)
    sums[0] = 0
    for i, p in enumerate(indices):
        size = 1 << i
        np.add(sums[:size], p, out=sums[size : 2 * size])
    return sums


def count_at_least(left, right, target):
    """Every right sum above target takes all left sums, even zero."""
    full = np.count_nonzero(right >= target)
    partial = right[(right < target) & (right >= target - left[-1])]
    rejected = np.searchsorted(left, target - partial).sum()
    return int((full + len(partial)) * len(left) - rejected)


def inventory(indices):
    assert len(indices) == 43 and sum(indices) == 580_224_705
    assert min(indices) >= 12 + (sum(indices) + 1).bit_length() - 1
    ctx.prec = 128
    # Q > 2^S (1 - 43 / 2^61) and Q < 2^S for every nonempty subset.
    leading = 4 * TARGET + 12
    correction = (1 - 43 / arb(2) ** 61) ** 4
    assert arb(2) ** leading * correction > arb(10) ** 100_000_000
    assert arb(2) ** (leading - 4) + 1 < arb(10) ** 100_000_000
    assert arb(2) ** leading + 1 < arb(10) ** 100_000_001
    split = len(indices) // 2
    left, right = subset_sums(indices[:split]), subset_sums(indices[split:])
    order = left.argsort(kind="stable")
    left = left[order]
    total = count_at_least(left, right, TARGET)
    print(
        "Qualified",
        total,
        "through S = 83100000",
        total - count_at_least(left, right, 83_100_001),
    )
    masks = []
    for i in np.flatnonzero((right <= TARGET) & (right >= TARGET - left[-1])):
        target = TARGET - right[i]
        lo = left.searchsorted(target, side="left")
        hi = left.searchsorted(target, side="right")
        masks.extend((int(i) << split) + int(j) for j in order[lo:hi])
    assert (
        len(set(masks)) == len(masks) == total - count_at_least(left, right, TARGET + 1)
    )
    rows = [tuple(p for j, p in enumerate(indices) if mask >> j & 1) for mask in masks]
    assert all(sum(row) == TARGET for row in rows)
    print(
        "Exact",
        len(rows),
        "least terms",
        min(map(len, rows)),
        "include largest",
        sum(max(indices) in row for row in rows),
    )
    return rows


def tree_cost(row):
    """Compute each power omitting one prime with a binary tree."""
    lengths = list(row)
    heapify(lengths)
    cost = 0
    while len(lengths) > 1:
        length = heappop(lengths) + heappop(lengths)
        cost += length
        heappush(lengths, length)
    return cost


def screen(indices, rows):
    primes = [p for p in range(17, TRIAL_LIMIT, 8) if fmpz(p).is_prime()]
    # Trial primes are 1 modulo 8 by the order of 8Q.
    moduli = np.array(primes, dtype=np.int64)
    residues = {
        p: np.array([pow(2, p, r) - 1 for r in primes], dtype=np.int64) for p in indices
    }
    # Independent check with one product of *all* small primes.
    trial_product = prod(
        p
        for p in range(2, TRIAL_LIMIT)
        if all(p % d for d in range(2, int(p**0.5) + 1))
    )
    trial_product = fmpz(trial_product)
    combined = {p: pow(fmpz(2), p, trial_product) - 1 for p in indices}
    survivors = []
    for row in rows:
        q = np.ones_like(moduli)
        other = 1
        for p in row:
            q = q * residues[p] % moduli
            other = other * combined[p] % trial_product
        fourth = ((8 * q) ** 2 % moduli) ** 2
        passed = np.all((fourth + 1) % moduli)
        assert passed == (gcd(pow(8 * other, 4, trial_product) + 1, trial_product) == 1)
        if passed:
            survivors.append(row)
    print("Screen", len(primes), "eligible primes,", len(survivors), "survivors")
    print("Best pre-screen", min((tree_cost(row), row) for row in rows))
    print("Best post-screen", min((tree_cost(row), row) for row in survivors))


def order_check(y, f, odd_primes, n):
    if pow(y, f // 2, n) != n - 1:
        return False
    residues = 1
    for prime in odd_primes:
        residues = residues * (pow(y, f // prime, n) - 1) % n
    return residues != 0


def tree_check(y, odd_primes, n):
    """Check F = 16 times the product of distinct odd primes."""
    tree = [(p.bit_length(), p, None) for p in odd_primes]
    heapify(tree)
    while len(tree) > 1:
        a, b = heappop(tree), heappop(tree)
        heappush(tree, (a[0] + b[0], a[1] * b[1], (a, b)))
    stack = [(tree[0], pow(y, 8, n))]
    residues = 1
    sign = None
    while stack:
        (_, product, children), value = stack.pop()
        if children:
            a, b = children
            stack.append((a, pow(value, b[1], n)))
            stack.append((b, pow(value, a[1], n)))
        else:
            if product == min(odd_primes):
                sign = pow(value, product, n)
            residues = residues * (value**2 - 1) % n
    return sign == n - 1 and residues != 0


def quartic_control():
    """A v=1 prime using three small factors with the same residue property."""
    factors = [14680063, 18874367, 109051903]
    assert all(fmpz(p).is_prime() and (p + 1) % 2**21 == 0 for p in factors)
    q = prod(factors)
    assert 21 >= 12 + (q.bit_length() + 1).bit_length() - 1
    f = 16 * q
    n = 1 + (8 * q) ** 4
    assert fmpz(n).is_prime()
    y = pow(3, q * f * f, n)
    assert order_check(y, f, factors, n) and tree_check(y, factors, n)
    print("Auxiliary v=1 prime bits", n.bit_length())


def controls():
    indices = (17, 19, 31, 61, 89, 107, 127)
    assert all(fmpz(2**p - 1).is_prime() for p in indices)
    assert all(v == 1 or fmpz(v).is_prime() for v in SMALL_V)
    tested = 0
    primes = []
    for size in range(1, len(indices) + 1):
        for row in combinations(indices, size):
            if min(row) < 12 + (sum(row) + 1).bit_length() - 1:
                continue
            mersennes = [2**p - 1 for p in row]
            q = prod(mersennes)
            for v in SMALL_V:
                tested += 1
                f = 16 * v * q
                n = 1 + q * f**3
                assert n % 24 == 17
                odd = mersennes + ([v] if v > 1 else [])
                prime = bool(fmpz(n).is_prime())
                y = pow(3, q * f * f, n)
                assert (pow(y, f // 2, n) == n - 1) == (
                    pow(3, (n - 1) // 2, n) == n - 1
                )
                if not prime:
                    assert not order_check(y, f, odd, n)
                    continue
                for w in range(1, 33):
                    y = pow(3 * w * w, q * f * f, n)
                    assert tree_check(y, odd, n) == order_check(y, f, odd, n)
                    if order_check(y, f, odd, n):
                        break
                else:
                    raise AssertionError("More seeds required")
                for ell in [2] + odd:
                    assert not order_check(pow(y, ell, n), f, odd, n)
                    assert not tree_check(pow(y, ell, n), odd, n)
                primes.append((row, v, w))
    print("Reduced tests", tested, "primes", len(primes), "rows/v/w", primes)


if __name__ == "__main__":
    start = process_time()
    indices = [p for p in exponents() if 61 <= p <= 82_589_933]
    rows = inventory(indices)
    screen(indices, rows)
    quartic_control()
    controls()
    print("CPU seconds", round(process_time() - start, 3))
