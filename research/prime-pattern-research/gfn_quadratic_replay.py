"""Independent verification of shifted-quadratic ranks and conditional tails."""

from fractions import Fraction
from hashlib import sha256
from math import comb, isqrt
from time import process_time

import numpy as np
from gmpy2 import jacobi, powmod


def full_period_weights(length, shift, offsets, moduli):
    """Compare exact numerator products, omitting the common denominator."""
    weights = [1] * len(offsets)
    # Reuse a single period buffer. The largest q is below 2^14.
    limit = max(q for k, q in moduli if 32 <= k < 256)
    assert limit < 2**14
    squares = np.arange(limit, dtype=np.int32)**2
    buffer = np.empty((limit, len(offsets)), dtype=np.int32)
    for k, q in moduli:
        if not 32 <= k < 256:
            continue
        base = buffer[:q]
        np.add(squares[:q, None], offsets, out=base)
        base %= q
        base *= pow(2, shift, q)
        base %= q
        for _ in range(length.bit_length() - 1):
            np.square(base, out=base)
            base %= q
        for i, count in enumerate(np.count_nonzero(base == q - 1, axis=0)):
            weights[i] *= q - int(count)
    return weights


def perfect_powers(limit):
    result = set()
    for root in range(2, isqrt(limit) + 1):
        value = root**2
        while value <= limit:
            result.add(value)
            value *= root
    return result


def alternate_witness(n):
    """Proth tests with a Jacobi-negative base other than three."""
    witness = 5
    while jacobi(witness, n) == 1:
        witness += 2
    return jacobi(witness, n) == -1 and powmod(witness, n // 2, n) == n - 1


def exact_tail(rows, observed):
    """Convolve integer hypergeometric numerators without resampling."""
    ways = [1]
    for size, count, quota in rows:
        weights = [comb(count, i) * comb(size-count, quota-i)
                   for i in range(min(quota, count)+1)]
        assert sum(weights) == comb(size, quota)
        new = [0] * (len(ways) + len(weights) - 1)
        for i, value in enumerate(weights):
            for j, previous in enumerate(ways):
                new[j+i] += value * previous
        ways = new
    return Fraction(sum(ways[observed:]), sum(ways))


def replay(j, shift, first, offset, expected, digest):
    length = 1 << j
    offsets = np.arange(offset, offset+128, 2)
    primes = []
    for k in range(1, 512):
        q = 2*length*k+1
        if all(q % d for d in range(3, isqrt(q)+1, 2)):
            primes.append((k, q))
    start = process_time()
    weights = full_period_weights(length, shift, offsets, primes)
    print(j, "direct full periods CPU", process_time()-start)
    excluded = perfect_powers(1 << shift)
    rng = np.random.Generator(np.random.PCG64(202612210538 + j))
    ties = rng.random((96, 64))
    masks = np.zeros((4, 96, 64), dtype=bool)
    labels = np.zeros((96, 64), dtype=bool)
    sizes = [0]*4
    rows = []
    for row, t in enumerate(range(first, first+192, 2)):
        pools = [[], [], []]
        for col, c in enumerate(offsets):
            d = t*t+int(c)
            if d % 3 == 0 or d in excluded:
                continue
            sizes[0] += 1
            assert d < 1 << shift and d % 2 == 1
            n = (d << shift)**length+1
            first_hit = next((k for k, q in primes if n % q == 0), 512)
            for i, depth in enumerate((32, 256, 512)):
                if first_hit >= depth:
                    pools[i].append(col)
                    sizes[i+1] += 1
            if first_hit >= 32:
                labels[row, col] = alternate_witness(n)
                assert not labels[row, col] or first_hit == 512
        early, primary, deep = pools
        quota = len(primary)//2
        rows.append((len(primary), int(labels[row].sum()), quota))
        for arm, pool in enumerate((early, primary, primary, deep)):
            order = sorted(pool, key=lambda i: ties[row, i])
            if arm < 2:
                order.sort(key=lambda i: weights[i], reverse=True)
            count = quota if arm else len(early)//2
            masks[arm, row, order[:count]] = True
    assert sha256(masks.tobytes()).hexdigest() == digest
    hits = [int((arm & labels).sum()) for arm in masks]
    actual = sizes + [int(labels.sum())] + hits
    assert actual == expected
    mean = sum(Fraction(count*quota, size) for size, count, quota in rows)
    tail = exact_tail(rows, hits[1])
    assert tail > Fraction(1, 40) and hits[1]/mean < Fraction(11, 10)
    print("Cohorts, positives, four hits", actual)
    print("Expectation, lift, exact upper tail", float(mean), float(hits[1]/mean), float(tail))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable independent checks")
    replay(3, 21, 887, 2, [4063, 1461, 1157, 1074, 75, 38, 38, 40, 40],
           "8b8141ee52292ee4d6672bdde1096d9c98a990401a8babb64bcf6a0c55439b1b")
    replay(4, 22, 1313, 130, [4128, 2448, 1944, 1783, 67, 32, 31, 38, 39],
           "b5861f2f29fa97753cf5be127f61b87cb46f7fea75495374c930550d2ed024eb")
