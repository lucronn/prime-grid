"""Count prime labels with ordinary divisor rows and read their grid signatures."""
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import prod
from random import Random
from time import process_time

import numpy as np
from flint import ctx

from grid_octic import COUNT, FIRST, LIMIT, R, STEP, screen, small_primes, value
from grid_octic_row import (BITS, CHUNK, FIELD, controls, divisors, fingerprint,
                            residue, valuation)


@cache
def moduli(order):
    lower, upper = {2: (1049, 1433), 3: (1051, 1621)}[order]
    return [p for p in small_primes(upper) if p >= lower and
            p % 48 not in (1, 7) and (p-1) % order == 0]


@cache
def digits(p, order):
    """Powers in the order-two or order-three group, with 1 coded as zero."""
    values = [pow(i, (p-1)//order, p) for i in range(1, p)]
    roots = sorted(set(values))
    assert len(roots) == order and roots[0] == 1
    return [-1]+[roots.index(x) for x in values]


def signature(n, order):
    result = [digits(p, order)[n % p] for p in moduli(order)]
    assert -1 not in result
    return result


def pattern(p, order):
    # All labels at this modulus repeat after p input positions.
    codes = digits(p, order)
    step = pow(2, R, p)
    row = [codes[value(step*(FIRST+STEP*j) % p) % p] for j in range(p)]
    assert -1 not in row
    return np.array(row, np.uint64)


def verify_signatures(order, packed):
    primes = moduli(order)
    assert len(primes) == {2: 45, 3: 29}[order]
    rows = [pattern(p, order)*np.uint64(order**i) for i, p in enumerate(primes)]
    codes = np.empty(8803028, np.uint64)
    offset = 0
    block = 1 << 19
    for lo in range(0, COUNT, block):
        length = min(block, COUNT-lo)
        local = np.zeros(length, np.uint64)
        for row in rows:
            p = len(row)
            shifted = np.roll(row, -(lo % p))
            end = length-length % p
            local[:end].reshape(-1, p)[:] += shifted
            local[end:] += shifted[:length-end]
        flags = np.unpackbits(packed[lo//8:(lo+length+7)//8], count=length)
        selected = local[flags.view(bool)]
        codes[offset:offset+len(selected)] = selected
        offset += len(selected)
    assert offset == len(codes)
    codes.sort()
    # Count adjacent ties also after dropping the first (least significant) digit.
    lost = 0
    for lo in range(1, len(codes), block):
        hi = min(lo+block, len(codes))
        left, right = codes[lo-1:hi-1], codes[lo:hi]
        assert np.all(left < right)
        lost += int(np.count_nonzero(left//order == right//order))
    assert lost == {2: 1, 3: 3}[order]
    digest = sha256(codes.astype("<u8", copy=False)).hexdigest()
    assert digest == {
        2: "1f0a5fa8951134e033d1cf3870d8ed225ab8855a7dfd7b171d06edbae3d0ee62",
        3: "75ed0998ef773b7e3e3217d042d21583737de6a2296cb005b29e36c7a4ae4f80",
    }[order]
    print("Order, moduli, unique signatures, losses without first, SHA-256",
          order, len(primes), len(codes), lost, digest)


def min_order(sums, precision):
    """Minimum 2-adic valuation, capped at the supplied precision."""
    bits = int(np.bitwise_or.reduce(sums))
    return valuation((bits & ((1 << precision)-1)) | (1 << precision))


class MaskPass:
    """Small-instance query simulation, given the complete ordinary divisor list."""

    def __init__(self, ds, height, precision, seed):
        self.precision = precision
        self.calls = 0
        self.weights = np.array([
            list(map(int, fingerprint([residue(d, height)], seed).to_list()))
            for d in ds], np.int64)
        self.total = min_order(self.weights.sum(axis=0), precision)
        self.quadratic = np.array([signature(d, 2) for d in ds], np.int64).T
        self.cubic = np.array([signature(d, 3) for d in ds], np.int64).T
        self.seven = np.array([digits(7, 3)[d % 7] for d in ds], np.int64)
        assert np.all(self.seven >= 0)

    def has_negative(self, j):
        sums = (1-2*self.quadratic[j]) @ self.weights
        return min_order(sums, self.precision) == self.precision

    def count(self, j, prefix, target):
        """Number of prime labels with digit j plus the given linear form = target."""
        exponents = self.cubic[j]+target*self.seven
        for index, coefficient in prefix:
            exponents += coefficient*self.cubic[index]
        chars = exponents % 3
        # 1, omega and omega^2=-1-omega, in two integer coordinates.
        real = np.array([1, 0, -1], np.int64)[chars] @ self.weights
        imag = np.array([0, 1, -1], np.int64)[chars] @ self.weights
        self.calls += 1
        return min(min_order(real, self.precision), min_order(imag, self.precision))


def isolate(oracle):
    """Read one prime signature by following the smallest nonempty child."""
    total = size = oracle.total
    if total == 0:
        return None
    prefix = []
    result = []
    for j in range(len(moduli(3))):
        counts = [0, 0, 0]
        scale = 3**len(prefix)
        for coefficients in product(range(3), repeat=len(prefix)):
            terms = [(i, a) for (i, _), a in zip(prefix, coefficients, strict=True)]
            shift = sum(x*a for (_, x), a in zip(prefix, coefficients, strict=True))
            first = oracle.count(j, terms, shift % 3)
            second = oracle.count(j, terms, (shift+1) % 3)
            counts[0] += first
            counts[1] += second
            counts[2] += total-first-second
        outside = (total-size)*scale//3
        assert all(c >= outside and (c-outside) % scale == 0 for c in counts)
        children = [(c-outside)//scale for c in counts]
        assert sum(children) == size
        chosen, digit = min((c, i) for i, c in enumerate(children) if c)
        if chosen < size:
            prefix.append((j, digit))
        result.append(digit)
        size = chosen
    assert size == 1
    return result


def scaled():
    assert digits(7, 3)[5] == 2
    for table, _, row_precision in controls():
        rng = Random(128+row_precision)
        seed = [FIELD([rng.getrandbits(1) for _ in range(BITS)])
                for _ in range((row_precision-2+CHUNK-1)//CHUNK)]
        values = {v: prod(p**e for p, e in entry[0].items()) for v, entry in table.items()}
        signs = {v: signature(n, 2) for v, n in values.items()}
        lookup = {tuple(signature(n, 3)): v for v, n in values.items()}
        assert len(lookup) == len(table)
        cases = hits = checks = worst = 0
        for length in range(len(table)+1):
            for labels in combinations(table, length):
                components = sum((table[v][0] for v in labels), Counter())
                primes = [v for v in labels if table[v][1]]
                oracle = MaskPass(divisors(components), row_precision, len(labels)+1, seed)
                assert oracle.total == len(primes)
                for j in range(len(moduli(2))):
                    expected = any(signs[v][j] == 1 for v in primes)
                    assert oracle.has_negative(j) == expected
                    checks += 1
                recovered = isolate(oracle)
                if primes:
                    assert lookup[tuple(recovered)] in primes
                    hits += 1
                else:
                    assert recovered is None
                worst = max(worst, oracle.calls)
                cases += 1
                if length == len(table):
                    print("Full scaled set, prime count, selected v, cubic calls",
                          labels, oracle.total, lookup[tuple(recovered)], oracle.calls)
        print("Row precision, subsets, nonempty, quadratic checks, worst cubic calls",
              row_precision, cases, hits, checks, worst)


def main():
    start = process_time()
    ctx.threads = 1
    eligible = [p for p in small_primes(LIMIT) if p > 7 and p % 48 in (1, 7)]
    packed = np.packbits(screen(eligible))
    verify_signatures(2, packed)
    verify_signatures(3, packed)
    scaled()
    print("CPU seconds", round(process_time()-start, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
