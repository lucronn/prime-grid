"""Exhaustive arithmetic controls for the selector sieve."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from math import comb, gcd, isqrt, lcm, prod

import numpy as np

from overlap_check import factor
from primitive import divisors
from quadratic_check import ramanujan
from selector_bounds import HALF
from structure import primes_through
from word_sigma import BLOCK


TRIAL = primes_through(100)


@cache
def phi(n):
    return prod((p-1)*p**(e-1) for p, e in factor(n, TRIAL))


def sieve_weights(x, z):
    entries = {}
    for d in range(1, z+1):
        parts = factor(d, TRIAL)
        if all(p > x and e == 1 for p, e in parts):
            entries[d] = F((-1)**len(parts), phi(d))
    gain = sum(map(abs, entries.values()))
    weights = defaultdict(F)
    for d, coefficient in entries.items():
        for t in divisors(d):
            parity = (-1)**len(factor(d//t, TRIAL))
            weights[t] += coefficient*t*parity/gain
    assert weights[1] == 1 and all(abs(w) <= 1 for w in weights.values())
    # A divisibility indicator expands into all additive characters modulo the lcm.
    fourier = defaultdict(F)
    for d, first in weights.items():
        for e, second in weights.items():
            modulus = lcm(d, e)
            for q in divisors(modulus):
                fourier[q] += first*second/modulus
    assert fourier[1] == 1/gain
    for q, value in fourier.items():
        if q > 1:
            primes = factor(q, TRIAL)
            assert all(p > x and e == 1 for p, e in primes)
            assert abs(value)*gain <= F(3**len(primes), phi(q))
            if len(primes) == 1:
                limit = sum(abs(c) for d, c in entries.items() if d*q <= z and d % q)
                assert value == -F(q, (q-1)**2)*limit/gain**2
    return entries, gain, weights, fourier


def matrix_checks():
    stats = Counter()
    for x, z in ((2, 15), (3, 21), (5, 37)):
        entries, gain, weights, fourier = sieve_weights(x, z)
        stats["coefficients"] += len(fourier)
        for n in range(1, 129):
            character = sum(a*ramanujan(d, n) for d, a in entries.items())/gain
            direct = sum(w for d, w in weights.items() if n % d == 0)
            expanded = sum(c*ramanujan(q, n) for q, c in fourier.items())
            assert direct == character and expanded == direct**2
            stats["identities"] += 1
        stride = prod(primes_through(x))
        side = 64
        offsets = np.arange(side**2).reshape(side, side)
        bound = (1+z**4/side)*max(abs(float(c)) for q, c in fourier.items() if q > 1)
        for shift in (1, 5, 11):
            start = 1+stride*(shift+z)
            values = start+stride*offsets
            table = sum(float(w)*(values % d == 0) for d, w in weights.items())**2
            trial = primes_through(isqrt(int(values.max())))
            labels = np.ones_like(values, dtype=bool)
            for p in trial:
                labels &= (values % p != 0) | (values == p)
            assert np.allclose(table[labels], 1)
            centered = table-float(1/gain)
            singular = np.linalg.svd(centered, compute_uv=False)[0]/side
            assert singular <= bound+1e-10
            # Two independent word masks define a nonnegative rank-one selector.
            left = (np.arange(side) % 3 != 0)
            right = (np.arange(side) % 5 < 2)
            select = left[:, None] & right
            hits = int(labels[select].sum())
            upper = select.mean()*float(1/gain)+singular*select.mean()**.5
            assert hits/side**2 <= upper+1e-12
            stats["matrices"] += 1
            stats["inputs"] += values.size
            stats["selected"] += int(select.sum())
            stats["selected primes"] += hits
            stats["all primes"] += int(labels.sum())
    print("sieve", dict(stats))


@cache
def projection(n, count):
    # Build the first column by direct Gram-Schmidt, without the determinant identity.
    column = [F(0)]*n
    basis = []
    for j in range(count):
        vector = [F(t**j) for t in range(n)]
        for prev, norm in basis:
            scale = sum(a*b for a, b in zip(vector, prev))/norm
            vector = [a-scale*b for a, b in zip(vector, prev)]
        norm = sum(a*a for a in vector)
        basis.append((vector, norm))
        column = [a+b*vector[0]/norm for a, b in zip(column, vector)]
    error = prod(F(n-i, n+i-1) for i in range(1, count+1))
    assert 1-column[0] == sum((a-int(i == 0))**2 for i, a in enumerate(column)) == error
    return tuple(column)


def ranks():
    checks = 0
    for n in range(6, 21):
        for count in range(1, min(n, 10)+1):
            projection(n, count)
        for k in (1, 5):
            count = min(8, n-k+1)
            head_error = 1-projection(n, count)[0]
            for t in range(n):
                approx = sum(comb(t, j)*projection(n-j, count)[t-j]
                             for j in range(min(t+1, k)))
                assert (approx-int(t < k))**2 <= (k*n**(k-1))**2*head_error
                checks += 1
    print("projection columns, rank checks", projection.cache_info().currsize, checks)


def step_projection():
    checks = 0
    for size in range(6, 21):
        edges = [(j+1)*(size-1-j) for j in range(size)]
        rows = []
        weights = []
        remaining = F(1)
        for degree in range(size):
            eigenvalue = degree*(degree+1)
            row = [F(1)]
            for j in range(size-1):
                back = edges[j-1]*(row[j]-row[j-1]) if j else 0
                row.append(row[j]+(back-eigenvalue*row[j])/edges[j])
            assert edges[-2]*(row[-1]-row[-2]) == eigenvalue*row[-1]
            assert all(sum(a*b for a, b in zip(row, other)) == 0 for other in rows)
            rows.append(row)
            weights.append(1/sum(a*a for a in row))
            remaining -= weights[-1]
            assert remaining == prod(F(size-i, size+i-1) for i in range(1, degree+2))
            for k in (5, 7):
                if size < 2*k:
                    continue
                growth = F(1)
                for j in range(1, k):
                    growth *= 3+F(eigenvalue, j*(size-k))
                    assert abs(row[j]) <= growth
            checks += 1
        assert remaining == 0
        for count in range(1, size):
            for k in (5, 7):
                power = 4*(k-1)
                tail = sum(F(r, count)**power*weights[r] for r in range(count, size))
                parts = sum(weights[count:])
                for j in range(count+1, size):
                    change = F(j**power-(j-1)**power, count**power)
                    parts += change*sum(weights[j:])
                assert tail == parts
    print("step eigenvectors and projection tails", checks)


def walsh(values):
    result = values.copy()
    step = 1
    while step < len(result):
        pairs = result.reshape((-1, 2*step))
        left, right = pairs[:, :step].copy(), pairs[:, step:].copy()
        pairs[:, :step] = left+right
        pairs[:, step:] = left-right
        step *= 2
    return result


def folds():
    stats = Counter()
    for bits in range(3, 9):
        size = 1 << bits
        indices = np.arange(size)
        reversed_bits = np.array([int(f"{n:0{bits}b}"[::-1], 2) for n in indices])
        for mapping in (indices, reversed_bits, (indices+2*indices**2) % size, indices//2):
            multiplicity = np.bincount(mapping, minlength=size)
            cost = np.mean(multiplicity**2)**.5
            assert cost == 1 or abs(cost-2**.5) < 1e-12
            high_indices = indices[:, None] ^ mapping
            for q in (7, 11, 13):
                for a in range(1, q):
                    phase = np.exp(2j*np.pi*np.arange(q)/q)
                    low = phase[(a*indices) % q]
                    high = phase[(a*size*indices) % q]
                    direct = (low*high[high_indices]).mean(axis=1)
                    merged = np.zeros(size, dtype=complex)
                    np.add.at(merged, mapping, low)
                    spectrum = walsh(high)/size
                    actual = walsh(walsh(merged)*spectrum)/size
                    assert np.allclose(actual, direct, atol=1e-12, rtol=0)
                    assert np.abs(direct).mean() <= cost*max(abs(spectrum))+1e-12
                    product = 1
                    for j in range(bits):
                        x = phase[(a*size*(1 << j)) % q]
                        product *= max(abs(1+x), abs(1-x))/2
                    assert abs(product-max(abs(spectrum))) < 1e-12
                    stats["phases"] += 1
                    stats["word comparisons"] += size
    # At the all-ones XOR word, the two halves are complementary.
    q = 269_089_806_001
    assert q > BLOCK and pow(2, HALF, q) == 1
    assert all(q % p for p in primes_through(isqrt(q)))
    print("fold checks, exceptional divisor", dict(stats), q)


def windows():
    cases = 0
    for bits in range(2, 11):
        for mask in range(1 << bits):
            for width in range(1, bits//2+1):
                count = bits//width
                density = sorted(((mask >> (j*width)) & ((1 << width)-1)).bit_count()
                                 for j in range(count))
                assert sum(density[:2])*count <= 2*mask.bit_count()
                cases += 1
    print("scattered-window checks", cases)


def comparisons():
    side, slots = 32, 7
    rows = np.arange(side)
    low = np.array([((i+2)*rows+rows**2+i) % 23 for i in range(slots)])
    high = np.array([(3*i*rows+rows**2+5*i) % 17 for i in range(slots)])
    scores = low[:, :, None]+high[:, None, :]
    order = np.argsort(-scores, axis=0, kind="stable")
    true_rank = np.argsort(order, axis=0)
    stats = Counter()
    for bins in (1, 2, 4, 8, 16):
        rounded = np.zeros_like(true_rank)
        errors = np.zeros((side, side), dtype=int)
        for i in range(slots):
            for j in range(i+1, slots):
                differences = low[i]-low[j]
                indices = np.argsort(differences)
                grouped = indices.reshape(bins, -1)
                representative = np.empty_like(indices)
                representative[grouped] = grouped[:, :1]
                exact = scores[i] >= scores[j]
                vote = differences[representative, None] >= high[j]-high[i]
                assert (exact != vote).sum() <= side**2//bins
                errors += exact != vote
                rounded[i] += ~vote
                rounded[j] += vote
                stats["tied scores"] += int((scores[i] == scores[j]).sum())
                stats["comparisons"] += side**2
        for k in (1, 5):
            changed = ((rounded < k) != (true_rank < k)).sum(axis=0)
            assert np.all(changed <= 2*errors)
            stats["changed"] += int(changed.sum())
            stats["output cells"] += side**2
            stats["wrong size"] += int(((rounded < k).sum(axis=0) != k).sum())
    print("ordered scores", dict(stats))


if __name__ == "__main__":
    matrix_checks()
    ranks()
    step_projection()
    folds()
    windows()
    comparisons()

