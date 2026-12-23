"""Independent sieve, Jacobi signs and Walsh scoring of the diffusion benchmark."""

from fractions import Fraction
from hashlib import sha256
from math import comb, isqrt
from struct import pack
from time import process_time

import numpy as np
from flint import ctx, fmpz

WIDTH = 4096
LIMIT = 131_072
WORDS = 1 << 16
PICKS = 12
BLOCKS = (
    ("training", 72, 87, 11_608_173),
    ("test", 150, 173, 31_419_043),
    ("replication", 244, 267, 60_174_117),
)


def roots():
    flags = bytearray([1])*LIMIT
    for p in range(2, isqrt(LIMIT)+1):
        if flags[p]:
            flags[p*p::p] = bytes(1+(LIMIT-1-p*p)//p)
    for p in range(5, LIMIT):
        if flags[p] and pow(-58, (p-1)//2, p) == 1:
            root = int(fmpz((-58) % p).sqrtmod(p))
            yield p, -3073*pow(6, -1, p) % p, root*pow(348, -1, p) % p


def sieve(u, offset, rows):
    flags = bytearray([1])*WIDTH
    for p, center, displacement in rows:
        delta = displacement*pow(2, -u, p) % p
        for start in ((center+delta-offset) % p, (center-delta-offset) % p):
            if start < WIDTH:
                flags[start::p] = bytes(1+(WIDTH-1-start)//p)
    return flags


def features(k, n):
    word = 0
    for shift, base in ((0, 3), (8, 2)):
        x = pow(fmpz(base), k, n)
        for j in range(8):
            value = x+1
            sign = value.jacobi(n)
            if sign == 0:
                factor = value.gcd(n)
                assert 1 < factor < n, (k, n, base, j, factor)
                return None
            word |= (sign > 0) << (shift+j)
            x = x*x % n
    return word


def candidates(u, offset, rows, primorial):
    flags = sieve(u, offset, rows)
    group = []
    for j, keep in enumerate(flags):
        if not keep and j % 251:
            continue
        i = offset+j
        k = 29*(3073+6*i)**2
        n = fmpz(1)+(fmpz(k) << (2*u+1))
        if j % 251 == 0:
            assert keep == (n.gcd(primorial) == 1)
        if keep:
            word = features(k, n)
            if word is not None:
                group.append((i, word, n))
    return sum(flags), group


def walsh(values):
    for bit in range(16):
        halves = values.reshape(-1, 2, 1 << bit)
        left, right = halves[:, 0, :].copy(), halves[:, 1, :].copy()
        halves[:, 0, :] = left+right
        halves[:, 1, :] = left-right


def train(groups, labels):
    counts = np.zeros((2, WORDS), dtype=np.int64)
    for (_, group), truth in zip(groups, labels, strict=True):
        for (_, word, _), prime in zip(group, truth, strict=True):
            counts[0, word] += prime
            counts[1, word] += 1
    table = counts.copy()
    walsh(table)
    # The one-bit kernel [3, 1] has Walsh eigenvalues 4 and 2.
    table *= np.array([1 << (32-m.bit_count()) for m in range(WORDS)], dtype=np.int64)
    walsh(table)
    assert np.all(table % WORDS == 0)
    table //= WORDS
    assert np.all(table[1] > 0)
    for query in (0, 1, 0x5A3C, 0xFFFF):
        weights = np.array([3**(16-(query ^ j).bit_count()) for j in range(WORDS)])
        assert np.array_equal(table[:, query], counts @ weights)
    return [Fraction(int(p), int(total)) for p, total in table.T]


def truth(group):
    # For these Proth candidates, 3 is a quadratic nonresidue at every prime.
    return [pow(fmpz(3), (n-1)//2, n) == n-1 for _, _, n in group]


def null_counts(previous, survivors, primes):
    weights = [comb(primes, i)*comb(survivors-primes, PICKS-i) for i in range(PICKS+1)]
    assert sum(weights) == comb(survivors, PICKS)
    result = [0]*(len(previous)+PICKS)
    for i, weight in enumerate(weights):
        for j, count in enumerate(previous):
            result[i+j] += weight*count
    return result


def summarize(counts, hits):
    total = sum(counts)
    mean = sum(i*n for i, n in enumerate(counts))/total
    print("Matched mean, lift, upper tail", mean, hits/mean, sum(counts[hits:])/total)


def main():
    ctx.threads = 1
    start = process_time()
    rows = list(roots())
    primorial = fmpz.primorial_ui(LIMIT)
    matched = [1]
    held_out_hits = 0
    for name, lo, hi, offset in BLOCKS:
        groups = [candidates(u, offset, rows, primorial) for u in range(lo, hi+1)]
        train_block = name == "training"
        if train_block:
            labels = [truth(group) for _, group in groups]
            scores = train(groups, labels)
        digest = sha256()
        rankings = []
        for _, group in groups:
            top = sorted(range(len(group)), key=lambda j: (-scores[group[j][1]], group[j][0]))[:PICKS]
            digest.update(pack("<12I", *(group[j][0] for j in top)))
            rankings.append(top)
        if not train_block:
            labels = [truth(group) for _, group in groups]
        survivors = zeros = primes = 0
        hits = []
        local = [1]
        for (count, group), top, expected in zip(groups, rankings, labels, strict=True):
            survivors += count
            zeros += count-len(group)
            primes += sum(expected)
            verified = [bool(group[j][2].is_prime()) for j in top]
            assert verified == [expected[j] for j in top]
            hits.append(sum(verified))
            if not train_block:
                local = null_counts(local, len(group), sum(expected))
                matched = null_counts(matched, len(group), sum(expected))
        print(name, "sieve, zeros, retained, primes", survivors, zeros, survivors-zeros, primes)
        print("Hits by exponent, total, SHA-256", hits, sum(hits), digest.hexdigest())
        if not train_block:
            held_out_hits += sum(hits)
            summarize(local, sum(hits))
        print("CPU", process_time()-start, flush=True)
    print("Combined held-out", held_out_hits)
    summarize(matched, held_out_hits)
    print("Total CPU", process_time()-start)


if __name__ == "__main__":
    main()
