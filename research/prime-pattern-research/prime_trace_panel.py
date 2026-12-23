"""Predeclared finite ranking panel for the first reduced trace pair."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, prod
from random import Random
from time import process_time_ns

from flint import fmpz

from character import jacobi
from prime_shared_distance import addresses
from prime_trace_spaced import raw_traces
from quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryribbonnearcheck import direct, half
from structure import primes_through


SMALL = primes_through(67)[3:]
assert len(SMALL) == 16


def grids(k):
    scale, ceiling = 1 << (k-5), 1 << (2*k)
    step = 30*scale
    c = next(i for i in range(1, 30, 2) if scale*i % 15 == 2)
    start = step*((3*ceiling+4*step-1)//(4*step))+scale*c-1
    _, _, shifts = addresses(step, 8*ceiling, 256, (269, 311, 383, 491), (1,)*4)
    assert len(set(shifts)) == 16
    rng = Random(2026121900+k)
    used, attempts, rows = set(), set(), []
    overlap = duplicate = 0
    while len(rows) < 128:
        a = rng.randrange(scale)
        if a in attempts:
            duplicate += 1
            continue
        attempts.add(a)
        labels = [start+step*(a+offset) for offset in shifts]
        if used.intersection(labels):
            overlap += 1
            continue
        assert all(3*ceiling//4 < value < 7*ceiling//8 and value % 24 == 7 for value in labels)
        used.update(labels)
        rows.append(labels)
    assert len(used) == 2048
    for row in rows:
        rng.shuffle(row)
    print("height, skipped overlapping grids, repeated proposals", k, overlap, duplicate)
    return rows


def strong(n):
    # Every label is 7 modulo 24 and n-1 has exactly one factor of two.
    assert n < 2**64 and n % 8 == 7
    return all(pow(a, (n-1)//2, n) in (1, n-1)
               for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022))


def feature(n, width, length):
    index = (n+1) >> (width-length)
    x, y = 2, 7
    for bit in bin(index)[3:]:
        side = x if bit == "0" else y
        even, odd = (2*side**2-1) % n, ((y-x)**2+1) % n
        x, y = (even, odd) if bit == "0" else (odd, even)
    return jacobi(y-x, n), jacobi((x+y)*pow(3, -1, n), n)


def features(k, rows):
    labels = [n for row in rows for n in row]
    length = 5 if k == 17 else 6
    start = process_time_ns()
    pairs = {n: feature(n, 2*k, length) for n in labels}
    elapsed = process_time_ns()-start
    start = process_time_ns()
    screened = {n: all(n % p for p in SMALL) for n in labels}
    sieve_time = process_time_ns()-start
    values = list(raw_traces(65))
    indices = Counter()
    for n in labels:
        j = (n+1) >> (2*k-length)
        indices[j] += 1
        assert values[j//2+1] < n <= values[j]
        assert 4*(j+1) < 2**(k-5)
        assert half(j, n, False) % n == 2*values[j] % n
        expected = jacobi(values[j+1]-values[j], n), jacobi((values[j+1]+values[j])//3, n)
        assert pairs[n] == expected
    print("occupied indices, symbol and small sieve CPU ms", dict(indices), elapsed/1e6, sieve_time/1e6)
    return pairs, screened


def evidence(pairs, screened):
    flags = {}
    for n in pairs:
        flags[n] = bool(fmpz(n).is_prime())
        assert flags[n] == strong(n)
        if flags[n]:
            assert direct((n+1)//4, n) == 0 and 0 not in pairs[n] and screened[n]
    zeros = {n for n in pairs if 0 in pairs[n]}
    discarded = {n for n in screened if not screened[n]}
    print("distinct labels, primes, zero symbols, sieve rejects, extra zero rejects, missed primes",
          len(flags), sum(flags.values()), len(zeros), len(discarded), len(zeros-discarded),
          sum(flags[n] for n in zeros | discarded))
    return flags


def training(pairs, flags):
    weights = {}
    for cell in product((-1, 1), repeat=2):
        outcomes = [flags[n] for n in pairs if pairs[n] == cell]
        weights[cell] = F(1+sum(outcomes), 2+len(outcomes))
        print("train cell, primes, total, posterior", cell, sum(outcomes), len(outcomes), str(weights[cell]))
    return weights


def permutation(rows, flags, screened, actual):
    # Each factor is the exact number of subsets with each possible prime count.
    masses = [1]
    for row in rows:
        live = [n for n in row if screened[n]]
        take = min(6, len(live))
        hits = sum(flags[n] for n in live)
        terms = [comb(hits, i)*comb(len(live)-hits, take-i) for i in range(min(take, hits)+1)]
        assert sum(terms) == comb(len(live), take)
        new = [0]*(len(masses)+len(terms)-1)
        for i, a in enumerate(masses):
            for j, b in enumerate(terms):
                new[i+j] += a*b
        masses = new
    total = sum(masses)
    mean = F(sum(i*w for i, w in enumerate(masses)), total)
    tail = F(sum(masses[actual:]), total)
    def quantile(numerator):
        running = 0
        for i, w in enumerate(masses):
            running += w
            if running*200 >= total*numerator:
                return i
    print("permuted mean, central 99%, lift, upper tail, qualifies", float(mean),
          (quantile(1), quantile(199)), float(actual/mean), float(tail),
          actual >= F("1.10")*mean and tail < F(".005"))


def panel(k, weights=None):
    rows = grids(k)
    pairs, screened = features(k, rows)
    if weights is None:
        return training(pairs, evidence(pairs, screened))
    scores = {n: weights.get(pair, F(0)) for n, pair in pairs.items()}
    picks = []
    for row in rows:
        keys = {"uniform": lambda n: 0, "zero": lambda n: 0 not in pairs[n],
                "sign": scores.get, "sieve": screened.get,
                "joint": lambda n: (screened[n], scores[n] if screened[n] else 0)}
        picks.append({name: sorted(row, key=key, reverse=True)[:6] for name, key in keys.items()})
    flags = evidence(pairs, screened)
    rng = Random(2026121950+k)
    shuffled = flags.copy()
    for row in rows:
        for status in (False, True):
            group = [n for n in row if screened[n] == status]
            outcomes = [flags[n] for n in group]
            rng.shuffle(outcomes)
            shuffled.update(zip(group, outcomes))
    for name in picks[0]:
        counts = [sum(flags[n] for n in item[name]) for item in picks]
        print("method, primes, recall, grid hits", name, sum(counts),
              float(F(sum(counts), sum(flags.values()))), sum(x > 0 for x in counts))
        if name == "joint":
            print("joint shuffled hits", sum(shuffled[n] for item in picks for n in item[name]))
            permutation(rows, flags, screened, sum(counts))


if __name__ == "__main__":
    fit = panel(17)
    for height in (29, 31):
        panel(height, fit)
