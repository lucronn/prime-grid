"""Compare Mersenne discoveries to nearby prime exponents using actual neighbors."""
from itertools import product
from math import isqrt
from time import process_time

from flint import fmpz
import numpy as np
from sympy.ntheory.primetest import MERSENNE_PRIME_EXPONENTS

from prime_thirteen_predict import POSITIONS, shifts
from structure import primes_through

WIDTH = 8192
EXAMPLE = 334_424_399
OFFSETS = np.asarray([shifts(r, sign) for r, sign in POSITIONS], dtype=np.int64)
PRIME_LIMIT = isqrt(EXAMPLE + WIDTH + 360_372)
PRIMES = primes_through(PRIME_LIMIT)


def segment(low, high):
    flags = bytearray([1]) * (high - low)
    assert low > 1
    limit = isqrt(high - 1)
    divisors = PRIMES if limit <= PRIME_LIMIT else primes_through(limit)
    for q in divisors:
        if q*q >= high:
            break
        first = max((-low) % q, q*q - low)
        if first < len(flags):
            flags[first::q] = bytes(1 + (len(flags) - 1 - first) // q)
    return np.frombuffer(flags, dtype=np.uint8)


def measure(p):
    base = p // WIDTH * WIDTH
    low, high = base - 360_372, base + WIDTH + 360_372
    assert low > 1 and high <= EXAMPLE + WIDTH + 360_372
    labels = segment(low, high)
    candidates = np.arange(base + p % 4, base + WIDTH, 4)
    eligible = labels[candidates-low].astype(bool)
    assert eligible.tolist() == [bool(fmpz(int(x)).is_prime()) for x in candidates]
    choices = candidates[eligible]
    index, = np.flatnonzero(choices == p)
    ids = choices[:,None,None] + OFFSETS
    marks = labels[ids-low]
    distinct = np.unique(ids)
    assert labels[distinct-low].tolist() == [bool(fmpz(int(x)).is_prime()) for x in distinct]
    scores = marks.sum(axis=2).max(axis=1)
    quota = len(choices) // 4
    tie = np.random.default_rng(202612231600 + p).random(len(choices))
    order = np.lexsort((tie, -scores.astype(np.int32)))
    rank = int(np.flatnonzero(order == index)[0]) + 1
    score = int(scores[index])
    above = int((scores > score).sum())
    ties = int((scores == score).sum())
    share = max(0, min(1, (quota-above) / ties))
    print("p, score, rank, quota, total, higher, equal, tie share",
          p, score, rank, quota, len(choices), above, ties, round(share, 4))
    if p == EXAMPLE:
        for i in np.flatnonzero(marks[index].sum(axis=1) == score):
            print("Best placement", POSITIONS[i], sorted(ids[index, i][marks[index, i] != 0].tolist()))
    return rank <= quota, quota / len(choices), share, set(distinct.tolist()) | set(choices.tolist())


def summarize(entries):
    law = np.array([1.])
    selected, expected, tie_average = 0, 0., 0.
    for kept, probability, share in entries:
        selected += kept
        expected += probability
        tie_average += share
        law = np.convolve(law, [1 - probability, probability])
    assert abs(law.sum() - 1) < 1e-12
    return selected, expected, selected/expected, float(law[selected:].sum()), tie_average


def main():
    assert __debug__ and len(MERSENNE_PRIME_EXPONENTS) == 52
    cases = sorted(p for p in MERSENNE_PRIME_EXPONENTS if p > 360_372)
    assert len(set(p//WIDTH for p in cases)) == len(cases)
    start = process_time()
    seen = set()
    records, components = {}, []
    common = 0
    for p in cases:
        kept, probability, share, used = measure(p)
        records[p] = kept, probability, share
        common += len(used & seen)
        seen.update(used)
        merged = [p]
        separate = []
        for group, occupied in components:
            if occupied.isdisjoint(used):
                separate.append((group, occupied))
            else:
                merged.extend(group)
                used.update(occupied)
        components = separate + [(merged, used)]
    print("Cases, unique sites, reused sites, hits, expected, lift, upper tail, tie average",
          len(cases), len(seen), common, *summarize(records.values()))
    choices = [g for g, _ in components]
    print("Components", len(choices), [g for g in choices if len(g)>1])
    alternatives = [summarize(records[p] for p in subset) for subset in product(*choices)]
    print("Disjoint comparisons", len(alternatives),
          [(min(col), max(col)) for col in zip(*alternatives)])
    measure(EXAMPLE)
    print("CPU seconds with both methods", process_time() - start)


if __name__ == "__main__":
    main()
