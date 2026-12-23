"""How much can exact prime counts help with uniformly tied GFN residue patterns?"""

from collections import Counter
from functools import lru_cache
from hashlib import sha256
from itertools import combinations_with_replacement, product
from math import comb, expm1, fsum, log1p, prod
from time import process_time

import numpy as np

from gfn_rank_budget import GAMMA, TARGET, WIDTHS
from gfn_universal_witness import LOW, HIGH, TOTAL, census
from structure import primes_through


LIVE = 6_038_901
RATE = GAMMA*32/WIDTHS[-1]
CUTS = (23, 29, 31)


def histograms(marks=None):
    """Index by the actual N residues, with a separate group test for every q."""
    tables = {}
    for q in primes_through(CUTS[-1])[1:]:
        even_part = (q-1) & -(q-1)
        assert even_part <= 16
        labels = [(pow(d << 53, 1 << 22, q)+1) % q for d in range(q)]
        projected = [pow(d, even_part, q) for d in range(q)]
        pairs = set(zip(labels, projected))
        size = 1+(q-1)//even_part
        assert len(pairs) == len(set(projected)) == len(set(labels)) == size
        assert sorted(Counter(labels).values()) == [1]+[even_part]*(size-1)
        ranks = {v:i for i, v in enumerate(sorted(set(labels)))}
        tables[q] = size, np.array([ranks[v] for v in labels], dtype=np.uint32)

    cells = prod(size for size, _ in tables.values())
    assert cells == 11_796_480
    counts = np.zeros(cells, dtype=np.uint32)
    block = 1 << 17
    for start in range(0, TOTAL, block):
        d = LOW+2*np.arange(start, min(TOTAL, start+block), dtype=np.uint32)
        codes = np.zeros_like(d)
        for q, (size, values) in tables.items():
            codes *= size
            codes += values[d % q]
        if marks is not None:
            codes = codes[marks[start:start+len(d)] == 0]
        np.add.at(counts, codes, 1)
    assert int(d[-1]) == HIGH
    results = {}
    for q in reversed(CUTS):
        assert counts.sum() == (TOTAL if marks is None else LIVE)
        frequencies = np.bincount(counts)
        print("Histogram SHA256", sha256(frequencies.astype('<u8').tobytes()).hexdigest())
        results[q] = {i:int(c) for i, c in enumerate(frequencies) if i and c}
        print("Q, theoretical, occupied, min, max, singleton groups, members in sizes <=12",
              q, len(counts), sum(results[q].values()), min(results[q]), max(results[q]),
              results[q].get(1, 0), sum(t*c for t, c in results[q].items() if t <= 12))
        counts = counts.reshape(-1, tables[q][0]).sum(axis=1, dtype=np.uint32)
    return results


def mass_limits(hist, n, threshold):
    """Extrema for one threshold over all allocations of exactly raw−n deletions."""
    raw = sum(m*c for m, c in hist.items())
    remaining = raw-n
    small = sum(m*c for m, c in hist.items() if m <= threshold)
    large = sorted(m for m in hist if m > threshold)
    possible = small
    for m in large:
        used = min(hist[m], remaining//(m-threshold))
        remaining -= used*(m-threshold)
        possible += used*threshold
    capacity = 0
    available = n//(threshold+1)
    for m in reversed(large):
        kept = min(available, hist[m])
        available -= kept
        capacity += kept*m
    return max(0, n-capacity), min(n, possible)


def forecast(hist, n, k, p):
    """Integrate the maximum one-hit probability, then charge within-cell pairs."""
    if k == 0:
        return 0., 0., 0.
    largest = max(hist)
    low = []
    high = []
    for s in range(min(k, largest), largest+1):
        drop = min(1, k/s)-(min(1, k/(s+1)) if s < largest else 0)
        lower, upper = mass_limits(hist, n, s)
        low.append(drop*-expm1(lower*log1p(-p)))
        high.append(drop*-expm1(upper*log1p(-p)))
    gross = -expm1(n*log1p(-p))
    marginal = min(1, n*p, p*sum(c*min(k, m) for m, c in hist.items()))
    return fsum(low), min(gross, fsum(high)+k*n*p*p/2, marginal), marginal


@lru_cache(None)
def success(m, r, k):
    trials = min(m, k)
    return 1-comb(m-r, trials)/comb(m, trials)


def controls():
    # Independent enumeration of labeled counts, all allocations and deletion results.
    tested = patterns = 0
    for sizes in combinations_with_replacement(range(1, 5), 3):
        hist = Counter(sizes)
        raw = sum(sizes)
        cases = list(product(*(range(m+1) for m in sizes)))
        for n in range(1, raw+1):
            remaining = [row for row in cases if sum(row) == n]
            for s in range(1, max(sizes)+1):
                mass = [sum(m for m in row if m <= s) for row in remaining]
                assert mass_limits(hist, n, s) == (min(mass), max(mass))
                tested += 1
        p = .2
        for k in (1, 2, 3):
            allocations = [x for x in cases if sum(x) == k]
            total = 0.
            for counts in cases:
                best = max(success(m, r, k) for m, r in zip(sizes, counts))
                mixed = max(1-prod(1-success(m, r, t) for m, r, t in zip(sizes, counts, allocation))
                            for allocation in allocations)
                assert abs(mixed-best) < 1e-12
                weight = prod(comb(m, r)*p**r*(1-p)**(m-r) for m, r in zip(sizes, counts))
                total += best*weight
                patterns += 1
            lower, upper, _ = forecast(hist, raw, k, p)
            assert lower-1e-12 <= total <= upper+1e-12
    print("Deletion and counted-label controls", tested, patterns)


def report(hist):
    for q in CUTS:
        print("Q, k, rate multiplier, lower, upper, marginal cap, necessary fraction of oracle")
        for k, multiplier in ((12, 1.), (12, .9), (12, 1.1), (10, 1.), (24, 1.)):
            values = forecast(hist[q], LIVE, k, RATE*multiplier)
            print(q, k, multiplier, *values, TARGET/values[1])
    print("Conditional target and matched random", TARGET, -expm1(12*log1p(-RATE)))


def screened():
    marks = census()
    assert sha256(marks.tobytes()).hexdigest() == "a61049757dd90d8001ba7001c7b05ebadf70dc352fe64fe4e86a49410bf35437"
    assert np.count_nonzero(marks == 0) == LIVE
    hist = histograms(marks)
    report(hist)
    for q in CUTS:
        left, right = 1, max(hist[q])
        while left < right:
            mid = (left+right)//2
            if forecast(hist[q], LIVE, mid, RATE)[0] >= TARGET:
                right = mid
            else:
                left = mid+1
        previous = forecast(hist[q], LIVE, left-1, RATE)
        selected = forecast(hist[q], LIVE, left, RATE)
        assert previous[1] < TARGET <= selected[0]
        years = (left*2_298_974.896701268+3_872_501.972040332+60)/31_557_600
        print("Q, minimal oracle slots, previous upper, selected lower, years",
              q, left, previous[1], selected[0], years)


def main():
    controls()
    started = process_time()
    hist = histograms()
    print("Enumeration CPU s", process_time()-started)
    report(hist)
    if any(low < TARGET <= high for low, high, _ in
           (forecast(hist[q], LIVE, 12, RATE) for q in (29, 31))):
        screened()


if __name__ == "__main__":
    main()
