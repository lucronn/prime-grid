"""Test the phase prediction on other lines from the saved grid."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, log
from pathlib import Path

import numpy as np
from flint import fmpz

from prime_thirteen_neighbors import GAP, SAVED, SIZE, START, least_factor, windows
from prime_thirteen_neighbors_sieve import DIVISORS, rotations
from structure import primes_through


SIGNS = rotations()
LEFT = [sum(1 << j for j in range(6) if SIGNS[j][i] < 0) for i in range(13)]
FACTORS = primes_through(isqrt(2*SIZE))
MINIMUM = GAP//2
MAXIMUM = START-1
RESIDUES = np.arange(GAP, dtype=np.int32)
UNIT = np.gcd(RESIDUES, GAP) == 1
OTHER = (276_728_119, 510_510)


def runs():
    first = {}
    for line, index in windows().items():
        first.setdefault(index, line)
    assert len(first) == 494 and SAVED in first.values()
    return [line for line in first.values() if line != SAVED]


def relevant(a, step):
    factors = set()
    for m in range(1, 24):
        value = 2*a+m*step
        for q in FACTORS:
            if q*q > value:
                break
            if value % q == 0:
                factors.add(q)
                while value % q == 0:
                    value //= q
        if value > 1:
            factors.add(value)
    return sorted(q for q in factors if step % q)


def predict(a, step):
    centers = [a+i*step for i in range(13)]
    weights = [1]*3
    contrasts = {}
    for q in relevant(a, step):
        assert q > 13
        counts = [q-len({s*p % q for s, p in zip(signs, centers, strict=True)})
                  for signs in SIGNS]
        assert counts[3:] == counts[:3]
        same = [(i, j) for i, j in combinations(range(13), 2)
                if (centers[i]+centers[j]) % q == 0]
        for phase in range(3):
            signs = SIGNS[phase]
            assert counts[phase] == q-13+sum(signs[i] != signs[j] for i, j in same)
            weights[phase] *= counts[phase]
        contrasts[q] = tuple(counts[:3])
    strongest = max(contrasts, key=lambda q: Fraction(max(contrasts[q]), min(contrasts[q])))
    return tuple(Fraction(n, sum(weights)) for n in weights), strongest, contrasts[strongest]


def wheel(a, step, low, high):
    if high < low:
        return np.array([], dtype=np.int32)
    # Both signs occur at least six times, so neither entire side
    # can be divisible by a prime factor of 30,030.
    terms = RESIDUES[UNIT[(a-RESIDUES) % GAP] & UNIT[(a+RESIDUES) % GAP]]
    assert len(terms) == 1485
    blocks = np.arange(low//GAP*GAP, high+1, GAP, dtype=np.int32)
    d = (blocks[:, None]+terms).ravel()
    d = d[np.searchsorted(d, low):np.searchsorted(d, high, side="right")]
    if high >= step//2:
        with_center = (d <= 12*step) & (d % step == 0)
        between_sides = (d <= 6*step) & (d % (step//2) == 0)
        d = d[~(with_center | between_sides)]
    return d


def scan(a, step, low=MINIMUM, high=MAXIMUM):
    d = wheel(a, step, low, min(high, a-1, SIZE-a-12*step))
    total = len(d)
    centers = tuple(a+i*step for i in range(13))
    masks = np.full(len(d), 63, dtype=np.uint8)
    if len(d) and d[-1] == a-1:
        masks[-1] &= 63 ^ LEFT[0]  # 1 has no prime divisor but is not prime.
    for q in DIVISORS[6:]:
        allowed = np.full(q, 63, dtype=np.uint8)
        for i, p in enumerate(centers):
            allowed[-p % q] &= LEFT[i]
            if i:
                allowed[p % q] &= 63 ^ LEFT[i]
        exempt = int(allowed[a % q])
        allowed[a % q] &= 63 ^ LEFT[0]
        updates = allowed[d % q]
        if len(d) and d[-1] >= a-q:
            j = int(np.searchsorted(d, a-q))
            if d[j] == a-q:
                updates[j] = exempt
        masks &= updates
        if q in (23, 31, 43, 61, 97, 167, 331, 719):
            use = masks != 0
            d, masks = d[use], masks[use]
            if not len(d):
                break
    matches = []
    for x, mask in zip(d.tolist(), masks.tolist(), strict=True):
        for j, signs in enumerate(SIGNS):
            if mask & (1 << j) and all(fmpz(p+s*x).is_prime()
                                      for p, s in zip(centers, signs, strict=True)):
                matches.append((a, step, x, j))
    return total, int(np.bitwise_count(masks).sum()), matches


def score(name, lines, predictions, results):
    hit = Counter()
    by_run = []
    for line in lines:
        weights, _, _ = predictions[line]
        pick = max(range(3), key=weights.__getitem__)
        phases = [j % 3 for _, _, _, j in results[line]]
        hit["picks", pick] += 1
        if phases:
            values = np.array([len(phases), phases.count(pick), phases.count(0),
                               sum(log(3*float(weights[j])) for j in phases),
                               len(phases)*float(weights[pick])])
            by_run.append(values)
            hit.update(phases)
    if not by_run:
        print(name, "zero hits")
        return
    totals = np.stack(by_run)
    print(name, "lines, positive, picks, phase hits", len(lines), len(by_run),
          [hit["picks", i] for i in range(3)], [hit[i] for i in range(3)])
    print("Trials, predicted top hits, fixed hits, log gain, expected top hits",
          totals.sum(axis=0).tolist())
    print("Run-weighted means", (totals/totals[:, :1]).mean(axis=0).tolist())


def inspect(matches):
    paths = []
    forced = []
    locations = Counter()
    for a, step, d, phase in matches:
        centers = [a+i*step for i in range(13)]
        sites = {p+x for p in centers for x in (-d, 0, d)}
        assert len(sites) == 39 and 0 < min(sites) and max(sites) <= SIZE
        selected = [p+s*d for p, s in zip(centers, SIGNS[phase], strict=True)]
        other = [p-s*d for p, s in zip(centers, SIGNS[phase], strict=True)]
        assert all(fmpz(p).is_prime() for p in centers+selected)
        assert gcd(a+d, step) == gcd(a-d, step) == 1
        if not any(fmpz(p).is_prime() for p in other):
            forced.append((a, step, d, phase))
        paths.append(set(selected))
        locations[a, step, d] += 1
    repeated = Counter(v for group in paths for v in group)
    overlap = Counter(len(left & right) for left, right in combinations(paths, 2))
    categories = Counter()
    for i, j in combinations(range(len(matches)), 2):
        shared = len(paths[i] & paths[j])
        if not shared:
            continue
        a, step, x, first = matches[i]
        b, gap, y, second = matches[j]
        if (a, step) != (b, gap):
            categories["different lines", shared] += 1
            continue
        if y-x == 3*step and (second-first) % 6 == 3:
            signs = SIGNS[first]
            assert shared == 13-signs[:3].count(1)-signs[-3:].count(-1)
            categories["outward", shared] += 1
        elif y+x == 3*step and first == second:
            categories["through center", shared] += 1
        else:
            categories["other", shared] += 1
            print("Other overlap", matches[i], matches[j], shared)
    print("Overlap types", categories)
    print("Distances by matching phase count, forced", Counter(locations.values()), len(forced))
    print("Occurrences per selected prime, overlaps by path pair", Counter(repeated.values()), overlap)
    print("Shared prime values", sorted(p for p, n in repeated.items() if n > 1))
    print("First forced and first overall", forced[:1], matches[:1])
    return forced


def extend(replay):
    a, step = OTHER
    limit = min(a-1, SIZE-a-12*step)
    matches = []
    for low in range(1, limit+1, MAXIMUM):
        _, _, hits = scan(a, step, low, min(limit, low+MAXIMUM-1))
        matches.extend(hits)
    assert matches == [tuple(map(int, row.split())) for row in replay.read_text().splitlines()]
    print("Full line through", limit, "hits", matches)
    forced = inspect(matches)
    print("Forced in full range", forced)
    first, second = 12_456_708, 13_988_238
    assert (a, step, first, 5) in forced and (a, step, second, 2) in forced
    assert second-first == 3*step
    old, new = [], []
    for i, sign in enumerate(SIGNS[5]):
        center = a+i*step
        old.append(center+sign*first)
        new.append(center-sign*second)
        assert abs(old[i]-new[i]) == first+second
        rejected = [center-sign*first, center+sign*second]
        factors = [least_factor(n) for n in rejected]
        assert all(1 < p < n and n % p == 0 for p, n in zip(factors, rejected, strict=True))
        print(i+1, center, old[i], new[i], *factors)
    assert old[0] not in new and new[0] not in old
    for i in range(1, 13):
        other = i-3*SIGNS[5][i]
        assert old[i] == new[other] and new[i] == old[other]
    print("Retained by phase", [13-s[:3].count(1)-s[-3:].count(-1) for s in SIGNS])


def overlap_bounds():
    """Compare signed row alignment against integer intersections at every displacement."""
    def positions(phase, distance):
        return {START+i*GAP+s*distance for i, s in enumerate(SIGNS[phase])}

    for t in range(13):
        counts = {}
        for j, old in enumerate(SIGNS):
            for k, new in enumerate(SIGNS):
                if not t and j == k:
                    continue
                shared = sum(0 <= i-s*t < 13 and new[i-s*t] == s
                             for i, s in enumerate(old))
                assert shared == len(positions(j, 2) & positions(k, 2+t*GAP))
                counts[j, k] = shared
        print("Rows shifted, maximum, cases reaching 12", t, max(counts.values()),
              [pair for pair, count in counts.items() if count >= 12])


def main():
    if not __debug__:
        raise RuntimeError("Enable independent checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("replay", type=Path)
    parser.add_argument("--extend", action="store_true")
    args = parser.parse_args()
    if args.extend:
        overlap_bounds()
        extend(args.replay)
        return
    lines = runs()
    predictions = {line: predict(*line) for line in lines}
    counts = Counter()
    results = {}
    for line in lines:
        wheel_size, survived, results[line] = scan(*line)
        counts["wheel"] += wheel_size
        counts["through719"] += survived
        counts["nonempty wheel"] += bool(wheel_size)
    matches = sorted(event for events in results.values() for event in events)
    replay = sorted(tuple(map(int, row.split())) for row in args.replay.read_text().splitlines())
    assert matches == replay
    print("Counts, hits, sorted replay SHA256", counts, len(matches),
          sha256("".join("%d %d %d %d\n" % m for m in matches).encode()).hexdigest())
    split = len(lines)//2
    score("Overall", lines, predictions, results)
    score("First", lines[:split], predictions, results)
    score("Second", lines[split:], predictions, results)
    forced = inspect(matches)
    for line in [SAVED]+[m[:2] for m in (forced or matches)[:1]]:
        weights, strongest, allowed = predict(*line)
        print("Example, shares, strongest prime, counts", line, list(map(float, weights)),
              strongest, allowed)
    print("Forced", forced)


if __name__ == "__main__":
    main()
