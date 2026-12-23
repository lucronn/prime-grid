"""Verify the three-move minimum, the total cost and the unrestricted one-row search."""
from collections import Counter
from itertools import batched, combinations, product
from pathlib import Path
import sys

from flint import fmpz
import numpy as np

from prime_thirteen_ranks import COUNT
from prime_thirteen_ranks_disjoint import (GAP, OFFSETS, RESIDUES, SIZE, START, fits,
                                          prime_grid, prime_list, rank_centers)
from prime_thirteen_ranks_strip import ORIGINAL, certificates


def base_starts(raw):
    """Count at least nine primes by adding the wheel rows, without wrap."""
    groups = {count: [] for count in range(9, 14)}
    for col in range(0, raw.shape[1], 32):
        bits = np.unpackbits(raw[:, col:col+32], axis=1, bitorder="little")
        counts = bits[:-12].copy()
        for i in range(1, 13):
            counts += bits[i:i+len(counts)]
        for r, c in zip(*np.nonzero(counts >= 9), strict=True):
            s = int(GAP*r+RESIDUES[8*col+c])
            if s+12*GAP <= SIZE:
                groups[counts[r, c]].append(s)
    assert groups.pop(13) == [START]
    return groups


def selections(primes, group, four):
    """Select moved row sets first and then assign their replacement primes."""
    radius = 4 if four else 26
    budget = 4 if four else 3
    targets = (np.array(sorted(group))[:, None]+OFFSETS).astype(primes.dtype)
    orig = primes.searchsorted(targets)
    low = primes.searchsorted(targets-radius)
    high = primes.searchsorted(targets+radius, side="right")
    keep = (primes[np.minimum(orig, COUNT-1)] == targets) & ~np.isin(targets, list(ORIGINAL))
    available = high-low-keep
    feasible = (low < high).all(axis=1) & ((~keep).sum(axis=1) <= budget)
    if four:
        feasible &= (available > 0).sum(axis=1) >= budget
    for n in np.flatnonzero(feasible):
        base = targets[n].tolist()
        original = orig[n].tolist()
        forced = np.flatnonzero(~keep[n]).tolist()
        optional = np.flatnonzero(keep[n] & (available[n] > 0)).tolist()
        choices = {}
        for i in forced+optional:
            choices[i] = [j for j in range(low[n,i], high[n,i])
                          if primes[j] != base[i] and primes[j] not in ORIGINAL]
        extra = budget-len(forced)
        for k in ([extra] if four else range(extra+1)):
            for added in combinations(optional, k):
                change = forced+list(added)
                for indices in product(*(choices[i] for i in change)):
                    residual = original.copy()
                    for i, j in zip(change, indices, strict=True):
                        residual[i] = j
                    if four and sorted(abs(int(primes[residual[i]])-base[i])
                                       for i in change) != [2, 2, 2, 4]:
                        continue
                    yield base[0], residual


def scan(primes, groups, four):
    for count in range(9 if four else 10, 13):
        totals = np.zeros(4, dtype=np.int64)
        selections_by_group = (line for group in batched(groups[count], 4096)
                               for line in selections(primes, group, four))
        for batch in batched(selections_by_group, 16_384):
            sources, rows = zip(*batch, strict=True)
            positions = np.asarray(rows, dtype=np.int64)+1
            errors, unique, retained = rank_centers(positions, COUNT)
            totals[:3] += (len(batch), unique.sum(), retained.sum())
            for ix in np.flatnonzero(retained):
                start = sources[ix]
                values = primes[positions[ix]-1]
                ranks = tuple(map(int, positions[ix]))
                rank, value = fits(primes, values, ranks)
                assert rank[3] and rank[0] == errors[ix] and rank[1]+6*rank[2] == ranks[6]
                if not value[3] or rank[2] == value[2] or value[1]+6*value[2] != ranks[6]:
                    continue
                totals[3] += 1
                shifts = (values-start-OFFSETS).tolist()
                yield ("H", start, rank[2], value[2], rank[1], value[1], rank[0], value[0], *shifts)
        yield ("S", count, len(groups[count]), *map(int, totals))


def describe_hit(primes, hit):
    _, start, rb, vb, ra, va, rank_error, value_error, *shifts = hit
    values = start+OFFSETS+shifts
    assert all(fmpz(int(v)).is_prime() for v in values)
    ranks = primes.searchsorted(values)+1
    assert ra+6*rb == va+6*vb == ranks[6] and rb != vb
    print("Crossing", hit, "values", values.tolist(), "ranks", ranks.tolist())
    for line, radius, ref in [(ra+np.arange(13)*rb, rank_error, None),
                              (va+np.arange(13)*vb, value_error, primes)]:
        certs = certificates(values, ranks, line, radius, ref)
        print("Smallest forcing sets", sorted(sorted(c) for c in certs
                                               if len(c) == min(map(len, certs))))


def compare(records, path):
    expected = Path(path).read_text().splitlines()
    assert sorted(expected) == sorted(" ".join(map(str, r)) for r in records)
    print("Independent match", len(expected), path)


def replacement_ranks(fixed, missing):
    """Any unique best rank fit meeting row 7 must survive these bounds."""
    rows = np.delete(np.arange(-6, 7), missing)
    known = np.delete(fixed, missing)
    if missing == 6:
        # A line joining the ends with its slope rounded down provides
        # a competitor. Use both roundings for the midpoint.
        b = int((fixed[-1]-fixed[0])//12)
        mid = int((fixed[-1]+fixed[0])//2)
        radius = max(int(abs(known-c-rows*b).max()) for c in (mid, mid+1))
        assert 1 <= mid-6*b and mid+1+6*b <= COUNT
        return range(max(1, mid-radius), min(COUNT, mid+1+radius)+1)

    j = missing-6
    center = int(fixed[6])
    anchor = -6 if j > 0 else 6
    chord = int((fixed[anchor+6]-center)//anchor)
    deviation = int(abs(known-center-rows*chord).max())
    width = 2*deviation+12
    lo = max(1, chord-width)
    hi = min((center-1)//6, (COUNT-center)//6, chord+width)
    slopes = np.arange(lo, hi+1)
    errors = known-center-rows*slopes[:, None]
    radii = abs(errors).max(axis=1)
    cap = np.full_like(radii, COUNT-1)
    for delta in (-1, 1):
        # Pivot about the missing row, leaving its fitted rank unchanged.
        left = center-j*delta-6*(slopes+delta)
        legal = (slopes+delta > 0) & (left > 0) & (left+12*(slopes+delta) <= COUNT)
        moved = abs(errors-delta*(rows-j)).max(axis=1)
        cap[legal] = np.minimum(cap[legal], moved[legal]-1)
    choices = set()
    for index in np.flatnonzero(radii <= cap):
        predicted = int(center+j*slopes[index])
        radius = int(cap[index])
        choices.update(range(max(1, predicted-radius), min(COUNT, predicted+radius)+1))
    return sorted(choices)


def single(primes, group):
    stats = Counter()
    for start in sorted(group):
        targets = start+OFFSETS
        fixed = primes.searchsorted(targets)+1
        missing, = np.flatnonzero(primes[fixed-1] != targets)
        if not ORIGINAL.isdisjoint(targets):
            stats["touch original"] += 1
            continue
        stats["eligible starts"] += 1
        stats["middle missing"] += int(missing == 6)
        choices = np.array(replacement_ranks(fixed, missing), dtype=np.int64)
        if not len(choices):
            continue
        choices = choices[~np.isin(primes[choices-1], list(ORIGINAL))]
        stats["replacements after bounds"] += len(choices)
        rows = np.tile(fixed, (len(choices), 1))
        rows[:, missing] = choices
        # The endpoint bound only needs a positive span for the trial line.
        assert np.all(rows[:, -1]-rows[:, 0] >= 12)
        _, _, retained = rank_centers(rows, COUNT)
        for positions in rows[retained]:
            values = primes[positions-1]
            assert np.all(np.diff(values) > 0)
            rank, value = fits(primes, values, tuple(map(int, positions)))
            assert rank[3] and rank[1]+6*rank[2] == positions[6]
            replacement = int(values[missing])
            yield ("R", start, replacement, rank[2], rank[1], rank[0])
            if value[3] and value[1]+6*value[2] == positions[6] and value[2] != rank[2]:
                shifts = (values-targets).tolist()
                describe_hit(primes, ("H", start, rank[2], value[2], rank[1], value[1],
                                      rank[0], value[0], *shifts))
                yield ("W", start, replacement, rank[2], value[2], rank[1], value[1],
                       rank[0], value[0])
    print("Single replacement", stats)


def main(paths):
    _, raw = prime_grid(1, SIZE)
    groups = base_starts(raw)
    primes = prime_list(raw)
    # Any row in a column sharing a factor with 30,030 must be composite
    # except possibly the first. Check small and odd-shift exceptions.
    assert min(map(min, groups.values())) > 28
    assert all(not fmpz(x+2*GAP).is_prime() for x in range(-2, 9))
    assert all(sum(fmpz(s+i*GAP).is_prime() for i in range(13)) <= 7 for s in range(1, 13))
    for four, path in enumerate(paths[:2]):
        records = list(scan(primes, groups, four))
        compare(records, path)
        hits = [r for r in records if r[0] == "H"]
        for row in records:
            if row[0] == "S":
                print(*row)
        costs = Counter(max(map(abs, h[8:])) for h in hits)
        print("By largest move", costs, "starts", len({h[1] for h in hits}))
        for hit in hits:
            if max(map(abs, hit[8:])) == min(costs):
                describe_hit(primes, hit)
    records = list(single(primes, groups[12]))
    compare(records, paths[2])
    print("One move", Counter(r[0] for r in records))
    print("Winners", [r for r in records if r[0] == "W"])


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 4:
        raise SystemExit("Run with assertions enabled and replay paths")
    main(sys.argv[1:])
