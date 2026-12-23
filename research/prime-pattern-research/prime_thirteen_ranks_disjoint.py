"""Replicate the crossing at fixed step using exact lines and separated intervals."""
from collections import Counter
from hashlib import sha256
from math import isqrt

import numpy as np
from flint import ctx, fmpz

from prime_thirteen import GAP, RESIDUES, SIZE, START, prime_grid
from prime_thirteen_ranks import fit, prime_list, ranks
from prime_thirteen_ranks_disjoint_check import fit as chord_fit
from structure import primes_through

# Complete through one trillion starts in prime_thirteen_records.md.
EXACT = (START, 2_085_471_361, 132_420_258_931, 185_041_386_139, 682_539_280_751,
         834_172_298_383, 834_172_328_413, 856_378_247_603, 856_378_277_633,
         888_867_525_577, 931_115_864_233)
OFFSETS = np.arange(13, dtype=np.int64)*GAP
WIDTH = 13*GAP


def fits(primes, values, positions):
    for reference in (None, primes):
        error, line, unique = fit(values, positions, reference)
        yield error, line[0], line[1]-line[0], int(unique)


def exact_runs():
    divisors = primes_through(isqrt(EXACT[-1]+WIDTH))[1:]
    for start in EXACT:
        lo = start-GAP//2
        hi = lo+WIDTH
        odd = np.ones(WIDTH//2, dtype=bool)
        for p in divisors:
            if p*p >= hi:
                break
            first = max(p*p, lo+1+((-lo-1) % p))
            if first % 2 == 0:
                first += p
            odd[(first-lo-1)//2::p] = False
        primes = lo+1+2*np.flatnonzero(odd)
        direct = [n for n in range(lo+1, hi, 2) if fmpz(n).is_prime()]
        assert np.array_equal(primes, direct)
        values = start+OFFSETS
        positions = ranks(primes, values)
        rank, value = fits(primes, values, positions)
        offsets = [i-1 for i in positions]
        for optimum, use_values in ((rank, False), (value, True)):
            assert optimum == chord_fit(direct, offsets, lo, 1, by_value=use_values)
        changes = [a+6*b-positions[6] if unique else None for _,a,b,unique in (rank, value)]
        print("Exact", start, "errors", rank[0], value[0], "steps", rank[2], value[2],
              "unique", rank[3], value[3], "middle shifts", changes)


def snapped(primes, start):
    targets = (start+OFFSETS).astype(primes.dtype)
    right = primes.searchsorted(targets)
    left = right-1
    assert left[0] >= 0 and right[-1] < len(primes)
    which = np.where(targets-primes[left] <= primes[right]-targets, left, right)
    values = primes[which]
    assert np.max(np.abs(targets-values)) < GAP//2
    return values, tuple(map(int, which+1))


def disjoint(primes):
    counts = Counter()
    checksum = sha256()
    first = START-GAP//2
    for j in range(-((first-1)//WIDTH), (SIZE+1-first)//WIDTH):
        start = START+j*WIDTH
        edge = start-GAP//2
        assert 1 <= edge and edge+WIDTH <= SIZE+1
        values, positions = snapped(primes, start)
        rank, value = fits(primes, values, positions)
        for _, a, b, _ in (rank, value):
            assert edge <= primes[a-1] < primes[a+12*b-1] < edge+WIDTH
        row = (j, values[6], *rank, *value)
        checksum.update((",".join(map(str, row))+"\n").encode("ascii"))
        counts["blocks"] += 1
        within = rank[0] <= 22 and value[0] <= 426
        counts["within"] += within
        counts["strict"] += rank[0] < 22 and value[0] < 426
        if rank[3] and value[3]:
            counts["unique"] += 1
            if rank[1]+6*rank[2] == value[1]+6*value[2] == positions[6]:
                counts["retained"] += 1
                counts["retained with adjacent steps"] += abs(rank[2]-value[2]) == 1
                print("Kept", row, "adjustments", (values-start-OFFSETS).tolist())
    print("Disjoint", counts, checksum.hexdigest())
    assert checksum.hexdigest() == "b9316ba71e43e5d484cba6d0325afa582aa5ceaca4f8e6775f3cd81ae24b3a81"


def nearly_complete(raw):
    """Rolling count, verified by keeping bit sets allowing zero, one or two misses."""
    starts = {}
    rows = len(raw)-12
    for first in range(0, raw.shape[1], 18):
        packed = raw[:, first:first+18]
        bits = np.unpackbits(packed, axis=1, bitorder="little")
        cumulative = np.empty((len(bits)+1, bits.shape[1]), dtype=np.uint16)
        cumulative[0] = 0
        bits.cumsum(axis=0, dtype=np.uint16, out=cumulative[1:])
        total = cumulative[13:]-cumulative[:-13]
        full, one, two = [np.full_like(packed[:rows], 255) for _ in range(3)]
        for shift in range(13):
            hit = packed[shift:shift+rows]
            two = (two & hit) | one
            one = (one & hit) | full
            full &= hit
        for minimum, matches in ((11, two), (12, one), (13, full)):
            assert np.array_equal(matches, np.packbits(total >= minimum, axis=1, bitorder="little"))
        for r, c in zip(*np.nonzero(total >= 11), strict=True):
            start = int(GAP*r+RESIDUES[8*first+c])
            if start+12*GAP <= SIZE:
                starts[start] = int(total[r, c])
    assert [a for a in starts if starts[a] == 13] == [START]
    return starts


def compare_near(primes, starts):
    stats = {i: Counter() for i in (11, 12, 13)}
    for start, count in sorted(starts.items()):
        edge = max(1, start-3*GAP)
        end = start+15*GAP
        assert end <= SIZE+1
        values, positions = snapped(primes, start)
        adjustments = values-start-OFFSETS
        assert np.count_nonzero(adjustments) == 13-count
        rank, value = fits(primes, values, positions)
        lo, hi = map(int, primes.searchsorted(np.array([edge, end], dtype=primes.dtype)))
        local = primes[lo:hi].tolist()
        offsets = [i-lo-1 for i in positions]
        for optimum, use_values in ((rank, False), (value, True)):
            assert optimum == chord_fit(local, offsets, edge, lo+1, by_value=use_values, stop_edge=end)

        counts = stats[count]
        counts["windows"] += 1
        if not (rank[3] and value[3]):
            continue
        counts["unique"] += 1
        if rank[1]+6*rank[2] != positions[6] or value[1]+6*value[2] != positions[6]:
            continue
        counts["keep"] += 1
        if rank[2] != value[2]:
            counts["different"] += 1
            counts["prime center"] += int(adjustments[6] == 0)
            counts["within"] += rank[0] <= 22 and value[0] <= 426
            print("Crossing", count, start, int(values[6]), rank, value, adjustments.tolist())
    for count, counts in stats.items():
        print("Near", count, counts)


def common_moves(primes, starts):
    report = Counter()
    hits = []
    for start, count in sorted(starts.items()):
        if count == 13:
            continue
        targets = (start+OFFSETS).astype(primes.dtype)
        before = primes.searchsorted(targets)
        missing = np.flatnonzero(primes[before] != targets)
        assert len(missing) == 13-count
        # Every target is odd and above 40. Only even shifts can work.
        assert start > 40 and start % 2 and targets[-1]+38 < SIZE
        offsets = np.arange(-38, 39, 2, dtype=primes.dtype)
        candidates = targets[missing, None]+offsets
        choices = primes.searchsorted(candidates)
        valid = np.all(primes[choices] == candidates, axis=0)
        if not valid.any():
            continue
        edge = max(1, start-3*GAP)
        end = start+15*GAP
        lo, hi = map(int, primes.searchsorted(np.array([edge, end], dtype=primes.dtype)))
        local = primes[lo:hi].tolist()
        for shift, replacement in zip(offsets[valid], choices[:, valid].T, strict=True):
            positions = before.copy()
            positions[missing] = replacement
            values = primes[positions]
            indices = tuple(map(int, positions+1))
            rank, value = fits(primes, values, indices)
            for optimum, use_values in ((rank, False), (value, True)):
                assert optimum == chord_fit(local, (positions-lo).tolist(), edge, lo+1,
                                            by_value=use_values, stop_edge=end)
            report[count, "trials"] += 1
            if rank[3] and value[3] and rank[2] != value[2]:
                if rank[1]+6*rank[2] == value[1]+6*value[2] == indices[6]:
                    hits.append((abs(int(shift)), start, int(shift), (missing+1).tolist(),
                                 indices[6], rank, value))
    print("Common moves", report)
    for hit in sorted(hits):
        print("Match", hit)


def rank_centers(rows, count):
    """Check every integer slope admitted by endpoint error bounds, batching entire columns."""
    trial = (rows[:, -1]-rows[:, 0]+6)//12
    residuals = rows-rows[:, :1]-trial[:, None]*np.arange(13)
    upper = np.max(np.abs(residuals), axis=1)
    assert np.all(rows[:, 0]+12*trial <= count)
    span = rows[:, -1]-rows[:, 0]
    first = np.maximum(1, (span-2*upper+11)//12)
    last = (span+2*upper)//12
    best = upper+1
    unique = np.zeros(len(rows), dtype=bool)
    retained = np.zeros_like(unique)
    for offset in range(int(max(last-first))+1):
        take = np.flatnonzero(first+offset <= last)
        slope = first[take]+offset
        intercepts = rows[take]-slope[:, None]*np.arange(13)
        low = intercepts.min(axis=1)
        high = intercepts.max(axis=1)
        # Intersect all intercept ranges with the prime list boundaries.
        end = count-12*slope
        error = np.maximum.reduce(((high-low+1)//2, 1-low, high-end))
        a = np.maximum(1, high-error)
        b = np.minimum(end, low+error)
        assert np.all(a <= b)
        better = error < best[take]
        unique[take[error == best[take]]] = False
        indices = take[better]
        best[indices] = error[better]
        unique[indices] = (a == b)[better]
        retained[indices] = (a+6*slope)[better] == rows[indices, 6]
    assert np.all(best <= upper)
    return best, unique, unique & retained


def independent_moves(primes, starts):
    from itertools import product

    rows, sources = [], []
    for start, count in sorted(starts.items()):
        if count == 13:
            continue
        targets = (start+OFFSETS).astype(primes.dtype)
        positions = primes.searchsorted(targets)
        missing = set(np.flatnonzero(primes[positions] != targets))
        options = [range(int(a), int(b)) for a, b in zip(primes.searchsorted(targets-38),
                                                        primes.searchsorted(targets+39), strict=True)]
        # For one hole also allow one extra, already prime, position to move.
        original = tuple(map(int, positions))
        choices = set()
        for extra in ([None] if count == 11 else range(13)):
            free = sorted(missing if extra is None else missing | {extra})
            for replacements in product(*(options[i] for i in free)):
                changed = list(original)
                for i, position in zip(free, replacements, strict=True):
                    changed[i] = position
                choices.add(tuple(changed))
        rows.extend(sorted(choices))
        sources.extend([start]*len(choices))
    rows = np.asarray(rows, dtype=np.int64)+1
    for result in sorted(crossings(primes, sources, rows)):
        print("Separate", result)


def crossings(primes, sources, rows):
    """Use rank bounds on all selections, then test both fits on every possible crossing."""
    errors, unique, retained = rank_centers(rows, len(primes))
    print("Selections, rank unique, rank retained", len(rows), unique.sum(), retained.sum())
    previous = None
    for start, entries, error, single, kept in zip(sources, rows, errors, unique, retained, strict=True):
        if start != previous:
            previous = start
            edge = max(1, start-3*GAP)
            end = start+15*GAP
            lo, hi = map(int, primes.searchsorted(np.array([edge, end], dtype=primes.dtype)))
            local = primes[lo:hi].tolist()
        offsets = (entries-lo-1).tolist()
        rank = chord_fit(local, offsets, edge, lo+1, by_value=False)
        assert (error, single) == (rank.error, rank.unique)
        assert kept == bool(rank.unique and rank.start+6*rank.step == entries[6])
        if not kept:
            continue
        values = primes[entries-1]
        value = chord_fit(local, offsets, edge, lo+1, by_value=True, stop_edge=end)
        assert (rank, value) == tuple(fits(primes, values, tuple(map(int, entries))))
        if value.unique and rank.step != value.step and value.start+6*value.step == entries[6]:
            shifts = (values-start-OFFSETS).tolist()
            moves = [(i, d) for i, d in enumerate(shifts, 1) if d]
            yield max(map(abs, shifts)), int(start), moves, rank.step, value.step


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ctx.threads = 1
    exact_runs()
    _, raw = prime_grid(1, SIZE)
    primes = prime_list(raw)
    disjoint(primes)
    starts = nearly_complete(raw)
    compare_near(primes, starts)
    common_moves(primes, starts)
    independent_moves(primes, starts)
