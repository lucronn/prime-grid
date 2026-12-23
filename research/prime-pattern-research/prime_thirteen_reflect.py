"""Find primes Q with prime reflections 2p-Q on the saved and census lines."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt

import numpy as np
from flint import fmpz

from prime_thirteen_fan import LINE
from prime_thirteen_directions import FIRST, ROWS, STEP, windows
from prime_thirteen_slopes_check import ordinary_sieve

LAST = LINE[-1]
TOP = 536_838_145
ALL = (1 << 13)-1
WEIGHTS = [m.bit_count() for m in range(ALL+1)]
RUNS = [max(map(len, bin(m)[2:].split('0'))) for m in range(ALL+1)]


def trial(n):
    return n > 1 and all(n % p for p in range(2, isqrt(n)+1))


def verify(q, mids, partners):
    assert len({q, *mids, *partners}) == 1 + len(mids) + len(partners)
    assert all(map(trial, (q, *mids, *partners)))
    assert all(q+b == 2*p for p, b in zip(mids, partners, strict=True))


def complete():
    """All 13 partners must themselves appear in the census with double step."""
    entries = list(windows())
    hits = []
    possibilities = []
    for a, d in entries:
        for f, step in entries:
            if step != 2*d:
                continue
            q = 2*a-f
            if not 2 <= q <= TOP:
                continue
            possibilities.append((a, d, q, f))
            assert trial(q) == bool(fmpz(q).is_prime())
            if trial(q):
                centers = tuple(a+i*d for i in ROWS)
                partners = tuple(f+i*step for i in ROWS)
                verify(q, centers, partners)
                hits.append((a, d, q, f))
    # Second traversal by midpoint arithmetic, using the partner window and Q.
    by_step = defaultdict(list)
    for a, d in entries:
        by_step[d].append(a)
    found = set()
    for f, step in entries:
        for start in by_step[step//2]:
            qs = {2*(start+i*(step//2))-(f+i*step) for i in ROWS}
            q, = qs
            if 2 <= q <= TOP and fmpz(q).is_prime():
                found.add((start, step//2, q, f))
    assert found == set(hits)
    assert [(f, d) for f, d in entries if d == 2*STEP] == [(4943, 60060)]
    assert len(hits) == 7
    double = sorted(entry for entry in hits if entry[-1] == 245_956_873)
    (a, d, q, f), following = double
    assert following == (a+d, d, q+2*d, f)
    mids = tuple(a+i*d for i in range(14))
    partners = tuple(f+i*2*d for i in ROWS)
    assert len({*mids, *partners, q, q+2*d}) == 29
    assert not trial(f-2*d) and not trial(f+26*d)
    assert not trial(q-2*d) and not trial(q+4*d)
    print("All cross averages for two hubs fill 14 consecutive rows", mids)
    print("Eligible pairs, complete hits", len(possibilities), len(hits))
    print("Center start, step, hub, partner start", sorted(hits))
    print("Repeated centers and partners",
          [x for x in Counter((a, d) for a, d, q, f in hits).items() if x[1] > 1],
          [x for x in Counter((f, 2*d) for a, d, q, f in hits).items() if x[1] > 1])
    return hits


def score(flags):
    # Odd primes only. Q=2 has no prime partner. Sieve indices are (n-1)/2.
    # Reverse a different prefix of the same prime array for each midpoint.
    for p in LINE:
        flags[p//2] = 0
    bits = np.frombuffer(flags, dtype=np.uint8)
    counts = np.zeros(ALL+1, dtype=np.int64)
    weights = np.array(WEIGHTS, dtype=np.uint8)
    hubs = {}
    for start in range(0, len(bits), 65_536):
        stop = min(len(bits), start+65_536)
        masks = np.zeros(stop-start, dtype=np.uint16)
        for i, p in enumerate(LINE):
            if p > start:
                mirrors = bits[max(0, p-stop):p-start][::-1]
                masks[:len(mirrors)] |= np.left_shift(mirrors, i, dtype=np.uint16)
        masks[bits[start:stop] == 0] = 0
        counts += np.bincount(masks, minlength=ALL+1)
        for j in np.flatnonzero(weights[masks] >= 11):
            hubs[2*(start+int(j))+1] = int(masks[j])
    return counts, hubs


def independent():
    # Sieve the single progression of possible Q directly, without reversing
    # the odd sieve. For Q and every partner >3 we need Q congruent to p mod 6.
    n = (2*LAST-3-FIRST%6)//6+1
    initial = FIRST % 6
    assert initial == 1
    live = bytearray([1])*n
    live[0] = 0
    for p in range(5, isqrt(2*LAST)+1, 2):
        if p % 3 == 0:
            continue
        j = (p*p-initial)//6
        live[j::p] = bytes((n-1-j)//p+1)
    for p in LINE:
        live[p//6] = 0
    counts = Counter()
    last = [(2*p-2*initial)//6 for p in LINE]
    for j, flag in enumerate(live):
        if flag:
            code = 0
            for i, index in enumerate(last):
                if j <= index and live[index-j]:
                    code |= 1 << i
            counts[code] += 1
    exceptions = {3, *(2*p-3 for p in LINE)}
    for q in exceptions:
        if trial(q):
            counts[sum(1 << i for i, p in enumerate(LINE)
                       if 2*p-q not in LINE and trial(2*p-q))] += 1
    return {k: v for k, v in counts.items() if k}


def leaders():
    flags = ordinary_sieve(2*LAST)
    counts, hubs = score(flags)
    hist = {k: int(c) for k, c in enumerate(counts) if k and c}
    assert hist == independent()
    for metric in (WEIGHTS, RUNS):
        best = max(metric[k] for k in hist)
        assert best == 11
        winners = [q for q, k in hubs.items() if metric[k] == best]
        assert len(winners) == sum(hist[k] for k in hist if metric[k] == best)
        print("Best, count, hubs", best, len(winners), winners)
        for q in winners:
            mids = [p for i, p in enumerate(LINE) if hubs[q] >> i & 1]
            verify(q, mids, [2*p-q for p in mids])
    assert winners == [25_071_223] and hubs[winners[0]] == 4094
    return flags


def at_end(flags, center, radius):
    """For an extreme row both members of its pair must be within R of it."""
    def valid(x):
        return FIRST-radius <= x <= LAST+radius and flags[x//2]

    for s in range(6, radius+1, 6):
        if valid(center-s) and valid(center+s):
            for q in (center-s, center+s):
                partners = [2*p-q for p in LINE]
                mask = sum(1 << i for i, b in enumerate(partners) if valid(b))
                yield q, mask


def assignments(qa, qb, ma, mb):
    options = [[q for q, m in ((qa, ma), (qb, mb)) if m >> i & 1] for i in ROWS]
    for selected in product(*options):
        partners = tuple(2*p-q for p, q in zip(LINE, selected))
        if len({qa, qb, *LINE, *partners}) != 28:
            continue
        overhang = max(max(b-LAST, FIRST-b) for b in (qa, qb, *partners))
        yield overhang, qa, qb, selected, partners


def two_hubs(flags):
    for radius in (15_014, 30_029, 60_059, 90_089):
        assert 2*radius < LAST-FIRST
        low = list(at_end(flags, FIRST, radius))
        high = list(at_end(flags, LAST, radius))
        best = radius+1
        results = []
        for qa, ma in low:
            for qb, mb in high:
                if ma | mb != ALL:
                    continue
                for item in assignments(qa, qb, ma, mb):
                    if item[0] < best:
                        best = item[0]
                        results.clear()
                    if item[0] == best:
                        results.append(item)
        print("Radius, choices on both ends and ties", radius, len(low), len(high), len(results))
        if results:
            for r, qa, qb, selected, partners in results:
                verify(qa, [p for p, q in zip(LINE, selected) if q == qa],
                       [b for b, q in zip(partners, selected) if q == qa])
                verify(qb, [p for p, q in zip(LINE, selected) if q == qb],
                       [b for b, q in zip(partners, selected) if q == qb])
            print("Minimum and examples", results[:2])
            return results
    raise AssertionError("No solutions in pilot range")


def check_two_hubs(results):
    """Rescan at the optimum by intersecting lists of hubs for each midpoint."""
    bound = 61_884
    low, high = FIRST-bound, LAST+bound
    sets = []
    for p in LINE:
        valid = set()
        for s in range(2, min(p-low, high-p)+1, 2):
            if p-s in LINE or p+s in LINE:
                continue
            if fmpz(p-s).is_prime() and fmpz(p+s).is_prime():
                valid.update((p-s, p+s))
        sets.append(valid)
    matches = []
    for q in sets[0]:
        partners = sets[-1].intersection(*(valid for valid in sets if q not in valid))
        for other in partners:
            choices = [valid & {q, other} for valid in sets]
            for picked in product(*choices):
                reflected = tuple(2*p-x for x, p in zip(picked, LINE))
                if len(set(reflected) | {q, other}) == 15:
                    matches.append((q, other, picked, reflected))
    assert len(matches) == len(results) == 1 and results[0] == (bound, *matches[0])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    complete()
    check_two_hubs(two_hubs(leaders()))
