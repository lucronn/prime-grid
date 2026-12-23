"""Reconstruct thirteen centers using prime averages inside the 13 by 13 square."""

from collections import Counter
from itertools import combinations
from math import comb

from prime_thirteen_directions import COLUMNS, CORNERS, EDGES, FIRST, ROWS, STEP, windows
from prime_thirteen_holdout_check import prime


CENTERS = {(r, 0) for r in ROWS}


def waves(seeds, edges, reuse_sides):
    """Return the first round of each center, with zero for unreachable rows."""
    allowed = CENTERS | edges if reuse_sides else CENTERS
    known = set(seeds)
    reached = [0] * 13
    depth = 0
    while not all(reached):
        new = {((i+j)//2, (x+y)//2)
               for (i, x), (j, y) in combinations(known, 2)
               if (i+j) % 2 == 0 and (x+y) % 2 == 0}
        new = (new & allowed) - known
        if not new:
            break
        depth += 1
        for r, x in new:
            if x == 0:
                reached[r] = depth
        known.update(new)
    return tuple(reached)


def replay(a, d, seeds, side, reuse_sides):
    """Check with integer means, allowing all prime cells of the square."""
    centers = [a+r*d for r in ROWS]
    known = {centers[r]+x for r, x in seeds}
    allowed = set(centers)
    if reuse_sides:
        allowed.update(centers[r]+x for r, x in side)
    depth = {}
    round_no = 1
    while True:
        # Every candidate here is odd. An exact partner must be distinct.
        new = {mid for mid in allowed-known
               if any(2*mid-left in known for left in known)}
        if not new:
            return tuple(depth.get(p, 0) for p in centers)
        depth.update(dict.fromkeys(new, round_no))
        known.update(new)
        round_no += 1


def fastest_sixes(a, d, edges, examples):
    even_first = set()
    for extra, trace in examples:
        first = tuple(r for r, t in enumerate(trace) if t == 1)
        print("Fastest six seeds, first-round center rows", sorted(CORNERS.union(extra)), first)
        if first == tuple(range(0, 13, 2)):
            even_first.add(extra)

    # The corners give 0,6,12. An even-row extra at r gives r/2 and r/2+6.
    # An odd extra loses both pairs with the opposite corners. To get only
    # even centers and cover 2,4,8,10 the two extra rows must be 4 and 8.
    expected = {((4, x), (8, y)) for x in (-6, 6) for y in (-6, 6)
                if (4, x) in edges and (8, y) in edges}
    assert even_first == expected
    if (a, d) == (FIRST, STEP):
        assert len(even_first) == 1
    print("Six-seed sets reaching exactly the even rows first, extras beyond corners",
          len(even_first), sorted(even_first))


def exhaust(a, d, side, reuse_sides):
    """Enumerate every relevant seed set and restore ties from the other columns.

    Since D > 24, row and column means must each be exact. To reach a
    center from sides requires opposite offsets. Only ±6 can both be
    prime: odd offsets give even numbers and for ±2 or ±4 one of the
    two columns is divisible by 3. Extreme columns can only be generated
    within themselves. Each end center therefore needs both corner seeds.
    """
    edges = side & EDGES
    options = sorted(edges - CORNERS)
    inert = len(side - edges)
    counts = Counter()
    witnesses = {}
    for size in range(len(options)+1):
        for extra in combinations(options, size):
            seeds = CORNERS.union(extra)
            trace = waves(seeds, edges, reuse_sides)
            assert trace == replay(a, d, seeds, side, reuse_sides)
            if not all(trace):
                continue
            rounds = max(trace)
            witnesses.setdefault((len(seeds), rounds), []).append((extra, trace))
            for k in range(inert+1):
                counts[len(seeds)+k, rounds] += comb(inert, k)

    if not counts:
        return counts
    fewest, depth = min(counts)
    fastest, size = min((t, n) for n, t in counts)
    print("Fewest seeds, ties by rounds", fewest,
          sorted((t, c) for (n, t), c in counts.items() if n == fewest))
    print("Fastest rounds, total ties, smallest such set, ties at that size",
          fastest, sum(c for (n, t), c in counts.items() if t == fastest),
          size, counts[size, fastest])
    assert (size, fastest) == (6, 2)
    fastest_sixes(a, d, edges, witnesses[size, fastest])
    for key in sorted({(fewest, depth), (size, fastest)}):
        assert len(witnesses[key]) == counts[key]
        print("Seeds and rounds, first extras beyond corners, center arrival rounds",
              key, *witnesses[key][0])
    print("All minimum-seed extras by rounds",
          {t: [extra for extra, _ in examples]
           for (n, t), examples in witnesses.items() if n == fewest})
    return counts


def main():
    histogram = Counter()
    corners = Counter()
    for a, d in windows():
        assert d > 24 and d % 6 == 0
        assert all(prime(a+r*d) for r in ROWS)
        side = {(r, x) for r in ROWS for x in COLUMNS if x and prime(a+r*d+x)}
        edges = side & EDGES
        corners[len(edges & CORNERS)] += 1
        if (a, d) == (FIRST, STEP):
            assert len(side) == 22 and CORNERS <= edges
        trace = waves(edges, edges, False)
        assert trace == replay(a, d, side, side, True)
        assert trace == replay(a, d, side, side, False)
        histogram[sum(t > 0 for t in trace)] += 1
        if not CORNERS <= edges:
            assert not all(trace)
            continue
        print("First, step, side primes, edge rows at -6 and +6, full-set trace",
              a, d, len(side), [sorted(r for r, x in edges if x == sign)
                                for sign in (-6, 6)], trace)
        for reuse_sides in (False, True):
            print("Allow generated side primes", reuse_sides)
            counts = exhaust(a, d, side, reuse_sides)
            assert bool(counts) == all(trace)
            if counts:
                assert counts[len(side), max(trace)] == 1
                assert min(t for n, t in counts) == max(trace)
                print("Successful side subsets", sum(counts.values()))
    assert sum(histogram.values()) == 596
    print("Windows by number of prime corners", sorted(corners.items()))
    print("Windows by centers reached with all side primes", sorted(histogram.items()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
