"""Sharp bounds for half-turn matches by local divisibility of a translated square."""

from collections import Counter
from itertools import combinations
from math import gcd

from prime_thirteen_rotation import AXIS, ORIGINAL, SIZE, STEP, marks
from structure import primes_through

# A signed displacement identifies one pair. Label the vertical pairs first.
PAIRS = [(r, 0) for r in range(1, 7)] + [(r, 6) for r in AXIS]
ALL = (1 << len(PAIRS)) - 1
VERTICAL = (1 << 6) - 1
SAVED = marks(ORIGINAL, STEP)


def distances(step):
    return [abs(r*step + x) for r, x in PAIRS]


def sites(step, required, mask):
    offsets = set(required)
    for i, d in enumerate(distances(step)):
        if mask & (1 << i):
            offsets.update((d, -d))
    return offsets


def maximal(masks):
    """A subset can never improve on its superset at a later prime."""
    kept = []
    for mask in sorted(masks, key=int.bit_count, reverse=True):
        if all(mask & other != mask for other in kept):
            kept.append(mask)
    return kept


def limits(step, required):
    """Intersect permitted pairs for every possible center modulo each prime."""
    current = [ALL]
    deltas = distances(step)
    offsets = sites(step, required, ALL)
    for p in primes_through(len(offsets)):
        if len({v % p for v in offsets}) < p:
            continue
        forbidden = {-v % p for v in required}
        masks = set()
        for center in set(range(p)) - forbidden:
            blocked = sum(1 << i for i, d in enumerate(deltas)
                          if (center - d) % p == 0 or (center + d) % p == 0)
            masks.add(ALL ^ blocked)
        current = maximal({m & old for m in masks for old in current})
    best = max(m.bit_count() for m in current)
    return sorted(m for m in current if m.bit_count() == best)


def check(step, required, best):
    """Try all equally good or larger masks directly and give one CRT witness."""
    mandatory = sum(1 << i for i, d in enumerate(distances(step))
                    if d in required and -d in required)
    optional = [i for i in range(19) if not (mandatory >> i & 1)]
    missing = 19 - best[0].bit_count()
    found = []
    for size in range(missing + 1):
        for removed in combinations(optional, size):
            mask = ALL ^ sum(1 << i for i in removed)
            occupied = sites(step, required, mask)
            if all(len({v % p for v in occupied}) < p for p in primes_through(len(occupied))):
                found.append(mask)
    assert sorted(found) == best
    occupied = sites(step, required, best[0])
    center, period = 0, 1
    for p in primes_through(len(occupied)):
        center = next(center + t*period for t in range(p)
                      if all((center + t*period + v) % p for v in occupied))
        period *= p
    assert all(gcd(center + v, period) == 1 for v in occupied)
    print("Step, required, best, ties, missed pairs, CRT center, period", step, len(required),
          19 - missing, len(found), [cell for i, cell in enumerate(PAIRS) if not best[0] >> i & 1],
          center, period)


def main():
    cases = [({0}, 16, 12), ({r*STEP for r in AXIS}, 15, 6), (SAVED, 15, 1)]
    for required, bound, ties in cases:
        best = limits(STEP, required)
        assert len(best) == ties and best[0].bit_count() == bound
        check(STEP, required, best)
        for p in (17, 19, 23, 29):
            valid = [c for c in range(p) if all((c+v) % p for v in required)]
            excluded = [[PAIRS[i] for i, d in enumerate(distances(STEP)) if (c*c-d*d) % p == 0]
                        for c in valid]
            if len(valid) < 12:
                print("p, center residues, pairs lost", p, dict(zip(valid, excluded, strict=True)))
    for left in range(1, 52):
        actual = marks(left + 6*STEP + 6, STEP)
        if 0 in actual:
            assert sum(1 for k in actual if k > 0 and -k in actual) < 9

    max_multiplier = (SIZE - 13) // (12*STEP)
    hist = Counter()
    winners = []
    for m in range(1, max_multiplier+1):
        step = STEP*m
        best = limits(step, {r*step for r in AXIS})
        assert all(b & VERTICAL == VERTICAL for b in best)
        hist[best[0].bit_count()] += 1
        full = {r*step+x for r in AXIS for x in (-6, 0, 6)}
        possible = all(len({v % p for v in full}) < p for p in primes_through(39))
        assert possible == (best == [ALL])
        if possible:
            winners.append(m)
    print("Full-line ceiling distribution", sorted(hist.items()))
    print("Multipliers allowing all 19", winners)
    assert hist == {14: 2, 15: 191, 16: 679, 17: 510, 18: 101, 19: 6}
    assert winners == [430, 437, 957, 1076, 1127, 1134]
    step = STEP*winners[0]
    check(step, {r*step for r in AXIS}, [ALL])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    main()
