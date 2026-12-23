"""Check aligned and vertically staggered 13-prime lines at step 30,030."""

from collections import Counter
from itertools import combinations, product

from prime_thirteen_parallel import GAP, PRIMES, ROWS, allowed_starts, empty_arc


def admits(columns):
    return all(allowed_starts(columns, GAP, p) for p in PRIMES if p <= 13 * len(columns))


def narrowest():
    pairs = set()
    for span in range(2, GAP, 2):
        if not admits((0, span)):
            continue
        pairs.add(span)
        triples = []
        for x in sorted(pairs):
            if span - x in pairs:
                offsets = (0, x, span)
                blocked = [p for p in PRIMES if not allowed_starts(offsets, GAP, p)]
                if not blocked:
                    triples.append(offsets)
                else:
                    print("Pairwise only", offsets, "blocked by", blocked)
        if triples:
            print("First span, gaps, triples", span, sorted(pairs), triples)
            return
    raise AssertionError("No triple found")


def staggered(size):
    """First method unions exact masks. The second intersects pairwise possibilities."""
    primes = [p for p in PRIMES if 13 < p <= 13 * size]
    masks = {p: [[sum(1 << ((GAP * (s + i) + x) % p) for i in ROWS)
                  for s in ROWS] for x in ROWS] for p in primes}
    lags = {gap: {k for k in range(-12, 13) if admits((0, gap + k * GAP))}
            for gap in range(2, 13, 2)}
    if size == 2:
        print("Allowed lags by horizontal gap", {x: sorted(ys) for x, ys in lags.items()})
    survivors = set()
    checked = set()
    losses = Counter()
    for tail in combinations(range(2, 13, 2), size - 1):
        columns = (0, *tail)
        if any(len({x % p for x in columns}) == p for p in [2, 3, 5, 7, 11, 13]):
            continue
        for shifts in product(ROWS, repeat=size):
            if min(shifts) != 0:
                continue
            for p in primes:
                hit = 0
                for x, s in zip(columns, shifts, strict=True):
                    hit |= masks[p][x][s]
                if hit.bit_count() == p:
                    losses[p] += 1
                    break
            else:
                survivors.add((columns, shifts))
            if all(shifts[j] - shifts[i] in lags[columns[j] - columns[i]]
                   for i, j in combinations(range(size), 2)):
                translated = [x + s * GAP for x, s in zip(columns, shifts, strict=True)]
                if all(empty_arc(translated, GAP % p, p) for p in primes):
                    checked.add((columns, shifts))
    assert survivors == checked
    match = max((13 - max(shifts) for _, shifts in survivors), default=0)
    print("Columns, losses, admissible, most common rows", size, losses, len(survivors), match)
    print("Best", sorted((cols, shifts) for cols, shifts in survivors if 13 - max(shifts) == match))
    return survivors


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    narrowest()
    twins = [(cols, shifts) for cols, shifts in staggered(2) if cols == (0, 2)]
    assert twins == [((0, 2), (0, 1))]
    residues = [a for a in range(17*19)
                if all(a % p in allowed_starts((0, GAP+2), GAP, p) for p in (17, 19))]
    print("Twin start residues modulo 323", residues)
    staggered(3)
    assert not staggered(4)
