"""Which single-mark edits preserve all 24 horizontal and vertical counts?"""
from collections import Counter
from itertools import combinations, product

from flint import fmpz

from prime_thirteen_directions import FIRST, STEP, windows
from prime_thirteen_holdout_check import prime

INDICES = range(13)
CELLS = set(product(INDICES, repeat=2))


def by_incidence(occupied):
    """Record multiplicities in base 3. A distance has at most two endpoints."""
    digit = [0] + [3**j for j in range(12)]
    horizontal = Counter()
    vertical = Counter()
    for i, j in occupied:
        for k in INDICES:
            horizontal[i,k] += digit[abs(j-k)]
            vertical[k,j] += digit[abs(i-k)]
    empty = CELLS-occupied
    moves = set()
    for source in occupied:
        i,j = source
        h, v = horizontal[source], vertical[source]
        for target in empty:
            r,c = target
            # At the new site, discount the site that is being vacated.
            if horizontal[target] != h+(digit[abs(j-c)] if i == r else 0):
                continue
            if vertical[target] == v+(digit[abs(i-r)] if j == c else 0):
                moves.add((source,target))
    return moves


def options(lines, old, position):
    """Distance-preserving new coordinates for each possible destination line."""
    rest = lines[old]-{position}
    distances = sorted(abs(x-position) for x in rest)
    for line, sites in enumerate(lines):
        if line == old:
            if not rest:
                yield line, set(INDICES)-{position}
            else:
                axis = min(rest)+max(rest)
                new = axis-position
                if new in INDICES and new not in sites and {axis-x for x in rest} == rest:
                    yield line, {new}
        elif len(sites) == len(rest):
            possible = {j for j in INDICES if j not in sites and
                        sorted(abs(x-j) for x in sites) == distances}
            if possible:
                yield line, possible


def by_reflection(occupied, rows, cols):
    for i,j in occupied:
        horizontal = dict(options(rows,i,j))
        vertical = dict(options(cols,j,i))
        for r, columns in horizontal.items():
            for c in columns:
                if c in vertical and r in vertical[c]:
                    yield (i,j), (r,c)


def signature(occupied, step):
    values = sorted(i*step+j for i,j in occupied)
    gaps = Counter(b-a for a,b in combinations(values,2))
    return tuple((gaps[k],gaps[k*step]) for k in range(1,13))


def main():
    stats = Counter()
    sizes = Counter()
    examples = set()
    for first, step in windows():
        occupied = set()
        for i, j in CELLS:
            n = first+i*step+j-6
            mark = prime(n)
            assert mark == bool(fmpz(n).is_prime())
            if mark:
                occupied.add((i,j))
        rows = [{c for r,c in occupied if r == i} for i in INDICES]
        cols = [{r for r,c in occupied if c == j} for j in INDICES]
        moves = by_incidence(occupied)
        assert set(by_reflection(occupied,rows,cols)) == moves
        stats["windows"] += 1
        stats["any"] += bool(moves)
        stats["moves"] += len(moves)
        original = signature(occupied,step)
        flags = set()
        for source, target in moves:
            i,j = source
            r,c = target
            assert signature((occupied-{source})|{target}, step) == original
            size = len(cols[j])
            if size >= 5:
                flags.add("from_five")
            if j == c:
                # A marked side location has at most one allowed neighbor
                # at each absolute horizontal distance, by residues mod 6.
                assert j != 6 and rows[i]-{j} == rows[r]
                flags.add("within")
                sizes[size] += 1
                examples.add((size, len(occupied), first, step, i+1, j-6, r+1))
                if size >= 5:
                    flags.add("within_five")
            if (first,step) == (FIRST,STEP):
                print("Original", i+1, j-6, "to", r+1, c-6)
        stats.update(flags)
        if (first,step) == (FIRST,STEP):
            print("All individual edits", len(occupied)*(169-len(occupied)), "passing", len(moves))
    print(stats)
    print("Within-column moves by size", sorted(sizes.items()))
    print("Within and across columns", sum(sizes.values()), stats["moves"]-sum(sizes.values()))
    largest = sorted((row for row in examples if row[0] == max(sizes)),reverse=True)
    print("Largest examples", len(largest), largest[:10])
    assert stats["windows"] == 596
    assert {item for item in examples if item[2:4] == (FIRST, STEP)} == {
        (5,35,FIRST,STEP,7,-2,4)}
    print("Densest with at least five", sorted((n,s,a,d,i,c,r)
          for s,n,a,d,i,c,r in examples if s >= 5)[-5:])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertion checks")
    main()
