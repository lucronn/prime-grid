"""Check a pair and radius in the saved collection by finding an 11-clique."""

import argparse
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path


VIEWER = Path(__file__).with_name("prime_thirteen_triples.html")
CSV_SHA256 = "4a660099446c4c5c12e39bc45356f490f0b7af4dc334bb51e6b5e9cd165ffae8"
ORIGINALS = tuple(77 * i for i in range(-6, 7))


def collection():
    """Use the same canonical CSV digest as the trial-division census."""
    page = VIEWER.read_text(encoding="utf-8")
    start = '<script id="witnesses" type="text/plain">'
    data = page.split(start, 1)[1].split("</script>", 1)[0]
    rows = sorted(tuple(map(int, line.split())) for line in data.strip().splitlines())
    digest = sha256()
    for row in rows:
        digest.update((",".join(map(str, row)) + "\n").encode("ascii"))
    if digest.hexdigest() != CSV_SHA256:
        raise ValueError("The embedded data differ from the verified 10,638 sets")
    return [frozenset(row) for row in rows]


def clique(vertices):
    """Join disjoint sets by edges and find a clique using all 11 colors."""
    neighbors = [set() for _ in vertices]
    colors = {}
    for i, row in enumerate(vertices):
        third, = row.intersection(ORIGINALS)
        colors.setdefault(third, set()).add(i)
        for j in range(i):
            if row.isdisjoint(vertices[j]):
                neighbors[i].add(j)
                neighbors[j].add(i)

    # The third original is a proper coloring. Each 11-clique must use
    # every color once. Keep the same color order throughout the proof.
    if len(colors) != 11:
        return None, 0
    palette = sorted(colors.values(), key=len)

    calls = 0

    def extend(groups):
        nonlocal calls
        calls += 1
        if len(groups) == 1:
            return [min(groups[0])]
        for v in sorted(groups[0], key=lambda i: len(neighbors[i]), reverse=True):
            # Taking v restricts each remaining color to its neighbors.
            remaining = []
            for group in groups[1:]:
                adjacent = group & neighbors[v]
                if not adjacent:
                    break
                remaining.append(adjacent)
            if len(remaining) != len(groups) - 1:
                continue
            tail = extend(remaining)
            if tail is not None:
                return [v] + tail
        return None

    solution = extend(palette)
    return solution, calls


def check(sets, i, j, radius, *, display=False):
    pair = {ORIGINALS[i - 1], ORIGINALS[j - 1]}
    vertices = [row - pair for row in sets if pair <= row and max(map(abs, row)) <= radius]
    solution, calls = clique(vertices)
    if display:
        print("Pair, radius, vertices, search calls", i, j, radius, len(vertices), calls)
    if solution is None:
        if display:
            print("No 11-clique in the collection at this radius")
        return False

    # Every vertex has exactly one original left. An 11-clique uses all of them.
    rows = [vertices[v] for v in solution]
    if len(set().union(*rows)) != 121:
        raise ValueError("Rows overlap")
    if not display:
        return True
    print("11-clique, offsets in units of 390 with the originals on the diagonal")
    for k, third in enumerate(x for x in ORIGINALS if x not in pair):
        row, = (row for row in rows if third in row)
        values = sorted(row - {third})
        values.insert(k, third)
        print(*values)
    return True


def census(sets):
    pairs = list(combinations(range(1, 14), 2))
    hits = {}
    for radius in (477, 478, 539):
        hits[radius] = [(i, j) for i, j in pairs if check(sets, i, j, radius)]
        print("Radius, feasible pairs", radius, len(hits[radius]), "of", len(pairs), flush=True)
    print("Feasible at 478", hits[478])
    print("Infeasible at 539", sorted(set(pairs) - set(hits[539])))
    if hits[477] or hits[478] != [(4, 11)] or len(hits[539]) != 59:
        raise ValueError("The census disagrees with the primary search")


def verify_boards(path):
    """Recheck the published squares using a segmented sieve and integer sums."""
    first, step = 14_933_623, 30_030
    line = list(range(first, first + 13*step, step))
    last = line[-1]
    composite = bytearray(last - first + 1)
    for d in range(2, isqrt(last)+1):
        start = (-first) % d
        composite[start::d] = bytes([1]) * (1 + (last-first-start)//d)

    data = path.read_text(encoding="utf-8")
    if path.suffix == ".html":
        data = data.split('<script id="boards" type="text/plain">', 1)[1].split("</script>", 1)[0]
    entries = data.strip().splitlines()
    pairs = list(combinations(range(1, 14), 2))
    if len(entries) != len(pairs) or any(composite[p-first] for p in line):
        raise ValueError("Incomplete collection or composite in the reference line")
    distinct = set()
    paths_seen = set()
    by_fourth = {}
    totals = [sum(p**k for p in line) for k in range(1, 5)]
    for pair, entry in zip(pairs, entries):
        i, j, *offsets = map(int, entry.split())
        if (i, j) != pair or len(offsets) != 121:
            raise ValueError(f"Bad row for pair {pair}")
        kept = {line[i-1], line[j-1]}
        cells = [line[6]+30*y for y in offsets]
        if any(p < first or p > last or composite[p-first] for p in cells):
            raise ValueError(f"Out of range or composite for pair {pair}")
        if len(set(cells) | kept) != 123 or cells[::12] != [p for p in line if p not in kept]:
            raise ValueError(f"Repeated or misplaced prime for pair {pair}")
        distinct.update(cells)
        paths = [cells[k:k+11] for k in range(0, 121, 11)]
        paths.extend([cells[10:111:10], cells[::12]])
        fourth = set()
        for path_cells in paths:
            values = set(path_cells) | kept
            sums = [sum(p**k for p in values) for k in range(1, 5)]
            if len(values) != 13 or sums[:3] != totals[:3] or sums[3] in fourth:
                raise ValueError(f"Mismatched sums or fourth-power collision for {pair}")
            fourth.add(sums[3])
            paths_seen.add(frozenset(path_cells))
            if by_fourth.setdefault(sums[3], values) != values:
                raise ValueError("Two different sets have the same fourth total")
    if len(paths_seen) != 1014 or len(by_fourth) != 937:
        raise ValueError("Repeated alternatives across squares")
    eligible = {n for n in range(first, last+1, 210) if not composite[n-first]}
    if distinct != eligible:
        raise ValueError("The boards do not cover the full set of primes on the 210 grid")
    digest = sha256(("\n".join(entries)+"\n").encode("ascii")).hexdigest()
    print("Squares, checked lines, distinct primes", len(pairs), 13*len(pairs), len(distinct))
    print("Unique paths, unique restored sets", len(paths_seen), len(by_fourth))
    print("Sums with both primes restored", *totals)
    print("Boards SHA-256", digest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--census", action="store_true", help="check all pairs at 477, 478 and 539")
    parser.add_argument("--boards", type=Path, help="check both diagonals and every row in a viewer or text file")
    parser.add_argument("i", nargs="?", type=int, help="first row, 1 to 13")
    parser.add_argument("j", nargs="?", type=int, help="second row, 1 to 13")
    parser.add_argument("radius", nargs="?", type=int, help="maximum absolute offset in units of 390")
    args = parser.parse_args()
    if args.boards:
        verify_boards(args.boards)
        return
    if args.census:
        if args.i is not None:
            parser.error("use --census by itself")
        census(collection())
        return
    if args.radius is None:
        parser.error("supply i j radius or --census")
    if not 1 <= args.i <= 13 or not 1 <= args.j <= 13 or args.i == args.j:
        parser.error("choose two different rows from 1 through 13")
    if args.radius < 0:
        parser.error("the radius must be nonnegative")
    check(collection(), args.i, args.j, args.radius, display=True)


if __name__ == "__main__":
    main()
