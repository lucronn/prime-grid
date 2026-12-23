"""Count images from two diagonal projections, with and without local prime constraints."""

from argparse import ArgumentParser
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb
from pathlib import Path

from prime_thirteen_directions import COLUMNS, FIRST, ROWS, STEP, prime, windows
from structure import primes_through


def bit(r, x):
    return 1 << (13*r + x + 6)


CELLS = tuple((r, x, bit(r, x)) for r in ROWS for x in COLUMNS)
CENTER = sum(bit(r, 0) for r in ROWS)
HORIZ = tuple(sum(bit(r, x) for x in COLUMNS) for r in ROWS)
DIAGONALS = range(-6, 19)
PLUS = (1,0,0,0,2,0,2,2,1,1,3,3,4,3,1,1,2,2,2,0,1,1,1,1,1)
MINUS = (1,0,0,1,1,1,1,1,4,2,4,2,3,2,2,2,2,2,1,1,0,0,1,0,1)
PRIMES = tuple(primes_through(35))
ALL = (1 << 169) - 1


def picture(a, d):
    return sum(b for r, x, b in CELLS if prime(a + r*d + x))


def projections(image):
    return tuple(Counter(r + sign*x for r, x, b in CELLS if image & b)
                 for sign in (1, -1))


def group_counts(left, right, allowed, residue, modulus):
    """Eliminate one diagonal at a time. Count images by their central population."""
    keys = sorted(b for b in right if b % modulus == residue)
    goals = tuple(right[b] for b in keys)
    work = []
    for a in left:
        if a % modulus != residue:
            continue
        choices = []
        for j, b in enumerate(keys):
            r, x = (a+b)//2, (a-b)//2
            if r in ROWS and x in allowed:
                choices.append((j, bit(r, x)))
        if len(choices) < left[a]:
            return Counter(), 0, 0
        work.append((comb(len(choices), left[a]), a, left[a], choices))
    work.sort()
    capacity = [[0]*len(keys) for _ in range(len(work)+1)]
    for i in reversed(range(len(work))):
        capacity[i] = capacity[i+1].copy()
        for j, _ in work[i][3]:
            capacity[i][j] += 1

    @cache
    def visit(i, remaining):
        if any(q > cap for q, cap in zip(remaining, capacity[i])):
            return Counter(), 0, 0
        if i == len(work):
            return Counter({0: 1}), 0, 0
        _, _, n, options = work[i]
        dist = Counter()
        must, can = ALL, 0
        for group in combinations([pair for pair in options if remaining[pair[0]]], n):
            next_counts = list(remaining)
            for j, _ in group:
                next_counts[j] -= 1
            child, common, union = visit(i+1, tuple(next_counts))
            if not child:
                continue
            edge = sum(b for _, b in group)
            must &= common | edge
            can |= union | edge
            shift = int(bool(edge & CENTER))
            for count, ways in child.items():
                dist[count+shift] += ways
        return dist, must if dist else 0, can

    result = visit(0, goals)
    visit.cache_clear()
    return result


def unrestricted(image, even=False):
    left, right = projections(image)
    modulus = 4 if even else 2
    allowed = {x for x in COLUMNS if not even or x % 2 == 0}
    counts = Counter({0: 1})
    common, union = 0, 0
    for residue in range(modulus):
        hist, forced, possible = group_counts(left, right, allowed, residue, modulus)
        print("Part", modulus, residue, sum(hist.values()))
        joined = Counter()
        for k, n in counts.items():
            for j, m in hist.items():
                joined[k+j] += n*m
        counts = joined
        common |= forced
        union |= possible
    report("Even columns" if even else "Unrestricted", counts, common, union)


def images(left, right, columns):
    """Enumerate binary edge subsets with the specified degrees on both sides."""
    keys = sorted(right)
    demand = [right[b] for b in keys]
    edges = []
    for a, goal in left.items():
        candidates = []
        for j, b in enumerate(keys):
            if (a-b) % 2:
                continue
            r, x = (a+b)//2, (a-b)//2
            if r in ROWS and x in columns:
                candidates.append((j, bit(r, x)))
        if len(candidates) < goal:
            return
        edges.append((comb(len(candidates), goal), goal, candidates))
    edges.sort()
    capacity = [[0]*len(keys) for _ in range(len(edges)+1)]
    for i in reversed(range(len(edges))):
        capacity[i] = capacity[i+1].copy()
        for j, _ in edges[i][2]:
            capacity[i][j] += 1
    if any(goal > cap for goal, cap in zip(demand, capacity[0])):
        return

    def complete(i, mask):
        if i == len(edges):
            yield mask
            return
        _, n, choices = edges[i]
        fixed = []
        options = []
        for j, b in choices:
            if demand[j] > capacity[i+1][j]:
                fixed.append((j, b))
            elif demand[j]:
                options.append((j, b))
        if len(fixed) > n or len(fixed) + len(options) < n:
            return
        for extra in combinations(options, n-len(fixed)):
            selected = fixed + list(extra)
            added = 0
            for j, b in selected:
                demand[j] -= 1
                added |= b
            yield from complete(i+1, mask | added)
            for j, _ in selected:
                demand[j] += 1

    yield from complete(0, 0)


def report(label, hist, common, union):
    print(label, sum(hist.values()), "centers", sorted(hist.items()),
          "forced/possible", common.bit_count(), union.bit_count(),
          "forced centers", [r+1 for r in ROWS if bit(r, 0) & common])


def summarize(label, masks):
    common, union = ALL, 0
    for m in masks:
        common &= m
        union |= m
    report(label, Counter((m & CENTER).bit_count() for m in masks), common, union)


def local(image, d, verbose=False):
    """Use all possible translations mod 6, then test for missing residues."""
    left, right = projections(image)
    alternatives = set()
    assert d % 6 == 0 and image.bit_count() <= 35
    for start in range(6):
        allowed = {x for x in COLUMNS if (x + start) % 6 in (1, 5)}
        found = set(images(left, right, allowed))
        if verbose:
            print("mod 6", start, sorted(allowed), len(found))
        alternatives.update(found)
    if verbose:
        summarize("Through 3", alternatives)
    for p in PRIMES[2:]:
        if p > image.bit_count():
            break
        cuts = [0]*p
        for r, x, b in CELLS:
            cuts[(r*d+x) % p] |= b
        alternatives = {m for m in alternatives if any(not (m & cut) for cut in cuts)}
        if verbose:
            summarize(f"Through {p}", alternatives)
    assert image in alternatives
    return alternatives


def row_disagreements(original, other):
    return sum(1 << r for r in ROWS if (original & HORIZ[r]).bit_count()
               != (other & HORIZ[r]).bit_count())


def row_clues(image, competitors):
    """Every competing image must disagree on at least one given row."""
    conflicts = Counter(row_disagreements(image, m) for m in competitors)
    if 0 in conflicts:
        return None, conflicts[0]
    for size in range(14):
        choices = []
        for rows in combinations(ROWS, size):
            mask = sum(1 << r for r in rows)
            if all(mask & d for d in conflicts):
                choices.append(tuple(r+1 for r in rows))
        if choices:
            return size, choices
    raise AssertionError("incomplete search")


def eight_pictures():
    """Return in bit order: A moves the ends, B removes center 11, C removes 4."""
    image = picture(FIRST, STEP)
    moves = (
        ((1, 0), (13, 0), (7, -6), (7, 6)),
        ((3, 4), (11, 0), (5, 6), (9, -2)),
        ((4, 0), (12, 4), (6, -2), (10, 6)),
    )
    patterns = [image]
    for move in moves:
        switch = sum(bit(r-1, x) for r, x in move)
        patterns.extend([m ^ switch for m in patterns])
    left, right = projections(image)
    for diag in (left, right):
        for p in (2, 3):
            assert all(sum(v for k, v in diag.items() if k % p == i) > 1
                       for i in range(p))
    found = set()
    for a in range(6):
        cols = {x for x in COLUMNS if (a+x) % 6 in (1, 5)}
        matches = set(images(left, right, cols))
        assert not matches or a == 1
        found.update(matches)
    assert len(found) == 8 and set(patterns) == found
    for i, m in enumerate(patterns):
        absent = set(range(19)) - {(r*STEP+x) % 19 for r, x, b in CELLS if m & b}
        assert absent == (set() if i & 1 else {9, 16}) | ({5} if i & 2 else set())
    return patterns


def orientations():
    """Decode only the two lists. Reflections permute or reverse them."""
    seen = set()
    for orientation in range(8):
        u, v = PLUS, MINUS
        if orientation & 4:
            v = v[::-1]
        if orientation & 2:
            u, v = v[::-1], u[::-1]
        if orientation & 1:
            u, v = v, u
        seen.add((u, v))
        left = {k: count for k, count in zip(DIAGONALS, u) if count}
        right = {k: count for k, count in zip(DIAGONALS, v) if count}
        found = set()
        for a in range(6):
            allowed = {x for x in COLUMNS if (a+x) % 6 in (1, 5)}
            found.update(images(left, right, allowed))
            if orientation == 4 and a in (1, 5):
                slots = [8+2*x for x in sorted(allowed) if 8+x in ROWS and 8+2*x in left]
                assert right[8] == 4 and len(slots) == 3
                print("Transposed start mod 6", a, "available diagonals", slots)
        if orientation & 4:
            assert not found
        else:
            # Label the eight images only after enumeration. Three center
            # positions identify the switches in the saved orientation.
            def label(m):
                return sum(1 << i for i, r in enumerate((0, 10, 3))
                           if not m & bit(12-r if orientation & 2 else r, 0))

            assert sorted(map(label, found)) == list(range(8))
            yield from sorted(found, key=label)
    assert len(seen) == 8


def export(path):
    contents = []
    for m in orientations():
        contents.append(" ".join(str((m >> (13*r)) & 8191) for r in ROWS))
    assert len(set(contents)) == 32
    path.write_text("\n".join(contents) + "\n")


def original():
    image = picture(FIRST, STEP)
    assert tuple(orientations())[:8] == tuple(eight_pictures())
    print("Counts", [[p[a] for a in DIAGONALS] for p in projections(image)])
    unrestricted(image)
    unrestricted(image, even=True)
    valid = local(image, STEP, True)
    patterns = eight_pictures()
    assert valid == {m for i, m in enumerate(patterns) if i not in (1, 5)}
    small = row_clues(image, set(patterns) - {image})
    print("Through 3: row clues", small[0], "choices", len(small[1]))
    for candidates in (patterns, valid):
        columns = []
        for x in COLUMNS:
            col = sum(bit(r, x) for r in ROWS)
            if x and all((m & col).bit_count() != (image & col).bit_count()
                         for m in candidates if m != image):
                columns.append(x)
        print("Identifying side counts", len(candidates), columns)
    assert all(projections(m) == projections(image) for m in valid)
    print("Masks SHA256", sha256("".join(f"{m}\n" for m in sorted(valid)).encode()).hexdigest())
    print("Line clues", row_clues(image, {m for m in valid if m & CENTER != CENTER}))
    print("Image clues", row_clues(image, valid - {image}))
    for m in sorted(valid, key=lambda m: ((m & CENTER).bit_count(), m))[:5]:
        print("Candidate", m, "missing", [r+1 for r in ROWS if not m & bit(r, 0)])
        for r in ROWS:
            print("".join("X" if m & bit(r, x) else "." for x in COLUMNS))


def census():
    results = []
    for a, d in windows():
        image = picture(a, d)
        valid = local(image, d)
        centers = Counter((m & CENTER).bit_count() for m in valid)
        results.append((a, d, len(valid), min(centers), centers[13]))
    assert len(results) == 596
    lines = "".join(" ".join(map(str, row)) + "\n" for row in results)
    print("Windows SHA256", sha256(lines.encode()).hexdigest())
    print("Images", sum(row[2] for row in results))
    print("Minimum centers", sorted(Counter(row[3] for row in results).items()))
    print("Unique image", sum(row[2] == 1 for row in results))
    print("Most possible images", sorted(results, key=lambda r: -r[2])[:5])
    print("Least centers", sorted(results, key=lambda r: r[3])[:5])


if __name__ == "__main__":
    parser = ArgumentParser()
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--census", action="store_true")
    mode.add_argument("--export", type=Path)
    args = parser.parse_args()
    if args.census:
        census()
    elif args.export:
        export(args.export)
    else:
        original()
