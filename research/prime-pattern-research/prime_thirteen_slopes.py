"""Census of prime triples between symmetric side columns. Use Python 3.12."""

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations, product

from prime_thirteen_directions import FIRST, STEP, ROWS, windows
from prime_thirteen_queens import LIMIT, prime_row

ENDS = (0, 12)


def triples(left, right):
    """Return the midpoint row and signed rise from each same-parity endpoint pair."""
    return {((a+b)//2, (b-a)//2) for a in left for b in right if not (b-a) % 2}


def coverage(edges):
    return len({m for m, _ in edges}), len({k for _, k in edges})


def cover_size(edges):
    """Both projections are complete. Count a maximum matching by augmenting paths."""
    assert coverage(edges) == (13, 13)
    assigned = {}

    def assign(m, visited):
        for k in choices[m]:
            if k in visited:
                continue
            visited.add(k)
            if k not in assigned or assign(assigned[k], visited):
                assigned[k] = m
                return True
        return False

    choices = [[k for i, k in edges if i == m] for m in ROWS]
    for m in ROWS:
        assign(m, set())
    return 26 - len(assigned)


def endpoint_covers(left, right):
    """Try subsets in order of increasing number of marked endpoints."""
    interior = [(a, side) for side, rows in enumerate((left, right))
                for a in rows if a not in ENDS]
    for n in range(4, len(interior)+1):
        found = []
        for selection in combinations(interior, n):
            sides = [set(ENDS), set(ENDS)]
            for r, side in selection:
                sides[side].add(r)
            edges = triples(*sides)
            if coverage(edges) == (13, 13):
                found.append((tuple(sorted(sides[0])), tuple(sorted(sides[1])),
                              len(edges), cover_size(edges)))
        if found:
            return found
    raise AssertionError("Expected complete projections")


@dataclass(frozen=True)
class Board:
    first: int
    step: int
    width: int
    left: tuple
    right: tuple

    def distinct(self):
        return all(x != i*self.step for i in range(1, 13)
                   for x in (self.width, 2*self.width))

    def edges(self):
        return triples(self.left, self.right)

    def key(self):
        return self.width, self.first, self.step

    def record(self):
        masks = [sum(1 << i for i in side) for side in (self.left, self.right)]
        m, k = coverage(self.edges())
        return (self.first, self.step, self.width, *masks, len(self.edges()), m, k)


def scan(a, d, limit):
    # The two end rows need four prime corners for either type of complete
    # coverage. A width not divisible by 2 or 3 spoils at least two of them.
    n = min(a-2, limit)//6
    first = prime_row(a, n)
    last = prime_row(a+12*d, n)
    widths = [j for j in range(1, n+1) if first[n-j] and first[n+j]
              and last[n-j] and last[n+j]]
    if not widths:
        return
    left = [[0] for _ in widths]
    right = [[0] for _ in widths]
    for i in range(1, 12):
        row = prime_row(a+i*d, n)
        for l, r, j in zip(left, right, widths):
            if row[n-j]:
                l.append(i)
            if row[n+j]:
                r.append(i)
    for l, r, j in zip(left, right, widths):
        yield Board(a, d, 6*j, (*l, 12), (*r, 12))


def optimal_selections():
    # After four corner triples, the two signs of each remaining rise
    # must occupy the two extreme available midpoint rows.
    for signs in product((-1, 1), repeat=5):
        result = {(0, 0), (12, 0), (6, -6), (6, 6)}
        for t, sign in enumerate(signs, 1):
            result.update(((t, sign*t), (12-t, -sign*t)))
        assert len(result) == 14 and coverage(result) == (13, 13)
        yield result


OPTIMA = tuple(optimal_selections())


def endpoints(edges):
    return {m-k for m, k in edges}, {m+k for m, k in edges}


def describe(name, candidates):
    report = {}
    for b in sorted(candidates, key=Board.key):
        edges = b.edges()
        m, k = coverage(edges)
        if m == 13:
            report.setdefault("midpoints", []).append(b)
        if k == 13:
            report.setdefault("directions", []).append(b)
        if (m, k) != (13, 13):
            continue
        report.setdefault("joint", []).append(b)
        covers = endpoint_covers(b.left, b.right)
        a, c, _, _ = covers[0]
        if len(a)+len(c) == 8:
            report.setdefault("eight sites", []).append(b)
        size = cover_size(edges)
        optimal = [s for s in OPTIMA if s <= edges]
        assert (size == 14) == bool(optimal)
        if optimal:
            report.setdefault("fourteen triples", []).append(b)
        if any(len(l)+len(r) == 9 for l, r in map(endpoints, optimal)):
            report.setdefault("nine sites with fourteen", []).append(b)
        if any(all(i in side for i in range(0, 13, 2)) for side in (b.left, b.right)):
            report.setdefault("one full alternating side", []).append(b)
    print(name, "four corners", len(candidates))
    for label, matches in report.items():
        first = matches[0]
        print(label, len(matches), len({(b.first, b.step) for b in matches}),
              "first", first.key(), "ties", sum(b.width == first.width for b in matches),
              "triples", len(first.edges()))
    if "joint" in report:
        b = report["joint"][0]
        print("Closest joint", b.left, b.right, cover_size(b.edges()),
              endpoint_covers(b.left, b.right)[0])
    return {label: len(matches) for label, matches in report.items()}


def strip_edges():
    n = LIMIT//6
    flags = [prime_row(FIRST+i*STEP, n) for i in ROWS]
    for j in range(1, n+1):
        left = [i for i in ROWS if flags[i][n-j]]
        right = [i for i in ROWS if flags[i][n+j]]
        yield 6*j, triples(left, right)


def two_widths():
    """Check all distinct width pairs in order of outer width."""
    seen = []
    joint = []
    for h, edges in strip_edges():
        if not edges:
            continue
        mask = sum(1 << m for m in {m for m, k in edges})
        mask |= sum(1 << (19+k) for k in {k for m, k in edges})
        for j, other, bits in seen:
            if mask | bits != (1 << 26)-1:
                continue
            union = edges | other
            size = cover_size(union)
            assert (size == 14) == any(s <= union for s in OPTIMA)
            lengths = {abs(w+k*STEP) for w, parts in ((h, edges), (j, other))
                       for _, k in parts}
            assert len(lengths) == coverage(edges)[1] + coverage(other)[1]
            joint.append((h, j, size, len(lengths)))
        seen.append((h, edges, mask))
    for anchored in (False, True):
        for minimum in (False, True):
            hits = [item for item in joint if (not anchored or item[1] == 6)
                    and (not minimum or item[2] == 14)]
            print("Two widths, keep six, require 14", anchored, minimum, len(hits),
                  [item for item in hits if item[0] == hits[0][0]])
    return joint


def digest(boards):
    records = (" ".join(map(str, b.record()))+"\n" for b in boards)
    return sha256("".join(records).encode()).hexdigest()


def main():
    designs = endpoint_covers(ROWS, ROWS)
    print("Smallest patterns", designs)
    assert len(designs) == 2 and all(row[2:] == (16, 16) for row in designs)
    assert cover_size(triples(ROWS, ROWS)) == 14
    sizes = Counter(len(a)+len(b) for a, b in map(endpoints, OPTIMA))
    assert sizes == {9: 8, 11: 16, 13: 8}
    saved = list(scan(FIRST, STEP, FIRST-2))
    assert saved[0].width == 6 and len(saved[0].edges()) == 17
    assert {k for _, k in saved[0].edges()} == set(range(-6, 7)) - {-4, -3}
    panel = list(windows())
    assert len(panel) == len(set(panel)) == 596
    strip = [b for a, d in panel for b in scan(a, d, LIMIT)]
    narrow = [b for b in saved if b.width <= LIMIT]
    assert narrow == [b for b in strip if (b.first, b.step) == (FIRST, STEP)]
    print("Digests", digest(saved), digest(strip))
    print("Repeated boards", [b.record() for b in saved if not b.distinct()])
    assert not describe("Original strip", narrow)
    original = describe("Original full range", [b for b in saved if b.distinct()])
    others = describe("596 strips", strip)
    assert original["joint"] == 298 and others["joint"] == 81
    two_widths()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertion checks")
    main()
