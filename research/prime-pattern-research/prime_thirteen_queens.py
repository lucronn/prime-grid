"""Prime routes on selected columns. Run with --panel for all 596 center lines."""

from collections import Counter, defaultdict
from hashlib import sha256
from math import isqrt
from sys import argv

from prime_thirteen_directions import FIRST, STEP, windows
from structure import primes_through


N = 13
RANGE = range(-6, 7)
LIMIT = (STEP-1)//2
COUNT = LIMIT//6
DIVISORS = [(p, pow(6, -1, p)) for p in primes_through(isqrt(536_838_145+LIMIT)) if p > 3]
ALL = (1 << N)-1
PANEL_SHA = "8efa2e849b1ebfdc5a45fd794c544bf5a02d676bbbc13a1c4e22cc44c03d3409"


def rank(k):
    return (k+6) % N-6


def paths():
    """Place the central queen first. Rotate both diagonal masks one row at a time."""
    def search(route, columns, up, down):
        if len(route) == N:
            yield tuple(route[i] for i in RANGE)
            return
        up = ((up << 1) & ALL) | (up >> 12)
        down = (down >> 1) | ((down & 1) << 12)
        free = ALL ^ (columns | up | down)
        if len(route) == 1:
            free &= 63 << 1  # Pick the path on the right in row +1.
        while free:
            col = free & -free
            free ^= col
            yield from search(route + (rank(col.bit_length()-1),),
                              columns | col, up | col, down | col)
    result = tuple(search((0,), 1, 1, 1))
    assert len(set(result)) == len(result) == 174
    for route in result:
        assert route[6] == 0 and route[7] > 0
        for slope in (-1, 0, 1):
            assert len({(route[i+6]+slope*i) % N for i in RANGE}) == N
    return result


def rectangles(route):
    """In increasing order of positive column rank, list the two rows it needs."""
    return tuple(tuple(i for i in RANGE if abs(route[i+6]) == j) for j in range(1, 7))


def half_turn(route):
    return all(a == -b for a, b in zip(route, reversed(route)))


def linear(route):
    return all(rank(route[7]*i) == route[i+6] for i in RANGE)


def prime_row(center, count=COUNT):
    """Return flags for center+6k over a symmetric search strip."""
    start = center - count*6
    stop = center + count*6
    assert isqrt(stop) <= isqrt(536_838_145+LIMIT)
    flags = bytearray([1])*(2*count+1)
    # Start at p^2 or later so that a small prime is not crossed off by itself.
    if start < 2:
        below = (1-start)//6+1
        flags[:below] = bytes(below)
    for p, inverse in DIVISORS:
        if p*p > stop:
            break
        index = -start*inverse % p
        if start+6*index < p*p:
            index += (p*p-start-6*index+6*p-1)//(6*p)*p
        if index < len(flags):
            flags[index::p] = bytes((len(flags)-1-index)//p+1)
    assert flags[count]
    return flags


def row_pairs(first, step, limit=LIMIT):
    """Offsets with primes on both sides, indexed by signed row number."""
    count = limit//6
    result = {}
    for i in RANGE:
        if not i:
            continue
        row = prime_row(first + (6+i)*step, count)
        left = int.from_bytes(row[count-1::-1], 'little')
        right = int.from_bytes(row[count+1:], 'little')
        hits = left & right
        offsets = set()
        while hits:
            bit = hits & -hits
            offsets.add(6*((bit.bit_length()-1)//8+1))
            hits ^= bit
        result[i] = offsets
    return result


def ordered(choices):
    """Return a count per final radius using prefix counts of smaller choices."""
    previous = [(0, 1)]
    for pool in choices:
        taken = subtotal = 0
        counts = []
        for width in pool:
            while taken < len(previous) and previous[taken][0] < width:
                subtotal += previous[taken][1]
                taken += 1
            if subtotal:
                counts.append((width, subtotal))
        previous = counts
    return previous


def assignments(choices, prefix=()):
    if len(prefix) == len(choices):
        yield prefix
        return
    for h in choices[len(prefix)]:
        if not prefix or prefix[-1] < h:
            yield from assignments(choices, prefix + (h,))


def sample(groups, sides):
    """Count valid half-turn assignments and pairs in one window."""
    offsets = {i: sorted(sides[-i] & sides[i]) for i in range(1, 7)}
    totals = [0]*6
    least = LIMIT+1
    for groups_in_order, routes in groups.items():
        pools = [offsets[i] for _, i in groups_in_order]
        linear_count = sum(map(linear, routes))
        for slot in (0, 3):
            if slot:
                if groups_in_order[0] != (-6, 6) or 6 not in pools[0]:
                    continue
                pools[0] = [6]
            counts = ordered(pools)
            if not counts:
                continue
            least = min(least, counts[0][0])
            ways = sum(n for _, n in counts)
            totals[slot] += ways
            totals[slot+1] += ways*len(routes)
            totals[slot+2] += ways*linear_count
    return (*totals, least if totals[0] else 0)


def panel(groups):
    rows = [(a, d, *sample(groups, row_pairs(a, d))) for a, d in windows()]
    text = "".join(" ".join(map(str, r))+"\n" for r in rows)
    digest = sha256(text.encode("ascii")).hexdigest()
    print("Windows and digest", len(rows), digest)
    assert len(rows) == 596 and digest == PANEL_SHA
    print("Counts", [sum(c) for c in list(zip(*rows))[2:8]])
    print("Windows", [sum(bool(n) for n in c) for c in list(zip(*rows))[2:8]])
    print("With original corners", [r for r in rows if r[5]])
    print("Minimum radius", min((r for r in rows if r[-1]), key=lambda r: r[-1]))
    print("Original selection rank", 1+sum(r[2] > 747 for r in rows), "ties",
          sum(r[2] == 747 for r in rows))


def census(routes, sides):
    """All assignments on the original line, including nonsymmetric row pairs."""
    pools = {(a, b): sorted(sides[a] & sides[b]) for a in sides for b in sides if a < b}
    results = defaultdict(list)
    geometric = viable = 0
    for route in routes:
        pairs = rectangles(route)
        choices = [pools[pair] for pair in pairs]
        generated = list(assignments(choices))
        assert sorted(Counter(b[-1] for b in generated).items()) == ordered(choices)
        viable += bool(generated)
        if pairs[0] == (-6, 6):
            geometric += 1
            greedy = []
            for options in choices:
                possible = [x for x in options if not greedy or x > greedy[-1]]
                if not possible:
                    print("Failed at", len(greedy)+1, "last available", max(options, default=0))
                    break
                greedy.append(possible[0])
            print("Corner ranks", route, "greedy", greedy, "row pairs", pairs)
        for widths in generated:
            results[widths].append(route)
    print("Geometric corner pairs, realized routes", geometric, viable)
    assert geometric == 5 and viable == 112
    assert Counter(map(len, results.values())) == {1: 19_040, 2: 2_414}
    return results


def describe(results):
    center = FIRST+6*STEP
    allowed = {width for widths in results for width in widths}
    populations = Counter()
    for i in RANGE:
        flags = prime_row(center+i*STEP)
        for h in allowed:
            populations[h] += flags[COUNT+h//6]+flags[COUNT-h//6]
    prime_counts = {w: N+sum(populations[h] for h in w) for w in results}
    print("Pair multiplicities", Counter(map(len, results.values())))
    for label, rule in [
        ("All", lambda w, r: True),
        ("Half-turn", lambda w, r: half_turn(r)),
        ("Using six", lambda w, r: w[0] == 6),
        ("First", lambda w, r: w[0] == 6 and abs(r[0]) == 1),
        ("Last", lambda w, r: w[0] == 6 and abs(r[-1]) == 1),
        ("Corners", lambda w, r: w[0] == 6 and abs(r[-1]) == abs(r[0]) == 1),
    ]:
        selected = [(w, r) for w, routes in results.items() for r in routes if rule(w, r)]
        boards = {w for w, r in selected}
        by_radius = Counter(w[-1] for w in boards)
        minimal = [w for w in boards if w[-1] == min(by_radius)]
        print(label, "boards, pairs, patterns, minimum, boards at minimum", len(boards),
              len(selected), len({r for _, r in selected}), min(by_radius), len(minimal))
        for group in (boards, minimal):
            best = max(prime_counts[w] for w in group)
            print("Peak", best, sorted(w for w in group if prime_counts[w] == best))
        if label == "Last":
            assert all(half_turn(r) and abs(r[0]) == 1 for w, r in selected)
        if len(minimal) <= 5:
            print("Smallest", [(w, results[w], prime_counts[w]) for w in sorted(minimal)])


def moments(results):
    """Compare squared and cubed sums. Use the same center for all three paths."""
    offsets = tuple(i*STEP for i in RANGE)
    def sums(values):
        return tuple(sum(v**k for v in values) for k in (1, 2, 3))
    target = sums(offsets)
    comparisons = defaultdict(list)
    for widths, routes in results.items():
        columns = tuple(-h for h in reversed(widths)) + (0,) + widths
        for route in routes:
            h = tuple(columns[j+6] for j in route)
            a = sums([x+y for x, y in zip(offsets, h)])
            b = sums([x-y for x, y in zip(offsets, h)])
            assert a[0] == b[0] == target[0] == 0
            assert a[1]+b[1]-2*target[1] == 4*sum(z*z for z in widths)
            assert a[1]-b[1] == 4*sum(x*y for x, y in zip(offsets, h))
            for what, left, right in (("between", a, b), ("first", a, target), ("mirror", b, target)):
                comparisons["between" if what == "between" else "reference"].append(
                    (abs(left[1]-right[1]), abs(left[2]-right[2]), widths, route, what))
    for key, rows in comparisons.items():
        print(key, "tests, equal squares, equal through cubes, closest", len(rows),
              sum(x == 0 for x, *_ in rows), sum(x == y == 0 for x, y, *_ in rows), min(rows))
        print("All equal squares", [v for v in rows if v[0] == 0][:10])


def main():
    routes = paths()
    groups = defaultdict(list)
    for route in routes:
        if half_turn(route):
            groups[rectangles(route)].append(route)
    assert len(groups) == 13 and sum(map(len, groups.values())) == 18
    sides = row_pairs(FIRST, STEP)
    print("Original half-turn counts", sample(groups, sides))
    for i in range(1, 7):
        print("Row distance and choices", i, sorted(sides[-i] & sides[i]))
    results = census(routes, sides)
    describe(results)
    moments(results)
    if argv[1:] == ["--panel"]:
        panel(groups)
    elif argv[1:]:
        raise SystemExit("Usage: python prime_thirteen_queens.py [--panel]")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    main()
