"""Verify the spacing maxima, the first double match and the triple exclusion.

The variables are six strictly increasing positive horizontal distances.
Each path pair reflects in the center column and must agree through cubes.
The geometric check allows real distances. The double-match minimum is
for boards with 169 distinct cells. The triple exclusion allows repeated
cells and covers every positive integral distance with prime endpoints.
"""

from bisect import bisect_right
from collections import Counter
from functools import cache
from itertools import accumulate, combinations, pairwise, product
from math import gcd, isqrt
from struct import iter_unpack

from prime_thirteen_queens_check import (
    AXIS, HALF, ORIGINAL, STEP, powers, prime, queen_patterns, routes, row_pairs,
)
from prime_thirteen_queens_radius_check import matches as join_triples

FIRST_DOUBLE = (35_640, 84_540, 224_064, 667_080, 704_280, 910_860)


def equations(path):
    # Each rank contributes +h and -h once. The two remaining conditions
    # are sum(i*x_i) = sum(i^2*x_i) = 0, with x_i the signed distance.
    rows = [(path.index(j) - 6, path.index(-j) - 6) for j in HALF]
    return tuple(tuple(a**k - b**k for a, b in rows) for k in (1, 2))


def primitive(entries):
    row = tuple(entries)
    divisor = gcd(*row)
    return tuple(x // divisor for x in row) if divisor > 1 else row


def reduce_rows(equations, columns=range(6)):
    """Clear each pivot column over the rationals, keeping integer rows."""
    rows = list(equations)
    pivots = []
    for j in columns:
        i = len(pivots)
        pivot = next((k for k in range(i, len(rows)) if rows[k][j]), None)
        if pivot is None:
            continue
        rows[i], rows[pivot] = rows[pivot], rows[i]
        sign = 1 if rows[i][j] > 0 else -1
        basis = primitive(sign * x for x in rows[i])
        rows[i] = basis
        for k, row in enumerate(rows):
            if k != i and row[j]:
                rows[k] = primitive(basis[j] * x - row[j] * y for x, y in zip(row, basis))
        pivots.append(j)
    return tuple(rows[:len(pivots)]), pivots


def positive_solution(rows, pivots):
    """Strict Fourier–Motzkin elimination on the free gap variables."""
    free = [i for i in range(6) if i not in pivots]
    # Each free variable and each solved pivot variable must be positive.
    inequalities = {tuple(int(i == j) for i in free) for j in free}
    inequalities.update(tuple(-row[i] for i in free) for row in rows)
    while inequalities:
        if any(not any(row) for row in inequalities):
            return False  # The strict inequality 0 > 0.
        lower = [row for row in inequalities if row[0] > 0]
        upper = [row for row in inequalities if row[0] < 0]
        inequalities = {row[1:] for row in inequalities if row[0] == 0}
        for a in lower:
            for b in upper:
                inequalities.add(primitive(a[0] * y - b[0] * x for x, y in zip(a[1:], b[1:])))
    return True


def cliques(pool, edges):
    """Enumerate every nonempty clique once in the given vertex order."""
    for i, path in enumerate(pool):
        yield (path,)
        later = [p for p in pool[i + 1:] if p in edges[path]]
        for rest in cliques(later, edges):
            yield (path, *rest)


def geometry():
    paths = [p for group in queen_patterns().values() for p in group]
    # h_j = g_1 + ... + g_j converts strict order to strict positivity.
    gaps = {p: tuple(tuple(sum(row[i:]) for i in range(6)) for row in equations(p))
            for p in paths}
    valid = [p for p in paths if positive_solution(*reduce_rows(gaps[p]))]
    edges = {p: set() for p in valid}
    for a, b in combinations(valid, 2):
        if positive_solution(*reduce_rows(gaps[a] + gaps[b])):
            edges[a].add(b)
            edges[b].add(a)

    pairs = []
    triples = []
    rays = Counter()
    counts = Counter()
    for group in cliques(valid, edges):
        size = len(group)
        counts[size] += 1
        if size == 2:
            pairs.append(group)
        if size != 3 and size < 6:
            continue
        rows, pivots = reduce_rows(row for p in group for row in gaps[p])
        if not positive_solution(rows, pivots):
            continue
        if size == 3:
            triples.append(group)
        else:
            # The nullspace is a ray after requiring all six gaps positive.
            assert pivots == list(range(5))
            assert all(row[i] == rows[0][0] for i, row in enumerate(rows))
            distances = tuple(accumulate([-row[-1] for row in rows] + [rows[0][0]]))
            rays[distances] += 1

    assert len(valid) == 52 and counts[2] == 227 and counts[3] == 566
    assert len(triples) == 330 and max(counts) == 10
    assert rays == {(1, 2, 3, 4, 5, 6): 386, (14, 15, 16, 30, 31, 58): 1}
    print("Feasible shapes, pairs, triples", len(valid), counts[2], len(triples))
    for weights, expected in [((1, 2, 3, 4, 5, 6), 10), ((14, 15, 16, 30, 31, 58), 6)]:
        hits = 0
        for path in paths:
            offsets = (0, *weights)
            moves = [offsets[abs(k)] if k > 0 else -offsets[abs(k)] for k in path]
            hits += all(sum(i**d * x for i, x in zip(AXIS, moves)) == 0 for d in (1, 2))
        assert hits == expected
        print("Distances, matching shapes, subsets of size at least six", weights, hits, rays[weights])
    return valid, pairs, triples


def pack(flags):
    """Store byte i, either zero or one, at bit i."""
    return sum(int.from_bytes(flags[j::8], "little") << j for j in range(8))


def row_masks():
    # Odd h makes both endpoints even. If 3 does not divide h, one sign
    # gives a multiple of 3 on both rows using the rank. At most one can
    # equal 3. Thus h = 6k and both endpoints are 1 mod 6.
    assert all(p % 6 == 1 for p in ORIGINAL)
    upper = 2 * max(ORIGINAL)
    flags = bytearray([1]) * (upper // 6 + 1)
    flags[0] = 0
    # Index i denotes 6i + 1. For d coprime to 6, d² is 1 mod 6 and
    # subsequent multiples in this class occur at index stride d.
    for d in range(5, isqrt(upper) + 1, 2):
        if d % 3:
            start = d * d // 6
            flags[start::d] = bytes((len(flags) - 1 - start) // d + 1)
    forward, backward = pack(flags), pack(flags[::-1])
    masks = {}
    for i, p in zip(AXIS, ORIGINAL):
        if i:
            center = p // 6
            masks[i] = (forward >> center) & (backward >> (len(flags) - 1 - center)) & ~1
    return masks


def bits(mask):
    data = mask.to_bytes(8 * ((mask.bit_length() + 63) // 64), "little")
    for block, (word,) in enumerate(iter_unpack("<Q", data)):
        while word:
            lowest = word & -word
            yield 64 * block + lowest.bit_length() - 1
            word -= lowest


def simultaneous(group, pools):
    # Pivot on larger domains first, enumerate the smaller free domains.
    order = sorted(range(6), key=lambda j: len(pools[j]), reverse=True)
    rows, pivots = reduce_rows((row for p in group for row in equations(p)), order)
    free = [j for j in reversed(order) if j not in pivots]
    pending = {j: [] for j in free}
    for pivot, row in zip(pivots, rows):
        terms = [(j, -row[j]) for j in free if row[j]]
        if not terms:
            return
        # Solve each dependent width as soon as its last input is known.
        pending[terms[-1][0]].append((pivot, row[pivot], terms))
    known = set()
    comparisons = {}
    for j in free:
        known.add(j)
        known.update(pivot for pivot, _, _ in pending[j])
        comparisons[j] = tuple(pairwise(sorted(known)))
    widths = [0] * 6

    def visit(depth):
        if depth == len(free):
            yield tuple(6 * k for k in widths)
            return
        j = free[depth]
        for value in pools[j]:
            widths[j] = value
            for pivot, divisor, terms in pending[j]:
                total = sum(c * widths[k] for k, c in terms)
                quotient, remainder = divmod(total, divisor)
                if remainder or quotient not in pools[pivot]:
                    break
                widths[pivot] = quotient
            else:
                if all(widths[a] < widths[b] for a, b in comparisons[j]):
                    yield from visit(depth + 1)

    yield from visit(0)


def independent_blocks(group, pools):
    """The seven pairs with identical row assignments split into two blocks."""
    rows, pivots = reduce_rows(row for path in group for row in equations(path))
    assert len(rows) == 2 and all(bool(a) != bool(b) for a, b in zip(*rows))
    blocks = []
    for row, pivot in sorted(zip(rows, pivots), key=lambda pair: pair[0].count(0), reverse=True):
        free = [j for j in range(6) if j != pivot and row[j]]
        matches = []
        for values in product(*(pools[j] for j in free)):
            total = -sum(row[j] * x for j, x in zip(free, values))
            quotient, remainder = divmod(total, row[pivot])
            if not remainder and quotient in pools[pivot]:
                matches.append(dict(zip(free, values)) | {pivot: quotient})
        if not matches:
            return
        blocks.append(matches)
    for left, right in product(*blocks):
        widths = left | right
        if all(widths[i] < widths[i + 1] for i in range(5)):
            yield tuple(6 * widths[i] for i in range(6))


def search(groups, masks, distinct):
    if distinct:
        # A column shifted by 1–12 row steps overlaps the central column.
        limit = (1 << (FIRST_DOUBLE[-1] // 6 + 1)) - 1
        for i in range(1, 13):
            limit &= ~(1 << (i * STEP // 6))
        masks = {i: bits_for_row & limit for i, bits_for_row in masks.items()}

    @cache
    def choices(required):
        mask = -1
        for i in required:
            mask &= masks[i]
        return frozenset(bits(mask))

    matches = []
    for group in groups:
        pairs = [row_pairs(p) for p in group]
        pools = [choices(frozenset().union(*rows)) for rows in zip(*pairs)]
        if not all(pools):
            continue
        same_rows = len(group) == 2 and pairs[0] == pairs[1]
        solve = independent_blocks if same_rows else simultaneous
        for widths in solve(group, pools):
            if distinct:
                cells = {p + s * w for p in ORIGINAL for s in (-1, 1) for w in (0, *widths)}
                if len(cells) < 169:
                    continue
            matches.append((group, widths))
    return choices.cache_info().currsize, matches


def asymmetric(valid, masks):
    """Join two ordered triples on both integer equations simultaneously."""
    cut = (1 << (177_906 // 6 + 1)) - 1
    choices = {(i, j): [6*k for k in bits(masks[i] & masks[j] & cut)]
               for i, j in combinations(masks, 2)}
    found = []
    for path in valid:
        rows = row_pairs(path)
        if all(i == -j for i, j in rows):
            continue
        for widths in join_triples(path, rows, choices):
            left, right = routes(widths, path)
            assert sum(left) == sum(right) and powers(left) == powers(right)
            assert all(prime(n) for n in left + right)
            assert len({p+s*w for p in ORIGINAL for s in (-1, 1) for w in (0, *widths)}) == 169
            found.append(widths)
    assert sorted(found) == [
        (20_364, 55_986, 80_370, 93_846, 120_246, 125_880),
        (24_336, 62_994, 76_686, 84_540, 102_474, 177_906),
        (82_536, 106_344, 122_604, 143_784, 155_064, 169_644),
    ]
    print("Asymmetric matches by radius", sorted(w[-1] for w in found))


def original_square(masks):
    """Check the two narrow patterns in units of six, solving for b and f."""
    original = (5, -3, 1, -4, 4, -5, 0, 2, 6, -2, -6, -1, 3)
    for path, least in [(original, 4_259_730), (original[::-1], 6_868_926)]:
        pools = [list(bits(masks[i] & masks[j])) for i, j in row_pairs(path)]
        first, second, third, fourth, fifth, sixth = pools
        possible = set(second)
        allowed = set(sixth)
        residues = [[x for x in first if x % 4 == r] for r in range(4)]
        results = []
        # 45a+4b = 55c+11d-65e < 55c-54d and 13c < 4f.
        for c in third:
            if 13*c >= 4*sixth[-1]:
                break
            for i in range(bisect_right(fourth, c), len(fourth)):
                d = fourth[i]
                if 54*d >= 55*c:
                    break
                for j in range(bisect_right(fifth, d), len(fifth)):
                    e = fifth[j]
                    target = 55*c+11*d-65*e
                    if target <= 0:
                        break
                    for a in residues[target % 4]:
                        if 49*a >= target:
                            break
                        b = (target-45*a)//4
                        if b not in possible:
                            continue
                        f, rem = divmod(11*c+d-5*e-9*a-2*b, 2)
                        if not rem and f > e and f in allowed:
                            results.append(tuple(6*h for h in (a, b, c, d, e, f)))
        assert len(results) == 24 and min(w[-1] for w in results) == least
        valid = 0
        for w in results:
            left, right = routes(w, path)
            assert all(prime(n) for n in left + right)
            assert sum(left) == sum(right) and powers(left) == powers(right)
            grid = {p+s*h for p in ORIGINAL for s in (-1, 1) for h in (0, *w)}
            valid += len(grid) == 169
        assert valid == 22
        print("Square ranks, first radius, matches, distinct boards", least, len(results), valid)


def main():
    valid, pairs, triples = geometry()
    masks = row_masks()
    count, matches = search(pairs, masks, distinct=True)
    (group, widths), = matches
    assert widths == FIRST_DOUBLE
    for path in group:
        left, right = routes(widths, path)
        assert all(prime(n) for n in left + right)
        assert sum(left) == sum(right) and powers(left) == powers(right)
    print("Distinct row sets, unique first double match", count, widths)
    print("Shapes", group)
    count, matches = search(triples, masks, distinct=False)
    assert count == 414 and not matches, matches[:1]
    print("Distinct row sets, simultaneous prime triples", count, len(matches))
    asymmetric(valid, masks)
    original_square(masks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
