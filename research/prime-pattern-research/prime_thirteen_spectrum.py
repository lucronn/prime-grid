"""Recover a prime grid from pair spacings with both endpoints erased."""

from collections import Counter
from itertools import combinations

from flint import fmpz

from prime_thirteen_directions import FIRST, STEP, ROWS, COLUMNS, windows


FULL = (1 << 13) - 1
ALL_LAGS = (1 << 25) - 1
BACK = tuple(int(f"{x:013b}"[::-1], 2) for x in range(FULL+1))


def image(first, step):
    return tuple(sum(1 << r for r in ROWS if fmpz(first+step*r+x).is_prime())
                 for x in COLUMNS)


def coordinates(grid):
    return [(r, j) for r in ROWS for j, col in enumerate(grid) if col >> r & 1]


def flip(grid):
    return tuple(BACK[col] for col in reversed(grid))


def gaps(points):
    return Counter(b-a for a, b in combinations(points, 2))


def exact(counts):
    """Enumerate integer sets from positive distances, translating the least point to 0."""
    remaining = counts.copy()
    span = max(remaining)
    assert remaining.pop(span) == 1
    placed = [0, span]
    answers = set()
    nodes = 0

    def place():
        nonlocal nodes
        nodes += 1
        if not remaining:
            ordered = tuple(sorted(placed))
            answers.add(min(ordered, tuple(span-x for x in reversed(ordered))))
            return
        far = max(remaining)
        for x in {far, span-far}:
            used = []
            for y in placed:
                distance = abs(x-y)
                if not remaining[distance]:
                    break
                used.append(distance)
                remaining[distance] -= 1
                if not remaining[distance]:
                    del remaining[distance]
            else:
                placed.append(x)
                place()
                placed.pop()
            remaining.update(used)

    place()
    assert remaining == counts-Counter([span])
    assert all(gaps(answer) == counts for answer in answers)
    return answers, nodes


def multiply(a, b):
    """Carry-free binary polynomial product. Bit i is the coefficient at row i."""
    result = 0
    while b:
        bit = b & -b
        result ^= a << (bit.bit_length()-1)
        b ^= bit
    return result


def divide(product, factor):
    quotient = 0
    while product.bit_length() >= factor.bit_length():
        degree = product.bit_length()-factor.bit_length()
        quotient |= 1 << degree
        product ^= factor << degree
    return quotient, product


def spectrum(grid):
    """At each width, toggle the bit for 12 + left row − right row once per pair."""
    bands = [0]*len(grid)
    for (r, i), (s, j) in combinations(coordinates(grid), 2):
        if i != j:
            bands[abs(i-j)] ^= 1 << (12 + (r-s if i < j else s-r))
    return tuple(bands)


def decompose(outer):
    """Choose one order per edge factor pair. Swapping the factors is a half-turn."""
    assert outer
    for left in range(1, FULL+1):
        right, remainder = divide(outer, left)
        if not remainder and left <= right <= FULL:
            yield left, right


def binary_solver(effects):
    """Eliminate a linear map once and enumerate each requested preimage exactly."""
    basis = {}
    kernel = []
    for index, vector in enumerate(effects):
        source = 1 << index
        while vector:
            pivot = vector.bit_length()-1
            if pivot not in basis:
                basis[pivot] = vector, source
                break
            row, mask = basis[pivot]
            vector ^= row
            source ^= mask
        else:
            kernel.append(source)

    def solve(target):
        source = 0
        while target:
            pivot = target.bit_length()-1
            if pivot not in basis:
                return
            row, mask = basis[pivot]
            target ^= row
            source ^= mask
        yield source
        # A Gray code changes one free variable at each step.
        for i in range(1, 1 << len(kernel)):
            source ^= kernel[(i & -i).bit_length()-1]
            yield source

    return solve


def inner(bands, a, b, trace=None, keep=ALL_LAGS):
    """Peel pairs of columns from the outside inward. Store right columns reversed."""
    length = len(bands)-1
    half = length//2
    assert length == 2*half
    pair = binary_solver([keep & (b << i) for i in ROWS]+[keep & (a << i) for i in ROWS])
    middle = binary_solver([keep & ((b << i) ^ (a << (12-i))) for i in ROWS])

    def extend(left, right):
        k = len(left)
        need = bands[length-k]
        for j in range(1, k):
            need ^= multiply(left[j], right[k-j])
        if k == half:
            for center in middle(need & keep):
                if trace is not None:
                    trace[k] += 1
                yield left+(center,)+tuple(BACK[t] for t in reversed(right))
        else:
            for result in pair(need & keep):
                if trace is not None:
                    trace[k] += 1
                yield from extend(left+(result & FULL,), right+(result >> 13,))

    yield from extend((a,), (b,))


def recover(bands, trace=None):
    for a, b in decompose(bands[-1]):
        if trace is not None:
            trace[0] += 1
        for solution in inner(bands, a, b, trace):
            if a != b or solution <= flip(solution):
                yield solution


def diagonals(bands, cut):
    """Ignore all spacings whose absolute row difference is at most the cut."""
    width = 2*cut+1
    keep = cut_mask(cut)
    for bits in range(1 << width):
        outer = (bands[-1] & keep) | (bits << (12-cut))
        for a, b in decompose(outer):
            for grid in inner(bands, a, b, keep=keep):
                if a != b or grid <= flip(grid):
                    yield grid


def cut_mask(cut):
    """Bits for row displacements strictly outside [−cut,cut]."""
    return ALL_LAGS ^ (((1 << (2*cut+1))-1) << (12-cut))


def five_columns(bands, cut):
    """Divisibility by two and three fixes the allowed columns up to a half-turn.

    Write the permitted masks left to right as A, V, C, U*, F*. A star
    reverses the order of the 13 bits. Widths 12,10,8,6 then have products
    AF, AU, VF, AC* + VU + CF. The two extreme lags force all four corners.
    """
    keep = cut_mask(cut)
    for bits in range(1 << (2*cut+1)):
        outer = (bands[6] & keep) | (bits << (12-cut))
        assert outer & 1 and outer >> 24
        for a in range(4097, 8192, 2):
            f, remainder = divide(outer, a)
            if remainder:
                continue
            support_u = binary_solver([keep & (a << j) for j in ROWS])
            support_v = binary_solver([keep & (f << j) for j in ROWS])
            middle = binary_solver([keep & ((a << (12-j)) ^ (f << j)) for j in ROWS])
            for u in support_u(bands[5] & keep):
                for v in support_v(bands[4] & keep):
                    target = (bands[3] ^ multiply(v, u)) & keep
                    for c in middle(target):
                        yield a, 0, v, c, 0, BACK[u], BACK[f]


def profile(grid, cut):
    """Recount all observed pairs by their actual integer distances."""
    sites = [(r, 2*j-6, FIRST+r*STEP+2*j-6) for r, j in coordinates(grid)]
    pairs = Counter(b-a for (r, i, a), (s, j, b) in combinations(sites, 2)
                    if abs(i-j) >= 6 and s-r > cut)
    observed = spectrum(grid)
    for w in range(3, 7):
        for d in range(-12, 13):
            if abs(d) > cut:
                assert pairs[abs(d*STEP-2*w)] % 2 == (observed[w] >> (12+d)) & 1
    return pairs


def signatures(grids, cut):
    """All returned grids have identical parity at every retained numerical gap."""
    signatures = set()
    for grid in grids:
        pairs = profile(grid, cut)
        signatures.add(frozenset(gap for gap, count in pairs.items() if count % 2))
    assert len(signatures) == 1
    return signatures.pop()


def distinguish(original, solutions, displacement):
    """Find every smallest subset of the next eight spacings singling out the original."""
    flags = [abs(d*STEP - 2*w) for w in range(3, 7) for d in (-displacement, displacement)]
    records = [profile(g, displacement-1) for g in solutions]
    assert original in solutions
    baseline = records[solutions.index(original)]
    wrong = [{d for d in flags if (row[d]-baseline[d]) % 2}
             for row, g in zip(records, solutions, strict=True) if g != original]
    for k in range(1, len(flags)+1):
        choices = [test for test in combinations(flags, k)
                   if all(misses.intersection(test) for misses in wrong)]
        if choices:
            return choices
    return []


def missing_widths(original, records):
    # Explicit binary counterexamples, found by changing the outer pair or
    # a single band and solving inward. These have no residue constraint at 3.
    alternatives = {
        3: (4119, 3698, 0, 0, 5224, 0, 4389),
        4: (4119, 7781, 877, 4558, 1793, 4389, 4389),
        5: (4119, 3698, 3818, 6267, 7274, 2158, 4389),
        6: (2939, 3650, 2076, 3854, 5293, 3480, 1645),
    }
    for lost, grid in alternatives.items():
        assert grid not in (original, flip(original)) and grid[3] != FULL
        other = spectrum(grid)
        assert [j for j in range(3, 7) if records[j] != other[j]] == [lost]


def final_band(records):
    """Once the three outer records are fixed, tabulate every possible width-six record."""
    (a, b), = decompose(records[6])
    pair = binary_solver([b << i for i in ROWS]+[a << i for i in ROWS])
    offsets = []
    for term in pair(records[5]):
        u, v = term & FULL, term >> 13
        for next_term in pair(records[4] ^ multiply(u, v)):
            w, x = next_term & FULL, next_term >> 13
            offsets.append(multiply(u, x) ^ multiply(v, w))
    assert len(set(offsets)) == len(offsets) == 4
    assert offsets[0] ^ offsets[1] ^ offsets[2] ^ offsets[3] == 0
    values = {z ^ multiply(a, BACK[c]) ^ multiply(b, c)
              for c in range(FULL+1) for z in offsets}
    assert len(values) == 2**15 and records[3] in values
    # The 13 center bits and the two offset choices give a 15-dimensional
    # affine space. Any projection of rank below 15 collides at every point.
    starts = [p-12 for p in range(11) if len({v >> p & 32767 for v in values}) == 2**15]
    print("Fifteen consecutive lags beginning at", starts)
    assert starts == [-7, -5, -4]


def wide_checks(original):
    records = spectrum(original)
    assert list(recover(records)) == [flip(original)]
    missing_widths(original, records)
    final_band(records)
    assert list(diagonals(records, 0)) == [flip(original)]
    alternatives = list(diagonals(records, 1))
    assert len(alternatives) == 8 and len(signatures(alternatives, 1)) == 35
    assert all(all(g) and g[3] != FULL for g in alternatives if g != flip(original))
    closest = distinguish(flip(original), alternatives, 1)
    print("Even columns, distinct solutions, minimum added gaps", len(alternatives), closest)
    assert closest == [(30022, 30020)]
    assert list(five_columns(records, 3)) == [original]
    reduced = list(five_columns(records, 4))
    assert len(reduced) == 4 and len(signatures(reduced, 4)) == 29
    assert distinguish(original, reduced, 4) == [(120108,)]
    for g in reduced:
        same = sum((v & w).bit_count() for v, w in zip(g, original, strict=True))
        pairs = profile(g, 3)
        print("Mask, pixels, retained, center, 120108 count", g, len(coordinates(g)),
              same, g[3].bit_count(), pairs[120108])
        assert pairs[120108] == (2 if g == original else 1)
        # Admissibility of the four masks as ordinary integer translates.
        offsets = [r*STEP+2*j for r, j in coordinates(g)]
        assert all(len({z % p for z in offsets}) < p for p in range(2, len(offsets)+1)
                   if fmpz(p).is_prime())
    for cut in (-1, 0, 1, 3, 4):
        pairs = profile(original, cut)
        print("Cut, pairs, distinct, odd", cut, pairs.total(), len(pairs),
              sum(c % 2 for c in pairs.values()))
    sites = [FIRST+r*STEP+2*j-6 for r, j in coordinates(original)]
    print("Decisive pairs", [(a, b) for a, b in combinations(sites, 2) if b-a == 120108])


def compare():
    categories = Counter()
    exact_results = Counter()
    nodes = 0
    for first, step in windows():
        original = image(first, step)
        assert original[6] == FULL and not any(original[1::2])
        points = [r*step+j for r, j in coordinates(original)]
        counts = gaps(points)
        answers, visits = exact(counts)
        nodes += visits
        exact_results[len(answers)] += 1
        assert len(answers) == 1
        if (first, step) == (FIRST, STEP):
            print("Original pairs, unique, odd, recursion nodes", counts.total(),
                  len(counts), sum(v % 2 for v in counts.values()), visits)
        if not original[0] or not original[-1]:
            continue
        compressed = original[::2]
        records = spectrum(compressed)
        multiple = found = False
        for sol in recover(records):
            found = True
            assert spectrum(sol)[3:] == records[3:]
            if sol[3] != FULL:
                categories["missing center possible"] += 1
                break
            if sol not in (compressed, flip(compressed)):
                multiple = True
        else:
            assert found
            categories["center only" if multiple else "unique image"] += 1
    print("Exact solutions per crop, nodes", exact_results, nodes)
    print("Four widest even bands over both-edge crops", categories)
    assert exact_results == {1: 596}
    assert categories == {"unique image": 48, "center only": 46, "missing center possible": 21}


def main():
    grid = image(FIRST, STEP)
    bands = spectrum(grid)
    print("Recorded masks by width", bands)
    trace = Counter()
    answers = list(recover(bands, trace))
    print("Prefixes by depth", sorted(trace.items()))
    for candidate in answers:
        assert spectrum(candidate)[6:] == bands[6:]
        print("Marks and columns", sum(t.bit_count() for t in candidate), candidate)
    assert len(answers) == 4 and all(c[6] == FULL for c in answers)
    assert [c for c in answers if not any(c[1::2])] == [flip(grid)]
    wide_checks(grid[::2])
    compare()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable reconstruction checks")
    main()
