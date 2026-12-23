"""Local limits of 596 centered prime squares and all admissible side quartets."""

from collections import Counter
from itertools import combinations, product
from math import comb, isqrt

from prime_thirteen_directions import L_SHAPE, ROWS, STEP, windows
from prime_thirteen_holdout_check import prime
from structure import primes_through

COLUMNS = (-6, -4, -2, 2, 4, 6)
PERIOD = 17 * 19
FIRST, SPACING = 173_191_091, 22_912_890
LOCK = ((1, 2), (2, 2), (3, -4), (3, 2), (4, -4), (9, 6), (12, 2))
OPPOSITE = ((3, -6), (5, -6), (7, 6), (9, 6))
FOUR = ((2, -4), (3, -4), (4, -4), (5, -4))


def local_blocks(sides, step, extra):
    """Return the full list of prime obstructions for each extension."""
    divisors = primes_through(13 + extra + len(sides))
    neighbors = [r * step + x for r, x in sides]
    result = []
    for before in range(extra + 1):
        values = neighbors + [r * step for r in range(-before, 13 + extra - before)]
        result.append([p for p in divisors if len({v % p for v in values}) == p])
    return result


def shortest(sides, step, extra):
    for k in range(1, len(sides) + 1):
        hits = [subset for subset in combinations(sides, k)
                if all(local_blocks(subset, step, extra))]
        if hits:
            return hits
    raise ValueError("This square admits an extension")


def check_ends(sides):
    witnesses = shortest(sides, SPACING, 1)
    fixed = {(2, 2), (3, -4), (4, -4), (9, 6), (12, 2)}
    assert set(witnesses) == {
        tuple(sorted(fixed | {u, v}))
        for u in ((1, 2), (5, -4)) for v in ((3, 2), (7, -4))
    }
    assert LOCK in witnesses and local_blocks(LOCK, SPACING, 1) == [[17], [19]]
    for p, expected in ((17, (3, 4, 16, 5, 0, 15, 14)), (19, (15, 16, 13, 17, 14, 13, 7))):
        projections = tuple((r + x * pow(SPACING, -1, p)) % p for r, x in LOCK)
        assert projections == expected
        possible = [a for a in range(p) if all((a + t * SPACING) % p for t in (*ROWS, *projections))]
        assert possible == [FIRST % p]
        print("Prime, projected rows, possible first residue", p, projections, possible)
    assert (17 + 4 * SPACING - 4) % 19 == (19 + 9 * SPACING + 6) % 17 == 0
    assert (19 + 13 * SPACING + 2) % 17 == 0
    assert FIRST - SPACING == 19 * 7_909_379
    assert FIRST + 13 * SPACING == 17 * 27_709_333
    assert all(prime(FIRST + r * SPACING + x) for r, x in LOCK)
    print("First, step, side primes", FIRST, SPACING, [FIRST + r * SPACING + x for r, x in LOCK])


def hit_masks(cell):
    """Which multipliers put a cell in each missing center row mod 17 or 19?"""
    r, x = cell
    for p in (17, 19):
        for t in range(13, p):
            residue = x * pow((t - r) * STEP, -1, p) % p
            yield sum(1 << m for m in range(residue, PERIOD, p))


HITS = {cell: tuple(hit_masks(cell)) for cell in product(ROWS, COLUMNS)}


def blocked(group):
    """Bit m requires a feasible 13 and no feasible 16 for multiplier m."""
    # Missing rows 13 through 16 at 17 and 13 through 18 at 19.
    marks = (HITS[cell] for cell in group)
    hits = (a | b | c | d for a, b, c, d in zip(*marks))
    a13, a14, a15, a16, b13, b14, b15, b16, b17, b18 = hits
    impossible_13 = a13 & a14 & a15 & a16
    return (~impossible_13
            & (a13 | (b13 & b14 & b15))
            & (a14 | (b14 & b15 & b16))
            & (a15 | (b15 & b16 & b17))
            & (a16 | (b16 & b17 & b18)))


def triple(group):
    return any((r + 1, x) in group and (r + 2, x) in group for r, x in group)


def classes(group):
    mask = blocked(group)
    return [m for m in range(PERIOD) if mask >> m & 1]


def check_examples():
    for group, expected in ((L_SHAPE, [1, 50, 130]),
                            (OPPOSITE, [163, 201, 265, 303]),
                            (FOUR, [33, 134, 147, 250, 267, 317])):
        # Independent direct reduction with the complete set of small divisors.
        direct = [m for m in range(PERIOD)
                  if not any(local_blocks(group, m * STEP, 0))
                  and all(local_blocks(group, m * STEP, 3))]
        assert classes(group) == direct == expected
        print("Quartet, blocked multipliers", sorted(group), direct)
    assert all(len(classes(((r, -6), (r + 2, -6), (10 - r, 6), (12 - r, 6)))) == 4
               for r in range(11))
    assert all(len(classes(tuple((r + i, x) for i in range(4)))) == 6
               for x in COLUMNS for r in range(10))


def geometry():
    # Modulo three permits only one of the two nonzero column residues.
    # Reflect the first option to get the second. Edge-only sets appear in both.
    options = tuple(product(ROWS, (-6, -2, 4, 6)))
    histogram = Counter()
    for group in combinations(options, 4):
        weight = 1 if all(abs(x) == 6 for r, x in group) else 2
        histogram[blocked(group).bit_count(), triple(group)] += weight
    assert histogram.total() == 2 * comb(52, 4) - comb(26, 4) == 526_500
    assert max(n for n, _ in histogram) == 6
    assert max(n for n, run in histogram if not run) == 4
    assert histogram[4, False] == 169 and histogram[6, True] == 76
    print("Geometry by score and consecutive vertical triple", sorted(histogram.items()))


def census():
    # Trial division checks every prime mark used in the extension proof.
    divisors = primes_through(isqrt(536_838_145 + 6))
    end_blocks, caps, occurrences, observed, at_spacing = (Counter() for _ in range(5))
    symmetric = []
    for first, step in windows():
        sides = []
        for row, x in product(ROWS, (0, *COLUMNS)):
            n = first + row * step + x
            if prime(n):
                for p in divisors:
                    if p * p > n:
                        break
                    assert n % p
                if x:
                    sides.append((row, x))
            else:
                assert x
        ends = local_blocks(sides, step, 1)
        end_blocks[tuple(map(bool, ends))] += 1
        if all(ends):
            assert (first, step) == (FIRST, SPACING)
            check_ends(sides)
        cap = next((12 + k for k in (1, 2, 3) if all(local_blocks(sides, step, k))), 16)
        caps[cap] += 1
        if cap < 16:
            witnesses = shortest(sides, step, 3)
            print("No 16: start, step, shortest size, count", first, step, len(witnesses[0]), len(witnesses))

        present = set()
        for group in combinations(sides, 4):
            mask = blocked(group)
            key = mask.bit_count(), triple(group)
            occurrences[key] += 1
            present.add(key)
            if mask >> (step // STEP % PERIOD) & 1:
                at_spacing[key] += 1
                assert all(local_blocks(group, step, 3))
                if key[0] == 6:
                    assert (first, step, group) == (77_847_713, 13_723_710, FOUR)
            if group == OPPOSITE:
                symmetric.append((first, step))
        observed.update(present)

    assert end_blocks == {(False, False): 575, (True, False): 11, (False, True): 9, (True, True): 1}
    assert caps == {13: 1, 15: 6, 16: 589}
    assert occurrences.total() == 105_408 and occurrences[4, False] == 62
    assert observed[4, False] == 45 and observed[6, True] == 54
    assert at_spacing == {(3, True): 2, (4, True): 1, (1, False): 1, (6, True): 1}
    assert symmetric == [(2_280_917, 870_870), (17_746_277, 6_726_720)]
    print("Blocked ends (after, before)", sorted(end_blocks.items()))
    print("Maximum locally possible length through 16", sorted(caps.items()))
    print("Quartets by score and consecutive vertical triple", sorted(occurrences.items()))
    print("Windows containing each type", sorted(observed.items()))
    print("Blocked at observed step", sorted(at_spacing.items()))
    print("Repeated opposite-edge example", symmetric)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    check_examples()
    geometry()
    census()
