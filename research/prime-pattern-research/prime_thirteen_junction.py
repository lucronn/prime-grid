"""The two second lines, their exact endpoints, and the overlap after rescaling."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from json import dumps
from math import comb, gcd, prod
from pathlib import Path

from flint import fmpz
from gmpy2 import is_prime

from prime_thirteen_radial import ANCHORS, GAP, HITS, TERMS, picture, verify
from structure import primes_through

(U, INDEX), (V, INDEX2) = HITS
PIVOT = ANCHORS[INDEX]
A, B = U*GAP, V*GAP
ORIGINAL = set(range(-7, 6))
FIRST = {j*U for j in range(14)}
SECOND = {j*V for j in TERMS}
ALL = ORIGINAL | FIRST | SECOND
CROSS = {(x, 0) for x in TERMS} | {(INDEX, y) for y in TERMS}
SIDE = {(x, y) for x in TERMS for y in TERMS} - CROSS


def check_lines():
    assert INDEX == INDEX2 == 7 and PIVOT == 15_143_833
    assert len(ALL) == 38 and gcd(U, V) == 1
    for r in ALL:
        n = PIVOT + r*GAP
        assert fmpz(n).is_prime() and is_prime(n)
    stops = [(-8, 29), (6, 589), (14*U, 589), (13*V, 1201)]
    for r, divisor in stops:
        n = PIVOT + r*GAP
        assert 1 < divisor < n and n % divisor == 0
        print("Break", n, "=", divisor, "x", n//divisor)
    assert PIVOT-A < 0 and PIVOT-B < 0
    assert gcd(PIVOT+6*GAP, PIVOT+14*A) == 19*31
    assert (14*U-6) % 589 == 0
    print("Distinct primes", len(ALL), "A14", PIVOT+13*A,
          "common factor", gcd(PIVOT+6*GAP, PIVOT+14*A))


def allowed(offsets, q):
    """Permitted pivot residues. Positions are measured in units of 30,030."""
    return set(range(q)) - {(-r*GAP) % q for r in offsets}


def residue_rules():
    # Thirteen terms alone already select the eighth prime.
    usable = []
    for multiplier in (U, V):
        step = multiplier*GAP
        left = allowed({j*multiplier for j in TERMS}, 17)
        assert left == {i*step % 17 for i in range(1, 5)}
        rows = {i+1 for i, a in enumerate(ANCHORS) if a % 17 in left}
        assert rows == {i+1 for i, a in enumerate(ANCHORS)
                        if all((a+j*step) % 17 for j in TERMS)}
        print("Step mod 17, start residues, original rows", step % 17, sorted(left), sorted(rows))
        usable.append(rows)
    assert usable == [{1, 4, 8, 11}, {7, 8}]
    assert A % 17 == (3*B) % 17 == PIVOT % 17 == 12
    assert {3*i % 17 for i in range(1, 5)} & {1, 2, 3, 4} == {3}
    impossible = set()
    for ratio in range(1, 17):
        starts = {z for z in range(1, 17)
                  if all((z+j*step) % 17 for j in TERMS for step in (1, ratio))}
        assert starts == {i*ratio % 17 for i in range(1, 5)} & {1, 2, 3, 4}
        if not starts:
            impossible.add(ratio)
    assert impossible == {8, 11, 14, 15, 16}
    # A small marked prime would have to be the first original term.
    for first in primes_through(41):
        assert any(not is_prime(first+j*GAP) for j in TERMS)
    for q, residue in ((17, 12), (19, 16)):
        assert allowed(ALL, q) == {residue}
        assert {a for a in range(q) if all((a+r*GAP) % q for r in ALL)} == {residue}
    assert PIVOT % (17*19) == 301
    for r, q in [(-10, 17), (6, 19), (-U, 17), (14*U, 19), (-V, 19), (14*V, 17)]:
        assert (301+r*GAP) % q == 0
        # Exclude a preceding value equal to q itself.
        assert (q-r*GAP) < 7*GAP+2 or (q-r*GAP) % 323 != 301

    # The simultaneous ceiling of 15, 14, 14 is attainable modulo
    # every finite set of primes. Construct a CRT witness up to 41.
    largest = ALL | {-9, -8, 13*V}
    assert len(largest) == 41
    center, period = 0, 1
    for q in primes_through(len(largest)):
        options = allowed(largest, q)
        assert options
        center += period*((min(options)-center)*pow(period, -1, q) % q)
        period *= q
    assert all(gcd(center+r*GAP, period) == 1 for r in largest)
    print("Local 41-position witness", center, "mod", period)

    # Enumerate the minimum additions to the original thirteen that
    # force both positive breaks at index 6 and 14U modulo 19.
    missing = set(range(19)) - {r % 19 for r in ORIGINAL} - {6}
    assert missing == set(range(7, 12))
    extra = ALL - ORIGINAL
    groups = [[r for r in extra if r % 19 == residue] for residue in sorted(missing)]
    assert [len(group) for group in groups] == [2, 2, 2, 1, 1]
    assert groups[-2:] == [[11*V], [13*U]]
    count = sum({r % 19 for r in subset} == missing for subset in combinations(extra, 5))
    assert count == prod(map(len, groups)) == 8
    for removed in (13*U, 11*V):
        enlarged = (ALL - {removed}) | {6, 14*U}
        assert all(allowed(enlarged, q) for q in primes_through(len(enlarged)))
    print("Five-mark proofs modulo 19", count)


def intersection_law(m, n, common, first, second):
    """Exact overlap law via factorial moments, verified by conditioning."""
    # Each fixed r-subset of the common sites must be marked in both draws.
    moments = [Fraction(comb(common, r)*comb(first, r)*comb(second, r),
                        comb(m, r)*comb(n, r)) for r in range(min(first, second, common)+1)]
    law = [sum((-1)**(r-j)*comb(r, j)*moments[r] for r in range(j, len(moments)))
           for j in range(len(moments))]
    assert sum(law) == 1 and min(law) >= 0
    # Condition on the number of shared eligible sites picked by draw one.
    for j, probability in enumerate(law):
        ways = sum(comb(common, h)*comb(m-common, first-h)*comb(h, j)*comb(n-h, second-j)
                   for h in range(min(common, first)+1))
        assert probability == Fraction(ways, comb(m, first)*comb(n, second))
    return moments[1], law


def overlay():
    left, right = picture(U), picture(V)
    assert (len(left), len(right)) == (48, 47)
    assert CROSS <= left & right and len(CROSS) == 25
    shared = left & right & SIDE
    assert shared == {(8, 1), (8, 10), (12, 1), (12, 8)}
    for x, y in sorted(shared):
        print("Column, row, A, B", x+1, y+1, ANCHORS[x]+y*A, ANCHORS[x]+y*B)
    wheel = prod(primes_through(719))
    def available(step):
        return {(x, y) for x, y in SIDE if gcd(ANCHORS[x]+y*step, wheel) == 1}

    first, second = available(A), available(B)
    assert left-CROSS <= first and right-CROSS <= second
    sizes = len(first), len(second), len(first & second)
    assert sizes == (70, 61, 28)
    mean, law = intersection_law(*sizes, len(left-CROSS), len(right-CROSS))
    print("Expected matches and tail", mean, float(mean), float(sum(law[len(shared):])))


def midpoint_shuffle(values, primes, center, observed):
    """Exact tail for one fixed center, chosen after inspecting the grid."""
    wheel = prod(primes_through(719))
    eligible = {v for v in values if gcd(v, wheel) == 1}
    fixed = {PIVOT + r*GAP for r in ALL} | {center}
    assert fixed <= primes <= eligible and len(fixed) == 39
    free = len(eligible - fixed)
    take = len(primes - fixed)
    assert (free, take) == (1053, 346)
    needed = Counter()
    for low in eligible:
        high = 2*center-low
        if low < center and high in eligible:
            needed[len({low, high} - fixed)] += 1
    assert needed == {1: 16, 2: 230}

    def ways(r):
        # Opposite pairs are disjoint. Choose r of them, i with a fixed end,
        # fill their 2r-i required sites, then complete the draw freely.
        return sum(comb(needed[1], i)*comb(needed[2], r-i)
                   * comb(free-2*r+i, take-2*r+i)
                   for i in range(max(0, 2*r-take), min(r, needed[1])+1))

    # Binomial inversion for P(X >= observed) from the sums of C(X,r).
    count = sum((-1)**(r-observed)*comb(r-1, observed-1)*ways(r)
                for r in range(observed, sum(needed.values())+1))
    mean = Fraction(ways(1), ways(0))
    tail = Fraction(count, ways(0))
    assert mean == Fraction(8_319_743, 276_939)
    assert round(tail*10000) == 1581
    print("Fixed-center shuffle mean, tail", float(mean), float(tail))


def prime_midpoints(values, columns):
    """Enumerate pairs by integer value, independently of grid reflections."""
    coords = {ANCHORS[x]+a*A+b*B: (x, a, b)
              for (a, b), xs in columns.items() for x in xs}
    primes = set(coords)
    center = ANCHORS[6] + 6*A + 6*B
    assert center == 4_854_021_634_600_843 and center in primes
    totals = Counter(p+q for p, q in combinations(primes, 2))
    assert sum(totals.values()) == 73_920 and len(totals) == 14_223
    assert totals[9_262_875_861_546_716] == 22
    assert sorted((totals[2*v], v) for v in values)[-1] == (35, center)
    assert max(totals[2*v] for v in values if v != center) == 31
    assert max(totals[2*p] for p in primes if p != center) == 29
    assert sum(totals[2*p] for p in primes) == 1370
    directions = set()
    for p in primes:
        other = 2*center-p
        if p >= center or other not in primes:
            continue
        offset = tuple(u-6 for u in coords[p])
        assert coords[other] == tuple(6-v for v in offset)
        directions.add(tuple(v//gcd(*offset) for v in offset))
    assert len(directions) == 35 and sum(all(d) for d in directions) == 26
    print("Midpoint, mirror sum, distinct directions", center, 2*center, len(directions))

    # Each non-axis run has a unique first two terms at its chosen step.
    # Check arithmetic in the integers as well as collinearity on the grid.
    runs = []
    for p, q in combinations(sorted(primes), 2):
        step = q-p
        if p-step in primes or p+2*step not in primes:
            continue
        delta = tuple(v-u for u, v in zip(coords[p], coords[q], strict=True))
        if delta.count(0) >= 2:
            continue
        length = 2
        while p+length*step in primes:
            assert coords[p+length*step] == tuple(u+length*d for u, d in zip(coords[p], delta, strict=True))
            length += 1
        runs.append((length, p, step))
    assert Counter(run[0] for run in runs) == {3: 1118, 4: 39, 5: 1}
    assert max(runs) == (5, center-(B-GAP), B-GAP)
    assert (center-2*(B-GAP)) % 529 == (center+4*(B-GAP)) % 97 == 0
    print("Longest diagonal length, start, step", max(runs))
    midpoint_shuffle(values, primes, center, totals[2*center])


def add(p, q):
    return p[0]+q[0], p[1]+q[1], p[2]+q[2]


def subtract(p, q):
    return p[0]-q[0], p[1]-q[1], p[2]-q[2]


def determinant(u, v, w):
    return (u[0]*(v[1]*w[2]-v[2]*w[1]) + u[1]*(v[2]*w[0]-v[0]*w[2])
            + u[2]*(v[0]*w[1]-v[1]*w[0]))


def solid_points(origin, edges, corners, signed_volume):
    """Test every lattice point in the bounding box, including all six faces."""
    u, v, w = edges
    if signed_volume < 0:
        u, v = v, u
    volume = abs(signed_volume)
    bounds = [range(min(axis), max(axis)+1) for axis in zip(*corners, strict=True)]
    included = set()
    half_open = 0
    for point in product(*bounds):
        delta = subtract(point, origin)
        # Cramer's rule gives the three coordinates with denominator volume.
        nums = (determinant(delta, v, w), determinant(u, delta, w), determinant(u, v, delta))
        if min(nums) >= 0 and max(nums) <= volume:
            included.add(point)
            half_open += max(nums) < volume
    # A half-open fundamental cell has one point per coset of the edge lattice.
    assert half_open == volume
    return included


def prime_solids(columns, output):
    """Enumerate skew parallelepipeds with prime center and eight prime corners."""
    primes = {(x, a, b) for (a, b), xs in columns.items() for x in xs}
    solids = []
    seen = set()
    centers = Counter()
    middle = (6, 6, 6)
    diagonal = add(middle, (-1, 0, 1))
    shared = 0
    for center in primes:
        twice = add(center, center)
        opposite = {p: subtract(twice, p) for p in primes
                    if p != center and subtract(twice, p) in primes}
        # Fix the lexicographically first vertex p and order its neighbors
        # q < r < s. The sum of the three edges is twice (center - p).
        for p, far in opposite.items():
            if p > far:
                continue
            options = sorted(x for x, y in opposite.items() if p < x and p < y)
            for q, r in combinations(options, 2):
                s = subtract(add(p, twice), add(q, r))
                if s <= r or s not in opposite or opposite[s] <= p:
                    continue
                edges = tuple(subtract(x, p) for x in (q, r, s))
                signed = determinant(*edges)
                if not signed:
                    continue
                assert signed % 2 == 0
                corners = frozenset((p, q, r, s, far, opposite[q], opposite[r], opposite[s]))
                assert len(corners) == 8 and corners <= primes and corners not in seen
                seen.add(corners)
                points = solid_points(p, edges, corners, signed)
                assert corners <= points and center in points
                solids.append(dict(center=center, edges=edges, volume=abs(signed),
                                   count=len(points), primes=len(points & primes)))
                centers[center] += 1
                shared += center == middle and diagonal in corners

    solids.sort(key=lambda box: (box["volume"], box["center"], box["edges"]))
    assert (len(solids), len(centers), centers[middle], shared) == (179, 35, 63, 13)
    first, last = solids[0], solids[-1]
    assert first["center"] == middle and first["volume"] == 2 < solids[1]["volume"]
    assert first["count"] == 9
    assert [box for box in solids if box["count"] == box["primes"]] == [first]
    assert (last["volume"], last["primes"], last["count"]) == (450, 73, 465)
    print("Prime-corner solids, prime centers, at (6,6,6), sharing diagonal",
          len(solids), len(centers), centers[middle], shared)
    print("Only all-prime solid", first)
    print("Largest solid", last)
    if output:
        output.write_text("// Generated by prime_thirteen_junction.py --boxes. Coordinates are x, A, B.\n"
                          "const primeSolids = [\n  " + ",\n  ".join(map(dumps, solids)) + "\n];\n")


def prime_lattice(viewer, solids_output=None):
    """Use the full lengths of all three runs, with the original as x."""
    levels_a, levels_b = range(14), range(13)
    columns = {}
    values = set()
    for a, b in product(levels_a, levels_b):
        columns[a, b] = set()
        for x, start in enumerate(ANCHORS):
            n = start + a*A + b*B
            values.add(n)
            prime = bool(fmpz(n).is_prime())
            assert prime == is_prime(n)
            if prime:
                columns[a, b].add(x)
    assert len(values) == 2366 and sum(map(len, columns.values())) == 385
    prime_midpoints(values, columns)
    prime_solids(columns, solids_output)

    # A rectangle in the A,B plane gives one box per pair of common columns.
    histogram = Counter()
    boxes = []
    for aa, bb in product(combinations(levels_a, 2), combinations(levels_b, 2)):
        common = set.intersection(*(columns[corner] for corner in product(aa, bb)))
        histogram[len(common)] += 1
        boxes.extend((xx, aa, bb) for xx in combinations(sorted(common), 2))
    assert histogram == {0: 6997, 1: 100, 2: 1}
    assert boxes == [((2, 8), (0, 12), (0, 11))]
    total = comb(len(ANCHORS), 2)*sum(histogram.values())
    print("Boxes checked, common column counts, prime boxes", total, histogram, boxes)
    xx, aa, bb = boxes[0]
    corners = [ANCHORS[x]+a*A+b*B for x, a, b in product(xx, aa, bb)]
    assert {p+q for p, q in zip(corners, reversed(corners), strict=True)} == {9_262_875_861_546_716}
    for a, b in product(aa, bb):
        low, high = (ANCHORS[x]+a*A+b*B for x in xx)
        assert high-low == 180_180
        print("A steps, B steps, prime pair", a, b, low, high)
    if viewer:
        # Each string encodes the original thirteen columns for one (A,B) pair.
        rows = [["".join("1" if x in columns[a, b] else "0" for x in TERMS)
                 for a in levels_a] for b in levels_b]
        viewer.write_text("// Generated by prime_thirteen_junction.py --viewer. Indexed by B, A, column.\n"
                          "const primeRows = [\n  " + ",\n  ".join(map(dumps, rows)) + "\n];\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--viewer", type=Path, help="write the lattice for the junction viewer")
    parser.add_argument("--boxes", type=Path, help="write prime-centered solids for the junction viewer")
    args = parser.parse_args()
    verify(HITS)
    check_lines()
    residue_rules()
    overlay()
    prime_lattice(args.viewer, args.boxes)
