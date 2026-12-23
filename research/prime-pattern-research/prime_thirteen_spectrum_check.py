"""Recover the 13-row pictures from their spacing multisets.

Fix the least marked integer as the origin. Every distance to it is
r*D+x, 0 <= r <= 12 and |x| <= 12. Differences of two such expressions
have horizontal part of magnitude at most 24. Since D > 36, equality to
any allowed signed distance forces both coordinates to agree. Thus any
integer competitor with that same multiset lifts to a 13 by 13 picture.
The same holds for arbitrary binary competitors already on that grid.

Write F = sum X^column Y^row over the field of two elements. The odd
spacing counts and the parity of the point count at lag zero give
F(X,Y) F(1/X,1/Y). In the Laurent polynomial ring, unique factorization
implies that an irreducible F determines a competing G up to monomials
and simultaneous reversal. These are precisely translation and a half
turn. For unconstrained integer competitors the full spacing multiset
is used for the lift. It supplies the point count via the pair total.
"""
from collections import Counter
from csv import DictReader
from functools import cache
from itertools import combinations
from math import isqrt
from pathlib import Path

from flint import fq_default_ctx, fq_default_poly_ctx, nmod_poly

ORIGINAL = (14_933_623, 30_030)
LIMIT = 536_838_145
RADIUS = 6
SIZE = 2 * RADIUS + 1


def windows():
    with Path(__file__).with_name("prime_thirteen.csv").open() as records:
        for record in DictReader(records):
            first, step, last, length = (
                int(record[key]) for key in ("first", "step", "last", "length")
            )
            assert first + (length - 1) * step == last <= LIMIT
            assert step % 30_030 == 0 and step > 36 and first > 19
            for i in range(length - SIZE + 1):
                yield first + i * step, step


def trial_divisors():
    limit = isqrt(LIMIT + RADIUS)
    eligible = bytearray([1]) * (limit + 1)
    for n in range(2, limit + 1):
        if eligible[n]:
            yield n
            for multiple in range(n * n, limit + 1, n):
                eligible[multiple] = 0


DIVISORS = tuple(trial_divisors())


@cache
def prime(n):
    assert 2 <= n <= LIMIT + RADIUS
    for p in DIVISORS:
        if p * p > n:
            return True
        if n % p == 0:
            return False
    return True


def picture(first, step):
    marks = []
    for r in range(SIZE):
        for x in range(SIZE):
            if prime(first + r * step + x - RADIUS):
                marks.append((r, x))
    assert all((r, RADIUS) in marks for r in range(SIZE))
    left = min(x for r, x in marks)
    return [(r, x - left) for r, x in marks]


def spacings(marks, step):
    numbers = [r * step + x for r, x in marks]
    actual = Counter(b - a for a, b in combinations(numbers, 2))
    delta = Counter((s - r, y - x) for (r, x), (s, y) in combinations(marks, 2))
    assert actual == {r * step + x: n for (r, x), n in delta.items()}
    assert len(marks) * (len(marks) - 1) == 2 * actual.total()
    odd = tuple(sorted(d for d, n in delta.items() if n % 2))
    return actual, (len(marks) % 2, odd)


def rows_of(marks):
    rows = [[] for _ in range(SIZE)]
    for r, x in marks:
        rows[r].append(x)
    return rows


def check_row_gcd(rows):
    """Exclude factors of F(X,Y) depending only on X."""
    common = nmod_poly([], 2)
    for row in rows:
        coeffs = [int(i in row) for i in range(SIZE)]
        common = common.gcd(nmod_poly(coeffs, 2))
        if common.degree() == 0:
            return
    raise AssertionError(f"Common row factor {common}")


def specializations():
    # Try X=1, X=0, then X=t for the default defining polynomial of
    # each extension field in python-flint 0.9.0.
    base = fq_default_ctx(2, 1, "t")
    yield "1", fq_default_poly_ctx(base), base(1)
    yield "0", fq_default_poly_ctx(base), base(0)
    for k in range(2, 14):
        extension = fq_default_ctx(2, k, "t")
        yield f"t{k}", fq_default_poly_ctx(extension), extension.gen()


def factor_degrees(poly):
    degrees = {0}
    unit, factors = poly.factor()
    check = poly**0 * unit
    for factor, count in factors:
        assert factor.is_irreducible()
        check *= factor**count
        for _ in range(count):
            degrees |= {d + factor.degree() for d in degrees}
    assert check == poly
    return degrees


PROBES = tuple(specializations())


def certify(rows):
    """Any proper smaller factor must retain one fixed Y-degree at every
    specialization preserving deg_Y F. Such a degree must be a subset
    sum of the univariate factor degrees, respecting multiplicities.
    """
    check_row_gcd(rows)
    possible = set(range(1, RADIUS + 1))
    for label, ring, value in PROBES:
        powers = [value**j for j in range(SIZE)]
        poly = ring([sum(powers[j] for j in row) for row in rows])
        if poly.degree() != SIZE - 1:
            continue
        possible &= factor_degrees(poly)
        if not possible:
            return label
    raise AssertionError(f"Unresolved factor degrees {possible} in {rows}")


def original_check(marks):
    """A separate small certificate after halving the horizontal units."""
    rows = rows_of(marks)
    for value, expected_degrees in ((1, [1, 1, 10]), (0, [5, 7])):
        poly = nmod_poly([sum(value**x for x in row) for row in rows], 2)
        degrees = [f.degree() for f, power in poly.factor()[1] for _ in range(power)]
        assert sorted(degrees) == expected_degrees
    assert all(x % 2 == 0 for r, x in marks)
    counts = Counter(x // 2 for r, x in marks)
    compressed = nmod_poly([counts[i] for i in range(7)], 2)
    assert compressed == nmod_poly([1, 0, 1, 1, 0, 1, 1], 2)
    # F(X,1) has degree six, no roots and no irreducible quadratic
    # or cubic divisor. Only a factor independent of X remains
    # possible. It would have to divide the center
    # column Phi_13 and one of the nonempty, incomplete columns.
    assert compressed(0) == compressed(1) == 1
    divisors = ([1, 1, 1], [1, 1, 0, 1], [1, 0, 1, 1])
    expected = ([1], [0, 0, 1], [1, 0, 1])
    for coeffs, remainder in zip(divisors, expected):
        assert compressed % nmod_poly(coeffs, 2) == nmod_poly(remainder, 2)
    assert {pow(2, j, 13) for j in range(12)} == set(range(1, 13))
    assert counts[3] == 13 and counts[0] == 5


FULL = (1 << SIZE) - 1
REVERSED = tuple(int(f"{n:013b}"[::-1], 2) for n in range(FULL + 1))
NEAR_ZERO = 7 << 11  # Indices 11, 12, 13 give row differences -1, 0, 1.


def columns_of(marks, stride):
    columns = [0] * (12 // stride + 1)
    for row, x in marks:
        assert x % stride == 0
        columns[x // stride] |= 1 << row
    return tuple(columns)


def product(a, b):
    """Binary polynomial product with bit i denoting coefficient i."""
    result = 0
    while a:
        bit = a & -a
        result ^= b << (bit.bit_length() - 1)
        a ^= bit
    return result


def wide_lags(columns):
    """Largest width first. Bit 12 + r - s compares left r against right s."""
    records = []
    for gap in range(len(columns) - 1, len(columns) // 2 - 1, -1):
        parity = 0
        for j in range(len(columns) - gap):
            parity ^= product(columns[j], REVERSED[columns[j + gap]])
        records.append(parity)
    return tuple(records)


def as_poly(mask):
    return nmod_poly([(mask >> j) & 1 for j in range(mask.bit_length())], 2)


def as_mask(poly):
    return sum(int(c) << j for j, c in enumerate(poly.coeffs()))


def outside_pairs(record):
    """Enumerate all 13-bit factorizations. A half turn swaps the factors."""
    assert record
    whole = as_poly(record)
    parts = [nmod_poly([1], 2)]
    for factor, count in whole.factor()[1]:
        parts = [
            part * factor**e
            for part in parts
            for e in range(count + 1)
            if part.degree() + factor.degree() * e < SIZE
        ]
    for part in parts:
        left = as_mask(part)
        right = as_mask(whole // part)
        if left <= right <= FULL:
            yield left, right


def multiples(factor, bits):
    """All products of factor with each mask below 2**bits, in order."""
    result = [0]
    for shift in range(bits):
        term = factor << shift
        result += [term ^ x for x in result]
    return result


def quotient_remainder(value, divisor):
    quotient = 0
    while value.bit_length() >= divisor.bit_length():
        shift = value.bit_length() - divisor.bit_length()
        value ^= divisor << shift
        quotient |= 1 << shift
    return quotient, value


def edge_solver(left, right):
    """At each inward step solve a*right + b*left = target over F2.

    Write left=H*A and right=H*B with coprime A,B. Bezout gives b
    modulo B. Add (A*q,B*q) to the resulting particular solution.
    Since deg B >= deg A, the 13-bit bound on b bounds q exactly.
    """
    lpoly, rpoly = as_poly(left), as_poly(right)
    common, inverse, _ = lpoly.xgcd(rpoly)
    h = as_mask(common)
    u = as_mask(inverse)
    a_factor = as_mask(lpoly // common)
    b_factor = as_mask(rpoly // common)
    bits = SIZE + 1 - b_factor.bit_length()
    changes = tuple(zip(multiples(a_factor, bits), multiples(b_factor, bits)))

    def choices(target, limit):
        if target.bit_length() > right.bit_length() + SIZE - 1:
            return
        divided, remainder = quotient_remainder(target, h)
        if remainder:
            return
        _, b = quotient_remainder(product(u, divided), b_factor)
        a, remainder = quotient_remainder(target ^ product(b, left), right)
        assert not remainder and a <= FULL and b <= FULL
        for da, db in changes[:limit]:
            yield a ^ da, b ^ db

    return choices


def center_lookup(left, right, omit):
    by_left = multiples(left, SIZE)
    by_right = multiples(right, SIZE)
    answers = {}
    for center in range(FULL + 1):
        parity = by_right[center] ^ by_left[REVERSED[center]]
        answers.setdefault(parity & ~omit, []).append(center)
    return answers


def completions(record, omit):
    assert omit & ~NEAR_ZERO == 0
    sub = omit
    while True:
        yield (record & ~omit) | sub
        if sub == 0:
            return
        sub = (sub - 1) & omit


def reconstructions(records, omit, exhaust):
    """Return canonical pictures, stopping at the first damaged center
    when only the image/center classification is needed.
    """
    last = len(records) - 1
    assert exhaust or not any(omit)
    found = set()

    def inward(left, right):
        nonlocal centers
        depth = len(left)
        residual = records[depth]
        for j in range(1, depth):
            residual ^= product(left[j], right[depth - j])
        if depth == last:
            if centers is None:
                centers = center_lookup(left[0], right[0], omit[depth])
            for middle in centers.get(residual & ~omit[depth], ()):
                direct = left + (middle,) + tuple(REVERSED[x] for x in reversed(right))
                rotated = right + (REVERSED[middle],) + tuple(REVERSED[x] for x in reversed(left))
                yield min(direct, rotated)
            return

        # If record 1 vanishes, changing the last free pair by (A*q,B*q)
        # changes the center residual by q*record[1]/H = 0. Three distinct
        # completions suffice to exhibit two pictures modulo half turns.
        limit = None
        if not exhaust and depth == last - 1 and records[1] == 0:
            limit = 3
        for target in completions(residual, omit[depth]):
            for a, b in solve(target, limit):
                yield from inward(left + (a,), right + (b,))

    for outside in completions(records[0], omit[0]):
        for x, y in outside_pairs(outside):
            solve = edge_solver(x, y)
            centers = None
            for picture in inward((x,), (y,)):
                if picture not in found:
                    actual = wide_lags(picture)
                    assert all((a ^ b) & ~mask == 0 for a, b, mask in zip(actual, records, omit))
                    found.add(picture)
                if not exhaust and picture[last] != FULL:
                    return found
    assert found
    return found


def classify(marks):
    records = wide_lags(columns_of(marks, 2))
    answers = reconstructions(records, (0,) * 4, False)
    if any(columns[3] != FULL for columns in answers):
        return "center can change"
    return "whole image" if len(answers) == 1 else "center only"


def original_wide_check(marks):
    restore_one = NEAR_ZERO & ~(1 << 13)
    for stride, omit in (
        (1, (0,) * 7),
        (2, (0,) * 4),
        (2, (NEAR_ZERO,) * 4),
        (2, (NEAR_ZERO, restore_one, restore_one, NEAR_ZERO)),
    ):
        records = wide_lags(columns_of(marks, stride))
        answers = reconstructions(records, omit, True)
        populations = sorted(
            (sum(x.bit_count() for x in columns), columns[len(columns) // 2].bit_count())
            for columns in answers
        )
        retained = sum(25 - mask.bit_count() for mask in omit)
        print("Stride, retained lags, (points, center points)", stride, retained, populations)


def five_column_check(marks):
    """Hold orientation fixed. Allowed offsets are -6, -2, 0, +4, +6."""
    original = columns_of(marks, 2)
    records = wide_lags(original)
    omit = ((1 << 9) - 1) << 8  # left row minus right row in [-4,4]
    answers = set()
    orders = 0
    for fill in range(1 << 9):
        outside = (records[0] & ~omit) | (fill << 8)
        for a, b in outside_pairs(outside):
            for left, right in {(a, b), (b, a)}:
                orders += 1
                # Width 10 uses only (-6,+4), width 8 only (-2,+6).
                right_inner = [
                    i for i, p in enumerate(multiples(left, SIZE))
                    if (p ^ records[1]) & ~omit == 0
                ]
                left_inner = [
                    i for i, p in enumerate(multiples(right, SIZE))
                    if (p ^ records[2]) & ~omit == 0
                ]
                if not left_inner or not right_inner:
                    continue
                centers = center_lookup(left, right, omit)
                for x in left_inner:
                    for y in right_inner:
                        # Width 6 also includes (-2,+4).
                        residual = (records[3] ^ product(x, y)) & ~omit
                        for middle in centers.get(residual, ()):
                            columns = (left, 0, x, middle, 0, REVERSED[y], REVERSED[right])
                            answers.add(columns)

    assert original in answers
    counts = Counter()
    for columns in answers:
        # Verify each retained bit from individual marked pairs without
        # polynomial multiplication, including the sign of the row lag.
        pixels = [(2 * i, r) for i, col in enumerate(columns)
                  for r in range(SIZE) if (col >> r) & 1]
        actual = Counter(
            (y - x, r - s)
            for (x, r), (y, s) in combinations(pixels, 2)
            if y - x >= 6
        )
        for i, expected in enumerate(records):
            width = 12 - 2 * i
            for delta in range(-12, 13):
                difference = actual[width, delta] ^ (expected >> (12 + delta))
                if abs(delta) >= 5:
                    assert difference % 2 == 0
                if abs(delta) == 4 and difference % 2 == 0:
                    counts[width, delta] += 1
    print("Fixed five columns, edge orders, solutions", orders, len(answers))
    assert len(answers) == 4 and orders == 256
    assert {key for key, n in counts.items() if n == 1} == {(12, 4)}
    print("Points, center points", sorted(
        (sum(x.bit_count() for x in cols), cols[3].bit_count()) for cols in answers
    ))
    print("Solutions after adding one lag", sorted(counts.items()))


def main():
    cases = list(windows())
    assert len(set(cases)) == len(cases) == 596 and ORIGINAL in cases
    proofs = Counter()
    signatures = {}
    repeats = Counter()
    wide = Counter()
    for first, step in cases:
        marks = picture(first, step)
        distances, signature = spacings(marks, step)
        proof = certify(rows_of(marks))
        proofs[proof] += 1
        shape = tuple(marks)
        width = max(x for r, x in marks)
        rotated = tuple((SIZE - 1 - r, width - x) for r, x in reversed(marks))
        canonical = min(shape, rotated)
        previous = signatures.setdefault(signature, canonical)
        assert previous == canonical
        repeats[signature] += 1
        if width == 12:
            wide[classify(marks)] += 1
        if (first, step) == ORIGINAL:
            original_check(marks)
            original_wide_check(marks)
            five_column_check(marks)
            print("Original points, pairs, distinct distances, odd counts, final probe",
                  len(marks), distances.total(), len(distances), len(signature[1]), proof)
    print("Certificates by final probe", proofs)
    print("Windows, distinct parity signatures, trial-divided integers",
          len(cases), len(signatures), prime.cache_info().currsize)
    print("Frequency of each multiplicity", Counter(repeats.values()))
    print("Both edges occupied, four even widths", wide)
    print("Largest repeated shape", max(len(signatures[s]) for s in repeats if repeats[s] > 1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable reconstruction checks")
    main()
