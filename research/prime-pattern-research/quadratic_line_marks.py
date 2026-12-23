"""Fixed imperfect marks on independent odd affine scans. No candidate labels."""

from fractions import Fraction as Q
from functools import reduce
from itertools import combinations, product
from math import isqrt
from operator import xor
from time import process_time

from flint import arb, ctx

from quadratic_line_masks import bisect, budget, features, parity
from quadratic_line_stride import MEANS, sample
from quadratic_line_window import WINDOW

RHO = Q("0.12185903")
STRIKES = Q("0.00000666")
PROOF_DAYS = (365-75-budget(0))/2
WIDTHS = (1, 2, 4, 8)


def occupancy_loss(length, capacity):
    variance = length*RHO*(1-RHO)
    gap = capacity-length*RHO
    assert gap > 0
    return variance/(variance+gap**2)


def geometric(mu, phi, nonempty):
    """Upper bound on propagating a failed search back from the last block."""
    failure = Q(1)
    for level in (3, 3, 2, 1):
        length = WINDOW >> level
        x, y = mu/2**level, phi/2**level
        delta = occupancy_loss(length, length//8)
        penalty = (x+y)/2 if nonempty else x+y
        hit = x*(1-penalty)-delta
        continuation = 1-y-hit
        assert 0 < hit < 1 and continuation > 0
        if nonempty:
            assert 1-x-y/2 > 0
        else:
            assert 2*continuation > (2*x+y-1)**2
        failure = y+continuation*failure
    return 1-failure-STRIKES


def equal_scans(mu, phi, scans, percent=100):
    length = WINDOW*percent//(100*scans)
    capacity = WINDOW//(8*scans)
    delta = occupancy_loss(length, capacity)
    x, y = mu*length/WINDOW, phi*length/WINDOW
    hit = x*(1-(x+y)/2)-delta
    assert 0 < hit < 1
    return 1-(1-hit)**scans-STRIKES


def prices():
    print("Proof days, days for 23 queries, days per query",
          float(PROOF_DAYS), float(budget(WINDOW)), float(budget(WINDOW)/23))
    for recall in (Q(1), Q("0.95")):
        means = [recall*m for m in MEANS]
        for phi in (Q(), Q("0.065"), Q("0.45")):
            results = [min(geometric(m, phi, mode) for m in means) for mode in (False, True)]
            print("Retention, phi, parity and nonempty floors", *map(float, (recall, phi, *results)))
            if recall == 1:
                assert (results[0] > Q(1, 2)) == (phi <= Q("0.065"))
                assert results[1] > Q(1, 2)
        for scans, phi in ((2, Q("0.75")), (4, Q(2)), (8, Q(5))):
            floor = min(equal_scans(m, phi, scans) for m in means)
            assert recall < 1 or floor > Q(1, 2)
            print("Retention, scans, phi, floor", float(recall), scans, float(phi), float(floor))

    for scans in (2, 4, 8):
        length = WINDOW//scans
        depth = (length//8-1).bit_length()
        rank_bits = (length-1).bit_length()
        days = budget(WINDOW)-(scans-1)*PROOF_DAYS
        # Two nonnegative integer sums, or two binary-field coordinates.
        int_bits = (2*rank_bits-3)+(3*rank_bits-3)
        field_bits = 2*(rank_bits+1)
        print("Scans, OR calls, integer / field bits, total days, days per OR / rich response / mask",
              scans, scans*depth, scans*int_bits, scans*field_bits,
              *map(float, (days, days/(scans*depth), days/scans, days/(scans*field_bits))))

    ratio = Q("0.693147180560")
    assert arb(2).log() < arb(ratio.numerator)/ratio.denominator
    for percent in (100, 98):
        length = WINDOW*percent//200
        bounds = [equal_scans(m, m*ratio, 2, percent) for m in MEANS]
        days = budget(2*length)-PROOF_DAYS
        print("Semiprime model %, length, both endpoints, available days",
              percent, length, *map(float, (*bounds, days)))
        assert (min(bounds) > Q(1, 2)) == (percent == 98)


def first_mark(indices, marks):
    """Use nonemptiness of the left half. Empty inputs can give a wrong guess."""
    calls = 0
    while len(indices) > 1:
        left = len(indices)//2
        calls += 1
        if marks.intersection(indices[:left]):
            indices = indices[:left]
        else:
            indices = indices[left:]
    return indices[0], calls


def descents():
    cases = empty = 0
    for length in range(1, 9):
        indices = list(range(length))
        for mask in range(1 << length):
            marks = {i for i in indices if mask >> i & 1}
            guess, queries = first_mark(indices, marks)
            odd_guess, parity_queries = bisect(indices, marks)
            assert max(queries, parity_queries) <= (length-1).bit_length()
            assert not marks or guess == min(marks)
            assert len(marks) % 2 == 0 or odd_guess in marks
            empty += not marks
            cases += 1
    print("Descent domains, empty", cases, empty)


def populations():
    """Exact integer-scaled expectations on the complete three-state cube."""
    checked = 0
    placements = []
    for state in product(range(3), repeat=8):
        true = sum(1 << i for i, bit in enumerate(state) if bit == 1)
        marked = sum(1 << i for i, bit in enumerate(state) if bit)
        placements.append((true, marked))
    for length in WIDTHS:
        tables = []
        for a, d in product(range(8), range(1, 8, 2)):
            bits = [1 << i for i in sample(8, a, d, length)]
            first = [next((b for b in bits if b & flags), 0) for flags in range(256)]
            tables.append((sum(bits), first))
        draws = len(tables)
        for true, marked in placements:
            earliest = singleton = twice_uniform = cross = 0
            for mask, first in tables:
                t = (mask & true).bit_count()
                m = (mask & marked).bit_count()
                earliest += bool(first[marked] & true)
                singleton += t == m == 1
                if m in (1, 2):
                    twice_uniform += 2*t//m
                cross += t*(m-1)
            # x=tx/8 and x+y=mx/8. Ignore all returns on three or more marks.
            tx, mx = length*true.bit_count(), length*marked.bit_count()
            assert 64*cross <= draws*tx*mx
            assert 64*singleton >= draws*tx*(8-mx)
            assert 128*earliest >= draws*tx*(16-mx)
            assert 64*twice_uniform >= draws*tx*(16-mx)
            checked += 1
    print("Population-width checks and scans", checked, checked*draws)

    # True mark 1, false mark just before it in the tested order.
    for strides in ((1,), (1, 3, 5, 7)):
        wins = 0
        for a, d in product(range(8), strides):
            marks = {1, (1-d) % 8}
            guess, _ = first_mark(sample(8, a, d, 4), marks)
            wins += guess == 1
        assert Q(wins, 8*len(strides)) == Q(1, 8) < Q(1, 4)
        print("Negative control strides, wins, scans", len(strides), wins, 8*len(strides))


def times(a, b):
    """Multiply in F_2[t]/(t^4+t+1)."""
    out = 0
    while b:
        if b & 1:
            out ^= a
        a <<= 1
        if a & 16:
            a ^= 0b10011
        b >>= 1
    return out


def cube(a):
    return times(times(a, a), a)


def field_sums(tags):
    return reduce(xor, tags, 0), reduce(xor, map(cube, tags), 0)


def field_decode(total, cubes):
    if not total:
        return ()
    product_xy = next(p for p in range(16) if times(p, total) == cubes ^ cube(total))
    return tuple(z for z in range(1, 16) if times(z, z ^ total) == product_xy)


def integer_decode(total, squares):
    gap = 2*squares-total**2
    if gap < 0 or isqrt(gap)**2 != gap:
        return ()
    d = isqrt(gap)
    if d > total or (total-d) % 2:
        return ()
    return tuple(x for x in ((total-d)//2, (total+d)//2) if x)


def weighted():
    for a in range(1, 16):
        assert len({times(a, b) for b in range(16)}) == 16
    cases = triples = 0
    collisions = [[], []]
    for size in range(4):
        for tags in combinations(range(1, 16), size):
            decoded = (integer_decode(sum(tags), sum(i*i for i in tags)),
                       field_decode(*field_sums(tags)))
            if size <= 2:
                assert decoded == (tags, tags)
                cases += 1
            else:
                triples += 1
                for group, value in zip(collisions, decoded):
                    if value and max(value) < 16 and len(set(value)) == len(value):
                        group.append((tags, value))
    assert all(collisions)
    print("Recovered sparse sets, triples, collisions and examples",
          cases, triples, [(len(group), group[0]) for group in collisions])

    # Extract polynomial coefficients on the affine tag 8+i by finite differences.
    masks = []
    for function in (lambda x: x, cube):
        constant = function(8)
        linear = [function(8 ^ (1 << i)) ^ constant for i in range(3)]
        quadratic = [function(8 ^ (1 << i) ^ (1 << j)) ^ constant ^ linear[i] ^ linear[j]
                     for i, j in combinations(range(3), 2)]
        coefficients = [constant]+linear+quadratic
        for bit in range(4):
            masks.append(sum(((c >> bit) & 1) << j for j, c in enumerate(coefficients)))
    for flags in range(256):
        indices = [i for i in range(8) if flags >> i & 1]
        code = reduce(xor, (features(i, 3) for i in indices), 0)
        got = sum(parity(code & mask) << j for j, mask in enumerate(masks))
        total, cubes = field_sums([8+i for i in indices])
        assert got == total+(cubes << 4)
    # On affine tags the high bit separates odd and even cardinalities.
    # A pair and its six-element complement still have identical answers.
    assert field_sums([8, 9]) == field_sums(list(range(10, 16)))
    print("Quadratic response bits and ambiguous answer", 256*len(masks), field_sums([8, 9]))


if __name__ == "__main__":
    ctx.threads = 1
    ctx.prec = 96
    begin = process_time()
    descents()
    populations()
    weighted()
    prices()
    print("CPU excluding imports", process_time()-begin)
