"""Independent Pell output check using full integer cofactors and an instruction tariff.

The cap-17 tariff uses the overlapping six-cut ceiling and four-preparation
bound from the separate span census. It charges preparations separately and
allows reuse across destination rows. Caps 18 and 19 test disjoint grouping
under direct rebasing only.
"""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import ceil, gcd, prod

# Nominal quota from gfn_family_four_sign_pell24_reverse_price.py.
SCALAR_JOBS = 1_545_020
M = 1 << 18
INPUTS = (1085276161, 1083703297, 1074266113, 1056440321, 1053818881)
OUTPUTS = (1103626241, 1102053377, 1099431937, 1095761921, 1092616193, 1091043329)
COFACTORS = tuple(prod(OUTPUTS)//q for q in OUTPUTS)
SLOTS = range(6)
MAX_WORD = (1 << 31)-1


def pair_checks():
    """Check the no-repeated-pair conditions used for both preparation bounds."""
    assert all(q % (2*M) == 1 for q in INPUTS+OUTPUTS)
    # The same ratio of two short input coefficients cannot occur at
    # two bridge destinations. Clear the congruence at sum κ <= 2235.
    gaps = [[(q-p)//(2*M) for p in INPUTS] for q in OUTPUTS]
    assert 3*2235*max(map(max, gaps)) < min(OUTPUTS)
    for i, j in combinations(range(5), 2):
        ratios = {Fraction(a*row[i], b*row[j]) for row in gaps
                  for a, b in ((1, 1), (1, 2), (2, 1), (1, 3), (3, 1))}
        assert len(ratios) == 30

    # λ_i / λ_j cancels on comparing the same pair across output rows.
    # Each field ratio lifts because multiplying out both denominators
    # gives a signed difference smaller than the destination modulus.
    assert 2*2*19*24*95 < min(INPUTS)
    for i, j in combinations(SLOTS, 2):
        ratios = {Fraction((OUTPUTS[i]-q)*(OUTPUTS[j]-p),
                           (OUTPUTS[j]-q)*(OUTPUTS[i]-p))
                  for p in INPUTS for h, q in enumerate(OUTPUTS) if h not in (i, j)}
        assert len(ratios) == 20
    print("Distinct bridge ratios 10 x 30, emission ratios 15 x 20")


def disjoint_options(p, pivot, cap):
    """Group actual residue weights up to sign and one small coefficient."""
    # The rebased level has radius >= the pivot prime in the box model.
    # Only a unit pair could include it. No such pair has the same weight.
    radii = [q//2 for q in OUTPUTS]
    assert 4*min(radii) > MAX_WORD
    assert OUTPUTS[pivot]+2*min(radii) > MAX_WORD
    head = COFACTORS[pivot]
    buckets = defaultdict(list)
    for i in SLOTS:
        if i == pivot:
            continue
        weight, remainder = divmod(head-COFACTORS[i], M)
        assert remainder == 0
        for scale in range(1, cap+1):
            field = (weight*scale) % p
            assert field not in (0, head % p, -head % p)
            for coefficient in (1, 2):
                value = field*pow(coefficient, -1, p) % p
                signed = coefficient if value <= p//2 else -coefficient
                buckets[min(value, p-value)].append((i, scale, signed))

    groups = []
    for entries in buckets.values():
        for size in (2, 3):
            for subset in combinations(entries, size):
                scales = {i: scale for i, scale, _ in subset}
                if len(scales) != size or gcd(*(a for _, _, a in subset)) != 1:
                    continue
                if sum(radii[i]*abs(a) for i, _, a in subset) <= MAX_WORD:
                    form = tuple((i, a) for i, _, a in subset)
                    groups.append((scales, (form,)))
    yield from groups
    # Five non-head coordinates permit at most two disjoint groups.
    for (a, first), (b, second) in combinations(groups, 2):
        if a.keys().isdisjoint(b):
            yield a | b, first+second


def census(cap):
    """Join compatible choices for all five rows, including idle rows."""
    options = []
    row_maxima = []
    for p in INPUTS:
        row = [(scales, sum(len(form)-1 for form in forms), (p, pivot, forms))
               for pivot in SLOTS for scales, forms in disjoint_options(p, pivot, cap)]
        row_maxima.append(max((cuts for _, cuts, _ in row), default=0))
        options.append(row)
    common = [0]*6
    budgets = [0]*7
    best = 0
    patterns = []

    def join(index, scales, cuts, selected):
        nonlocal best
        if index == len(options):
            pivots = {pivot for _, pivot, _ in selected}
            changes = sum(x != 1 for x in scales.values())
            budgets[changes] = max(budgets[changes], cuts)
            if len(pivots) == 1:
                pivot, = pivots
                common[pivot] = max(common[pivot], cuts)
            if cuts > best:
                best = cuts
                patterns.clear()
            if cuts == best:
                patterns.append((scales, selected))
            return
        join(index+1, scales, cuts, selected)
        for more, saving, choice in options[index]:
            if all(scales.get(i, v) == v for i, v in more.items()):
                join(index+1, scales | more, cuts+saving, selected+(choice,))

    options.sort(key=len)
    join(0, {}, 0, ())
    for index in range(1, len(budgets)):
        budgets[index] = max(budgets[index], budgets[index-1])
    # A digit unused by any group is free. Expand it only after maximizing.
    # Different patterns at cap 18 can complete to the same full vector.
    schedules = []
    for scales, selected in patterns:
        assert len(selected) == 4 and len({pivot for _, pivot, _ in selected}) >= 2
        choices = [(scales[i],) if i in scales else range(1, cap+1) for i in SLOTS]
        schedules.extend((weights, selected) for weights in product(*choices))
    assert len(set(schedules)) == len(schedules)
    vectors = Counter(weights for weights, _ in schedules)
    if cap == 17:
        assert row_maxima == [2, 1, 1, 1, 0] and common == [4, 2, 2, 3, 3, 2]
        assert budgets == [1, 3, 3, 4, 4, 4, 5]
        assert (best, len(vectors), len(schedules)) == (5, 10, 12)
    elif cap == 18:
        assert row_maxima == [2, 1, 2, 1, 0] and common == [4, 2, 2, 3, 3, 2]
        assert budgets == [1, 3, 3, 4, 4, 5, 5]
        assert (best, len(vectors), len(schedules)) == (5, 60, 74)
    elif cap == 19:
        assert row_maxima == [2, 2, 2, 1, 1] and common == [4, 3, 2, 3, 3, 2]
        assert budgets == [1, 3, 4, 5, 6, 6, 6]
        assert (best, len(vectors), len(schedules)) == (6, 1, 1)
    print("Cap, cuts, vectors, active schedules, including idle pivot",
          cap, best, len(vectors), len(schedules), len(SLOTS)*len(schedules))
    print("Row, common pivot, at most 0..6 nonunit multipliers", row_maxima, common, budgets)
    print("Optimal multiplier vectors and counts", sorted(vectors.items()))
    return schedules


def grouped_bound(p, pivot, groups, scales, factor, level_limit):
    """Reconstruct every coefficient after centering a group's common weight."""
    head = COFACTORS[pivot]
    total = level_limit*abs((factor*head+p//2) % p-p//2)
    tail = {i: factor*scales[i]*((head-COFACTORS[i])//M) for i in SLOTS if i != pivot}
    merged = {i for group in groups for i, _ in group}
    singles = tuple(((i, 1),) for i in tail if i not in merged)
    for group in groups+singles:
        first, coefficient = group[0]
        weight = (tail[first]*pow(coefficient, -1, p)+p//2) % p-p//2
        # Price the prepared input radius. Centering before grouping could
        # lose a multiple of p on a doubled coordinate.
        radius = 0
        for i, a in group:
            assert (tail.pop(i)-a*weight) % p == 0
            radius += abs(a)*(OUTPUTS[i]//2)
        assert radius <= MAX_WORD
        total += radius*abs(weight)
    assert not tail
    return total


def check_schedules(schedules, idle_pivots):
    # The level and digit boxes imply |D| <= V*(1+102/(2M)), even on
    # synthetic corners. Include projection error and midpoint rounding.
    level_limit = max(OUTPUTS)+ceil(Fraction(102*(max(OUTPUTS)//2), M))
    inverse = Fraction(2*1_087_000**8, 833_544_587_590**8)
    h_limit = ceil(3*prod(OUTPUTS)*(1+Fraction(102, 2*M))*inverse+2)
    assert h_limit == 87_671_865
    maximum = defaultdict(Fraction)
    counts = Counter()
    loose = Fraction()
    for scales, selected in schedules:
        assert sum(scales) <= 102
        idle, = set(INPUTS)-{p for p, _, _ in selected}
        extra = tuple((idle, pivot, ()) for pivot in idle_pivots)
        for p, pivot, groups in selected+extra:
            # R for scalar, 1 for Shared up to shift 3, 1/(2 Re F) at 4.
            # Bound every current and delayed tap by its absolute radius.
            modes = (("scalar", 1 << 32, p//2),
                     ("shared", 1, 3*(p//2)+1_855_077_841),
                     ("split", pow(1_331_714, -1, p), 4*(p//2)+1_607_521))
            for label, scale, taps in modes:
                for f in (1, 3):
                    dot = grouped_bound(p, pivot, groups, scales, f*scale, level_limit)
                    raw = dot+taps*h_limit
                    corrected = raw+(p << 31)
                    assert corrected < p << 32 < 2**63
                    maximum[label] = max(maximum[label], Fraction(corrected, p << 32))
                    counts[label] += 1
                    loose = max(loose, Fraction(dot+(taps << 27)+(p << 31), p << 32))
    assert list(counts.values()) == [2*(4+len(idle_pivots))*len(schedules)]*3
    print("Grouped rows, |h| bound, loose maximum", sum(counts.values()), h_limit, float(loose))
    for mode, ratio in maximum.items():
        print(mode, "worst corrected bound / (pR)", float(ratio))
    return loose


def check_direct_winner(schedules):
    """Check the unique cap-19 grouping with either existing pivot on row 4."""
    (weights, selected), = schedules
    assert weights == (19, 16, 9, 2, 1, 1)
    assert sorted(selected, reverse=True) == [
        (INPUTS[0], 0, (((1, -1), (3, -1), (4, -1)),)),
        (INPUTS[1], 1, (((0, -1), (2, 1), (5, 1)),)),
        (INPUTS[2], 0, (((2, -2), (5, -1)),)),
        (INPUTS[4], 1, (((0, 2), (3, -1)),)),
    ]
    print("Active rows (field, zero-based pivot, groups)", sorted(selected, reverse=True))
    assert check_schedules(schedules, (0, 1)) < 1


def price():
    # The first fork for each of five sources in the two shortest rows
    # must be different, by pair_checks. Fan-out surplus is g+r+s-5.
    # One non-singleton emission form touches at most three inputs.
    # It can cover a given pair only once, so five cuts need at least two.
    # Grant all level arithmetic, extra pivots and preparations below five
    # cuts for free. Charge one narrow instruction at half a wide pair.
    jobs = ceil(Fraction(SCALAR_JOBS*1353, 1369))
    inventory = 2452+Fraction(165*(jobs-1_304_943), jobs)
    for cuts, prepared in enumerate((0, 0, 0, 0, 0, 2, 4)):
        frontier = []
        for rows in combinations_with_replacement(range(2, 6), 6):
            terms = sum(rows)
            if terms < 20 or rows[1] < 3:
                continue
            gates = 10-rows[0]-rows[1]
            saved = 16*(30-terms)+15*(7+cuts)-8*gates-Fraction(15*prepared, 2)
            frontier.append((saved, terms, gates))
        saved, terms, gates = max(frontier)
        assert (terms, gates) == (20, 4) and saved <= 293
        print("Cuts, prep, max saved, percent", cuts, prepared, float(saved),
              f"{float(100*saved/inventory):.6f}")
    assert saved == 293 and saved/inventory < Fraction("0.11952")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable exact checks")
    pair_checks()
    assert check_schedules(census(17), SLOTS) > 1
    price()
    census(18)
    check_direct_winner(census(19))
