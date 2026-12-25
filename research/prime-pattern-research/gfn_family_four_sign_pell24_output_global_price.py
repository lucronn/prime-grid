"""Price binary preparation and the weighted level together for every seven-cut grouping."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import ceil, gcd, lcm
from sys import stdin

from gfn_family_four_sign_pell24_output_global_edges import (
    INDICES, INPUTS, M, SLOTS, T_LIMIT, best_rows, groupings,
)


def minimum_atoms(target, groups):
    """Fewest group and unit vectors spanning the target over the rationals.

    In a minimal representation the selected groups are independent
    after dropping the positions covered by unit vectors. Otherwise
    one could remove a group. Pivot on all possible such coordinates,
    eliminating one group at a time. Uncovered entries cost one each.
    """
    best = 6

    def visit(residual, candidates, count):
        nonlocal best
        best = min(best, count+sum(x != 0 for x in residual))
        if count+1 >= best:
            return
        for i, atom in enumerate(candidates):
            for j, a in enumerate(atom):
                if not a:
                    continue

                def remove(v):
                    return tuple(a*x-v[j]*y for x, y in zip(v, atom, strict=True))

                rest = [remove(v) for v in candidates[i+1:]]
                visit(remove(residual), rest, count+1)

    visit(target, groups, 0)
    return best


def independent_bases(target, groups):
    """Check all five-element subsets a second way by elimination modulo a prime.

    Independent sets can be extended by units to size five. Product
    bounds on the five row norms keep all their minors below the
    modulus. An independent subset must stay independent on adjoining
    the target or a shorter level expression was missed.
    """
    prime = 1_000_003
    units = [tuple(int(i == j) for i in SLOTS) for j in SLOTS]
    count = 0
    for subset in combinations(groups+units, 5):
        rows = [list(row) for row in subset]+[list(target)]
        for i, pivot in enumerate(rows[:5]):
            col = next((j for j, v in enumerate(pivot) if v % prime), None)
            if col is None:
                break
            inverse = pow(pivot[col], -1, prime)
            for row in rows[i+1:]:
                factor = row[col]*inverse % prime
                if factor:
                    for j in SLOTS:
                        row[j] = (row[j]-factor*pivot[j]) % prime
        else:
            assert any(rows[-1])
            count += 1
    return count


def analyze(scales, expected, audited=None):
    # A rank test over the rationals is necessary even for a congruence
    # mod 2^19. Every augmented minor for a proper subspace is smaller.
    assert sum(scales) <= T_LIMIT and T_LIMIT**2*5**5 < 2**38
    score, rows = best_rows(scales)
    assert score == expected
    for schedule in product(*rows.values()):
        groups = []
        for pivot, forms in schedule:
            for group in forms:
                terms = dict(group)
                v = tuple(terms.get(i, 0) for i in range(6))
                assert sum(x*x for x in v) <= 5
                assert v not in groups and tuple(-x for x in v) not in groups
                groups.append(v)
        pivots = len({h for h, _ in schedule})
        atoms = minimum_atoms(scales, groups)
        if audited is not None:
            key = scales, tuple(groups)
            if key not in audited:
                audited[key] = independent_bases(scales, groups)
        yield len(groups), pivots, atoms


def triple_options():
    """The common scale of three equal magnitudes is arbitrary."""
    for p in INPUTS:
        for h, pivot in enumerate(INDICES):
            for slots in combinations([i for i in SLOTS if i != h], 3):
                weights = {i: Fraction(INDICES[i]-p//(2*M), abs(INDICES[i]-pivot)) for i in slots}
                denominator = lcm(*(x.denominator for x in weights.values()))
                values = {i: int(x*denominator) for i, x in weights.items()}
                common = gcd(*values.values())
                if sum(values.values())//common+3 <= T_LIMIT:
                    yield p, h, {i: v//common for i, v in values.items()}


def triple_bound():
    # A single same-size pair cannot serve two distinct rows. Thus
    # two triples intersect at most once. For three triples on six
    # positions every pair meets once and their union is all six.
    for i, j in combinations(SLOTS, 2):
        ratios = {abs(Fraction((INDICES[i]-pivot)*(INDICES[j]-p//(2*M)),
                               (INDICES[j]-pivot)*(INDICES[i]-p//(2*M))))
                  for p in INPUTS for h, pivot in enumerate(INDICES) if h not in (i, j)}
        assert len(ratios) == 20
    triples = list(triple_options())
    common = Counter()
    third = set()
    for (p, h, a), (q, j, b) in combinations(triples, 2):
        if p == q or len(a.keys() & b.keys()) != 1:
            continue
        i, = a.keys() & b.keys()
        d = gcd(a[i], b[i])
        joined = {k: v*(b[i]//d) for k, v in a.items()}
        joined.update({k: v*(a[i]//d) for k, v in b.items()})
        if sum(joined.values())+1 > T_LIMIT:
            continue
        if j == h:
            # The sole unassigned coordinate is the common pivot.
            v = tuple(joined.get(k, 1) for k in SLOTS)
            score = 0
            for field in INPUTS:
                options = groupings(v, h, field)
                score += max(sum(len(group)-1 for group in groups) for groups in options)
            common[score] += 1

        for field, _, c in triples:
            if field <= max(p, q) or len(c.keys() & joined.keys()) != 2:
                continue
            x, y = c.keys() & joined.keys()
            if c[x]*joined[y] != c[y]*joined[x]:
                continue
            scale = c[x]//gcd(c[x], joined[x])
            missing, = c.keys()-joined.keys()
            last = c[missing]*joined[x]*scale//c[x]
            if sum(joined.values())*scale+last <= T_LIMIT:
                third.add(tuple(joined[k]*scale if k in joined else last for k in SLOTS))

    assert len(triples) == 234 and common == {4: 71, 5: 2}
    assert third == {(105,120,135,184,525,55), (105,120,135,205,408,55)}
    for v in third:
        assert all(g == 3 and p >= 2 and r == 6 for g, p, r in analyze(v, 6))
    print("Triples, common-pivot scores, three-triple assignments", len(triples), common, sorted(third))


def check_winners(rows):
    assert len(set(rows)) == len(rows) == 151
    shapes = Counter()
    audited = {}
    for v in rows:
        assert gcd(*v) == 1
        shapes.update(analyze(v, 7, audited))
    assert len(audited) == 151 and sum(audited.values()) == 74423
    print("Independent five-element bases checked", sum(audited.values()))
    assert shapes == {(5, 3, 6): 39, (5, 4, 6): 31, (6, 3, 6): 53,
                      (6, 4, 6): 17, (7, 3, 6): 31}
    # An intentionally cheaper level, including one case with a negative sign.
    assert minimum_atoms((1, 1, 2, 3, 4, 5), [(1, 1, 0, 0, 0, 0)]) == 5
    assert minimum_atoms((1, 2, 2, 1, 1, 1), [(1, 0, 0, 1, 1, 0), (0, -1, -1, 0, 0, 0)]) == 3
    print("Seven cuts, groups/pivots/atoms", sorted(shapes.items()))
    return min(map(sum, shapes))


def price(seven):
    # For 5 and 6 cuts with at most two triples, four atoms are
    # necessary. Each atom supplies at most one exclusive coordinate.
    # Six cuts with two triples cannot have a common pivot. The three
    # triple case above already costs 3 + 2 + 6 before extraction.
    assert seven == 14
    jobs = ceil(Fraction(1_545_020*1353, 1369))
    inventory = 2452+Fraction(165*(jobs-1_304_943), jobs)
    bridge = max(16*(30-sum(rows))-8*(10-rows[0]-rows[1])
                 for rows in combinations_with_replacement(range(2, 6), 6)
                 if sum(rows) >= 20 and rows[1] >= 3)
    assert bridge == 128
    # Include the same two narrow instructions as the original signed
    # level extraction. Leave all high-part recovery work free.
    for cuts, before in ((4, 7), (5, 8), (6, 10), (7, seven)):
        narrow = before+2
        saved = bridge+15*(7+cuts)-Fraction(15*(narrow-9), 2)
        assert saved < inventory*Fraction("0.12414")
        print("Cuts, minimum narrow count, ceiling, percent",
              cuts, narrow, float(saved), f"{float(100*saved/inventory):.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    triple_bound()
    price(check_winners([tuple(map(int, line.split())) for line in stdin]))
