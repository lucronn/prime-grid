"""Exact moments for tilted boxes on the observed five-prime diagonal."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, prod, sqrt

from flint import fmpz

from prime_thirteen_junction import A, ALL, B, GAP, PIVOT, determinant
from structure import primes_through


def incident_boxes(rays, target):
    """Find the other three half-diagonals by the zero sum of signed offsets."""
    boxes = set()
    for a, b in combinations(rays.keys() - {target}, 2):
        if determinant(rays[target], rays[a], rays[b]) == 0:
            continue
        for s, t in product((-1, 1), repeat=2):
            c = abs(target + s*a + t*b)
            if c not in rays or c in (a, b, target):
                continue
            # Check the vector relation independently of scalar coincidences.
            sign = 1 if target + s*a + t*b > 0 else -1
            assert all(x+s*y+t*z == sign*w
                       for x, y, z, w in zip(rays[target], rays[a], rays[b], rays[c], strict=True))
            boxes.add(tuple(sorted((a, b, c))))
    return boxes


def union_counts(triples, kinds):
    """Count requirements for one box and for ordered pairs, sharing rays once."""
    singles = {d for d, count in kinds.items() if count == 1}
    sets = [frozenset(t) for t in triples]
    counts = {t: len(singles & t) for t in sets}
    first = Counter((v, 3-v) for v in counts.values())
    # Initially count all pairs as disjoint. Correct only the intersecting pairs.
    second = Counter()
    for (a, b), left in first.items():
        for (c, d), right in first.items():
            second[a+c, b+d] += left*right
    incident = defaultdict(set)
    for t in sets:
        for d in t:
            incident[d].add(t)
    for left in sets:
        for right in set.union(*(incident[d] for d in left)):
            r = counts[left]+counts[right]
            second[r, 6-r] -= 1
            shared = left & right
            s = len(singles & shared)
            second[r-s, 6-r-len(shared)+s] += 1
    assert min(second.values()) >= 0 and sum(second.values()) == len(sets)**2
    assert sum(v for (a, b), v in second.items() if a+b == 3) == len(sets)
    return first, second


def conditional_moments(free, take, kinds, target, first, second):
    """Uniform marks, fixing one pair and exactly 35 complete pairs."""
    single = sum(k == 1 for k in kinds.values())
    double = len(kinds)-single
    loose = free-single-2*double
    assert (single, double, loose) == (16, 230, 577)
    # The fixed pair belongs to one class. Remove it before counting other triples.
    assert kinds[target] == 2
    double -= 1
    take -= 2

    def expectation(patterns, i, j):
        return sum(count*Fraction(comb(i, a)*comb(j, b), comb(single, a)*comb(double, b))
                   for (a, b), count in patterns.items())

    total, mean, square = 0, Fraction(), Fraction()
    for i in range(single+1):
        j = 34-i
        # From each incomplete two-site pair choose neither or one of the two.
        left = take-i-2*j
        fill = sum(comb(double-j, t)*2**t*comb(loose, left-t)
                   for t in range(min(left, double-j)+1))
        ways = comb(single, i)*comb(double, j)*fill
        total += ways
        mean += ways*expectation(first, i, j)
        square += ways*expectation(second, i, j)
    mean /= total
    return mean, square/total - mean**2


def main():
    center = PIVOT-GAP+6*(A+B)
    target = B-GAP
    coords = {x*GAP+a*A+b*B: (x, a, b)
              for x, a, b in product(range(-6, 7), range(-6, 8), range(-6, 7))}
    assert center == 4_854_021_634_600_843 and len(coords) == 2366
    wheel = prod(primes_through(719))
    eligible = {d for d in coords if gcd(center+d, wheel) == 1}
    fixed = {PIVOT + r*GAP-center for r in ALL} | {0}
    prime = {d for d in eligible if fmpz(center+d).is_prime()}
    assert fixed <= prime and (len(prime), len(fixed), len(eligible)) == (385, 39, 1092)
    rays = {d: coords[d] for d in eligible if d > 0 and -d in eligible}
    actual = {d: v for d, v in rays.items() if d in prime and -d in prime}
    assert len(actual) == 35 and actual[target] == (-1, 0, 1)
    assert sorted(actual)[7] == target
    hits = [len(incident_boxes(actual, d)) for d in sorted(actual)]
    assert sum(hits) == 4*63 and hits[7] == max(hits) == 13
    leaders = [i for i, count in enumerate(hits, start=1) if count == 13]
    assert leaders == [8, 12, 19, 27]
    print("Mirror pairs attaining 13 boxes", leaders)
    kinds = {d: len({d, -d} - fixed) for d in rays}
    assert set(kinds.values()) == {1, 2}
    triples = incident_boxes(rays, target)
    first, second = union_counts(triples, kinds)
    assert first == {(0, 3): 3300, (1, 2): 531, (2, 1): 31, (3, 0): 3}
    mean, variance = conditional_moments(
        len(eligible-fixed), len(prime-fixed), kinds, target, first, second
    )
    print("Target free sites, eligible triples", kinds[target], len(triples))
    print("Conditional mean, SD, observed difference in SD",
          float(mean), sqrt(variance), (hits[7]-float(mean))/sqrt(variance))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
