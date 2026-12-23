"""Conditional overlap count for the three reflected prime squares."""

from collections import defaultdict
from fractions import Fraction
from math import comb, gcd, prod

from prime_thirteen_holdout import SMALL
from prime_thirteen_mirrors import EXAMPLES, COLUMNS, measure


def distribution(common, samples):
    """Track the size of the common intersection as each sample is drawn."""
    mass = {common: Fraction(1)}
    for available, take in samples:
        new = defaultdict(Fraction)
        for prev, probability in mass.items():
            for after in range(min(prev, take)+1):
                ways = comb(prev, after)*comb(available-prev, take-after)
                new[after] += probability*Fraction(ways, comb(available, take))
        mass = new
    assert sum(mass.values()) == 1
    # Independently invert the binomial moments of the number of hits.
    exact = {}
    for k in range(min(common, *(take for _, take in samples)), -1, -1):
        moment = comb(common, k)*prod(Fraction(comb(take, k), comb(n, k))
                                     for n, take in samples)
        exact[k] = moment-sum(comb(j, k)*weight for j, weight in exact.items())
    assert exact == mass and min(mass.values()) >= 0
    return mass


def reflect(sites, dx, dy):
    return {(6+(i-6)*dy, dx*x) for i, x in sites}


def main():
    sides = [measure(*row)[1] for row in EXAMPLES]
    hits = [reflect(side, dx, 1) for side, dx in zip(sides, (1, -1, -1), strict=True)]
    matches = sorted(set.intersection(*hits))
    assert matches == [(6, 4), (7, -6), (10, -6)]
    for i, x in matches:
        numbers = [a+i*d+dx*x for (a, d, _), dx in zip(EXAMPLES, (1, -1, -1), strict=True)]
        print("Row, offset, primes", i+1, x, numbers)
    for cut in (13, 23, 719):
        wheel = prod(p for p in SMALL if p <= cut)
        eligible = [{(i, x) for i in range(13) for x in COLUMNS
                     if x and gcd(a+i*d+dx*x, wheel) == 1}
                    for (a, d, _), dx in zip(EXAMPLES, (1, -1, -1), strict=True)]
        samples = []
        for primes, sites in zip(hits, eligible, strict=True):
            assert primes <= sites
            samples.append((len(sites), len(primes)))
        common = set.intersection(*eligible)
        exact = distribution(len(common), samples)
        mean = sum(j*m for j, m in exact.items())
        tail = sum(m for j, m in exact.items() if j >= len(matches))
        print("Cut, samples, shared sites, expected, upper tail", cut, samples,
              len(common), float(mean), tail, float(tail))
    print("Common positions after 719", sorted((i+1, x) for i, x in common))
    for index in (1, 2):
        for dx, dy in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
            # Undo the reflection already applied to these eligible sets.
            count = len(eligible[0] & reflect(eligible[index], -dx, dy))
            mean = count*prod(Fraction(samples[i][1], samples[i][0]) for i in (0, index))
            overlap = len(hits[0] & reflect(sides[index], dx, dy))
            print("Panel, axes, possible, mean, matched", index, dx, dy, count, float(mean), overlap)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable overlap checks")
    main()
