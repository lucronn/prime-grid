"""Exact finite CRT checks for the aligned-strike counterexample."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod


def outside(period, fresh):
    for ell in fresh:
        while period % ell == 0:
            period //= ell
    return period


def align(event, fresh, collapse=False):
    period, residues = event
    exterior = outside(period, fresh)
    modulus = period // exterior
    inverse = pow(exterior, -1, modulus)
    new = []
    for code, residue in enumerate(residues):
        label = 0 if collapse else code
        offset = (label - residue) * inverse % modulus
        new.append((residue + exterior * offset) % period)
    return period, tuple(sorted(set(new)))


def distribution(events, fresh):
    length = lcm(*(period for period, _ in events))
    exterior = outside(length, fresh)
    counts = Counter()
    for x in range(length):
        flags = tuple(x % period in residues for period, residues in events)
        counts[x % exterior, flags] += 1
    return counts


def pair_stats(law):
    size = sum(law.values())
    a, b, joint = (sum(count for (_, flags), count in law.items() if test(flags))
                   for test in (lambda flags: flags[0], lambda flags: flags[1], all))
    union = Fraction(a + b - joint, size)
    covariance = Fraction(joint * size - a * b, size * size)
    return union, covariance


def projection_checks():
    fresh = (3,)
    events = [(12, (0,)), (36, (4,))]
    aligned = [align(event, fresh) for event in events]
    for before, after in zip(events, aligned):
        assert distribution([before], fresh) == distribution([after], fresh)
    stats = [pair_stats(distribution(panel, fresh)) for panel in (events, aligned)]
    assert stats == [(Fraction(1, 9), Fraction(-1, 432)),
                     (Fraction(1, 12), Fraction(11, 432))]
    print("shared coordinate, union and covariance", stats)

    event = (198, (0, 18, 36, 54))
    image = align(event, (11,))
    collapsed = align(event, (11,), collapse=True)
    assert image[1] == (0, 36, 90, 144)
    assert collapsed[1] == (0,)
    assert distribution([event], (11,)) == distribution([image], (11,))
    assert distribution([event], (11,)) != distribution([collapsed], (11,))
    print("four atoms, aligned, collapsed", event[1], image[1], collapsed[1])

    fresh = (3, 5)
    for n in (1, 2):
        events = [(12, (4, 8)[:n]), (40, (8, 17)[:n])]
        aligned = [align(event, fresh) for event in events]
        assert all(before != after for before, after in zip(events, aligned))
        assert distribution(events, fresh) == distribution(aligned, fresh)
    print("disjoint coordinate joint laws verified at both multiplicities")


def minimum_checks():
    periods = (12, 18, 30)
    fresh = (3, 5)
    exterior = [outside(period, fresh) for period in periods]
    length = lcm(*periods)
    # A bit at x is set if the singleton hits exponent x.
    masks = [[sum(1 << x for x in range(r, length, period)) for r in range(period)]
             for period in periods]
    comparisons = 0
    examples = Counter()
    for fixed in product(*(range(modulus) for modulus in exterior)):
        choices = [range(r, period, modulus)
                   for r, period, modulus in zip(fixed, periods, exterior)]
        aligned = [align((period, (r,)), fresh)[1][0] for r, period in zip(fixed, periods)]

        def covered(residues):
            a, b, c = residues
            return (masks[0][a] | masks[1][b] | masks[2][c]).bit_count()

        optimum = min(map(covered, product(*choices)))
        assert covered(aligned) == optimum
        examples[Fraction(optimum, length)] += 1
        comparisons += prod(map(len, choices))
    print("exterior assignments, arrangements, minima", sum(examples.values()),
          comparisons, dict(examples))


def convolution(parameters):
    mass = [Fraction(1)]
    for q in parameters:
        next_mass = [Fraction()] * (len(mass) + 1)
        for i, weight in enumerate(mass):
            next_mass[i] += weight * (1 - q)
            next_mass[i + 1] += weight * q
        mass = next_mass
    return mass


def forced_sum(fresh, k):
    modulus = prod(fresh)
    units = [r for r in range(modulus) if gcd(r, modulus) == 1]
    raw = Counter(sum(x % ell < k for ell in fresh) for x in range(modulus))
    forced = Counter(sum(r % ell == 1 or x % ell < k for ell in fresh)
                     for r in units for x in range(modulus))
    base = [Fraction(k, ell) for ell in fresh]
    boosted = [q + (1 - q) / (ell - 1) for q, ell in zip(base, fresh)]
    if k == 1:
        assert boosted == [Fraction(2, ell) for ell in fresh]
    for counts, probabilities in ((raw, base), (forced, boosted)):
        law = convolution(probabilities)
        for threshold in range(len(fresh) + 2):
            total = sum(counts[j] for j in range(threshold))
            assert Fraction(total, sum(counts.values())) == sum(law[:threshold])
    print("k, primes, unit-exponent pairs, forced histogram", k, fresh,
          sum(forced.values()), [forced[i] for i in range(len(fresh) + 1)])


if __name__ == "__main__":
    projection_checks()
    minimum_checks()
    forced_sum((3, 5, 7), 1)
    forced_sum((5, 7, 11), 2)
    forced_sum((11, 13), 4)
