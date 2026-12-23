"""Exact unrestricted three-query search with nine iid Bernoulli coordinates."""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb


M = 9
SYNDROMES = range(8)
ODD = [tuple(h for h in SYNDROMES if (t & h).bit_count() % 2) for t in SYNDROMES]


def distribution(counts, powers):
    weights = [powers[sum(counts[h] for h in odd)] for odd in ODD]
    for stride in (1, 2, 4):
        for b in SYNDROMES:
            if b & stride:
                other = b - stride
                x, y = weights[other], weights[b]
                weights[other], weights[b] = x+y, x-y
    return [x//8 for x in weights]


def leaf_weights(counts, powers, a, b):
    # Invert the single-coordinate Bernoulli convolution at each transcript.
    totals = distribution(counts, powers)
    choices = [h for h in SYNDROMES if counts[h]]
    best = max if b > 2*a else min
    result = []
    for t, mass in enumerate(totals):
        neighbor = best(totals[t ^ h] for h in choices)
        result.append(a*((b-a)*neighbor-a*mass)//(b*(b-2*a)))
    return result


def literal(columns, a, b):
    scores = [[0]*M for _ in SYNDROMES]
    for mask in range(1 << M):
        marks = [j for j in range(M) if mask & (1 << j)]
        weight = a**len(marks)*(b-a)**(M-len(marks))
        t = 0
        for j in marks:
            t ^= columns[j]
        for j in marks:
            scores[t][j] += weight
    return [max(row) for row in scores]


def optimize(a, b):
    powers = [(b-2*a)**s*b**(M-s) for s in range(M+1)]
    for columns in (tuple(SYNDROMES)+(5,), (3,)*4+(5,)*3+(6,)*2):
        counts = tuple(columns.count(h) for h in SYNDROMES)
        assert leaf_weights(counts, powers, a, b) == literal(columns, a, b)

    # All last masks on each two-query orbit. Their maximizing choices
    # may be different after each of the four possible prefix answers.
    third = {}
    paths = 0
    for columns in combinations_with_replacement(SYNDROMES, M):
        counts = tuple(columns.count(h) for h in SYNDROMES)
        prefix = tuple(counts[i]+counts[i+1] for i in (0, 2, 4, 6))
        leaves = leaf_weights(counts, powers, a, b)
        prior = third.setdefault(prefix, [0]*4)
        for t in range(4):
            prior[t] = max(prior[t], leaves[2*t]+leaves[2*t+1])
        paths += 1

    second = {}
    for prefix, scores in third.items():
        first_size = prefix[2]+prefix[3]
        prior = second.setdefault(first_size, [0, 0])
        for t in range(2):
            prior[t] = max(prior[t], scores[2*t]+scores[2*t+1])
    assert (paths, len(third), len(second)) == (comb(M+7, 7), comb(M+3, 3), M+1)
    optimum = Fraction(max(map(sum, second.values())), b**M)
    p = Fraction(a, b)
    balanced = 1-(1-p)*(1-(1-2*p)**8)/(16*p)
    print("Orbits", paths, len(third), len(second), "probability", p,
          "optimum", optimum, "balanced", balanced,
          "opening sizes", [j for j, row in second.items() if sum(row) == optimum*b**M])
    return optimum, balanced


if __name__ == "__main__":
    optimum, balanced = optimize(1, 8)
    assert optimum == balanced
    optimum, balanced = optimize(3, 4)
    assert optimum > balanced
