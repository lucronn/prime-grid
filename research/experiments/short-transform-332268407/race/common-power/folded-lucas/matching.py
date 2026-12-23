"""Exact finite checks for aggregate-sign queries and random matching states."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
import json
from math import comb, factorial, perm, prod
import sys
from time import perf_counter, process_time

from all_pairs import HERE, negative


def pairings(remaining):
    if not remaining:
        yield ()
        return
    first = remaining[0]
    for j in range(1, len(remaining)):
        for rest in pairings(remaining[1:j] + remaining[j+1:]):
            yield ((first, remaining[j]),) + rest


def label(n, pairs, tags):
    values = [None]*n
    for (x, y), tag in zip(pairs, tags, strict=True):
        values[x] = values[y] = tag
    return tuple(values)


def swaps(n, matchings):
    # Address 0 is the target, and its label 0 is given for free.
    colors = [negative(i+1, 2*n+3) for i in range(n)]
    assert colors == [False]*(n//2) + [True]*(n//2)
    oracles = {label(n, pairs, (0,) + tags)
               for pairs in matchings for tags in permutations(range(1, n//2))}
    assert len(oracles) == len(matchings)*factorial(n//2-1)
    edges = []
    degrees, loads = Counter(), Counter()
    for f in oracles:
        i = f.index(0, 1)
        if colors[i]:
            continue
        for j in range(n//2, n):
            values = list(f)
            values[i], values[j] = values[j], values[i]
            g = tuple(values)
            assert g in oracles and colors[g.index(0, 1)]
            changed = [k for k in range(n) if f[k] != g[k]]
            assert changed == [i, j] and sum(x == y for x, y in zip(f, g)) == n-2
            affected = {k for k in range(n) if f[k] in (f[i], f[j])}
            assert len(affected) == 4 and all(g[k] == f[k] for k in set(range(n))-affected)
            edges.append((f, g, changed))
            for oracle in (f, g):
                degrees[oracle] += 1
                for k in changed:
                    loads[oracle, k] += 1
    for f in oracles:
        assert degrees[f] == n//2 - int(colors[f.index(0, 1)])
    maximum = max(loads[f, i]*loads[g, i] for f, g, changed in edges for i in changed)
    assert maximum == n//2
    return dict(oracles=len(oracles), swaps=len(edges), largest_load_product=maximum)


def overlap_counts(n, matchings):
    pairs = list(map(set, matchings))
    shared = Counter(len(a & b) for a in pairs for b in pairs)
    for j in range(n//2+1):
        moment = Fraction(sum(count*comb(k, j) for k, count in shared.items()), len(pairs)**2)
        expected = Fraction(comb(n//2, j), prod(n-1-2*i for i in range(j)))
        assert moment == expected <= Fraction(1, factorial(j))
    return shared


def state_check(n, matchings, shared, copies):
    # Explicit matrix of the average state minus I/d, scaled by d times
    # the number of matchings. The diagonal cancels identically.
    entries = Counter()
    for pairs in matchings:
        support = {x: pair for pair in pairs for x in pair}
        for row in product(range(n), repeat=copies):
            for column in product(*(support[x] for x in row)):
                if column != row:
                    entries[row, column] += 1
    dimension = n**copies
    direct = Fraction(sum(c*c for c in entries.values()), dimension*len(matchings)**2)
    average = sum(count*(n+2*k)**copies for k, count in shared.items())
    assert direct == Fraction(average, dimension*len(matchings)**2)-1
    return str(direct)


def tag_check(n, fibers, copies):
    # For a fixed matching or injection, exhaust distinct label assignments.
    # On distinct sampled fibers the tags are fresh without replacement.
    assignments = list(permutations(range(n), fibers))
    collisions = 0
    for selected in product(range(fibers), repeat=copies):
        counts = Counter(tuple(tags[j] for j in selected) for tags in assignments)
        if len(set(selected)) == copies:
            assert len(counts) == perm(n, copies) and len(set(counts.values())) == 1
            assert all(len(set(sequence)) == copies for sequence in counts)
        else:
            assert all(len(set(sequence)) < copies for sequence in counts)
            collisions += 1
    chance = Fraction(collisions, fibers**copies)
    assert chance == 1-Fraction(perm(fibers, copies), fibers**copies)
    assert chance <= Fraction(comb(copies, 2), fibers)
    return str(chance)


def verify(n):
    matchings = list(pairings(tuple(range(n))))
    assert len(matchings) == prod(range(1, n, 2))
    shared = overlap_counts(n, matchings)
    states = [state_check(n, matchings, shared, m) for m in (1, 2, 3)]
    row = dict(addresses=n, matchings=len(matchings), **swaps(n, matchings),
               scaled_squared_distances=states)
    if n <= 6:
        row["repeat_probabilities"] = {
            name: [tag_check(n, fibers, m) for m in (1, 2, 3)]
            for name, fibers in (("injection", n), ("matching", n//2))
        }
    return row


def benchmark():
    ranking = HERE.parents[1] / "broad-screen/ranking.json"
    p = json.loads(ranking.read_bytes())["leaders"][0]["p"]
    assert p == 337223773 and p % 2 == 1
    # B = 2^(p-3). The synthetic n=4B-2 > 3B and n/2-1 >= 3B/2.
    exponent = p-3
    assert exponent >= 6 and exponent % 2 == 0
    assert 8*18**2 < 9*17**2  # (1-2 sqrt(2)/3)/2 > 1/36
    assert 3*32**2 > 2*36**2
    assert 3*16 >= 36 and 3*4 >= 12 and 3*4 >= 10 and 3*2**2 >= 3**2
    # D <= 1/2 sqrt(2m/(n-4m)). At m<=n/10 this is <1/3.
    assert Fraction(2, 4*(10-4)) < Fraction(1, 9)
    # m<=sqrt(n)/3, n>=64 implies m<=n/24; tag penalty <=1/6.
    assert Fraction(2, 4*(24-4)) < Fraction(1, 36)
    assert Fraction(3, 2*3**2) == Fraction(1, 6)
    return dict(exponent=p, powers_of_two_exceeded=dict(
        targeted_queries=exponent//2-5,
        targeted_pure_copies=exponent-4,
        targeted_measured_copies=exponent-2,
        discarded_detection_copies=exponent-2,
        measured_detection_copies=exponent//2-1))


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("enable assertions, use --record for the first run")
    start, cpu = perf_counter(), process_time()
    result = dict(cases=[verify(n) for n in (4, 6, 8)], benchmark=benchmark())
    path = HERE / "matching.json"
    if sys.argv[1:]:
        with path.open("x") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    assert result == json.loads(path.read_bytes())
    print(json.dumps(result, indent=2))
    print(f"Replay: {perf_counter()-start:.3f} s wall, {process_time()-cpu:.3f} s CPU")


if __name__ == "__main__":
    main()
