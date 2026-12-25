"""Largest centrally symmetric all-prime convex hulls in the junction grid."""

from collections import Counter
from itertools import combinations, product

import numpy as np
from flint import fmpz

from prime_thirteen_junction import A, ANCHORS, B, add, determinant, subtract


GRID = set(product(range(13), range(14), range(13)))
CENTER = (6, 6, 6)
EDGES = ((1, 3, 0), (3, -1, -3), (6, 2, -5))
TIP_ONE = (3, 6, 9)
TIP_TWO = (11, 12, 3)
MIDPOINT = (7, 9, 6)


def value(point):
    x, a, b = point
    return ANCHORS[x] + a*A + b*B


def mirror_pairs(center, primes):
    offsets = [subtract(p, center) for p in primes
               if value(p) > value(center) and subtract(add(center, center), p) in primes]
    return sorted(offsets, key=lambda d: value(add(center, d)))


def allowed_triples(center, pairs, composites):
    """Test the octahedron of each independent triple against every composite."""
    witnesses = np.array([subtract(p, center) for p in composites
                          if subtract(add(center, center), p) in GRID], dtype=np.int32)
    offsets = np.array(pairs, dtype=np.int32)
    triples = list(combinations(range(len(pairs)), 3))
    allowed = set()
    independent = set()
    for start in range(0, len(triples), 128):
        batch = triples[start:start+128]
        u, v, w = offsets[np.array(batch)].transpose(1, 0, 2)
        normals = np.stack([np.cross(v, w), np.cross(w, u), np.cross(u, v)], axis=1)
        volumes = abs((normals[:, 0]*u).sum(axis=1))
        # +/-u, +/-v, +/-w span an octahedron. Its closed boundary in
        # these coordinates is the unit ball of the sum of absolute values.
        if witnesses.size:
            norms = np.abs(normals @ witnesses.T).sum(axis=1, dtype=np.int32)
            blocked = (norms <= volumes[:, None]).any(axis=1)
        else:
            blocked = np.zeros(len(batch), dtype=bool)
        for triple, volume, fail in zip(batch, volumes, blocked, strict=True):
            if volume:
                independent.add(triple)
                if fail:
                    continue
            allowed.add(triple)
    return allowed, independent


def search(primes):
    best = 0
    winners = []
    stats = Counter()
    composites = GRID - primes
    for center in sorted(primes):
        pairs = mirror_pairs(center, primes)
        stats["pairs"] += len(pairs)
        if len(pairs) < 3:
            continue
        allowed, independent = allowed_triples(center, pairs, composites)
        stats["independent"] += len(independent)
        stats["clear"] += len(independent & allowed)

        def visit(chosen, remaining, full):
            nonlocal best, winners
            if full and len(chosen) >= best:
                if len(chosen) > best:
                    best = len(chosen)
                    winners = []
                winners.append((center, [pairs[i] for i in chosen]))
            for i, j in enumerate(remaining):
                if len(chosen) + len(remaining) - i < best:
                    break
                # Filter once a new pair is chosen. The old triples were
                # already checked when their second index was selected.
                tail = [k for k in remaining[i+1:]
                        if all((h, j, k) in allowed for h in chosen)]
                spans = full or any((a, b, j) in independent for a, b in combinations(chosen, 2))
                visit(chosen + [j], tail, spans)

        visit([], list(range(len(pairs))), False)
    return winners, stats


def box_coords(p):
    """Twice the displacement from the center, in the volume-two edge basis."""
    u, v, w = EDGES
    assert determinant(u, v, w) == 2
    d = subtract(p, CENTER)
    return determinant(d, v, w), determinant(u, d, w), determinant(u, v, d)


def enclosed(vertices):
    """Intersect all supporting half-spaces, including every boundary site."""
    points = np.array(sorted(vertices), dtype=np.int32)
    triples = np.array(list(combinations(points, 3)))
    a, b, c = triples.transpose(1, 0, 2)
    normal = np.cross(b-a, c-a)
    height = (normal*a).sum(axis=1)
    sites = np.array(sorted(GRID), dtype=np.int32)
    for sign in (1, -1):
        outward = sign*normal
        bound = sign*height
        faces = (outward @ points.T <= bound[:, None]).all(axis=1)
        faces &= np.any(outward != 0, axis=1)
        sites = sites[(outward[faces] @ sites.T <= bound[faces, None]).all(axis=0)]
    return {tuple(map(int, site)) for site in sites}


def subsets(sites):
    for size in range(len(sites)+1):
        for choice in combinations(sites, size):
            yield set(choice)


def extensions(primes, symmetric):
    box = {p for p in GRID if max(map(abs, box_coords(p))) <= 1}
    assert len(box) == 9 and box < symmetric
    options = {p for p in primes - box if enclosed(box | {p}) <= primes}
    assert len(options) == 7 and {TIP_ONE, TIP_TWO} <= options
    common = box | (options - {TIP_ONE, TIP_TWO})
    assert len(common) == 14 and symmetric < common
    merged = enclosed(box | options)
    assert merged == box | options | {MIDPOINT}
    assert add(TIP_ONE, TIP_TWO) == add(MIDPOINT, MIDPOINT)
    assert value(MIDPOINT) == 73 * 81_445_619_473_831 and MIDPOINT not in primes

    # Check the two midpoint implications, including all interactions.
    rules = [(TIP_ONE, (5, 6, 7), (4, 6, 8)), (TIP_TWO, (7, 6, 5), (9, 9, 4))]
    for tip, corner, forced in rules:
        assert corner in box and forced in options
        assert add(tip, corner) == add(forced, forced)
    shapes = set()
    for additions in subsets(sorted(options)):
        actual = enclosed(box | additions)
        if {TIP_ONE, TIP_TWO} <= additions:
            assert actual - primes == {MIDPOINT}
            continue
        predicted = box | additions | {middle for tip, _, middle in rules if tip in additions}
        assert actual == predicted and actual <= primes
        shapes.add(frozenset(actual))
    counts = Counter(map(len, shapes))
    assert [counts[n] for n in range(9, 16)] == [1, 5, 12, 18, 17, 9, 2]
    assert {h for h in shapes if len(h) == 15} == {
        frozenset(common | {tip}) for tip in (TIP_ONE, TIP_TWO)}
    diagonal = {(12-b, 6, b) for b in range(5, 10)}
    assert diagonal <= common | {TIP_ONE} and diagonal - common == {TIP_ONE}
    print("Extensions of the nine-site box", len(shapes), sorted(counts.items()))
    for point in sorted(merged - box):
        print(point, box_coords(point), value(point))


def main():
    primes = {p for p in GRID if fmpz(value(p)).is_prime()}
    assert len(primes) == 385
    winners, stats = search(primes)
    assert stats == {"pairs": 1370, "independent": 25931, "clear": 240}
    print(stats)
    [(center, offsets)] = winners
    assert center == CENTER
    pairs = mirror_pairs(center, primes)
    assert [pairs.index(p)+1 for p in offsets] == [3, 8, 13, 16, 21]
    symmetric = {center} | {op(center, d) for op in (add, subtract) for d in offsets}
    assert enclosed(symmetric) == symmetric <= primes
    print("Unique symmetric maximum", len(symmetric), center, value(center))
    extensions(primes, symmetric)


if __name__ == "__main__":
    main()
