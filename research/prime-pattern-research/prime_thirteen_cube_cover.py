"""Search cubes that fill specified holes by eliminating horizontal steps."""
from itertools import combinations, product
import json
import sys

import numpy as np
from flint import fmpz

from prime_thirteen_cubes import ROWS, centers, check, cube, digest, large, projections, strip, value


def rises_by_vertex(rises):
    return [sum(w for i, w in enumerate(rises) if mask >> i & 1) for mask in range(16)]


def linear_forms(anchors):
    """Flip directions so the first anchor is the origin. Force one or two sums to zero."""
    base, *others = anchors
    constraints = [[(mask ^ base) >> i & 1 for i in range(4)] for mask in others]
    if len(constraints) == 2:
        a, b = constraints
        i, j = next((i, j) for i, j in combinations(range(4), 2) if a[i]*b[j] != a[j]*b[i])
        det = a[i]*b[j] - a[j]*b[i]
        free = sorted({0, 1, 2, 3} - {i, j})
        moves = [tuple(int(k == v) for k in free) for v in range(4)]
        moves[i] = tuple((a[j]*b[k] - b[j]*a[k])//det for k in free)
        moves[j] = tuple((b[i]*a[k] - a[i]*b[k])//det for k in free)
    else:
        a, = constraints
        i = a.index(1)
        free = sorted({0, 1, 2, 3} - {i})
        moves = [tuple(int(k == v) for k in free) for v in range(4)]
        moves[i] = tuple(-a[k] for k in free)
    forms = [tuple(sum(v[k] for j, v in enumerate(moves) if (mask ^ base) >> j & 1)
                   for k in range(len(free))) for mask in range(16)]
    assert all(not any(forms[v]) for v in anchors)
    return forms


def restrictions(rows, forms):
    """Coalesce vertices with the same horizontal expression and exclude coincidences."""
    groups = {}
    for r, f in zip(rows, forms, strict=True):
        if r in groups.setdefault(f, set()):
            return {}
        groups[f].add(r)
    return {f: sorted(group) for f, group in groups.items() if any(f)}


def evaluate(form, values):
    return sum(x*c for x, c in zip(values, form, strict=True))


def solve(sites, radius, groups, width):
    """Use a sparse pair list, adding a third variable only after all pair checks."""
    candidates = {}
    for f, group in groups.items():
        xs = set.intersection(*(sites[r] for r in group))
        candidates[f] = np.array([x for x in xs if abs(x) <= radius], dtype=np.int32)
    axes = [tuple(int(i == j) for i in range(width)) for j in range(width)]
    # All Boolean edge neighbors are present, including each free axis.
    checks = [[] for axis in axes]
    for f in sorted(set(groups) - set(axes), key=lambda u: len(candidates[u])):
        span = radius * sum(map(abs, f))
        good = np.zeros(2*span+1, dtype=bool)
        good[candidates[f]+span] = True
        last = max(i for i, c in enumerate(f) if c)
        checks[last].append((f[:last+1], good, span))

    def expand(prefix):
        k = len(prefix)
        xs = candidates[axes[k]]
        # Bound temporary arrays even if most of the partial assignments survive.
        batch = max(1, 200000 // max(1, len(xs)))
        count = len(prefix[0]) if prefix else 1
        for a in range(0, count, batch):
            values = [np.repeat(x[a:a+batch], len(xs)) for x in prefix]
            values.append(np.tile(xs, min(batch, count-a)))
            for f, good, span in checks[k]:
                keep = good[evaluate(f, values)+span]
                values = [x[keep] for x in values]
                if not len(values[0]):
                    break
            if k+1 == width:
                yield from zip(*values, strict=True)
            else:
                yield from expand(values)

    yield from expand([])


def anchored(sites, radius, targets):
    found = {}
    counts = [0, 0]
    for rises in projections():
        rows = rises_by_vertex(rises)
        for target in targets:
            for anchors in product(*([i for i, v in enumerate(rows) if v == r] for r in target)):
                counts[0] += 1
                forms = linear_forms(anchors)
                groups = restrictions(rows, forms)
                if not groups:
                    continue
                counts[1] += 1
                for values in solve(sites, radius, groups, 5-len(target)):
                    coords = [evaluate(f, tuple(map(int, values))) for f in forms]
                    moves = tuple((dr, coords[1 << i]-coords[0]) for i, dr in enumerate(rises))
                    points = cube(coords[0], moves)
                    if points:
                        assert points == tuple(sorted(zip(rows, coords, strict=True)))
                        assert set(target) <= centers(points)
                        if points not in found:
                            check(points)
                            found[points] = moves
    print("At radius", radius, "anchor systems, viable, hits", *counts, len(found))
    return found


def radius(points):
    return max(abs(x) for r, x in points)


def describe(found):
    for p in sorted(found, key=radius):
        print("Radius, origin, moves, originals", radius(p), p[0][1], found[p], sorted(centers(p)))


def companions(sites, bound, target):
    """Start at the missing center. A set bit represents an even horizontal step."""
    half = bound//2
    masks = [sum(1 << (x//2+half) for x in sites[r] if abs(x) <= bound and (x or r == target))
             for r in ROWS]

    def bits(mask):
        while mask:
            yield (mask & -mask).bit_length()-1-half
            mask &= mask-1

    def move(mask, x):
        return mask >> x if x >= 0 else mask << -x

    def extend(faces, x):
        # Select the displacement for this direction. Pair each remaining
        # vertex with its translate so their allowed offsets both survive.
        return [faces[i] & move(faces[i+1], x) for i in range(0, len(faces), 2)]

    found = {}
    for rises in projections():
        rows = rises_by_vertex(rises)
        for anchor in (i for i, r in enumerate(rows) if r == target):
            base = [masks[rows[i ^ anchor]] for i in range(16)]
            for x in bits(base[1]):
                first = extend(base, x)
                for y in bits(first[1]):
                    second = extend(first, y)
                    if not second[2]:
                        continue
                    for z in bits(second[1]):
                        for w in bits(second[2] & move(second[3], z)):
                            dx = (2*x, 2*y, 2*z, 2*w)
                            start = sum(v for k, v in enumerate(dx) if anchor >> k & 1)
                            moves = tuple((dr, -v if anchor >> k & 1 else v)
                                          for k, (dr, v) in enumerate(zip(rises, dx, strict=True)))
                            points = cube(start, moves)
                            if points:
                                assert centers(points) == {target} and points not in found
                                assert all(fmpz(value(p)).is_prime() for p in points)
                                found[points] = moves
    return found


def viewer_data(choices):
    # Rise 3 or 4 determines the whole four-row projection.
    return [[moves[2][0], p[0][1], *(dx for r, dx in moves)]
            for p, moves in sorted(choices.items(), key=lambda pair: (radius(pair[0]), pair[0]))]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions")
    sites = strip()
    big = large(sites)
    first, second = sorted(big, key=radius)[:2]
    assert len(centers(first)) == 8
    missing = set(ROWS)-centers(first)
    triples = anchored(sites, radius(second)-1, list(combinations(sorted(missing), 3)))
    middle = min(triples, key=radius)
    best = radius(middle)
    assert radius(first) < best and sum(radius(p) == best for p in triples) == 1
    describe({p: moves for p, moves in triples.items() if radius(p) == best})
    pair = sorted(missing-centers(middle))
    assert len(pair) == 2
    ties = anchored(sites, best, [pair])
    assert ties and all((centers(first) | centers(middle) | centers(p)) == set(ROWS) for p in ties)
    describe(ties)
    print("Minimum radius, choices", best, len(ties), digest(ties))
    print("Distinct prime counts", sorted({len(set(first) | set(middle) | set(p)) for p in ties}))
    clean = min((p for p in triples if centers(first).isdisjoint(centers(p))), key=radius)
    assert sum(radius(p) == radius(clean) for p in triples) == 1
    print("Through disjoint threshold", digest([p for p in triples if radius(p) <= radius(clean)]))
    describe({clean: triples[clean]})
    final_row, = missing-centers(clean)
    choices = companions(sites, radius(clean), final_row)
    fixed = set(first) | set(clean)
    assert len(fixed) == 32
    full = {p: moves for p, moves in choices.items() if fixed.isdisjoint(p)}
    for group in choices, full:
        print("Count, digest", len(group), digest(group))
    shortest = min(full, key=radius)
    check(shortest)
    describe({shortest: full[shortest]})
    if sys.argv[1:] == ["--viewer"]:
        print(json.dumps({"split": viewer_data(full), "close": viewer_data(ties)}, separators=(",", ":")))
