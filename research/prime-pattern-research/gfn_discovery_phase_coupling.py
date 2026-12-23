"""Boundary prices for four natural layers with fixed phases and variable radii."""

from bisect import bisect_right
from functools import cache
from itertools import combinations_with_replacement, product

from gfn_discovery_phase_folds import K, LIMIT, Q, biased, weighted
from gfn_discovery_phase_join import HALF, centered, optimal_masks


BASE = 2*HALF
LOW = LIMIT-weighted(Q, BASE)
# Round radii down. The extra cuts tighten the relaxation near skip thresholds.
GRID = (BASE, 1_260_361_249, 1_349_400_000, 1_364_417_256, 1_390_000_000,
        1_410_000_000, LOW, LIMIT-HALF, 1_797_232_160, 1_812_174_369, 2_000_000_000)
MASKS = tuple(product((0, 1), repeat=2))


def frontier(rows):
    """Larger score and smaller radius at every ordered output dominate."""
    best = {}
    for score, *radii in rows:
        key = tuple(radii)
        best[key] = max(score, best.get(key, score))
    keep = []
    for radii, score in sorted(best.items(), key=lambda pair: (-pair[1], pair[0])):
        if not any(all(u <= v for u, v in zip(old, radii, strict=True))
                   for _, *old in keep):
            keep.append((score, *radii))
    return tuple(keep)


@cache
def gate(x, y, mask):
    """Score twelve per skip and one per product above a single product."""
    score = sum(mask)-1
    left = weighted(Q, x) if mask[0] else centered(x)
    right = weighted(Q, y) if mask[1] else centered(y)
    both = left+right
    if sum(mask) == 1:
        plain, paid = (x, y) if mask[1] else (y, x)
        both = min(both, biased(Q, plain, paid, True))
    if not any(mask):
        both = min(both, Q+2*(Q-K))
    assert BASE <= both < LIMIT
    rows = [(score, both)]
    if not mask[0] and x+right < LIMIT:
        rows.append((score+12, x+right))
    if not mask[1] and left+y < LIMIT:
        rows.append((score+12, left+y))
    return tuple((s, GRID[bisect_right(GRID, r)-1]) for s, r in rows)


@cache
def first(mask):
    return frontier((score-4*((x < LOW)+(y < LOW)), radius)
                    for x, y in product((BASE, LOW), repeat=2)
                    for score, radius in gate(x, y, mask))


@cache
def choices(x, y, required):
    return frontier(row for mask in MASKS if sum(mask) >= required
                    for row in gate(x, y, mask))


@cache
def siblings(x, y, both_required):
    """At most one of the two siblings can have zero products."""
    return frontier((i+j, r, s) for (i, a), (j, b) in
                    product(choices(x, y, 1), choices(x, y, both_required))
                    for r, s in ((a, b), (b, a)))


@cache
def final_score(x, y):
    return max(score+8*((r < LOW)+(s < LOW)) for score, r, s in siblings(x, y, False))


def unrestricted():
    """Retain product counts but relax phases to sibling constraints."""
    entries = [(i, x, double) for double in (0, 1) for i, x in first((double, 1))]
    second = frontier((i+j+n, r, s)
                      for (i, x, p), (j, y, q) in combinations_with_replacement(entries, 2)
                      for n, r, s in siblings(x, y, not (p or q)))
    third = frontier((i+j+n+m, a, b, u, v)
                     for (i, x, y), (j, h, k) in combinations_with_replacement(second, 2)
                     for (n, a, b), (m, u, v) in
                     product(siblings(x, h, False), siblings(y, k, False)))
    # Merge radii with identical terminal score against every possible partner.
    classes = {}
    labels = {}
    for x in GRID:
        labels[x] = classes.setdefault(tuple(final_score(x, y) for y in GRID), x)
    reduced = {}
    for score, *row in third:
        key = tuple(labels[x] for x in row)
        reduced[key] = max(reduced.get(key, score), score)
    value = max(i+j+sum(final_score(x, y) for x, y in zip(r, s, strict=True))
                for (r, i), (s, j) in combinations_with_replacement(reduced.items(), 2))
    print("All masks, second / third / terminal states, score",
          len(second), len(third), len(reduced), value)
    return value


def arms(row, index, stride):
    return (row >> index) & 1, (row >> (index+stride)) & 1


@cache
def fixed_siblings(x, y, first_mask, second_mask):
    return frontier((i+j, r, s) for (i, r), (j, s) in
                    product(gate(x, y, first_mask), gate(x, y, second_mask)))


@cache
def fixed_second(w, z, a, b):
    return frontier((i+j+n, r, s) for (i, x), (j, y) in product(first(w), first(z))
                    for n, r, s in fixed_siblings(x, y, a, b))


def parity_scores(parity):
    """Keep scores by the four level-two radii and terminal arm mask."""
    best = {}
    for a, b, c, d in optimal_masks(512, parity):
        sides = [fixed_second(arms(a, i, 4), arms(a, i+2, 4), arms(b, i, 2), arms(b, i+4, 2))
                 for i in (0, 1)]
        top = [(arms(c, i, 1), arms(c, i+2, 1)) for i in (0, 4)]
        for (i, x, y), (j, u, v) in product(*sides):
            for (n, p, q), (m, t, w) in product(fixed_siblings(x, u, *top[0]),
                                                fixed_siblings(y, v, *top[1])):
                key = (p, q, t, w), d
                score = i+j+n+m
                best[key] = max(best.get(key, score), score)
    return best


@cache
def signature(y, word):
    """Last two splits against each possible even input. Even arms are units."""
    return tuple(sum(max(s+8*(r < LOW) for s, r in gate(x, y, (0, (word >> i) & 1)))
                     for i in (0, 1)) for x in GRID)


def minimum_masks():
    even = parity_scores(0)
    odd = parity_scores(1)
    assert all(word == 0 for _, word in even)
    left = {tuple(GRID.index(x) for x in row): i for (row, _), i in even.items()}
    right = {}
    for (row, word), score in odd.items():
        key = tuple(signature(y, (word >> (2*k)) & 3) for k, y in enumerate(row))
        right[key] = max(right.get(key, score), score)
    value = max(i+j+x[p]+y[q]+z[r]+w[s]
                for ((p, q, r, s), i), ((x, y, z, w), j) in product(left.items(), right.items()))
    print("31 products, even / odd / terminal states, score",
          len(left), len(odd), len(right), value)
    return value


def inverse():
    # Twice the three prices after charging adjacent boundaries.
    chain = [999]*3
    for doubles, expected in ((0, (20, 118)), (2, (19, 115))):
        rows = []
        for a, b, c, d in product(range(9), repeat=4):
            if 2*a+b > 16 or 2*b+c > 16 or d > 8-max(doubles, c):
                continue
            skips = a+b+c+d
            incoming, outgoing = (a+1)//2, 8-d
            price = (31 if doubles else 32)+128-2*skips
            rows.append((skips, 6*skips+outgoing-incoming))
            if incoming == 0:
                chain[0] = min(chain[0], 2*price-2*outgoing)
            chain[1] = min(chain[1], 2*price+2*incoming-outgoing)
            chain[2] = min(chain[2], 2*price+incoming)
        maxima = tuple(map(max, zip(*rows, strict=True)))
        assert maxima == expected
        print("Inverse, minimum initial doubles, skips / score", doubles, *maxima)
    assert chain == [254, 244, 242]
    print("Inverse chain with high first entry", sum(chain)//2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable boundary checks")
    assert sorted(GRID) == list(GRID) and 2*BASE >= LIMIT
    assert unrestricted() == 242
    assert minimum_masks() == 215
    inverse()
