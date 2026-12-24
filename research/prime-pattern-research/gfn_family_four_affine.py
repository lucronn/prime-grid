"""Construct and independently count the 32-symbol affine mask family."""

from collections import Counter
from itertools import combinations

from gfn_family_four_mask_bound import boundary_checks, orbit_models, rotate, split_rules, summarize


def orbit(points):
    # Any lexicographic minimum has a zero, so include only these translations.
    images = [tuple(sorted((x-anchor)*slope % 32 for x in points))
              for slope in range(1, 32, 2) for anchor in points]
    key = min(images)
    return key, images.count(key)


def profile(points, size):
    return Counter(orbit(group) for group in combinations(points, size))


def score(profile):
    # An orbit of size 512/stabilizer covers each member m*stabilizer times.
    return sum(stabilizer*m*m for (_, stabilizer), m in profile.items())


def select():
    choices = {}
    for a, b in combinations(range(1, 16), 2):
        points = (0, 1, 2*a, 2*b)
        key, stabilizer = orbit(points)
        assert stabilizer == 1
        choices.setdefault(key, (a, b))
    bases = list(choices.values())
    assert len(bases) == 35
    counts = {}
    for pair in bases:
        a, b = pair
        points = (0, 1, 2*a, 2*b)
        counts[pair] = profile(points, 2), profile(points, 3)
    # Pair orbits are determined by the two-adic valuation of the difference.
    groups = {}
    for pair, (pairs, _) in counts.items():
        groups.setdefault(tuple(sorted(pairs.items())), []).append(pair)
    best = None
    tested = ties = 0
    for trial in combinations(bases, 4):
        pairs = Counter()
        for pair in trial:
            pairs.update(counts[pair][0])
        value = score(pairs)
        tested += 1
        if best and value > best[0]:
            continue
        triples = Counter()
        for pair in trial:
            triples.update(counts[pair][1])
        candidate = value, score(triples), trial
        if not best or candidate[:2] < best[:2]:
            best, ties = candidate, 1
        elif candidate[:2] == best[:2]:
            ties += 1
    assert tested == 52360
    print("Orbit classes, pair profiles, choices, optimum, ties", len(bases), len(groups), tested, best, ties)
    return best


def seed(word, index):
    byte = word >> (8*(index >> 4)) & 255
    slope = 2*(index & 15)+1
    a = (2*slope*(byte & 15)) & 31
    b = (2*slope*(byte >> 4)) & 31
    return 1 | (1 << slope) | (1 << a) | (1 << b)


def main():
    if not __debug__:
        raise RuntimeError("enable all assertions")
    pair_score, triple_score, bases = select()
    word = sum((a | b << 4) << (8*i) for i, (a, b) in enumerate(bases))
    bank = [seed(word, c) for c in range(64)]
    masks = [rotate(m, k) for m in bank for k in range(32)]
    assert len(set(masks)) == 2048
    print("Packed constant", hex(word))
    for size, optimum in ((2, pair_score), (3, triple_score)):
        frequencies = Counter()
        for mask in masks:
            points = [i for i in range(32) if mask >> i & 1]
            assert len(points) == 4
            frequencies.update(combinations(points, size))
        assert sum(n*n for n in frequencies.values()) == 512*optimum
        print("Order, count histogram", size, sorted(Counter(frequencies.values()).items()))
    boundary_checks(bank)
    rates = orbit_models(bank)
    results = summarize(lambda d: split_rules(d) | rates(d))
    trial = results["insert64"][1]
    print("Fraction saved vs three, ratio vs 64 seeds",
          float(1-trial/results["three"][1]), float(trial)/2.020694)
    print("Gate", trial+1e-12 < min(.8*results["three"][1], 1.04*2.0206935))


if __name__ == "__main__":
    main()
