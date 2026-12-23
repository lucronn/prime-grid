"""How many historical features are even possible on the 4z^4 search grid?"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import comb, prod
from pathlib import Path

import numpy as np

import gfn_discovery_history_support as support


LIVE = "ec6b21b0d6198ca82ab34bc21aa6dfbe4373159a76f505e37976b96b2fabc04c"


def domains():
    ordinary = support.lookup()
    transformed, possible = [], []
    mass = Fraction(1)
    for r, code in zip(support.SMALL, ordinary, strict=True):
        z = np.arange(r*r, dtype=np.int64)
        actual = code[4*z**4 % (r*r)]
        # Count using only the predicted root numbers, then unique lifting.
        roots = ({1: 4, 3: 2, 5: 0, 7: 2}[r%8], 4*int(r%4 == 1), 8*int(r%16 == 1))
        expected = np.zeros(9, dtype=int)
        expected[5] = r
        for j, count in enumerate(roots, 2):
            expected[j] = count*(r-1)
            expected[j+4] = count
        expected[0] = r*r-expected.sum()
        assert expected[0] >= 0 and np.array_equal(np.bincount(actual, minlength=9), expected)
        if r == 3:
            expected[5] = 0
        allowed = expected > 0
        admissible = code[z%3 != 0] if r == 3 else code
        fraction = Fraction(int(allowed[admissible].sum()), len(admissible))
        print("r, target codes, coverage", r, *np.flatnonzero(allowed), str(fraction))
        mass *= fraction
        possible.append(allowed)
        transformed.append(actual)
    sizes = [int(c.sum()) for c in possible]
    print("Local residues, single codes, pair cells, tuples, relative mass",
          sum(map(len, ordinary)), sum(sizes), sum(sizes[a]*sizes[b] for a,b in support.PAIRS),
          prod(sizes), mass, float(mass))
    return ordinary, transformed, possible


def encode(codes):
    # Base 9 fits in 45 bits for fourteen coordinates.
    value = np.zeros(len(codes[0]), dtype=np.int64)
    for code in codes:
        value *= 9
        value += code
    return value


def physical(path, transformed, possible):
    live = np.memmap(path, dtype="<u8", mode="r")
    assert sha256(live).hexdigest() == LIVE and len(live) == 4_093_353
    seen = np.zeros((len(support.PAIRS), 81), dtype=bool)
    words = np.empty(len(live), dtype=np.int64)
    for first in range(0, len(live), support.WIDTH):
        values = live[first:first+support.WIDTH].astype(np.int64)
        codes = [table[values%len(table)] for table in transformed]
        assert all(mask[code].all() for mask, code in zip(possible, codes, strict=True))
        words[first:first+len(values)] = encode(codes)
        for row, (a, b) in zip(seen, support.PAIRS, strict=True):
            row[9*codes[a]+codes[b]] = True
    signatures, counts = np.unique(words, return_counts=True)
    print("Physical bases, pair cells, distinct tuples, maximum occupancy",
          len(live), seen.sum(), len(signatures), counts.max())
    return signatures, counts


def transfer(level, pool, ordinary, possible, physical_words, counts):
    low, high = support.history.WINDOWS[level]
    assert (high-low)//4 == len(pool)
    histogram = np.zeros(15, dtype=np.int64)
    overlap = []
    for offset in range(0, len(pool), support.WIDTH):
        selected = np.flatnonzero(pool[offset:offset+support.WIDTH] & 1)
        bases = low+2+4*(selected+offset)
        codes = [table[bases%len(table)] for table in ordinary]
        feasible = sum(mask[code].astype(np.uint8) for mask, code in
                       zip(possible, codes, strict=True))
        histogram += np.bincount(feasible, minlength=15)
        overlap.append(encode([v[feasible == 14] for v in codes]))
    population = int(histogram.sum())
    pair_mass = sum(int(n)*comb(i, 2) for i, n in enumerate(histogram))
    shared, multiplicity = np.unique(np.concatenate(overlap), return_counts=True)
    assert int(multiplicity.sum()) == histogram[-1]
    both, old, new = np.intersect1d(shared, physical_words, assume_unique=True, return_indices=True)
    print("Level, population, local-compatible bases, mass, compatible pair fraction", level,
          population, histogram[-1], histogram[-1]/population, pair_mass/(91*population))
    print("Crossing tuples, historical rows, physical rows", len(both),
          int(multiplicity[old].sum()), int(counts[new].sum()))
    return new


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("masks", type=Path)
    parser.add_argument("live", type=Path)
    args = parser.parse_args()
    ordinary, transformed, allowed = domains()
    words, counts = physical(args.live, transformed, allowed)
    training, _ = support.prepare(16, Counter())
    test = np.memmap(args.masks, dtype=np.uint8, mode="r")
    assert sha256(test).hexdigest() == support.FROZEN
    left, right = [transfer(n, pool, ordinary, allowed, words, counts)
                   for n, pool in ((16, training), (17, test))]
    joined = np.union1d(left, right)
    print("Physical rows covered by either history level", counts[joined].sum(),
          counts[joined].sum()/counts.sum())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the residue and census checks")
    main()
