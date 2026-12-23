"""Exact dimension, covering and triple collision checks for three field moments."""

from collections import Counter
from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import comb
from operator import xor

import numpy as np

from primitive import divide
from selector_checks import walsh
from theta_decode import Field


def intersecting_limit(n):
    return max(comb(n-2, 2), 3*(n-4)*(n//4))


def physical():
    degree = 23
    q = 1 << degree
    n = q-1
    field = Field(degree)
    assert field.generator() == 2
    orbits = [{e*2**i % n for i in range(degree)} for e in (1, 3, 5)]
    assert len(set.union(*orbits)) == 69
    volume = sum(comb(n, i) for i in range(4))
    assert 2**66 < volume < 2**67
    assert min(r for r in range(67, 70) if r % degree in (0, 1)) == 69
    triples = comb(n, 3)
    failure = Fraction(q**3-498*q**2, 72*triples)
    success = Fraction(2**64+31*intersecting_limit(n), triples)
    assert failure > Fraction(".0833")
    assert success < Fraction(".187518")
    print("radius-three volume, orbit rank", volume, len(set.union(*orbits)))
    print("uniform triples, failure floor, 64-bit success ceiling", float(failure), float(success))


def small_columns():
    """Pack (x,x^3,x^5) from all 31 nonzero elements of GF(32)."""
    powers = [divide(1 << i, 0b100101)[1] for i in range(32)]
    assert powers[31] == 1 and set(powers[:31]) == set(range(1, 32))
    return [sum(powers[i*e % 31] << (5*j) for j, e in enumerate((1, 3, 5)))
            for i in range(31)]


def ordered(columns):
    q = len(columns)+1
    indices = np.arange(q**3)
    lengths = [np.zeros(q**3, dtype=np.int64)]
    lengths[0][0] = 1
    for _ in range(6):
        # Zero is the padding symbol. The other summands can be repeated.
        counts = lengths[-1].copy()
        for column in columns:
            counts += lengths[-1][indices ^ column]
        lengths.append(counts)
    spectrum = walsh(lengths[1])
    squares = Counter(map(int, spectrum[1:]**2))
    assert set(squares) == {0, 2*q, 8*q}
    for i, counts in enumerate(lengths):
        assert counts.sum() == q**i
        assert np.array_equal(walsh(counts), spectrum**i)
    for i in (5, 6):
        rhs = 10*q*lengths[i-2]-16*q**2*lengths[i-4]+q**(i-5)*(q-2)*(q-8)
        assert np.array_equal(lengths[i], rhs)
    assert max(lengths[2][1:]) <= 2
    assert max(lengths[3][1:]) <= 3*q
    assert max(lengths[4][1:]) <= 18*q
    assert max(lengths[5][1:]) <= 31*q**2
    print("nontrivial squared character sums", dict(squares))
    return lengths


def supports(columns, ordered_counts):
    """Independent combinations, with one explicit witness per erased direction."""
    size = len(ordered_counts[0])
    witnesses = {}
    counts = []
    reachable = np.zeros(size, dtype=bool)
    for weight in range(6):
        row = np.zeros(size, dtype=np.int64)
        for support in combinations(columns, weight):
            label = reduce(xor, support, 0)
            witnesses.setdefault(label, support)
            row[label] += 1
        reachable |= row > 0
        assert np.array_equal(ordered_counts[weight] > 0, reachable)
        counts.append(row)
    assert len(witnesses) == size
    assert max(sum(counts[:4])) == 1
    assert all(len(witnesses[c << 10]) == 5 for c in range(1, 32))
    histogram = Counter(map(len, witnesses.values()))
    assert [histogram[i] for i in range(6)] == [1, 31, 465, 4495, 13020, 14756]
    for direction in range(1, size):
        support = witnesses[direction]
        first, second = support[:3], support[3:]
        assert first and len(second) <= 3 and set(first).isdisjoint(second)
        left, right = reduce(xor, first), reduce(xor, second, 0)
        assert left ^ right == direction
        # The representative with the selected pivot zero is unique in each pair.
        pivot = direction & -direction
        if left & pivot:
            left ^= direction
        if right & pivot:
            right ^= direction
        assert left == right
    print("minimum support weights", dict(sorted(histogram.items())))
    print("conflicting projections", size-1)
    return counts


def triple_pairs(columns, counts):
    """Compare actual overlapping triples to the weight-two and weight-four formulas."""
    n = len(columns)
    size = len(counts[0])
    triples = list(combinations(range(n), 3))
    labels = np.array([columns[i] ^ columns[j] ^ columns[k] for i, j, k in triples],
                      dtype=np.int32)
    masks = np.array([sum(1 << i for i in triple) for triple in triples], dtype=np.uint32)
    meeting = np.zeros(size, dtype=np.int64)
    separate = np.zeros(size, dtype=np.int64)
    for start in range(0, len(triples), 32):
        batch = slice(start, start+32)
        differences = labels[batch, None] ^ labels
        common = (masks[batch, None] & masks) != 0
        meeting += np.bincount(differences[common], minlength=size)
        separate += np.bincount(differences[~common], minlength=size)
    assert meeting[0] == len(triples) and separate[0] == 0
    meeting[0] = 0
    assert (meeting+separate).sum() == 2*comb(len(triples), 2)
    assert not np.any((counts[2] > 0) & (counts[4] > 0))
    expected = comb(n-2, 2)*counts[2]+3*(n-4)*counts[4]
    assert np.array_equal(meeting, 2*expected)
    assert max(expected) <= intersecting_limit(n)
    # Add a column to a five-set. A repeated column leaves a four-set,
    # each of which has n-4 such extensions. Every six-set is reached six times.
    indices = np.arange(size)
    extensions = sum(counts[5][indices ^ col] for col in columns)
    sixfold = extensions-(n-4)*counts[4]
    assert np.array_equal(6*separate, 20*sixfold)
    print("unordered triple pairs, meeting, disjoint", int(meeting.sum()//2),
          int(separate.sum()//2))


if __name__ == "__main__":
    physical()
    tags = small_columns()
    rows = ordered(tags)
    triple_pairs(tags, supports(tags, rows))
