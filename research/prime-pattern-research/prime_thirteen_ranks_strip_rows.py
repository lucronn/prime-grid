"""Check the crossing witnesses with local prime tables and neighboring lists."""
from collections import Counter, defaultdict
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys

import numpy as np

STEP = 30_030
ROWS = np.arange(13)
BITS = 1 << ROWS
SETS = np.array([sum(1 << i for i in rows) for n in range(1, 5)
                 for rows in combinations(range(13), n)])
# For a step change of one, a feasible intercept nearest the original
# moves at most 12 places. For unchanged step, just test the neighbors.
DELTAS = np.array([a+b*ROWS for b in (-1, 1) for a in range(-12, 13)]+
                  [-np.ones(13, dtype=int), np.ones(13, dtype=int)])


def table(start):
    low, high = start-5000, start+12*STEP+5000
    odd = bytearray(b"\1")*((high-low)//2+1)
    for p in range(3, isqrt(high)+1, 2):
        # Redundant passes at composite p are harmless.
        first = max(p*p, low+(-low % p))
        if first % 2 == 0:
            first += p
        index = (first-low)//2
        if index < len(odd):
            odd[index::p] = bytes(len(range(index, len(odd), p)))
    return low+2*np.flatnonzero(np.frombuffer(odd, dtype=np.uint8))


def check_subsets(primes, targets, positions, step, radius, by_value):
    line = positions[6]+step*(ROWS-6)
    trials = line+DELTAS
    assert 0 <= trials.min() and trials.max() < len(primes)

    def errors(indices):
        return abs(primes[indices]-targets) if by_value else abs(indices-positions)

    distances = errors(line)
    assert distances.max() == radius
    tight = int((distances == radius) @ BITS)
    allowed = np.unique((errors(trials) <= radius) @ BITS)
    assert 8191 not in allowed
    # A row set needs one maximal error and must exclude every alternative.
    return ((SETS & tight) != 0) & ~np.any((allowed[:, None] & SETS) == SETS, axis=0)


def main(path):
    strips = defaultdict(list)
    for record in Path(path).read_text().splitlines():
        if record.startswith("H "):
            gap, start, *data = map(int, record.split()[1:])
            strips[gap, start].append(data)
    sizes = Counter()
    fourth = set()
    for (gap, start), entries in strips.items():
        primes = table(start)
        assert start % 2 == 1
        for mask, a, b, first, second, rank_error, value_error in entries:
            assert first+6*a == second+6*b and a != b
            values = start+STEP*ROWS+gap*((mask >> ROWS) & 1)
            positions = primes.searchsorted(values)
            assert np.array_equal(primes[positions], values)
            rank = check_subsets(primes, values, positions, a, rank_error, False)
            value = check_subsets(primes, values, positions, b, value_error, True)
            common = SETS[rank & value]
            assert len(common) and any((common & (1 << 6)) == 0)
            sizes[tuple(int(SETS[fit][0]).bit_count() for fit in (rank, value, rank & value))] += 1
            if primes[positions[3]+1] == values[3]+4 and positions[3]+1 == positions[6]-3*a:
                fourth.add(int(values[6]))
            if start == 280_540_567 and gap == 4:
                assert common.tolist() == [sum(1 << i for i in (1, 4, 10, 12))]
                for omit, c, step in [(1, 1, 1537), (4, -4, 1538), (10, -1, 1537), (12, 1, 1538)]:
                    alternative = positions[6]+c+(ROWS-6)*step
                    assert np.flatnonzero(abs(alternative-positions) > 32).tolist() == [omit]
    print("Minimum row counts", sizes)
    print("Centers with a fourth-row successor at +4", sorted(fourth))
    assert sizes == {(3, 3, 3): 217, (3, 3, 4): 17, (4, 3, 4): 2, (3, 4, 4): 2, (4, 4, 4): 4}
    assert fourth == {15_113_803, 280_720_747}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main(sys.argv[1])
