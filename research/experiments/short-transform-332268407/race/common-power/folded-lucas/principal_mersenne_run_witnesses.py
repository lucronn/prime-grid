"""Check a provably nonzero contribution for each archived q=22p+1 exclusion."""

from collections import Counter
from hashlib import sha256

import numpy as np

from principal_mersenne_runs import quarter_bit, word
from principal_triangular_rotations import ADDITIONS, FINAL, decisions, previous, remove_verified


def main():
    prior = previous()
    hits = np.array(sorted(decisions()), dtype="<u4")
    rows = np.searchsorted(prior, hits)
    fresh = hits[prior[rows.clip(max=len(prior)-1)] == hits]
    assert sha256(fresh).hexdigest() == ADDITIONS
    assert sha256(remove_verified(prior, fresh)).hexdigest() == FINAL

    lengths = Counter()
    gaps = Counter()
    for p in map(int, fresh):
        q = 22*p+1
        assert q % 8 == 7
        # Multiplicity exactly one, independently of the unresolved cofactor.
        y = pow(2, p, q*q)
        assert y != 1 and y % q == 1
        w = ((q+1) & -(q+1)).bit_length()-1
        column = word(q, 1, w+1)
        discrepancy = column ^ ((2 << w)-2)
        assert discrepancy == 1 << w
        changes = (column ^ (column >> 2)) & ((1 << (w-1))-2)
        assert changes == 1 << (w-2)
        lengths[w-2] += 1
        # Use the same fixed collection j=2,...,64 for every exponent.
        j = next((j for j in range(2, 65) if not quarter_bit(q, j)), None)
        assert j is not None
        gaps[j] += 1
    print("first distinguishing third positions", sorted(gaps.items()))
    print("triple cases cumulative ≤ 8, ≤ 16, ≤ 32, ≤ 64",
          *(sum(c for gap, c in gaps.items() if gap <= j) for j in (8, 16, 32, 64)))
    print("length and nonzero columns", sorted(lengths.items()))
    print("cases, cumulative ≤ 4, ≤ 8, ≤ 16", len(fresh),
          *(sum(c for length, c in lengths.items() if length <= top) for top in (4, 8, 16)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for verification")
    main()
