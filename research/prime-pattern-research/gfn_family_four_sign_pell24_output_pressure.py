"""Divisibility conditions for unshifted rational Pell tail spaces with no axis.

Rows of the skew matrix of complementary minors span the annihilator.
Absence of coordinate axes therefore supplies, at each slot, a nonzero
coefficient of a four-slot primitive normal. The full-support census in
gfn_family_four_sign_pell24_output_spaces.py bounds these entries by four.
This test applies when the target lies in the rational space.
"""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations, product
from math import gcd, lcm

from gfn_family_four_sign_pell24_output_shared_types import FIELDS, TAILS


LIMIT = 2615


def steps(field, pivot):
    """Private denominator D must divide lambda_i times an integer in ±1..4."""
    denominators = [Fraction(t-pivot, t-field).denominator for t in TAILS]
    result = []
    for i, d in enumerate(denominators):
        other = lcm(*(denominators[:i]+denominators[i+1:]))
        private = d//gcd(d, other)
        result.append(private//gcd(private, 12))
    return tuple(result)


def minimal(group):
    """Discard a mask if a componentwise divisor covers all its multiples."""
    active = [(1,)*6]
    for f in group:
        choices = {steps(FIELDS[f], pivot) for pivot in TAILS}
        merged = {tuple(lcm(a, b) for a, b in zip(previous, row, strict=True))
                  for previous in active for row in choices}
        active = []
        for mask in sorted(merged, key=sum):
            if sum(mask) > LIMIT:
                break
            if not any(all(a % b == 0 for a, b in zip(mask, kept, strict=True)) for kept in active):
                active.append(mask)
    return sorted(active)


def masks(size):
    for group in combinations(range(5), size):
        key = sum(1 << f for f in group)
        reduced = minimal(group)
        # Check the incremental pruning against every original pivot tuple.
        options = [[steps(FIELDS[f], h) for h in TAILS] for f in group]
        original = {tuple(lcm(*column) for column in zip(*rows, strict=True))
                    for rows in product(*options)}
        assert set(reduced) <= original
        for row in original:
            if sum(row) <= LIMIT:
                assert any(all(x % y == 0 for x, y in zip(row, mask, strict=True))
                           for mask in reduced)
        for mask in reduced:
            yield key, mask


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable arithmetic checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--triples", action="store_true", help="emit masks for three fields")
    args = parser.parse_args()
    for key, mask in masks(3 if args.triples else 4):
        print(key, *mask)
