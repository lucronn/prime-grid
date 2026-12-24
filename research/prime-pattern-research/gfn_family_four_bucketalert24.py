"""Check nonlocal answers with no isolated singleton changes in any one gate."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product


def four_rows():
    """A perfect choice at three independent gates versus the local stop-loss bound."""
    masks = (14582832204271845376, 361793253147696137, 3502111662653743264, 6953636266838)
    answers = {}
    for index, row in enumerate(product(range(4), repeat=3)):
        chosen, = (i for i, mask in enumerate(masks) if mask >> index & 1)
        assert chosen not in row
        answers[row] = chosen
    for axis in range(3):
        for x, y in product(range(4), repeat=2):
            line = [x, y]
            line.insert(axis, 0)
            counts = Counter()
            for z in range(4):
                line[axis] = z
                counts[answers[tuple(line)]] += 1
            assert set(counts.values()) <= {2, 4}
    # At tau=1/2 only three unit multipliers contribute a positive excess.
    local_bound = F(1, 2)+4*F(1, 2)**4
    assert local_bound == F(3, 4)
    print("Four rows, verified answers, local-only ceiling", len(answers), local_bound)


def bucket_check():
    # Rows 0..3 are eligible. Symbols 4..8 are padding rows with real singleton strikes.
    active = ((0, 1, 2, 3, 4, 5), (1, 2, 3, 5, 6, 7, 8), (0, 1, 3, 4, 8))
    remnant = (F(1, 3), F(1), F(3, 4), F(1, 2))
    modulus = min(map(len, active))
    buckets = 2
    assert modulus > 2*buckets
    gates = [tuple((i,) for i in a)+((), a[:2]) for a in active]

    def response(outcomes, shift):
        occupied = {i for group in outcomes for i in group}
        free = [i for i in range(4) if i not in occupied]
        best = max(free, key=remnant.__getitem__, default=None)
        mass = sum(a.index(hit[0]) for a, hit in zip(active, outcomes, strict=True)
                   if len(hit) == 1)
        residue = (mass+shift) % modulus
        if residue < 2*buckets:
            answer = residue//2
        else:
            answer = best//2 if best is not None else 0
        available = [i for i in free if i//2 == answer]
        guaranteed = max((remnant[i] for i in available), default=F(0))
        return answer, guaranteed, remnant[best] if best is not None else F(0)

    checks = 0
    for axis, alphabet in enumerate(active):
        for rest in product(*gates[:axis], *gates[axis+1:]):
            for shift in range(modulus):
                counts = Counter(response(rest[:axis]+((i,),)+rest[axis:], shift)[0]
                                 for i in alphabet)
                assert all(counts[b] >= 2 for b in range(buckets))
                checks += 1
    records = 0
    for outcomes in product(*gates):
        values = [response(outcomes, u) for u in range(modulus)]
        assert sum(v for _, v, _ in values) >= (modulus-2*buckets)*values[0][2]
        records += 1
    print("Heterogeneous slice checks and pointwise shift guarantees", checks, records)


def illustrative():
    alphabet = 1_637_341
    eligible = 2_270_713
    for k in (16, 18, 1287):
        buckets = (eligible+k-1)//k
        retained = 1-F(2*buckets, alphabet)
        print("Attempts, buckets, minimum retained fraction, threshold for half",
              k, buckets, float(retained), float(1/(2*retained)))


def raw_kernel_check():
    """Optional census on every original address, before any exclusions."""
    import numpy as np
    from gfn_family_four_even import axes

    def odd_kernel(factors):
        kernel = 1
        for p, power in Counter(factors).items():
            if p != 2 and power % 2:
                kernel *= p
        return kernel

    left, right = (np.array([odd_kernel(factors) for factors in axis.values()], dtype="<u8")
                   for axis in axes())
    table = np.empty((len(left), len(right)), dtype="<u8")
    for start in range(0, len(left), 64):
        column = left[start:start+64, None]
        common = np.gcd(column, right)
        table[start:start+64] = (column//common)*(right//common)
    values = table.ravel()
    values.sort()
    assert sha256(values).hexdigest() == "d4e269f97b4e34f11acb550448bece2b6e3b27458f8f85db8605fed3fb9fcdd1"
    counts = np.diff(np.flatnonzero(values[1:] != values[:-1])+1, prepend=0, append=len(values))
    assert (len(values), len(counts), counts.max(), counts@counts) == (7155625, 4575677, 694, 32714699)
    print("Raw ordered kernel coincidence charge", float(F(int(counts@counts), 4093353**2)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--raw", action="store_true")
    options = cli.parse_args()
    four_rows()
    bucket_check()
    illustrative()
    if options.raw:
        raw_kernel_check()
