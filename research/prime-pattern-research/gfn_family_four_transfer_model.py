"""Separate small-prime protection from cross-power prediction on the open panels."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from pathlib import Path

import numpy as np

from gfn_family_four_even import screen as target32
from gfn_family_four_transfer import compare, digest, member
from gfn_family_four_transfer_reverse import intervals
from gfn_family_four_yield import PRIMES, REFERENCE, load, residue_table, screen

SPECIAL = (17, 97)
GRID = "1eb7061e0ec3f78f200af1536a65d068694d5a2318a3f3c27a7904c85100ab81"
STRIPS = "4421f7fb9c26cc1a4ad1d6c064c78c6e423fd402bf2dff7415d959c516145073"


def joint_mask(q):
    return residue_table(2, q) & residue_table(4, q)


def profile(name, rows, frozen=None):
    rest = rows
    for q in PRIMES:
        if q % 16 == 1 and q not in SPECIAL:
            rest = rest[joint_mask(q)[rest % q]]
    print(name, "input, excluding 17 and 97, rate", len(rows), len(rest), len(rest)/len(rows))
    final = None
    for order in (SPECIAL, SPECIAL[::-1]):
        z = rest
        for q in order:
            table = joint_mask(q)
            assert table[0] and all(table[i] == all(pow(4*i**4, k, q) != q-1 for k in (2, 4))
                                    for i in range(q))
            residues = z % q
            zeros = int(np.count_nonzero(residues == 0))
            keep = table[residues]
            active = len(z)-zeros
            hits = len(z)-int(keep.sum())
            uniform = 1-active/len(z)*np.count_nonzero(~table)/(q-1)
            print("q, inputs, zeros, hits, unit loss, pass, predicted with uniform units",
                  q, len(z), zeros, hits, hits/active, keep.mean(), uniform)
            z = z[keep]
        if final is not None:
            assert np.array_equal(final, z)
        final = z
    if frozen is not None:
        assert digest(final) == frozen
    print("Joint, digest, fraction", len(final), digest(final), len(final)/len(rows))
    return len(rest)/len(rows), len(final)/len(rows)


def counts(n, q, units):
    """Enumerate the lower-power status and target outcome for every allowed residue."""
    assert (q-1) % (8*n) == 0
    by_status = Counter()
    alive = Counter()
    powers = [1 << i for i in range(n.bit_length())]
    for z in range(int(units), q):
        bad = [k for k in powers if pow(4*z**4, k, q) == q-1]
        assert len(bad) <= 1
        status = bad[0] if bad and bad[0] < n else 0
        by_status[status] += 1
        if n not in bad:
            alive[status] += 1
    assert all(by_status[k] == alive[k] == 4*k for k in powers[:-1])
    assert by_status[0]-alive[0] == 4*n
    return by_status, alive


def exhaust(n, primes, units):
    census = [counts(n, q, units) for q in primes]
    size = prod(q-int(units) for q in primes)
    successes = prod(q-int(units)-4*n for q in primes)
    a, b = 4*(n-1), 4*n
    floor = prod(1-F(a*b, (m-a)*(m-b)) for m in (q-int(units) for q in primes))
    cells = []
    for pair in product(*[table for table, _ in census]):
        pairs = list(zip(census, pair, strict=True))
        count = prod(table[k] for (table, _), k in pairs)
        hits = prod(alive[k] for (_, alive), k in pairs)
        cells.append((count, hits))
    assert sum(c for c, _ in cells) == size and sum(h for _, h in cells) == successes
    assert min(F(h*size, c*successes) for c, h in cells) == floor
    tight = 0
    for mask in range(1, 1 << len(cells)):
        chosen = [cell for i, cell in enumerate(cells) if mask & (1 << i)]
        count = sum(c for c, _ in chosen)
        hits = sum(h for _, h in chosen)
        ratio = F(hits*size, count*successes)
        upper = 1+(1-floor)*F(size-count, count)
        assert floor <= ratio <= upper
        if count < size and ratio == upper:
            tight += 1
    assert tight == 1
    print("Power, units only, combinations, survivors, minimum ratio, masks",
          n, units, size, successes, floor, (1 << len(cells))-1)


def bound():
    for units in (False, True):
        exhaust(2, (17, 97), units)
        exhaust(4, (97, 193), units)
    n = 1 << 21
    first = (1 << 40)//(8*n)
    wheel = 3*5*7*11
    usable = sum(gcd(8*n*t+1, wheel) == 1 for t in range(first, first+wheel))
    assert first == 65536 and usable == 480
    # At most 480 terms per block. Bound each by the first and telescope.
    ceiling = F(usable, 4*wheel)/(first-F(1+wheel, 2))
    fraction = F(1_548_532, 4_093_353)
    print("Lower-side deficit ppm", float(10**6*ceiling))
    for quota in (fraction, F(1, 20), F(1, 100)):
        excess = ceiling*(1-quota)/quota
        print("Quota, maximum modeled survival gain ppm", float(quota), float(10**6*excess))


def target_check(live):
    """Score the whole 32-bit starting pool, including all later losses."""
    initial = target32()
    alive = member(initial, live)
    assert np.array_equal(initial[alive], live)
    multiples = initial % 17 == 0
    assert np.count_nonzero(alive & ~multiples) == 3_091_001
    print("Multiples of 17 at 32 and 40 bits", multiples.sum(), (alive & multiples).sum())
    protected = multiples | (initial % 97 == 0)
    print("Target, multiples of 17 or 97")
    compare(initial, protected, alive, alive, 20261223813)
    reduced = screen(screen(initial, 2)[14], 4)[14]
    pilot = member(initial, reduced)
    assert digest(initial[alive & pilot]) == "9557e7be6d464b8ac5bde44c1aae70e0361b62dd373e4f7e6477ea5ffda5d159"
    print("Target, both reduced filters")
    compare(initial, pilot, alive, alive, 20261223814)


def run(path):
    live = load(path, "<u8", REFERENCE[40][2])
    sample = profile("Sample", live[::8], GRID)
    fresh = profile("External", intervals(), STRIPS)
    whole = profile("Entire grid", live)
    for label, pair in (("sample", sample), ("whole", whole)):
        ratio = pair[1]/fresh[1]
        other = pair[0]/fresh[0]
        print(label, "joint, rest, 17 and 97 ratios", ratio, other, ratio/other)
    bound()
    target_check(live)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable model and residue checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("live", type=Path)
    run(parser.parse_args().live)
