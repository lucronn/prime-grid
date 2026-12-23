"""When can a short window of a selection product encode the prime answer?"""
from argparse import ArgumentParser
from hashlib import sha256
from math import prod
from pathlib import Path
from random import Random
from struct import pack
from time import process_time

import numpy as np
from flint import ctx
from gmpy2 import bit_scan1, gcd, powmod

from grid_axis_packed import DEPTH, OFF, choices, multiplier
from grid_axis_strips import END, replay


RECORDS = Path(__file__).with_name("grid_axis_strips.tsv")
LAST = 151_171_000
DIGEST = "809eb69fbf23f25d28f86b24d4e2baa34d73d17ad6cfb792518e8c674ec98e7d"


def records():
    rows = np.loadtxt(RECORDS, dtype=np.int32, skiprows=1)
    data = b"".join(pack("<II", *hit) for hit in rows)
    assert sha256(data).hexdigest() == DIGEST
    assert len(rows) == len(set(rows[:, 1])) == 514
    assert len(set(rows[:, 0])) == 483
    assert rows[470, 0] <= END < rows[471, 0] and rows[-1, 0] <= LAST
    assert set(rows[471:, 1] % 4) == set(range(4))
    return rows


def small_collision():
    depth = 3
    weights = choices(depth, OFF, 48)
    k = 1096
    labels = [multiplier(j, OFF, weights) for j in range(8)]
    values = [1+(t**2 << k) for t in labels]
    assert values[-1] < 1 << (2*k)
    exponent = (labels[0]*labels[-1])**2 << (k-1)
    assert [j for j, n in enumerate(values) if powmod(3, n//2, n) == n-1] == [7]
    products = []
    for side in range(2):
        selected = [n for j, n in enumerate(values) if j.bit_count() % 2 == side]
        full = prod(selected)
        divisor = gcd(full, powmod(3, exponent, full)+1)
        assert divisor == (values[7] if side else 1)
        assert (divisor >> k) % 2**24 == side
        products.append(full)
    assert (products[0]-products[1]) % (1 << (k+150)) == 0
    assert (products[0]-products[1]) % (1 << (k+151)) != 0
    print("Small label widths, common word, two counts", values[0].bit_length(),
          values[-1].bit_length(), hex(int(products[0] >> k) % 2**150), 0, 1)


def progressions():
    # Products of three differences at steps (1,2,4) and (1,3,5).
    rows = []
    for steps in ((1, 2, 4), (1, 3, 5)):
        terms = [sum(d for i, d in enumerate(steps) if j >> i & 1) for j in range(8)]
        assert len(set(terms)) == 8
        for offset in range(13-sum(steps)):
            row = sum(1 << (offset+t) for t in terms)
            rows.append(row)
            for exponent in range(3):
                assert sum((-1)**j.bit_count()*(offset+t)**exponent
                           for j, t in enumerate(terms)) == 0
    answers = [mask for mask in range(1 << 13)
               if all((mask & row).bit_count() % 2 == 0 for row in rows)]
    assert len(answers) == 8 and all((a ^ (a >> 4)) % (1 << 9) == 0 for a in answers)
    assert 12*(473+24*471+472) <= (1 << (DEPTH-1))-1-4*472
    choices_for_step = ((1 << DEPTH)-1)//14
    sparse_limit = (choices_for_step-7*514-1)//4 + 1
    assert sparse_limit == 148_897
    print("Parity equations, local solutions, maximum sparse count", len(rows),
          len(answers), sparse_limit)


def cube_cover(holes):
    """Certify a large untouched face through every surviving position."""
    rng = Random(2310)
    live = np.arange(1 << DEPTH, dtype=np.int32)
    seen = np.zeros(len(live), dtype=bool)
    for turn in range(1, 4097):
        while True:
            coords = rng.sample(range(DEPTH), 8)
            if 49*8+sum(coords) <= 465:
                break
        fixed = sum(1 << i for i in coords)
        projection = holes & fixed
        seen[projection] = True
        # Eliminate j when no hole agrees with j at all fixed coordinates.
        live = live[seen[live & fixed]]
        seen[projection] = False
        if len(live) == len(holes):
            break
    assert np.array_equal(live, np.sort(holes))
    weights = choices(DEPTH, OFF, 48)
    costs = [bit_scan1(on*on-OFF*OFF) for on in weights]
    assert costs == list(range(49, 72))
    guaranteed = sum(costs)-465
    assert guaranteed == 915
    print("Projections, free bits per surviving face, minimum total valuation",
          turn, DEPTH-8, guaranteed)
    for r in (1, 2, 4, 16, 128, 1024):
        fixed = r.bit_length()-1
        assert 15-fixed >= 2
        print("Prime count cap, guaranteed collision bits", r,
              guaranteed-sum(sorted(costs, reverse=True)[:fixed]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("--replay", action="store_true", help="Recompute both divisibility scans")
    args = parser.parse_args()
    ctx.threads = 1
    started = process_time()
    hits = records()
    if args.replay:
        assert np.array_equal(replay(LAST), hits)
    small_collision()
    progressions()
    cube_cover(hits[:, 1])
    print("Single-thread CPU seconds", process_time()-started)
