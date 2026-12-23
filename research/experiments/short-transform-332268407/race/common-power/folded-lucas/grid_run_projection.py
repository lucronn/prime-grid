"""Find four consecutive overlaps in the rising 2310-shifted band and retest the spacings."""
from hashlib import sha256
from math import isqrt

import numpy as np
from flint import fmpz

from grid_strip_holdout import CUTOFF, Score, small_primes
from mersenne_grid_selection import DIGEST, GRID, LAST, WIDTH, pixels
from proth_interval_archive import PAIRS_SHA, build, save, survivors, tiles
from proth_binary_interval import COUNT, LIMIT

GAP = 2310
STEP = WIDTH - 1
ROW_GAPS = (240 * WIDTH, 16170 * WIDTH)
SPACINGS = (GAP, 30030, *ROW_GAPS, 223092870)


def four_runs():
    """Count each aligned pair once, cropping at both edges of the upper half."""
    assert sha256(GRID.read_bytes()).hexdigest() == DIGEST
    counts = np.zeros(4, np.int64)
    firsts = []
    tail = np.zeros((3, WIDTH - GAP), dtype=bool)
    for top, rows in pixels():
        if top >= WIDTH // 2 + 1:
            break
        if top + len(rows) > WIDTH // 2:
            rows[-1, WIDTH // 2:] = False
        pairs = rows[:, GAP:] & rows[:, :-GAP]
        stack = np.vstack((tail, pairs))
        tail = pairs[-3:]
        run = pairs.copy()
        counts[0] += run.sum()
        for depth in range(1, 4):
            run = run[:, :-1] & stack[3-depth:3-depth+len(rows), depth:]
            counts[depth] += run.sum()
        y, x = np.nonzero(run)
        firsts.extend((LAST - (top + y) * WIDTH - x - GAP).tolist())
    # n is the lower left of the shifted line. Each line moves up and right.
    octets = np.asarray(firsts)[:, None] + np.array(
        [a + i * STEP for a in (0, GAP) for i in range(4)])
    assert all(fmpz(q).is_prime() for q in octets.flatten().tolist())
    assert (octets > 5).all() and ((octets % 5) != 0).all()
    assert counts.tolist() == [6484036, 236363, 6746, 112]
    assert np.all(octets[:, 0] % 5 == 1) and STEP % 5 == 1 and GAP % 5 == 0
    assert len(np.unique(octets)) == 896
    print("Rising paired runs of lengths 1 to 4", counts, "distinct primes", len(np.unique(octets)))
    return octets


def associate(octets, pairs):
    """Look for members which actually divide a full-size Proth candidate."""
    assert sha256(pairs).hexdigest() == PAIRS_SHA
    q, j = pairs[::-1, 1], pairs[::-1, 0]
    pos = q.searchsorted(octets)
    selected = (pos < len(q)) & (q[pos.clip(max=len(q)-1)] == octets)
    print("Octets with factors", selected.any(axis=1).sum(), "total factors", selected.sum())
    for k in np.argsort(-selected.sum(axis=1))[:3]:
        print("Octet", octets[k].tolist(), "labels", j[pos[k, selected[k]]].tolist(),
              "factors", octets[k, selected[k]].tolist())
    assert len(set(j[pos[selected]])) == 33
    # Compare to nearby grid primes of the same color, matching the q-dependence
    # of the chance that a residue lands in our fixed interval.
    def histogram(values):
        bins = 2 * (values >> 18) + (values % 6 == 1)
        return np.bincount(bins, minlength=2 * (1 + (LAST >> 18)))

    groups = sum(histogram(tile) for tile in tiles())
    marks = histogram(octets[octets > LIMIT])
    matched = histogram(octets[selected])
    score = Score()
    score.add(groups, marks, histogram(q), matched)
    score.report("Four aligned pairs vs matched grid primes")


ODDS = 1 << 24
START = 4_000_000_001
PRIMES = tuple(small_primes(isqrt(START + 2 * ODDS + 2 * max(SPACINGS))))


def odd_flags(low, count):
    """Primality and small-prime eligibility, odd integers low through low+2(count-1)."""
    assert low % 2 and low > PRIMES[-1]
    flags = np.ones(count, dtype=bool)
    for p in PRIMES[1:]:
        flags[(-low * ((p + 1) // 2)) % p::p] = False
        if p == CUTOFF:
            early = flags.copy()
    return flags, early


def paired_sieve(low, high):
    """Reject an entire start whenever any of the eight pixels has a small divisor."""
    assert low > CUTOFF and low % 10 == 1
    last_start = high - 3 * STEP - GAP
    live = np.ones((last_start - low) // 10 + 1, dtype=bool)
    offsets = [gap + i * STEP for gap in (0, GAP) for i in range(4)]
    for p in small_primes(CUTOFF):
        if p in (2, 5):
            continue
        inverse = pow(10, -1, p)
        for offset in {d % p for d in offsets}:
            first = -(low + offset) * inverse % p
            live[first::p] = False
    n = low + 10 * np.flatnonzero(live)
    x = (high - n) % WIDTH
    possible = n[(x >= GAP) & (x + 3 < WIDTH)].tolist()
    found = [a for a in possible if all(fmpz(a + d).is_prime() for d in offsets)]
    return possible, found


def repeat_grid():
    """Independent grid translated two billion integers. Keep the same edge clipping."""
    high = 2_000_000_000 + LAST
    last_start = high - 3 * STEP - GAP
    stride = 10_000_000
    raw, controlled = Score(), Score()
    found = []
    tested = []
    for low in range(2_000_000_001, last_start + 1, stride):
        # All four primes are odd. The four residues mod 5 must start at 1.
        starts = np.arange(low, min(low + stride, last_start + 1), 10)
        x = (high - starts) % WIDTH
        starts = starts[(x >= GAP) & (x + 3 < WIDTH)]
        count = (int(starts[-1]) + 3 * STEP + GAP - low) // 2 + 1
        flags, early = odd_flags(low, count)
        eligible = np.ones(len(starts), dtype=bool)
        runs = []
        for gap in (0, GAP):
            hit = np.ones_like(eligible)
            for k in range(4):
                pos = (starts + gap + k * STEP - low) // 2
                hit &= flags[pos]
                eligible &= early[pos]
            runs.append(hit)
        a, b = runs
        n = starts[a & b]
        found.extend(n.tolist())
        tested.extend(starts[eligible].tolist())
        raw.add(np.int64(len(a)), a.sum(), b.sum(), np.int64(len(n)))
        controlled.add(eligible.sum(), (a & eligible).sum(), (b & eligible).sum(), np.int64(len(n)))
    # The first three rows cannot fit an up-right run. The final row ends at center.
    center = WIDTH // 2
    slots = (center - 3) * (WIDTH - 3 - GAP) + center + 1 - GAP
    possible, checked = paired_sieve(2_000_000_001, high)
    assert possible == tested and checked == found
    assert (len(possible), len(found)) == (19114, 44)
    print("Geometrically possible, checked, matched", slots, len(possible), len(checked))
    raw.report("Fresh grid, last digit 1")
    controlled.report("Fresh grid, screened")
    print("First fresh octet starts", found[:4])


def blocks(mask):
    return mask.reshape(-1, 1 << 16).sum(axis=1, dtype=np.int64)


def forecast():
    """Does an aligned pair predict a third prime on a new range of odd starts?"""
    a, first = odd_flags(START, ODDS)
    for gap in SPACINGS:
        b, second = odd_flags(START + gap, ODDS)
        c, third = odd_flags(START + 2 * gap, ODDS)
        pair = a & b
        hits = blocks(pair & c)
        eligible = first & second & third
        assert np.all(eligible[pair & c])
        raw, controlled = Score(), Score()
        raw.add(np.full(len(hits), 1 << 16), blocks(pair), blocks(c), hits)
        controlled.add(blocks(eligible), blocks(pair & eligible), blocks(c & eligible), hits)
        raw.report(str(gap) + " odd")
        controlled.report(str(gap) + " screened")


def labels():
    """Test a visual triplet at A_j as a predictor of passing the actual sieve."""
    passes = survivors()
    assert len(passes) == COUNT
    primes = np.ones(LIMIT // 2 + 1, dtype=bool)
    primes[0] = False
    for p in small_primes(isqrt(LIMIT)):
        if p != 2:
            primes[p*p//2::p] = False
    amber = primes[2::3]
    for gap in (GAP, 30030, ROW_GAPS[0]):
        distance = gap // 6
        triple = amber[:-2*distance] & amber[distance:-distance] & amber[2*distance:]
        chosen = passes[distance:-distance]
        print("Label gap, triplets, passes, relative survival", gap, triple.sum(),
              chosen[triple].sum(), chosen[triple].mean() / chosen.mean())


if __name__ == "__main__":
    matches, data = build()
    save(data)
    associate(four_runs(), matches)
    repeat_grid()
    forecast()
    labels()
