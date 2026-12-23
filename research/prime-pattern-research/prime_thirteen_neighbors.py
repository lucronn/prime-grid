"""Cover the original 13 rows by two shifted prime columns, signed or mirrored."""
from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
from pathlib import Path

import numpy as np

from prime_line_13 import GAP, START, least_factor
from prime_thirteen import SIZE, RESIDUES, prime_grid
from structure import primes_through

FULL = (1 << 13) - 1
CUT = primes_through(719)
HALF = GAP // 2 - 1
LONG = START - 1
SAVED = (START, GAP)


def windows():
    lines = {}
    with Path(__file__).with_name("prime_thirteen.csv").open() as stream:
        for run, row in enumerate(DictReader(stream)):
            n, first, step, last = map(int, row.values())
            assert last == first + (n - 1)*step and step % GAP == 0
            for i in range(n-12):
                key = first+i*step, step
                assert key not in lines
                lines[key] = run
    assert len(lines) == 596 and len(set(lines.values())) == 494
    return lines


def local_pixels(packed, starts, width):
    """Expand only the pieces of the wheel rows that the crops touch."""
    pixels = np.zeros((len(starts), width), dtype=bool)
    base = np.asarray(starts) // GAP
    origin = starts[0] % GAP
    for k in range((origin+width-1)//GAP + 1):
        positions = RESIDUES + k*GAP - origin
        keep = (0 <= positions) & (positions < width)
        data = np.unpackbits(packed[base+k], axis=1, bitorder="little")
        pixels[:, positions[keep]] = data[:, keep]
    # Small primes themselves are absent from the viewer wheel.
    for row, start in enumerate(starts):
        if start <= 13:
            for p in CUT[:6]:
                if start <= p < start+width:
                    pixels[row, p-start] = True
    return pixels


def cross_off(pixels, starts, primes):
    for row, start in zip(pixels, starts, strict=True):
        if start == 1:
            row[0] = False
        for p in primes:
            first = max(p*p-start, -start % p)
            row[first::p] = False


def bands(rows, radius):
    """Bit i records whether row i survives at the given signed shift."""
    result = np.zeros(rows.shape[1], dtype=np.uint16)
    for row in reversed(rows):
        result <<= 1
        result |= row
    assert result[radius] == FULL
    return result[radius-1::-1], result[radius+1:]


def covers(left, right, valid):
    hits = np.flatnonzero(((left | right) == FULL) & valid)
    return hits, int(np.bitwise_count(left[hits] & right[hits]).sum()) + 13*len(hits)


def two_shifts(left, right):
    """Each mask needs a partner containing its complement, possibly larger."""
    distances = np.arange(1, len(left)+1, dtype=np.int32)
    best = np.full(FULL+1, len(left)+1, dtype=np.int32)
    for column in (left, right):
        np.minimum.at(best, column, distances)
    exact = best.copy()
    for bit in range(13):
        halves = best.reshape(-1, 2, 1 << bit)
        np.minimum(halves[:, 0], halves[:, 1], out=halves[:, 0])
    radius = int(np.maximum(exact, best[::-1]).min())
    return radius if radius <= len(left) else 0


def minimizing_pairs(left, right, radius):
    # One of the two bands touches the outer edge of every smallest crop.
    if not radius:
        return []
    masks = {s*d: int(side[d-1]) for d in range(1, radius+1)
             for s, side in [(-1, left), (1, right)] if side[d-1]}
    pairs = set()
    for edge in (-radius, radius):
        if edge not in masks:
            continue
        for x in masks:
            if x != edge and masks[edge] | masks[x] == FULL:
                a, b = sorted((x, edge))
                pairs.add((a, b, masks[a], masks[b]))
    return sorted(pairs)


def verified(a, step, x, mask):
    for i in range(13):
        n = a+i*step+x
        assert n >= 1 and (n > 1 and least_factor(n) == n) == bool(mask & (1 << i))


def scan(packed, a, step, records, extended=False):
    radius = LONG if extended else min(HALF, a-1, SIZE-a-12*step)
    # The wider scan uses a single contiguous strip and thirteen overlapping views.
    starts = [a-radius] if extended else [a+i*step-radius for i in range(13)]
    width = 2*radius+1 + (12*step if extended else 0)
    valid = np.ones(radius, dtype=bool)
    if extended:
        for i in range(1, 13):
            valid[i*step-1] = valid[i*step//2-1] = False

    def crop(pixels):
        if extended:
            return np.lib.stride_tricks.sliding_window_view(pixels[0], 2*radius+1)[::step]
        return pixels

    wheel = np.arange(min(step, radius), dtype=np.int64)+1
    coprime = (np.gcd(a-wheel, step) == 1) & (np.gcd(a+wheel, step) == 1)
    coprime = np.resize(coprime, radius)
    tally = [int(valid.sum()), int(np.count_nonzero(valid & coprime))]
    screen = np.ones((len(starts), width), dtype=bool)
    for primes in (CUT[:6], CUT[6:]):
        cross_off(screen, starts, primes)
        hits, cells = covers(*bands(crop(screen), radius), valid)
        tally.extend([len(hits), cells])
    grid = local_pixels(packed, starts, width)
    assert not np.any(grid & ~screen)
    rows = crop(grid)
    left, right = bands(rows, radius)
    hits, cells = covers(left, right, valid)
    tally.extend([len(hits), cells])
    records.append(("X" if extended else "S", a, step, *tally))
    for k in hits.tolist():
        d, l, r = k+1, int(left[k]), int(right[k])
        verified(a, step, -d, l)
        verified(a, step, d, r)
        records.append(("E" if extended else "H", a, step, d, l, r))
    if extended:
        return
    sides = rows[:, radius-1::-1], rows[:, radius+1:]
    assert all(x.any(axis=1).all() for x in sides)
    gaps = np.stack([x.argmax(axis=1)+1 for x in sides])
    near = gaps.min(axis=0)
    pair = two_shifts(left, right)
    score = np.bitwise_count(left | right)
    records.append(("W", a, step, int(near.max()), int(gaps.max()),
                    int((near <= 6).sum()), pair, int(score.max())))
    if (a, step) == SAVED or pair == 22:
        for x, y, l, r in minimizing_pairs(left, right, pair):
            verified(a, step, x, l)
            verified(a, step, y, r)
            records.append(("P", a, step, x, y, l, r))
    if (a, step) == SAVED:
        for i, (lo, hi) in enumerate(gaps.T.tolist()):
            records.append(("N", a+i*step, lo, hi))
        print("Original symmetric scores", sorted(Counter(score.tolist()).items()))
        print("First at each score", [(s, int(np.argmax(score == s))+1)
                                       for s in range(1, 14) if (score == s).any()])


def report(records, lines):
    near = {(a, d): values for kind, a, d, *values in records if kind == "W"}
    assert set(near) == set(lines)
    for j, (name, sign) in enumerate([("one", 1), ("both", 1), ("within six", -1),
                                      ("signed pair", 1), ("symmetric", -1)]):
        scores = {key: sign*v[j] for key, v in near.items() if j != 3 or v[j]}
        leader = min(scores.values())
        winners = sorted(key for key, v in scores.items() if v == leader)
        saved = scores.get(SAVED, HALF+1)
        print(name, "leader, ties, first", sign*leader, len(winners), winners[:3],
              "saved, better, equal", near[SAVED][j], sum(v < saved for v in scores.values()),
              sum(v == saved for v in scores.values()), "windows in range", len(scores))
    for group in ("S", "H", "X", "E"):
        items = [r[1:] for r in records if r[0] == group]
        if group in ("S", "X"):
            print(group, "all distances, coprime, cut counts and cells",
                  np.sum([v[2:] for v in items], axis=0).tolist())
        else:
            hit_lines = set((a, step) for a, step, *_ in items)
            print(group, "events, windows, runs", len(items), len(hit_lines),
                  len({lines[key] for key in hit_lines}))
            print("By overlap", sorted(Counter((l & r).bit_count()
                                               for a, step, d, l, r in items).items()))
            print("First events", sorted((d, a, step, l, r) for a, step, d, l, r in items)[:6])
    print("Saved", [r for r in records if r[0] == "N" or
                    (r[1:3] == SAVED and r[0] != "E")][:38])


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("results", type=Path, help="write detailed rows for independent replay")
    args = cli.parse_args()
    lines = windows()
    base, packed = prime_grid(1, SIZE)
    assert base == 0
    records = []
    for a, step in sorted(lines):
        scan(packed, a, step, records)
    scan(packed, *SAVED, records, extended=True)
    report(records, lines)
    args.results.write_text("".join(" ".join(map(str, r))+"\n" for r in sorted(records)))


if __name__ == "__main__":
    main()
