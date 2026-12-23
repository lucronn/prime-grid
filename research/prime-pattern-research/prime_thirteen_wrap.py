"""Census all wrapped line sums in the minimum-radius tables of thirteen."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from math import comb
from pathlib import Path

import numpy as np

from prime_thirteen_arcs_replay import CENTER, ROWS, divisor
from prime_thirteen_bows_compare import layouts

DIRECTIONS = [(s, b) for s in range(1, 7) for b in ROWS]
PRIMARY = DIRECTIONS.index((1, 0))
EXTRA = [d for d in DIRECTIONS if d != (1, 0)]
RADIUS = 7020
N = 123283


def offsets():
    # Divide by six throughout. All distances are multiples of six and
    # the sum over any line is small enough for a signed 16-bit integer.
    values = np.asarray(list(layouts()), dtype=np.int16)
    assert values.shape == (N, 6, 13)
    assert np.all(values % 6 == 0) and 0 < values.min() <= values.max() == RADIUS
    return values // 6


def sums(curves):
    # Relative to 13 times the central prime, in units of six.
    columns = curves.sum(axis=2, dtype=np.int16)
    wrapped = np.zeros((len(DIRECTIONS), N), dtype=np.int16)
    for idx, (s, b) in enumerate(DIRECTIONS):
        inverse = pow(s, -1, 13)
        for j in range(1, 7):
            right = ((j-b)*inverse + 6) % 13
            left = ((-j-b)*inverse + 6) % 13
            wrapped[idx] += curves[:, j-1, right] - curves[:, j-1, left]
    # For signed deviations from the row centers the horizontal sums
    # vanish, and the other line sums occur in opposite pairs.
    def energy(a):
        return np.einsum("ij,ij->i", a, a, dtype=np.int64)
    assert np.array_equal(energy(columns)+energy(wrapped.T),
                          13*energy(curves.reshape(N, -1)))
    known = np.column_stack((columns, wrapped[PRIMARY]))
    assert np.all(known % 13 == 0)
    extras = np.delete(wrapped, PRIMARY, axis=0).T.copy()
    return known, extras


def summarize(counts):
    sizes, freq = np.unique(counts, return_counts=True)
    print("Classes, largest, singles, matching pairs", len(counts), int(sizes[-1]),
          int(freq[0]) if sizes[0] == 1 else 0, sum(comb(int(n), 2) for n in counts))
    print("Class sizes and frequency", dict(zip(sizes.tolist(), freq.tolist())))


def pair_stats(curves, known):
    groups = defaultdict(list)
    for i, row in enumerate(known.tolist()):
        groups[tuple(row)].append(i)
    summarize(list(map(len, groups.values())))
    biggest = max(groups, key=lambda k: len(groups[k]))
    print("Largest, first and last, offsets", groups[biggest][0]+1, groups[biggest][-1]+1,
          [x*6//13 for x in biggest])
    # For each cell, bit i says which of the earlier members agree with
    # a given value. Add 78 such bit masks with a binary carry tree.
    best = ties = adjacent = 0
    witness = None
    for indices in groups.values():
        rows = curves[indices].reshape(len(indices), -1).tolist()
        masks = [defaultdict(int) for _ in range(78)]
        for i, row in enumerate(rows):
            bit = 1 << i
            for mapping, value in zip(masks, row, strict=True):
                mapping[value] |= bit
        # Only use the variable cells in this group.
        variable = [j for j, mapping in enumerate(masks) if len(mapping) > 1]
        if 2*len(variable) < best and sum(j<13 for j in variable) < 13:
            continue
        for i, row in enumerate(rows):
            if not i:
                continue
            earlier = (1 << i)-1
            both = earlier
            for j in range(13):
                both &= ~masks[j][row[j]]
                if not both:
                    break
            adjacent += both.bit_count()
            if 2*len(variable) < best:
                continue
            planes = []
            for j in variable:
                carry = masks[j][row[j]]
                for k, level in enumerate(planes):
                    planes[k] = level ^ carry
                    carry &= level
                    if not carry:
                        break
                if carry:
                    planes.append(carry)
            # Seek the fewest agreements by minimizing from the high bit.
            candidates = earlier
            same = 0
            for level in reversed(planes):
                same *= 2
                if candidates & ~level:
                    candidates &= ~level
                else:
                    same += 1
            distance = 2*(len(variable)-same)
            pair = (indices[(candidates & -candidates).bit_length()-1]+1, indices[i]+1)
            if distance > best:
                best, ties, witness = distance, 0, pair
            if distance == best:
                ties += candidates.bit_count()
                witness = min(pair, witness)
    print("Entire adjacent columns changed, maximum changes, ties, first",
          adjacent, best, ties, witness)
    a, b = witness
    assert 2*np.count_nonzero(curves[a-1] != curves[b-1]) == best
    assert np.array_equal(known[a-1], known[b-1])
    return witness


def report(title, values):
    best = int(values.max())
    leaders = np.flatnonzero(values == best)
    print(title, "max, ties, first", best, len(leaders), int(leaders[0])+1)
    print(title, "distribution", sorted(Counter(values.tolist()).items()))


def prime_stats(curves, known, extras):
    limit = RADIUS//6
    prime = np.array([not divisor(CENTER+6*d) for d in range(-limit, limit+1)])
    assert np.all(prime[limit+known//13]) and np.all(prime[limit-known//13])
    integral = np.empty(N, dtype=np.int16)
    lines = integral.copy()
    outside = integral.copy()
    visible = np.empty((N, 7+2*len(EXTRA)), dtype=np.int16)
    visible[:, :7] = known
    for start in range(0, N, 4096):
        batch = slice(start, start+4096)
        offsets = np.column_stack((known[batch], extras[batch]))
        mean, rem = np.divmod(offsets, 13)
        integral[batch] = 14 + 2*(rem == 0).sum(axis=1)
        counts = np.zeros(len(mean), dtype=np.int16)
        fresh = []
        for sign, dest in ((1, slice(7, 84)), (-1, slice(84, None))):
            delta = sign*mean
            success = (rem == 0) & prime[limit+delta]
            counts += success.sum(axis=1, dtype=np.int16)
            visible[batch, dest] = np.where(success[:, 7:], delta[:, 7:], limit+1)
            # Other rows are farther from the middle than every such mean.
            for j in range(6):
                success &= np.abs(delta) != curves[batch, j, 6, None]
            fresh.append(np.where(success, delta, 0))
        lines[batch] = 14+counts
        fresh.append(np.zeros((len(mean), 1), dtype=np.int16))
        distinct = np.sort(np.hstack(fresh), axis=1)
        outside[batch] = (np.diff(distinct, axis=1) != 0).sum(axis=1)
    report("Integral", integral)
    report("Prime", lines)
    report("External", outside)
    pos = max(range(N), key=lambda i: (lines[i], outside[i]))
    print("Winner, integral, prime, external", pos+1, integral[pos], lines[pos], outside[pos])
    print("Locations and prime values only")
    keys = visible.view(np.dtype((np.void, 2*visible.shape[1]))).ravel()
    _, counts = np.unique(keys, return_counts=True)
    summarize(counts)
    return pos+1


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path, help="write the 84 independent sums per table, divided by six")
    args = parser.parse_args()
    curves = offsets()
    known, extras = sums(curves)
    if args.save:
        np.column_stack((known, extras)).astype("<i2", copy=False).tofile(args.save)
    prime_stats(curves, known, extras)
    pair_stats(curves, known)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
