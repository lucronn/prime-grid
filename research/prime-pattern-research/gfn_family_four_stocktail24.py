"""Sharp histogram-only stock guarantee for the 16 released fourth-power gates."""

from collections import Counter
from hashlib import sha256
from itertools import accumulate, combinations
import json
from math import exp, prod
from pathlib import Path
from subprocess import run
from sys import executable
from tempfile import TemporaryDirectory

import numpy as np
from flint import fmpz_poly as Poly

from gfn_family_four_crowd24 import clock, compile_program, elapsed, lines, predict


SIZE = 5_051_947
INVERSE_RISK = 10**10
HISTOGRAM = "60b571865c93a9c8bc59dd06fbd23ded8e487009e2362c3abca2dd6d5818efcb"


def public_counts():
    board, cells, live = lines.training()
    del cells, live
    assert np.count_nonzero(board) == SIZE
    x, y = (np.asarray(list(axis), dtype="<u8") for axis in lines.grid.axes())
    training = [k for k in lines.census.progression() if 256 <= k < 4096]
    assert len(training) == 289
    ks = [training[j*(len(training)-1)//15] for j in range(16)]
    with TemporaryDirectory(prefix="stocktail24-") as work:
        binary = Path(work)/"crowd"
        compile_program(Path(__file__).with_name("gfn_family_four_crowd24.cpp"), binary)
        tables, scores = predict(binary, x, y, ks, board)
        del scores
    counts = []
    for k, table in tables.items():
        q = 1+(k << 24)
        row = Counter(m for key, (m, _) in table.items() if pow(key, k, q) == pow(q-1, k, q))
        assert sum(row.values()) == k and min(row) > 0
        counts.append(sorted(row.items()))
    return counts


def polynomial(row):
    # Use deficits from the maximum to avoid thousands of leading zeroes.
    result = Poly()
    for size, multiplicity in row:
        result[row[-1][0]-size] = multiplicity
    return result


def threshold(counts, distribution, total):
    top = sum(row[-1][0] for row in counts)
    tails = list(accumulate(map(int, distribution.coeffs())))
    assert tails[-1] == total and 0 < top < SIZE
    limit = next(i for i, mass in enumerate(tails) if mass*INVERSE_RISK > total)
    assert limit > 0 and tails[limit-1]*INVERSE_RISK <= total
    gates = len(counts)
    print("Maximum, denominator, crossing, floor", top, total, top-limit, SIZE-top+limit)
    for i in range(limit-1, limit+4):
        h = top-i
        disjoint = prod(SIZE-h+j for j in range(1, gates))
        denominator = SIZE**(gates-1)
        lower = tails[i]*disjoint
        print("Threshold, tail tuples, tail, circle lower", h, tails[i], tails[i]/total,
              lower/(total*denominator))
    return limit, tails[limit]


def reserve_trial(counts, polys, limit, whole, total):
    """Reserve high-count classes and rotate residual intervals inside one circle."""
    target = sum(row[-1][0] for row in counts)-limit
    lo, hi = 0., 1.
    for _ in range(60):
        tilt = (lo+hi)/2
        priority = []
        mean = 0.
        for j, row in enumerate(counts):
            terms = [(m, c, exp(tilt*(m-row[0][0]))) for m, c in row]
            norm = sum(c*w for m, c, w in terms)
            mean += sum(m*c*w for m, c, w in terms)/norm
            for m, c, w in terms:
                priority.append((w/norm*(m*(len(counts)-2)+target)/m, j, m, c))
        if mean < target:
            lo = tilt
        else:
            hi = tilt
    priority.sort(reverse=True)
    max_mass = max(sum(m*c for m, c in row) for row in counts)
    print("Tilt for private classes", tilt)
    for tenths in range(11):
        capacity = (SIZE-max_mass)*tenths//10
        taken = {}
        for _, j, m, c in priority:
            taken[j, m] = min(capacity//m, c)
            capacity -= m*taken[j, m]
        core = SIZE-sum(m*c for (j, m), c in taken.items())
        assert core >= max_mass
        ways, active, weight, charge = Poly([1]), Poly(), Poly(), Poly()
        for j, row in enumerate(counts):
            hits, lengths = Poly(), Poly()
            for m, c in row:
                d = row[-1][0]-m
                hits[d] = c-taken[j, m]
                lengths[d] = (2*m-1)*int(hits[d])
            all_hits = polys[j]
            charge = charge*all_hits + active*lengths + weight*hits
            active = active*all_hits + ways*hits
            weight = weight*all_hits + ways*lengths
            ways *= all_hits
        assert int(sum(ways.coeffs()[:limit+1])) == whole
        loss = int(sum(charge.coeffs()[:limit+1]))
        next_loss = loss+int(charge[limit+1])
        lower = 2*core*whole-loss
        next_lower = 2*core*(whole+int(ways[limit+1]))-next_loss
        print("Private tenths, core, lower here and one below", tenths, core,
              lower/(2*core*total), next_lower/(2*core*total))


def priorities(lengths):
    # Scale the rational tilt (1043/1000)^m to sum to at most 10^14.
    low, high = int(lengths[-1]), int(lengths[0])
    powers = [1043**(m-low)*1000**(high-m) for m in range(low, high+1)]
    norm = sum(powers[int(m)-low] for m in lengths)
    return np.array([10**14*powers[int(m)-low]//norm for m in lengths], dtype=np.int64)


def place(lengths, weights):
    """Give each gate padded slots, assigning high priorities to low-cost slots."""
    widths = [(int(row[0])+459)//460*460 for row in lengths]
    edges = [np.arange(SIZE//width+1)*width for width in widths]
    overlaps = {}
    for i, edge in enumerate(edges):
        assert len(edge) > len(lengths[i])
        for j, width in enumerate(widths):
            if j == i:
                continue
            last = len(edges[j])-1
            lo = np.minimum(edge[:-1]//width, last)
            hi = np.minimum((edge[1:]+width-1)//width, last)
            overlaps[i, j] = lo, hi
    prefixes = {}
    starts = []
    for step in range(15):
        for i, edge in enumerate(edges):
            cost = np.zeros(len(edge)-1, dtype=np.int64)
            for j, prefix in prefixes.items():
                if j != i:
                    lo, hi = overlaps[i, j]
                    cost += prefix[hi]-prefix[lo]
            order = np.argsort(cost, kind="stable")[:len(lengths[i])]
            values = np.zeros(len(edge), dtype=np.int64)
            values[order+1] = weights[i]
            prefixes[i] = values.cumsum()
            if step == 14:
                starts.append(edge[order])
    return starts


def refine(starts, lengths, weights):
    # Alternate parity so that consecutive intervals never move simultaneously.
    for step in range(8):
        for i, current in enumerate(starts):
            order = np.argsort(current)
            active = order[step % 2::2]
            ends = current[order]+lengths[i][order]
            left = np.r_[0, ends[:-1]][step % 2::2]
            right = np.r_[current[order][1:], SIZE][step % 2::2]-lengths[i][active]
            choices = np.stack((current[active], left, right, (left+right)//2))
            cost = np.zeros_like(choices)
            for j, other in enumerate(starts):
                if i == j:
                    continue
                ranked = np.argsort(other)
                prefix = np.r_[0, weights[j][ranked].cumsum()]
                lo = np.searchsorted(other[ranked]+lengths[j][ranked], choices, side="right")
                hi = np.searchsorted(other[ranked], choices+lengths[i][active])
                cost += prefix[hi]-prefix[lo]
            current[active] = choices[np.argmin(cost, axis=0), np.arange(len(active))]


def pair_loss(starts, lengths, polys, limit):
    """Count each overlapping pair with every tail completion of the other gates."""
    for start, size in zip(starts, lengths, strict=True):
        order = np.argsort(start)
        end = (start+size)[order]
        assert start.min() >= 0 and end[-1] <= SIZE and (end[:-1] <= start[order][1:]).all()
    loss = pair_count = 0
    for j, i in combinations(range(len(starts)), 2):
        order = np.argsort(starts[j])
        begin = starts[j][order]
        end = begin+lengths[j][order]
        first = np.searchsorted(end, starts[i], side="right")
        last = np.searchsorted(begin, starts[i]+lengths[i])
        count = last-first
        pair_count += int(count.sum())
        # Expand the ragged ranges [first, last) to one vector of slot indices.
        offset = np.cumsum(count)-count
        slots = np.repeat(first-offset, count)+np.arange(count.sum())
        gaps = np.repeat(lengths[i][0]-lengths[i], count)
        gaps += lengths[j][0]-lengths[j][order[slots]]
        frequencies = np.bincount(gaps).tolist()
        rest = prod(poly for z, poly in enumerate(polys) if z not in (i, j))
        ways = list(accumulate(map(int, rest.coeffs()[:limit+1])))
        assert len(ways) == limit+1
        loss += sum(amount*freq for amount, freq in zip(reversed(ways), frequencies))
    print("Overlapping class pairs, charged tuples", pair_count, loss)
    return loss


def certify(counts):
    start = clock()
    assert sha256(json.dumps(counts, separators=(",", ":")).encode()).hexdigest() == HISTOGRAM
    polys = [polynomial(row) for row in counts]
    total = prod(sum(c for _, c in row) for row in counts)
    limit, whole = threshold(counts, prod(polys), total)
    reserve_trial(counts, polys, limit, whole, total)
    lengths = [np.repeat([m for m, _ in row], [c for _, c in row])[::-1] for row in counts]
    weights = [priorities(row) for row in lengths]
    starts = place(lengths, weights)
    refine(starts, lengths, weights)
    loss = pair_loss(starts, lengths, polys, limit)
    assert (whole-loss)*INVERSE_RISK > total
    print("Tail lower numerator and probability", whole-loss, (whole-loss)/total)
    layout = [np.column_stack((start, size)).tolist()
              for start, size in zip(starts, lengths, strict=True)]
    encoded = json.dumps(layout, separators=(",", ":")).encode()
    print("Placement SHA-256", sha256(encoded).hexdigest())
    elapsed("Convolution, placement, certificate", start)
    start = clock()
    verifier = Path(__file__).with_name("gfn_family_four_stocktail24_check.py")
    run([executable, "-B", verifier], input=encoded, check=True, timeout=15)
    elapsed("Independent verifier", start)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    certify(public_counts())
