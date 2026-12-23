"""Replay the installed scanner and test the fixed rising band on distant rows."""

from grid_diagonal_holdout import (
    CENTER, FIRST, ROWS, SPAN, START, STEP, WINNER, holdout, original, signed_offsets,
)
from grid_scan_sanity import screen, BLOCK, CUTS
from grid_scan_winners import scan
from grid_strip_holdout import CUTOFF, Score, small_primes
from flint import fmpz, ctx
from dataclasses import fields
from math import gcd, prod
from time import process_time
import gmpy2
import numpy as np


def placement_check():
    """Rank every other width-150 placement without testing the grid entries."""
    assert STEP == 2*3*43*127
    offsets = np.arange(STEP)
    allowed = np.zeros(STEP, dtype=np.int64)
    for sign in (-1, 1):
        source = 1 + sign*offsets
        allowed += np.gcd(source*(source + sign*WINNER), STEP) == 1
    # Cyclic sums over one full period of possible source offsets.
    cumulative = np.cumsum(np.r_[0, allowed, allowed[:SPAN-1]])
    counts = cumulative[SPAN:] - cumulative[:-SPAN]
    assert counts[START % STEP] == counts.max() == 100
    assert np.count_nonzero(counts == 100) == 548
    print("Eligible signed lines, mean, maximizing starts",
          counts.max(), counts.mean(), np.count_nonzero(counts == 100))

    shifts = np.arange(-STEP, STEP-SPAN+2) - START
    shifts = shifts[shifts != 0]
    visible = np.zeros_like(shifts)
    for sign in (-1, 1):
        for z in signed_offsets():
            source = sign*z
            if gcd(1+source, STEP) != 1:
                continue
            target = sign*(z+shifts)
            # Clip both pixels to the screen, counting distances j >= 1 from the fold.
            first = np.maximum(max(1, source-CENTER), target-CENTER)
            last = np.minimum(min(CENTER, source+CENTER), target+CENTER)
            visible += np.maximum(0, last-first+1) * (np.gcd(1+target, STEP) == 1)

    # Relative to two forbidden residues, a shared residue permits p-1 rows.
    score = visible.astype(float)
    for p in small_primes(CUTOFF):
        if STEP % p:
            score[shifts % p == 0] *= (p-1)/(p-2)
    best, second = np.argsort(-score)[:2]
    assert len(shifts) == 65_383 and score[best] > score[second]
    assert shifts[best] == WINNER and visible[best] == 1_522_700
    assert shifts[second] == 2_730 and visible[second] == 1_441_632
    print("Placements, best shift, eligible pixels, runner-up, score ratio",
          len(shifts), shifts[best], visible[best], shifts[second], score[best]/score[second])


def extended_check():
    first = (1 << 20) + 1
    size = 2 * ROWS
    last = first + size - 1
    ceiling = STEP * (last + 1)
    assert size % BLOCK == 0
    scores = {p: Score() for p in CUTS}
    sides = {-1: Score(), 1: Score()}
    residues = set()
    checked = 0

    def counts(flags):
        return flags.reshape(-1, BLOCK).sum(axis=1, dtype=np.int64)

    for z in signed_offsets():
        for sign in (-1, 1):
            start = 1 + STEP * last + sign * z
            end = start + sign * WINNER
            residues.update((start % STEP, end % STEP))
            left, a = screen(start, STEP, size, ceiling=ceiling)
            right, b = screen(end, STEP, size, ceiling=ceiling)
            for n, truth in ((start, a), (end, b)):
                for i in range(0, size, 127):
                    assert bool(truth[i]) == bool(fmpz(n - STEP * i).is_prime())
                    checked += 1
            hits = counts(a & b)
            for p in CUTS:
                keep = left[p] & right[p]
                assert not ((a & b) & ~keep).any()
                data = counts(keep), counts(a & keep), counts(b & keep), hits
                scores[p].add(*data)
                if p == 251:
                    sides[sign].add(*data)

    assert len(residues) == 4 * SPAN
    assert scores[1].eligible == 2 * SPAN * size == 9_830_400
    assert all(score.hits == 83_544 for score in scores.values())
    assert scores[251].eligible == 495_760 and round(scores[251].expected, 5) == 83_498.03138
    assert scores[719].eligible == 353_776 and round(scores[719].expected, 5) == 83_524.83316
    assert [sides[sign].hits for sign in (-1, 1)] == [41_770, 41_774]
    print("Rows, independent endpoint checks", first, last, checked)
    for p, result in scores.items():
        result.report(f"Both signs through {p}")
    for sign, result in sides.items():
        result.report(f"Sign {sign} through 251")


def independent_check(first, expected_hits, expected_counts, rows=2*ROWS):
    """Test every eligible endpoint directly, with the bands fixed in advance."""
    assert rows > 0 and rows % BLOCK == 0
    cutoffs = (251, 719)
    primes = [p for p in range(2, max(cutoffs) + 1) if fmpz(p).is_prime()]
    wheels = {c: prod(p for p in primes if p <= c) for c in cutoffs}
    scores = {c: Score() for c in cutoffs}
    halves = []
    tested = cross_checks = 0

    def counts(flags):
        return flags.reshape(-1, BLOCK).sum(axis=1, dtype=np.int64)

    for sign in (-1, 1):
        previous = scores[251].hits
        for z in signed_offsets():
            a = 1 + STEP * first + sign * z
            b = a + sign * WINNER
            if gcd(a*b, STEP) > 1:
                continue
            live = np.ones(rows, dtype=bool)
            masks = {}
            for p in primes:
                if STEP % p:
                    inverse = pow(STEP, -1, p)
                    for value in (a, b):
                        live[-value*inverse % p::p] = False
                if p in cutoffs:
                    masks[p] = live.copy()
            for j in range(0, rows, 257):
                pair = (a + j*STEP) * (b + j*STEP)
                for c in cutoffs:
                    assert masks[c][j] == (gcd(pair, wheels[c]) == 1)
            left, right = np.zeros((2, rows), dtype=bool)
            for j in np.flatnonzero(masks[251]).tolist():
                for flags, endpoint in ((left, a), (right, b)):
                    value = endpoint + STEP*j
                    flags[j] = bool(fmpz(value).is_prime())
                    if tested % 37 == 0:
                        assert flags[j] == bool(gmpy2.is_prime(value))
                        cross_checks += 1
                tested += 1
            for c, keep in masks.items():
                scores[c].add(counts(keep), counts(keep & left), counts(keep & right),
                              counts(keep & left & right))
        halves.append(scores[251].hits - previous)
    assert halves == expected_hits and tested == scores[251].eligible
    print("First row, pairs, FLINT checks, GMP checks, halves",
          first, 2 * SPAN * rows, 2 * tested, cross_checks, halves)
    for c, (eligible, mean) in zip(cutoffs, expected_counts, strict=True):
        score = scores[c]
        assert (score.eligible, score.hits) == (eligible, sum(halves))
        assert round(score.expected, 5) == mean
        score.report(f"Direct verification through {c}")
    return scores[251]


def pooled_check():
    """Use the original 251 cutoff and count each range once."""
    samples = [
        (20, 32768, [41_770, 41_774], [(495_760, 83_498.03138), (353_776, 83_524.83316)]),
        (22, 32768, [37_277, 37_504], [(495_054, 74_889.50821), (353_352, 74_810.84963)]),
        (26, 8192, [7_582, 7_583], [(123_802, 15_269.17766), (88_784, 15_215.34964)]),
        (28, 8192, [6_848, 6_874], [(123_764, 13_638.68117), (88_499, 13_671.96459)]),
        (36, 8192, [4_932, 4_960], [(123_816, 9_852.14300), (88_229, 9_843.10319)]),
        (40, 8192, [4_258, 4_171], [(123_877, 8_464.63301), (88_597, 8_511.42135)]),
        (48, 8192, [3_313, 3_197], [(123_919, 6_471.30467), (88_530, 6_446.82898)]),
    ]
    offsets = {sign*(z+shift) for z in signed_offsets()
               for sign in (-1, 1) for shift in (0, WINNER)}
    assert len({offset % STEP for offset in offsets}) == 4*SPAN
    results = [holdout(WINNER)]
    last = FIRST + ROWS - 1
    for exponent, rows, halves, counts in samples:
        first = 2**exponent + 1
        assert STEP*last + max(offsets) < STEP*first + min(offsets)
        last = first + rows - 1
        results.append(independent_check(first, halves, counts, rows))
    assert 1 + STEP*last + max(offsets) < 2**63

    def pool(rows):
        return Score(**{f.name: sum(getattr(row, f.name) for row in rows)
                        for f in fields(Score)})

    total = pool(results[:7])
    assert (total.eligible, total.picks, total.positives, total.hits) == (
        1_733_414, 667_871, 668_176, 263_801)
    assert round(total.expected, 4) == 264_018.4524
    assert round(total.variance, 4) == 92_253.4841
    total.report("Seven ranges through 251")
    combined = pool(results)
    assert (combined.eligible, combined.picks, combined.positives, combined.hits) == (
        1_857_333, 696_135, 696_478, 270_311)
    assert round(combined.expected, 4) == 270_489.7571
    combined.report("Eight ranges through 251")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the verification run")
    ctx.threads = 1
    start_time = process_time()
    placement_check()
    original()
    best = scan("up", 30_759, max_span=SPAN)
    assert (best["to"], best["span"], best["count"]) == (33_069, SPAN, 63_650)
    extended_check()
    pooled_check()
    print("Python CPU seconds", round(process_time() - start_time, 3))
