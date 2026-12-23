"""Check the viewer's winning shift through the paused exponent."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import expm1, isqrt, prod
from runpy import run_path
from time import process_time

import numpy as np
from flint import ctx, fmpz

from grid_census import CURRENT, LIMIT, STEPS, YEAR, checked_ms
from grid_census_universal import population
from grid_scan_sanity import BLOCK, screen
from grid_scan_winners import CENTER, address, scan
from grid_strip_holdout import LAST, WIDTH, Score, small_primes
from mersenne_grid_selection import PREFIX

STEP = WIDTH + 1
SPAN = 150
GAP = 2310


def predict_shift(source):
    """Rank legal even shifts by visible length and shared small-prime residues."""
    length = 2*WIDTH-1
    shifts = np.arange(-source, length-SPAN-source+1)
    shifts = shifts[(shifts != 0) & (shifts % 2 == 0) & (np.abs(shifts) < WIDTH)]
    visible = np.zeros_like(shifts)
    for line in range(source, source+SPAN):
        z = line-(WIDTH-1)
        if z % 2:
            continue  # This diagonal contains only even numbers.
        start = np.maximum(max(0, -z), -z-shifts)
        stop = WIDTH-np.maximum(max(0, z), z+shifts)
        visible += np.maximum(0, stop-start)
        visible -= (start <= CENTER) & (CENTER < stop)

    ratio = np.ones(len(shifts))
    for p in small_primes(719):
        if p > 2:
            forbidden = np.where(shifts % p == 0, 1, 2)
            ratio *= p*(p-forbidden)/(p-1)**2
    score = visible*ratio
    best = int(score.argmax())
    assert (score == score[best]).sum() == 1
    print("Residue model shift, visible odd pairs, relative density",
          shifts[best], visible[best], ratio[best])
    return int(shifts[best])


def recount(source, gap):
    """Check both halves by independent arithmetic progression sieves."""
    totals = [0, 0, 0]
    comparison = Score()
    residues = set()
    for line in range(source, source + SPAN):
        z = line - (WIDTH-1)
        right = z + gap
        assert z < 0 < right
        totals[1] += int(fmpz(1-z).is_prime() and fmpz(1+right).is_prime())
        for sign, count in ((-1, CENTER+z), (1, CENTER-right)):
            # r=sign*j measured in rows from the middle. Only the middle
            # row straddles 1. Both other halves have affine addresses.
            start = 1 + STEP*count + sign*z
            end = start + sign*gap
            assert address("down", line, CENTER+sign*count) == start
            assert address("down", line+gap, CENTER+sign*count) == end
            residues.update([start % STEP, end % STEP])
            left, a = screen(start, STEP, count)
            other, b = screen(end, STEP, count)
            keep = left[719] & other[719]
            bins = np.arange(0, count, BLOCK)

            def blocks(mask):
                return np.add.reduceat(mask, bins, dtype=np.int64)

            hits = blocks(a & b)
            totals[sign+1] += int(hits.sum())
            comparison.add(blocks(keep), blocks(keep & a), blocks(keep & b), hits)
    assert len(residues) == 4*SPAN
    assert STEP-1 not in residues  # M_p = -1 mod 32768 for every p >= 15.
    assert totals == [30_702, 6, 29_471]
    assert comparison.hits == totals[0] + totals[2]
    assert round(comparison.expected, 6) == 60_143.248737
    print("Upper, center, lower", totals)
    comparison.report("Excluding center, screened through 719")
    return sum(totals)


def holdout(source, first, last, *, check_direct=False):
    """Keep the fixed diagonal, width and shift on disjoint progressions above 2^30."""
    count = last-first+1
    assert count % BLOCK == 0
    ceiling = STEP*(last+1)
    bins = np.arange(0, count, BLOCK)
    raw, screened = Score(), Score()
    residues = set()

    def blocks(mask):
        return np.add.reduceat(mask, bins, dtype=np.int64)

    for line in range(source, source+SPAN):
        z = line - (WIDTH-1)
        for sign in (-1, 1):
            start = 1 + STEP*last + sign*z
            end = start + sign*GAP
            assert min(start, end) - (count-1)*STEP > 2**30 > LAST
            residues.update((start % STEP, end % STEP))
            left, a = screen(start, STEP, count, ceiling=ceiling)
            right, b = screen(end, STEP, count, ceiling=ceiling)
            if check_direct:
                for endpoint, flags in ((start, a), (end, b)):
                    run = range(endpoint, endpoint-STEP*count, -STEP)
                    direct_flags = np.fromiter((fmpz(n).is_prime() for n in run), bool, count)
                    assert np.array_equal(direct_flags, flags)
            keep = left[719] & right[719]
            hits = blocks(a & b)
            raw.add(np.full(len(bins), BLOCK), blocks(a), blocks(b), hits)
            screened.add(blocks(keep), blocks(keep & a), blocks(keep & b), hits)
    assert len(residues) == 4*SPAN
    assert raw.eligible == 2*SPAN*count and raw.hits == screened.hits
    print("Progression indices", first, last)
    raw.report("Beyond the viewer, raw")
    screened.report("Beyond the viewer, screened through 719")
    return raw, screened


def beyond_viewer(source):
    raw, screened = holdout(source, 32_769, 49_152)
    assert (raw.picks, raw.positives, raw.hits) == (233_451, 233_268, 52_190)
    assert (screened.eligible, screened.picks, screened.positives) == (166_377, 93_269, 93_042)
    assert round(screened.expected, 6) == 52_137.411485
    repeat, adjusted = holdout(source, 49_153, 65_536, check_direct=True)
    assert (repeat.picks, repeat.positives, repeat.hits) == (230_125, 229_874, 50_768)
    assert (adjusted.eligible, adjusted.picks, adjusted.positives) == (166_769, 91_988, 92_079)
    assert round(adjusted.expected, 6) == 50_770.181831
    third, matched = holdout(source, 65_537, 81_920, check_direct=True)
    assert (third.picks, third.positives, third.hits) == (227_552, 227_504, 49_528)
    assert (matched.eligible, matched.picks, matched.positives) == (166_191, 90_833, 90_634)
    assert round(matched.expected, 6) == 49_518.220317
    fourth, final = holdout(source, 81_921, 98_304, check_direct=True)
    assert (fourth.picks, fourth.positives, fourth.hits) == (225_580, 226_023, 48_651)
    assert (final.eligible, final.picks, final.positives) == (166_040, 89_827, 89_754)
    assert round(final.expected, 6) == 48_559.227452
    fifth, latest = holdout(source, 98_305, 114_688, check_direct=True)
    assert (fifth.picks, fifth.positives, fifth.hits) == (224_080, 224_204, 48_014)
    assert (latest.eligible, latest.picks, latest.positives) == (166_190, 89_258, 89_389)
    assert round(latest.expected, 6) == 48_033.952713
    samples = (screened, adjusted, matched, final, latest)
    hits = sum(s.hits for s in samples)
    expected = sum(s.expected for s in samples)
    sd = sum(s.variance for s in samples)**0.5
    assert hits == 249_151 and round(expected, 2) == 249_018.99
    assert round(sd, 2) == 219.28
    print("Combined screened overlaps, expected, reference SD and z", hits, expected,
          sd, (hits-expected)/sd)
    sixth, extra = holdout(source, 114_689, 131_072, check_direct=True)
    assert (sixth.picks, sixth.positives, sixth.hits) == (222_517, 222_566, 46_717)
    assert (extra.eligible, extra.picks, extra.positives) == (165_501, 88_193, 87_898)
    assert round(extra.expected, 6) == 46_835.472891
    hits += extra.hits
    expected += extra.expected
    sd = (sd**2+extra.variance)**0.5
    assert hits == 295_868 and round(expected, 2) == 295_854.47
    assert round(sd, 2) == 240.37
    print("Six samples, screened overlaps, expected, reference SD and z",
          hits, expected, sd, (hits-expected)/sd)
    seventh, check = holdout(source, 131_073, 147_456, check_direct=True)
    assert (seventh.picks, seventh.positives, seventh.hits) == (221_367, 220_978, 46_788)
    assert (check.eligible, check.picks, check.positives) == (165_851, 88_034, 87_975)
    assert round(check.expected, 6) == 46_665.224689
    all_samples = (*samples, extra, check)
    assert sum(s.eligible for s in all_samples) == 1_162_919
    hits = sum(s.hits for s in all_samples)
    expected = sum(s.expected for s in all_samples)
    sd = sum(s.variance for s in all_samples)**0.5
    assert hits == 342_656 and round(expected, 2) == 342_519.69
    print("Seven samples, screened overlaps, expected, reference SD and z",
          hits, expected, sd, (hits-expected)/sd)
    eighth, fresh = holdout(source, 147_457, 163_840, check_direct=True)
    assert (eighth.picks, eighth.positives, eighth.hits) == (219_805, 219_686, 45_997)
    assert (fresh.eligible, fresh.picks, fresh.positives) == (165_909, 87_328, 87_257)
    assert round(fresh.expected, 6) == 45_926.809235
    combined = (*all_samples, fresh)
    assert sum(s.eligible for s in combined) == 1_328_828
    hits = sum(s.hits for s in combined)
    expected = sum(s.expected for s in combined)
    sd = sum(s.variance for s in combined)**0.5
    assert hits == 388_653 and round(expected, 2) == 388_446.50
    print("Eight samples, screened overlaps, expected, reference SD and z",
          hits, expected, sd, (hits-expected)/sd)
    ninth, last = holdout(source, 163_841, 180_224, check_direct=True)
    assert (ninth.picks, ninth.positives, ninth.hits) == (218_752, 219_145, 45_710)
    assert (last.eligible, last.picks, last.positives) == (165_690, 86_870, 87_197)
    assert round(last.expected, 6) == 45_675.088480
    combined = (*combined, last)
    assert sum(s.eligible for s in combined) == 1_494_518
    hits = sum(s.hits for s in combined)
    expected = sum(s.expected for s in combined)
    sd = sum(s.variance for s in combined)**0.5
    assert hits == 434_363 and round(expected, 2) == 434_121.59
    print("Nine samples, screened overlaps, expected, reference SD and z",
          hits, expected, sd, (hits-expected)/sd)
    tenth, new = holdout(source, 180_225, 196_608, check_direct=True)
    assert (tenth.picks, tenth.positives, tenth.hits) == (217_892, 217_749, 45_502)
    assert (new.eligible, new.picks, new.positives) == (165_671, 86_839, 86_587)
    assert round(new.expected, 6) == 45_393.140169
    combined = (*combined, new)
    assert sum(s.eligible for s in combined) == 1_660_189
    hits = sum(s.hits for s in combined)
    expected = sum(s.expected for s in combined)
    sd = sum(s.variance for s in combined)**0.5
    assert hits == 479_865 and round(expected, 2) == 479_514.73
    print("Ten samples, screened overlaps, expected, reference SD and z",
          hits, expected, sd, (hits-expected)/sd)
    _, eleventh = holdout(source, 196_609, 212_992, check_direct=True)
    assert (eleventh.eligible, eleventh.picks, eleventh.positives) == (166_080, 86_373, 86_835)
    assert eleventh.hits == 45_054 and round(eleventh.expected, 6) == 45_157.172193
    combined = (*combined, eleventh)
    assert sum(s.eligible for s in combined) == 1_826_269
    hits = sum(s.hits for s in combined)
    expected = sum(s.expected for s in combined)
    sd = sum(s.variance for s in combined)**0.5
    assert hits == 524_919 and round(expected, 2) == 524_671.90
    assert round(sd, 2) == 326.12
    print("Eleven samples, screened overlaps, expected, reference SD and z",
          hits, expected, sd, (hits-expected)/sd)


def direct(p):
    return int(fmpz(p-GAP).is_prime()) + int(fmpz(p+GAP).is_prime())


def matched_rows(exponents):
    """One uniform prime per historical row, matching the center modulo eight."""
    rates = []
    rows = set()
    centers = hits = 0
    for p in exponents:
        row, x = divmod(LAST-p, WIDTH)
        assert row < CENTER and row not in rows
        rows.add(row)
        # Arithmetic neighbors can cross a row edge, just as in history().
        positions = range(x % 8, WIDTH, 8)
        first = address("row", row, positions[0])
        size = len(positions)
        flags = []
        for offset in (-GAP, 0, GAP):
            _, mask = screen(first+offset, 8, size)
            checked = np.fromiter((fmpz(address("row", row, col)+offset).is_prime()
                                   for col in positions), bool, size)
            assert np.array_equal(mask, checked)
            flags.append(mask)
        left, middle, right = flags
        assert middle[x//8] and first % 8 == p % 8
        count = int(middle.sum())
        both = int((left & middle & right).sum())
        centers += count
        hits += both
        rates.append(Fraction(both, count))
    expected = sum(rates)
    any_match = 1-prod(1-rate for rate in rates)
    print("Matched rows, prime centers, triple centers, expected, P(at least one)",
          len(rows), centers, hits, float(expected), float(any_match))
    assert round(float(expected), 9) == 0.931151890
    assert round(float(any_match), 9) == 0.618825503


def history():
    groups = run_path(str(PREFIX/"screen.py"))["sets"]()
    positives = groups["new_primes"]
    negatives = groups["verified_composites"] + groups["certificates"]
    for name, indices in (("Mersenne primes", positives), ("Composites", negatives)):
        assert len(set(indices)) == len(indices)
        visible = [p for p in indices if p <= LAST and GAP <= (LAST-p) % WIDTH < WIDTH-GAP]
        print(name, "all, both neighbors in row",
              Counter(map(direct, indices)), Counter(map(direct, visible)))
    assert [p for p in positives if direct(p) == 2] == [43_112_609]
    assert sum(direct(p) == 2 for p in negatives) == 105
    matched_rows(positives)


def neighbors(labels):
    """Count both arithmetic neighbors, allowing the grid to continue past its edges."""
    counts = np.empty(len(labels), dtype=np.uint8)
    primes = list(small_primes(isqrt(LIMIT+GAP)))
    for start in range(332_000_000, LIMIT, 1_000_000):
        lo, hi = labels.searchsorted([start, start+1_000_000])
        first = start - GAP
        is_prime = np.ones(1_000_000 + 2*GAP, dtype=bool)
        for q in primes:
            is_prime[(-first) % q::q] = False
        positions = labels[lo:hi] - first
        assert is_prime[positions].all()
        counts[lo:hi] = is_prime[positions-GAP].astype(np.uint8) + is_prime[positions+GAP]
    for i in range(labels.searchsorted(LIMIT), len(labels)):
        counts[i] = direct(int(labels[i]))
    for i in range(0, len(labels), 997):
        assert counts[i] == direct(int(labels[i]))
    return counts


def census():
    labels, hazards = population()
    counts = neighbors(labels)
    keep = counts == 2
    assert keep[labels.searchsorted(CURRENT)] and CURRENT in labels
    assert np.bincount(counts).tolist() == [1_351_613, 850_301, 127_892]
    print("Arithmetic neighbor counts", np.bincount(counts))
    print("Absolute upper bound for uniform selection", len(labels)/keep.sum())
    print("GIMPS modeled probability for all triple centers", -expm1(-hazards[keep].sum()))
    steps = int(labels[keep].sum(dtype=np.int64))-STEPS
    assert steps == 49_990_658_723_351
    print("Remaining steps, projected T4-years for all triple centers",
          steps, steps*checked_ms()["checked_ms"]/(1000*YEAR))
    x = (LAST-labels) % WIDTH
    visible = (labels <= LAST) & (x >= GAP) & (x < WIDTH-GAP)
    assert visible.sum() == 2_000_519 and (visible & keep).sum() == 109_756
    print("Both in row", np.bincount(counts[visible]))
    listed = np.isin(labels[keep]-GAP, labels) & np.isin(labels[keep]+GAP, labels)
    assert listed.sum() == 19_705
    # Independent first-column reader and FLINT primality checks.
    assert sha256(labels[keep].astype("<u4").tobytes()).hexdigest() == (
        "d0078f86e3d79be01c286afd72fe32cda7f30e95a90f2eeaca97b79c8bad75db")
    assert sha256(labels[keep][listed].astype("<u4").tobytes()).hexdigest() == (
        "7ed5be1c2f791a74fe5205843e8962436bcfdd194ef378b8952d3e008fde9047")
    print("Primes at both offsets also listed for testing", int(listed.sum()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    ctx.threads = 1
    start = process_time()
    y, x = divmod(LAST-CURRENT, WIDTH)
    source = x-y+WIDTH-1
    assert (x, y, source) == (5357, 6243, 31880)
    assert direct(CURRENT) == 2 and GAP <= x < WIDTH-GAP
    assert predict_shift(source) == GAP
    best = scan("down", source, max_span=SPAN)
    assert best == {"span": SPAN, "count": 60_179, "from": source, "to": source+GAP}
    assert recount(source, GAP) == best["count"]
    beyond_viewer(source)
    history()
    census()
    print("Python CPU seconds", process_time()-start)
