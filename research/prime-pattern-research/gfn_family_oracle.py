"""Extremal probabilities for picking a multiplier on the public grouped list."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path

from flint import arb, ctx
import numpy as np


PREFIX = 3_418_894
FULL = 3_603_715
JOBS = 1_582_313
FINGERPRINT = "7c6f842d7df90e9a85b52c13fb00b14f83c5429354f71f489bda2cff817a309f"


def groups(path):
    records = np.memmap(path, dtype="<u2", mode="r", shape=(FULL, 6))
    assert path.stat().st_size == records.nbytes and sha256(records).hexdigest() == FINGERPRINT
    keys = np.zeros(FULL, dtype=np.uint64)
    for column in records[:, 1:].T:
        keys |= np.left_shift(np.uint64(1), column)
    assert np.all(np.bitwise_count(keys) == 5)
    for end in (PREFIX, FULL):
        _, counts = np.unique(keys[:end], return_counts=True)
        assert len(counts) == (812_599 if end == PREFIX else 815_023)
        hist = np.bincount(counts).tolist()
        assert sum(i*n for i, n in enumerate(hist)) == end
        print("List, S counts starting at one", end, hist[1:])
        yield hist


def constraints(hist, rates, shares):
    """All affine upper bounds in J. Breakpoints are exactly the tier values."""
    limits = []
    for r, slope in enumerate(rates):
        excess = sum(hist[m]*(rates[m]-slope) for m in range(r+1, len(hist)))
        limits.append((slope, excess*shares/arb(63)))
    return limits


def crossing(limits, threshold):
    assert limits[0][1] >= threshold
    requirements = [((threshold-intercept)/slope).ceil().unique_fmpz()
                    for slope, intercept in limits[1:]]
    assert all(x is not None for x in requirements)
    jobs = int(max(requirements))
    assert any(a*(jobs-1)+b < threshold for a, b in limits)
    assert all(a*jobs+b >= threshold for a, b in limits)
    return jobs


def verify(hist, p, shares, independent):
    q = [p*m for m in range(len(hist))]
    rates = [-(1-x).log() for x in q] if independent else q
    threshold = arb(2).log() if independent else arb(1)/2
    limits = constraints(hist, rates, shares)
    jobs = crossing(limits, threshold)
    print("Shares, independent, least jobs, max test reduction factor", shares, independent,
          jobs, JOBS/jobs)
    for count in (14, JOBS//10, jobs-1, jobs):
        # An offset selects each family at most once since its width is at most 63.
        positions = [0]*63
        totals = [arb(0) for _ in positions]
        filled = 0
        for m in reversed(range(1, len(hist))):
            stop = min(63*count, filled+hist[m]*shares)
            for offset in range(63):
                hits = (stop+62-offset)//63-(filled+62-offset)//63
                totals[offset] += hits*rates[m]
                positions[offset] += hits
            filled = stop
            if filled == 63*count:
                break
        assert all(k == count for k in positions)
        mean = sum(totals)/63
        assert any(mean.overlaps(a*count+b) for a,b in limits)
        assert all(not (a*count+b < mean) for a,b in limits)
        if independent:
            upper = 1-(-mean).exp()
            attainable = 1-sum((-total).exp() for total in totals)/63
        else:
            assert max(totals) < 1
            upper = attainable = mean
        print("Jobs, upper, achieved", count, upper.str(25), attainable.str(25))
        if count == jobs:
            assert attainable > arb(1)/2
        elif count == jobs-1:
            assert upper < arb(1)/2
        if count == 14 and not independent:
            print("Necessary uplift to union cap at 14", (arb(1)/(2*upper)).str(12))


def exchange_options(pattern, weights):
    """Precompute all two-element submultisets and their complements."""
    options = []
    for pair in sorted(set(combinations(pattern, 2))):
        rest = list(pattern)
        for m in pair:
            rest.remove(m)
        options.append((sum(weights[m] for m in pair), pair, tuple(rest)))
    return options


def balance(counts, rates):
    """Search for low-variance groups of 14. Only the final integer counts matter."""
    weights = list(map(float, rates))
    total = sum(counts.values())
    mean = sum(n*sum(weights[m] for m in row) for row, n in counts.items())/total
    for _ in range(20):
        delta = {row: sum(weights[m] for m in row)-mean for row in counts}
        priority = sorted(counts, key=lambda row: counts[row]*delta[row]**2, reverse=True)
        moves = {row: exchange_options(row, weights) for row in counts}
        best = 0
        for x in priority[:5]:
            for y in priority:
                if delta[x]*delta[y] >= 0:
                    continue
                size = min(counts[x], counts[y])
                difference = delta[y]-delta[x]
                if size*difference**2/4 <= best:
                    continue
                for a, pair_x, rest_x in moves[x]:
                    for b, pair_y, rest_y in moves[y]:
                        # Half the decrease in the sum of squared deviations.
                        gain = size*(b-a)*(difference-(b-a))
                        if gain > best:
                            best = gain
                            new_x = tuple(sorted(rest_x+pair_y))
                            new_y = tuple(sorted(rest_y+pair_x))
                            swap = x, y, size, new_x, new_y
        if best <= 1e-12:
            break
        x, y, size, new_x, new_y = swap
        counts[x] -= size
        counts[y] -= size
        counts[new_x] += size
        counts[new_y] += size
        counts = +counts
    return counts


def construct(hist, rates, period, independent):
    """Group the available slots into a distribution over 14 chosen families."""
    # Limit each family to 32 appearances over 63R equiprobable observations.
    available = 14*period
    tiers = []
    for m in reversed(range(1, len(hist))):
        take = min(available, 32*hist[m])
        if take:
            tiers.append((m, take))
            available -= take
    assert not available
    target = dict(tiers)
    bins = [(arb(0), (), period)]
    m, left = tiers.pop(0)
    for _ in range(14):
        updated = []
        for value, pattern, count in sorted(bins, key=lambda x: float(x[0])):
            while count:
                if not left:
                    m, left = tiers.pop(0)
                take = min(count, left)
                updated.append((value+rates[m], pattern+(m,), take))
                count -= take
                left -= take
        bins = updated
    assert not left and not tiers
    counts = Counter()
    for _, pattern, frequency in bins:
        counts[tuple(sorted(pattern))] += frequency
    if independent:
        counts = balance(counts, rates)

    # Assign IDs cyclically within each tier, completing one pattern at a
    # time. No family can appear twice in a given observation.
    seen = Counter()
    assert sum(counts.values()) == period
    success = arb(0)
    for pattern, frequency in counts.items():
        assert frequency > 0 and len(pattern) == 14
        for m, uses in Counter(pattern).items():
            assert 0 < m < len(hist) and uses <= hist[m]
            seen[m] += frequency*uses
        value = sum(rates[m] for m in pattern)
        if independent:
            value = 1-(-value).exp()
        assert 0 <= value < 1
        success += value*frequency
    assert seen == target and all(n <= 32*hist[m] for m, n in seen.items())
    return success/period, counts


def sensitivity(hist, p, independent):
    """Hold the original group means fixed while raising only the posterior cap."""
    threshold = arb(2).log() if independent else arb(1)/2

    def check(scale):
        probabilities = [p*scale*m for m in range(len(hist))]
        assert probabilities[-1] < 1
        rates = [-(1-x).log() for x in probabilities] if independent else probabilities
        bounds = constraints(hist, rates, arb(32)/scale)
        upper = min(14*a+b for a, b in bounds)
        assert upper < threshold or upper >= threshold
        return upper, rates

    low, high = 1, 24_000
    while low+1 < high:
        mid = (low+high)//2
        if check(mid)[0] < threshold:
            low = mid
        else:
            high = mid
    before, _ = check(low)
    upper, rates = check(high)
    assert before < threshold <= upper
    period = 63*high
    attained, counts = construct(hist, rates, period, independent)
    if independent:
        upper = 1-(-upper).exp()
    assert attained > arb(1)/2 and (attained < upper or attained.overlaps(upper))
    print("Independent, minimum posterior scale for 14 jobs, upper, achieved, patterns",
          independent, high, upper.str(16), attained.str(16), len(counts))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    args = parser.parse_args()
    ctx.threads = 1
    with ctx.workprec(224):
        p = arb("1.781072417990198")*arb("82.6875")/333_192_839
        print("Conditional 42 and deep caps", (p*32/63).str(18), p.str(18))
        for hist in groups(args.records):
            for shares in (32, 63):
                for independent in (False, True):
                    verify(hist, p, shares, independent)
            for independent in (False, True):
                sensitivity(hist, p, independent)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable histogram and attainment checks")
    main()
