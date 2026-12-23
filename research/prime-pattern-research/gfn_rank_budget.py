"""What can an ideal pre-test selector achieve on the fixed odd GFN list?"""

from itertools import product
from math import ceil, exp, expm1, fsum, log, log1p, log2, sqrt

import gfn_bases as base


COUNT = base.SURVIVORS32
GAMMA = 1.781072417990198
DEBIT = float(base.DEBIT)
TARGET = .50+DEBIT
WIDTHS = (332_192_807, 333_192_839)
OBSERVED = {32: (COUNT, 338_440_975_065_647),
            36: (7_379, 619_735_435_331), 40: (6_626, 556_579_548_448)}


def hit(n, p):
    return -expm1(n*log1p(-p))


def needed(goal, p):
    n = ceil(log1p(-goal)/log1p(-p))
    # The quotient can round past an integer on the exact enumeration cases.
    if hit(n-1, p) >= goal:
        n -= 1
    elif hit(n, p) < goal:
        n += 1
    assert hit(n-1, p) < goal <= hit(n, p)
    return n


def ceilings():
    for width in WIDTHS:
        previous = 0.
        for b in range(32, 73):
            rate = GAMMA*b/width
            mean = COUNT*32/b
            gross = hit(mean, rate)
            assert previous < gross < .5
            previous = gross
            if b in (32, 61, 67, 72):
                print("Bits, depth, gross, net", width, b, gross, gross-DEBIT)
            if b == 61:
                for goal in (.5, TARGET, float(base.FLOOR)+DEBIT):
                    scaled = -expm1(log1p(-goal)/mean)/rate
                    n = needed(goal, rate)
                    print("Target, rate factor, required supply, supply factor", goal, scaled, n, n/mean)
        assert hit(COUNT*32/72, GAMMA*72/width) < TARGET


def width_bound(b, count, total):
    """Jensen lower and secant upper on cumulative hazard using only first moments."""
    def hazard(d, pad):
        bits = base.L*(base.SHIFT+log2(d))+pad
        return -log1p(-GAMMA*b/bits)

    mean = total/count
    assert base.LOW <= mean <= base.HIGH
    ratio = (mean-base.LOW)/(base.HIGH-base.LOW)
    lower = hazard(mean, 1)
    upper = (1-ratio)*hazard(base.LOW, 0)+ratio*hazard(base.HIGH, 0)
    projected = count if b == 32 else COUNT*count/base.SAMPLE
    lo, hi = (-expm1(-projected*h)-DEBIT for h in (lower, upper))
    assert hit(projected, GAMMA*b/WIDTHS[1])-DEBIT <= lo <= hi
    assert hi <= hit(projected, GAMMA*b/WIDTHS[0])-DEBIT
    print("Width bracket net", b, lo, hi)


def samples():
    radius = sqrt(log(80)/(2*base.SAMPLE))
    for b, (count, total) in OBSERVED.items():
        width_bound(b, count, total)
        if b == 32:
            continue
        fraction = count/base.SAMPLE
        for width in WIDTHS:
            p = GAMMA*b/width
            threshold = needed(TARGET, p)/COUNT
            assert fraction-radius < threshold < fraction+radius
            single = hit(COUNT*fraction, p)-DEBIT
            observed = (COUNT-base.SAMPLE)*log1p(-GAMMA*32/width)+count*log1p(-p)
            print("Depth, width, fraction, threshold, extrapolated, sample only",
                  b, width, fraction, threshold, single, -expm1(observed)-DEBIT)


def budget():
    mixed, plain = map(float, base.archived_rates()["paired"])
    zeros = base.SHIFT*base.L-1
    wide = 1.10*32*86_400+4624
    for d in (base.LOW, base.HIGH):
        bits = int(base.L*(base.SHIFT+log2(d)))+1
        assert bits == base.digits(d << base.SHIFT, 2)
        primary = 1.10*(mixed*(bits-2-zeros)+plain*zeros)+4624
        print("D, bits, main plus recovery and fees, wide", d, bits, primary, wide)
        for replays in (1, 2, 4, 41):
            left = base.YEAR-replays*wide
            if left < 0:
                print("Over budget at", replays, "by years", -left/base.YEAR)
                continue
            slots = int(left//primary)
            slack = left-primary*slots
            assert 0 <= slack < primary
            print("Wide count, slots, slack seconds, seconds/raw", replays, slots, slack, slack/base.RAW)
            if replays == 1:
                assert slots == 12
    print("Full TF61 screen years", 60*base.RAW/base.YEAR)
    return 12


def information(total, success, random):
    """Lower bound in bits from the hit event conditional on any prime."""
    assert random < success <= total
    complement = 0. if total == success else (total-success)*log2((total-success)/(total-random))
    return success*log2(success/random)+complement


def requirement(n, k, p, success):
    total = hit(n, p)
    assert total >= success
    single = n*p*exp((n-1)*log1p(-p))
    chance = hit(k, p)
    job_count = needed(success, p)
    library = (job_count+k-1)//k
    assert hit(min(library*k, n), p) >= success > hit((library-1)*k, p)
    one_recall = max(0., 1-(total-success)/single)
    return (total, success/total, one_recall, k/n, success/chance,
            log1p(-success)/(k*log1p(-p)), library, information(total, success, chance))


def exact_lists():
    """Enumerate all label vectors and contiguous disjoint list choices, p=1/3."""
    checks = 0
    for n in range(3, 9):
        for k in range(1, n//2+1):
            chunks = [tuple(range(i, min(n, i+k))) for i in range(0, n, k)]
            for size in range(2, len(chunks)+1):
                chosen = chunks[:size]
                covered = sum(map(len, chosen))
                by_message = [0]*size
                successes = unique = selected = 0
                for flags in product((0, 1), repeat=n):
                    mass = 2**(n-sum(flags))
                    options = [i for i, positions in enumerate(chosen) if any(flags[j] for j in positions)]
                    by_message[options[0] if options else 0] += mass
                    successes += mass*bool(options)
                    if sum(flags) == 1:
                        unique += mass
                        selected += mass*bool(options)
                assert successes == 3**n-2**covered*3**(n-covered)
                actual = hit(covered, 1/3)
                result = requirement(n, k, 1/3, actual)
                entropy = -fsum(x/3**n*log2(x/3**n) for x in by_message)
                assert result[2] <= selected/unique+1e-13
                assert result[-2] == size and result[-1] <= entropy+1e-13
                checks += 1
    print("Exact disjoint-list laws", checks)


if __name__ == "__main__":
    ceilings()
    samples()
    k = budget()
    for factor in (1.02, 1.10):
        p = GAMMA*32/WIDTHS[1]*factor
        print("Control", factor, *requirement(COUNT, k, p, TARGET))
    exact_lists()
