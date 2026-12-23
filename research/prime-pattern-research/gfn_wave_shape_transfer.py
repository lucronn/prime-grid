"""Check timing transfer and a joint valuation ceiling for the 32-way GFN list."""

from decimal import Decimal as D, localcontext
from itertools import combinations_with_replacement, product
from math import floor


YEAR = 31_557_600
SPAN = 1 << 20
L = 8 * SPAN
REFERENCE = D(".00648008869930816857"), D(".00651993273160819188")
FOUR_ONLY = D(".006187878935"), D(".006051375179")
MIXED, PLAIN, TAIL = D("78.277509747"), D("72.986281359"), D("79.275456026")
OLD_UPPER = (1_571_536, 1_018_496, 564_638, 228_533, 81_762, 23_780)
HISTOGRAM = (879_313, 961_698, 788_128, 582_943, 258_155, 100_004, 29_759)
CASES = (
    (1_569_772, 825_148_097_280, 3_127_114, 1_009_842, D("112704.968230")),
    (1_585_636, 828_444_956_368, 3_158_640, 1_018_656, D("113828.111210")),
)


def valuation_limit():
    """Upper-bound the weighted survivor count on one simultaneous event."""
    counts = [sum(HISTOGRAM[a:]) for a in range(1, 7)]
    assert sum(HISTOGRAM) == 3_600_000
    assert counts == [2720687, 1758989, 970861, 387918, 129763, 29759]
    level = D(10**10).ln()
    stake = D(".05")
    moment = D(".000687653008071")
    exponent = -stake * D(".002463370946088") + ((1-stake).ln()+stake)*moment.sqrt()
    early, late, main = D("1.062268191059"), D(".10413824981602"), D(".09674630136322")
    late_loss = main * 3_600_000 * D(".002452") + (late-main) * 5_760_000 * D(".002046745514357")
    mass = early + late
    removal = 1 - (-mass/2).exp()
    mean = D(0)
    deficits = (12446, 10045, 8076, 6617, 5966, 5675)
    for size, deficit in zip(counts, deficits, strict=True):
        factor = exponent * 3_600_000 / size - level / 92218
        new = size * (1-factor.exp()) / (2*stake)
        old = D(".015386471596") * max(size, 430000)
        assert min(old, new) < D(deficit) - D(".001")
        threshold = 2 * (early * deficit + late_loss) / mass
        mean += size - removal * max(0, size-threshold)
    second = sum((2*i+1)*size for i, size in enumerate(counts))
    assert second == sum(a*a*t for a, t in enumerate(HISTOGRAM))
    variance = D(".505") * second
    step = D(sum(counts)) / (1 << 22)
    z = step * level / 3
    boundary = mean + z + (z*z + 2*level*variance).sqrt()
    limit = floor(boundary)
    assert limit == 3_411_025 and D(".4") < boundary - limit < D(".41")
    for k in (limit, limit+1):
        excess = k - mean
        assert (excess**2 > 2*level*(variance + step*excess/3)) == (k > limit)
    assert D("1.73e-8") + 7*D("1e-10") <= D("2e-8")
    print("Mean bound, variance, increment, cutoff", round(mean, 9), variance, step, round(boundary, 9))
    return limit


def variable(jobs, credit, retries, slow, blocks, fees):
    """Only components which depend on rates or the valuation mix, in seconds."""
    mixed, plain = fees
    count = 310*jobs - 8*blocks
    ordinary = mixed * (324804230*jobs - credit - L*blocks)
    ordinary += plain * (8388607*jobs + L*blocks)
    checking = count*MIXED + (316*jobs-count)*PLAIN + 2*jobs*TAIL
    fast_retry = SPAN*mixed + MIXED
    slow_retry = SPAN*max(mixed, plain) + TAIL
    repeat = D("1.05") * ((retries-slow)*fast_retry + slow*slow_retry)
    return ordinary + checking + repeat


def compare(limit):
    assert all(x > y for x, y in zip(REFERENCE, FOUR_ONLY, strict=True))
    slope = L*(REFERENCE[1]-REFERENCE[0]) - 8*(MIXED-PLAIN)
    assert slope > 0 > L*(FOUR_ONLY[1]-FOUR_ONLY[0]) - 8*(MIXED-PLAIN)
    print("Valuation slope in seconds", slope)
    for jobs, credit, retries, slow, reference in CASES:
        inputs = jobs, credit, retries, slow
        old = 3*jobs + sum(min(jobs, bound) for bound in OLD_UPPER)
        new = 3*jobs + limit
        original = variable(*inputs, old, REFERENCE)
        saving = (original-variable(*inputs, new, REFERENCE))/YEAR
        assert saving == (old-new)*slope/YEAR
        optimistic = (original-variable(*inputs, 3*jobs, FOUR_ONLY))/YEAR
        print("Jobs, old/new blocks, conditional delta, percentage, extra s/job",
              jobs, old, new, round(saving, 9), round(100*saving/reference, 9),
              round(saving*YEAR/jobs, 6))
        print("All-four sensitivity only, years saved and total", round(optimistic, 6),
              round(reference-optimistic, 6))


def controls():
    """Exercise arbitrary survivor and paid masks without rate independence."""
    masks = 0
    for values in combinations_with_replacement(range(4), 5):
        tails = [sum(a >= t for a in values) for t in range(1, 4)]
        assert sum((2*i+1)*n for i, n in enumerate(tails)) == sum(a*a for a in values)
        for state in product(range(3), repeat=len(values)):
            paid = [a for a, s in zip(values, state) if s == 2]
            live = [a for a, s in zip(values, state) if s]
            assert sum(paid) <= sum(live) <= sum(tails)
            assert sum(a*a for a in live) <= sum((2*i+1)*n for i, n in enumerate(tails))
            masks += 1
    for a, credit in product(range(7), (118580, 898489)):
        first = 324804230 - credit - L*(3+a)
        last = 8388607 + L*(3+a)
        assert min(first, last) > 0
        pairs = [first*rate[0] + last*rate[1] for rate in (REFERENCE, FOUR_ONLY)]
        assert max(pairs) == pairs[0]
    print("Survivor masks and rate comparisons", masks, 14)


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 60
        controls()
        compare(valuation_limit())
