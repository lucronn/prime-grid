"""First-delivery split and merge checks on the signed 633-row queue."""

from decimal import Decimal as D, localcontext
from itertools import accumulate, product
from pathlib import Path
from random import Random
from statistics import mean
from tempfile import TemporaryDirectory

from flint import fmpz

import prime_norm_window_wheel_quarticbridgecost as bridge


price = bridge.price
steps = price.steps
word = price.word
SPLIT = 3328
WIDTH = 4096
BOUNDARY = 1 << 54
QUOTA = 97100
DEFER = 84910
HIGHER = (12000, 10000, 18000, 16000, 17000, 49000, 25000, 20000)


def plan(p):
    if p >= BOUNDARY:
        return [(WIDTH, WIDTH)]
    return [(0, WIDTH), (WIDTH, WIDTH), (0, SPLIT), (SPLIT, 2*WIDTH-SPLIT)]


def primes():
    rng = Random(20261221324)
    left = right = BOUNDARY
    while not fmpz(left).is_prime():
        left -= 1
    while not fmpz(right).is_prime():
        right += 1
    result = [left, right]
    for bits, size in ((54, 64), (55, 32)):
        target = len(result)+size
        while len(result) < target:
            p = rng.randrange((1 << (bits-1))+1, 1 << bits, 2)
            if p not in result and fmpz(p).is_prime():
                result.append(p)
    return result


def merge_tests():
    def verify(prefix, suffix, cap, quota):
        # Labels are immutable priority ranks. Split and recombine by those ranks.
        original = sorted(prefix+suffix)[:quota]
        early = prefix[:quota-cap]
        delayed = sorted(prefix[len(early):]+suffix)[:quota-len(early)]
        assert len(delayed) <= cap
        assert sorted(early+delayed) == original
        assert len(set(early+delayed)) == len(original)

    checks = 0
    for n in range(1, 7):
        for membership in product(range(4), repeat=n):
            prefix = [i for i, x in enumerate(membership) if x == 1]
            suffix = [i for i, x in enumerate(membership) if x == 3]
            for quota in range(1, n+1):
                for cap in range(len(suffix), quota+1):
                    verify(prefix, suffix, cap, quota)
                    checks += 1
    assert checks == 92091
    full = 0
    for prefix_count, suffix_count in product((0, QUOTA-DEFER-1, QUOTA-DEFER, QUOTA, 351844-DEFER),
                                               (0, 1, DEFER)):
        for suffix_first in (False, True):
            cut = suffix_count if suffix_first else prefix_count
            first = list(range(cut))
            last = list(range(cut, prefix_count+suffix_count))
            prefix, suffix = (last, first) if suffix_first else (first, last)
            verify(prefix, suffix, DEFER, QUOTA)
            full += 1
    print("Exhaustive and large merges", checks, full)


def correctness(folder, sample):
    program = word.even.compile_binary(folder, "word", "-DWORD_VALIDATE",
                                      "-fsanitize=undefined", "-fno-sanitize-recover=all")
    cases = [(p, word.START+offset, size, i % 2)
             for i, p in enumerate([*word.even.reference.SMALL, *sample[:2]])
             for offset, size in plan(p)]
    lists = {}
    for case, (hits, _) in zip(cases, word.compare(program, cases, True), strict=True):
        p, start, width, _ = case
        offset = start-word.START
        lists[p, offset, width] = [hit+(offset << 10) for hit in hits]
    for p in (*word.even.reference.SMALL, sample[0]):
        first, second, short, suffix = [lists[p, a, b] for a, b in plan(p)]
        assert first+second == short+suffix
        if p in word.even.reference.SMALL:
            assert first and second and short and suffix
            assert first+second != short+[hit-(SPLIT << 10) for hit in suffix]
        print("Old, shifted hit counts", p, *map(len, (first, second, short, suffix)))
    assert plan(sample[1]) == [(WIDTH, WIDTH)]


def measure(folder, sample):
    program = word.even.compile_binary(folder, "word")
    cases = []
    for i, p in enumerate(sample):
        regions = plan(p)
        if i % 2:
            regions.reverse()
        for offset, size in regions:
            cases.append((p, word.START+offset, size, i % 2))
    groups = {}
    for case, (_, times, _) in zip(cases, word.compare(program, cases), strict=True):
        p, first, width, _ = case
        key = first-word.START, width, p >= BOUNDARY
        groups.setdefault(key, []).append(times)
    print("Primes, ordered list comparisons, depth boundary", len(sample), len(cases), sample[:2])
    for arm in (0, 1):
        for key, rows in sorted(groups.items()):
            times = [value for pair in rows for value in pair[arm]]
            print("Arm, region, visits, mean and peak ns", arm, key, len(times),
                  round(mean(times), 3), max(times))
            if arm == 1 and key[1] != WIDTH:
                budget = 8000 if key[1] == SPLIT else 18000
                print("Word budget, overruns", budget, sum(t > budget for t in times))
        for label, statistic in (("mean", mean), ("peak", max)):
            def value(offset, size):
                times = [v for trial in groups[offset, size, False] for v in trial[arm]]
                return D(str(statistic(times)))
            first = value(0, WIDTH)
            second = value(WIDTH, WIDTH)
            short = value(0, SPLIT)
            suffix = value(SPLIT, 2*WIDTH-SPLIT)
            print("Arm, timing, first-cut saving and extra CPU years", arm, label,
                  *(round(t, 6) for t in delta(first, second, short, suffix)))
    return {key: max(t for row in rows for t in row[1]) for key, rows in groups.items()}


def delta(first, second, short, suffix):
    n54 = steps.service(216)[0]
    n55 = steps.service(220)[0]
    unit = D(10**9)*31557600
    return (first-short)*n54/unit, ((short+suffix-first-second)*n54+100*n55)/unit


def price_cuts(measured):
    samples = [bridge.turn.observations(attempt, chain, bridge=True)[0]
               for attempt, chain in ((bridge.SHORT, False), (bridge.LONG, True))]
    charges = dict(bridge.turn.prices(samples))
    original, _ = steps.emit.plans()
    floors = steps.opening.frontier.scores(original, steps.SHALLOW, steps.opening.PAIRS)
    policies = [
        ("prior", (216, 220, 238, 240, 240, 240, 244, 244), bridge.bounds.UPPER),
        ("bridge", (216, 220, 237, 240, 240, 240, 244, 244), HIGHER),
    ]
    for label, key, previous in policies:
        offer = steps.candidate(key, floors)
        steps.verify(offer, floors)
        scan = list(previous)
        scan[0] = max(scan[0], measured[0, WIDTH, False])
        scan[1] = max(scan[1], measured[WIDTH, WIDTH, False], measured[WIDTH, WIDTH, True])
        costs = charges[label]
        baseline = bridge.peaks.check(offer, costs, scan)
        rate, fixed, per_slot = costs
        counts, generation, work = steps.inputs(offer)
        stages = [(g+n*(10000+s))*steps.flow.TICKS for n, g, s in zip(counts, generation, scan)]
        serial = (fixed+offer.count*per_slot)*steps.flow.SECOND
        cuts = [(prefix+sum(work[i:])*rate+serial)/steps.flow.YEAR
                for i, prefix in enumerate(accumulate(stages))]
        assert abs(max(cuts)-baseline) < D("1e-44")
        for name, short, enlarged in (
            ("frozen", 8000, 18000),
            ("charged", max(8000, measured[0, SPLIT, False]),
             max(18000, measured[SPLIT, 2*WIDTH-SPLIT, False])),
        ):
            saving, extra = delta(scan[0], scan[1], short, enlarged)
            updated = [cuts[0]-saving, *(t+extra for t in cuts[1:])]
            updated[1] += D(DEFER*steps.SIZES[0]*rate)/steps.flow.YEAR
            clock = max(updated)+D(86400)/31557600
            print(label, name, "critical pass, years, savings, extra CPU",
                  updated.index(max(updated))+1, round(clock, 6),
                  round(baseline-clock, 6), round(extra, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions")
    with localcontext() as context:
        context.prec = 60
        cohort = primes()
        with TemporaryDirectory(prefix="quartic-handoff-") as path:
            correctness(Path(path), cohort)
            data = measure(Path(path), cohort)
        merge_tests()
        price_cuts(data)
