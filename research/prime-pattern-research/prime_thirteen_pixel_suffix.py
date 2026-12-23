"""Exact look-elsewhere check over all high-exponent suffixes of the report list."""
from argparse import ArgumentParser
from bisect import bisect_left
from collections import Counter
from fractions import Fraction
from itertools import accumulate, product
from math import isqrt, lcm, prod
from pathlib import Path

from prime_thirteen_coverage import REPORTS, exact_upper_tail, quarter_law
from prime_thirteen_coverage_replay import MILLION, RANGES, records
from prime_thirteen_pixel_forecast import CENTER


def column_laws(rows):
    for p in reversed(REPORTS):
        if not RANGES[0][0] <= p < RANGES[0][1]:
            continue
        low = p // MILLION * MILLION
        left, right = rows["p"].searchsorted([low, low + MILLION])
        part = rows[left:right]
        ok = (part["k"] == 0) | (part["k"] > 16)
        group = part[ok & (part["p"] % 4 == p % 4) & (part["p"] != CENTER)]
        target = group["single"][group["p"] == p]
        assert len(target) == 1
        yield quarter_law(group["single"], target[0])


def paths(groups):
    for path in product(*(g.items() for g in groups)):
        values, counts = zip(*path, strict=True)
        yield list(accumulate(values)), prod(counts)


def crossing(laws, reference, lengths):
    """Count paths meeting the positive reference level at any permitted length."""
    unit = lcm(4, *(h.denominator for _, law in laws for h in law))
    groups = [{int(h * unit): n for h, n in law.items() if n} for _, law in laws]
    excess = int(unit * sum(h for h, _ in laws[:reference])) - reference * (unit // 4)
    assert excess > 0 and reference in lengths
    cuts = {}
    for m in lengths:
        # Smallest integer t with t >= 0 and t² * reference >= excess² * m.
        extra = 1 + isqrt((excess * excess * m - 1) // reference)
        cuts[m] = (unit // 4) * m + extra
    total = prod(sum(g.values()) for g in groups)
    mid = len(groups) // 2
    # Group left paths that missed all their cuts by their final total.
    missed = Counter()
    for sums, ways in paths(groups[:mid]):
        if all(sums[m - 1] < cut for m, cut in cuts.items() if m <= mid):
            missed[sums[-1]] += ways
    keys = sorted(missed)
    counts = list(accumulate((missed[x] for x in keys), initial=0))
    no_hit = 0
    for sums, ways in paths(groups[mid:]):
        needed = min(cut - sums[m - mid - 1] for m, cut in cuts.items() if m > mid)
        no_hit += ways * counts[bisect_left(keys, needed)]
    result = Fraction(total - no_hit, total)
    if len(groups) <= 10:
        brute = sum(n for sums, n in paths(groups)
                    if any(sums[m - 1] >= cut for m, cut in cuts.items()))
        assert result == Fraction(brute, total)
    return result


def main():
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("stream", type=Path)
    laws = list(column_laws(records(parser.parse_args().stream)))
    assert len(laws) == 20
    hits = list(accumulate(h for h, _ in laws))
    excesses = {m: h - Fraction(m, 4) for m, h in enumerate(hits, 1) if 4 * h > m}
    best = max(excesses, key=lambda m: excesses[m] ** 2 / m)
    for m in excesses:
        if 2 <= m <= 10:
            crossing(laws[:m], m, range(1, m + 1))
    for m in sorted({12, 20, best}):
        fixed = exact_upper_tail(laws[:m])
        assert crossing(laws[:m], m, [m]) == fixed
        adjusted = crossing(laws, m, range(1, 21))
        assert adjusted >= fixed
        print("Length, hits, uniform, fixed tail, any length tail",
              m, float(hits[m - 1]), m / 4, float(fixed), float(adjusted))
    print("Largest standardized excess at length", best)


if __name__ == "__main__":
    main()

