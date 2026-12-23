"""Price a parity pilot and compute worst-case distinct primary work by phase."""

from collections import defaultdict
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from math import prod

import numpy as np
from flint import arb, ctx

import gfn_discovery_parity_price as price
from gfn_discovery_parity_grid import N, SIZE, study


YEAR_MS = 1000*price.YEAR


def phase_rows(columns, rows, live, phases):
    """Yield plain length, mixed lengths and fallback count in live row order."""
    scale = 1 << 32
    extremes = defaultdict(list)
    with ctx.workprec(192):
        log2 = arb(2).log()
        right = [(N-2)*arb(x).log()/log2 for x, _ in columns]
        fixed = np.array([int((v*scale).floor().unique_fmpz()) for v in right], dtype=np.int64)
        offsets = {}
        for d in phases:
            u = d//(d & -d)
            offsets[d] = (N*arb(u).log()-arb(prod(price.small_powers(d))).log())/log2
        for row, mask in zip(rows, live, strict=True):
            if not mask:
                continue
            assert not mask & ~row.unique and row.key % row.d == 0
            packed = np.frombuffer(mask.to_bytes((SIZE+7)//8, "little"), dtype=np.uint8)
            indices = np.flatnonzero(np.unpackbits(packed, count=SIZE, bitorder="little"))
            left = (N-2)*arb(row.key//row.d).log()/log2 + offsets[row.d]
            start = int((left*scale).floor().unique_fmpz())
            assert 0 < start < (1 << 63)-int(fixed[0])
            total = start + fixed[indices]
            lengths = total >> 32
            # The two discarded fractions sum to less than two scaled units.
            fallback = np.flatnonzero((total & (scale-1)) == scale-1)
            for i in fallback:
                lengths[i] = int((left+right[indices[i]]).floor().unique_fmpz())
            low, high, plain = phases[row.d]
            first, last = int(lengths.min()), int(lengths.max())
            assert low <= first <= last <= high
            extremes[row.d].extend((first, last))
            yield plain, lengths, len(fallback)
    assert all((min(extremes[d]), max(extremes[d])) == (a, b) for d, (a, b, _) in phases.items())


def distinct_histogram(columns, rows, live, phases):
    """Exact mixed lengths by plain length. Each cell is owned by one row."""
    bounds = defaultdict(list)
    for low, high, plain in phases.values():
        bounds[plain].extend((low, high))
    # Reverse cumulative counts will give the rank above any mixed-length cut.
    hist = {p: (min(b), np.zeros(max(b)-min(b)+1, dtype=np.int64)) for p, b in bounds.items()}
    ambiguous = 0
    for plain, lengths, fallbacks in phase_rows(columns, rows, live, phases):
        ambiguous += fallbacks
        origin, counts = hist[plain]
        np.add.at(counts, lengths-origin, 1)
    for _, counts in hist.values():
        np.cumsum(counts[::-1], out=counts[::-1])
    population = sum(int(counts[0]) for _, counts in hist.values())
    assert population == sum(map(int.bit_count, live)) == 4_701_323
    print("Distinct lengths, multipliers, suffixes, ambiguous sums", population,
          len(phases), len(hist), ambiguous)
    return hist


def expensive(hist, jobs, mixed, plain):
    """Sum the jobs largest bills. Binary search the last included price, allowing ties."""
    if not all(rate.is_finite() and rate > 0 for rate in (mixed, plain)):
        raise ValueError("require finite positive phase rates")
    if not 0 < jobs <= sum(int(c[0]) for _, c in hist.values()):
        raise ValueError("distinct quota outside population")
    # Compare the exact ratio, even at long decimal timing precision.
    a, b = mixed.as_integer_ratio()
    c, d = plain.as_integer_ratio()
    m, p = a*d, c*b
    left = 0
    right = 1+max((low+len(counts)-1)*m+suffix*p for suffix, (low, counts) in hist.items())

    def segments(cut):
        for suffix, (low, counts) in hist.items():
            index = max(0, (cut-suffix*p+m-1)//m-low)
            if index < len(counts):
                yield suffix, low+index, counts[index:]

    while left+1 < right:
        middle = (left+right)//2
        if sum(int(tail[0]) for _, _, tail in segments(middle)) >= jobs:
            left = middle
        else:
            right = middle
    mixed_steps = plain_steps = used = 0
    for suffix, first, tail in segments(right):
        count = int(tail[0])
        used += count
        mixed_steps += first*count+int(tail[1:].sum())
        plain_steps += suffix*count
    assert used < jobs
    return mixed*mixed_steps+plain*plain_steps+mixed*(jobs-used)*left/m


def largest(phases, mixed, plain):
    return max((m*mixed+p*plain, d) for d, (_, m, p) in phases.items())


def fees(case):
    """Published fees, preregistered stress and the additional integration sensitivity."""
    extra = price.PREMIUM*case.starts
    plan_and_exit = 1000*(case.jobs+extra)+2*(13959*case.jobs+683*extra)
    ordinary = case.overhead+case.screen
    high = ordinary+case.screen/4
    return (ordinary, high+case.bridge(), high+case.bridge(5)+plan_and_exit/YEAR_MS)


def inputs():
    with localcontext() as context, redirect_stdout(None):
        context.prec = 60
        columns, rows, live, moments = study()
        phases, cases = price.budgets(columns, rows, live, moments)
    assert len(phases) == 61
    # Excess exit bound from the shift trial. A mixed span can have one phase split.
    checks = price.grid.carry.checks
    assert checks.MIXED % 33 == 0 and (price.SPAN-1)//checks.MIXED + 2 <= 683
    assert (price.SPAN-1)//checks.PLAIN + 1 == 683
    assert min(low for low, _, _ in phases.values()) >= 298*price.SPAN
    assert 298+(318-298)*683+1 == 13959
    return phases, cases, distinct_histogram(columns, rows, live, phases)


def pilot(data, pooled, upper, relative):
    """Only qualify replication after the relative and both absolute tests pass."""
    phases, cases, hist = data
    if len(pooled) != 2 or len(upper) != 2 or any(u < t for t, u in zip(pooled, upper)):
        raise ValueError("inconsistent phase observations")
    passed = True
    for label, (m, p) in (("mean", pooled), ("upper", upper)):
        unit, d = largest(phases, m, p)
        for case in cases:
            arithmetic = case.arithmetic(case.jobs*unit, m, p)
            base, stress, external = fees(case)
            distinct = case.arithmetic(expensive(hist, case.jobs, m, p), m, p)
            assert distinct <= arithmetic
            passed &= arithmetic+stress < case.cap
            print(label, case.density, "d", d, "ordinary, stressed, integration, distinct integration, cap",
                  *(round(cost, 6) for cost in (arithmetic+base, arithmetic+stress,
                    arithmetic+external, distinct+external, case.cap)))
    print("Relative, absolute, qualify for matched replication", relative, passed, relative and passed)
    return relative and passed


def small_controls():
    groups = {1: (2, np.array([6, 3, 1])), 2: (1, np.array([5, 4, 0])),
              4: (1, np.array([3, 3, 2]))}
    rows = [(m, p) for p, (origin, counts) in groups.items()
            for m, count in enumerate(-np.diff(counts, append=0), origin) for _ in range(count)]
    for a in range(1, 10):
        for b in range(1, 10):
            m, p = D(a)/7, D(b)/11
            ordered = sorted((x*m+y*p for x, y in rows), reverse=True)
            for n in range(1, len(rows)+1):
                assert abs(expensive(groups, n, m, p)-sum(ordered[:n])) < D("1e-48")
    for n, m, p in ((0, 1, 1), (15, 1, 1), (1, 0, 1), (1, 1, -1), (1, "NaN", 1)):
        try:
            expensive(groups, n, D(m), D(p))
        except ValueError:
            continue
        raise RuntimeError("invalid rate or quota accepted")
    print("Small prefixes, rejected controls", 81*len(rows), 5)


def audit():
    small_controls()
    data = inputs()
    phases, cases, hist = data
    for m, p in ((price.MIXED, price.PLAIN), (D("6.20"), D("6.10"))):
        unit, d = largest(phases, m, p)
        for case in cases:
            main = case.arithmetic(case.jobs*unit, m, p)
            reduced = case.arithmetic(expensive(hist, case.jobs, m, p), m, p)
            assert reduced < main
            print("Rates, density, max d, distinct savings", m, p, case.density, d, round(main-reduced, 12))
            for name, other in zip(("ordinary", "stress", "integration"), fees(case), strict=True):
                print(name, "years, distinct years, uniform % cuts to tie, distinct margin at 5%",
                      round(other+main, 6), round(other+reduced, 6),
                      *(round(100*(1-(case.cap-other)/v), 8) for v in (main, reduced)),
                      round(case.cap-other-D(".95")*reduced, 6))
    for case in cases:
        remaining = YEAR_MS*(case.cap-fees(case)[1])
        equal = remaining/(case.jobs*max(m+p for _, m, p in phases.values())+case.repeat)
        for direction in (-1, 1):
            m, p = equal+D(".05")*direction, equal-D(".1")*direction
            pooled = (33*m+32*p)/65
            assert direction*(largest(phases, m, p)[0]*case.jobs+max(m, p)*case.repeat-remaining) > 0
            assert direction*(pooled-equal) < 0
        p = equal-D(".2")
        m = min((remaining-case.jobs*y*p)/(case.jobs*x+case.repeat)
                for _, x, y in phases.values())+D(".0003")
        work = largest(phases, m, p)[0]*case.jobs
        assert m > p and work+p*case.repeat < remaining < work+m*case.repeat
        print("Density, common tie ms, wrong vs correct retry margins", case.density, round(equal, 10),
              *(round((remaining-work-rate*case.repeat)/YEAR_MS, 6) for rate in (p, m)))
    fast, slow = [D("6.1")]*2, [D("6.45")]*2
    with redirect_stdout(None):
        assert pilot(data, fast, fast, True)
        assert not pilot(data, fast, fast, False)
        assert not pilot(data, fast, slow, True)
    print("Rate-order, retry and pilot controls passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable quota and timing assertions")
    with localcontext() as context:
        context.prec = 60
        audit()
