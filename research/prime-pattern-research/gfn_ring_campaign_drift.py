"""Identify the split/ring timing ratio under a within-pair log drift limit."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from dataclasses import dataclass
from fractions import Fraction
from math import exp, log

import gfn_midpoint_replay as midpoint
import gfn_ring_campaign_replay as campaign
from gfn_warp_vector_replay import O, P, V, Q, ORDERS, total
from gfn_wave_valuation import RINGS


def contrast(order, values):
    """Cancel slot polynomials up to degree two within one four-arm visit."""
    o, p, v, q = (order.index(str(arm)) for arm in range(4))
    assert o+v == p+q == 3
    slope = Fraction(v-o, q-p)
    return values[V]-values[O]-slope*(values[Q]-values[P])


def controls():
    """Test a basis for each nuisance term and both signs at the sharp endpoint."""
    for order, sign in zip(ORDERS, (1, 1, -1, -1), strict=True):
        positions = [order.index(str(arm)) for arm in range(4)]
        factor = 1 if positions[V] in (0, 3) else 3
        for degree in range(4):
            actual = contrast(order, [p**degree for p in positions])
            assert actual == (Fraction(6*sign, factor) if degree == 3 else 0)
        for slot in range(4):
            forward = contrast(order, [int(p == slot) for p in positions])
            reverse = contrast(order[::-1], [int(3-p == slot) for p in positions])
            assert forward+reverse == 0
    for delta in range(-5, 6):
        for bias in range(-5, 6):
            outer = 17-3*bias+Fraction(delta, 2)
            inner = 17+Fraction(bias, 3)+Fraction(delta, 6)
            assert (outer+9*inner)/10 == 17+Fraction(delta, 5)


@dataclass(frozen=True)
class Cell:
    weight: float
    estimate: float
    low: float
    high: float
    required: float


def cell(rows):
    """Use all three reversed pairs on exactly one input and one phase."""
    rows = sorted(rows, key=lambda row: row.cycle)
    assert [row.cycle for row in rows] == list(range(4, 10))
    outer, inner = [], []
    for first, second in zip(rows[::2], rows[1::2], strict=True):
        assert first.order == second.order[::-1]
        group = inner if first.bracketed else outer
        values = [contrast(row.order, [log(x) for x in row.rates]) for row in (first, second)]
        group.append(sum(values)/2)
    assert sorted((len(outer), len(inner))) == [1, 2]

    def combine(stat):
        return (stat(outer)+9*stat(inner))/10

    # For a fixed bound delta, intersect all outer intervals of radius
    # delta/2 and inner intervals of radius delta/6 before taking weights.
    required = max(max(outer)-min(outer), 3*(max(inner)-min(inner)))
    estimate = combine(lambda group: sum(group)/len(group))
    low, high = combine(max), combine(min)
    assert low-required/5 <= high+required/5+1e-14
    return Cell(float(total(rows, O)), estimate, low, high, required)


def summarize(label, cells):
    mass = sum(c.weight for c in cells)
    fit = max(c.required for c in cells)

    def ratio(key):
        return sum(c.weight*exp(getattr(c, key)) for c in cells)/mass

    estimate = ratio("estimate")
    best = ratio("low")*exp(-fit/5)
    worst = ratio("high")*exp(fit/5)
    erase = max(fit, -5*log(ratio("high")))
    assert best <= worst+1e-14
    values = (100*(1-estimate), fit, erase, 100*(1-worst), 100*(1-best))
    print(label, sum(c.estimate < 0 for c in cells), "/", len(cells),
          *(f"{value:.7f}" for value in values))


def extremes(rows, by_position):
    """Compare the worst split visit to the best original visit at equal input."""
    split = ring = wins = 0
    minimum = 100
    for phase in (0, 1):
        for part in range(12):
            group = [row for row in rows if row.phase == phase and row.part == part]
            assert len(group) == 6
            for slot in (range(4) if by_position else [None]):
                def times(arm):
                    return [row.rate(arm)*row.count for row in group
                            if slot is None or row.order[slot] == str(arm)]

                left, right = times(V), times(O)
                assert len(left) == len(right) and left
                slow, fast = max(left), min(right)
                split += slow
                ring += fast
                wins += slow < fast
                minimum = min(minimum, 100*(1-slow/fast))
    print("Fixed position" if by_position else "Any position", "wins", wins,
          "pooled %", round(100*(1-split/ring), 6), "minimum %", round(minimum, 6))


def order_effect(rows):
    """Decompose the direct V-before-O ratio with the O time at V's slot."""
    lookup = {(row.cycle, row.part): row for row in rows}
    early = [row for row in rows if row.order.index(str(V)) < row.order.index(str(O))]
    reversed_rows = [lookup[row.cycle ^ 1, row.part] for row in early]
    assert len(early) == len(reversed_rows) == 36
    for first, second in zip(early, reversed_rows, strict=True):
        assert first.order.index(str(V)) == second.order.index(str(O))
        assert first.order.index(str(O)) == second.order.index(str(V))
    original_early = total(reversed_rows, O)
    original_late = total(early, O)
    matched = total(early, V)/original_early
    exposure = original_early/original_late
    print("Phase", rows[0].phase, "early V saving at equal slots %, early O penalty %, direct saving %",
          round(100*(1-matched), 6), round(100*(exposure-1), 6), round(100*(1-matched*exposure), 6))


def analyze(label, reader, point, key):
    with redirect_stdout(None):
        run = reader.replay(point, key)
    both = []
    for phase in (0, 1):
        group = run.scored(phase)
        cells = [cell([row for row in group if row.part == part]) for part in range(12)]
        summarize(label+" "+("plain" if phase else "mixed"), cells)
        both.extend(cells)
    summarize(label+" pooled", both)
    if reader is campaign.parser:
        for phase in (0, 1):
            order_effect(run.scored(phase))
        rows = run.scored(0)+run.scored(1)
        extremes(rows, by_position=False)
        extremes(rows, by_position=True)
        for order in ORDERS:
            group = [row for row in rows if row.order == order]
            assert len(group) == 36
            print(order, "wins", sum(row.rate(V)<row.rate(O) for row in group),
                  "saved %", round(100*(1-total(group,V)/total(group,O)), 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--four")
    cli.add_argument("--one")
    args = cli.parse_args()
    controls()
    print("Study, phase, wins, saving %, minimum delta, erase delta, savings % at minimum delta (lo hi)")
    for point, key in RINGS:
        analyze("previous "+point, campaign.sustained.parser, point, key)
    analyze("midpoint", midpoint.parser, "four", "b1be58b0d5fc4362846882428d6724fb")
    for point, key in vars(args).items():
        if key:
            analyze("split "+point, campaign.parser, point, key)
