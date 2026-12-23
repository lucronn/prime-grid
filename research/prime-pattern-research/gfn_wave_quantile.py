"""Bound fine 46-bit survivor ranks by the archived 40-bit order statistics."""

import argparse
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, localcontext, ROUND_FLOOR
from hashlib import sha256
from itertools import combinations, pairwise, product
from pathlib import Path

from flint import arb, ctx

import gfn_wave_shared as shared
from gfn_progression_supply import census
from gfn_shift_four import ENDS, PLAN
from gfn_valuation_order import length
from gfn_wave_final import SURVIVORS


SUBDIVISIONS = 32
DATA = Path(__file__).with_suffix(".txt")
BASE = D(".61167")


def ranks(parts):
    """Pairs of target 46-bit ranks and conservative 40-bit ranks, both one-based."""
    previous = 0
    for end, size in zip(PLAN.counts, SURVIVORS, strict=True):
        for j in range(1, parts+1):
            rank = previous+j*(size-previous)//parts
            yield rank, end-size+rank
        previous = size


def extract():
    with redirect_stdout(None):
        rows = census()
    assert sha256(rows).hexdigest() == "fef89666b4304b2f64ffee7a57272a42be50e28c234b13f2d4fd8a3d8d7b2740"
    points = [int(rows[c-1]) for _, c in ranks(SUBDIVISIONS)]
    assert tuple(points[SUBDIVISIONS-1::SUBDIVISIONS]) == ENDS
    return "".join(" ".join(map(str, points[i:i+SUBDIVISIONS]))+"\n"
                   for i in range(0, len(points), SUBDIVISIONS))


def controls():
    rank_cases = sharp = wrong = moments = 0
    for n in range(1, 10):
        for survivors in range(1, n+1):
            for seq in combinations(range(1, n+1), survivors):
                for i, rank in enumerate(seq, 1):
                    bound = n-survivors+i
                    assert rank <= bound
                    sharp += rank == bound
                    wrong += rank > (n*i+survivors-1)//survivors
                    rank_cases += 1
    assert wrong and sharp
    for entries in product(range(3), repeat=5):
        largest = sorted(entries, reverse=True)
        for r in range(1, 6):
            total = sum(largest[:r])
            for size in range(1, 6):
                for subset in combinations(entries, size):
                    assert r*sum(subset) <= total*max(r, size)
                    moments += 1
    print("Rank cases, sharp, failed interpolation, subset bounds", rank_cases, sharp, wrong, moments)


def floors(counts, reference):
    # Upper endpoints used by the eight witnesses. These loose brackets
    # suffice to check the common base and the maximum loss on a single row.
    gram = shared.final.gram
    sample = shared.final.mass.sample
    turns, factor = gram.strata(False)
    late = shared.final.upper(gram.DRAWS, gram.OBSERVED[83][0], gram.DRAWS)*len(turns)*gram.ALLOWED/factor
    rate = shared.final.upper(sample.TRIALS, sample.OBSERVED[0], sample.TRIALS)
    quarter = (rate*sample.BLOCKS*sample.ALLOWED+sample.PERIOD)/sample.START
    both = D("1.10616559472751")+late
    remainder = D(1)/(2*(shared.final.FIRST-1))
    assert BASE < both/2+quarter+remainder < both+quarter+remainder < D("1.216")
    known = dict(zip(SURVIVORS, reference, strict=True))
    anchors = [(n, -b.ln()-BASE) for n, b in known.items()]
    assert all(cost > 0 for _, cost in anchors)
    rates = []
    for m in counts:
        # The d=.61167 baseline leaves nonnegative excess on every row.
        size, loss = min(anchors, key=lambda row: row[1]*max(m, row[0]))
        cost = BASE+loss*max(m, size)/m
        if m in known:
            b = known[m]
            assert abs(cost+b.ln()) < D("1e-50")
        elif size <= m:
            # This witness already controls the mean on every larger set.
            b = known[size]
        else:
            b = (-min(D("1.216"), cost)).exp().quantize(D("1e-10"), rounding=ROUND_FLOOR)
            # A single witness suffices even for a tie in the minimization.
            base = arb(str(BASE))
            penalty = -arb(str(known[size])).log()-base
            bound = base+penalty*max(m, size)/m
            assert (arb(str(b)) < (-bound).exp()
                    or arb(str(b)) < arb("-1.216").exp())
        rates.append(b)
    assert rates == sorted(rates)
    return rates


BASELINES = (
    shared.Reference(D(1), D(".500088250030704"), 1569989, 3127546, 753147829030, 8197165,
                     D("112759.1923044002")),
    shared.Reference(D(".99"), D(".500088407581535"), 1585854, 3159074, 755737647495, 8246307,
                     D("113882.7491929982")),
)


def price(ref, bill, groups, counts, widths, rates, parts):
    previous = shared.Campaign(ref.density, ref.jobs, ref.jobs, ref.retries, ref.required,
                               ref.width, 3*ref.jobs, ref.blocks, bill)
    old = previous.price(*shared.RATES)
    assert abs(old.total+3*shared.final.DAY-ref.total) < D("1e-8")
    selected, prior, best, best_offset = shared.crossing(
        ref, rates, previous, groups, counts, widths, radius=800)
    plan, offset, deficit, missing, slow, _ = selected
    after = plan.price(*shared.RATES)
    extra = int(parts > 1)*shared.final.DAY
    total = after.total+3*shared.final.DAY+extra
    saved = ref.total-total
    old_score, targets, _, _, _ = shared.score(ref.jobs, rates, ref.density, offset, counts, widths)
    fixed = replace(previous, width=shared.final.width(ref.jobs, targets, widths))
    direct = old.primary-fixed.price(*shared.RATES).primary-extra
    print("Density, cap, best and selected offsets, saved jobs",
          ref.density, plan.jobs, best_offset, offset, ref.jobs-plan.jobs)
    print("Prior, best, selected, same quota", *(round(x, 16) for x in
          (prior, best, plan.score, old_score)))
    print("Width, blocks, retries, slow, missing bits, missing jobs", plan.width, plan.high,
          plan.retries, slow, round(deficit, 3), round(missing, 9))
    print("T4-years initial, retries, total, direct, quota, saved, %, ratio", *(round(x, 10) for x in
          (after.primary, after.retries, total, direct, saved-direct, saved,
           100*saved/ref.total, ref.total/total)))
    assert old_score >= ref.required and prior < ref.required <= plan.score
    if parts == 1:
        assert (plan.jobs, plan.width, plan.retries) == (ref.jobs, ref.width, ref.retries)
        assert abs(saved) < D("1e-8")
    if parts == SUBDIVISIONS:
        print("Clears 15-year target", saved > 15)


def study():
    controls()
    raw = DATA.read_bytes()
    assert sha256(raw).hexdigest() == "3214cc23807e2a86dbf873e98914850d625966e7342af0af911b6fdf49659da6"
    points = [int(x) for x in raw.split()]
    assert tuple(points[SUBDIVISIONS-1::SUBDIVISIONS]) == ENDS
    assert len(points) == SUBDIVISIONS*len(ENDS) and all(x < y for x, y in pairwise(points))
    with redirect_stdout(None):
        shared.final.wave.certify()
        reference = shared.prefix_floors()
        bill = replace(shared.tariff(4, shared.carry.prices()), screen=shared.SCREEN)
    groups = [shared.final.limits(t) for t in (1642053, 1062879, 587870, 236528, 83482, 23780)]
    counts = [m for m, _ in ranks(SUBDIVISIONS)]
    assert counts == sorted(set(counts))
    rates = floors(counts, reference)
    widths = [shared.carry.HEIGHT-1-length(16*value) for value in points]
    assert all(a >= b > 0 for a, b in pairwise(widths))
    assert widths[0] < shared.P < shared.carry.MIXED
    assert tuple(widths[SUBDIVISIONS-1::SUBDIVISIONS]) == shared.WIDTHS
    for parts in (1, 4, 16, SUBDIVISIONS):
        step = SUBDIVISIONS//parts
        take = slice(step-1, None, step)
        assert list(ranks(SUBDIVISIONS))[take] == list(ranks(parts))
        print("Subdivisions, first width and first rate", parts, widths[step-1], rates[step-1])
        for ref in BASELINES:
            price(ref, bill, groups, counts[take], widths[take], rates[take], parts)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all rank and cost checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--census", action="store_true", help="recheck the 40-bit list and archived endpoints")
    args = parser.parse_args()
    with localcontext() as decimal, ctx.workprec(192):
        decimal.prec = 60
        if args.census:
            assert extract() == DATA.read_text()
            print("Sorted 40-bit list and all archived endpoints match")
        study()
