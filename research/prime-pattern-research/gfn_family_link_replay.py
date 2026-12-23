"""Recount two physical trials and price distinct jobs at every published yield."""

from collections import defaultdict
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import ceil
import json

from flint import ctx
import numpy as np

import gfn_family_link_price as estimate
import gfn_family_shared_price as campaign
from gfn_family_link_receipt import summarize
from gfn_family_link_t4 import Trial, verify
from gfn_family_shared_t4 import Trial as Shared
from gfn_family_intervals import SPAN, TICK, menu, prior, coverage
from mersenne_guarded_replay import RACE

ATTEMPT = "aced2f33eb18412c98e6b2352e0298d1"
REPORT = "81ca77382c6ecc135d4b76951ab8996aaed8d6cce4ab44cd4983ff75a41b8474"
NS = 10**9
YEAR = NS * 31_557_600
BOOKED = (6_885_231, 11_020_750, 917_122, 803_926)


def receipt(trial, attempt, digest):
    from hashlib import sha256
    folder = RACE / ("cuda-" + trial.name) / attempt
    raw = (folder/"report.json").read_bytes()
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)["trial"].splitlines()


def recount():
    # Require the full source, execution and closed-budget audits before
    # independently extracting durations from the original decimal text.
    with redirect_stdout(None):
        linked = verify(ATTEMPT)
        arithmetic, scans = estimate.archived()
    timings = defaultdict(list)
    complete = []
    for trial, attempt, digest in ((Trial, ATTEMPT, REPORT),
                                   (Shared, estimate.ATTEMPT, estimate.REPORT)):
        for entry in receipt(trial, attempt, digest):
            fields = entry.split()
            if fields[0] == "DEVICE":
                plan = int(fields[1])
            if fields[0] == "GROUP":
                complete.append(int(F(fields[5])*10**6))
            if fields[0] != "BLOCK" or fields[1] == "-1":
                continue
            arm, width = fields[3], int(fields[4])
            times = [F(v)*10**6 for v in fields[5:]]
            assert all(v.denominator == 1 for v in times)
            timings[plan, arm].append(ceil(max(times)/width))
    assert max(complete) == max(pair[1] for pair in scans.values()) == 25_725_833_174
    for (d, arm), row in timings.items():
        assert row == (arithmetic if arm in "STP" else linked)[d][arm]
    results = {}
    for mode in ("median", "maximum"):
        def worst(arms):
            def statistic(row):
                i = len(row)//2
                return row[-1] if mode == "maximum" else (row[i-1]+row[i]+1)//2
            return max(statistic(sorted(timings[d, arm])) for d in (484, 538) for arm in arms)
        prices = tuple(worst(group) for group in ("ST", "P", "C", "EUZ"))
        assert prices[2:] == summarize(linked)[mode]
        results[mode] = prices
    results["floor"] = tuple(map(max, zip(BOOKED, results["maximum"], strict=True)))
    return results, max(complete)


def span_costs(prices, scan):
    square, product, convert, compare = prices
    draw, publish = 34_324_597, 12_853_344

    def charge(s, p, images):
        return 10*NS + s*square + p*product + images*convert + 3*compare

    def cap(length):
        count = (length-1)//1537
        cost = charge(count-1, 2*count-1, count+2)
        # Recreate the two rows independently from the direct plan.
        for k in (0, 1):
            _, s, p = campaign.fees.row_plan(1537, k, 1537+k*count)
            cost += 1536*square + ceil((2*(s-1536)+3*p)*max(F(square, 2), F(product, 3)))
        return cost

    mixed = charge(4595, 1403, 663)
    plain = charge(3753, 1388, 684)
    full = cap(SPAN)
    last = max(plain+cap(426_319), 2*cap(525_057))
    classes = {}
    for b in (316, 317):
        for s in menu.SHIFTS:
            h = b-2*s+1
            classes[s+10*(b-316)] = h*mixed+(316-h)*plain+(full if b == 316 else last)
    retry = 1000*((max(mixed, full)+999)//1000)
    original = mixed + 662*draw + 663*publish
    prefix = charge(3512, 730, 340) + 339*draw + 340*publish
    final = max(scan, 3534*square+78*product)
    shared = 4*prefix+final+3*NS+48*product
    credit = 4*original-shared
    # Even with all four diagnostic comparisons and an extra vote,
    # the unchanged 120 + 1 seconds and full repeat budget suffice.
    assert 4*(3500*square+61*product+compare)+20*NS <= 120*NS
    assert 15*product+10*convert+6*compare <= NS
    initial = 1000*((316*max(mixed, plain)+2*full+999)//1000)
    repeat = ceil(F(campaign.four.repeat_seconds())*NS)
    repeat += initial - 18_352_539_048_000 + 21*(retry-58_055_971_000)
    assert repeat <= 2_400_000*NS
    print("Rates, four original spans, shared, credit ns", prices, 4*original, shared, credit)
    return classes, retry, credit


def selection(keys, groups, table, fees):
    """Apply class charges before maximizing, since they can reorder the ranks."""
    updated = {g: (draws, exports, fees[g], exits)
               for g, (draws, exports, _, exits) in table.items()}
    discounts = campaign.fees.reductions(updated, 5)
    assert int(keys.min())-int(discounts.max()) > -(1 << 63)
    assert int(keys.max())-int(discounts.min()) < 1 << 63
    reduced = keys-discounts[groups]
    anchor, values, residual = prior.prices(reduced, groups, prior.RATE)
    # A tie between different residuals could corrupt the forward optimum.
    step = int(menu.MIXED*TICK)
    assert len({int(values[np.argmax(groups == g)]) % step for g in residual}) == len(residual)
    return reduced, anchor, values


def evaluate(mode, prices, scan, policies, keys, groups, table):
    charges, retry, credit = span_costs(prices, scan)
    rates = estimate.LocalRates(*prices)
    assert list(charges.values()) == list(rates.classes())
    assert retry == rates.retry()
    reduced, anchor, values = selection(keys, groups, table, charges)
    old_retry = 58_055_971_000
    # The historical control predates the complete-scan measurement.
    if mode != "booked":
        bounds = estimate.price(rates, scan)
    loss = []
    for density, base in campaign.fees.PLANS.items():
        rows = [base, policies[density, 1, 4], policies[density, D("1.05"), 4]]
        sums = campaign.sum_by_quota(reduced, groups, density, {p.jobs for p in rows})
        for p in rows:
            deadlines = campaign.limits(p.jobs, density)
            reverse = coverage.ceilings(values, deadlines)[1]
            work = sums[p.jobs]
            assert 0 <= anchor*p.jobs+F(reverse, TICK)-work < F(p.jobs, TICK)
            # Integration charges dominate pilot charges for these schedules.
            cost = campaign.tariff(p, work, F(1)) + F(21*p.grants*(retry-old_retry), 20*YEAR)
            if p is base:
                control = cost
                continue
            assert p.before < base.score + D("1e-15") and p.score >= base.score-D("1e-15")
            fees = (121*p.grants+3*86400+(p.slots+1)*2_400_000)*NS
            keep = cost+F(fees-74*p.jobs*credit, YEAR)
            release = (82-2*p.earlier)*F(campaign.group.pair.ORDINARY)/31_557_600
            grouped = keep-release
            # Independently rebuild the total from the decimal audit's
            # original grouped accounting plus just the changed group fees.
            prior_bill = F(campaign.four.cost(p, work, F(1)))
            prior_bill += F(21*p.grants*(retry-old_retry), 20*YEAR)
            prior_bill -= F(74*p.jobs*(credit-campaign.four.group_ns()), YEAR)
            assert abs(prior_bill-grouped) < F(1, 10**42)
            if mode == "booked":
                assert round(control, 6) == F(campaign.CONTROLS[density])
                if density == 1 and p is rows[1]:
                    assert round(grouped, 6) == F("93201.854887")
                continue
            historical = F(campaign.CONTROLS[density])
            if density == 1 and p is rows[1]:
                for v, interval in ((control, bounds.individual), (grouped, bounds.grouped),
                                    (control-grouped, bounds.matched), (historical-grouped, bounds.absolute)):
                    assert interval[0] <= v <= interval[1], (v, interval)
            # Keep all independent powers. The remaining budget must beat
            # both the old price and the same-rate control before any credit.
            room = min(control, historical) - keep
            extra = room * YEAR / (74*p.jobs)
            slowdown = 100*extra / (4*(SPAN-100)*prior.RATE*10**6)
            loss.append((room, extra, slowdown))
            print(mode, density, "nominal" if p is rows[1] else "higher",
                  "control, grouped, retained, matched, room yr, spare s/group, slowdown %",
                  *(f"{float(v):.9f}" for v in (control, grouped, keep, control-grouped,
                                              room, extra/NS, slowdown)))
    if loss:
        print("Weakest", mode, *(float(v) for v in map(min, zip(*loss))))
    return loss


def main():
    scenarios, scan = recount()
    with redirect_stdout(None):
        table = campaign.fees.check_counts()
        policies = campaign.cases()
    keys, groups = campaign.fees.inventory()
    assert len(keys) == 3_603_715
    assert span_costs(BOOKED, 0)[0] == {g: row[2] for g, row in table.items()}
    evaluate("booked", BOOKED, 0, policies, keys, groups, table)
    outcomes = []
    for mode, prices in scenarios.items():
        outcomes.extend(evaluate(mode, prices, scan, policies, keys, groups, table))
    assert len(outcomes) == 18
    print("All scenarios save time under projections", all(delta > 0 for delta, _, _ in outcomes))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable pricing checks")
    with localcontext() as context, ctx.workprec(224):
        context.prec = 65
        main()
