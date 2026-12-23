"""Bound prepaid and expected work on the joint GFN schedule with ordered launches."""

from bisect import bisect_left
from contextlib import redirect_stdout
from dataclasses import replace
from decimal import Decimal as D, ROUND_FLOOR, localcontext
from itertools import pairwise, product
from math import ceil
from time import process_time

from flint import arb, ctx

import gfn_joint_exposure as joint
from gfn_joint_exposure import campaign, cyclic, mass


recovery = campaign.conditioned.RECOVERY
YEAR = campaign.YEAR
SURVIVAL = D(".89")
TAIL = 2*campaign.gram.RISK
CUTOFF = cyclic.START-1


def boundaries(n, width, gaps=recovery.GAPS):
    """Split each old block separately. Stops are exclusive, ranks start at zero."""
    if width < 1 or not gaps or gaps[0] != 0 or gaps[-1] >= n:
        raise ValueError("invalid batch width, gaps or quota")
    previous = 0
    for gap in reversed(gaps):
        end = n-gap
        if end <= previous:
            raise ValueError("checkpoints must increase")
        yield from range(previous+width, end, width)
        yield end
        previous = end


def bookings(kept, ends):
    """Yield nonempty slices of the frozen retained ranks, awaiting each next request."""
    if not ends or ends[0] <= 0 or any(x >= y for x, y in pairwise(ends)):
        raise ValueError("invalid rank boundaries")
    if len(kept) and (kept[0] < 0 or kept[-1] >= ends[-1] or
                      any(x >= y for x, y in pairwise(kept))):
        raise ValueError("retained ranks must increase within the original quota")
    first = 0
    for end in ends:
        stop = bisect_left(kept, end, first)
        if first != stop:
            yield slice(first, stop)
            first = stop


def check_dispatch():
    examples = omitted = 0
    for n in range(4, 8):
        gaps = (0, 1, n-3) if n > 4 else (0, 1)
        for live in product((0, 1), repeat=n):
            ranks = [i for i, value in enumerate(live) if value]
            for cap in range(len(ranks)+1):
                for start in range(max(1, len(ranks))):
                    kept = list(cyclic.retained(ranks, cap, start))
                    omitted += len(kept) < len(ranks)
                    counts = []
                    for width in (n, 2, 1):
                        ends = tuple(boundaries(n, width, gaps))
                        blocks = [kept[s] for s in bookings(kept, ends)]
                        assert [i for group in blocks for i in group] == kept
                        assert all(0 < len(group) <= width for group in blocks)
                        # Include exhaustion and every potential first winning rank.
                        charged = []
                        for winner in [*kept, n]:
                            total = 0
                            for group in blocks:
                                total += len(group)
                                if winner in group:
                                    break
                            end = next((j for j in ends if winner < j), n)
                            assert total == sum(i < end for i in kept)
                            serial = len(kept) if winner == n else kept.index(winner)+1
                            assert 0 <= total-serial < width
                            charged.append(total)
                            examples += 1
                        counts.append(charged)
                    assert all(a >= b >= c for a, b, c in zip(*counts, strict=True))
    assert omitted
    for bad in ((1, 1), (-1,), (2, 0), (5,)):
        try:
            list(bookings(bad, (2, 5)))
        except ValueError:
            continue
        raise AssertionError("bad ranks accepted")
    print("Dispatch outcomes, selections with omissions", examples, omitted)


def check_hinges():
    """Every event on a four-point space, including selection by the realized count."""
    cases = 0
    for values in product(range(4), repeat=4):
        mean = D(sum(values))/4
        variance = sum((x-mean)**2 for x in values)/4
        for event in product((0, 1), repeat=4):
            weight = D(sum(event))/4
            charged = D(sum(v*e for v, e in zip(values, event, strict=True)))/4
            assert charged >= weight*mean-variance.sqrt()/2-D("1e-50")
            for cap in range(4):
                excess = D(sum(max(0, x-cap) for x in values))/4
                assert charged <= weight*cap+excess
                cases += 1
    print("Finite dependent hinge controls", cases)


def upper_mass():
    gram, quarter = campaign.gram, mass.sample
    turns, factor = gram.strata(False)
    old = gram.endpoint(D(gram.OBSERVED[83][0])/gram.DRAWS, gram.DRAWS, True)
    old *= D(len(turns)*gram.ALLOWED)/factor
    partial = gram.endpoint(D(quarter.OBSERVED[0])/quarter.TRIALS, quarter.TRIALS, True)
    partial *= D(quarter.BLOCKS*quarter.ALLOWED)/quarter.START
    partial += D(quarter.LENGTH % quarter.PERIOD)/quarter.START
    assert old+partial < 1-SURVIVAL
    print("Harmonic uppers, sum", *(round(x, 16) for x in (old, partial, old+partial)))


def removal_lines(terms):
    """Each affine function lower-bounds the corresponding endpoint in shortfall."""
    first, intercept, slope = terms
    assert first > arb(".09674630136321")
    assert intercept > arb(".104138249816") and slope > arb(".43909591818")
    h = 1-(-D(".09674630136321")/2).exp()
    b = 2*mass.sample.SIZE**2*joint.QUARTER_SHORTFALL
    lines = []
    for x in (D(0), joint.MAX_SHORTFALL):
        a = 2*campaign.paired.POPULATION*x
        total = D(".104138249816")+D(".43909591818")*x
        assert 0 <= a < b and total > D(".09674630136321")
        lines.append(((b-a)*h, 1-(-total/2).exp()))
    return h, b, 2*campaign.paired.POPULATION*joint.MAX_SHORTFALL, lines


def prefix_limit(k, cap, terms):
    """Upper threshold and unconditional excess allowance for paid positions up to k."""
    h, b, a, lines = terms
    removed = max(D(0), (k-a)*h) if k < b else min(y+(k-b)*z for y, z in lines)
    removed = removed.quantize(D("1e-9"), rounding=ROUND_FLOOR)
    assert 0 <= removed < D(k)/2
    mean = k-removed
    sigma = (mean*removed/k).sqrt()
    limit = min(cap, k, ceil(mean+4*sigma))
    if limit == min(k, cap):
        return limit, D(0)
    replacement = D(k)*(k-1+34912)/(2*CUTOFF)
    return limit, sigma*D(-9).exp()/4+replacement


def prefix_delivery(case, inputs, terms):
    n = case.intended
    with redirect_stdout(None):
        base = campaign.prior.phase.build(4, case.density, campaign.carry.prices())
        _, _, _, lost, _, fill, gross = campaign.budget.cycle(
            n, case.density, inputs[0], base.old_price, campaign.PLAN)
        rate = joint.removal(n, terms)
    result, slow, _, omission = cyclic.capped_plan(
        case, inputs, n, rate, case.jobs, fill, gross, mass.DEBIT+joint.DEBIT)
    assert result == case
    limits = case.retries, slow
    p = campaign.budget.models.prime_rate(case.density)
    shortest = p*recovery.height.HEIGHT/recovery.height.MINIMUM
    debits = (recovery.RESIDUAL+campaign.budget.TAIL+D("1e-19")+campaign.pool.DEBIT
              +mass.DEBIT+joint.DEBIT+omission)
    # Corrections from earlier blocks retain the original, lower failure risks.
    blocks = []
    previous = D(0)
    credit = D(0)
    before = D(0)
    for end in boundaries(n, n):
        risk = recovery.pressure(min(end, case.jobs), recovery.PAIRED, limits, D(1))[0]
        assert previous <= risk <= 1
        credit += (risk-previous)*before
        blocks.append((end, risk, credit))
        before = recovery.prefix_floor(n, n-end, p, shortest, fill, gross)
        previous = risk

    def lower(k):
        _, risk, credit = next(row for row in blocks if row[0] >= k)
        cdf = recovery.prefix_floor(n, n-k, p, shortest, fill, gross)
        return max(D(0), (1-risk)*cdf+credit-debits)

    assert abs(lower(n)-case.score) < D("1e-47")
    return lower, lost+omission*case.jobs


def charge(case, inputs, jobs):
    """Charge all common reserves even when the initial list ends early."""
    width, low = campaign.conditioned.discounts(jobs, *inputs[:3])
    _, high = campaign.valuation_limits(campaign.prior.phase.HIST, jobs)
    selected = replace(case, jobs=jobs, width=width, low=low, high=high)
    return selected.price(cyclic.MIXED, cyclic.PLAIN).total


def suffix_floor(size):
    """Paid work left in the first old block before trims and cyclic omissions."""
    floor = max(0, int(SURVIVAL*size)-1200)
    if not floor:
        return 0, D(0)
    rate = D(".012")
    exponent = -1-1200*rate+(1-SURVIVAL)*size*(rate.exp()-1-rate)
    replacement = D(size)*(size-1+34912)/(2*CUTOFF)
    return floor, exponent.exp()/rate+replacement


def first_block(ends, first, delivery, missing):
    """Give credit only for paid ranks skipped inside the very first old block."""
    by_batch = [D(0), D(0)]
    suffix = D(0)
    previous = 0
    threshold, _ = suffix_floor(first)
    for k in ends:
        probability = max(D(0), delivery(previous)-TAIL) if previous else D(0)
        size = k-previous
        for index, diagonal in enumerate((D(".25"), SURVIVAL*(1-SURVIVAL))):
            variance = diagonal*size+D(size)*(size-1)*169/CUTOFF
            benefit = SURVIVAL*size*probability-variance.sqrt()/2
            by_batch[index] += max(0, benefit)
        # Charge all suffix deficits once. On a realized path only the
        # suffix following the first successful end needs its allowance.
        current, penalty = suffix_floor(first-k)
        suffix += (threshold-current)*probability-penalty
        previous, threshold = k, current
        if k == first:
            break
    assert previous == first and threshold == 0
    return tuple(max(D(0), value-missing) for value in (*by_batch, suffix))


def evaluate(case, fee, inputs, lines, delivery, missing, width):
    n, cap = case.intended, case.jobs
    ends = tuple(boundaries(n, width))
    full = case.price(cyclic.MIXED, cyclic.PLAIN).total+fee
    assert charge(case, inputs, cap)+fee == full
    service = D(3600+len(ends))/YEAR
    coarse = expected = D(cap)
    hinges = D(0)
    saved = D(0)
    previous_cost = charge(case, inputs, 0)
    prior = limit = 0
    probability = D(0)
    for k in ends:
        threshold, allowance = prefix_limit(k, cap, lines) if k < n else (cap, D(0))
        assert limit <= threshold
        coarse -= (min(k, cap)-min(prior, cap))*probability
        expected -= (threshold-limit)*probability
        hinges += allowance
        cost = charge(case, inputs, threshold)
        assert cost >= previous_cost
        saved += (cost-previous_cost)*probability
        previous_cost = cost
        prior, limit = k, threshold
        updated = delivery(k)
        assert probability <= updated
        probability = updated
    expected += hinges
    assert expected <= coarse <= cap
    # Price excess jobs at the largest marginal of the concave total charge.
    price_one = charge(case, inputs, 1)-charge(case, inputs, 0)
    minimum = campaign.carry.MIN_STEPS*min(cyclic.MIXED, cyclic.PLAIN)/(1000*YEAR)
    assert price_one >= charge(case, inputs, cap)-charge(case, inputs, cap-1) >= minimum > 0
    average = full+service-saved+hinges*price_one
    lower = first_block(ends, n-recovery.GAPS[-1], delivery, missing)
    print("Width, batches, hard price, cap-only mean jobs, hinges, improved mean jobs, mean price",
          width, len(ends), *(round(v, 9) for v in (full+service, coarse, hinges, expected, average)))
    if width < n:
        difference = lower[2]*minimum-service
        print("Worst excess reservation over one-at-a-time, jobs and T4-years",
              width-1, round((width-1)*price_one+service, 9))
        print("Avoided loose/sharp/suffix, job floor, saved years, idle days per slot per batch",
              *(round(v, 8) for v in (*lower, minimum, difference,
                                      difference*YEAR/(width*len(ends)*86400))))
        assert 100000 < lower[0] <= lower[1] <= lower[2] and difference > 6500
        assert average < 84000
    else:
        assert lower == (0, 0, 0)
    return lower[2]


def study():
    check_dispatch()
    check_hinges()
    upper_mass()
    with redirect_stdout(None):
        plans = joint.study()
        inputs = cyclic.schedule_inputs()
        terms = joint.exposure(inputs)
    lines = removal_lines(terms)
    for case, fee in plans:
        lower, missing = prefix_delivery(case, inputs, terms)
        print("Density, score, quota, retries, early shortage plus omission",
              case.density, round(lower(case.intended), 15), case.jobs, case.retries, round(missing, 9))
        saved = [evaluate(case, fee, inputs, lines, lower, missing, width)
                 for width in (case.intended, 1024, 8192)]
        assert saved[1] >= saved[2] and saved[1] >= (119000 if case.density == 1 else 122000)
        start = process_time()
        ranks = range(case.jobs)
        for width in (1024, 8192):
            cuts = tuple(boundaries(case.intended, width))
            booked = sum(s.stop-s.start for s in bookings(ranks, cuts))
            assert booked == case.jobs
        print("Physical-size booking checks, CPU seconds", round(process_time()-start, 6))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all checks")
    with localcontext() as context, ctx.workprec(192):
        context.prec = 60
        study()
