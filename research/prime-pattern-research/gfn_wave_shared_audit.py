"""Independent replay of the final-screen shared width budget at both densities."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from functools import cache
from itertools import pairwise
from math import floor

import gfn_prefix_recovery as incidents
from gfn_cell_budget import carry, tariff
from gfn_wave_final_audit import HEIGHT, exposure, kl_limit, late_limits
from gfn_wave_slots import COUNTS, MIXED, PLAIN, WIDTHS, YEAR


def mean_floors():
    """Compute the two sign corrections independently on each measured prefix."""
    bias = kl_limit(65536, 6957103, 71719 * 65536)
    square = kl_limit(32768, 2352463704, 71719**2 * 32768)
    harmonic = kl_limit(1048576, 71719, 1048576) * 4 * 92160 / 255254
    quarter = (kl_limit(524288, 45453, 524288) * ((1 << 57) // 255255) * 92160
               + 255255) / (1 << 59)
    tails = ((92218, D(".002436838426310"), D(".000687653008071"),
              D("1.10616559472751"), 22),
             (71719, bias, square, harmonic, 55))
    rate = []
    for count in COUNTS:
        cost = quarter
        for columns, positive, moment, mass, shift in tails:
            loss = positive / 20 + (-D(".95").ln() - D(".05")) * moment.sqrt()
            log_factor = D("1e-9").ln() / columns - loss * 3600000 / count
            miss = 10 * (1 - log_factor.exp())
            cost += mass * (D(".5") + miss) + D(1) / ((2 << shift) - 2)
        rate.append(D(floor((-cost).exp() * 10**10)) / 10**10)
    assert rate == sorted(rate) and min(rate) > D(".5324394399")
    print("Prefix means", *(str(x) for x in rate))
    return rate


def shortage(goal, count, rate):
    """Equivalent noncancelling first-moment bound on the positive hinge."""
    variance = D(".253") * count
    excess = count * rate - goal
    return variance / (2 * ((excess**2 + variance).sqrt() + excess))


def credit(k, goals):
    used = bits = 0
    for width, goal in zip(WIDTHS, goals, strict=True):
        end = min(k, goal)
        assert used <= end
        bits += width * (end - used)
        used = end
    assert used == k
    return bits


def score_grid(cap, density, rates):
    p = D("1.781072417990198") * 79 * density / HEIGHT
    artificial = p * D(".06").exp()
    attempts, slow = incidents.capacities(cap, incidents.PAIRED)
    caps = (attempts + 5000, slow)
    checkpoints = []
    for gap in reversed(incidents.GAPS):
        k = cap - gap
        risk = incidents.pressure(k, incidents.PAIRED, caps, D(1))[0]
        assert 81 * k <= incidents.slow_limit(k)
        checkpoints.append((k, 1 - risk, exposure(k), 1 / (1 - artificial)**k))
    assert all(0 <= y[1] <= x[1] <= 1 for x, y in pairwise(checkpoints))
    debit = (incidents.RESIDUAL + D(256) / ((1 << 55) - 1) + D("1e-19")
             + D("3.6e-8") + D("8e-9") + D("1e-5") + D("1e-8") + D("1e-30") + D("16e-9"))
    outcomes = []
    for tick in range(-8, 9):
        offset = D(tick) / 4
        goals = [min(cap, floor(c * r + offset * (D(".253") * c).sqrt()))
                 for c, r in zip(COUNTS[:-1], rates[:-1], strict=True)] + [cap]
        expected = [shortage(goal, count, rate)
                    for goal, count, rate in zip(goals, COUNTS, rates, strict=True)]
        missing_bits = sum((hi - lo) * loss for (hi, lo), loss in
                           zip(pairwise(WIDTHS), expected[:-1], strict=True))
        missing_jobs = expected[-1] + 1 + missing_bits / (320000000 - WIDTHS[0])
        bit_risk = artificial * missing_bits / HEIGHT
        score = -debit
        previous = D(0)
        for k, delivery, lift, reciprocal in checkpoints:
            tilt = (lift + D(credit(k, goals)) / HEIGHT) / k
            assert 0 < tilt < D(".06")
            miss = (1 - p * tilt.exp())**k
            union = artificial * missing_jobs + bit_risk
            chord = miss * (reciprocal - 1) * missing_jobs / k + reciprocal * bit_risk
            bound = 1 - miss - min(union, chord)
            assert previous <= bound <= 1
            score += (bound - previous) * delivery
            previous = bound
        outcomes.append((score, offset, credit(cap, goals), missing_jobs, missing_bits))
    return outcomes, caps


def replay(rates, limits, fees, density, required, old_cap, old_bits, old_blocks, old_retries):
    @cache
    def grid(cap):
        return score_grid(cap, density, rates)

    low, high = old_cap - 500, old_cap + 500
    while high - low > 1:
        middle = (high + low) // 2
        if max(grid(middle)[0])[0] >= required:
            high = middle
        else:
            low = middle
    prior = max(grid(low)[0])[0]
    options, (retries, slow) = grid(high)
    score, shift, bits, jobs, deficit = max(options)
    assert prior < required <= score
    cheapest = max((row for row in options if row[0] >= required), key=lambda row: row[2])
    blocks = 3 * high + sum(min(high, count) for count in limits)
    base = fees.overhead + (carry.MIXED * MIXED + carry.PLAIN * PLAIN) / 1000
    assert base * 1000 > 320000000 * MIXED and PLAIN > MIXED
    retry = fees.retry + D("1.05") * carry.SPAN * PLAIN / 1000
    saved = ((old_cap - high) * base + (old_retries - retries) * retry
             + (bits - old_bits) * MIXED / 1000
             + (old_blocks - blocks) * carry.L * (PLAIN - MIXED) / 1000 - 86400) / YEAR
    extra = (cheapest[2] - bits) * MIXED / (1000 * YEAR)
    print("Cap, offset, bits, blocks, retries, slow", high, shift, bits, blocks, retries, slow)
    print("Missing jobs and bits", round(jobs, 12), round(deficit, 6))
    print("Previous and passing scores, saving", round(prior, 16), round(score, 16), round(saved, 10))
    print("Lowest price offset, score, bits, additional saving",
          cheapest[1], round(cheapest[0], 16), cheapest[2], round(extra, 10))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with localcontext() as context:
        context.prec = 50
        with redirect_stdout(None):
            fees = tariff(4, carry.prices())
            limits = late_limits()
        floors = mean_floors()
        for rates in (floors, [D(".5324394399")] * len(COUNTS)):
            replay(rates, limits, fees, D(1), D(".500088250030704"),
                   1570087, 734219754808, 8197557, 3127740)
            replay(rates, limits, fees, D(".99"), D(".500088407581535"),
                   1585954, 736371552040, 8246607, 3159272)
