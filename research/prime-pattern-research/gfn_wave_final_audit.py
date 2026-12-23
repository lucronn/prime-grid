"""Independent price and delivery calculation for the final-screen slot proposal."""

from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import pairwise
from math import floor

import gfn_prefix_recovery as incidents
from gfn_cell_budget import carry, tariff
from gfn_wave_slots import COUNTS, MIXED, OLD_VAL, PLAIN, WIDTHS, YEAR


HEIGHT = 333192839


def kl_limit(total, count, denominator):
    """Invert the KL test by Newton iteration from above."""
    empirical = D(count) / denominator
    target = D(10**9).ln() / total

    def cost(x):
        return (empirical * (empirical / x).ln()
                + (1 - empirical) * ((1 - empirical) / (1 - x)).ln())

    x = D(".5")
    for _ in range(30):
        gap = cost(x) - target
        if abs(gap) < D("1e-37"):
            break
        x -= gap * x * (1 - x) / (x - empirical)
    assert empirical < x and cost(x - D("1e-29")) < target < cost(x + D("1e-29"))
    return x + D("1e-29")


def survival():
    wheel, allowed = 255255, 92160
    scale = min((1 << j) // (-(-(1 << j) // wheel)) for j in range(55, 59))
    mass = kl_limit(1048576, 71719, 1048576) * 4 * allowed / scale
    quarter = (kl_limit(524288, 45453, 524288) * ((1 << 57) // wheel) * allowed
               + wheel) / (1 << 59)
    bias = kl_limit(65536, 6957103, 71719 * 65536)
    pair = kl_limit(32768, 2352463704, 71719**2 * 32768)
    charge = (bias / 20 + (-D(".95").ln() - D(".05")) * pair.sqrt()) * 360 / 43
    excess = 10 * (1 - (-charge - D(10**9).ln() / 71719).exp())
    log_rate = (D(".565536617754").ln() - mass * (D(".5") + excess)
                - quarter - D(1) / ((1 << 56) - 2))
    rate = D(floor(log_rate.exp() * 10**10)) / 10**10
    print("Late upper mass, excess, quarter, survival", *(round(x, 13) for x in
          (mass, excess, quarter, rate)))
    return rate


def exposure(k):
    # The slope of the combined exposure on the given A interval is negative.
    q = 11520000 * D(".002046745514357")
    h = D(".09674630136322")
    assert D(".43909591818812") * (k - q) < 7200000 * h and k > q
    a = D(".002452")
    joint = D(".10413824981602") + D(".43909591818812") * a
    assert joint / 2 + D(WIDTHS[0]) / HEIGHT < D(".06")
    return h * (k - 7200000 * a) / 2 + (joint - h) * (k - q) / 2


def width_credit(k, targets):
    return k * WIDTHS[-1] + sum((x - y) * min(k, t)
                                for t, (x, y) in zip(targets[:-1], pairwise(WIDTHS), strict=True))


def score_grid(cap, rate, density):
    p = D("1.781072417990198") * 79 * density / HEIGHT
    dummy = p * D(".06").exp()
    attempts, slow = incidents.capacities(cap, incidents.PAIRED)
    caps = (attempts + 5000, slow)
    checkpoints = []
    for gap in reversed(incidents.GAPS):
        k = cap - gap
        risk = incidents.pressure(k, incidents.PAIRED, caps, D(1))[0]
        assert 81 * k <= incidents.slow_limit(k)
        reciprocal = 1 / (1 - dummy)**k
        checkpoints.append((k, 1 - risk, exposure(k), (reciprocal - 1) / k))
    debit = (D(".0030042202") + D(256) / ((1 << 55) - 1) + D("1e-19")
             + D("3.6e-8") + D("8e-9") + D("1e-5") + D("1e-8") + D("1e-30"))
    assert incidents.RESIDUAL == D(".0030042202")
    rows = []
    for tick in range(500, 531):
        goals = [min(cap, count * tick // 1000) for count in COUNTS]
        if goals[-1] < cap:
            continue
        gaps = [rate - D(goal) / count for goal, count in zip(goals, COUNTS, strict=True)]
        if min(gaps) <= 0:
            continue
        loss = sum(D(".06325") / shortage for shortage in gaps)
        paid = previous = D(0)
        union_paid = union_previous = D(0)
        for k, delivery, sign, slope in checkpoints:
            tilt = (sign + D(width_credit(k, goals)) / HEIGHT) / k
            miss = (1 - p * tilt.exp())**k
            union = 1 - miss - loss * dummy
            bound = max(union, 1 - miss * (1 + loss * slope))
            assert previous <= bound <= 1
            # Evaluate the disjoint blocks by differencing success probabilities.
            paid += (bound - previous) * delivery
            union_paid += (union - union_previous) * delivery
            previous, union_previous = bound, union
        rows.append((paid - debit, tick, loss, width_credit(cap, goals), union_paid - debit))
    return max(rows), caps


def late_limits():
    result = []
    for size in OLD_VAL:
        mean = size - D(".0472") * max(0, size - D("17654.4"))
        z = D(10**10).ln() * size / (3 << 55)
        result.append(min(size, floor(mean + z + (z * z + D("1.002") * size * D(10**10).ln()).sqrt())))
    print("Valuation tails", result)
    return result


def audit(old, density, required, old_width, old_blocks, old_retries, rate, fees):
    low, high = old - 2000, old + 2000
    while high - low > 1:
        pivot = (low + high) // 2
        if score_grid(pivot, rate, density)[0][0] < required:
            low = pivot
        else:
            high = pivot
    prior = score_grid(low, rate, density)[0][0]
    (score, tick, loss, bits, union), (retries, slow) = score_grid(high, rate, density)
    assert prior < required <= score
    limits = late_limits()
    blocks = 3 * high + sum(min(high, limit) for limit in limits)
    unit = fees.overhead + (carry.MIXED * MIXED + carry.PLAIN * PLAIN) / 1000
    repeat = fees.retry + D("1.05") * carry.SPAN * PLAIN / 1000
    saving = ((old - high) * unit + (old_retries - retries) * repeat
              + (bits - old_width) * MIXED / 1000
              + (old_blocks - blocks) * carry.L * (PLAIN - MIXED) / 1000 - 172800) / YEAR
    print("Cap, tick, loss, bits, blocks, retries, slow",
          high, tick, round(loss, 12), bits, blocks, retries, slow)
    print("Scored below, above, union, saved years", *(round(x, 16) for x in
          (prior, score, union, saving)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable checks")
    with localcontext() as precision:
        precision.prec = 50
        floor_rate = survival()
        with redirect_stdout(None):
            prices = tariff(4, carry.prices())
        audit(1570382, D(1), D(".500088250030704"), 631394847015, 8276067, 3128327,
              floor_rate, prices)
        audit(1586320, D(".99"), D(".500088407581535"), 641497212067, 8339819, 3160000,
              floor_rate, prices)
