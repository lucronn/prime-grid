"""Independent replication of weighted GFN survival and prefix overflow bounds."""

from argparse import ArgumentParser
from contextlib import redirect_stdout
from decimal import Decimal as D, ROUND_FLOOR, localcontext
from hashlib import sha256
from itertools import product
from random import Random

import gmpy2 as mp
import numpy as np
from flint import fmpz

import gfn_dither_budget as budget
import gfn_dither_export_replay as trial
import gfn_doubled_order as grid
import gfn_height_gain as height
import gfn_prefix_recovery as recovery
import gfn_prime_dependence as models
import gfn_sign_prefix as signs
import gfn_survival_product as units
import gfn_transition_budget as prices
import gfn_valuation_order as order
from gfn_bases import FLOOR, YEAR


RISK = D("1e-10")
LOWER = D("1.655")
EXPOSURE = D(".515")
UPPER = D("1.901667")
SURVIVAL = (-UPPER*EXPOSURE-D(1)/510).exp()-D("1e-24")
DIGESTS = {
    359: "ba6a2468cd820a52398c3c487860a2c0a5681fe2eaf894d36d8d9c8641328a7a",
    365: "302f64e1dbec5df18dbd4c3e42a86070990d12a30a1f91279063cfe04ed6e131",
}


def controls():
    half = (-LOWER/2).exp()
    assert 1-LOWER*half < D(".277") and (2+LOWER/2)*half-1 < D(".237")
    # Draws with independent candidate ranks can drastically understate the mean.
    wrong = D(1000+2*237+277)/4000
    actual = (1+(-LOWER).exp())/2
    assert wrong < actual < D(1000+277)/2000
    print("Wrong ranks, required minimum, same rank", wrong, round(actual, 12), D(".6385"))
    checks = 0
    values = (3, 7, 4, 0, 1, 6)
    for flags in product((0, 1), repeat=len(values)):
        live = [v for v, f in zip(values, flags, strict=True) if f]
        for end in range(len(values)+1):
            count = sum(flags[:end])
            mass = sum(live[:count])
            for n in range(1, 7):
                for filled in range(min(n, len(live))+1):
                    lower = mass-max(values)*(max(0, count-n)+n-filled)
                    assert lower <= sum(live[:filled])
                    checks += 1
    print("Truncated-list checks", checks)


def draw_positions(seed=20261221930):
    rng = Random(seed)
    accepted = []
    for _ in range(signs.DRAWS):
        base = 1 << rng.randrange(8, 55)
        k = rng.randrange(base, 2*base)
        if rng.randrange(k) < base and fmpz((k << 24)+1).is_prime():
            accepted.append(k)
    digest = sha256(np.asarray(accepted, dtype="<u8").tobytes()).hexdigest()
    if seed == 20261221930:
        assert digest == "f3afe1d063fe9fc1b4dd742c4cbeaa057a3ecb0745d2d92d2b06360399c10922"
    print("Position digest", digest)
    if seed == 20261221930:
        p = D(len(accepted))/signs.DRAWS
        q = LOWER/47
        assert p > q
        exponent = signs.DRAWS*(p*(p/q).ln()+(1-p)*((1-p)/(1-q)).ln())
        risk = 4*D(-26).exp()+(-exponent).exp()
        assert risk < RISK
        print("Fresh positions, KL exponent, risk", len(accepted), round(exponent, 12), float(risk))
    return [((k << 24)+1, 1-2*(k & 1)) for k in accepted]


def log_bound(series, divisor, scale, target):
    # All sums are integers, including the cross term in the second moment.
    first = int(series.sum())
    second = int(series @ series)
    mean_sum = D(first)/divisor
    square_sum = D(second)/(divisor*divisor)
    bound = scale*(len(series)*target-mean_sum)
    bound -= scale**2*(len(series)*target**2-2*target*mean_sum+square_sum)
    assert bound >= 26
    print("Sum, square sum, log lower", first, second, round(bound, 12))
    return first, second


def test_prefix(cut, upper, values, bins, rates, positions, rng):
    mixed, plain = rates
    premium = grid.L*(plain-mixed)
    inside = bins <= cut
    subset = values[inside]
    powers = np.bitwise_count((subset & -subset)-1)
    # Convert only the occupied bins to exact downward integer weights.
    codes = 32*bins[inside]+powers
    counts = np.bincount(codes)
    masses = np.zeros(len(counts), dtype=np.int64)
    for code in np.flatnonzero(counts):
        b, a = divmod(int(code), 32)
        width = height.SPAN+(a*premium-b*order.STEP)/mixed
        masses[code] = max(0, int(width.to_integral_value(rounding=ROUND_FLOOR)))
    assert masses.max() <= height.SPAN
    cumulative = masses[codes].cumsum()
    total = int(cumulative[-1])
    assert total == int(counts @ masses)
    size = len(subset)
    print("Bin, size and lower width total", cut, size, total)
    odd = subset >> powers
    pairs = len(positions)//2
    ranks = rng.integers(0, size, (pairs, 32), dtype="i8")
    sampled = odd[ranks].tolist()
    proxy = np.empty(pairs, dtype=np.int64)
    for i, row in enumerate(sampled):
        q, sign = positions[2*i]
        r, other = positions[2*i+1]
        proxy[i] = sum((1000, 237, 277)[(mp.jacobi(q, d) == sign)+(mp.jacobi(r, d) == other)]
                       for d in row)
    stats = log_bound(proxy, 32000, D(".9"), upper)
    tickets = rng.integers(0, total, (len(positions), 32), dtype="i8")
    weighted = cumulative.searchsorted(tickets, side="right")
    digest = sha256(ranks.astype("<u4").tobytes()+weighted.astype("<u4").tobytes()).hexdigest()
    if len(values) == grid.LIVE:
        assert digest == DIGESTS[cut]
    print("Rank digest", digest)
    matches = np.array([sum(mp.jacobi(q, d) == sign for d in row)
                        for (q, sign), row in zip(positions, odd[weighted].tolist(), strict=True)],
                       dtype=np.int64)
    signs_stats = log_bound(matches, 32, D(".8"), EXPOSURE)
    if cut == 365 and len(values) == grid.LIVE:
        assert (size, total) == (3660605, 2149294394204)
        assert stats == (70300875, 1003003564717) and signs_stats == (160943, 2664707)
    return upper*size, SURVIVAL*total


def exposure(n, p, unfilled, profile):
    """Charge all overflow, then convert the surviving width lower bound to odds."""
    ceiling, total = profile
    assert n > ceiling
    overflow = height.over(ceiling, ceiling, n)
    width = total-height.SPAN*(overflow+unfilled)
    maximum = n*height.SPAN
    assert 0 < width < maximum
    fill = 1-unfilled/n
    miss = (1-p)**n
    slope = p/(height.HEIGHT*(1-p))
    extra = (1-(-slope*maximum).exp())*width/maximum
    return fill, (1-miss)*fill+miss*extra, overflow, width


def six_field(menu, count, profile, retry, fixed, credit, debit, plans):
    """Price the original arithmetic using only the sign evidence and six-field receipts."""
    for label, rate, quota in plans:
        mean = models.ALPHA*count
        law = models.sign_law(rate)
        p = models.prime_rate(rate)
        results = []
        for n in (quota-1, quota):
            cap, extra, _ = menu.charge(n, law)
            loss = extra+order.hinge(n, mean, models.VARIANCE)
            fill, gross, _, _ = exposure(n, p, loss, profile)
            caps = recovery.capacities(n, recovery.PAIRED)
            delivered, _ = recovery.delivery(n, p, fill, gross, recovery.PAIRED, caps)
            results.append(delivered-recovery.RESIDUAL-models.TAIL-debit)
        assert results[0] < FLOOR <= results[1]
        years = prices.invoice(quota, cap, retry, fixed)-credit
        print(label, "six-field jobs, caps, adjacent scores and years", quota, caps,
              *(round(x, 15) for x in results), round(years, 9))


def compare(label, rate, n, menu, rule, cells, sizes, choices, fees, profile):
    retry, fixed, draw, export = fees
    law = models.sign_law(rate)
    p = models.prime_rate(rate)
    mean = models.ALPHA*grid.LIVE
    minimum = min(c-g for c, g, *_ in cells)

    def quote(n):
        cap, extra, _ = menu.charge(n, law)
        loss = extra+order.hinge(n, mean, models.VARIANCE)
        fill, gross, overflow, width = exposure(n, p, loss, profile)
        allowance, short, cuts = budget.layer_targets(sizes, choices, n)
        limit, lost = prices.layered(rule, minimum, n, cap, allowance, short)
        at = prices.score(n, rate, fill, gross, lost)-RISK
        return at, fill, gross, overflow, width, cap, limit, lost, cuts

    previous = quote(n-1)[0]
    at, fill, gross, overflow, width, cap, limit, lost, cuts = quote(n)
    assert previous < FLOOR <= at
    retries, slow = recovery.capacities(n, recovery.PAIRED)
    print(label, "jobs, retries, slow, cuts", n, retries, slow, cuts)
    print("Overflow, width, fill, gross, lost, adjacent scores",
          *(round(x, 15) for x in (overflow, width, fill, gross, lost, previous, at)))
    prices.margin(n, rate, fill, gross, lost, RISK)
    full = prices.invoice(n, cap, retry, fixed)
    intervals = 318*n+D("1.05")*retries
    per_ms = intervals*684/(1000*YEAR)
    boundary = intervals*(683*draw+684*export)/(1000*YEAR)
    fractional = budget.fractional(cells, cap)[0]
    assert limit < fractional
    total = full-(cap-limit)/YEAR+boundary
    old_n, old_retries = budget.device.PLANS[label][:2]
    old_cap, old_limit = quote(old_n)[5:7]
    original_total = prices.invoice(old_n, old_cap, retry, fixed)-(old_cap-old_limit)/YEAR
    original_total += (318*old_n+D("1.05")*old_retries)*(683*draw+684*export)/(1000*YEAR)
    saved = original_total-total
    print("Six, fractional, layered, +100ms, reduction, %, factor",
          *(round(x, 9) for x in (full, full-(cap-fractional)/YEAR+boundary, total,
                                  total+100*per_ms, saved, 100*saved/original_total,
                                  original_total/total)))
    return saved > 25


def run(high, low):
    controls()
    positions = draw_positions()
    with redirect_stdout(None):
        rates = grid.two_term_rates()
        values, _, bins, menu, retry, fixed = units.price_inputs()
    rng = np.random.default_rng(20261221931)
    for cut, upper in ((359, D(".460")), (365, D(".450"))):
        profile = test_prefix(cut, upper, values, bins, rates, positions, rng)
    plans = (("nominal", D(1), 1653705), ("99%", D(".99"), 1670434))
    if high is None:
        return six_field(menu, len(values), profile, retry, fixed, 0, RISK, plans)
    with redirect_stdout(None):
        runs = {point: trial.replay(point, attempt) for point, attempt in (("high", high), ("low", low))}
        assert trial.evaluate(runs)
    phase, draw, export = prices.calibrated(runs, rates)
    rule = budget.transfer(menu, rates, phase)
    cells, sizes = budget.population(values, bins, rule)
    choices = budget.layer_choices(rule, cells, sizes)
    del values, bins
    fees = retry, fixed, draw, export
    results = [compare(label, rate, quota, menu, rule, cells, sizes, choices, fees, profile)
               for label, rate, quota in plans]
    print("25-year weighted gate", all(results))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable arithmetic and receipt checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("high", nargs="?")
    parser.add_argument("low", nargs="?")
    args = parser.parse_args()
    if bool(args.high) != bool(args.low):
        parser.error("provide both long-transition receipts or neither for the six-field control")
    with localcontext() as context:
        context.prec = 60
        run(args.high, args.low)
