"""Price the 79-bit GFN screen after omitting 1,000 private left seeds."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from functools import cache
from hashlib import sha256

import numpy as np

import gfn_cost_order as aggregate
import gfn_dither_budget as budget
import gfn_dither_export_replay as trial
import gfn_doubled_order as grid
import gfn_doubled_screen as screen
import gfn_prefix_recovery as recovery
import gfn_prime_dependence as models
import gfn_sign_prefix as signs
import gfn_survival_product as units
import gfn_transition_budget as prices
import gfn_trimmed as trimmed
import gfn_valuation_order as order
import gfn_weighted_signs as weighted
from gfn_bases import FLOOR, YEAR


CUT = 1000
EXTRA = 2*weighted.RISK
# Matched full-grid projections independently computed at these protected rates.
BASELINES = (("nominal", D(1), D("101282.1795639514")),
             ("99%", D(".99"), D("102279.2099953909")))


def digest(values):
    return sha256(np.asarray(values, dtype="<u4").tobytes()).hexdigest()


def retain(values, program):
    codes, axes = program[:2]
    internal = len(codes)-len(axes)
    factors = {x: grid.factors(x) for x in axes}
    counts = Counter(p for row in factors.values() for p in row)
    right = np.asarray(grid.RIGHT, dtype="<u4")
    degrees = []
    for i, x in enumerate(grid.LEFT):
        private = [p for p in factors[x] if counts[p] == 1]
        assert bool(private) == bool(codes[internal+i] >> 31)
        if private:
            assert len(private) == 1 and factors[x][private[0]] == 1
            degrees.append((len(trimmed.members(x, right, values)), x))
    degrees.sort()
    assert len(degrees) == 1191
    assert digest(degrees) == "fdbd5f3c2e6dda609f026631bbd1d5b5bb73f4ec85e9270be4bee4a0475fd092"
    removed = {x for _, x in degrees[:CUT]}
    physical = np.multiply.outer(np.asarray(sorted(removed), dtype="<u4"), right).ravel()
    selected = physical[(physical >= grid.LOW) & (physical <= grid.HIGH)]
    selected.sort()
    assert np.all(selected[1:] > selected[:-1])
    assert digest(selected) == "6afaab9ac206d4e3fc381260e03082d93b44f8454c214ac7200b6c9a64979bed"
    indices = values.searchsorted(selected)
    present = indices < len(values)
    indices = indices[present]
    excluded = indices[values[indices] == selected[present]]
    assert len(excluded) == sum(d for d, _ in degrees[:CUT])
    mask = np.ones(len(values), dtype=bool)
    mask[excluded] = False
    assert digest(values[mask]) == "f6ccd9e13ddf43aca6c85b4ba3a70f0dae304a1c1fd008c338bfc91ad47583b1"
    print("Last dropped and first kept rows", degrees[CUT-1], degrees[CUT])
    print("Excluded physical, live, retained", len(selected), len(excluded), int(mask.sum()))
    return mask, removed


@cache
def screen_terms():
    with redirect_stdout(None):
        confirmation, density = screen.bounds()
    return D(max(confirmation.values()))/1000, density


def saving(full, left=CUT, right=0):
    direct, density = screen_terms()
    passes = D(3686)/screen.SAMPLES+(-screen.SAMPLING_RISK.ln()/(2*screen.SAMPLES)).sqrt()
    unit = D(str(screen.BAND))*4*screen.AXES/((1 << 38)*YEAR)

    def years(base):
        calls = 126+passes*(base+110*screen.BATCHES-18)+direct
        high = (screen.STOP-screen.FIRST)*(D(".25")+D(".8")*density*calls/screen.bounded.BASE)
        return unit*(D("1.05")*(screen.FIRST-256)+high)

    # At the upper tariff each surviving inversion batch costs 110-1 extra calls.
    remaining = len(grid.RIGHT)-right
    batches = (remaining+screen.bounded.TILE-1)//screen.bounded.TILE
    removed = 22*left+25*right+109*(screen.BATCHES-batches)
    old, new = years(full), years(full-removed)
    assert round(old, 8) == aggregate.SCREEN
    print("Original, reduced and saved screen years", *(round(v, 10) for v in (old, new, old-new)))
    return aggregate.SCREEN-new


def census():
    with redirect_stdout(None):
        program, full = screen.schedule()
        values, _, bins, old, retry, fixed = units.price_inputs()
    mask, removed = retain(values, program)
    values, bins = values[mask], bins[mask]
    del mask
    trimmed.verify_keys(grid.LEFT, grid.RIGHT, program, removed, doubled=True)
    menu = order.menu(old.minimum, old.increment, bins)
    return values, bins, menu, retry, fixed, saving(full)


def test_signs(values, bins, rates, seed=20261221940):
    positions = weighted.draw_positions(seed)
    ks = [q >> 24 for q, _ in positions]
    assert signs.simultaneous(values, bins, ks, seed=seed+1)
    counts = np.bincount(bins).cumsum()
    cut = int(counts.searchsorted(3660605, side="right")-1)
    assert counts[cut] <= 3660605 < counts[cut+1]
    assert 2949*D(-32).exp()+2*D(-26).exp() < weighted.RISK
    rng = np.random.default_rng(seed+2)
    print("Fresh prime positions, frozen cutoff", len(ks), cut)
    return weighted.test_prefix(cut, D(".450"), values, bins, rates, positions, rng)


def projected(label, rate, menu, count, profile, rule, fees, debit=EXTRA, *,
              diagnostic=True, layers=None):
    retry, fixed, credit, draw, export = fees
    law = models.sign_law(rate)
    p = models.prime_rate(rate)
    mean = models.ALPHA*count
    # A nonpositive valuation coefficient preserves every list. Only the
    # positive-coefficient policy needs the detailed valuation inventory.
    trimming = rule.shift_loss+rule.ratio*rule.premium > 0
    if trimming:
        cells, sizes, choices = layers
        minimum = min(c-g for c, g, *_ in cells)

    @cache
    def quote(n):
        cap, extra, _ = menu.charge(n, law)
        loss = extra+order.hinge(n, mean, models.VARIANCE)
        fill, gross, overflow, width = weighted.exposure(n, p, loss, profile)
        if trimming:
            allowance, short, _ = budget.layer_targets(sizes, choices, n)
            limit, lost = prices.layered(rule, minimum, n, cap, allowance, short)
        else:
            limit, lost = prices.layered(rule, None, n, cap, 0, 0)
        probability = prices.score(n, rate, fill, gross, lost)-debit
        return probability, fill, gross, overflow, width, cap, limit, lost, loss

    n = budget.device.PLANS[label][0]
    for _ in range(3):
        delta = (FLOOR-quote(n)[0])/(p*(1-p)**n)
        n += int(delta.to_integral_value(rounding="ROUND_CEILING"))
    previous = quote(n-1)[0]
    at, fill, gross, overflow, width, cap, limit, lost, loss = quote(n)
    assert previous < FLOOR <= at
    retries, slow = recovery.capacities(n, recovery.PAIRED)
    if diagnostic:
        print(label, "jobs and caps", n, retries, slow)
        print("Mean floor, expected missing, prefix overflow, width, fill, gross, extra loss, adjacent",
              *(round(x, 14) for x in (mean, loss, overflow, width, fill, gross, lost, previous, at)))
        prices.margin(n, rate, fill, gross, lost, debit)
    six = prices.invoice(n, cap, retry, fixed)-credit
    intervals = 318*n+D("1.05")*retries
    boundary = intervals*(683*draw+684*export)/(1000*YEAR)
    total = six-(cap-limit)/YEAR+boundary
    return n, six, total, total+intervals*684/(10*YEAR)


def compare(label, rate, reference, menu, count, profile, rule, cells, sizes, choices, fees):
    _, six, total, surcharge = projected(label, rate, menu, count, profile, rule, fees,
                                         layers=(cells, sizes, choices))
    credit = fees[2]
    saved = reference-total
    print("Six, total, gain, half-credit gain, %, speedup, +100 ms",
          *(round(x, 9) for x in (six, total, saved, saved-credit/2, 100*saved/reference,
                                  reference/total, surcharge)))
    return saved >= 100 and saved > credit/2


def run(high, low):
    rates = grid.two_term_rates()
    values, bins, menu, retry, fixed, credit = census()
    profile = test_signs(values, bins, rates)
    if high is None:
        plans = (("nominal", D(1), 1653919), ("99%", D(".99"), 1670651))
        return weighted.six_field(menu, len(values), profile, retry, fixed, credit, EXTRA, plans)
    with redirect_stdout(None):
        runs = {point: trial.replay(point, attempt) for point, attempt in (("high", high), ("low", low))}
        assert trial.evaluate(runs)
    phase, draw, export = prices.calibrated(runs, rates)
    expected = (D(".005390360982187437"), D(".005554901164078655"))
    assert all(abs(x-y) < D("1e-17") for x, y in zip(phase, expected, strict=True))
    assert draw == D("19.006243") and export == D("4.154600")
    rule = budget.transfer(menu, rates, phase)
    cells, sizes = budget.population(values, bins, rule, subset=True)
    count = len(values)
    del values, bins
    choices = budget.layer_choices(rule, cells, sizes)
    fees = retry, fixed, credit, draw, export
    results = [compare(label, rate, ref, menu, count, profile, rule, cells, sizes, choices, fees)
               for label, rate, ref in BASELINES]
    print("Screen and total saving gate", all(results))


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
