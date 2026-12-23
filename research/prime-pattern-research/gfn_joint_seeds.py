"""Optimize the two private-axis cuts, then validate one frozen GFN inventory."""

from argparse import ArgumentParser
from collections import Counter
from contextlib import redirect_stdout
from decimal import Decimal as D, localcontext
from itertools import product

import numpy as np

import gfn_dither_budget as budget
import gfn_dither_export_replay as trial
import gfn_doubled_order as grid
import gfn_doubled_screen as screen
import gfn_height_gain as height
import gfn_joint_host as host
import gfn_private_prefix as private
import gfn_survival_product as units
import gfn_transition_budget as prices
import gfn_valuation_order as order
import gfn_weighted_signs as weighted


TARGETS = (4670000, 4600000, 4550000)
BASELINES = (("nominal", D(1), D("101111.094726423")),
             ("99%", D(".99"), D("102111.165969148")))


def private_axes(program):
    codes, axes = program[:2]
    internal = len(codes)-len(axes)
    rows = [grid.factors(x) for x in axes]
    count = Counter(p for row in rows for p in row)
    flags = []
    for i, row in enumerate(rows):
        single = [p for p in row if count[p] == 1]
        assert bool(single) == bool(codes[internal+i] >> 31)
        if single:
            assert len(single) == 1 and row[single[0]] == 1
        flags.append(bool(single))
    return np.flatnonzero(flags[:len(grid.LEFT)]), np.flatnonzero(flags[len(grid.LEFT):])


def members(primary, secondary, values):
    """Index each live private pair, retaining -1 for absent or struck products."""
    result = np.full((len(primary), len(secondary)), -1, dtype=np.int32)
    for i, axis in enumerate(primary):
        keys = axis*secondary
        idx = np.minimum(values.searchsorted(keys), len(values)-1)
        valid = values[idx] == keys
        result[i, valid] = idx[valid]
    return result


def calls(left, right):
    batches = (len(grid.RIGHT)-right+127)//128
    return 22*left+25*right+109*(screen.BATCHES-batches)


def prefix(values):
    return np.r_[np.int64(0), np.cumsum(values, dtype=np.int64)]


def best_original(dx, dy, overlap, population):
    """Exact degrees of every pair of unconditioned degree prefixes."""
    x = np.argsort(dx, kind="stable")
    y = np.argsort(dy, kind="stable")
    shared = np.zeros((len(x)+1, len(y)+1), dtype=np.int32)
    shared[1:, 1:] = overlap[np.ix_(x, y)]
    shared.cumsum(axis=0, out=shared)
    shared.cumsum(axis=1, out=shared)
    left, right = prefix(dx[x]), prefix(dy[y])
    retained = population+shared-left[:, None]-right[None, :]
    return x, y, retained


def dual(dx, dy, overlap, rows, cols, allowed, z):
    """Upper bound on the integral screening credit of any cut losing <= allowed."""
    inside_x = np.zeros(len(dx), dtype=bool)
    inside_y = np.zeros(len(dy), dtype=bool)
    inside_x[rows] = True
    inside_y[cols] = True
    left = dx-overlap[:, inside_y].sum(axis=1)
    right = dy-overlap[inside_x].sum(axis=0)
    cost = dx[inside_x].sum()+right[inside_y].sum()

    def envelope(x, y, sign):
        # For fixed change j on the right, take exactly the positive left gains.
        slope = np.sort(sign*10*x)
        j = np.arange(len(y)+1, dtype=np.int64)
        value = sign*z*22+10*j
        i = slope.searchsorted(value)
        return i*value-prefix(slope)[i]-prefix(np.sort(sign*10*y))

    add = envelope(left[~inside_x], right[~inside_y], 1)
    remove = envelope(left[inside_x], right[inside_y], -1)
    ncols = len(cols)+np.arange(len(add))[:, None]-np.arange(len(remove))[None, :]
    bound = z*calls(len(rows), ncols)+add[:, None]+remove[None, :]
    peak = int(bound.max())
    return (10*(int(allowed)-int(cost))+peak)//z, peak


def tiny_controls():
    checked = 0
    for mask in product((0, 1), repeat=4):
        common = np.array(mask, dtype=np.int64).reshape(2, 2)
        dx = common.sum(axis=1)+[1, 3]
        dy = common.sum(axis=0)+[2, 1]
        cuts = []
        for choices in product((False, True), repeat=4):
            rows, cols = np.flatnonzero(choices[:2]), np.flatnonzero(choices[2:])
            loss = dx[rows].sum()+dy[cols].sum()-common[np.ix_(rows, cols)].sum()
            cuts.append((loss, calls(len(rows), len(cols)), rows, cols))
        for loss, credit, rows, cols in cuts:
            actual = max(c for l, c, *_ in cuts if l <= loss)
            for z in (1, 3):
                assert dual(dx, dy, common, rows, cols, loss, z)[0] >= actual >= credit
                checked += 1
    print("Exhaustive dual controls", checked)


def inventory(values, program):
    px, py = private_axes(program)
    assert (len(px), len(py)) == (1191, 838)
    axes_x = np.asarray(grid.LEFT, dtype=np.uint32)
    axes_y = np.asarray(grid.RIGHT, dtype=np.uint32)
    rows = members(axes_x[px], axes_y, values)
    cols = members(axes_y[py], axes_x, values)
    both = rows[:, py]
    assert np.array_equal(both, cols[:, px].T)
    dx, dy = (np.count_nonzero(side >= 0, axis=1) for side in (rows, cols))
    overlap = both >= 0
    assert (dx.sum(), dy.sum(), overlap.sum()) == (2196433, 1940449, 623408)
    return (axes_x[px], axes_y[py]), (rows, cols, both), (dx, dy, overlap)


def retained(index, left, right):
    rows, cols, _ = index
    # Allocate a separate dummy for absent products at index -1.
    mask = np.ones(grid.LIVE+1, dtype=bool)
    mask[rows[left]] = False
    mask[cols[right]] = False
    return mask[:-1]


def certificates(data, index, values):
    dx, dy, common = data
    x, y, supply = best_original(dx, dy, common, grid.LIVE)
    assert supply[720, 350] == 4723315
    control = values[retained(index, x[:720], y[:350])]
    assert private.digest(control) == "a01409251f3e2a1c83764c11f6d5e6b45e2e7ec178ba1542fd70602e85c2bd97"
    print("Control left loss, right loss, common live, retained",
          dx[x[:720]].sum(), dy[y[:350]].sum(), common[np.ix_(x[:720], y[:350])].sum(), len(control))
    credits = calls(np.arange(len(x)+1)[:, None], np.arange(len(y)+1))
    controls = {}
    for target, z in ((4723315, 779), (4670380, 781), (4670000, 781),
                      (4600000, 782), (4550000, 784)):
        i, j = np.unravel_index(np.argmax(np.where(supply >= target, credits, -1)), supply.shape)
        upper, peak = dual(dx, dy, common, x[:i], y[:j], grid.LIVE-target, z)
        assert upper >= credits[i, j]
        print("Bound target, rows, columns, supply, achieved, z, dual numerator, ceiling",
              target, i, j, supply[i, j], credits[i, j], z, peak, upper)
        controls[target] = x[:i], y[:j]
    return controls


def width_data(values, bins, rule, mixed):
    powers = np.bitwise_count((values & -values)-1)
    codes = bins.astype(np.int32)*32+powers
    counts = np.bincount(codes)
    widths = np.zeros(len(counts), dtype=np.int32)
    penalties = np.zeros(len(counts), dtype=np.int32)
    for raw in np.flatnonzero(counts):
        b, a = divmod(int(raw), 32)
        width = height.SPAN+(a*rule.premium-b*rule.unit)/mixed
        w = max(0, int(width.to_integral_value(rounding="ROUND_FLOOR")))
        widths[raw] = w
        cost = D(".172")*max(0, 700-b)
        if b <= 512:
            cost += D(67)*w/height.SPAN-24
        penalties[raw] = round(cost)
    return widths[codes], np.r_[penalties[codes], np.int32(0)]


def greedy(index, data, penalty, multiplier):
    rows, cols, both = index
    dx, dy, overlap = data
    shared = penalty[both]
    benefit = np.r_[np.full(len(dx), 250626), np.full(len(dy), 294503)]*2
    benefit -= multiplier*np.r_[penalty[rows].sum(axis=1), penalty[cols].sum(axis=1)]
    degree = np.r_[dx, dy].copy()
    chosen = np.zeros(len(degree), dtype=bool)
    live = grid.LIVE
    for target in TARGETS:
        while True:
            assert degree.min() > 0
            score = benefit/degree
            score[chosen] = -np.inf
            pos = int(score.argmax())
            if live-degree[pos] < target:
                break
            chosen[pos] = True
            live -= degree[pos]
            if pos < len(dx):
                degree[len(dx):] -= overlap[pos]
                benefit[len(dx):] += multiplier*shared[pos]
            else:
                degree[:len(dx)] -= overlap[:, pos-len(dx)]
                benefit[:len(dx)] += multiplier*shared[:, pos-len(dx)]
        yield target, np.flatnonzero(chosen[:len(dx)]), np.flatnonzero(chosen[len(dx):]), live


def conditional(bins, widths, mask, minimum):
    kept = bins[mask]
    counts = np.bincount(kept).cumsum()
    cut = int(counts.searchsorted(3660605, side="right")-1)
    total = int(widths[mask & (bins <= cut)].sum())
    profile = D(".450")*int(counts[cut]), weighted.SURVIVAL*total
    return order.menu(minimum, D(order.STEP), kept), len(kept), profile


def prices_for(menu, size, profile, plan, left, right, diagnostic=False):
    rule, full, retry, fixed, draw, export = plan
    assert rule.shift_loss+rule.ratio*rule.premium < 0
    with redirect_stdout(None):
        credit = private.saving(full, left, right)
        old_credit = private.saving(full)
    fees = retry, fixed, credit, draw, export
    results = []
    for label, rate, reference in BASELINES:
        n, six, total, extra = private.projected(label, rate, menu, size, profile, rule,
                                                fees, private.EXTRA+weighted.RISK, diagnostic=diagnostic)
        saved = reference-total
        half = saved-(credit-old_credit)/2
        if diagnostic:
            print("Jobs, six, protected, savings, half, %, speedup, +100ms", n,
                  *(round(x, 10) for x in (six, total, saved, half, 100*saved/reference,
                                           reference/total, extra)))
        results.append((saved, half))
    return min(x for x, _ in results), min(y for _, y in results), credit


def design(values, bins, rates, plan, axes, index, data):
    tiny_controls()
    controls = certificates(data, index, values)
    rule = plan[0]
    widths, penalty = width_data(values, bins, rule, rates[0])
    options = []
    for target in TARGETS:
        left, right = controls[target]
        options.append(("degree", target, left, right, None))
    for multiplier in range(4):
        for target, left, right, count in greedy(index, data, penalty, multiplier):
            options.append((f"weight{multiplier}/2", target, left, right, count))
    best = None
    for name, target, left, right, expected in options:
        mask = retained(index, left, right)
        menu, count, profile = conditional(bins, widths, mask, rule.minimum)
        assert count >= target and (expected is None or count == expected)
        show_control = name == "degree" and target == TARGETS[-1]
        gain, half, screen_gain = prices_for(menu, count, profile, plan, len(left), len(right),
                                            diagnostic=show_control)
        print(name, target, len(left), len(right), count, calls(len(left), len(right)),
              *(round(x, 6) for x in (screen_gain, gain, half)))
        if best is None or gain > best[0]:
            best = gain, name, target, left, right
    _, name, target, left, right = best
    print("Chosen", name, target, private.digest(axes[0][left]), private.digest(axes[1][right]))
    print("Retained digest", private.digest(values[retained(index, left, right)]))


def confirm(values, bins, program, rates, plan, axes, index, data):
    rule = plan[0]
    widths, penalty = width_data(values, bins, rule, rates[0])
    target, left, right, size = list(greedy(index, data, penalty, 2))[-1]
    assert (target, len(left), len(right), size) == (4550000, 714, 424, 4550218)
    x, y = axes[0][left], axes[1][right]
    assert private.digest(x) == "09a30a9abda5f61089dc68d201be81f736a58f51f4f9a16e09ff698e4b7e5f3b"
    assert private.digest(y) == "8fe11d01723aaab818a56a3983afbbb674d1969a76ae0d84cac2937cbee7d33f"
    dx, dy, common = data
    joint = common[np.ix_(left, right)].sum()
    lost = dx[left].sum()+dy[right].sum()-joint
    assert lost == grid.LIVE-size
    print("Left, right, common, distinct loss", dx[left].sum(), dy[right].sum(), joint, lost)
    mask = retained(index, left, right)
    menu, count, projected = conditional(bins, widths, mask, rule.minimum)
    assert count == size
    values, bins = values[mask], bins[mask]
    assert private.digest(values) == "209fb67bfda013f6b34a0197eb510efe6d4853578f6016a5bf6a942dca1bf07f"
    host.verify(program, set(x), set(y))
    measured = private.test_signs(values, bins, rates, seed=20261221950)
    assert measured == projected
    gain, half, credit = prices_for(menu, size, measured, plan, len(left), len(right), True)
    print("Screen years, joint gain and half-credit minima",
          *(round(v, 10) for v in (private.aggregate.SCREEN-credit, gain, half)))
    print("30-year and half-credit tests", gain >= 30 and half > 0)


def run(high, low, design_only):
    with redirect_stdout(None):
        runs = {point: trial.replay(point, attempt) for point, attempt in (("high", high), ("low", low))}
        assert trial.evaluate(runs)
        rates = grid.two_term_rates()
        program, full = screen.schedule()
        values, _, bins, old, retry, fixed = units.price_inputs()
    phase, draw, export = prices.calibrated(runs, rates)
    rule = budget.transfer(old, rates, phase)
    plan = rule, full, retry, fixed, draw, export
    axes, index, data = inventory(values, program)
    if design_only:
        design(values, bins, rates, plan, axes, index, data)
    else:
        confirm(values, bins, program, rates, plan, axes, index, data)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable all arithmetic and receipt checks")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("high")
    parser.add_argument("low")
    parser.add_argument("--design", action="store_true", help="compare menus before confirmation")
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 60
        run(args.high, args.low, args.design)
